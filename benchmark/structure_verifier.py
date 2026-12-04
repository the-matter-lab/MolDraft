"""Coordinate verification after xTB, using pinned MAPPA and explicit stereo gates.

MAPPA supplies one atom correspondence. It is defined only up to the symmetry
of the reference bond graph, so a failed stereo check is repeated on the
symmetry-related correspondences. A failed coordination angle check can retry
with intact, role-matched ligands on the native metal scaffold. Coarse ligand geometry
compares angle profiles within chemical site-pair classes; it is not a general
metal-chirality or full spatial-correspondence test. Whole-molecule RMSD and
ordinary rotatable-bond torsions are not acceptance criteria. All atom indices in the
API and diagnostics are zero-based reference indices.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass
from functools import lru_cache
from importlib import metadata
from pathlib import Path
from urllib.parse import unquote, urlparse
from itertools import combinations, permutations
import json
import math
import os
import subprocess
import time

import networkx as nx
import numpy as np

MAPPA_COMMIT = "f7196c0baf2e6e151f64bd8aa79025217e350009"
VERIFIER_VERSION = "moldraft.stereochemistry/v31"


class VerificationUnresolved(RuntimeError):
    """A resource limit or reference ambiguity prevented a chemical verdict."""


class ReferenceConstraintError(ValueError):
    """An explicitly required reference configuration is undefined."""


@dataclass(frozen=True)
class VerificationPolicy:
    graph_floor: float = 0.15
    covalent_floor: float = 0.40
    double_bond_floor: float = 1.50
    bond_change: float = 0.75
    metal_bond_change: float = 0.5
    # Dimensionless determinant: insensitive to molecule size and units.
    volume_tolerance: float = 0.02
    projection_tolerance: float = 0.10
    # Operational gross-geometry tolerances, not universal chemical boundaries.
    coordination_angle_rms_deg: float = 30.0
    coordination_angle_max_deg: float = 60.0
    seed_count: int = 3
    branch_limit: int = 10000

    def __post_init__(self):
        for key, value in asdict(self).items():
            if not math.isfinite(value) or value <= 0:
                raise ValueError(f"{key} must be finite and positive")
        for key in ("seed_count", "branch_limit"):
            if type(getattr(self, key)) is not int:
                raise ValueError(f"{key} must be an integer")


@lru_cache(maxsize=1)
def _mapper_source():
    dist = metadata.distribution("mappa")
    direct = json.loads(dist.read_text("direct_url.json") or "{}")
    commit = direct.get("vcs_info", {}).get("commit_id")
    checkout = os.environ.get("MOLDRAFT_MAPPA_CHECKOUT")
    if checkout and direct.get("dir_info", {}).get("editable"):
        from mappa import __file__ as module_file
        root = Path(checkout).resolve()
        url = urlparse(direct.get("url", ""))
        if (url.scheme != "file" or Path(unquote(url.path)).resolve() != root or
                Path(module_file).resolve().parent != root / "src" / "mappa"):
            raise RuntimeError("Editable MAPPA import does not match MOLDRAFT_MAPPA_CHECKOUT")
        git = ["git", "-C", str(root)]
        commit = subprocess.check_output(git + ["rev-parse", "HEAD"], text=True).strip()
        if subprocess.check_output(git + ["status", "--porcelain", "--untracked-files=no", "--", "src", "pyproject.toml", "setup.py"], text=True):
            raise RuntimeError("Pinned MAPPA checkout contains local source changes")
    if commit != MAPPA_COMMIT:
        raise RuntimeError(
            f"MAPPA must be installed at {MAPPA_COMMIT}; found {commit!r}. "
            "Install structure_2d_to_3d/requirements-verifier.txt.")
    return dist.version, commit


def provenance(policy=VerificationPolicy()):
    """Validate the MAPPA pin and record the settings used for this verdict."""
    version, commit = _mapper_source()
    return {"schema": VERIFIER_VERSION, "mappa_version": version,
            "mappa_commit": commit, "policy": asdict(policy)}


def _unit(vector):
    length = np.linalg.norm(vector)
    return None if length < 1e-10 else vector / length


def _volume(xyz, atoms):
    a, b, c, d = xyz[list(atoms)]
    edges = [np.linalg.norm(xyz[i] - xyz[j]) for i, j in combinations(atoms, 2)]
    if min(edges) < 1e-10:
        return 0.0
    scale = math.exp(sum(math.log(v) for v in edges) / 6)
    return float(np.dot(np.cross(b - a, c - a), d - a) / scale**3)


def _orientation(xyz, center, neighbors):
    vectors = [_unit(xyz[j] - xyz[center]) for j in neighbors]
    if any(v is None for v in vectors):
        return 0.0
    return float(np.linalg.det(np.array(vectors)))


def _graphs(elements, xyz, wbo, policy):
    """Keep coordination contacts in AAM, but exclude weak nonbonded contacts
    from covalent stereocentre perception. No organic sanitisation of metals.
    """
    from ase.data import atomic_numbers, covalent_radii
    from mappa.mappa_core.utils.bonds import is_metal_element
    graph = nx.Graph()
    graph.add_nodes_from((i, {"element": e}) for i, e in enumerate(elements))
    covalent = graph.copy()
    for i, j in combinations(range(len(elements)), 2):
        if wbo[i, j] < policy.graph_floor:
            continue
        graph.add_edge(i, j)
        radius = covalent_radii[atomic_numbers[elements[i]]] + covalent_radii[atomic_numbers[elements[j]]]
        if wbo[i, j] >= policy.covalent_floor and np.linalg.norm(xyz[i] - xyz[j]) < 1.35 * radius:
            covalent.add_edge(i, j)
    return graph, covalent


def _colors(graph):
    colors = {i: graph.nodes[i]["element"] for i in graph}
    for _ in graph:
        keys = {i: (colors[i], tuple(sorted(colors[j] for j in graph[i]))) for i in graph}
        table = {key: j for j, key in enumerate(sorted(set(keys.values()), key=repr))}
        new = {i: table[key] for i, key in keys.items()}
        if len(set(new.values())) == len(set(colors.values())):
            return new
        colors = new
    return colors


def _side(graph, colors, center, excluded):
    side = sorted(set(graph[center]) - set(excluded), key=lambda i: (colors[i], i))
    if len(side) == 2 and colors[side[0]] != colors[side[1]]:
        return side[0]
    # The imine lone pair is an implicit second substituent.
    if len(side) == 1 and graph.nodes[center]["element"] in {"N", "P"}:
        return side[0]
    return None


def _axis_measure(xyz, atoms, axial, projection_tolerance=0.10):
    left, right, a, b = atoms
    axis = _unit(xyz[right] - xyz[left])
    if axis is None:
        return 0.0
    u, v = xyz[a] - xyz[left], xyz[b] - xyz[right]
    up, vp = u - np.dot(u, axis) * axis, v - np.dot(v, axis) * axis
    if (np.linalg.norm(up) <= projection_tolerance * np.linalg.norm(u)
            or np.linalg.norm(vp) <= projection_tolerance * np.linalg.norm(v)):
        return 0.0
    u, v = _unit(up), _unit(vp)
    if u is None or v is None:
        return 0.0
    return float(np.dot(np.cross(u, v), axis) if axial else np.dot(u, v))


def _site_vectors(xyz, center, sites):
    vectors = [_unit(np.mean(xyz[list(site)], axis=0) - xyz[center]) for site in sites]
    return None if any(v is None for v in vectors) else np.array(vectors)


def _angles(vectors):
    return np.degrees(np.arccos(np.clip(vectors @ vectors.T, -1, 1)))


def _coordination_angle_groups(covalent, center, sites):
    """Chemical site-pair classes for a coarse, label-invariant geometry gate.

    Equal site colors may permute. Distinguish bite angles within one connected
    ligand from angles between separate ligands, without rematching atoms or
    enumerating ligand permutations. Determine donor equivalence after removing
    the current coordination center, so threshold-dependent center--donor edges
    cannot make identical ligands appear different. Other atoms retain their
    chemical context; metal edges do not join separate ligands for bite angles.
    """
    from collections import defaultdict
    from mappa.mappa_core.utils.bonds import is_metal_element
    detached = covalent.subgraph(i for i in covalent if i != center).copy()
    colors = _colors(detached)
    ligand_graph = detached.subgraph(i for i in detached
        if not is_metal_element(detached.nodes[i]['element']))
    owner = {atom: number for number, part in enumerate(nx.connected_components(ligand_graph))
             for atom in part}
    labels = [tuple(sorted(colors[atom] for atom in site)) for site in sites]
    components = [{owner[a] for a in site if a in owner} for site in sites]
    groups = defaultdict(list)
    for a, b in combinations(range(len(sites)), 2):
        pair = tuple(sorted((labels[a], labels[b])))
        groups[pair, bool(components[a] & components[b])].append((a, b))
    return [groups[key] for key in sorted(groups)]


def _coordination_angle_deviations(reference, prediction, groups):
    """Compare unordered angles only inside the same chemical pair class."""
    deviations = []
    for pairs in groups:
        left = sorted(float(reference[a, b]) for a, b in pairs)
        right = sorted(float(prediction[a, b]) for a, b in pairs)
        deviations.extend(abs(a - b) for a, b in zip(left, right))
    return np.asarray(deviations)


# Four-site geometry classification, independent of the global RMS/max limits.
_SQUARE_PLANAR_TOLERANCE_DEG = 30.0
_TRANS_MIN_DEG = 180.0 - _SQUARE_PLANAR_TOLERANCE_DEG


def _square_planar_pairings(angles, groups):
    """Reference trans pairs and their chemically equivalent assignments."""
    if angles.shape != (4, 4):
        return ()
    pairs = tuple(combinations(range(4), 2))
    trans = tuple(p for p in pairs if angles[p] >= _TRANS_MIN_DEG - 1e-9)
    if len(trans) != 2 or set(trans[0]).intersection(trans[1]):
        return ()
    if any(abs(angles[p] - 90.0) > _SQUARE_PLANAR_TOLERANCE_DEG + 1e-9
           for p in pairs if p not in trans):
        return ()
    # Preserve the chemical class of every site pair, including chelate bites.
    classes = {p: i for i, group in enumerate(groups) for p in group}
    allowed = {trans}
    for order in permutations(range(4)):
        permuted = {p: tuple(sorted((order[p[0]], order[p[1]]))) for p in pairs}
        if all(classes[p] == classes[q] for p, q in permuted.items()):
            allowed.add(tuple(sorted(permuted[p] for p in trans)))
    return (trans, *sorted(allowed - {trans}))


def _direct_sites(elements, neighbors, wbo, covalent):
    """Group directly attached atoms into sites, including contiguous pi donors."""
    from mappa.mappa_core.utils.bonds import is_metal_element

    haptic = nx.Graph()
    haptic.add_nodes_from(neighbors)
    haptic.add_edges_from((i, j) for i, j in covalent.subgraph(neighbors).edges
                          if not is_metal_element(elements[i])
                          and not is_metal_element(elements[j])
                          and "H" not in (elements[i], elements[j])
                          and wbo[i, j] >= 1.1)
    return [tuple(sorted(part)) for part in nx.connected_components(haptic)]


def _coordination_centers(elements, graph, wbo, covalent, annotations):
    """Return angle vertices and their first-sphere sites from the reference."""
    from mappa.mappa_core.utils.bonds import is_metal_element

    if "coordination_centers" in annotations:
        centers = annotations["coordination_centers"]
        if not isinstance(centers, list):
            raise ReferenceConstraintError("coordination_centers must be a list of reference atom indices")
        centers = _indices(centers, len(elements), len(centers))
        sites = {i: _direct_sites(elements, graph[i], wbo, covalent) for i in centers}
        for i in centers:
            if len(sites[i]) < 2:
                raise ReferenceConstraintError(f"Specified centre {i} has fewer than two direct sites")
        return sites

    metals = {i for i, element in enumerate(elements) if is_metal_element(element)}
    p_metals = {"Al", "Ga", "In", "Sn", "Tl", "Pb", "Bi", "Po", "Nh", "Fl", "Mc", "Lv"}
    s_metals = {"Li", "Be", "Na", "Mg", "K", "Ca", "Rb", "Sr", "Cs", "Ba", "Fr", "Ra"}
    main_group = p_metals | {"B", "Si", "Ge", "P", "As", "Sb", "S", "Se", "Te"}
    # A main-group atom can define the geometry of a framework bearing
    # multiple directly bound metal fragments. Ordinary organic backbone
    # atoms and two-site bridges are not promoted by this rule.
    junctions = {i for i, element in enumerate(elements) if element in main_group
                 and len(metals.intersection(graph[i])) >= 2}
    sites = {i: _direct_sites(elements, graph[i], wbo, covalent)
             for i in sorted(metals | junctions)}
    junctions = {i for i in junctions if len(sites[i]) >= 3}
    centers = {}
    for i, direct in sites.items():
        if len(direct) < 2:
            continue
        if i in junctions:
            centers[i] = direct
            continue
        if i not in metals:
            continue
        attached_metals = metals.intersection(graph[i])
        if elements[i] in p_metals and len(attached_metals) == 1:
            neighbor, = attached_metals
            if elements[neighbor] not in p_metals | s_metals:
                continue
        # Suppress only a peripheral two-site metal: one main-group junction
        # plus one ligand site that does not also bind another metal.
        attached_junctions = junctions.intersection(graph[i])
        if len(direct) == 2 and len(attached_junctions) == 1:
            junction, = attached_junctions
            other = [a for site in direct for a in site if a != junction]
            if ((junction,) in direct and not attached_metals.difference({junction})
                    and not any(metals.intersection(graph[a]) - {i, junction} for a in other)):
                continue
        centers[i] = direct
    return centers


def _coordination_frame(elements, xyz, covalent, center, sites):
    """Define directions and equivalent terminal donors of the selected sites."""
    from mappa.mappa_core.utils.bonds import is_metal_element

    neighbors = [atom for site in sites for atom in site]
    detached = covalent.subgraph(i for i in covalent if i != center)
    twins = {}
    for atom in detached:
        attached = tuple(sorted(detached[atom]))
        if len(attached) == 1 and not is_metal_element(elements[attached[0]]):
            twins.setdefault((elements[atom], attached), []).append(atom)
    pools = {i: (i,) for i in neighbors}
    occupied = set(neighbors)
    for atoms in twins.values():
        if len(occupied.intersection(atoms)) != 1:
            continue
        for i in occupied.intersection(atoms):
            # Two occupied equivalent atoms remain two required positions.
            pools[i] = tuple(j for j in atoms if j == i or j not in occupied)
    vectors = _site_vectors(xyz, center, sites)
    if vectors is None:
        raise ReferenceConstraintError(f"Collapsed reference coordination site at {center}")
    angles = _angles(vectors)
    groups = _coordination_angle_groups(covalent, center, sites)
    return {"kind": "coordination", "center": center, "sites": sites,
            "donor_pools": pools, "angles": angles, "angle_groups": groups,
            "square_planar_pairings": _square_planar_pairings(angles, groups)}


def _check_coordination(frame, mapped, mapping, policy, prediction_topology, prediction_wbo):
    """Compare first-sphere directions. Connectivity was decided by MAPPA."""
    center = frame["center"]
    centerP = mapping[center]

    def strongest_equivalent(atom):
        candidates = frame["donor_pools"][atom]
        if len(candidates) == 1:
            return atom
        def contact(i):
            if prediction_wbo is not None:
                return prediction_wbo[centerP, mapping[i]], i == atom
            if prediction_topology is not None:
                return prediction_topology[0].has_edge(centerP, mapping[i]), i == atom
            return 0, i == atom
        return max(candidates, key=contact)

    vectors = []
    for site in frame["sites"]:
        selected = [strongest_equivalent(atom) for atom in site]
        vector = _unit(mapped[selected].mean(axis=0) - mapped[center])
        if vector is None:
            return {"reason": "collapsed_coordination_site", "site": list(site)}
        vectors.append(vector)
    predicted = _angles(np.array(vectors))
    values = _coordination_angle_deviations(frame["angles"], predicted, frame["angle_groups"])
    rms, maximum = float(np.sqrt(np.mean(values**2))), float(np.max(values))
    issue = None
    if rms > policy.coordination_angle_rms_deg or maximum > policy.coordination_angle_max_deg:
        issue = {"reason": "coordination_angles", "rms_deg": rms, "max_deg": maximum,
                 "comparison": "reference_chemical_site_pair_angle_profiles"}
    pairings = frame["square_planar_pairings"]
    if pairings:
        # Both opposite directions must survive in a single permitted pairing.
        best = max(pairings, key=lambda pairs: sorted(predicted[p] for p in pairs))
        if min(predicted[p] for p in best) < _TRANS_MIN_DEG - 1e-9:
            if issue is None:
                issue = {"reason": "square_planar_trans_pair_lost", "rms_deg": rms,
                         "max_deg": maximum}
            issue["square_planar_trans"] = {
                "minimum_deg": _TRANS_MIN_DEG,
                "reference_site_pairs": pairings[0], "prediction_site_pairs": best,
                "reference_deg": [float(frame["angles"][p]) for p in pairings[0]],
                "prediction_deg": [float(predicted[p]) for p in best],
            }
    return issue


def reference_constraints(elements, xyz, wbo, policy=VerificationPolicy(), annotations=None):
    """Perceive tetrahedral, pyramidal, E/Z, cumulene and coordination frames.

    Atropisomeric single bonds require ``axial_bonds: [[a,b], ...]``. A single
    conformer cannot establish a rotational barrier; ordinary biphenyl torsion
    is deliberately not frozen. ``axial_frames: [[a,b,left,right], ...]`` can
    name other explicitly specified axes. ``double_bonds`` adds curated E/Z
    bonds, including explicitly specified guanidine C=N configurations.
    ``unspecified_tetrahedral_centers`` lists reference atom indices whose
    configuration is not specified by the input drawing.
    """
    from mappa.mappa_core.utils.bonds import is_metal_element
    annotations = annotations or {}
    if not isinstance(annotations, dict):
        raise ReferenceConstraintError("Stereo annotations must be an object")
    allowed = {"axial_bonds", "axial_frames", "double_bonds", "unspecified_tetrahedral_centers",
               "coordination_centers"}
    if set(annotations) - allowed:
        raise ReferenceConstraintError(f"Unknown stereo annotations: {sorted(set(annotations) - allowed)}")
    unspecified = annotations.get("unspecified_tetrahedral_centers", [])
    if not isinstance(unspecified, list):
        raise ReferenceConstraintError("unspecified_tetrahedral_centers must be a list of atom indices")
    unspecified = set(_indices(unspecified, len(elements), len(unspecified)))
    graph, covalent = _graphs(elements, xyz, wbo, policy)
    colors = _colors(covalent)
    constraints, skipped = [], []
    for center in covalent:
        if is_metal_element(elements[center]):
            continue
        neighbors = sorted(covalent[center], key=lambda j: (colors[j], j))
        if elements[center] in {"C", "N"}:
            # A metal contact is not an inferred ligand stereo substituent
            # for pi-bound carbons or for coordinated three-substituent N.
            nonmetal_neighbors = [j for j in neighbors if not is_metal_element(elements[j])]
            if len(neighbors) == 4 and len(nonmetal_neighbors) < 4:
                skipped.append({"kind": "tetrahedral", "center": center,
                                "reason": "metal_coordination_not_tetrahedral_substituent"})
            neighbors = nonmetal_neighbors
        if len(neighbors) == 4 and len({colors[j] for j in neighbors}) == 4:
            if center in unspecified:
                skipped.append({"kind": "tetrahedral", "center": center,
                                "reason": "tetrahedral_configuration_not_specified_by_input"})
                continue
            measure = _volume(xyz, neighbors)
            if abs(measure) > policy.volume_tolerance:
                constraints.append({"kind": "tetrahedral", "center": center,
                                    "atoms": neighbors, "reference": measure})
            else:
                skipped.append({"kind": "tetrahedral", "center": center, "reason": "reference_planar"})
        elif (elements[center] in {"P", "As", "S", "Se"} and len(neighbors) == 3
              and len({colors[j] for j in neighbors}) == 3):
            measure = _orientation(xyz, center, neighbors)
            if abs(measure) > policy.volume_tolerance:
                constraints.append({"kind": "pyramidal", "center": center,
                                    "atoms": neighbors, "reference": measure})

    explicit_double = {tuple(sorted(_indices(pair, len(elements), 2)))
                       for pair in annotations.get("double_bonds", [])}
    doubles = nx.Graph()
    for i, j in covalent.edges:
        pair = tuple(sorted((i, j)))
        annotated = pair in explicit_double
        if wbo[i, j] < policy.double_bond_floor and not annotated:
            continue
        if not annotated and {elements[i], elements[j]} == {"C", "N"}:
            carbon = i if elements[i] == "C" else j
            nonmetal_neighbors = [elements[k] for k in covalent[carbon]
                                  if not is_metal_element(elements[k])]
            # A localized WBO does not specify E/Z for a guanidine CN3 group.
            if nonmetal_neighbors == ["N", "N", "N"]:
                skipped.append({"kind": "double_bond", "atoms": list(pair),
                                "reason": "guanidine_ez_not_annotated"})
                continue
        # Aromatic and small-ring bonds are not free E/Z stereobonds.
        reduced = covalent.copy()
        reduced.remove_edge(i, j)
        try:
            ring_size = nx.shortest_path_length(reduced, i, j) + 1
        except nx.NetworkXNoPath:
            ring_size = math.inf
        if ring_size <= 7 and not annotated:
            continue
        doubles.add_edge(i, j)
    if any(not covalent.has_edge(*pair) for pair in explicit_double):
        raise ReferenceConstraintError("An annotated double bond is absent from the covalent graph")
    for component in nx.connected_components(doubles):
        path_graph = doubles.subgraph(component)
        ends = sorted(i for i in component if path_graph.degree[i] == 1)
        if len(ends) != 2 or any(path_graph.degree[i] > 2 for i in component):
            continue
        left, right = ends
        path = nx.shortest_path(path_graph, left, right)
        # Internal cumulene atoms have no additional substituents.
        if any(covalent.degree[i] != 2 for i in path[1:-1]):
            continue
        a = _side(covalent, colors, left, component)
        b = _side(covalent, colors, right, component)
        if a is None or b is None:
            continue
        axial = len(path) % 2 == 1  # even number of cumulated double bonds
        atoms = [left, right, a, b]
        measure = _axis_measure(xyz, atoms, axial, policy.projection_tolerance)
        kind = "axial_cumulene" if axial else "double_bond"
        if abs(measure) <= policy.projection_tolerance:
            if any(tuple(sorted(pair)) in explicit_double for pair in zip(path, path[1:])):
                raise ReferenceConstraintError(f"Undefined annotated E/Z geometry: {path}")
            skipped.append({"kind": kind, "atoms": atoms, "reason": "reference_degenerate"})
            continue
        constraints.append({"kind": kind, "atoms": atoms, "reference": measure})

    explicit_frames = [_indices(frame, len(elements), 4) for frame in annotations.get("axial_frames", [])]
    for pair in annotations.get("axial_bonds", []):
        left, right = _indices(pair, len(elements), 2)
        if not covalent.has_edge(left, right):
            raise ReferenceConstraintError(f"Annotated axis is not a covalent bond: {pair}")
        a, b = _side(covalent, colors, left, [right]), _side(covalent, colors, right, [left])
        if a is None or b is None:
            raise ReferenceConstraintError(f"Axis has indistinguishable/undefined substituents: {pair}")
        explicit_frames.append([left, right, a, b])
    for atoms in explicit_frames:
        if atoms[2] not in covalent[atoms[0]] or atoms[3] not in covalent[atoms[1]]:
            raise ReferenceConstraintError(f"Axial frame substituents must be bonded to their endpoints: {atoms}")
        measure = _axis_measure(xyz, atoms, True, policy.projection_tolerance)
        if abs(measure) <= policy.projection_tolerance:
            raise ReferenceConstraintError(f"Annotated axis is planar/degenerate: {atoms}")
        constraints.append({"kind": "axial_bond", "atoms": atoms, "reference": measure})

    # Coordination ligand identity uses WBO-only topology. Keep the existing
    # distance-filtered covalent graph above exclusively for nonmetal stereo.
    coordination_covalent = graph.copy()
    coordination_covalent.remove_edges_from(
        (i, j) for i, j in graph.edges if wbo[i, j] < policy.covalent_floor)
    centers = _coordination_centers(elements, graph, wbo, coordination_covalent, annotations)
    for center, sites in centers.items():
        constraints.append(_coordination_frame(elements, xyz, coordination_covalent, center, sites))
    return graph, constraints, skipped


def _indices(values, count, length):
    if (len(values) != length or any(type(i) is not int or not 0 <= i < count for i in values)
            or len(set(values)) != length):
        raise ReferenceConstraintError(f"Expected {length} distinct zero-based reference atom indices: {values}")
    return list(values)


def check_mapping(constraints, xyzP, mapping, policy=VerificationPolicy(), prediction_topology=None,
                  prediction_wbo=None):
    """Check fixed-map stereo and coarse ligand geometry, including collapse."""
    failures = []
    counts = {kind: 0 for kind in ("tetrahedral", "pyramidal", "double_bond", "axial_cumulene", "axial_bond", "coordination")}
    mapped = np.array([xyzP[mapping[i]] for i in range(len(mapping))])
    for constraint in constraints:
        kind = constraint["kind"]
        counts[kind] += 1
        if kind == "coordination":
            issue = _check_coordination(constraint, mapped, mapping, policy,
                                        prediction_topology, prediction_wbo)
            if issue:
                failures.append({"kind": kind, "center": constraint["center"], **issue})
            continue
        if kind == "tetrahedral":
            value, tolerance = _volume(mapped, constraint["atoms"]), policy.volume_tolerance
        elif kind == "pyramidal":
            value, tolerance = _orientation(mapped, constraint["center"], constraint["atoms"]), policy.volume_tolerance
        else:
            value = _axis_measure(mapped, constraint["atoms"], kind.startswith("axial"), policy.projection_tolerance)
            tolerance = policy.projection_tolerance
        if abs(value) <= tolerance or value * constraint["reference"] < 0:
            failures.append({"kind": kind, "atoms": constraint["atoms"],
                             "reason": "configuration_lost" if abs(value) <= tolerance else "configuration_inverted",
                             "reference": constraint["reference"], "prediction": value})
    return {"counts": counts, "failures": failures,
            "stereo_pass": not any(f["kind"] != "coordination" for f in failures),
            "geometry_pass": not any(f["kind"] == "coordination" for f in failures)}


def _stereo_atoms(constraints):
    """Reference atoms whose mapped positions decide a configuration."""
    atoms = set()
    for constraint in constraints:
        if constraint["kind"] != "coordination":
            atoms.update(constraint["atoms"])
            if constraint["kind"] == "pyramidal":
                atoms.add(constraint["center"])
    return sorted(atoms)


def _symmetry_generators(graph):
    """Generators of the reference bond graph's symmetries, keeping elements."""
    import pynauty
    colors = {}
    for atom in graph:
        colors.setdefault(graph.nodes[atom]["element"], set()).add(atom)
    generators = pynauty.autgrp(pynauty.Graph(
        len(graph), adjacency_dict={atom: sorted(graph[atom]) for atom in graph},
        vertex_coloring=[colors[element] for element in sorted(colors)]))[0]
    return [tuple(generator) for generator in generators]


def _symmetry_related(mapping, generators, atoms):
    """Other correspondences that differ from ``mapping`` by a reference symmetry.

    A connectivity mapping cannot tell symmetry-equivalent atoms apart, so each
    of these is as valid as the one MAPPA returned. Only the placement of
    ``atoms`` can change a stereo verdict; one correspondence is produced for
    each distinct placement, without listing the whole symmetry group.
    """
    identity = tuple(range(len(mapping)))
    placements = {tuple(identity[atom] for atom in atoms)}
    queue = [identity]
    for symmetry in queue:
        for generator in generators:
            image = tuple(generator[atom] for atom in symmetry)
            placement = tuple(image[atom] for atom in atoms)
            if placement not in placements:
                placements.add(placement)
                queue.append(image)
                yield {atom: mapping[image[atom]] for atom in identity}


def _ligand_roles(elements, xyz, wbo, anchors, policy):
    """Group intact covalent fragments by topology and their contacts to fixed anchors."""
    from collections import defaultdict
    import pynauty

    graph = nx.Graph()
    graph.add_nodes_from(i for i in range(len(elements)) if i not in anchors)
    graph.add_edges_from((i, j) for i, j in combinations(graph, 2)
                         if wbo[i, j] >= policy.covalent_floor)
    groups = defaultdict(list)
    for component in nx.connected_components(graph):
        atoms = sorted(component)
        indices = {a: j for j, a in enumerate(atoms)}
        contacts = wbo[np.ix_(atoms, anchors)]
        # Summing over an intact ligand retains distributed haptic contacts.
        attached = tuple(np.flatnonzero(contacts.sum(axis=0) >= policy.graph_floor))
        colors = defaultdict(set)
        for i, atom in enumerate(atoms):
            # Contact patterns distinguish different donor ends of a ligand.
            positive = tuple(k for k in attached if contacts[i, k] > 0)
            colors[elements[atom], positive].add(i)
        labels = sorted(colors)
        topology = pynauty.Graph(len(atoms),
            adjacency_dict={i: [indices[b] for b in graph[a]] for i, a in enumerate(atoms)},
            vertex_coloring=[colors[key] for key in labels])
        signature = (attached, tuple((key, len(colors[key])) for key in labels),
                     pynauty.certificate(topology))
        ordered = [atoms[i] for i in pynauty.canon_label(topology)]
        heavy = [a for a in atoms if elements[a] != "H"]
        centroid = xyz[heavy or atoms].mean(axis=0)
        distances = np.linalg.norm(xyz[list(anchors)] - centroid, axis=1)
        groups[signature].append((ordered, distances))
    return groups


def _same_ligand_role(proposed, ordered, anchor_contacts, wbo, policy):
    """Check the intact ligand, its internal edges and the anchored donor pattern."""
    if set(proposed) != set(ordered):
        return False
    return (np.array_equal(wbo[np.ix_(proposed, proposed)] >= policy.covalent_floor,
                           wbo[np.ix_(ordered, ordered)] >= policy.covalent_floor)
            and np.array_equal(wbo[np.ix_(proposed, anchor_contacts)] > 0,
                               wbo[np.ix_(ordered, anchor_contacts)] > 0))


def _coordination_alternatives(mapping, constraints, elementsR, xyzR, wboR,
                               elementsP, xyzP, wboP, policy, stereo_alternatives=()):
    """Realign equivalent ligands on the MAPPA metal scaffold, independently of angles."""
    from mappa.mappa_core.utils.bonds import is_metal_element
    from scipy.optimize import linear_sum_assignment

    frames = [f for f in constraints if f["kind"] == "coordination"]
    anchors = sorted({f["center"] for f in frames} |
                     {i for i, e in enumerate(elementsR) if is_metal_element(e)})
    ref = _ligand_roles(elementsR, xyzR, wboR, anchors, policy)
    pred = _ligand_roles(elementsP, xyzP, wboP, [mapping[i] for i in anchors], policy)
    if ref.keys() != pred.keys() or any(len(group) != len(pred[k]) for k, group in ref.items()):
        return

    canonical = {i: mapping[i] for i in anchors}
    preferred = canonical.copy()
    assignments = []
    for signature, group in ref.items():
        targets = pred[signature]
        # Fingerprints are indexed by the same anchored metals in both XYZs.
        # For a chain they separate terminal from internal ligands even when
        # an ionic metal has no stored WBO. No metal-distance cutoff is used.
        costs = [[np.linalg.norm(d - other) for _, other in targets] for _, d in group]
        if len(anchors) == 1:
            # No metal chain axis. Prefer the native whole-ligand assignment.
            costs = [[-len({mapping[i] for i in source}.intersection(target))
                      for target, _ in targets] for source, _ in group]
        rows, cols = linear_sum_assignment(costs)
        for a, b in zip(rows, cols):
            source, target = group[a][0], targets[b][0]
            paired = dict(zip(source, target))
            canonical.update(paired)
            # Keep the native intra-ligand map when it has the same role,
            # covalent topology and donor-contact pattern as this isomorphism.
            native = [mapping[i] for i in source]
            attached = [mapping[anchors[k]] for k in signature[0]]
            assignments.append((source, target, attached))
            if _same_ligand_role(native, target, attached, wboP, policy):
                preferred.update(zip(source, native))
            else:
                preferred.update(paired)
    def supported(candidate):
        return all(any(wboP[candidate[f["center"]], candidate[a]] > 0
                       for a in f["donor_pools"][atom])
                   for f in frames for site in f["sites"] for atom in site)

    for candidate in (preferred, canonical):
        if candidate != mapping and not (candidate is canonical and canonical == preferred):
            if supported(candidate):
                yield candidate

    # In a combined stereo and geometry failure, keep the existing stereo
    # symmetry candidates subject to the same metal/ligand role constraints.
    for candidate in stereo_alternatives:
        if candidate in (preferred, canonical) or any(candidate[i] != mapping[i] for i in anchors):
            continue
        if supported(candidate) and all(
            _same_ligand_role([candidate[i] for i in source], target, attached, wboP, policy)
            for source, target, attached in assignments
        ):
            yield candidate


def _bond_changes(mapping, wboR, wboP, elements, policy):
    from mappa import classify_bonds
    if set(mapping) != set(range(len(elements))) or set(mapping.values()) != set(range(len(elements))):
        raise VerificationUnresolved("MAPPA returned an incomplete atom mapping")
    broken, formed, _, _ = classify_bonds(
        mapping, wboR, wboP, dwbo_threshold=policy.bond_change,
        elements_R=elements, elements_P=[elements[i] for i in sorted(mapping, key=mapping.get)],
        fractional_bond_dwbo_threshold=policy.metal_bond_change)
    return len(broken), len(formed)


def _mappa_direction(problem, policy, direction, deadline):
    """Run one upstream search in its own direction, then decode if necessary."""
    from mappa import AAMProblem, AAMSearchConfig, EventDecodeConfig, decode_events, deduplicate, search_aam

    config = AAMSearchConfig(graph_floor=policy.graph_floor, cut_floor=policy.graph_floor,
        iso_tolerance=1.0, event_threshold=policy.bond_change,
        fractional_bond_event_threshold=policy.metal_bond_change, seed_count=policy.seed_count,
        branch_limit=policy.branch_limit, sweep_cuts=False)
    directed = problem if direction == 'forward' else AAMProblem(
        problem.product, problem.reactant, name=problem.name)
    n = len(problem.reactant.elements)

    def remaining():
        seconds = deadline - time.monotonic()
        if seconds <= 0:
            raise VerificationUnresolved('No case time remains for MAPPA event search')
        return seconds

    def witness(mapping):
        mapping = dict(mapping)
        if len(mapping) != n or len(set(mapping.values())) != n:
            return None
        ordered = mapping if direction == 'forward' else {b: a for a, b in mapping.items()}
        if _bond_changes(ordered, problem.reactant.wbo, problem.product.wbo,
                         problem.reactant.elements, policy) == (0, 0):
            return ordered
        return None

    remaining()
    aam = search_aam(directed, config, workers=1)
    catalogue = deduplicate(aam)
    report = dict(capped=bool(aam.graph.capped), families=len(catalogue.families),
                  incomplete_paths=catalogue.incomplete_paths, families_decoded=0,
                  unresolved_reasons=[], mapping=None, mapping_source=None)
    for family in catalogue.families:
        if (mapping := witness(family.mapping)) is not None:
            return dict(report, mapping=mapping, mapping_source='native_family_representative')
    if not catalogue.families:
        return report

    decoded = decode_events(catalogue, EventDecodeConfig(threshold=policy.bond_change,
        fractional_bond_threshold=policy.metal_bond_change, event_slack=0,
        fragment_seconds=remaining()))
    for family_id, partitions in enumerate(decoded.fragment_partitions):
        if len(catalogue.families[family_id].mapping) != n:
            continue
        report['families_decoded'] += 1
        for partition, _ in enumerate(partitions):
            for cut, _ in enumerate(decoded.cut_contexts[family_id][partition]):
                result = decoded.select(family_id, 0, partition=partition, cut=cut).find(seconds=remaining())
                if result.status == 'found':
                    if (mapping := witness(result.witness)) is not None:
                        return dict(report, mapping=mapping, mapping_source='native_zero_event_decoder')
                    report['unresolved_reasons'].append('model_zero_but_nonzero_physical_events')
                elif result.status != 'absent':
                    report['unresolved_reasons'].append('zero_event_query_' + result.status)
    return report


def _mappa_direction_worker(sender, endpoints, name, policy, direction, deadline):
    with sender:
        try:
            from mappa import AAMProblem, MolecularEndpoint
            problem = AAMProblem(*(MolecularEndpoint(*values) for values in endpoints), name=name)
            sender.send(('completed', _mappa_direction(problem, policy, direction, deadline)))
        except VerificationUnresolved as exc:
            sender.send(('timed_out', str(exc)))
        except Exception as exc:
            sender.send(('error', f'{type(exc).__name__}: {exc}'))


def _mappa_one_mapping(problem, policy, info):
    """Supervise both uncut native directions under the same case deadline.

    Fast forward cases retain the one-worker path. If forward has no witness
    after a short head start, start reverse without waiting on native code to
    return. A process boundary lets the parent stop a blocked native call.
    """
    import multiprocessing as mp
    from multiprocessing.connection import wait

    budget = info['wall_time_seconds']
    deadline = time.monotonic() + budget
    reverse_after = time.monotonic() + min(1.0, budget / 4)
    ctx = mp.get_context('fork' if 'fork' in mp.get_all_start_methods() else 'spawn')
    pending = {}
    children = []
    errors = []
    reverse_started = False
    endpoints = [(tuple(e.elements), e.coordinates, e.wbo) for e in
                 (problem.reactant, problem.product)]
    info.update(cut_sweep_enabled=False, direction_scheduling='staggered_native_processes')

    def start(direction):
        receiver, sender = ctx.Pipe(duplex=False)
        attempt = dict(direction=direction, sweep_cuts=False, capped=None, status='running')
        process = ctx.Process(target=_mappa_direction_worker,
                              args=(sender, endpoints, problem.name, policy, direction, deadline))
        try:
            process.start()
        except BaseException:
            receiver.close()
            raise
        finally:
            sender.close()
        children.append((process, receiver))
        pending[receiver] = attempt
        info['attempts'].append(attempt)

    try:
        start('forward')
        while pending or not reverse_started:
            now = time.monotonic()
            if now >= deadline:
                break
            if not reverse_started and (not pending or now >= reverse_after):
                start('reverse')
                reverse_started = True
            next_wakeup = deadline if reverse_started else min(reverse_after, deadline)
            ready = set(wait(pending, timeout=max(0., next_wakeup - time.monotonic())))
            # If both results are ready together, keep forward precedence.
            for receiver in tuple(pending):
                if receiver not in ready:
                    continue
                attempt = pending.pop(receiver)
                try:
                    status, report = receiver.recv()
                except EOFError:
                    status, report = 'error', 'native direction worker exited without a result'
                attempt['status'] = status
                if status != 'completed':
                    attempt['error'] = report
                    if status == 'error':
                        errors.append(f"{attempt['direction']}: {report}")
                    continue
                attempt['capped'] = report['capped']
                info['families'] += report['families']
                info['incomplete_paths'] += report['incomplete_paths']
                info['families_decoded'] += report['families_decoded']
                info['decode_unresolved_reasons'].extend(report['unresolved_reasons'])
                if report['mapping'] is not None:
                    for peer in pending.values():
                        peer['status'] = 'cancelled_after_witness'
                    source = report['mapping_source']
                    info.update(event_class_id='directly_validated_native_zero_event_witness',
                                supporting_families=1, decode_complete=False,
                                mapping_source=source, mapping_direction=attempt['direction'],
                                event_decoding_status=('unneeded_after_native_zero_event_mapping'
                                    if source == 'native_family_representative' else 'zero_event_witness_found'))
                    return report['mapping']
        for attempt in pending.values():
            attempt['status'] = 'timed_out'
        if not reverse_started:
            info['attempts'].append(dict(direction='reverse', sweep_cuts=False,
                                         capped=None, status='timed_out'))
        if any(a['status'] == 'timed_out' for a in info['attempts']):
            info.update(failure_stage='connectivity', connectivity_failure_reason='native_direction_timeout',
                        event_decoding_status='incomplete', decode_complete=False)
            raise VerificationUnresolved('A native MAPPA direction timed out without a zero-event mapping; no connectivity verdict')
        if errors:
            raise RuntimeError('Native MAPPA direction failed: ' + '; '.join(errors))
        info['decode_complete'] = not info['decode_unresolved_reasons']
        info['event_decoding_status'] = ('incomplete' if not info['decode_complete']
            else 'complete' if info['families'] else 'not_needed_no_families')
        return None
    finally:
        # Workers never create descendants (upstream workers=1).
        for process, receiver in children:
            receiver.close()
            if process.is_alive():
                process.kill()
            process.join()
            process.close()


def verify_arrays(elementsR, xyzR, wboR, elementsP, xyzP, wboP, *,
                  policy=VerificationPolicy(), annotations=None, wall_time_seconds=300.):
    """MAPPA connectivity, then coordinate checks on its mapping.

    The caller enforces the whole-case wall time. MAPPA decides connectivity
    and returns one correspondence. Stereo failures can retry reference graph
    symmetries. Geometry failures can retry mappings that preserve metal and
    ligand roles. Each accepted mapping passes every coordinate check and
    has zero native bond events.
    """
    from collections import Counter
    from mappa import AAMProblem, MolecularEndpoint
    if not math.isfinite(wall_time_seconds) or wall_time_seconds <= 0:
        raise ValueError('wall_time_seconds must be finite and positive')
    record = {'verification': provenance(policy), 'aam_pass': False,
              'stereo_pass': None, 'geometry_pass': None, 'overall_pass': False}
    xyzR, xyzP, wboR, wboP = map(lambda x: np.asarray(x, dtype=float), (xyzR, xyzP, wboR, wboP))
    for elements, xyz, wbo in ((elementsR, xyzR, wboR), (elementsP, xyzP, wboP)):
        n = len(elements)
        if xyz.shape != (n, 3) or wbo.shape != (n, n) or not np.isfinite(xyz).all() or not np.isfinite(wbo).all():
            raise ValueError('Expected finite (N,3) coordinates and (N,N) WBO matrices')
    if Counter(elementsR) != Counter(elementsP):
        return {**record, 'flag': 'wrong_mol', 'error': 'element composition differs'}
    info = dict(mode='upstream_single_mapping', attempts=[], event_window=0,
                event_threshold=policy.bond_change, metal_event_threshold=policy.metal_bond_change,
                families=0, families_decoded=0, incomplete_paths=0, decode_complete=True,
                decode_unresolved_reasons=[], upstream_coordinate_selection=False,
                mapping_selection='first_upstream_zero_event_candidate',
                wall_time_seconds=wall_time_seconds, timeout_authority='caller_whole_case_watchdog',
                mapping_changed_by_stereo=False, mapping_changed_by_coordination=False,
                coordination_retry_attempted=False, coordinate_checks=0,
                stereo_decision_scope='MAPPA_correspondence_and_reference_symmetry',
                coordination_decision_scope='reference_center_first_sphere_angle_profiles')
    record['mappa'] = info
    started = time.monotonic()
    try:
        problem = AAMProblem(MolecularEndpoint(elementsR, xyzR, wboR),
                             MolecularEndpoint(elementsP, xyzP, wboP), name='verification')
        mapping = _mappa_one_mapping(problem, policy, info)
        if mapping is None:
            info['failure_stage'] = 'connectivity'
            if not info['decode_complete']:
                raise VerificationUnresolved('MAPPA zero-event decoding did not finish; no connectivity verdict')
            if any(attempt['capped'] for attempt in info['attempts']) or info['incomplete_paths']:
                info['connectivity_failure_reason'] = 'incomplete_search_without_zero_event_mapping'
                raise VerificationUnresolved(
                    'MAPPA search was truncated or retained incomplete paths without a zero-event mapping; '
                    'no connectivity verdict')
            info['connectivity_decision_scope'] = 'configured_MAPPA_search_result'
            info['connectivity_failure_reason'] = (
                'no_zero_event_mapping_in_retained_families' if info['families']
                else 'no_complete_mapping_returned')
            return {**record, 'flag': 'wrong_mol', 'n_broken': None, 'n_formed': None,
                    'error': 'Configured MAPPA search returned no complete zero-event mapping'}
        broken, formed = _bond_changes(mapping, wboR, wboP, elementsR, policy)
        if broken or formed:
            info['failure_stage'] = 'connectivity'
            info['connectivity_failure_reason'] = 'nonzero_bond_events_on_selected_mapping'
            return {**record, 'flag': 'wrong_mol', 'n_broken': broken, 'n_formed': formed,
                    'mapping': [mapping[i] for i in range(len(mapping))],
                    'error': 'Selected complete mapping has nonzero WBO bond events'}
        record.update(aam_pass=True, n_broken=0, n_formed=0)
        graph, constraints, skipped = reference_constraints(elementsR, xyzR, wboR, policy, annotations)
        checked = check_mapping(constraints, xyzP, mapping, policy, None, wboP)
        info['coordinate_checks'] = 1
        stereo_candidates = ()
        if not checked['stereo_pass']:
            stereo_candidates = _symmetry_related(mapping, _symmetry_generators(graph), _stereo_atoms(constraints))
        retry_geometry = not checked['geometry_pass']
        if retry_geometry:
            info['coordination_retry_attempted'] = True
            candidates = _coordination_alternatives(mapping, constraints, elementsR, xyzR, wboR,
                                                     elementsP, xyzP, wboP, policy, stereo_candidates)
        else:
            candidates = stereo_candidates
        for candidate in candidates:
            info['coordinate_checks'] += 1
            retried = check_mapping(constraints, xyzP, candidate, policy, None, wboP)
            if (retried['stereo_pass'] and retried['geometry_pass']
                    and _bond_changes(candidate, wboR, wboP, elementsR, policy) == (0, 0)):
                mapping, checked = candidate, retried
                info['mapping_changed_by_coordination' if retry_geometry else 'mapping_changed_by_stereo'] = True
                break
        return _finish(record, checked, mapping, skipped, info['coordinate_checks'])
    except VerificationUnresolved as exc:
        exc.verification_record = record
        raise
    finally:
        info['seconds'] = round(time.monotonic() - started, 6)


def _finish(record, checked, mapping, skipped, mappings_checked):
    record.update(checked)
    record.update(mapping=[mapping[i] for i in range(len(mapping))],
                  reference_skipped=skipped, mappings_checked=mappings_checked,
                  stereo_centres=checked["counts"]["tetrahedral"] + checked["counts"]["pyramidal"],
                  stereo_inverted=sum(f["reason"] == "configuration_inverted" and f["kind"] in {"tetrahedral", "pyramidal"}
                                      for f in checked["failures"]),
                  stereo_inverted_total=sum(f["reason"] == "configuration_inverted" for f in checked["failures"]),
                  stereo_lost=sum(f["reason"] == "configuration_lost" for f in checked["failures"]))
    record["overall_pass"] = checked["stereo_pass"] and checked["geometry_pass"]
    record["flag"] = "ok" if record["overall_pass"] else "wrong_stereo" if not checked["stereo_pass"] else "wrong_geometry"
    return record
