# Coordinate verification v31

The single-case path is `pipeline.verify_one` -> `structure_verifier.verify_arrays`.
The archived batch path is `verify_existing_isolated` ->
`verify_existing_results.work` -> `structure_verifier.verify_arrays`:

1. Obtain GT and prediction WBOs from the existing xTB GFN2 single-point stage,
   or trusted cached arrays. Submitted coordinates are not optimized.
2. Call unchanged upstream MAPPA and select one complete zero-event atom mapping.
3. Use that mapping for the existing tetrahedral/pyramidal, E/Z, axial and
   configuration-loss checks and the coarse ligand-geometry gate.
4. If stereo fails, generate symmetry-related correspondences using nauty on
   the element-labelled reference graph at WBO >= 0.15. Test one correspondence
   per distinct placement of the atoms used in the stereo checks. Accept an
   alternative only if it has zero bond events and passes both coordinate gates.

For a geometry failure, keep the MAPPA correspondence of all metals and
selected central atoms. Remove these anchors and identify intact ligand
components at the existing covalent WBO floor. Match components by labelled
graph isomorphism, the set of attached anchors (summed ligand WBO at least
the graph floor) and the per-atom pattern of positive WBOs to those anchors.
For repeated equivalent ligands on multiple anchors, choose a one-to-one
assignment minimizing differences between ligand-centroid distances to
the corresponding anchors. Distances rank alternative placements only.
Try the native intra-ligand assignment when compatible and a canonical
isomorphism. Each original angle donor needs a positive stored WBO to the
mapped centre, allowing its existing equivalent-terminal donor pool. Any
stereo symmetry retries in a combined failure must respect these same roles.
Every accepted alternative passes the original stereo and angle checks and
the native zero-bond-event classifier. This recovery tests a restricted set
of mappings. The result records `coordination_retry_attempted` and
`mapping_changed_by_coordination`.

The v19 implementation comes from MolDraft-data commit
`49c97b31b6bfef37c41a1316cb6ba2296ef8e339`. The paper results in `results/latest/paper/` use the verifier described here.

The verifier keeps the upstream MAPPA pin at
`f7196c0baf2e6e151f64bd8aa79025217e350009`: seed_count=3,
branch_limit=10000, iso_tolerance=1.0, graph/cut floors=0.15, ordinary and fractional-bond WBO event
thresholds=0.75 and 0.5, respectively (the latter covers metals and
three-centre-bonding main-group elements). Cut sweep is disabled (`sweep_cuts=False`), including fallback:
the verifier starts the forward direction first. If no witness returns after a
head start of one second or one quarter of a shorter case budget, it starts
reverse in a separate process. Reverse also starts immediately if forward
finishes without a witness. Both share the same case deadline, and the first
validated witness lets the verifier stop any still-running direction. It never calls
`search_aam_checkpoints`. A complete native zero-event representative is
sufficient; unused families need not be decoded. Otherwise upstream zero-event
decoding searches the returned families. Only a complete concrete witness
with zero events under MAPPA’s raw WBO classifier is accepted. The uncut call uses the unchanged
upstream default execution backend. Results record `cut_sweep_enabled=False`.
Partial search paths and the configured branch cap do not veto a verdict when
a complete zero-event mapping has been found. When no such mapping is found,
a capped search or retained incomplete path yields `verification_unresolved`,
not `wrong_mol`: search truncation is not evidence of a molecular mismatch.
If a direction exceeds the shared deadline and neither direction produced a
witness, the verdict is also unresolved.
Decoder completion is read from its per-family reports rather than the
global catalogue-completeness flag, which also counts partial search paths.
The actual `search_aam` / `decode_events` calls do not certify coordination
geometry; the ligand gate below belongs to MolDraft.

The v14 branch cap permits native growth through temporary ambiguity before
later constraints reduce the candidate set. On the six previously rejected
answers for `shot_om_PMC12820928_14c`, growth peaked at 384 live candidates and
ended with 128 per seed. A cap of 200 discarded those incomplete fragments;
512 recovered a zero-event mapping and passed the unchanged coordinate gates
for all six, without needing cut sweep. This is a regression result for these
cases, not a guarantee that every correct molecule finishes within 300 seconds.

The symmetry retry composes a reference-graph automorphism with the mapping
already returned by MAPPA. It runs only after the initial stereo check fails.

## Stereo checks

- R/S-related tetrahedral configuration: four distinguishable substituent graph
  classes, signed normalized volume, tolerance 0.02. This compares configuration
  with GT; it is not a new CIP-label naming implementation. Metal contacts do
  not count as substituents for automatically inferred carbon and nitrogen
  tetrahedral frames. They remain in the
  graphs used for MAPPA and coordination geometry.
- Distinguishable P/As/S/Se pyramidal frames retain their orientation check.
- Double-bond E/Z and cumulene/allene axes: WBO double-bond floor 1.5, endpoint
  projection tolerance 0.10; aromatic and small-ring exclusions retained.
  A guanidine C=N (the carbon has three nitrogen neighbours) is only checked
  for E/Z when included in a curated `double_bonds` annotation.
- Curated single-bond axes require `axial_bonds` or `axial_frames` annotations.
- A defined GT configuration that flattens/degenerates in the prediction fails
  as configuration loss. Exchanging equivalent H does not define a new chiral
  configuration. Undefined GT frames are not imposed.
- A centre whose configuration is unspecified in the 2D input can be marked
  in `unspecified_tetrahedral_centers`. This excludes only that centre, not
  other stereocentres or coordination checks in the molecule.

The covalent graph floor remains 0.4. Annotations use zero-based GT indices,
e.g. `{"axial_bonds": [[10,11]], "axial_frames": [[20,23,19,24]], "double_bonds": [[4,5]]}`.
They are supplied through `case['stereo_constraints']`, CLI `--constraints`, or
batch `--stereo-constraints`. Freely rotating unannotated axes are not frozen.
The standard local dataset bundles a private `stereo_constraints.json`.
Batch verification loads it from the indexed dataset unless an explicit
annotation file is provided. Archived runs using the working dataset pin these
annotations in their task manifest. The verifier does not read stereobonds from
the image, so missing marks are curated rather than inferred from XYZ.

## Coarse coordination-ligand check

The coordination gate uses WBO-defined reference sites without a distance cutoff.
It does not rebuild a hard
prediction coordination number and reject merely because a secondary contact
crossed the 0.15 graph floor. MAPPA still owns the bond-event decision, including
new bonds, with ordinary/fractional-bond thresholds of 0.75/0.5.

Reference donors require WBO >= 0.15, regardless of their distance. Adjacent non-H,
nonmetal donors connected by a WBO-defined covalent edge with WBO >= 1.1 form a haptic
site. Metal bridges and ordinary single P--N/P--C connections do not merge
separate donor positions. These are operational perception rules, not a
universal definition of coordination or hapticity.

Centre selection uses the reference WBO graph. A supported main-group atom
(within the p-block metals, B, Si, Ge, P, As, Sb, S, Se and Te) directly
attached to at least two metals and with at least three distinct sites is an
angle vertex. Its attached metal can then serve as a peripheral site if the
metal has only two sites: the main-group centre and one terminal ligand site.
Haptic donors are grouped before counting sites. Metals with additional sites
or metal bridges retain their own angles under this rule.
The existing default for a p-block metal bound to just one d/f-block metal
treats it as that metal's donor. A reference can explicitly specify the full
list in `coordination_centers` (zero-based atom indices, with at least two
direct sites per selected centre). The reference graph provides a heuristic
assignment when no drawing-based annotation is available.

Angle vectors use mapped directly coordinating atoms, or the centroid of the
directly coordinating atoms of a haptic site. A collapsed direction gives an
undefined angle and fails geometry. MAPPA handles bond formation and loss.
MolDraft applies no independent site-occupancy or donor-loss threshold.

Equivalent terminal atoms attached to the same nonmetal atom after removing
the tested center can preserve one occupied donor position (e.g. the two O
on SO2). The supported donor is selected by WBO, retaining the mapped reference
donor on an exact tie, never by distance or an angle fit. Two already occupied
equivalent atoms remain two required positions
and cannot reuse one atom. This local site interpretation does not change the
atom correspondence or any R/S, E/Z, axial or configuration-loss frame.

Coordination haptic grouping, terminal-donor equivalence and chemical site-pair
classes use a separate WBO-only ligand topology (covalent floor 0.4), so a
distance cutoff cannot indirectly split or merge these sites or classes.
The distance-filtered covalent graph is unchanged. The carbon, nitrogen and guanidine
exclusions apply when constructing stereo frames, not when building that graph
or the separate coordination topology.

Instead of comparing an angle matrix by atom-index position, the gate compares
**sorted angle profiles within chemical site-pair classes**:

- A site's type is the multiset of its donor atoms' graph-refinement colors
  after removing the current coordination center and its incident edges.
  This prevents unequal center--donor WBOs across the 0.4 covalent floor from
  splitting chemically equivalent ligands into different types. Other atoms
  retain their chemical context. MAPPA still supplies atom/ligand identity.
- Pair classes distinguish donor/site types. Angles between Cl/Cl, N/N, and
  Cl/N are not pooled together, so a cis/trans change cannot disappear through
  sorting the entire angle list.
- Pair classes also distinguish sites on one connected ligand from sites on
  separate ligands. Components are found after removing metals and the current
  center. Chelate bite angles are not pooled with interligand angles.
- Only values inside the same class are sorted. There is no permutation search
  or new full-molecule correspondence. Equivalent ligand relabeling therefore
  does not create angle differences merely through a different valid MAPPA map.

The default gross-error gate rejects when profile RMS deviation exceeds
**30 degrees**, or the maximum profile deviation exceeds **60 degrees**.

For a four-site reference, two disjoint angles of at least 150 degrees and
four other angles within 30 degrees of 90 define an approximately square-planar
arrangement. The prediction must preserve two disjoint trans angles of at
least 150 degrees in one correspondence. Equivalent site permutations are
allowed only when they preserve all six chemical pair classes, including
chelate bite relationships. The verifier records the two reference and predicted
angles when this check fails. This rule also applies during geometry mapping retries.

These are operational screening tolerances. Even different ideal shapes can
fall inside them when chemically equivalent ligands have similar angle profiles.

This is a conservative geometry screen. Sorted profiles are not a proof that
one spatial correspondence satisfies every angle simultaneously, and graph
refinement does not prove exact ligand isomorphism. The gate does not establish
all coordination stereoisomers. In particular, angles do not distinguish general
metal Delta/Lambda enantiomers. That missing coverage is explicitly retained as
an expected-failure regression, not counted as a successful chirality check.
The unsupported metal-chirality requirement does not change R/S, E/Z or axial
checks already provided for the defined nonmetal frames.

`mappa.stereo_decision_scope='MAPPA_correspondence_and_reference_symmetry'`
identifies the stereo policy. `mappa.mapping_changed_by_stereo` reports whether
the verifier accepted a symmetry-related correspondence, and
`mappa.coordinate_checks` and `mappings_checked` record how many it tested.

Contacts below the MAPPA event threshold can pass connectivity. The reference
WBO floor defines which directions enter the separate angle comparison.

## Time limit and validation

The isolated batch runner enforces the caller-selected whole-case limit (300
seconds by default; 900 for the requested retries) with an external process
watchdog, including startup, WBO loading/calculation and verification. It does
not call `pipeline.verify_one` or inherit that entry point's alarm. This is the
batch worker's only wall-time guard. The standalone `verify_structure.py`
entry point accepts `--timeout`; its alarm covers MAPPA and coordinate checks
after obtaining WBOs. There are no MolDraft matching-node,
matching-time or audit budgets. The updated native decoder's required finite search budget is derived from
the time remaining in the whole case.
No per-process memory or address-space limit is imposed. Slurm allocates the
requested node memory; the only verifier execution cutoff is the explicitly
selected whole-case wall time.

Benchmark scoring has exactly two outcomes: pass and fail. Whole-case timeouts,
MAPPA searches without the required zero-event mapping, and xTB failures all
count as fail and remain in the complete denominator. Their original diagnostic
flags are retained as failure reasons, not a third scoring outcome.

Local checks:

```bash
python -m pip install -r structure_2d_to_3d/requirements-verifier.txt
# Build the native engine using the pinned MAPPA checkout’s CLI guide.
python -m pytest -q structure_2d_to_3d/test_structure_verifier.py structure_2d_to_3d/test_pipeline.py
```

The octahedral-chelate reordered positive control, previously rejected by
indexwise angles, is now checked alongside random equivalent-ligand reorderings,
rigid motion, mild distortion, retained chelation, and severe geometry changes.
General metal Delta/Lambda chirality remains a separately visible missing feature.
Historical GTs, answers, WBO caches and scores are not overwritten.

The v13 call-path audit is recorded in
`runs/verification_call_path_audit_20261024/REPORT.md`. All 1,866 available saved
MAPPA mappings retained their coordinate verdicts on replay; the maximum measured
reference-perception plus prediction-graph plus coordinate-check time was 0.565
seconds. Three paired backend checks retained their verdicts with approximately
2–9% lower whole-case time; this small sample does not establish performance on
the 900-second timeout cases. Archived v12 runs retain their frozen sources.

## Full archived campaign

There is one maintained batch entry point. Preparation freezes inputs and source;
the isolated runner handles execution and resumption of missing records; the
reporter checks integrity and writes the final report. There is no automatic
longer-budget retry or second process-pool runner.

```bash
python structure_2d_to_3d/verify_existing_results.py prepare --output /absolute/new/run
VERIFICATION_OUT=/absolute/new/run sbatch structure_2d_to_3d/slurm/verify_existing_2700.sbatch
```

To verify the nine main runs and the matching PNG/bash ablation together, add
`--ablation-run /absolute/path/to/ablation300_gpt61sol_png_bash_20261015` to
preparation. The ablation's `eval/comparison.csv` supplies its saved session IDs;
all 300 molecule names must agree with the main set and use the same GT.
Run-local case IDs are preserved and checked against the ablation's own
evaluation/session index. The same 150-worker
runner then checks 3000 tasks. `main/verification.json` and
`ablation/verification.json` separately contain the 2700 and 300 results.

The full campaign uses 150 workers on six nodes (25 per node), 300 seconds per
case, with no per-process memory cap. Existing GTs,
answers and trusted successful WBO caches are reused; all new results are written
under the new run directory. Missing answers retain their own rows.
