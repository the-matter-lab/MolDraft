# MolDraft verifier

`structure_verifier.py` is the current verifier, v19. The 2,700 main and 300
ablation records were scored with v18, which remains in this repository's history.
v19 differs in one rule, described under "Symmetric molecules" below; it can
turn a v18 `wrong_stereo` verdict into a pass and changes no other verdict.
Install `requirements-current.txt` in Python 3.12, with
xTB 6.7.1 available separately for GFN2 single points. MAPPA is unmodified.

Compute GT and prediction WBO matrices at the reference charge/spin without
optimizing either submitted geometry. Supply each `(elements, coordinates, wbo)`
triple to `structure_verifier.verify_arrays`; the matrix interface uses Angstrom
coordinates. The campaign enforces a 300-second whole-case process watchdog;
the library caller must supply this outer guard when reproducing that policy.

The packaged command `python -m benchmark verify --run work/<run>` applies the
watchdog to both xTB single points and the structure comparison. Use
`python -m benchmark verify-xyz --help` to score a single XYZ pair.

The unchanged native MAPPA search uses 3 seeds, branch cap 10000, iso tolerance
1, graph/cut floor 0.15, ordinary/metal WBO-change thresholds 0.5/0.3 and no cut
sweep. One native zero-event correspondence is taken for the coordinate checks:
R/S-related configuration, E/Z, supported axes and configuration loss.

## Symmetric molecules

A connectivity mapping cannot tell symmetry-equivalent atoms apart. When a
molecule has equivalent stereocentres of opposite handedness, as in a meso
compound or a metal-bound cyclooctadiene, MAPPA may return the mirror-related
correspondence, under which a correct structure looks inverted. If the first
correspondence fails a stereo check, v19 therefore tries the correspondences
related to it by a symmetry of the reference bond graph (WBO>=0.15, elements
kept). It accepts one that has zero bond events and passes every coordinate
check. An answer fails stereo only when none of them passes. The record keeps
the number of correspondences checked and whether the accepted one differs
from MAPPA's.

`tests/test_symmetric_stereo.py` scores released answers that fix this
behaviour. Run `python -m pytest tests` from the repository root in the
benchmark environment.

Coordination reference contacts require WBO>=0.15, without a bond-length cutoff.
Adjacent non-H, nonmetal donors connected in a separate WBO-only covalent
subgraph (floor 0.4) with mutual WBO>=1.1 form one haptic site. Metal bridges
and ordinary single donor--donor bonds do not merge separate positions.
Prediction retention requires WBO>=0.10 for at least one donor of each reference
site. Equivalent terminal donors attached to the same nonmetal atom can retain
one occupied position; selection uses WBO and keeps the mapped reference donor
on an exact tie. Distance and angle fitting do not select a replacement donor.
No absolute, radius-based or reference-relative distance cutoff enters the
coordination check. Coordinates supply site directions and angles; the existing
noncoordination stereo graph remains unchanged.
Angles are compared within chemical site-pair classes, with chelate and
interligand angles separated. RMS>20 degrees OR maximum deviation>60 degrees
fails, including values just over the cutoffs. These are coarse operational
tolerances; general metal Delta/Lambda chirality is not claimed.

Scores have only pass and fail. Timeouts, no required MAPPA correspondence and
xTB failures are fail, with raw diagnostic flags retained as failure reasons.
Every main-model or ablation rate has denominator 300. The settings of the
released v18 records are in `verification_policy.json`; each verification
record carries its own. Reference and answer
hashes are included in the answer indices and verdict records.
