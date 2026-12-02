# Coordinate verification

The verifier uses GFN2-xTB Wiberg bond orders evaluated on the submitted and reference coordinates. MAPPA checks for a complete correspondence with zero bond-change events. The WBO change thresholds are 0.75 for ordinary bonds and 0.50 for bonds involving metals or MAPPA’s designated multicentre elements. The two mapping directions share the case deadline. MAPPA uses three seeds, a branch limit of 10,000, and an isomorphism tolerance of 1.0, with cut sweep disabled.

The coordinate checks compare supported tetrahedral, pyramidal, double-bond and axial configurations, including loss of configuration. Symmetry-equivalent correspondences are considered. A metal contact does not supply a fourth neighbour for inferred carbon chirality. Drawing-specific unspecified centres are recorded in [the stereo annotations](../data/stereo_constraints.json).

The coordination check compares reference ligand sites and inter-site angles. The metal-site loss tolerance is 0.50 in WBO change. The angle tolerances are 20° RMS and 60° for the largest individual deviation. See the [machine-readable policy](verification_policy.json).

To score a saved run, use `python -m benchmark verify --run work/my-run`. For one structure, use `python -m benchmark verify-xyz --reference data/xyz/NAME.xyz --prediction answer.xyz --work-dir work/pair`. The [setup instructions](../README.md) cover the pinned MAPPA dependency and xTB installation.
