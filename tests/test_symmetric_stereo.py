"""Released answers that fix how the verifier treats symmetric molecules.

Each case scores a deposited answer against its reference with the complete
pipeline: xTB bond orders, the pinned MAPPA and the coordinate checks. Run
`python -m pytest tests` from the repository root in the benchmark environment.
"""
from pathlib import Path

import pytest

from benchmark.score import verify_case

ROOT = Path(__file__).resolve().parent.parent

# Correct structures that v18 scored `wrong_stereo`. The first MAPPA
# correspondence is related to a passing one by a symmetry of the reference,
# one answer for each of the 19 molecules where this occurs.
CORRECT_UNDER_A_SYMMETRY = [
    ("shot_mor41_ED26", "claude-opus-5"),
    ("shot_om_BJOC_12_13_3hh", "claude-fable-5-1"),
    ("shot_om_BJOC_12_13_3ht", "claude-opus-5"),
    ("shot_om_PMC11894599_10", "claude-opus-5"),
    ("shot_om_PMC11894599_11", "gpt-6-astra"),
    ("shot_om_PMC11894599_11a", "gpt-6-astra"),
    ("shot_om_PMC11894599_13a", "claude-opus-5"),
    ("shot_om_PMC11894599_viiiir", "claude-fable-5-1"),
    ("shot_om_PMC11894599_xiiir", "gpt-6.1-sol"),
    ("shot_om_PMC12690572_2a", "claude-fable-5-1"),
    ("shot_om_PMC12690572_2b", "claude-fable-5-1"),
    ("shot_om_PMC13418093_fulvenech4", "claude-fable-5-1"),
    ("shot_om_PMC13580183_5meso", "claude-fable-5-1"),
    ("shot_om_PMC13580183_a2", "claude-opus-5"),
    ("shot_paper9_33", "claude-opus-5"),
    ("shot_paper9_39_endo", "gpt-6-astra"),
    ("shot_paper9_47a", "claude-fable-5-1"),
    ("shot_rost61_m131", "claude-opus-5"),
    ("vsepr_tierC_trigonal_planar_YOSSII", "claude-fable-5-1"),
]

# Real stereo errors, with the number of correspondences that must be examined
# before the answer is rejected. The last molecule has no symmetry to try.
WRONG_UNDER_EVERY_SYMMETRY = [
    ("shot_om_PMC11894599_10", "claude-fable-5-1", 1),
    ("shot_om_PMC12869483_4", "claude-fable-5-1", 4),
    ("shot_om_PMC13580183_5ssrr", "qwen3.8-max", 2),
    ("np_alkaloid_251f", "claude-fable-5-1", 1),
]


def score(name, model, work):
    answer = ROOT / "results/latest/paper" / model / "answers" / f"{name}.xyz"
    return verify_case(ROOT / "data/xyz" / f"{name}.xyz", answer, work)


@pytest.mark.parametrize("name, model", CORRECT_UNDER_A_SYMMETRY)
def test_correct_structure_passes_under_a_symmetry_related_correspondence(name, model, tmp_path):
    row = score(name, model, tmp_path)
    assert row["flag"] == "ok"
    assert row["mappa"]["mapping_changed_by_stereo"] == (row["mappings_checked"] > 1)
    assert (row["n_broken"], row["n_formed"]) == (0, 0)


@pytest.mark.parametrize("name, model, examined", WRONG_UNDER_EVERY_SYMMETRY)
def test_stereo_error_fails_under_every_symmetry_related_correspondence(name, model, examined, tmp_path):
    row = score(name, model, tmp_path)
    assert row["flag"] == "wrong_stereo"
    assert row["mappings_checked"] == examined
    assert not row["mappa"]["mapping_changed_by_stereo"]


def test_first_correspondence_is_kept_when_it_passes(tmp_path):
    row = score("shot_mor41_ED26", "claude-opus-5", tmp_path)
    assert row["flag"] == "ok"
    assert row["mappings_checked"] == 1
    assert not row["mappa"]["mapping_changed_by_stereo"]


def test_symmetric_answer_passes_with_an_alternative_correspondence(tmp_path):
    row = score("shot_paper9_33", "claude-fable-5-1", tmp_path)
    assert row["flag"] == "ok"
    assert row["mappings_checked"] > 1
    assert row["mappa"]["mapping_changed_by_stereo"]
