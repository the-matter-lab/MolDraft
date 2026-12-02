"""Validate the deposited MolDraft data, scores, versions, and file hashes."""
from pathlib import Path
from collections import Counter
import csv
import hashlib
import json

ROOT = Path(__file__).resolve().parent.parent


def is_payload(path):
    relative = path.relative_to(ROOT)
    return (path.is_file() and path.name != "checksums.sha256"
            and not {".git", "__pycache__", ".pytest_cache", ".venv", "work"}.intersection(relative.parts)
            and path.name != ".env" and not path.name.startswith(".env."))


def load(path):
    return json.loads((ROOT / path).read_text())


def table(path):
    with (ROOT / path).open(newline="") as handle:
        return list(csv.DictReader(handle))


def passed(row):
    return bool(row["overall_pass"]) and not row["verifier_error"]


checksums = {}
for line in (ROOT / "checksums.sha256").read_text().splitlines():
    expected, name = line.split("  ", 1)
    assert name not in checksums, name
    path = ROOT / name
    assert path.resolve().is_relative_to(ROOT.resolve()), name
    assert path.is_file(), name
    assert hashlib.sha256(path.read_bytes()).hexdigest() == expected, name
    checksums[name] = expected
payload = {path.relative_to(ROOT).as_posix() for path in ROOT.rglob("*") if is_payload(path)}
assert set(checksums) == payload, "Checksum coverage does not match the deposited files"

release = load("release.json")
index = table("data/index.csv")
names = {row["id"] for row in index}
assert len(names) == len(index) == release["molecules"] == 300
assert Counter(row["category"] for row in index) == {
    "VSEPR-curated": 59, "natural-product": 70, "literature": 171}
assert len(list((ROOT / "data/png").glob("*.png"))) == 300
assert len(list((ROOT / "data/xyz").glob("*.xyz"))) == 300
for row in index:
    assert (ROOT / "data" / row["image"]).is_file()
    lines = (ROOT / "data" / row["reference"]).read_text().splitlines()
    assert int(lines[0]) == int(row["total_atoms"])
    assert len(lines[2:2 + int(lines[0])]) == int(lines[0])

latest = load(release["latest_results"]["manifest"])
policy = load("benchmark/verification_policy.json")
assert latest["verifier"] == policy["verifier"]
assert latest["verifier"]["schema"] == release["current_verifier_version"]
assert checksums[latest["verifier_source"]["path"]] == latest["verifier_source"]["sha256"]
combined = table("results/latest/per_case.csv")
pools = []
lookup = {}
for group, expected in [("paper", 3000), ("additional", 900)]:
    pool = table(f"results/latest/{group}/per_case.csv")
    assert len(pool) == expected
    pools.extend(pool)
for model, entry in latest["models"].items():
    payload = load(entry["path"])
    rows = payload["rows"]
    assert len(rows) == 300 and {r["name"] for r in rows} == names
    assert entry["passed"] == payload["n_pass"] == sum(passed(r) for r in rows)
    assert payload["verifier"] == latest["verifier"]
    for r in rows:
        assert r["model"] == model and checksums[r["reference_path"]] == r["reference_sha256"]
        assert checksums.get(r["answer_path"]) == r["answer_sha256"]
        lookup[model, r["name"]] = r
assert len(combined) == len(lookup) == len(pools) == 3900
assert {(r["model"], r["name"]) for r in combined} == set(lookup)
assert sorted(pools,key=lambda r:(r["model"],r["name"])) == sorted(combined,key=lambda r:(r["model"],r["name"]))
for row in combined:
    expected = lookup[row["model"], row["name"]]
    assert all(row[k] == ("" if expected[k] is None else str(expected[k])) for k in row)
assert sum(passed(r) for r in lookup.values()) == latest["n_pass"]
print("Verified current references, submitted answers and all 3,900 released outcomes.")
