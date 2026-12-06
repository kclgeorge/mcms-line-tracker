import random
import shutil
import subprocess
import sys
from functools import lru_cache
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import mouse_line_tracker as T  # noqa: E402


@pytest.fixture
def analysed(export_csv):
    A = T.analyse(str(export_csv))
    A["src"] = str(export_csv)
    return A


def metric(A, name, col):
    return A["mice"].set_index("Animal Name").at[name, col]


# ------------------------------------------------------------------ F
@pytest.mark.parametrize("name, expected", [
    ("TEST2.1a", 0.0),      # transgenic founder x fresh WT
    ("TEST3.1a", 0.25),     # one generation of full-sib mating
    ("TEST4.1a", 0.375),    # two generations
    ("TEST5.1a", 0.5),      # three generations
    ("TEST6.1a", 0.0),      # backcross to an unrelated fresh WT
    ("TEST7.1a", 0.375),    # father x daughter, her mother being his sister
    ("TEST8.1a", 0.0),      # one parent missing from the export
])
def test_inbreeding_coefficient(analysed, name, expected):
    assert metric(analysed, name, "F") == pytest.approx(expected)


# ------------------------------------------------------------------ drift
@pytest.mark.parametrize("name, drift, since_bx", [
    ("M00000002", 0.0, 0),
    ("TEST2.1a", 1.0, 1),
    ("TEST3.1a", 2.0, 2),
    ("TEST4.1a", 3.0, 3),
    ("TEST5.1a", 4.0, 4),
    ("TEST6.1a", 2.5, 1),   # 1 + (3 + 0) / 2; backcross resets the simple count
    ("TEST7.1a", 2.5, 2),   # 1 + (1 + 2) / 2
    ("TEST8.1a", 1.5, 1),   # 1 + (0 + 1) / 2, unknown parent counted as 0
])
def test_drift_and_generations_since_backcross(analysed, name, drift, since_bx):
    assert metric(analysed, name, "Drift gens") == pytest.approx(drift)
    assert metric(analysed, name, "Gens since backcross") == since_bx


def test_repeated_backcrossing_halves_drift():
    """10 generations of intercrossing then 3 backcrosses: 10 -> 6 -> 4 -> 3."""
    nodes = {"wt0": dict(sire=None, dam=None, kind="fresh_wt")}
    prev = "wt0"
    for g in range(1, 11):  # single chain: each generation = prev x a full sib
        a, b = f"g{g}a", f"g{g}b"
        par = (prev, nodes[prev]["mate"]) if g > 1 else ("wt0", "wt0b")
        if g == 1:
            nodes["wt0b"] = dict(sire=None, dam=None, kind="fresh_wt")
        for x in (a, b):
            nodes[x] = dict(sire=par[0], dam=par[1], kind="bred")
        nodes[a]["mate"] = b
        prev = a
    for k in range(1, 4):
        wt, pup = f"fresh{k}", f"bx{k}"
        nodes[wt] = dict(sire=None, dam=None, kind="fresh_wt")
        nodes[pup] = dict(sire=prev, dam=wt, kind="bred")
        prev = pup
    order = list(nodes)
    idx = {v: i for i, v in enumerate(order)}
    _, _, drift, since_bx, _, _ = T.compute_metrics(nodes, order, idx)
    d = {v: drift[i] for v, i in idx.items()}
    assert d["g10a"] == pytest.approx(10)
    assert [d["bx1"], d["bx2"], d["bx3"]] == pytest.approx([6, 4, 3])
    assert since_bx[idx["bx1"]] == 1


def test_kinship_matches_independent_recursive_method(analysed):
    """Tabular kinship matrix vs a separate recursive implementation, on every pair."""
    nodes, idx, K = analysed["nodes"], analysed["idx"], analysed["K"]

    @lru_cache(None)
    def kin(a, b):
        if a is None or b is None:
            return 0.0
        if a == b:
            return 0.5 * (1 + kin(nodes[a]["sire"], nodes[a]["dam"]))
        if idx[a] < idx[b]:
            a, b = b, a
        return 0.5 * (kin(nodes[a]["sire"], b) + kin(nodes[a]["dam"], b))

    for a in nodes:
        for b in nodes:
            assert K[idx[a], idx[b]] == pytest.approx(kin(a, b))


def test_random_pedigree_against_recursive_method():
    rng = random.Random(42)
    nodes = {}
    for i in range(400):
        if i < 20 or rng.random() < 0.05:
            nodes[f"a{i}"] = dict(sire=None, dam=None, kind="fresh_wt")
        else:
            pool = list(nodes)[-60:]  # recent animals: lots of close relatives
            s, d = rng.sample(pool, 2)
            nodes[f"a{i}"] = dict(sire=s, dam=d, kind="bred")
    order = list(nodes)
    idx = {v: i for i, v in enumerate(order)}
    K, F, *_ = T.compute_metrics(nodes, order, idx)

    @lru_cache(None)
    def kin(a, b):
        if a is None or b is None:
            return 0.0
        if a == b:
            return 0.5 * (1 + kin(nodes[a]["sire"], nodes[a]["dam"]))
        if idx[a] < idx[b]:
            a, b = b, a
        return 0.5 * (kin(nodes[a]["sire"], b) + kin(nodes[a]["dam"], b))

    for v in order:
        assert F[idx[v]] == pytest.approx(kin(nodes[v]["sire"], nodes[v]["dam"]))
    assert F.max() > 0.25  # the random pedigree really is inbred


# ------------------------------------------------------------------ classification and scope
def test_founder_classification(analysed):
    n = analysed["nodes"]
    assert n["M00000002"]["kind"] == "fresh_wt"
    assert n["TEST1.1a"]["kind"] == "founder_no_parents"
    assert n["OTHR1.1a"]["kind"] == "not_in_export"
    assert bool(metric(analysed, "TEST3.1a", "Unknown ancestry")) is True


def test_stock_colonies_detected_automatically(analysed):
    assert analysed["stock"] == {"GGCB"}          # every animal WT
    names = set(analysed["scope"]["Animal Name"])
    assert "M00000009" not in names
    assert "TEST1.1a" in names                    # no date cut-off by default
    assert len(names) == 13


def test_since_and_exclude_options(export_csv):
    A = T.analyse(str(export_csv), since="2022-01-01")
    names = set(A["scope"]["Animal Name"])
    assert "TEST1.1a" not in names                # born 2019
    assert len(names) == 12
    assert "TEST1.1a" in A["nodes"]               # but still traced as an ancestor
    assert metric(A, "TEST3.1a", "F") == pytest.approx(0.25)
    B = T.analyse(str(export_csv), exclude=["TEST"])
    assert B["scope"].empty


def test_find_csv_prefers_newest_mcms_export(tmp_path):
    import os
    assert T.find_csv([tmp_path]) == (None, 0)
    old = tmp_path / "download_RepAllMice_010126.csv"
    new = tmp_path / "download_RepAllMice_020126.csv"
    other = tmp_path / "my_notes.csv"
    for i, f in enumerate((old, new, other)):
        f.write_text("x")
        os.utime(f, (1_000_000 + i, 1_000_000 + i))
    # my_notes.csv is newest, but MCMS exports are preferred
    assert T.find_csv([tmp_path]) == (new.resolve(), 2)
    old.unlink(), new.unlink()
    assert T.find_csv([tmp_path]) == (other.resolve(), 1)


# ------------------------------------------------------------------ tables
def test_line_summary(analysed):
    m = T.matings_table(analysed)
    s = T.line_summary(analysed, m).set_index("Line")
    assert list(s.index) == ["TEST"]
    row = s.loc["TEST"]
    assert row["Alive now"] == 3
    assert row["Assessed on"] == "Live mice"
    assert row["Max drift gens"] == pytest.approx(4)
    assert row["Max F"] == pytest.approx(0.5)
    assert row["Max gens since backcross"] == 4
    assert row["Fresh-WT crosses"] == 2
    assert row["Last fresh-WT cross (litter date)"] == pd.Timestamp("2024-07-01")


def test_matings_table(analysed):
    m = T.matings_table(analysed).set_index(["Sire", "Dam"])
    assert len(m) == 7
    bx = m.loc[("TEST4.1a", "M00000003")]
    assert bx["Fresh WT parent"] == "M00000003"
    assert bx["Offspring drift gens"] == pytest.approx(2.5)
    assert m.loc[("OTHR1.1a", "TEST2.1b")]["Sire line"] == "not in export"


def test_pairings(analysed):
    alive, pairs = T.breeders_and_pairs(analysed)
    assert set(alive["Animal Name"]) == {"TEST4.1b", "TEST5.1a", "TEST6.1a"}  # GGCB excluded
    p = pairs.set_index(["Male", "Female"])
    mother_son = p.loc[("TEST5.1a", "TEST4.1b")]
    assert mother_son["Relationship"] == "Parent-offspring"
    assert mother_son["Current mating together"] == "Yes"
    K, idx = analysed["K"], analysed["idx"]
    assert mother_son["Pups' F"] == pytest.approx(K[idx["TEST5.1a"], idx["TEST4.1b"]])
    other = p.loc[("TEST5.1a", "TEST6.1a")]
    assert other["Pups' drift gens"] == pytest.approx(1 + (4 + 2.5) / 2)
    assert other["Pups' gens since backcross"] == 2
    # lower risk pairing is listed first
    assert pairs.iloc[0]["Female"] == "TEST6.1a"


# ------------------------------------------------------------------ end to end
def test_command_line_finds_csv_by_itself(export_csv, tmp_path):
    """Run with no arguments from the folder holding the export."""
    out = tmp_path / "results"
    r = subprocess.run([sys.executable, str(ROOT / "mouse_line_tracker.py")],
                       capture_output=True, text=True, cwd=tmp_path)
    assert r.returncode == 0, r.stderr
    assert f"Using {export_csv.name}" in r.stdout
    xlsx = list(out.glob("Mouse_line_tracker_*.xlsx"))
    assert len(xlsx) == 1
    from openpyxl import load_workbook
    wb = load_workbook(xlsx[0])
    assert wb.sheetnames == ["Line summary", "Live mice", "Possible pairings",
                             "Matings", "All mice", "How to read this"]
    ws = wb["Line summary"]
    assert ws["B5"].value == T.DRIFT_AMBER and ws["C5"].value == T.DRIFT_RED
    assert ws["A9"].value == "TEST"
    assert str(ws["B9"].value).startswith("=IF(OR(")  # status is a live formula
    if shutil.which("dot"):
        assert list(out.glob("Mouse_line_pedigrees_*.pdf"))
        assert (out / "trees" / "TEST.png").exists()


def test_command_line_errors(tmp_path):
    script = str(ROOT / "mouse_line_tracker.py")
    empty = tmp_path / "empty"
    empty.mkdir()
    r = subprocess.run([sys.executable, script], capture_output=True, text=True, cwd=empty)
    # the repo folder itself has no CSVs either (they are git-ignored), so this must fail cleanly
    if not list(ROOT.glob("*.csv")):
        assert r.returncode != 0 and "No CSV file found" in r.stderr
    r = subprocess.run([sys.executable, script, "missing.csv"], capture_output=True, text=True, cwd=empty)
    assert r.returncode != 0 and "File not found" in r.stderr
