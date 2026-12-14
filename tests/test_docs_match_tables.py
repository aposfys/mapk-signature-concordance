"""The numbers quoted in README.md and docs/RESULTS.md, recomputed from docs/tables/.

Each value is formatted the way the prose prints it and looked up in the text,
so a table that changes without its write-up fails here.
"""

import importlib.util
from pathlib import Path

import pandas as pd
import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "docs" / "tables"
README = (ROOT / "README.md").read_text()
RESULTS = (ROOT / "docs" / "RESULTS.md").read_text()
CFG = yaml.safe_load((ROOT / "config" / "config.yaml").read_text())

_spec = importlib.util.spec_from_file_location(
    "signature_compare", ROOT / "scripts" / "tahoe" / "12_signature_compare.py"
)
sc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(sc)

RAF = set(CFG["tahoe"]["raf_inhibitors"])
MUTANT = set(CFG["tahoe"]["braf_mutant_lines"])


def num(x: float, digits: int, sign: bool = False) -> str:
    """A number as the write-up prints it, with a typographic minus."""
    text = f"{x:+.{digits}f}" if sign else f"{x:.{digits}f}"
    return text.replace("-", "−")


@pytest.fixture(scope="module")
def concordance() -> pd.DataFrame:
    return pd.read_csv(TABLES / "signature_concordance.tsv", sep="\t")


@pytest.fixture(scope="module")
def mapk() -> pd.DataFrame:
    prog = pd.read_csv(TABLES / "pathway_activity.tsv", sep="\t", index_col=0)
    rows = prog.loc[prog.index.str.contains(r" \| "), "MAPK"]
    cell = rows.index.str.split(" | ", regex=False).str[0]
    drug = rows.index.str.split(" | ", regex=False).str[1]
    return pd.DataFrame({
        "cell": cell, "drug": drug, "mapk": rows.to_numpy(),
        "drug_class": ["RAF" if d in RAF else "MEK" for d in drug],
        "genotype": ["BRAF-V600E" if c in MUTANT else "NRAS" for c in cell],
    })


def test_every_scored_contrast_meets_the_cell_floor(concordance):
    floor = CFG["min_cells"]
    assert concordance["n_cells_trt"].min() >= floor
    assert concordance["n_cells_ctrl"].min() >= floor


def test_headline_genotype_contrast(concordance):
    s = sc.genotype_contrast(concordance)
    assert (s["n_mutant"], s["n_nras"]) == (9, 3)
    # "the highest Tahoe dose (5 µM)" holds only if no top-dose contrast was dropped
    assert set(sc.raf_top_dose(concordance)["concentration"]) == {5.0}
    for text in (README, RESULTS):
        assert num(s["median_mutant"], 3) in text
        assert num(s["median_nras"], 3) in text
        assert f"p = {num(s['mwu_p_one_sided'], 2)}" in text


def test_per_drug_table(concordance, mapk):
    top = sc.raf_top_dose(concordance).merge(mapk, on=["cell", "drug"])
    assert len(top) == 12
    lines = RESULTS.splitlines()
    for r in top.itertuples():
        want = (r.cell, r.drug, num(r.spearman_rho, 3, sign=True),
                num(r.mapk, 2, sign=True))
        assert any(all(w in line for w in want) for line in lines), want


def test_plate_replicate_spread(concordance):
    spread = sc.plate_spread(concordance)
    assert f"{len(spread)} contrasts" in RESULTS
    assert num(spread.median(), 3) in RESULTS and num(spread.median(), 2) in README
    assert num(spread.max(), 3) in RESULTS


def test_mapk_class_medians(mapk):
    med = mapk.groupby(["drug_class", "genotype"])["mapk"].agg(["median", "size"])
    for (cls, geno), row in med.iterrows():
        assert f"{num(row['median'], 2)} (n={int(row['size'])})" in RESULTS, (cls, geno)
    for geno in ("BRAF-V600E", "NRAS"):
        assert num(med.loc[("MEK", geno), "median"], 1) in README


def test_tf_table_holds_scores_not_the_outage_placeholder():
    prog = pd.read_csv(TABLES / "pathway_activity.tsv", sep="\t", index_col=0)
    tf = pd.read_csv(TABLES / "tf_activity.tsv", sep="\t", index_col=0)
    assert list(tf.index) == list(prog.index)


def test_validation_summary():
    v = pd.read_csv(TABLES / "deseq2_concordance_summary.tsv", sep="\t", index_col=0)
    sig, everything = v.loc["Tahoe-significant"], v.loc["all genes"]
    for text in (README, RESULTS):
        assert num(sig["pearson_r"], 3) in text
        assert num(everything["pearson_r"], 3) in text
    assert f"{int(sig['n']):,}" in RESULTS and f"{int(everything['n']):,}" in RESULTS
    assert f"{sig['sign_agreement']:.1%}" in RESULTS


def test_conda_env_pins_match_requirements():
    req = set((ROOT / "requirements.txt").read_text().split())
    env = yaml.safe_load((ROOT / "workflow" / "envs" / "python-tahoe.yaml").read_text())
    pip = next(d for d in env["dependencies"] if isinstance(d, dict))["pip"]
    assert set(pip) == {r for r in req if not r.startswith(("snakemake", "pytest"))}
