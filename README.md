# MAPK signature concordance

[![ci](https://github.com/aposfys/mapk-signature-concordance/actions/workflows/ci.yml/badge.svg)](https://github.com/aposfys/mapk-signature-concordance/actions/workflows/ci.yml)

Does a vemurafenib response signature from 2013 bulk microarrays still hold in
2025 single-cell perturbation data, and does it weaken in a cell line where RAF
inhibition should not work?

```bash
Rscript scripts/microarray/install_deps.R            # Bioconductor packages (R >= 4.5)
python3 -m venv .venv && source .venv/bin/activate   # Python >= 3.12
pip install -r requirements.txt
snakemake --cores 4 --scheduler greedy   # or add --use-conda to provision R and Python
pytest -q tests                          # recomputes the quoted numbers from the committed tables
```

`--scheduler greedy` avoids the x86-only CBC solver that PuLP ships for macOS,
which does not start on Apple silicon without Rosetta. A full run streams about
22 GB from HuggingFace. See [RUNNING.md](docs/RUNNING.md).

## Design

A signature derived from [GSE42872](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE42872)
(A375 melanoma, BRAF-V600E, Affymetrix arrays, 10 µM vemurafenib) is tested against
[Tahoe-100M](https://huggingface.co/datasets/tahoebio/Tahoe-100M) (100M cells,
about 1,100 small-molecule perturbations, 2025) across four melanoma lines and
seven MAPK inhibitors.

Agreement between two vemurafenib experiments would prove little on its own, so
the design includes an arm where the signature is expected to fail. SK-MEL-2 is
NRAS-mutant and BRAF-wild-type, where RAF inhibitors should not shut down MAPK.
MEK inhibitors act downstream of RAS and should work in every line, which shows
whether the readout is sensitive in SK-MEL-2 at all.

## Result

At the highest Tahoe dose (5 µM, against 10 µM in GSE42872), the three RAF
inhibitors reach a median concordance of **rho = 0.300** with the array
signature across nine contrasts in the BRAF-V600E lines, and **0.104** across
three in the NRAS control. The control fails cleanly for one drug of three.
Dabrafenib shows no signature in SK-MEL-2 at any dose (rho −0.040, 0.040 and
0.061). Vemurafenib shows none at 5 µM (0.104) but does at the two lower doses
(0.214 and 0.356). Encorafenib reproduces the signature at 5 µM
(**rho = 0.443**, empirical p = 0.0005, higher than seven of the nine
BRAF-mutant values) and suppresses PROGENy MAPK activity (−10.40) more strongly
than six of them.

The genotype difference is not established. A Mann-Whitney test over the twelve
contrasts gives one-sided p = 0.14, and even that overstates the evidence,
because the twelve are three drugs in four lines and only one line is the
control. A single rho is also noisy. Twenty-four MEK-inhibitor contrasts were
run on two plates, and the two rho values of one contrast differ by a median of
0.06 and by as much as 0.33.

What the data support is narrower than a clean genotype split. MEK inhibitors
reproduce the signature and suppress MAPK in both genotypes (median PROGENy
−14.4 in BRAF-V600E, −20.4 in NRAS), so the readout works in the control line.
Concordance does not rise steadily with dose, and each dose sits on its own
plate. Chemical similarity does not predict transcriptional response across the
seven drugs (r = −0.31, Mantel p = 0.18), and that trend comes from one inactive
compound (see [RESULTS.md](docs/RESULTS.md)).

![concordance](docs/figures/concordance.png)

*Median Spearman rho against the A375 array signature for each line, dose and
drug class. Each point pools up to three RAF or four MEK inhibitors, so the
per-drug values in [RESULTS.md](docs/RESULTS.md) carry the genotype comparison.
The RAF points at 0.5 µM rest on two drugs. The encorafenib contrasts at that
dose have one to three treated cells and are left out.*

Tahoe's published statistics are not taken on trust. One contrast was rebuilt
from the raw 337 GB expression matrix and re-tested with pyDESeq2. The cell
extraction matches Tahoe's counts exactly (1,407 control and 1,462 treated
cells). Fold changes agree at **r = 0.968** on the genes Tahoe calls
significant, with the same sign for every one, and at r = 0.815 over all
24,599 comparable genes.

The 89 GB pseudobulk table is clustered by cell line, so parquet footers alone
locate the 86 shards (about 7.5 GB) that hold the four lines. These stream
through one at a time and are filtered to a working set of about 96 MB.

## Prior work

Tahoe-100M (Zhang et al., bioRxiv 2025) is the atlas this tests against. The closest
published analysis is Niyonkuru et al. (bioRxiv 2026, CDRPipe), which harmonises Connectivity
Map microarray profiles with Tahoe-100M pseudobulk and scores them against disease
signatures, reporting that single-cell-derived profiles recover more annotated therapeutics
than microarray ones and that the two resources are largely complementary.

That is a **drug-repurposing recall** question over many signatures. This is a **mechanistic
transfer** question over one. It asks whether a specific drug-response signature reproduces
where the target is mutated and weakens where it is not, with a designed negative control
and an internal positive control. The designs are different and the results do not overlap,
but anyone reading this should read CDRPipe first.

The scope is small. One signature, one drug class, four cell lines, and a single NRAS
control line with three RAF contrasts. The separation at 5 µM is suggestive at
most, one control line cannot test it, and it is not a demonstration that legacy
signatures transfer in general.

## Docs

- [RESULTS.md](docs/RESULTS.md) has the per-drug tables, figures and negative results
- [pipeline.md](docs/pipeline.md) has the design rationale, methods and limitations
- [RUNNING.md](docs/RUNNING.md) has requirements, environment traps and network dependencies
- [docs/tables/](docs/tables) holds the tables behind the concordance, pathway and validation numbers

MIT licensed.
