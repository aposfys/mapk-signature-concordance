# Results

All figures regenerate from `snakemake --cores 4 --scheduler greedy`. The tables
behind them are committed under [tables/](tables), copied from `results/` of the
run that produced these figures, and `pytest -q tests` recomputes the numbers
quoted here from them. The structure-response correlations and the validation
cell counts are printed to `logs/` and have no committed table.

| Table | Source script |
|---|---|
| [signature_concordance.tsv](tables/signature_concordance.tsv) | `tahoe/12` |
| [drug_similarity.tsv](tables/drug_similarity.tsv) | `tahoe/13` |
| [pathway_activity.tsv](tables/pathway_activity.tsv), [tf_activity.tsv](tables/tf_activity.tsv) | `tahoe/14` |
| [deseq2_concordance_summary.tsv](tables/deseq2_concordance_summary.tsv) | `tahoe/16` |

## The signature replicates in most BRAF-V600E contrasts, and in one NRAS contrast

At the highest Tahoe dose (5 µM, GSE42872 used 10 µM), each RAF inhibitor scores
as follows against the 2013 A375 array signature. `p_emp` is the empirical p from
2000 random gene sets of the same size (two-sided, floor 0.0005). The MAPK column
is PROGENy pathway activity for the same contrast.

| Line | Genotype | Drug | Spearman rho | p_emp | PROGENy MAPK |
|---|---|---|---|---|---|
| C32 | BRAF-V600E | Dabrafenib | +0.531 | 0.0005 | −16.43 |
| C32 | BRAF-V600E | Encorafenib | +0.510 | 0.0005 | −17.05 |
| C32 | BRAF-V600E | Vemurafenib | +0.421 | 0.0005 | −12.09 |
| LOX-IMVI | BRAF-V600E | Dabrafenib | +0.107 | 0.145 | −0.96 |
| LOX-IMVI | BRAF-V600E | Encorafenib | +0.166 | 0.023 | −4.35 |
| LOX-IMVI | BRAF-V600E | Vemurafenib | +0.334 | 0.0005 | −4.77 |
| RPMI-7951 | BRAF-V600E | Dabrafenib | +0.238 | 0.003 | −4.40 |
| RPMI-7951 | BRAF-V600E | Encorafenib | +0.300 | 0.0005 | −5.18 |
| RPMI-7951 | BRAF-V600E | Vemurafenib | +0.237 | 0.003 | −4.74 |
| SK-MEL-2 | NRAS, BRAF-WT | Dabrafenib | +0.061 | 0.400 | +0.25 |
| SK-MEL-2 | NRAS, BRAF-WT | Encorafenib | **+0.443** | 0.0005 | **−10.40** |
| SK-MEL-2 | NRAS, BRAF-WT | Vemurafenib | +0.104 | 0.163 | −0.79 |

The medians are `rho = 0.300` (n = 9) in the BRAF-V600E lines and `0.104`
(n = 3) in the NRAS control. Eight of the nine mutant contrasts beat the
random-gene-set null at q ≤ 0.05 (Benjamini-Hochberg over all 104 scored rows),
and LOX-IMVI dabrafenib does not. In SK-MEL-2, vemurafenib and dabrafenib show
no signature at this dose, as designed. Encorafenib does, with the third-highest
rho in the table and MAPK suppression stronger than any RAF contrast outside C32.

A Mann-Whitney test over the twelve contrasts gives one-sided p = 0.14. That
number overstates the evidence. The twelve contrasts are three drugs in four
lines, so they are not independent, and the control arm is one line. With three
mutant lines against one control line, no rank test can go below p = 0.25.

## Across doses, the control fails cleanly for dabrafenib only

Spearman rho against the array reference for every RAF contrast. Each dose sits
on its own plate with its own DMSO controls (0.05 µM on plate 1, 0.5 µM on
plate 2, 5 µM on plate 3), so dose and plate cannot be separated.

| Line | Genotype | Drug | 0.05 µM | 0.5 µM | 5 µM |
|---|---|---|---|---|---|
| C32 | BRAF-V600E | Dabrafenib | +0.341 | −0.028 | +0.531 |
| C32 | BRAF-V600E | Encorafenib | +0.327 | left out | +0.510 |
| C32 | BRAF-V600E | Vemurafenib | +0.005 | +0.287 | +0.421 |
| LOX-IMVI | BRAF-V600E | Dabrafenib | +0.227 | −0.034 | +0.107 |
| LOX-IMVI | BRAF-V600E | Encorafenib | +0.158 | left out | +0.166 |
| LOX-IMVI | BRAF-V600E | Vemurafenib | +0.179 | +0.225 | +0.334 |
| RPMI-7951 | BRAF-V600E | Dabrafenib | +0.179 | +0.167 | +0.238 |
| RPMI-7951 | BRAF-V600E | Encorafenib | −0.001 | left out | +0.300 |
| RPMI-7951 | BRAF-V600E | Vemurafenib | +0.094 | +0.063 | +0.237 |
| SK-MEL-2 | NRAS, BRAF-WT | Dabrafenib | −0.040 | +0.040 | +0.061 |
| SK-MEL-2 | NRAS, BRAF-WT | Encorafenib | +0.174 | not published | **+0.443** |
| SK-MEL-2 | NRAS, BRAF-WT | Vemurafenib | **+0.214** | **+0.356** | +0.104 |

Dabrafenib is the one RAF inhibitor that behaves as the design expects. It shows
no signature in SK-MEL-2 at any dose. Vemurafenib behaves that way only at 5 µM.
At 0.05 and 0.5 µM it scores 0.214 and 0.356 in SK-MEL-2 (q = 0.006 and 0.0009),
higher than in any BRAF-V600E line at 0.5 µM. Encorafenib scores 0.174 at
0.05 µM and 0.443 at 5 µM in SK-MEL-2, so its 5 µM value continues a rise with
dose. The committed tables do not explain either result.

The encorafenib well at 0.5 µM yielded almost no cells. Tahoe publishes DESeq2
statistics for it from 1, 1 and 3 treated cells in C32, LOX-IMVI and RPMI-7951,
and publishes no contrast for SK-MEL-2. Contrasts under 50 treated or control
cells are left out (`min_cells` in the config), which removes exactly these
three.

Concordance is not monotonic in dose. Pooled over the RAF inhibitors, as in the
figure, C32 and LOX-IMVI dip at 0.5 µM, RPMI-7951 rises, and SK-MEL-2 peaks at
0.5 µM and falls at 5 µM. The dips come from dabrafenib on plate 2 (−0.028 and
−0.034). A low dose does not reliably mean no signature either. C32 dabrafenib
and encorafenib at 0.05 µM give rho 0.341 and 0.327. Under MEK inhibitors the
pooled value rises or holds with dose in all four lines.

![concordance](figures/concordance.png)

## A second plate moves rho by a median of 0.06, and by up to 0.33

Tahoe ran binimetinib and trametinib on two plates per dose. That gives 24 contrasts
where the same line, drug and dose were measured twice, with different cells
and different DMSO controls. Each plate is scored on its own, and the two rho
values of one contrast differ by a median of 0.060 and by up to 0.325 (C32
trametinib at 0.05 µM scores 0.163 on one plate and 0.488 on the other).

The gap between the genotype medians above is 0.197. Four of the 24 replicate
pairs differ by more than that. All replicate pairs are MEK-inhibitor
contrasts, and no RAF contrast was run twice, so the spread cannot serve as an
error bar for the RAF values. It still says that a difference of 0.1 to 0.2
between two single contrasts is within what a second plate alone can produce.

## Pathway activity separates MEK from RAF inhibitors, with one exception

Scoring both platforms on the same PROGENy footprints puts a 2013 array and 2025
single-cell data on one axis. MEK inhibitors act downstream of RAS and suppress
MAPK in both genotypes. RAF inhibitors suppress it in the mutant lines, and in
the NRAS line only under encorafenib.

| Drug class | BRAF-V600E | BRAF-WT (NRAS) |
|---|---|---|
| MEK inhibitor | −14.40 (n=12) | −20.39 (n=4) |
| RAF inhibitor | −4.77 (n=9) | −0.79 (n=3) |

The array reference itself scores −38.90. The NRAS RAF median hides the spread
underneath it (+0.25, −0.79 and −10.40, per the first table). TAK-733 shows no
MAPK suppression in any line (−0.65, +5.01, +0.66 and −0.41 in C32, LOX-IMVI,
RPMI-7951 and SK-MEL-2), so both MEK medians include one inactive compound.

That the other MEK inhibitors work in SK-MEL-2 shows the readout is sensitive
there, so the loss of signal under dabrafenib, and under vemurafenib at 5 µM, is
not an assay failure. It does not account for encorafenib.

![pathway activity](figures/progeny_activity.png)

## Chemical similarity was not shown to predict transcriptional response

Each drug gets one profile, the mean log2 fold change over the three
BRAF-V600E lines at 5 µM, on the 16,035 genes measured in all three. Across the
seven inhibitors the median within-class similarity (0.408) is above the
between-class median (0.328), and Tanimoto similarity over Morgan fingerprints
is not positively related to response similarity (r = −0.31, Mantel p = 0.18).
The Mantel test permutes drug labels, because the 21 drug pairs share seven
drugs and an ordinary p value for r would treat them as independent.

The negative trend comes from one compound. TAK-733, inactive as noted above,
is chemically close to the other MEK inhibitors and correlates weakly with
every drug (0.05 to 0.28). Without it the correlation is r = +0.12 (Mantel
p = 0.53). The three RAF inhibitors correlate with each other at 0.51 to 0.64,
above 10 of the 12 cross-class pairs. Seven drugs in two uneven classes is a
small set, and the result says chemical similarity did not predict response
here, not that pathway position dominates chemistry.

![structure vs response](figures/structure_vs_response.png)

Trametinib sits closer to the RAF inhibitors (0.44 to 0.55) than to the other
MEK inhibitors (0.23 to 0.51), so clustering the drugs by transcriptomic profile
does not give a clean RAF/MEK split.

![drug similarity](figures/drug_similarity_heatmap.png)

## Transcription-factor activity does not discriminate

TF activity is computed and saved ([tf_activity.tsv](tables/tf_activity.tsv)) but
does **not** reproduce PROGENy's genotype pattern. ETV4, a direct ERK-driven
factor and a top hit in the array reference, is suppressed about equally
regardless of genotype (median −2.64 in BRAF-V600E vs −2.06 in NRAS under RAF
inhibition). See the method-choice note in
[pipeline.md](pipeline.md#a-note-on-the-tf-activity-result).

## Tahoe's published statistics reproduce

Every Tahoe number in this project comes from their precomputed pseudobulk table.
One contrast, C32 + vemurafenib 5 µM, was rebuilt from the raw expression matrix
(the 148 shards that hold plate 3, about 15 GB streamed) and re-tested with
pyDESeq2.

The cell extraction lands on Tahoe's own counts for both arms. It finds
**1,407 control and 1,462 treated cells**, the `n_cells_ctrl` and `n_cells_trt`
Tahoe reports for this contrast. Fourteen of the treated cells sit in the shard
that plate 3 shares with plate 2.

| Gene set | n | Pearson r | Spearman rho | Sign agreement |
|---|---|---|---|---|
| All comparable genes | 24,599 | 0.815 | 0.820 | 84.6% |
| Tahoe-significant | 1,404 | **0.968** | **0.970** | **100.0%** |

On the genes Tahoe calls significant, an independent rerun from raw cells
recovers their fold changes at r = 0.968 and agrees on the direction of every
one. That subset is selected on Tahoe's own values, so it is the favourable
case, and the all-genes row is the unselected one. Most of the transcriptome is
noise near zero, where the pseudo-replicate split and shrinkage differences
scatter freely, visible as the grey cloud below. Only fold changes are compared.
The p values of the rerun rest on pseudo-replicates and are not used.

![deseq2 validation](figures/deseq2_validation.png)

Only this contrast is verified, since each additional one costs another plate
scan.

## Reference arm

The microarray arm reproduces exactly across runs. It tests 33,297 probes and
finds 701 up and 604 down at |log2FC| ≥ 1 and FDR ≤ 0.05, which is 1,130
annotated genes (616 up, 514 down). PC1 explains 73.1% of
variance and separates treated from control, and a Newick sample tree recovers
the two groups as clean clades. The top hits are the expected MAPK feedback
genes, with DUSP6, SPRY2, ETV4 and ETV5 down and the melanocyte markers CD36 and
DCT up.

![volcano](figures/volcano.png)
