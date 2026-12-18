# Cell-type-resolved scRNA-seq analysis of WIF1-induced glaucoma

A reproducible single-cell RNA-seq pipeline that asks which retinal cell types change,
and how, when WIF1 — a secreted Wnt antagonist implicated in normal-tension glaucoma —
is overexpressed in mouse retina.

Built in Python with Scanpy on the public dataset **[GEO GSE293381](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE293381)**:
10x Genomics single-nucleus multiome retina samples from wild-type controls and from
2 weeks and 4 weeks after AAV-mediated WIF1 overexpression.

> **This repository contains the analysis code only.** Figures, differential expression
> tables and enrichment results are available from the author on request. The raw
> matrices are public and can be downloaded directly from GEO (see
> [Running it](#running-it)).

---

## What the pipeline does

1. Load and merge the three 10x matrices
2. QC metrics and per-condition filtering (≥300 genes, ≥800 UMIs, <8% mitochondrial)
3. Doublet detection per condition with Scrublet
4. HVG selection on raw counts, then normalisation, then `.raw` storage
5. Scaling, PCA, Harmony batch correction across conditions
6. UMAP and Leiden clustering with a resolution sweep
7. Cell-type annotation from a canonical retinal marker panel
8. Cell composition analysis with a chi-square test
9. Differential expression per cell type (Wilcoxon, `use_raw=True`)
10. Volcano plots, GSEA prerank and Enrichr GO/KEGG/Reactome enrichment
11. Neuronal sub-clustering
12. PPI hub-protein analysis from STRING node degrees

Run end to end, it resolves roughly 19,600 cells into 9 retinal cell types and produces
per-cell-type differential expression and pathway enrichment for both time points
against control.

### Two details that matter

**Step 4's ordering is not arbitrary.** `seurat_v3` HVG selection requires raw integer
counts, while differential expression requires log-normalised counts in `.raw`. Doing
these in the wrong order produces wrong numbers with no error, so the notebook pins the
sequence — HVG, then normalise, then store `.raw` — and documents why at that cell.

**Doublet detection runs per condition**, not across the merged object, so Scrublet's
expected-doublet-rate model is not distorted by cross-sample composition differences.

---

## Scope and limitations

The dataset has one sample per condition, so differential expression uses a Wilcoxon
test and the results are exploratory and hypothesis-generating — not a replicated
differential expression analysis. Cluster annotation rests on a canonical marker panel
and includes a manual assignment step. Nothing produced here has been validated
experimentally.

---

## Running it

```bash
pip install -r requirements.txt
```

Download the three 10x matrix directories (`barcodes.tsv`, `features.tsv`, `matrix.mtx`)
from [GSE293381](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE293381) and place
them as:

```
data/
├── Ctrl/
├── WIF1_2w/
└── WIF1_4w/
```

Then run `notebooks/wif1_glaucoma_scrnaseq.ipynb` top to bottom. It writes figures to
`figures/` and tables to `results/`, both of which this repository leaves empty.

Cluster-to-cell-type assignment (cell 11) is a deliberate manual step: inspect the
marker dotplot and UMAP from cell 10 before filling it in, because cluster numbering is
not stable across Scanpy or `leidenalg` versions.

Expect the full run to take a while and to need a good deal of memory — the three raw
matrices are about 1.5 GB combined.

---

## Repository layout

```
notebooks/wif1_glaucoma_scrnaseq.ipynb   the analysis, start to finish
scripts/plot_enrichment.py               enrichment bar plots from the Enrichr CSVs
requirements.txt                         pinned minimum versions
```

Notebook outputs are stripped, so the file stays readable and diffable and contains no
result data.

---

## Tools

Scanpy · AnnData · Scrublet · harmonypy · leidenalg · GSEApy · STRING · pandas · scipy · matplotlib · seaborn

## Author

Zuzer Chathiwala — B.Tech Bioinformatics, Marwadi University.

Code is MIT licensed. The underlying dataset belongs to the authors of GSE293381 and is
subject to GEO's terms.
