# L1000FWD Drug Connectivity Tool

Turn a differential-expression (DEG) table into a list of candidate drugs by
querying the [LINCS L1000FWD](https://maayanlab.cloud/l1000fwd/) API.

The script builds an up/down gene signature from your DEGs and finds drugs whose
own signatures are:

- **opposite** to yours → drug-repurposing candidates (reverse the disease state)
- **similar** to yours → mechanism / validation candidates

## Install

```bash
conda env create -f environment.yml
conda activate l1000fwd
```

Sets up Python 3.10 with `pandas` and `requests` (required) plus `matplotlib`
for the barplots (skip with `--no-plots` if you don't need them).

## Quick start

```bash
python l1000fwd.py --degs my_degs.csv
```

Results land in `lincs_results/` (override with `--output`).

## Input

A CSV with at least a **gene symbol** column and a **log2 fold-change** column.
A p-value/FDR column is used for significance filtering if present. Column names
are auto-detected (case-insensitive):

| Field        | Recognized names |
|--------------|------------------|
| gene         | `gene`, `symbol`, `gene_symbol`, `genes` |
| log2FC       | `log2foldchange`, `log2fc`, `logfc`, `lfc`, `l2fc` |
| adj. p-value | `padj`, `adj.p.val`, `fdr`, `qvalue`, `q_value` |
| p-value      | `pvalue`, `p_value`, `pval`, `p.value` |

Example (`my_degs.csv`):

```csv
gene,log2fc,FDR
Cyp1a1,-4.25,1.99e-06
Fabp1,-3.65,2.47e-17
```

> **Important:** L1000FWD needs real human HUGO symbols (e.g. `TP53`, `MYC`,
> `EGFR`). Symbols are upper-cased automatically, but non-human or non-standard
> IDs will return poor or no results.

## Options

| Flag | Default | Description |
|------|---------|-------------|
| `--degs` | *(required)* | Path to the DEG CSV |
| `--output` | `lincs_results/` | Output directory |
| `--top-n` | `100` | Top genes per direction in the signature, and results kept per direction |
| `--padj-threshold` | `0.05` | Significance cutoff on padj/pvalue |
| `--log2fc-threshold` | `1.0` | Minimum `|log2FC|` for signature genes |
| `--top-plot` | `20` | Number of drugs shown in each barplot |
| `--no-plots` | off | Skip the barplots |
| `--timeout` | `180` | API timeout (seconds) |
| `--max-retries` | `5` | API retry attempts |

If no gene passes the significance filter, the script falls back to ranking all
genes by `|log2FC|`.

## Output (in `--output` dir)

| File | What it is |
|------|------------|
| `gene_signature.csv` | The up/down genes used for the query |
| `lincs_results_raw.csv` | All returned signatures |
| `lincs_results_opposite.csv` / `_similar.csv` | Signatures split by direction |
| `lincs_results_aggregated.csv` | Per-drug summary (all directions) |
| `lincs_opposite_aggregated.csv` / `lincs_similar_aggregated.csv` | Per-drug summary by direction |
| `lincs_opposite_aggregated_barplot.png` / `lincs_similar_..._barplot.png` | Bar = similarity score, number on bar = how many signatures |

Per-drug tables aggregate the signature `similarity_score` (median), keep the
best p-value, and count how many signatures (`n_signatures`) backed each drug.

## Troubleshooting

- **HTTP 500 / no results** — use real human HUGO gene symbols.
- **Empty signature** — lower `--padj-threshold` and/or `--log2fc-threshold`.
- **No barplots** — install matplotlib (`pip install matplotlib`) or accept the skip.

## References

- Wang Z, et al. (2018). L1000FWD: Fireworks visualization of drug-induced transcriptomic signatures. *Bioinformatics*.
- Subramanian A, et al. (2017). A Next Generation Connectivity Map. *Cell*.
