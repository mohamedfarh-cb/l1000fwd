#!/usr/bin/env python3
"""
LINCS Results — Standalone Generator
====================================
Self-contained (pandas + requests only): build an up/down gene signature from a
DEG CSV and query the LINCS L1000FWD API. Run ``--help`` for all flags.

    python l1000fwd_staffed.py --degs degs.csv

Outputs (in --output dir, default lincs_results/):
    gene_signature.csv             - up/down genes used for the query
    lincs_results_raw.csv          - all signatures
    lincs_results_{opposite,similar}.csv      - split by direction
    lincs_results_aggregated.csv   - all signatures aggregated by drug
    lincs_{opposite,similar}_aggregated.csv   - aggregated by drug, per direction
    lincs_{opposite,similar}_aggregated_barplot.png  - bar=similarity_score, label=n_signatures

NOTE: L1000FWD requires REAL HUGO symbols (TP53, MYC, EGFR). Symbols are
upper-cased before querying; provide human symbols for best results.
"""

import argparse
import logging
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional

import pandas as pd

try:
    import requests
except ImportError:
    print("ERROR: this script requires the 'requests' package (pip install requests).")
    sys.exit(1)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s - %(levelname)s - %(message)s",
)
logger = logging.getLogger("lincs_standalone")


# =============================================================================
# Embedded L1000FWD client (self-contained copy — no pipeline imports)
# =============================================================================
class L1000FWDClient:
    """Minimal client for the LINCS L1000FWD signature-search API.

    Two-step protocol:
        1. POST /sig_search  -> {'result_id': ...}
        2. GET  /result/topn/{result_id} -> {'similar': [...], 'opposite': [...]}
    """

    def __init__(
        self,
        api_url: str = "https://maayanlab.cloud/l1000fwd/",
        timeout: int = 180,
        max_retries: int = 5,
        retry_delay: float = 3.0,
    ):
        # URL MUST end with a slash to avoid redirect loops.
        self.api_url = api_url if api_url.endswith("/") else api_url + "/"
        self.timeout = timeout
        self.max_retries = max_retries
        self.retry_delay = retry_delay

        self.session = requests.Session()
        # A real User-Agent prevents bot-detection redirect loops on the cloud host.
        self.session.headers.update({
            "Content-Type": "application/json",
            "Accept": "application/json",
            "User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64) "
                          "LINCSStandalone/1.0",
        })
        logger.info(f"L1000FWD client initialized: {self.api_url}")

    def query_by_signature(
        self,
        up_genes: List[str],
        down_genes: List[str],
        top_n: int = 100,
    ) -> pd.DataFrame:
        # Clean + uppercase (API needs HUGO symbols), cap at 150 per direction.
        up_clean = [str(g).strip().upper() for g in up_genes[:150] if g and str(g).strip()]
        down_clean = [str(g).strip().upper() for g in down_genes[:150] if g and str(g).strip()]
        up_clean = [g for g in up_clean if g != "NAN"]
        down_clean = [g for g in down_clean if g != "NAN"]

        logger.info(f"Querying L1000FWD with {len(up_clean)} up / {len(down_clean)} down genes")

        payload = {"up_genes": up_clean, "down_genes": down_clean}
        endpoint = f"{self.api_url}sig_search"

        last_error = None
        for attempt in range(self.max_retries):
            try:
                logger.info(f"sig_search attempt {attempt + 1}/{self.max_retries} ...")
                response = self.session.post(
                    endpoint, json=payload, timeout=self.timeout, allow_redirects=True
                )
                logger.info(f"Response status: {response.status_code}")

                if response.status_code != 200:
                    if response.status_code == 500:
                        raise RuntimeError(
                            "L1000FWD returned 500. Ensure gene symbols are real "
                            "HUGO format (TP53, MYC, EGFR)."
                        )
                    if attempt < self.max_retries - 1:
                        time.sleep(self.retry_delay)
                        continue
                    response.raise_for_status()

                results = response.json()

                # Step 2: resolve result_id -> actual top-N results.
                # (A failure here just falls through to the outer retry loop.)
                if "result_id" in results:
                    result_id = results["result_id"]
                    logger.info(f"Got result_id {result_id}; fetching top results ...")
                    topn = self.session.get(
                        f"{self.api_url}result/topn/{result_id}", timeout=self.timeout
                    )
                    if topn.status_code != 200:
                        raise RuntimeError(f"topn fetch failed: {topn.status_code}")
                    results = topn.json()

                return self._parse_results(results, top_n)

            except requests.exceptions.TooManyRedirects:
                raise RuntimeError("Redirect loop — ensure API URL ends with '/'.")
            except requests.exceptions.RequestException as e:
                last_error = str(e)
                logger.warning(f"Attempt {attempt + 1}: request failed: {e}")

            if attempt < self.max_retries - 1:
                time.sleep(self.retry_delay)

        raise RuntimeError(
            f"L1000FWD failed after {self.max_retries} attempts. Last error: {last_error}"
        )

    def _parse_results(self, results: Dict, top_n: int) -> pd.DataFrame:
        records = []
        if "opposite" in results or "similar" in results:
            if results.get("opposite"):
                logger.info(f"Found {len(results['opposite'])} OPPOSITE signatures")
                for idx, r in enumerate(results["opposite"][:top_n]):
                    records.append(self._extract_record(r, idx + 1, "opposite"))
            if results.get("similar"):
                logger.info(f"Found {len(results['similar'])} SIMILAR signatures")
                for idx, r in enumerate(results["similar"][:top_n]):
                    records.append(self._extract_record(r, idx + 1, "similar"))
        elif "topMeta" in results:
            for idx, r in enumerate(results["topMeta"][:top_n]):
                records.append(self._extract_record(r, idx + 1, "query"))
        else:
            logger.warning(f"Unexpected response format. Keys: {list(results.keys())}")
            return pd.DataFrame()

        if not records:
            logger.warning("No records extracted from response")
            return pd.DataFrame()

        df = pd.DataFrame(records)
        # Normalize scores to [-1, 1] for consistency (no filtering).
        if "similarity_score" in df.columns:
            max_score = df["similarity_score"].abs().max()
            if max_score and max_score > 1:
                df["similarity_score"] = df["similarity_score"] / max_score
                logger.info(f"Normalized similarity scores (max was {max_score:.2f})")
        return df

    @staticmethod
    def _extract_record(result: Dict, rank: int, direction: str) -> Dict:
        # API uses plural keys: 'scores', 'pvals', 'qvals', 'zscores'.
        score = result.get("scores", result.get("score", result.get("combined_scores", 0.0)))

        # sig_id format: [batch]_[cell]_[time]:[drug_id]:[dose]
        sig_id = result.get("sig_id", "")
        drug_id = dose = time_point = ""
        cell_line = "Unknown"
        if sig_id and ":" in sig_id:
            parts = sig_id.split(":")
            if len(parts) >= 2:
                drug_id = parts[1]
            if len(parts) >= 3:
                dose = parts[2]
            first = parts[0] if parts else ""
            if "_" in first:
                sub = first.split("_")
                if len(sub) >= 2:
                    cell_line = sub[1]
                if len(sub) >= 3:
                    time_point = sub[2]

        drug_name = (
            result.get("pert_desc")
            or result.get("pert_iname")
            or result.get("name")
            or drug_id
            or "Unknown"
        )

        return {
            "rank": rank,
            "drug_name": drug_name,
            "drug_id": drug_id,
            "cell_line": cell_line,
            "similarity_score": float(score) if score else 0.0,
            "pvalue": result.get("pvals", result.get("pvalue", 1.0)),
            "dose": dose,
            "time": time_point,
            "signature_id": sig_id,
            "direction": direction,
        }


def aggregate_drug_scores(lincs_results: pd.DataFrame, aggregation: str = "median") -> pd.DataFrame:
    """Aggregate signatures per drug (per direction when available)."""
    if len(lincs_results) == 0:
        return pd.DataFrame()

    group_cols = ["drug_name", "direction"] if "direction" in lincs_results.columns else ["drug_name"]

    agg_funcs = {"similarity_score": aggregation, "pvalue": "min", "signature_id": "count"}
    if "cell_line" in lincs_results.columns:
        agg_funcs["cell_line"] = lambda x: "|".join(
            sorted(set(str(v) for v in x if v and str(v) != "Unknown"))
        )
    if "dose" in lincs_results.columns:
        agg_funcs["dose"] = lambda x: "|".join(sorted(set(str(v) for v in x if v)))

    aggregated = lincs_results.groupby(group_cols).agg(agg_funcs).reset_index()
    aggregated.rename(columns={"signature_id": "n_signatures"}, inplace=True)

    aggregated["abs_score"] = aggregated["similarity_score"].abs()
    aggregated = aggregated.sort_values("abs_score", ascending=False)
    aggregated.drop(columns=["abs_score"], inplace=True)
    aggregated.reset_index(drop=True, inplace=True)
    return aggregated


def plot_aggregated_barplot(
    agg: pd.DataFrame,
    output_path: Path,
    title: str,
    top_n: int = 20,
    color: str = "#377eb8",
) -> Optional[Path]:
    """Barplot of per-drug similarity_score with n_signatures annotated on top.

    Bar height = aggregated ``similarity_score``; the number above each bar is
    that drug's ``n_signatures`` count. Drugs are taken in the table's existing
    order (already sorted by |score|, strongest first).

    Returns the saved figure path, or None if plotting is unavailable/empty.
    """
    if agg is None or len(agg) == 0:
        logger.warning(f"  Skipping plot '{title}': no data.")
        return None

    try:
        import matplotlib
        matplotlib.use("Agg")  # headless / no display required
        import matplotlib.pyplot as plt
    except ImportError:
        logger.warning(
            f"  Skipping plot '{title}': matplotlib not installed "
            "(pip install matplotlib)."
        )
        return None

    data = agg.head(top_n).copy()
    labels = data["drug_name"].astype(str).tolist()
    scores = data["similarity_score"].astype(float).tolist()
    n_sigs = (
        data["n_signatures"].astype(int).tolist()
        if "n_signatures" in data.columns
        else [1] * len(data)
    )

    fig, ax = plt.subplots(figsize=(max(8, len(labels) * 0.55), 6))
    bars = ax.bar(range(len(labels)), scores, color=color, edgecolor="black", linewidth=0.5)

    # Annotate each bar with its number of signatures (above for +bars, below for -bars).
    score_range = (max(scores) - min(scores)) or 1.0
    offset = score_range * 0.02
    for bar, n, score in zip(bars, n_sigs, scores):
        x = bar.get_x() + bar.get_width() / 2
        if score >= 0:
            y, va = score + offset, "bottom"
        else:
            y, va = score - offset, "top"
        ax.text(x, y, str(n), ha="center", va=va, fontsize=8, fontweight="bold")

    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=8)
    ax.set_ylabel("Aggregated similarity_score")
    ax.set_title(title)
    ax.axhline(0, color="black", linewidth=0.8)
    ax.margins(y=0.15)  # headroom so annotations are not clipped
    fig.tight_layout()
    fig.savefig(output_path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    logger.info(f"  ✓ {output_path}")
    return output_path


# =============================================================================
# DEG -> gene signature
# =============================================================================
def _find_column(columns, candidates) -> Optional[str]:
    """Return the first column whose lowercase name matches any candidate."""
    lower = {c.lower(): c for c in columns}
    for cand in candidates:
        if cand in lower:
            return lower[cand]
    return None


def build_signature_from_degs(
    degs: pd.DataFrame,
    top_n: int = 100,
    padj_threshold: float = 0.05,
    log2fc_threshold: float = 1.0,
):
    """Replicate the pipeline's extract_signature on a raw DEG table.

    up   = top_n significant genes with the LARGEST  positive log2FC
    down = top_n significant genes with the SMALLEST negative log2FC
    """
    gene_col = _find_column(degs.columns, ["gene", "symbol", "gene_symbol", "genes"])
    if gene_col is None:
        # Fall back to the first non-numeric column, else the first column.
        gene_col = degs.columns[0]
    lfc_col = _find_column(
        degs.columns, ["log2foldchange", "log2fc", "logfc", "lfc", "l2fc"]
    )
    if lfc_col is None:
        raise ValueError(
            "Could not find a log2 fold-change column in the DEG file. "
            f"Columns present: {list(degs.columns)}"
        )
    padj_col = _find_column(degs.columns, ["padj", "adj.p.val", "fdr", "qvalue", "q_value"])
    pval_col = _find_column(degs.columns, ["pvalue", "p_value", "pval", "p.value"])

    logger.info(f"  gene column:   {gene_col}")
    logger.info(f"  log2FC column: {lfc_col}")
    logger.info(f"  padj column:   {padj_col or '(none)'}")

    df = degs.copy()
    df[lfc_col] = pd.to_numeric(df[lfc_col], errors="coerce")
    df = df.dropna(subset=[gene_col, lfc_col])

    # Significance filter (use padj, else pvalue, else no statistical filter).
    sig_col = padj_col or pval_col
    if sig_col is not None:
        df[sig_col] = pd.to_numeric(df[sig_col], errors="coerce").fillna(1.0)
        sig = df[(df[sig_col] < padj_threshold) & (df[lfc_col].abs() > log2fc_threshold)]
        logger.info(
            f"  significant genes ({sig_col} < {padj_threshold}, "
            f"|log2FC| > {log2fc_threshold}): {len(sig)}"
        )
        if len(sig) == 0:
            logger.warning("  No genes passed significance filter; using all genes by |log2FC|.")
            sig = df
    else:
        logger.warning("  No padj/pvalue column found; ranking all genes by |log2FC|.")
        sig = df

    up = (
        sig[sig[lfc_col] > 0]
        .nlargest(top_n, lfc_col)[gene_col]
        .astype(str)
        .tolist()
    )
    down = (
        sig[sig[lfc_col] < 0]
        .nsmallest(top_n, lfc_col)[gene_col]
        .astype(str)
        .tolist()
    )

    # Clean
    up = [g.strip() for g in up if g.strip() and g.strip().upper() != "NAN"]
    down = [g.strip() for g in down if g.strip() and g.strip().upper() != "NAN"]
    return up, down


def save_signature(up_genes, down_genes, output_dir: Path):
    max_len = max(len(up_genes), len(down_genes), 1)
    sig = pd.DataFrame({
        "up_genes": up_genes + [""] * (max_len - len(up_genes)),
        "down_genes": down_genes + [""] * (max_len - len(down_genes)),
    })
    path = output_dir / "gene_signature.csv"
    sig.to_csv(path, index=False)
    logger.info(f"  ✓ {path} ({len(up_genes)} up, {len(down_genes)} down)")


# =============================================================================
# Main
# =============================================================================
def main():
    parser = argparse.ArgumentParser(
        description="Standalone: generate lincs_results tables from a DEG CSV.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--degs", required=True, help="Path to DEG results CSV (degs.csv).")
    parser.add_argument("--output", default="lincs_results/", help="Output directory.")
    parser.add_argument("--top-n", type=int, default=100,
                        help="Top genes per direction for the signature AND results per direction.")
    parser.add_argument("--padj-threshold", type=float, default=0.05,
                        help="Significance threshold on padj/pvalue (default 0.05).")
    parser.add_argument("--log2fc-threshold", type=float, default=1.0,
                        help="Minimum |log2FC| for signature genes (default 1.0).")
    parser.add_argument("--timeout", type=int, default=180, help="API timeout seconds.")
    parser.add_argument("--max-retries", type=int, default=5, help="API retry attempts.")
    parser.add_argument("--top-plot", type=int, default=20,
                        help="Number of top drugs to show in each barplot (default 20).")
    parser.add_argument("--no-plots", action="store_true",
                        help="Skip generating the aggregated barplots.")
    args = parser.parse_args()

    degs_path = Path(args.degs)
    output_dir = Path(args.output)
    output_dir.mkdir(parents=True, exist_ok=True)

    logger.info("=" * 70)
    logger.info("LINCS RESULTS — STANDALONE GENERATOR")
    logger.info("=" * 70)

    if not degs_path.exists():
        logger.error(f"DEG file not found: {degs_path}")
        sys.exit(1)

    # --- Load DEGs & build signature ---------------------------------------
    logger.info(f"\nLoading DEGs: {degs_path}")
    try:
        degs = pd.read_csv(degs_path)
    except Exception as e:
        logger.error(f"Failed to read DEG file: {e}")
        sys.exit(1)
    logger.info(f"  {len(degs)} rows, columns: {list(degs.columns)}")

    logger.info("\nBuilding gene signature ...")
    up_genes, down_genes = build_signature_from_degs(
        degs,
        top_n=args.top_n,
        padj_threshold=args.padj_threshold,
        log2fc_threshold=args.log2fc_threshold,
    )
    logger.info(f"  ✓ {len(up_genes)} up genes, {len(down_genes)} down genes")
    logger.info(f"  Sample up:   {up_genes[:5]}")
    logger.info(f"  Sample down: {down_genes[:5]}")

    if not up_genes and not down_genes:
        logger.error("Empty signature — cannot query LINCS.")
        sys.exit(1)

    save_signature(up_genes, down_genes, output_dir)

    # --- Query L1000FWD -----------------------------------------------------
    logger.info("\n" + "=" * 70)
    logger.info("QUERYING L1000FWD")
    logger.info("=" * 70)
    client = L1000FWDClient(timeout=args.timeout, max_retries=args.max_retries)

    try:
        lincs_results = client.query_by_signature(up_genes, down_genes, top_n=args.top_n)
    except Exception as e:
        logger.error(f"\nLINCS query failed: {e}")
        logger.error("Tips: use real HUGO symbols; check https://maayanlab.cloud/l1000fwd/")
        sys.exit(1)

    if len(lincs_results) == 0:
        logger.warning("No matching drug signatures returned.")
        sys.exit(1)
    logger.info(f"✓ Retrieved {len(lincs_results)} signatures")

    # --- Save tables --------------------------------------------------------
    logger.info("\nSaving results ...")
    raw_file = output_dir / "lincs_results_raw.csv"
    lincs_results.to_csv(raw_file, index=False)
    logger.info(f"  ✓ {raw_file} ({len(lincs_results)} signatures)")

    opposite_df = pd.DataFrame()
    similar_df = pd.DataFrame()
    if "direction" in lincs_results.columns:
        opposite_df = lincs_results[lincs_results["direction"] == "opposite"].copy()
        similar_df = lincs_results[lincs_results["direction"] == "similar"].copy()

        opposite_agg = pd.DataFrame()
        similar_agg = pd.DataFrame()
        if len(opposite_df) > 0:
            opposite_df.to_csv(output_dir / "lincs_results_opposite.csv", index=False)
            logger.info(f"  ✓ lincs_results_opposite.csv ({len(opposite_df)} signatures)")
            opposite_agg = aggregate_drug_scores(opposite_df)
            opposite_agg.to_csv(output_dir / "lincs_opposite_aggregated.csv", index=False)
            logger.info(f"  ✓ lincs_opposite_aggregated.csv ({len(opposite_agg)} drugs)")

        if len(similar_df) > 0:
            similar_df.to_csv(output_dir / "lincs_results_similar.csv", index=False)
            logger.info(f"  ✓ lincs_results_similar.csv ({len(similar_df)} signatures)")
            similar_agg = aggregate_drug_scores(similar_df)
            similar_agg.to_csv(output_dir / "lincs_similar_aggregated.csv", index=False)
            logger.info(f"  ✓ lincs_similar_aggregated.csv ({len(similar_agg)} drugs)")

        # --- Barplots (similarity_score; n_signatures annotated on top) -----
        if not args.no_plots:
            logger.info("\nGenerating barplots ...")
            if len(opposite_agg) > 0:
                plot_aggregated_barplot(
                    opposite_agg,
                    output_dir / "lincs_opposite_aggregated_barplot.png",
                    title=f"Top {args.top_plot} OPPOSITE drugs (repurposing candidates)",
                    top_n=args.top_plot,
                    color="#e41a1c",
                )
            if len(similar_agg) > 0:
                plot_aggregated_barplot(
                    similar_agg,
                    output_dir / "lincs_similar_aggregated_barplot.png",
                    title=f"Top {args.top_plot} SIMILAR drugs (mechanism validation)",
                    top_n=args.top_plot,
                    color="#377eb8",
                )

    aggregated = aggregate_drug_scores(lincs_results)
    aggregated.to_csv(output_dir / "lincs_results_aggregated.csv", index=False)
    logger.info(f"  ✓ lincs_results_aggregated.csv ({len(aggregated)} unique drugs)")

    # --- Summary ------------------------------------------------------------
    logger.info("\n" + "=" * 70)
    logger.info("SUMMARY")
    logger.info("=" * 70)
    logger.info(f"Total signatures: {len(lincs_results):,}")
    logger.info(f"Unique drugs:     {lincs_results['drug_name'].nunique():,}")
    if len(opposite_df) > 0:
        logger.info("\nTop 15 repurposing candidates (OPPOSITE signature):")
        for idx, row in aggregate_drug_scores(opposite_df).head(15).iterrows():
            logger.info(
                f"  {idx + 1:2d}. {str(row['drug_name'])[:30]:30s} "
                f"Score: {row.get('similarity_score', 0):7.4f} "
                f"({int(row.get('n_signatures', 1))} sigs)"
            )

    logger.info("\n✅ DONE. Results in: %s", output_dir.absolute())


if __name__ == "__main__":
    main()
