"""
specificity.py -- cell-type specificity metrics for single-cell RNA-seq.

Methodology angle: this brings the perspective from a published bulk RNA-seq
tissue-specificity metric (phi -- EVE model extended with phylogenetic ANOVA,
J. Comput. Biol.) into the single-cell setting. Instead of scoring cross-TISSUE
specificity from bulk profiles, we score cross-CELL-TYPE specificity from
single-cell pseudobulk profiles, and compare this view head-to-head against
Scanpy's default differential-expression marker caller.

v1 (here): classic tau specificity index + a head-to-head evaluation harness.
v2 (roadmap): phi_inspired_significance() -- an across-cluster significance test
so we flag specificity that is statistically robust, not merely high-tau.
"""

import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.metrics import roc_auc_score


# ---------------------------------------------------------------------------
# Pseudobulk + specificity
# ---------------------------------------------------------------------------
def pseudobulk_by_group(adata, groupby, layer=None):
    """Mean expression per gene within each group -> (n_groups x n_genes) DataFrame.

    adata    : AnnData (use a normalized + log1p layer/X for sensible means)
    groupby  : obs column with the cell-type / cluster label
    layer    : optional layer name; defaults to adata.X
    """
    X = adata.layers[layer] if layer else adata.X
    groups = adata.obs[groupby].astype(str).values
    cats = pd.Index(pd.unique(groups))
    codes = pd.Categorical(groups, categories=cats).codes
    # sparse one-hot (n_groups x n_cells) @ X -> per-group sums, without densifying X
    onehot = sp.csr_matrix(
        (np.ones(len(codes)), (codes, np.arange(len(codes)))),
        shape=(len(cats), adata.n_obs),
    )
    summed = onehot @ X
    summed = np.asarray(summed.todense()) if sp.issparse(summed) else np.asarray(summed)
    n_per_group = np.asarray(onehot.sum(axis=1)).ravel()
    means = summed / n_per_group[:, None]
    return pd.DataFrame(means, index=cats, columns=list(adata.var_names))


def tau(profile_matrix):
    """Tau specificity index (Yanai et al. 2005), per gene.

    profile_matrix : (n_groups x n_genes) non-negative expression.
    Returns tau in [0, 1] per gene; 1 = perfectly specific to a single group,
    0 = uniformly expressed. Genes with no expression return NaN.
    """
    x = np.clip(np.asarray(profile_matrix, dtype=float), 0, None)
    n_groups = x.shape[0]
    xmax = x.max(axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        xhat = x / xmax
        tau_vals = (1.0 - xhat).sum(axis=0) / (n_groups - 1)
    tau_vals[xmax == 0] = np.nan
    return tau_vals


def specificity_table(adata, groupby, layer=None):
    """Per-gene tau + the group it is most specific to (argmax of the profile)."""
    prof = pseudobulk_by_group(adata, groupby, layer=layer)
    vals = prof.values
    tau_vals = tau(vals)
    argmax_group = np.asarray(prof.index)[np.argmax(vals, axis=0)]
    return pd.DataFrame(
        {"tau": tau_vals, "specific_to": argmax_group, "max_expr": vals.max(axis=0)},
        index=pd.Index(prof.columns, name="gene"),
    )


def top_specific_per_group(spec_tbl, n_top=25, expr_min=1.0):
    """Per cell type, take the n_top highest-tau genes above an expression floor.

    This matches the shape of rank_genes_groups (per-group top-N), so the tau
    caller can be compared apples-to-apples with the supervised baseline. The
    expr_min floor is essential: bare tau is dominated by near-zero-expression
    genes that are "specific" only as noise (max_expr ~ 0.003).
    """
    df = spec_tbl[spec_tbl["max_expr"] >= expr_min]
    parts = [sub.sort_values("tau", ascending=False).head(n_top)
             for _, sub in df.groupby("specific_to")]
    return pd.concat(parts)[["specific_to"]]


def phi_inspired_significance(adata, groupby, genes=None, layer=None):
    """Per-gene across-group significance via the Kruskal-Wallis H-test.

    phi extended the EVE model with phylogenetic ANOVA to test whether tissue
    specificity is statistically significant, not merely large. Single-cell has no
    phylogeny, so we instead test, per gene, whether its expression differs across
    the groups with a non-parametric Kruskal-Wallis test. This pairs with tau: a
    gene is "robustly specific" when tau is high AND the across-group difference is
    significant (not driven by a handful of noisy cells). Benjamini-Hochberg FDR.

    genes : optional subset (e.g. the high-tau candidates); KW over all ~20k genes
            is slow and usually pointless. Defaults to all var_names.
    Returns DataFrame indexed by gene with columns H, pval, qval, neg_log10_q.
    """
    from scipy.stats import kruskal

    genes = list(adata.var_names if genes is None else genes)
    gidx = [adata.var_names.get_loc(g) for g in genes]
    X = adata.layers[layer] if layer else adata.X
    Xc = X.tocsc() if sp.issparse(X) else X
    groups = adata.obs[groupby].astype(str).values
    masks = [groups == c for c in pd.unique(groups)]

    rows = []
    for g, j in zip(genes, gidx):
        col = Xc[:, j]
        col = col.toarray().ravel() if sp.issparse(col) else np.asarray(col).ravel()
        samples = [col[m] for m in masks]
        try:
            H, p = kruskal(*samples)
        except ValueError:            # identical values across all groups
            H, p = np.nan, 1.0
        rows.append((g, H, p))
    df = pd.DataFrame(rows, columns=["gene", "H", "pval"]).set_index("gene")

    # Benjamini-Hochberg FDR
    p = df["pval"].to_numpy()
    order = np.argsort(p)
    ranks = np.empty_like(order)
    ranks[order] = np.arange(1, len(p) + 1)
    q = p * len(p) / ranks
    q_sorted = np.minimum.accumulate(q[order][::-1])[::-1]
    qvals = np.empty_like(q)
    qvals[order] = np.clip(q_sorted, 0, 1)
    df["qval"] = qvals
    df["neg_log10_q"] = -np.log10(df["qval"].clip(lower=1e-300))
    return df


# ---------------------------------------------------------------------------
# Baseline: Scanpy rank_genes_groups -> same (gene -> group) shape
# ---------------------------------------------------------------------------
def markers_from_rank_genes(adata, groupby, n_top=25, method="wilcoxon"):
    """Build a gene -> group table from scanpy.tl.rank_genes_groups output.

    Runs rank_genes_groups if it has not been computed yet. Returns a DataFrame
    indexed by gene with a 'specific_to' column, so it can feed evaluate_caller()
    exactly like the tau-based caller does.
    """
    import scanpy as sc

    if "rank_genes_groups" not in adata.uns or adata.uns["rank_genes_groups"]["params"]["groupby"] != groupby:
        # use_raw=False: score on adata.X (log-normalized). Many curated h5ad files
        # (e.g. cellxgene) carry raw counts in adata.raw, which rank_genes_groups
        # would otherwise use by default and produce garbage on un-logged counts.
        sc.tl.rank_genes_groups(adata, groupby, method=method, use_raw=False)
    names = adata.uns["rank_genes_groups"]["names"]
    rows = []
    for group in names.dtype.names:
        for gene in names[group][:n_top]:
            rows.append((gene, group))
    # a gene can top-rank in several clusters; keep the first occurrence
    return (
        pd.DataFrame(rows, columns=["gene", "specific_to"])
        .drop_duplicates("gene")
        .set_index("gene")
    )


# ---------------------------------------------------------------------------
# Evaluation against known markers
# ---------------------------------------------------------------------------
def _normalize_markers(known_markers):
    """Accept {cell_type: [genes]} or DataFrame[gene, cell_type] -> {gene: cell_type}."""
    if isinstance(known_markers, dict):
        return {g: ct for ct, genes in known_markers.items() for g in genes}
    return dict(zip(known_markers["gene"], known_markers["cell_type"]))


def evaluate_caller(called_df, known_markers, scores=None):
    """Score a specificity caller against a known marker set.

    called_df : DataFrame indexed by gene with a 'specific_to' column -- the set
                of genes the method calls cell-type-specific, and where.
    known_markers : {cell_type: [genes]} or DataFrame[gene, cell_type] ground truth.
    scores : optional Series gene -> continuous specificity score over ALL genes
             (e.g. the tau column) used for AUROC. Skipped if None.

    Returns precision/recall/F1 of the called set against known markers,
    assignment_accuracy (did 'specific_to' match the marker's true cell type),
    and AUROC of the continuous score vs is-known-marker.
    """
    gene2ct = _normalize_markers(known_markers)
    marker_genes = set(gene2ct)
    called = set(called_df.index)

    tp = len(called & marker_genes)
    fp = len(called - marker_genes)
    fn = len(marker_genes - called)
    precision = tp / (tp + fp) if (tp + fp) else float("nan")
    recall = tp / (tp + fn) if (tp + fn) else float("nan")
    f1 = (2 * precision * recall / (precision + recall)) if (precision and recall) else float("nan")

    hits = called & marker_genes
    assign = [str(called_df.loc[g, "specific_to"]) == str(gene2ct[g]) for g in hits]
    assignment_accuracy = float(np.mean(assign)) if assign else float("nan")

    out = {
        "precision": precision,
        "recall": recall,
        "f1": f1,
        "assignment_accuracy": assignment_accuracy,
        "tp": tp,
        "fp": fp,
        "fn": fn,
        "n_markers": len(marker_genes),
    }
    if scores is not None:
        s = pd.Series(scores).dropna()
        y = s.index.isin(marker_genes).astype(int)
        if y.min() != y.max():
            out["auroc"] = float(roc_auc_score(y, s.values))
        else:
            out["auroc"] = float("nan")
    return out


def jaccard(set_a, set_b):
    """Jaccard overlap of two gene sets -- used for downsampling robustness."""
    a, b = set(set_a), set(set_b)
    return len(a & b) / len(a | b) if (a | b) else float("nan")
