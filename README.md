# scrna-specificity

A single-cell RNA-seq analysis that does not just reproduce the standard pipeline,
but carries a **published methodology angle** into it: scoring expression
**specificity** on two axes -- cell type and tissue -- with a significance test,
and comparing it head-to-head against Scanpy's differential-expression marker caller.

> The angle: my published bulk RNA-seq metric **phi** (an extension of the EVE
> model with phylogenetic ANOVA, *J. Comput. Biol.*) scores cross-**tissue**
> specificity across mammalian species. Here I carry the same specificity lens
> into single-cell on two axes: cross-**cell-type** specificity (bone marrow) and
> cross-**tissue** specificity (four organs), and ask: *(1) how does tau, a
> scoring rule on per-cell-type means, compare to Scanpy's DE caller, fairly? (2) is the specificity
> statistically significant? (3) does the same lens recover canonical organ
> markers across tissues?*

## Architecture

```
CELL-TYPE AXIS  (bone marrow, 17 types)       TISSUE AXIS  (phi's original)
        │                                      4 organs, pseudobulk per tissue
  log-norm ▸ HVG ▸ PCA ▸ UMAP                           │
        │   [cell_type = truth]                         ▼
        ├──────────────┬───────────────┐          tissue-level tau
        ▼              ▼              ▼           → recovers Alb / Umod /
 rank_genes_groups  tau caller   phi-inspired        Gcg (no marker list)
 (DE test)          per-group    significance
        └──────┬───────┘         (Kruskal-Wallis + BH-FDR)
               ▼
   Fair comparison vs known markers
   (assignment / AUROC) + Jaccard robustness
```

## Data

**Tabula Muris Senis bone marrow** (Smart-seq2, 14,517 cells, 17 hematopoietic
cell types), from CZ cellxgene. Bone marrow gives clean, well-known hematopoietic
markers; looping over more tissues to recover the cross-tissue setting of the
original phi metric is the natural extension.

Download once (~323 MB) into `data/`:

```bash
mkdir -p data
curl -L -o data/tm-marrow.h5ad \
  https://datasets.cellxgene.cziscience.com/ed851cb0-43de-4d66-8a82-ef9a05113394.h5ad
```

cellxgene quirks the notebook handles: gene IDs are Ensembl (`feature_name` holds
the symbol); `X` is already log-normalized (raw counts in `adata.raw`); the
cell-type annotation is in `cell_type`.

**Cross-tissue (section 8):** four more organs (thymus, liver, pancreas, kidney --
all 10x 3' v2, so no cross-technology batch). Get them once with
`bash download_tissues.sh`.

## Run

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
python -m ipykernel install --user --name scrna-specificity --display-name "Python (scrna-specificity)"
# download the data (see Data section), then:
jupyter lab notebook.ipynb     # select the "Python (scrna-specificity)" kernel
```

`specificity.py` holds the reusable logic; `notebook.ipynb` is the narrative.

## Metrics reported

| Metric | What it answers |
|--------|-----------------|
| Precision / Recall / F1 | Does the caller's gene set match known markers? |
| Assignment accuracy | Is each marker assigned to the right cell type? |
| AUROC | Does the continuous tau score separate markers from non-markers? |
| Jaccard @ downsample | How stable is the top-specific set at 50% / 25% of cells? |

Both callers are compared **per-group top-25** (apples-to-apples). Precision is
reported but **not informative** here: `known_markers` is a small representative
subset, so most truly-specific genes count as false positives. Read assignment
accuracy and AUROC.

## Results

Fair **per-group top-25** comparison on Tabula Muris bone marrow (14,517 cells):

| caller | recall | assignment acc. | AUROC |
|--------|:------:|:---------------:|:-----:|
| specificity (tau), expr≥1.0 | 0.37 | **0.73** | 0.67 |
| specificity (tau), expr≥2.0 | 0.56 | 0.65 | 0.67 |
| baseline `rank_genes_groups` (Wilcoxon DE) | 0.56 | 0.65 | — |

Takeaway: tau **matches** the DE baseline on recall and assignment at expr≥2.0,
and assigns markers to the correct cell type *more* accurately at a lower
expression floor. Both callers use the same annotated `cell_type` groups (tau is
computed on per-cell-type pseudobulk means), so this compares two scoring rules
on the same labels, not a label-free method against a supervised one. With only
41 known markers, the differences amount to one or two genes, and no intervals
are reported. Top-specific
sets stay stable under downsampling (Jaccard 0.72 at 50%, 0.61 at 25% of cells).
Precision is low and not informative (small known-marker subset; see Metrics note).

**Significance (phi-inspired).** A Kruskal-Wallis test (BH-FDR) over the per-group
specific genes passes **425/425** at q<0.05, while only **7/60** high-tau,
near-zero-expression "noise" genes pass. Treat this as a filter for sparsity
artifacts, not as evidence of specificity: the groups tested are the same labels
the genes were selected on, and each cell is treated as an independent sample
(thousands per group, from a limited number of mice), so almost any selected gene will
pass. A donor-level test is listed under Next. The most
significant genes are textbook markers (Prss34 → basophil, Tigit → CD4 T cell).

**Cross-tissue (phi's original axis).** The same tau on the tissue axis (4 organs,
44,417 cells) recovers canonical organ markers without being given a marker list -- liver
Alb/Apoa1 (tau 0.92/0.96), kidney Umod/Lrp2 (0.99/0.99), pancreas Cpa1/Gcg/Iapp,
thymus Cd3e/Cd8a. Top tissue-specific hits are real organ genes (pancreatic
Gcg/Iapp/Chga, hepatic Serpina/Ahsg) -- closing the loop from phi's bulk
cross-tissue definition back to single-cell.

## Postmortem

1. **Cell-type axis:** under a fair per-group top-25 comparison, tau matches `rank_genes_groups` (recall ~0.56, assignment ~0.65 at expr≥2.0; assignment 0.73 > baseline at a lower expression floor). Both use the annotated cell types; the gap is one or two of 41 markers.
2. **Significance:** Kruskal-Wallis (BH-FDR) passes 425/425 per-group markers and rejects ~88% of high-tau near-zero-expression noise. Useful as a sparsity filter; not evidence of specificity, because it tests on the selection labels and treats cells as independent.
3. **Cross-tissue (phi's original axis):** the same tau on the tissue axis recovers canonical organ markers without a marker list (liver Alb/Apoa1, kidney Umod/Lrp2, pancreas Gcg/Iapp), closing the loop from phi's bulk cross-tissue definition back to single-cell.
4. **Two bugs worth narrating:** `rank_genes_groups` silently used `adata.raw` (raw counts) → `use_raw=False`; bare tau is dominated by near-zero-expression genes → expression gate + the significance test above.
5. **Next:** label-free groups (Leiden clusters), a donor-level significance test (pseudobulk per mouse), per-tissue cell-type specificity (cell-type × tissue), and a cross-species comparison to reconnect with phi's phylogenetic roots.

## Roadmap

- **Done:** tau specificity on two axes (cell-type + tissue), phi-inspired
  significance test (`phi_inspired_significance`, Kruskal-Wallis + BH-FDR), and a
  fair head-to-head evaluation harness vs the DE baseline.
- **Next:** label-free groups (Leiden clusters), a donor-level significance
  test (pseudobulk per mouse instead of per cell), per-tissue cell-type
  specificity (cell-type × tissue), and a
  cross-species single-cell comparison to reconnect with phi's phylogenetic roots.
