# Smoking and blood immune cells: a donor-level reanalysis of Corleis et al. (2023)

This repository is a reanalysis of peripheral blood (PBMC) single-cell RNA-seq from current smokers and never smokers, published by Corleis et al. in *Science Translational Medicine* (2023) and shared on the Single Cell Portal as study **SCP2410** (Seq-Well S3).

I used this dataset for my MSc thesis. Looking back, that analysis had real problems, so I redid it from the raw counts, this time treating each donor, not each cell, as the unit of analysis.

## Summary

- **Smokers had a larger myeloid compartment in blood:** 40% vs 15% of cells, with every smoker above every never smoker (4 vs 4). Classical monocytes, basophils and immature granulocytes were all higher, but their proportions *within* the myeloid compartment didn't change. The lower share of CD4 T cells in smokers is mostly dilution by the extra myeloid cells.
- **CD14, CCR2, CCR5 and CD93 were not changed in smokers' classical monocytes** when tested per donor (fold changes 1.02–1.35, all p > 0.2). This agrees with the original paper's blood results and contradicts my thesis, which reported CD14, CCR2 and CD93 as increased.
- **The thesis result came from testing cells instead of donors.** On the same data, a cell-level test gives p-values as small as 10⁻³⁷, pointing the *opposite* way to the thesis claim, because of a sequencing-depth imbalance between groups.
- **No consistent inflammatory or interferon signature in smokers' blood** at the donor level. Pathway analysis suggested one, but it traced back to two outlier donors, RNA from other cell types, and stress-response genes.
- **The public data contains a duplicated sample.** One sample labelled as a smoker (volunteer_0531) is an exact copy of a never smoker (volunteer_0513).

## Why redo this

The thesis analysis had four main problems:

1. It never formally compared smokers with never smokers.
2. It claimed CD14, CCR2 and CD93 were higher in smokers without a proper test. These are classical monocyte identity markers, and the original paper found no smoking effect on CCR2 or CD93 in blood.
3. It described the donors as tuberculosis patients. They are healthy volunteers.
4. Quality control was done on all cells pooled together, not per donor.

The goal here was narrow: compare smokers and never smokers properly, with donors as the unit, and check the paper's blood findings and my thesis claims against that. Lung (BAL) data and the TB cohort are out of scope.

## Data

PBMC scRNA-seq from SCP2410 (Corleis et al., 2023), Seq-Well S3, raw UMI counts with gene symbols. The data can be downloaded from the [Single Cell Portal](https://singlecell.broadinstitute.org/single_cell/study/SCP2410) (a free account may be needed). Raw files go in `data/raw/`, which isn't tracked by git.

After QC and removing the duplicate, the design is 8 donors:

| Donor | Smoking status | Sex | Depth tier | Cells after QC |
|---|---|---|---|---|
| volunteer_0118 | smoker | male | shallow | 3,017 |
| volunteer_0208 | smoker | male | deep | 803 |
| volunteer_0425 | smoker | male | shallow | 4,477 |
| volunteer_07XX | smoker | male | shallow | 3,733 |
| volunteer_0513 | never smoker | female (inferred) | deep | 4,397 |
| volunteer_0911 | never smoker | male | shallow | 986 |
| volunteer_0924 | never smoker | female | deep | 2,115 |
| volunteer_1130 | never smoker | female | shallow | 2,165 |

21,693 cells in total.

### Problems found in the public data

**A duplicated sample.** volunteer_0513 (never smoker) and volunteer_0531 (smoker) contain identical data: the same 4,893 cells, barcodes and counts. X/Y gene expression shows the sample is female (XIST high, chrY genes near zero), while every other smoker is male. I kept it once, as 0513. The paper reports PBMC data from 5 smokers and 4 never smokers, which matches the public files *with* the duplicate. Whether the duplicate was also in the published analysis can't be determined from the public files.

**Two depth tiers.** Three donors (0208, 0513, 0924) have about 2,000–2,500 median genes per cell. The other five have about 230–600. That's roughly a 10-fold difference, and it's partly mixed up with smoking status (the deep tier has 1 smoker and 2 never smokers). Much of this project deals with this.

![Depth tiers](figures/07_depth_tiers_summary.png)

**Sex is confounded with smoking.** All four smokers are male, and three of the four never smokers are female. Sex can't be separated from smoking statistically, so X/Y-linked genes are flagged in every result.

## What I did

| Notebook | Step |
|---|---|
| `01_inspect_data` | Loaded the matrix (genes × cells, raw counts) and metadata. |
| `02_build_and_qc` | Per-donor QC: ≥150 genes, <30% mitochondrial, <20% hemoglobin reads, per-donor 5-MAD outliers on log counts and genes. Sex check with XIST and chrY genes, which found the duplicated sample. |
| `03_cluster_annotate` | Depth-aware embedding and marker-based annotation (details below). |
| `04a_export_for_R`, `04b_seurat_scdblfinder` | Doublet detection (scDblFinder) and an independent Seurat pipeline as a cross-check. |
| `05_composition` | Cell-type proportions per donor, smokers vs never smokers. |
| `06a_pseudobulk_and_figures`, `06b_deseq2` | Pseudobulk differential expression (DESeq2), including the four hypothesis genes. |
| `07_pathways_and_figures` | Pathway analysis (GSEA), per-donor signature scores, summary figures. |

### Clustering despite the depth difference

My first pass at clustering grouped cells by depth instead of by cell type. PC1 correlated 0.95 with genes per cell, and T cells split into a "deep" and a "shallow" island. Harmony on donor wasn't enough. What fixed it:

- Downsampling every cell to at most 1,000 counts, **for building the map and clusters only**. Full-depth counts were kept for every later test.
- Leaving technical gene groups out of the highly variable genes: mitochondrial, ribosomal, hemoglobin, X/Y, mucins, clone-named lncRNAs, and 40 neuronal/muscle genes that formed their own principal component.
- Regressing out original library depth and mitochondrial fraction before PCA, then Harmony on donor.

After that, the leading PCs reflected biology (platelets, monocytes vs T cells, B cells) with no correlation above 0.25 with depth.

### Annotation and cross-checks

Cell types were assigned from marker genes. Classical and non-classical monocytes were separated by subclustering. Intermediate monocytes, dendritic cells and pDCs couldn't be resolved at this depth.

- **CellTypist** (Immune_All_Low) labelled almost every shallow cell as "naive helper T cells", whatever its real identity, including platelets and plasma cells. It worked reasonably on deep cells only, so I used markers as the main evidence.
- **scDblFinder** flagged about 5% of cells as doublets (3.0–6.6% per donor). Almost none were called below 1,000 counts per cell, where doublets are close to undetectable.
- **An independent Seurat pipeline** (different HVG method, Louvain clustering, only 675 of 2,000 HVGs shared) reproduced classical monocytes, B cells, CD4 T cells, immature granulocytes, platelets and the cytotoxic group, with 79–91% agreement per cell type. NK cells and effector CD8 T cells couldn't be separated reliably by either pipeline, so they're analysed together. One Scanpy cluster first read as "low-depth T cells" scattered across T, B and monocyte clusters in Seurat, so it's labelled "unresolved" and left out.

![Cell types](figures/03_umap_celltypes.png)

## Results

### 1. Smokers have a larger myeloid compartment

Proportions were compared per donor with exact permutation tests (all 70 ways of splitting 8 donors into 4 + 4) and arcsine-square-root t-tests. The main analysis leaves out low-quality, unresolved, doublet and platelet cells. Results were checked using all cells and using only cells that Scanpy and Seurat labelled the same way.

| Cell type | Smokers | Never smokers | Permutation p |
|---|---|---|---|
| Myeloid compartment (all) | 40.3% | 15.2% | 0.029 |
| Classical monocytes | 28.9% | 10.7% | 0.029 |
| Basophils | 4.9% | 1.8% | 0.029 |
| Immature granulocytes | 3.4% | 0.3% | 0.029 |
| CD4 T cells | 30.2% | 49.6% | 0.029 |
| Cytotoxic (CD8 T + NK), B, plasma, non-classical monocytes | no difference | | 0.26–0.91 |

p = 0.029 is the smallest value possible with 4 vs 4, and it means every smoker was on one side of every never smoker. With 8 cell types tested, the lowest achievable FDR is 0.057, so none of these can reach FDR < 0.05 in this design.

Within each compartment, the proportions hardly differed. Classical monocytes made up about 70% of myeloid cells in both groups, and CD4 T cells were 51% vs 59% of lymphocytes (p = 0.34). So the pattern is one thing, a bigger myeloid compartment, and the lower CD4 share follows from it. Odds ratios barely changed after adjusting for depth tier (classical monocytes 3.0×, basophils 2.3×, immature granulocytes 6.7×, CD4 T 0.4×), though p-values rose to 0.04–0.13 with only 5 degrees of freedom left.

The paper didn't report blood composition, so this is a new observation on their data. It fits their model, where blood monocytes are the source of the monocytes that accumulate in smokers' airways.

![Composition by donor](figures/05_composition_by_donor.png)

### 2. CD14, CCR2, CCR5 and CD93 are not changed in smokers' monocytes

Raw counts were summed per donor within each cell type (pseudobulk) and compared with DESeq2. Cell types were tested only if every donor had at least 20 cells: CD4 T, cytotoxic, B cells and classical monocytes. The four genes were named in advance, so they're corrected for four tests (Bonferroni).

| Gene | Fold change (smokers / never) | 95% range | p |
|---|---|---|---|
| CD14 | 1.02 | 0.67–1.55 | 0.94 |
| CCR2 | 1.06 | 0.60–1.85 | 0.85 |
| CCR5 | 1.35 | 0.54–3.39 | 0.53 |
| CD93 | 1.04 | 0.66–1.65 | 0.87 |

The same held after adjusting for depth tier, using only consensus cells, using only high-quality monocytes, and after leaving out donor 0208. The data rule out large changes for CD14, CD93 and CCR2 (roughly beyond 1.5–2-fold). CCR5 has too few counts to say much.

This agrees with the paper, which found CCR2 and CCR5 changed only in airway monocytes, not blood, and CD93 on nearly all blood monocytes regardless of smoking. It contradicts my thesis.

![Hypothesis genes by donor](figures/06_hypothesis_genes_by_donor.png)

### 3. Why the thesis got it wrong: cells are not independent samples

The same four genes, tested the way my thesis did (Wilcoxon test, each monocyte treated as a separate sample):

| Gene | Cell-level p | Donor-level p | Detected in smoker cells | Detected in never-smoker cells |
|---|---|---|---|---|
| CD14 | 5 × 10⁻¹⁵ | 0.94 | 37% | 58% |
| CCR2 | 4 × 10⁻³⁷ | 0.85 | 15% | 38% |
| CCR5 | 1 × 10⁻¹¹ | 0.53 | 2% | 7% |
| CD93 | 5 × 10⁻²⁶ | 0.87 | 30% | 55% |

At the cell level, all four look strongly "lower in smokers", the opposite of what the thesis reported. The reason is depth: 74% of never-smoker monocytes come from deep libraries, against 4% of smoker monocytes, and these genes are detected far more often in deep libraries. A cell-level test mixes up donor and depth differences with smoking. Summing per donor and testing donors removes this.

![Cell-level vs donor-level](figures/07_cell_vs_donor_level.png)

### 4. Genome-wide differential expression

Few genes passed FDR < 0.1 in any cell type, and most of those were sex-linked (KDM5D, UTY, ZFY, USP9Y, PRKY up; XIST, TSIX down), as expected given the sex imbalance. The most consistent autosomal hit, MTND4P12 (lower in smokers in all three cell types tested), is a nuclear pseudogene of a mitochondrial gene and most likely reflects a technical difference in library preparation.

Monocyte genes such as CD14 came up as "significant" in T and B cells. These are monocyte transcripts leaking into lymphocyte samples (ambient RNA or undetected doublets), and smokers, with more monocytes, have more of them.

### 5. No consistent inflammatory signature in smokers' blood

Pathway analysis (GSEA on 50 Hallmark gene sets, with X/Y and mitochondrial genes removed) suggested that interferon, TNF-α/NF-κB, complement and inflammatory pathways were higher in smokers in all four cell types. That didn't hold up:

- **Interferon:** a per-donor interferon-α score was driven by one smoker (0208), who was far above everyone in every cell type. The other three smokers sat with the never smokers (permutation p = 0.26–0.49). Without 0208, the interferon-α enrichment disappeared.
- **TNF-α/NF-κB and inflammatory response:** GSEA enrichment survived removing 0208, but per-donor scores showed no smoking difference in any cell type (p = 0.06–0.77, no separation), including after removing immediate-early stress genes and myeloid genes. The group difference came mainly from one never smoker (0911, the shallowest library) scoring lowest everywhere.
- **Cross-contamination:** up to 46% of the genes driving these pathways in lymphocytes were myeloid genes (FCN1, S100A9, CD14), and the monocyte "inflammatory" signal was driven partly by T-cell genes (IL7R, CCR7, CD69).

With 4 donors per group, GSEA has to shuffle genes instead of donors. That treats co-regulated genes as independent and makes single-donor effects look significant. The donor-level scores are the more reliable test here. The paper's inflammatory findings were in airway monocytes, which this blood data doesn't address.

![Interferon score by donor](figures/07_ifn_alpha_score_by_donor.png)

## Thesis vs paper vs this reanalysis (blood)

| | MSc thesis | Corleis et al. (blood) | This reanalysis |
|---|---|---|---|
| CD14 in monocytes | up in smokers | change reported in airway monocytes only | no change |
| CCR2 in monocytes | up in smokers | no change in blood | no change |
| CCR5 in monocytes | not tested | no change in blood | no change (low counts) |
| CD93 in monocytes | up in smokers | ~100% of blood monocytes positive in both groups | no change |
| Blood composition | not tested | not reported | myeloid compartment larger in smokers |
| Unit of analysis | cells | cells (scRNA-seq tests) | donors |

## Limitations

- **4 vs 4 donors.** Effects can be consistent without reaching FDR < 0.05, and small effects can't be ruled out.
- **Sex is fully confounded with smoking.** All smokers are male. Composition differences could partly reflect sex.
- **Two depth tiers**, partly overlapping with smoking. Depth was handled at every step, but the one deep-tier smoker (0208) was the smoker closest to the never smokers on most measures.
- **Shallow data.** Some cell types (intermediate monocytes, DCs, pDCs) couldn't be resolved, a share of cells stayed unresolved or low quality, and doublets among low-count cells are mostly undetectable.
- **Immature granulocyte numbers in PBMC preparations** depend on sample handling, which isn't recorded in the metadata.
- **Ambient RNA wasn't removed**, and it visibly affects lymphocyte pseudobulk and pathway results.

## Reproducing this

**Python:** the conda environment in `environment.yml` (Python 3.11, scanpy, harmonypy, leidenalg, celltypist, gseapy). Two pins matter: `scipy` 1.13 (a `getnnz` error with newer versions) and `umap-learn` 0.5.7 (0.6.0 breaks `scanpy.pp.neighbors`).

**R:** R 4.4 or newer with Seurat 5, harmony, scDblFinder, SingleCellExperiment, DESeq2, org.Hs.eg.db and mclust. Exact versions are in `results/04_R_sessionInfo.txt` and `results/06_R_sessionInfo.txt`. Plots with colour bars are drawn in base R or Python because of a ggplot2 4.0 colour-bar error in my setup.

**Order:** run the notebooks in number order. Notebooks expect the project at `~/Desktop/Bioinformatics/smoking-pbmc-scrnaseq-reanalysis`; change `ROOT` in the first cell if yours is elsewhere. Large intermediate files are written to `data/processed/`, which isn't tracked.

## Repository layout

```
notebooks/   analysis notebooks, run in order (01 to 07)
results/     tables: QC, cluster summaries, composition tests, DE results, GSEA
figures/     all figures
data/        raw and processed data (not tracked)
```

## Reference

Corleis B, Tzouanas CN, Wadsworth MH 2nd, et al. Tobacco smoke exposure recruits inflammatory airspace monocytes that establish permissive lung niches for *Mycobacterium tuberculosis*. *Sci Transl Med*. 2023;15(726):eadg3451. doi:10.1126/scitranslmed.adg3451
