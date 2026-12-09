# Smokers vs never smokers: a donor-level reanalysis of PBMC scRNA-seq

Reanalysis of public single-cell RNA-seq data from peripheral blood of current smokers and never smokers (Corleis et al. 2023, *Science Translational Medicine*; Single Cell Portal **SCP2410**). The goal is to compare smokers and never smokers properly, with donors as the unit of analysis, and to check which of the original blood findings hold up.

Analysis in Python (Scanpy) and R (Seurat), developed in VS Code.

## Why I redid this

This dataset was the basis of my MSc thesis (DTU, 2024). Looking back, that analysis had real problems:

- It pooled all cells and clustered them, but **never formally compared smokers with never smokers.**
- The conclusion that CD14, CCR2 and CD93 are upregulated in smokers wasn't tested. These are identity markers of classical monocytes, expressed by nearly every monocyte regardless of smoking, and the original authors reported no smoking-related change in CCR2 or CD93 in blood monocytes.
- The thesis described the donors as TB patients. They are healthy current and never smokers; the metadata labels every donor "normal".
- QC was applied to pooled cells instead of per donor, and red-cell hemoglobin genes dominated the variable-gene list.

This repo redoes the analysis from raw counts with per-donor QC and donor-level statistics.

## Data

- **Source:** [Single Cell Portal, SCP2410](https://singlecell.broadinstitute.org/single_cell/study/SCP2410)
- **Paper:** Corleis B, Tzouanas CN, et al. *Tobacco smoke exposure recruits inflammatory airspace monocytes that establish permissive lung niches for Mycobacterium tuberculosis.* Sci Transl Med. 2023;15(725):eadg3451.
- **Files used:** `PBMC_countsmatrix.mtx`, `PBMC_countsbarcodes.tsv`, `PBMC_countsfeatures.tsv`, `PBMC_alexandria_structured_metadata.txt`
- 36,405 cells, 9 donor IDs, Seq-Well S3

Raw data isn't included in this repo. Download the four files above into `data/raw/` to reproduce the analysis.

## Findings so far

### A duplicated donor in the public data
`volunteer_0513` (never smoker) and `volunteer_0531` (smoker) contain **identical data**: the same 4,893 cells, barcodes and count profiles. The same sample therefore appears on both sides of the comparison.

A genetic sex check (XIST vs Y-chromosome genes) shows the duplicated sample is female. Since 0531 is reported male, I assigned the data to 0513 and removed the 0531 copy. This assumes the reported sex for 0531 is correct. All other donors' reported sex matched their genetics.

### QC
| Filter | Threshold |
|---|---|
| Genes per cell | ≥ 150 |
| Mitochondrial reads | < 30% |
| Hemoglobin reads | < 20% |
| Count/gene outliers | > 5 MADs from the donor's own median |
| Doublets | Scrublet failed on this shallow data; handled with scDblFinder (R) |

**Result:** ~21,700 cells from 8 donors (4 smokers, 4 never smokers). Per-donor details are in `results/02_qc_retention_per_donor.csv`.

<!-- Replace ~21,700 with the exact number from 02_final_design.csv -->

## Limitations
- **Small sample:** 4 vs 4 donors. Results are reported as effect sizes and consistency across donors.
- **Sex is confounded with smoking status:** all smokers are male, and 3 of 4 never smokers are female. X/Y-linked genes are excluded from the DE interpretation.
- **Uneven quality:** two donors (0208, 0911) kept about a third of their cells after QC.
- **Missing donor:** smoker 0531's own data isn't in the public files.



## Repo structure

    notebooks/
      01_inspect_data.ipynb      data formats, metadata, donors and groups
      02_build_and_qc.ipynb      object building, per-donor QC, sex check, duplicate
    results/                     QC and design tables (CSV)
    figures/                     QC plots
    data/                        raw and processed data (not tracked)
    environment.yml              conda environment

## Reproduce

    conda env create -f environment.yml
    conda activate smoke-sc
    # download the 4 SCP2410 files into data/raw/
    # run the notebooks in order

## Progress
- [x] Data inspection
- [x] Per-donor QC, sex check, duplicated donor resolved
- [ ] Normalization, integration (Harmony), clustering, annotation (Scanpy)
- [ ] Same in Seurat, plus doublet detection with scDblFinder
- [ ] Cell-type composition: smokers vs never smokers
- [ ] Pseudobulk differential expression (DESeq2), including CD14, CCR2, CCR5, CD93
- [ ] Pathway enrichment and final write-up

## Author
Ishita Sehgal · MSc Biotechnology, Delhi Technological University


