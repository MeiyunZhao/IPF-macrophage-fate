# IPF-macrophage-fate

Analysis code for:

**Divergent fates of monocyte-derived macrophages after lung injury: a CHI3L1⁺CHIT1⁺ macrophage state links bleomycin injury to progression and mortality in idiopathic pulmonary fibrosis**

Meiyun Zhao, Yizhe He, Xiaowu Tan, Xu Wu (corresponding author: wx1048946906@126.com)

## What this repository contains

- `scripts/` – R scripts for the full analysis, numbered in the order they are run.
- `package_versions.txt` – versions of R, Bioconductor and every package used.

No data are included. All input data are public and must be downloaded from the sources below.

## Software

R 4.6.2 with Bioconductor 3.24. Main packages: Seurat 6.0.1, SeuratObject 5.4.0, harmony 2.0.5, monocle3 1.4.27, clusterProfiler 4.22.1, CellChat 2.2.0.9001, GEOquery 2.82.0, pROC 1.19.1, survival 3.8.12, data.table, dplyr, ggplot2, patchwork, openxlsx, org.Hs.eg.db and org.Mm.eg.db. See `package_versions.txt` for the complete list.

## Input data

| Data | Source | Used for |
| --- | --- | --- |
| GSE136831 | GEO | Human IPF single-cell cohort 1 |
| GSE135893 | GEO | Human IPF single-cell cohort 2 |
| GSE141259 | GEO | Mouse bleomycin time course |
| GSE82158 | GEO | Mouse lineage-tracing validation |
| GSE47460 | GEO | Bulk lung tissue validation |
| GSE32537 | GEO | Bulk lung tissue validation |
| GSE70866 | GEO | BAL cells, survival analysis |
| UKB-PPP cis-pQTL | Supplementary Table 9 of Sun et al., Nature 2023 | Mendelian randomization exposures |
| FinnGen R13, endpoint IPF | https://www.finngen.fi/en/access_results | Mendelian randomization outcome |

## How to run

1. Create a project folder and set it as the working directory (the scripts use `D:/lung_fibrosis_project`; change the path at the top of each script if yours differs).
2. Put downloaded files in `data/`. Results are written to `results/`.
3. Run the scripts in `scripts/` in numerical order.

## Licence

This code is shared for academic use. Please cite the article if you use it.
