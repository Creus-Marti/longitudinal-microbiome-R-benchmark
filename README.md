# 📖 Introduction

Code to reproduce the benchmark in:

> Creus-Martí, I. and Santonja, F. J. (2026) *Longitudinal Microbiome Analysis in R: Review and Selection Pipeline.* (under review).

The paper reviews R packages for longitudinal microbiome data and proposes a pipeline to choose a package based on the structure of the dataset and the research question. This repository contains the simulation study used to compare the packages that answer the same research question.

## 📊 Simulated datasets

Every scenario is simulated with two independent generators, so the results do not depend on a single data-generating mechanism:

- **microbiomeDASim** → Datasets I, II, III
- **SparseDOSSA2** (human stool template) → Datasets I′, II′, III′

| Dataset | Design | Scenarios |
|---|---|---|
| I / I′ | 8 taxa, control vs treated; 4 taxa follow a parabolic change in the middle of the series (treated group only) | 10 or 50 subjects per group × 15, 30 or 45 time points |
| II / II′ | 8 taxa, control vs treated; 4 taxa follow an oscillating trajectory, plus an independent random covariate | 10 or 50 subjects per group × 15, 30 or 45 time points |
| III / III′ | One subject; half of the taxa are paired (taxon B = taxon A + 1), the rest independent | 8 taxa × 15/30/45 time points; 16 taxa × 30/45 time points |

The simulated datasets contain no zeros.

## ⚖️ What is compared

For each research question, every package is run on the same simulated datasets and evaluated by:

- **Sensitivity** and **Specificity** against the known ground truth
- **Computation time** 

| Research question | Packages compared | Datasets |
|---|---|---|
| Trends over time | splinectomeR, MetaLonDA, parafac4microbiome, TEMPTED | I, I′ |
| Taxa associated with covariates | LongDat, NBZIMM | II, II′ |
| Networks (taxon–taxon interactions) | MicrobTiSDA, seqtime | III, III′ |
| Differences in microbiome abundance | LinDA, MaAsLin3, metaGEENOME, MetaLonDA, ZINQ-L| II, II′ |
| Clustering taxa | parafac4microbiome, TEMPTED, MicrobTiSDA | II, II′ |
| Clustering subjects | parafac4microbiome, TEMPTED, coda4microbiome | II, II′ |


## 🗂️ Repository structure

| File | Content |
|---|---|
| `Code.Rmd` | Full pipeline (simulation, package comparisons and session info), with the results shown in the paper |
| `Code.pdf` | Full pipeline (simulation, package comparisons and session info), with the results shown in the paper |
| `Code.R` | The same code as `Code.Rmd`, as a plain R script |
| `SI.txt` | Session information (R version, operating system and package versions) used to obtain the results in the paper |
| `input_data_heatmap.png` | Figure |
| `input_research_question_heatmat.pmg` | Figure |

Running the full pipeline takes a long time, so intermediate results are saved as `.RData` files. When one of these files already exists, the code loads it instead of recomputing it. To re-run a step from scratch, delete the corresponding file.

| File | Content |
|---|---|
| `Datasets_I*.RData`, `Datasets_II*.RData`, `Datasets_III*.RData` | Simulated datasets |
| `SplinecMeta*.RData`, `ParafacTempted*.RData` | Trends over time |
| `LongDatNBZIMM*.RData` | Taxa associated with covariates |
| `MicrobTiSDASeqtime*.RData` | Networks |
| `LinDAMaaslin3*.RData`, `MetaGEENOMEZINQL*.RData`, `MetaLonDADA*.RData`|  Differences in microbiome abundance|
| `ParafacTemptedClusterTaxa*.RData`, `MicrobTisDAClusterTaxa*.RData` | Clustering taxa |
| `Coda4*.RData`, `ParafacTemptedCluster*.RData` | Clustering subjects |
| `ChunkX.RData` | `sessionInfo()` of each chunk, combined at the end of the document |

*Files ending in `_prima` correspond to the SparseDOSSA2 datasets (I′, II′, III′).


## 📝 Citation

If you use this code, please cite the paper:

Creus-Martí, I. and Santonja, F. J. (2026) *Longitudinal Microbiome Analysis in R: Review and Selection Pipeline.* (under review).

