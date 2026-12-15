# LungTSTS

We used single-cell RNA sequencing to identify nine markers of tumor-specific T cells in lung cancer. Four of these genes (**LAYN**, **TOX**, **MAGEH1** and **CXCR6**) make up the score we reported in the paper.

**Luo Z, Liu X, Chen Y, et al.** [Gene features of tumor-specific T cells relevant to immunotherapy, targeted therapy and chemotherapy in lung cancer](https://doi.org/10.1016/j.heliyon.2024.e28374). *Heliyon* **10**(7), e28374 (2024). [Full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10999884/) · [PubMed](https://pubmed.ncbi.nlm.nih.gov/38590880/)

This repository contains the R scripts for reference. The analyses start from processed data and objects saved during the study.

## Tumor-specific T cell score (TSTS)

[Analysis.R](Analysis.R#L568-L590) fits a LASSO Cox model with `glmnet`. It retains the nonzero coefficients at `lambda.min` and reverses their signs when calculating TSTS. Repeating the fit on another cohort can change both the selected genes and their weights.

The survival plot and the immune analyses use different cutoffs.

| Analysis | Cutoff in the code |
| --- | --- |
| [Kaplan–Meier plot](Analysis.R#L581-L591) | `surv_cutpoint` estimates a cutoff from the survival data. |
| [Expression and immune comparisons](Analysis.R#L618-L632) | Scores above the cohort median are high. Values at or below the median are low. |

## Guide to [Analysis.R](Analysis.R)

| Code | Analysis |
| --- | --- |
| [CD4](Analysis.R#L65-L130) and [CD8](Analysis.R#L195-L259) T cells | Cluster markers, tissue enrichment and cell densities on the UMAP |
| [Nine candidate genes](Analysis.R#L372-L391) | Expression across CD4 and CD8 clusters |
| [TCGA expression](Analysis.R#L486-L531) and [LUAD survival](Analysis.R#L534-L565) | Gene identifiers, sample matching and single-gene Cox models |
| [Differential expression](Analysis.R#L618-L650) and [enrichment](Analysis.R#L652-L694) | High versus low TSTS, Gene Ontology and Hallmark gene sets |
| [Immune profiles](Analysis.R#L700-L969) | Comparisons using precomputed immune signatures and cell abundance estimates |
| [T cell receptors and lymphoid structures](Analysis.R#L971-L1006) | TCR diversity and the correlation between TSTS and a tertiary lymphoid structure signature |

## Data and R objects

The study used data from [GSE131907](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131907), [GSE207422](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE207422) and TCGA lung adenocarcinoma (TCGA-LUAD). See [Methods, section 4.1](https://pmc.ncbi.nlm.nih.gov/articles/PMC10999884/) for the other cohorts. The processed Seurat objects, expression matrices, survival tables and immune estimates are not included here.

The single-cell sections read `Alldata.third.rds`, `CD4.rds` and `CD8.rds`. The metadata fields include `recluster`, `Tissue` and `Patient`. The first UMAP uses an existing Harmony reduction. The survival code matches expression profiles to `TCGA-LUAD.survival.tsv` using sample IDs and reads the outcome columns `X_OS` and `X_EVENT`.

The code assumes `main.path`, `save.data` and `save.pic` are set in the R session. Some sections also depend on objects created later in the file. For example, the [CD4 marker analysis](Analysis.R#L169-L176) uses `TCGA_GTEX_TPM` before the [expression import](Analysis.R#L488-L494).

## Helper functions

[Roeforcol.R](Roeforcol.R) computes observed-to-expected ratios. [densitypic.R](densitypic.R) plots cell densities and [modify_vlnplot.R](modify_vlnplot.R) defines `StackedVlnPlot`. The repository also includes [Delete.recluster.R](Delete.recluster.R) for reclustering and [Monoclepic.R](Monoclepic.R) for trajectory analysis.

## Code revisions

The [all-cell heatmap](Analysis.R#L281-L293) and the [CD4_FOXP3 correlation](Analysis.R#L397-L408) now use the calculated cluster means and patient fractions directly. This removes the [cell-type swaps](https://github.com/liuxuefei99/LungTSTS/blob/a9727d1fe67979bf0f4b28fae6252295bc206d56/Analysis.R#L281-L293) and the [row-specific offset](https://github.com/liuxuefei99/LungTSTS/blob/a9727d1fe67979bf0f4b28fae6252295bc206d56/Analysis.R#L397-L408) in the earlier code. The Cox model section reads nonzero weights by gene name regardless of the coefficient column label.

Checks used simulated inputs. The impact of these code changes on the study results has not been evaluated.
