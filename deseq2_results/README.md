# DESeq2 results

Made with the DESeq2 models in section 4 of `Turner_RNAseq_Manuscript.Rmd`.

## Result tables (open in Excel)

| File | Comparison | Genes tested | FDR < 0.05 | Up | Down | Used in the paper for |
|---|---|---|---|---|---|---|
| `1_baseline_45X_vs_46XX.csv` | Untreated 45,X vs untreated 46,XX | 16,045 | 7,871 | 3,940 | 3,931 | CD31, vWF, TIMP1, Tables S4 and S5 |
| `2_baseline_45X_vs_46XX_12sample_filter.csv` | Same as 1, but low counts were filtered using all 12 samples | 16,646 | 7,952 | 3,969 | 3,983 | 3,969 up / 3,983 down, Figure S4 |
| `3_interaction_karyotype_x_TGFb.csv` | TGF-β response in 45,X minus the response in 46,XX | 16,646 | 6,130 | 2,990 | 3,140 | LFCs in Results IVb, Table S6, Figure S9 |
| `4_TGFb_vs_control_in_45X.csv` | TGF-β vs control, 45,X only | 16,646 | 9,780 | 4,693 | 5,087 | Not quoted directly |
| `5_TGFb_vs_control_in_46XX.csv` | TGF-β vs control, 46,XX only | 16,646 | 7,487 | 3,527 | 3,960 | Not quoted directly |
| `6_TGFb_treated_45X_vs_46XX.csv` | TGF-β-treated 45,X vs TGF-β-treated 46,XX | 16,646 | 8,799 | 4,337 | 4,462 | Not quoted directly |

"Up" means a positive fold change. For files 1, 2 and 6 that is higher in 45,X. For files 4 and 5 it is higher with TGF-β.

**File 3 is not a fold change between two groups.** A positive value means the gene responds more to TGF-β in 45,X, or falls less. Use files 1, 4, 5 and 6 to see what each group does.

## Columns

| Column | Meaning |
|---|---|
| `ensembl_gene_id`, `gene` | Gene ID and symbol |
| `baseMean` | Average normalized count across samples |
| `log2FoldChange` | Log2 fold change (LFC) |
| `lfcSE` | Standard error of the LFC |
| `stat` | Test statistic. In file 3 it is a likelihood ratio, so it has no direction |
| `pvalue` | Raw p-value |
| `padj` | FDR-adjusted p-value. Blank means DESeq2 filtered the gene out |

## Other files

- `normalized_counts.csv`: normalized counts for all 12 samples.
- `dds_*.rds`: the DESeq2 models. In R, run `library(DESeq2)` and then `dds <- readRDS("dds_interaction_LRT.rds")`.
