# Sensitivity to individual normal skeletal muscle controls

Each normal control was omitted in turn (five runs for GSE108022 and three
for GSE28511). Each dataset also has an `all_controls` reference run.
The differential expression fits were checked against the original rankings
before the sensitivity analysis. The original 9,428-gene enrichment universe
and the list of 16 selected genes were fixed.

- [genes.csv](genes.csv) reports log2 fold changes, ranking statistics and FDR
  for the 16 genes. Negative effects indicate lower expression in RMS.
- [hallmark.csv](hallmark.csv) reports all 50 Hallmark gene sets for each run.
  `NES` is the normalised enrichment score and `padj` is the adjusted p-value.

All 16 genes retained negative fold changes across the eight exclusions.
All 13 Hallmark gene sets that showed concordant enrichment at FDR < 0.05
in both all-control fits retained their NES direction and FDR < 0.05 across
the exclusions.

## Run the analysis

The [R script](../../scripts/sensitivity_omit_one_control.R) is the exact
script used for the reported results. It requires edgeR, limma and fgsea.
Run it with the working directory set to the folder containing these
original processed inputs:

- `GSE108022_GPL16791_filtrado_TMM.rds`
- `ranking_GSE108022_RMS_vs_musculo_universo_comun_9428.rds`
- `ranking_GSE28511_RMS_vs_musculo_sonda_unica.rds`
- `GSE28511_primario_expression_log2.rds`
- `GSE28511_primario_diseno_muestras.csv`
- `MSigDB_Hallmark_Homo_sapiens.rds`

The repository's GSE108022, GSE28511 and Hallmark workflows document the
preparation of those inputs. The script saves the two CSVs and R session
information in a subfolder named `RMS_sensibilidad_controles`.
