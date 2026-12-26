# RMS metabolic transcriptomics

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24012820.svg)](https://doi.org/10.5281/zenodo.24012820)

**Zenodo DOI:** [10.5281/zenodo.24012820](https://doi.org/10.5281/zenodo.24012820) — associated with the first archived GitHub release, [v0.1.0](https://github.com/cbuitrag24/RMS_Metabolic_Transcriptomics/releases/tag/v0.1.0). Subsequent changes on `main` are not automatically included in that archived release.

Research repository accompanying a manuscript on concordant metabolic transcriptomic alterations in rhabdomyosarcoma (RMS) compared with normal skeletal muscle.

The tumour–normal comparison uses two public GEO datasets: [GSE108022](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE108022) (RNA sequencing; 64 RMS and 5 normal skeletal-muscle samples in the primary analysis) and [GSE28511](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE28511) (microarray; 18 RMS and 3 normal samples). It reports 13 concordantly enriched Hallmark gene sets, a shared set of 16 metabolic genes, and associations of a metabolic principal component with myogenic markers and CKM.

## Revised CKM analysis

The manuscript revision uses a differentiation-related score calculated without CKM.
See the [reproduction guide](docs/CKM_REVISION.md), [revised Figure 4](results/ckm_revision/Figure_4_CKM_excluded.pdf), [revised Figure 5](results/ckm_revision/Figure_5_CKM_excluded.pdf) and [Table 3](tables/Table_3_Adjusted_Models.md).
The original Figure 4–5 archive and R scripts 44–47 document the earlier analysis.

## External evaluation in E-TABM-1202 (Figure 6)

The association between CKM expression and the fixed 16-gene metabolic score was evaluated in 97 tumours from [BioStudies E-TABM-1202](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-TABM-1202), using [GPL570 probe annotation](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL570). Four tumours with potentially overlapping identifiers in GSE108022 were excluded before normalisation. Sample overlap could not be confirmed, and additional overlap under different identifiers cannot be ruled out.

- **Reproduce the analysis.** Install the Bioconductor packages `affy` and `hgu133plus2cdf`, then run `Rscript scripts/RMS_validacion_E_TABM_1202.R`. The [R script](scripts/RMS_validacion_E_TABM_1202.R) downloads the Affymetrix object (approximately 233 MB) and saves its outputs in `~/RMS_E_TABM_1202` by default. Set `RMS_VALIDATION_DIR` to use a different directory or reuse a downloaded `E-TABM-1202.eSet.r` file.
- **Inspect the archived outputs.** See the [97 sample-level observations](results/e_tabm_1202/E_TABM_1202_observations.csv), [Spearman correlation](results/e_tabm_1202/E_TABM_1202_spearman.csv), [fusion-adjusted model](results/e_tabm_1202/E_TABM_1202_adjusted.csv) and [R session information](results/e_tabm_1202/sessionInfo.txt).
- **Reproduce the figure.** Install `matplotlib`, `pandas` and `scipy`, then run `python scripts/reproduce_figure_6.py` from the repository root. The [plotting script](scripts/reproduce_figure_6.py) uses the archived observations and Spearman summary to write PDF and PNG files to `results/figures/`. See the [published Figure 6 PDF](results/figures/Figura_validacion_RMS_E_TABM_1202.pdf).

## Manuscript tables

These are Markdown transcriptions of the investigator-supplied manuscript tables; they do not replace the formatted submission documents.

- [Table 1 — Dataset characteristics](tables/Table_1_Dataset_Characteristics.md)
- [Table 2 — Sixteen metabolic genes](tables/Table_2_Metabolic_Genes.md)
- [Table 3 — Adjusted models](tables/Table_3_Adjusted_Models.md)
- [Supplementary Table S1 — Concordant Hallmark gene sets](tables/Supplementary_Table_S1_Hallmark.md)

The manuscript has **three main tables and one supplementary table (S1)**.

## Code, archived results and figures

- [R analysis scripts](scripts/) — original scripts and documented reconstruction scripts.
- [Shared Hallmark leading-edge associations](data/Hallmark_leadingEdge_genes_compartidos.csv) — derived input for the documented 16-gene selection.
- [Original Figure 4–5 statistical output](results/resultados_originales_Figuras_4_5.txt).
- [Compact original Figure 4–5 R objects](results/RMS_Figuras_4_5_objetos_originales.RData).
- [Figure 4 plotting script](scripts/46_generar_Figura_4_desde_objetos_originales.R) and [Figure 5 plotting script](scripts/47_generar_Figura_5_desde_modelo_original.R).
- [Figure 4–5 source and plotting guide](docs/FIGURAS_4_5_REPRODUCIBILIDAD.md).
- [Execution and dependencies guide](docs/GUIA_EJECUCION_Y_DEPENDENCIAS.md).
- [Table source-file guide](docs/TABLAS_MANUSCRITO_GUIA_ARCHIVOS.md).
- [Detailed reproducibility inventory](REPRODUCIBILITY_AUDIT.md).

## Reproducibility boundaries

This repository preserves code, derived data and original statistical objects, but **does not yet demonstrate complete end-to-end reproduction from the public GEO inputs**. The revised Figures 4 and 5 and their statistics were regenerated from the filtered TMM input and the archived model frame as described in the revised analysis guide.

---

## Historical RNA-seq workflow notes (preserved)

This directory contains R scripts supporting the differential expression analysis of GSE108022.

## RNA-seq analysis workflow

Run the scripts in the following order:

1. 14_preparar_diseno_DE.R
   Prepares sample metadata, platform assignments and the sample design table.

2. 15_preparar_counts_edgeR.R
   Constructs an unfiltered edgeR DGEList object from the original count matrix.

3. 22_preparar_analisis_primario_GPL16791.R
   Selects GPL16791 samples, filters low-expression genes and performs TMM normalisation.

4. 23_dispersion_QL_GPL16791.R
   Estimates dispersions and fits a robust quasi-likelihood model.

5. 24_DE_RMS_vs_Normal_GPL16791.R
   Performs the RMS-versus-normal differential expression test.

6. 26_corregir_tabla_DE_genes.R
   Generates the final differential expression tables while preserving gene identifiers and verifying statistical results.

## Important note

The definitive differential expression tables are those generated by script 26, with the suffix _CORREGIDO.

Script 24 is retained to document the original statistical workflow. Its preliminary CSV exports should not be used in place of the corrected tables.

## Data dependencies

The workflow requires the original GEO files GSE108022_counts_matrix.txt.gz, GSE108022_metadata.txt.gz and GSE108022_family.xml, as well as intermediate files generated by the preceding scripts.

The scripts currently use relative file paths and are intended to run from a common working directory containing their required inputs.

See the main repository README for the GEO accession and data source.

## Reproducibility status (2026-11-01)

The manuscript's 16-gene metabolic PCA (Figure 3) has been reproduced numerically and visually using a **documented reconstruction**, not the lost historical PCA script. The reconstruction is in [scripts/42_reconstruccion_PCA_metabolica_RMS_PENDIENTE_VALIDACION.R](scripts/42_reconstruccion_PCA_metabolica_RMS_PENDIENTE_VALIDACION.R). The filename is retained for continuity; validation results are recorded in [scripts/README.md](scripts/README.md).

**The entire manuscript is not yet reproducible end-to-end.** The 16-gene selection is now traceable to `data/Hallmark_leadingEdge_genes_compartidos.csv` and `scripts/43_verificar_seleccion_16_genes_metabolicos.R` (comparison with Table 2 verified; clean-environment execution not yet established). The revised differentiation score, Figures 4 and 5, and regression sensitivity analyses were verified from their processed inputs. Full raw-data-to-results execution remains to be established. See [REPRODUCIBILITY_AUDIT.md](REPRODUCIBILITY_AUDIT.md) for the tracked inventory. Do not interpret script presence as proof of successful rerunning.

## Reproducing the 16-gene metabolic selection

From the repository root, with R installed, run:

```sh
Rscript scripts/43_verificar_seleccion_16_genes_metabolicos.R
```

Input: `data/Hallmark_leadingEdge_genes_compartidos.csv`, a derived output of script 25 based on the two original GEO enrichment analyses. Output: `seleccion_16_genes_metabolicos_verificada.csv` in the current working directory. The script compares the pathway intersection to the manuscript's Table 2 list and stops if they differ. The source CSV and the resulting 16-gene intersection have been inspected; no claim is made that the entire pipeline has been rerun in a clean environment.
