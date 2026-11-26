# Revised differentiation-related score and CKM analysis

The differentiation-related score is the mean gene-wise standardised expression
of differentiated-cell markers minus the mean for progenitor markers. The gene
lists are the two consensus columns ("Genes present in at least 2 datasets")
in Table S4 of [Danielli et al. (2024)](https://doi.org/10.1038/s41467-024-50527-2).
Of the 168 progenitor and 208 differentiated markers present in the input,
CKM was removed from the differentiated list, leaving 207 differentiated markers.

With Python 3 and `numpy`, `pandas`, `scipy`, `matplotlib`, `openpyxl` and
`rdata==1.1.0` installed, run from the repository root:

```sh
python scripts/reproduce_ckm_revision.py \
  /path/to/GSE108022_GPL16791_filtrado_TMM.rds \
  /path/to/41467_2024_50527_MOESM7_ESM.xlsx \
  --output results/ckm_revision
```

The first input is the filtered, TMM-normalised edgeR object used in the study
([GSE108022](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE108022));
its preparation is documented by the existing GSE108022 scripts and audit.
The second input is Supplementary Data 4 from Danielli et al. The script uses
the committed historical R archive to align the 64 tumours, extract metabolic PC1
and verify both CKM expression and the original score against the reconstructed
values. It computes the revised score only after those checks pass.

The committed outputs include tumour-level values, Figure 4 correlations, model
coefficients and confidence intervals, and the two regenerated figures. Table 3
reports conventional inference. The model output additionally reports HC3
inference for the sensitivity analyses, including the 63- and 61-tumour fits.
The singleton PAX3–NCOA1 category has leverage 1 in the 64-tumour fit, so HC3
was calculated after excluding that observation.

This verification starts from the filtered TMM object and archived model frame.
The first Zenodo release, v0.1.0, contains the historical workflow. The revised
outputs are identified by their Git commit.
