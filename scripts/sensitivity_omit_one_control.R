suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(fgsea)
})
# Run with source(file.choose(), chdir = TRUE) after extracting the ZIP.
input <- getwd()
output <- file.path(input, "RMS_sensibilidad_controles")
read_input <- function(name) readRDS(file.path(input, name))
rna <- read_input("GSE108022_GPL16791_filtrado_TMM.rds")
rr <- read_input("ranking_GSE108022_RMS_vs_musculo_universo_comun_9428.rds")
mr <- read_input("ranking_GSE28511_RMS_vs_musculo_sonda_unica.rds")
expr <- read_input("GSE28511_primario_expression_log2.rds")
md <- read.csv(file.path(input, "GSE28511_primario_diseno_muestras.csv"))
md <- md[match(colnames(expr), md$samplename), ]
rc <- c("NS127muscle", "NS128muscle", "NS129muscle", "NS132muscle", "NS134muscle")
stopifnot(all(rc %in% colnames(rna)), !anyDuplicated(colnames(rna)))
condition_rna <- ifelse(colnames(rna) %in% rc, "Normal", "RMS")
mc <- md$samplename[which(md$condicion == "Skeletal_muscle")]
fixed <- c("ETFDH","ACO2","HADHB","ECH1","MDH1","SDHD","DLD","MDH2",
           "RETSAT","PDHB","FH","PDHA1","DECR1","SUCLG1","DLST","ACAA1")
stopifnot(identical(colnames(expr), md$samplename),
          length(rc) == 5, length(mc) == 3, ncol(rna) == 69, ncol(expr) == 21,
          nrow(rr) == 9428, nrow(mr) == 9428, setequal(rr$gene, mr$gene),
          !anyDuplicated(rr$gene), !anyDuplicated(mr$gene), !anyDuplicated(mr$Probe_ID),
          all(fixed %in% rr$gene))
ri <- match(rr$gene, rna$genes$gene)
mi <- match(mr$Probe_ID, rownames(expr))
stopifnot(!anyNA(ri), !anyNA(mi))
hs <- read_input("MSigDB_Hallmark_Homo_sapiens.rds")
pathways <- lapply(split(trimws(as.character(hs$gene)), hs$gene_set), unique)
stopifnot(length(pathways) == 50)
fit_rna <- function(drop) {
  keep <- !colnames(rna) %in% drop
  dge <- rna[, keep, keep.lib.sizes = TRUE]
  if (length(drop)) dge <- normLibSizes(dge, method = "TMM")
  design <- model.matrix(~ factor(condition_rna[keep], levels = c("Normal", "RMS")))
  dge <- estimateDisp(dge, design, robust = TRUE)
  tab <- glmQLFTest(glmQLFit(dge, design, robust = TRUE), coef = 2)$table
  data.frame(gene = rr$gene, logFC = tab$logFC[ri],
             rank = (sign(tab$logFC) * sqrt(tab$F))[ri],
             FDR = p.adjust(tab$PValue, "BH")[ri])
}
fit_micro <- function(drop) {
  keep <- !colnames(expr) %in% drop
  design <- model.matrix(~ factor(md$condicion[keep], levels = c("Skeletal_muscle", "RMS")))
  fit <- eBayes(lmFit(expr[, keep, drop = FALSE], design), robust = TRUE)
  data.frame(gene = mr$gene, logFC = fit$coefficients[mi, 2],
             rank = fit$t[mi, 2], FDR = p.adjust(fit$p.value[, 2], "BH")[mi])
}
run <- function(dataset, fit, controls, original) {
  message(dataset, ": checking the full-control reference")
  base <- fit(character())
  stopifnot(isTRUE(all.equal(base$rank, original$ranking_stat, tolerance = 1e-5)),
            isTRUE(all.equal(base$logFC, original$logFC, tolerance = 1e-5)))
  genes <- list()
  hallmark <- list()
  for (id in c("all_controls", controls)) {
    message(dataset, ": ", id)
    tab <- if (id == "all_controls") base else fit(id)
    tab$dataset <- dataset
    tab$omitted_control <- id
    genes[[id]] <- tab[match(fixed, tab$gene), ]
    set.seed(20261007)
    fg <- as.data.frame(fgseaMultilevel(pathways, sort(setNames(tab$rank, tab$gene),
                                                      decreasing = TRUE),
                                       minSize = 15, maxSize = 500, eps = 0, nproc = 1))
    fg$dataset <- dataset
    fg$omitted_control <- id
    fg$leadingEdge <- NULL
    hallmark[[id]] <- fg
  }
  list(genes = do.call(rbind, genes), hallmark = do.call(rbind, hallmark))
}
r <- run("GSE108022", fit_rna, rc, rr)
m <- run("GSE28511", fit_micro, mc, mr)
dir.create(output, recursive = TRUE, showWarnings = FALSE)
for (name in names(r)) write.csv(rbind(r[[name]], m[[name]]),
                                 file.path(output, paste0(name, ".csv")), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(output, "sessionInfo.txt"))

message("Results saved in: ", normalizePath(output))
