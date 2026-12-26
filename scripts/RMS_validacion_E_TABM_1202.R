# E-TABM-1202. Locked before evaluating the external association.
# Public inputs: BioStudies E-TABM-1202 SDRF and NCBI GPL570 annotation.
# Discovery weights: archived GSE108022 PC1 rotation, sign reversed.
# Run via source(file.choose()) in R on Windows.
genes <- c("ETFDH", "HADHB", "ACO2", "ECH1", "PDHB", "DLD", "MDH1", "DLST", "SDHD", "SUCLG1", "FH", "PDHA1", "MDH2", "RETSAT", "DECR1", "ACAA1")
weights <- setNames(c(0.12939493466259205, 0.3217600000968318, 0.2343599091163004, 0.2128554378208597, 0.26051921555764823, 0.29389540850066276, 0.3598230457227626, 0.10082290802346133, 0.34445966632577163, 0.3358247341969525, 0.18906729346554838, 0.22966051421257994, 0.33070324376839777, 0.06002302117296365, 0.19279350469315232, 0.12471949306485475), genes)
exclude <- c("RMS049", "RMS051", "RMS055", "RMS057")
metadata <- data.frame(
  sample = c("RMS005", "RMS006", "RMS009", "RMS010", "RMS012", "RMS015", "RMS017", "RMS026", "RMS027", "RMS029", "RMS032", "RMS033", "RMS034", "RMS035", "RMS038", "RMS039", "RMS041", "RMS042", "RMS043", "RMS046", "RMS049", "RMS050", "RMS051", "RMS052", "RMS054", "RMS055", "RMS057", "RMS058", "RMS060", "RMS064", "RMS067", "RMS075", "RMS076", "RMS078", "RMS080", "RMS081", "RMS082", "RMS084", "RMS085", "RMS087", "RMS090", "RMS091", "RMS092", "RMS093", "RMS094", "RMS096", "RMS100", "RMS102", "RMS104", "RMS105", "RMS106", "RMS109", "RMS110", "RMS111", "RMS112", "RMS113", "RMS114", "RMS116", "RMS117", "RMS118", "RMS120", "RMS123", "RMS130", "RMS131", "RMS132", "RMS133", "RMS134", "RMS136", "RMS138", "RMS139", "RMS141", "RMS142", "RMS143", "RMS144", "RMS148", "RMS149", "RMS151", "RMS152", "RMS153", "RMS155", "RMS156", "RMS157", "RMS158", "RMS159", "RMS160", "RMS307", "RMS308", "RMS311", "RMS316", "RMS317", "RMS321", "RMS323", "RMS324", "RMS326", "RMS329", "RMS342", "RMS353", "RMS357", "RMS358", "RMS362", "RMS363"),
  cel = c("OD_005_U133_2.CEL", "OD_006_U133_2.CEL", "OD_009_U133_2.CEL", "OD_010_U133_2.CEL", "OD_012_U133_2.CEL", "OD_015_U133_2_2.CEL", "OD_017_U133_2.CEL", "OD_026_U133_2.CEL", "OD_027_U133_2.CEL", "OD_029_U133_2.CEL", "OD_032_U133_2.CEL", "OD_033_U133_2.CEL", "OD_034_U133_2.CEL", "OD_035_U133_2.CEL", "OD_038_U133_2.CEL", "OD_039_U133_2.CEL", "OD_041_U133_2.CEL", "OD_042_U133_2.CEL", "OD_043_U133_2.CEL", "OD_046_U133_2.CEL", "OD_049_U133_2.CEL", "OD_050_U133_2.CEL", "OD_051_U133_2.CEL", "OD_052_U133_2.CEL", "OD_054_U133_2.CEL", "OD_055_U133_2.CEL", "OD_057_U133_2.CEL", "OD_058_U133_2.CEL", "OD_060_U133_2.CEL", "OD_064_U133_2.CEL", "OD_067_U133_2.CEL", "OD_075_U133_2.CEL", "OD_076_U133_2.CEL", "OD_078_U133_2.CEL", "OD_080_U133_2.CEL", "OD_081_U133_2.CEL", "OD_082_U133_2.CEL", "OD_084_U133_2.CEL", "OD_085_U133_2.CEL", "OD_087_U133_2.CEL", "OD_090_U133_2.CEL", "OD_091_U133_2.CEL", "OD_092_U133_2.CEL", "OD_093_U133_2.CEL", "OD_094_U133_2.CEL", "OD_096_U133_2.CEL", "OD_100_U133_2.CEL", "OD_102_U133_2.CEL", "OD_104_U133_2.CEL", "OD_105_U133_2.CEL", "OD_106_U133_2.CEL", "OD_109_U133_2.CEL", "OD_110_U133_2.CEL", "OD_111_U133_2.CEL", "OD_112_U133_2.CEL", "OD_113_U133_2.CEL", "OD_114_U133_2.CEL", "OD_116_U133_2.CEL", "OD_117_U133_2.CEL", "OD_118_U133_2.CEL", "OD_120_U133_2.CEL", "OD_123_U133_2.CEL", "OD_130_U133_2.CEL", "OD_131_U133_2.CEL", "OD_132_U133_2.CEL", "OD_133_U133_2.CEL", "OD_134_U133_2.CEL", "OD_136_U133_2.CEL", "OD_138_U133_2.CEL", "OD_139_U133_2.CEL", "OD_141_U133_2.CEL", "OD_142_U133_2.CEL", "OD_143_U133_2.CEL", "OD_144_U133_2.CEL", "OD_148_U133_2.CEL", "OD_149_U133_2.CEL", "OD_151_U133_2.CEL", "OD_152_U133_2.CEL", "OD_153_U133_2.CEL", "OD_155_U133_2.CEL", "OD_156_U133_2.CEL", "OD_157_U133_2.CEL", "OD_158_U133_2.CEL", "OD_159_U133_2.CEL", "OD_160_U133_2.CEL", "OD_307_U133_2.CEL", "OD_308_U133_2.CEL", "OD_311_U133_2.CEL", "OD_316_U133_2.CEL", "OD_317_U133_2.CEL", "OD_321_U133_2.CEL", "OD_323_U133_2.CEL", "OD_324_U133_2.CEL", "OD_326_U133_2.CEL", "OD_329_U133_2.CEL", "OD_342_U133_2.CEL", "OD_353_U133_2.CEL", "OD_357_U133_2.CEL", "OD_358_U133_2.CEL", "OD_362_U133_2.CEL", "OD_363_U133_2.CEL"),
  fusion = c("Pax3", "Neg", "Neg", "Pax3", "Neg", "Pax3", "Pax3", "Pax3", "Neg", "Ncoa1", "Pax3", "Pax3", "Pax3", "Pax3", "Neg", "Neg", "Neg", "Pax3", "Neg", "Neg", "Pax3", "Neg", "Pax3", "Pax7", "Neg", "Neg", "Pax3", "Pax3", "Neg", "Neg", "Neg", "Neg", "Neg", "Neg", "Neg", "Neg", "Neg", "Neg", "Neg", "Neg", "Pax3", "Neg", "Neg", "Neg", "Neg", "Neg", "Neg", "Neg", "Pax3", "Pax3", "Pax7", "Pax3", "Neg", "Pax3", "Neg", "Pax7", "Pax7", "Neg", "Neg", "Neg", "Neg", "Pax3", "Pax3", "Neg", "Pax3", "Pax3", "Pax3", "Neg", "Pax3", "Pax7", "Pax3", "Neg", "Pax3", "Neg", "Neg", "Neg", "Pax7", "Neg", "Pax7", "Neg", "Neg", "Pax3", "Neg", "Neg", "Pax3", "Pax3", "Neg", "Neg", "Neg", "Pax7", "Pax3", "Neg", "Pax7", "Pax3", "Neg", "Neg", "Pax3", "Pax7", "Neg", "Pax3", "Neg")
)
annotation <- data.frame(probe = c("1555864_s_at", "200789_at", "200793_s_at", "200978_at", "200979_at", "200980_s_at", "201007_at", "202025_x_at", "202026_at", "202447_at", "203032_s_at", "203033_x_at", "204810_s_at", "205530_at", "208911_s_at", "209036_s_at", "209095_at", "211023_at", "213333_at", "214170_x_at", "214274_s_at", "215210_s_at", "215652_at", "217307_at", "217874_at", "218124_at", "230426_at", "244638_at", "33494_at"), gene = c("PDHA1", "ECH1", "ACO2", "MDH1", "PDHA1", "PDHA1", "HADHB", "ACAA1", "SDHD", "DECR1", "FH", "FH", "CKM", "ETFDH", "PDHB", "MDH2", "DLD", "PDHB", "MDH2", "FH", "ACAA1", "DLST", "SDHD", "ACO2", "SUCLG1", "RETSAT", "DLD", "SUCLG1", "ETFDH"))

main <- function() {
  packages <- c("affy", "hgu133plus2cdf")
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "))
  keep <- !metadata$sample %in% exclude
  meta <- metadata[keep, ]
  stopifnot(nrow(metadata) == 101L, nrow(meta) == 97L,
            !anyDuplicated(meta$sample), !anyDuplicated(meta$cel),
            all(meta$fusion %in% c("Neg", "Pax3", "Pax7", "Ncoa1")))

  input <- Sys.getenv("RMS_VALIDATION_DIR", file.path(path.expand("~"), "RMS_E_TABM_1202"))
  dir.create(input, showWarnings = FALSE)
  raw_file <- file.path(input, "E-TABM-1202.eSet.r")
  expected_bytes <- 232878485
  if (is.na(file.size(raw_file)) || file.size(raw_file) != expected_bytes) {
    old_timeout <- getOption("timeout")
    on.exit(options(timeout = old_timeout), add = TRUE)
    options(timeout = max(1800, old_timeout))
    temp_file <- tempfile(tmpdir = input)
    on.exit(unlink(temp_file), add = TRUE)
    url <- paste0("https://www.ebi.ac.uk/biostudies/files/E-TABM-1202/",
                  "E-TABM-1202.eSet.r")
    message("Downloading the original Affymetrix object (233 MB).")
    download.file(url, temp_file, mode = "wb")
    if (is.na(file.size(temp_file)) || file.size(temp_file) != expected_bytes) {
      stop("The download is incomplete.")
    }
    if (file.exists(raw_file)) unlink(raw_file)
    if (!file.rename(temp_file, raw_file)) stop("Could not save the download.")
  }
  archive <- new.env()
  load(raw_file, envir = archive)
  raw <- archive$study
  stopifnot(inherits(raw, "AffyBatch"))
  normalise_id <- function(x) toupper(sub("\\.CEL$", "", basename(x), ignore.case = TRUE))
  names_raw <- Biobase::sampleNames(raw)
  keys <- list(meta$cel, meta$sample, paste0("E_", meta$sample),
               paste0("RMSC_OD_HS_", sub("^RMS", "", meta$sample)))
  matches <- lapply(keys, function(k) match(normalise_id(k), normalise_id(names_raw)))
  complete <- vapply(matches, function(x) !anyNA(x) && !anyDuplicated(x), logical(1))
  if (!any(complete)) stop("Sample names do not match the BioStudies sample table.")
  indices <- matches[[which(complete)[1L]]]
  message("Normalising the 97 eligible arrays by RMA.")
  expression <- Biobase::exprs(affy::rma(raw[, indices]))
  stopifnot(identical(colnames(expression), names_raw[indices]),
            all(annotation$probe %in% rownames(expression)))
  log_expression <- vapply(c(genes, "CKM"), function(g) {
    probes <- annotation$probe[annotation$gene == g]
    colMeans(expression[probes, , drop = FALSE])
  }, numeric(nrow(meta)))
  stopifnot(all(is.finite(log_expression)), all(apply(log_expression, 2, sd) > 0))
  score <- drop(scale(log_expression[, genes]) %*% weights)
  obs <- data.frame(meta, score = score, CKM = log_expression[, "CKM"])

  association <- function(dat) {
    score_z <- as.numeric(scale(dat$score))
    ckm_z <- as.numeric(scale(dat$CKM))
    fit <- lm(score_z ~ ckm_z + factor(fusion), data = dat)
    x <- model.matrix(fit)
    leverage <- hatvalues(fit)
    if (any(leverage >= 1 - 1e-9)) stop("HC3 is undefined for this sample set.")
    inv <- solve(crossprod(x))
    hc3 <- inv %*% crossprod(x * as.numeric(residuals(fit) / (1 - leverage))) %*% inv
    se <- sqrt(hc3["ckm_z", "ckm_z"])
    beta <- coef(fit)[["ckm_z"]]
    df <- df.residual(fit)
    data.frame(n = nrow(dat), beta = beta, SE_HC3 = se,
               CI_lower = beta - qt(.975, df) * se,
               CI_upper = beta + qt(.975, df) * se,
               p = 2 * pt(-abs(beta / se), df))
  }
  # The NCOA1 singleton contributes to the unadjusted rank association.
  # The HC3 model uses the 96 tumours with negative, PAX3 or PAX7 status.
  rank_test <- cor.test(obs$score, obs$CKM, method = "spearman", exact = FALSE)
  set.seed(1202)
  bootstrap <- replicate(10000, {
    i <- sample.int(nrow(obs), replace = TRUE)
    cor(obs$score[i], obs$CKM[i], method = "spearman")
  })
  ci <- quantile(bootstrap, c(.025, .975), names = FALSE)
  unadjusted <- data.frame(n = nrow(obs), rho = unname(rank_test$estimate),
                           CI_lower = ci[1], CI_upper = ci[2], p = rank_test$p.value)
  adjusted <- association(obs[obs$fusion != "Ncoa1", ])
  write.csv(obs, file.path(input, "E_TABM_1202_observations.csv"), row.names = FALSE)
  print(unadjusted)
  print(adjusted)
  write.csv(unadjusted, file.path(input, "E_TABM_1202_spearman.csv"), row.names = FALSE)
  write.csv(adjusted, file.path(input, "E_TABM_1202_adjusted.csv"), row.names = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(input, "sessionInfo.txt"))
  message("Results saved in: ", normalizePath(input))
}
main()
