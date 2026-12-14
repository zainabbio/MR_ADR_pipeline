# R15_clustered_MR.R
# Clustered Mendelian randomization of the medication-use instrument sets.
#
# For every drug-ADR-indication combination audited in R14, the instruments are
# partitioned by MR-Clust into substantive clusters, a null cluster centred on
# zero, and a junk cluster of dispersed outliers. Instrument contamination is
# quantified as the change in the inverse-variance weighted estimate when the
# junk-cluster variants are removed.
#
# Inputs : indication_audit/*_per_SNP.tsv  (written by R14)
# Outputs: indication_audit/MRCLUST_all_pairs_summary.tsv
#          indication_audit/CONTAMINATION_table.tsv
#          indication_audit/<pair>_mrclust.tsv

library(data.table)
library(mrclust)

AUDIT_DIR <- file.path("indication_audit")
PROB      <- 0.80   # minimum inclusion probability for cluster membership
MIN_CLUST <- 4      # minimum variants for a cluster to be reported
MIN_SNP   <- 10     # minimum instruments for clustering to be attempted

# ---------------------------------------------------------------- helpers ----

ivw_or <- function(d) {
  if (nrow(d) < 3) return(NA_real_)
  exp(coef(lm(beta.out ~ 0 + beta.med, data = d, weights = 1 / se.out^2))[1])
}

attenuation <- function(or_all, or_excl) {
  if (is.na(or_all) || is.na(or_excl)) return(NA_real_)
  round(100 * (abs(log(or_all)) - abs(log(or_excl))) / abs(log(or_all)), 1)
}

read_pair <- function(f) {
  d <- fread(file.path(AUDIT_DIR, f))
  d[!is.na(beta.med) & !is.na(beta.out) & beta.med != 0]
}

cluster_pair <- function(d) {
  mr_clust_em(theta     = d$beta.out / d$beta.med,
              theta_se  = d$se.out / abs(d$beta.med),
              bx        = d$beta.med,
              by        = d$beta.out,
              bxse      = d$se.med,
              byse      = d$se.out,
              obs_names = d$rsid)
}

# ------------------------------------------------------------------- run ----

files <- list.files(AUDIT_DIR, pattern = "_per_SNP\\.tsv$")
message(length(files), " audited combinations")

summ <- rbindlist(lapply(files, function(f) {
  pair <- sub("_per_SNP\\.tsv$", "", f)
  d <- read_pair(f)
  if (nrow(d) < MIN_SNP)
    return(data.table(pair = pair, n_snp = nrow(d), status = "too few instruments"))

  res <- try(cluster_pair(d), silent = TRUE)
  if (inherits(res, "try-error"))
    return(data.table(pair = pair, n_snp = nrow(d), status = "clustering failed"))

  best <- as.data.table(res$results$best)
  fwrite(best, file.path(AUDIT_DIR, paste0(pair, "_mrclust.tsv")), sep = "\t")

  conf <- best[probability > PROB]
  sub  <- conf[!cluster_class %in% c("Null", "Junk")]
  keep <- sub[, .N, by = cluster][N >= MIN_CLUST]$cluster
  sub  <- sub[cluster %in% keep]
  big  <- if (nrow(sub)) sub[, .N, by = cluster][order(-N)][1]$cluster else NA_integer_

  data.table(
    pair = pair, n_snp = nrow(d), status = "ok",
    n_reportable_clusters = uniqueN(sub$cluster),
    n_in_largest   = if (!is.na(big)) nrow(sub[cluster == big]) else 0L,
    largest_mean   = if (!is.na(big)) round(unique(sub[cluster == big]$cluster_mean), 4) else NA_real_,
    largest_OR     = if (!is.na(big)) round(exp(unique(sub[cluster == big]$cluster_mean)), 3) else NA_real_,
    n_null         = nrow(conf[cluster_class == "Null"]),
    n_junk         = nrow(conf[cluster_class == "Junk"]),
    min_probability = round(min(best$probability), 3))
}), fill = TRUE)

fwrite(summ, file.path(AUDIT_DIR, "MRCLUST_all_pairs_summary.tsv"), sep = "\t")
print(summ[, .N, by = status])

# ---------------------------------------------------- contamination table ----

contam <- rbindlist(lapply(files, function(f) {
  pair <- sub("_per_SNP\\.tsv$", "", f)
  d <- read_pair(f)
  if (nrow(d) < MIN_SNP) return(NULL)
  res <- try(cluster_pair(d), silent = TRUE)
  if (inherits(res, "try-error")) return(NULL)

  best <- as.data.table(res$results$best)
  junk <- best[probability > PROB & cluster_class == "Junk"]$observation
  if (!length(junk)) return(NULL)

  or_all  <- ivw_or(d)
  or_excl <- ivw_or(d[!rsid %in% junk])
  data.table(pair = pair, n_snp = nrow(d), n_junk = length(junk),
             OR_all = round(or_all, 3), OR_excl_junk = round(or_excl, 3),
             pct_attenuation = attenuation(or_all, or_excl),
             junk_variants = paste(junk, collapse = ","))
}), fill = TRUE)

setorder(contam, -pct_attenuation)
fwrite(contam, file.path(AUDIT_DIR, "CONTAMINATION_table.tsv"), sep = "\t")
print(contam)
