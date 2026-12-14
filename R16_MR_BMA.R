# R16_MR_BMA.R
# Bayesian model averaging over competing exposures.
#
# For a drug-ADR pair audited against more than one candidate indication, the
# medication-use instruments are shared across the indication models. This
# script assembles those instruments into a single exposure matrix and uses
# MR-BMA to score every subset of {medication use, indication 1, ...} against
# the adverse reaction, so that attribution is not conditioned on one
# indication at a time. Model fit is assessed by Cochran's Q and influence by
# Cook's distance.
#
# Requires the MR-BMA source scripts (Zuber et al., Nat Commun 2020) in MR_BMA/.
#
# Inputs : indication_audit/*_per_SNP.tsv  (written by R14)
# Outputs: indication_audit/MRBMA_<stem>.tsv
#          indication_audit/MRBMA_diagnostics.tsv

library(data.table)

source(file.path("MR_BMA", "summary_mvMR_BF.R"))
source(file.path("MR_BMA", "summary_mvMR_SSS.R"))

AUDIT_DIR  <- file.path("indication_audit")
PRIOR_PROB <- 0.25
MAX_ITER   <- 10000

# ---------------------------------------------------------------- helpers ----

build_matrix <- function(stem, indications) {
  files <- file.path(AUDIT_DIR, paste0(stem, "_", indications, "_per_SNP.tsv"))
  if (!all(file.exists(files))) {
    message("missing: ", paste(basename(files[!file.exists(files)]), collapse = ", "))
    return(NULL)
  }
  first <- fread(files[1])
  m <- first[, .(rsid, drug = beta.med, by = beta.out, sey = se.out)]
  m[[indications[1]]] <- first$beta.ind
  for (k in seq_along(indications)[-1]) {
    nxt <- fread(files[k])[, .(rsid, ind = beta.ind)]
    setnames(nxt, "ind", indications[k])
    m <- merge(m, nxt, by = "rsid")
  }
  m[]
}

diagnostics <- function(m, bX, bY, exposures) {
  rbindlist(lapply(exposures, function(e) {
    fit <- lm(bY ~ 0 + bX[, e, drop = FALSE])
    q   <- sum(residuals(fit)^2)
    df  <- nrow(bX) - 1
    cd  <- cooks.distance(fit)
    data.table(exposure = e, n_snp = nrow(bX),
               Q = round(q, 1), df = df,
               Q_p = signif(pchisq(q, df, lower.tail = FALSE), 3),
               top_influential = m$rsid[which.max(cd)],
               cooks_distance = round(max(cd), 3),
               threshold = round(4 / nrow(bX), 3))
  }))
}

run_bma <- function(stem, indications, outcome, drop_variants = character(0)) {
  m <- build_matrix(stem, indications)
  if (is.null(m)) return(NULL)
  if (length(drop_variants)) m <- m[!rsid %in% drop_variants]
  message(stem, ": ", nrow(m), " shared instruments")

  exposures <- c("drug", indications)
  bX <- as.matrix(m[, ..exposures]) / m$sey
  bY <- as.matrix(m$by / m$sey)

  obj <- new("mvMRInput", betaX = bX, betaY = bY, snps = m$rsid,
             exposure = exposures, outcome = outcome)
  res <- summarymvMR_SSS(obj, kmin = 1, kmax = length(exposures),
                         prior_prob = PRIOR_PROB, max_iter = MAX_ITER)

  marginal <- as.data.table(sss.report.mr.bma(res, top = length(exposures)))
  setnames(marginal, c("exposure", "marginal_inclusion", "average_effect"))
  marginal[, stem := stem]
  fwrite(marginal, file.path(AUDIT_DIR, paste0("MRBMA_", stem, ".tsv")), sep = "\t")

  print(marginal)
  print(head(sss.report.best.model(res), 6))

  list(result = res, marginal = marginal,
       diagnostics = cbind(stem = stem, diagnostics(m, bX, bY, exposures)))
}

# ------------------------------------------------------------------- run ----

runs <- list(
  list(stem = "UKB_Atorvastatin_chole_ukb559",
       inds = c("ANGINA", "HICHOL", "LDL"),  out = "cholelithiasis"),
  list(stem = "FG_CD1_skin",
       inds = c("ASTHMA", "IBD", "RA"),      out = "drug skin eruption"),
  list(stem = "FG_CD1_anaphylaxis",
       inds = c("ASTHMA", "IBD", "RA"),      out = "drug anaphylaxis"),
  list(stem = "FG_CD1_urticaria",
       inds = c("ASTHMA", "IBD", "RA"),      out = "urticaria")
)

out <- lapply(runs, function(r) run_bma(r$stem, r$inds, r$out))
diag_all <- rbindlist(lapply(Filter(Negate(is.null), out), `[[`, "diagnostics"))
fwrite(diag_all, file.path(AUDIT_DIR, "MRBMA_diagnostics.tsv"), sep = "\t")
print(diag_all)

# Variants exceeding the 4/n influence threshold are removed and the model
# refitted, to separate instrument contamination from exposure collinearity.
refit <- run_bma("UKB_Atorvastatin_chole_ukb559",
                 c("ANGINA", "HICHOL", "LDL"), "cholelithiasis",
                 drop_variants = "rs4299376")
