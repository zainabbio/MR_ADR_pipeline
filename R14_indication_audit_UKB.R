# =============================================================================
#  UK BIOBANK INDICATION-LIABILITY AUDIT  -  the 17 FDR-significant pairs
#  Project: /Users/zjan/Documents/MR_ADR_pipeline
#
#  HOW TO RUN (always this way):
#     source("/Users/zjan/Documents/MR_ADR_pipeline/ukb_indication_audit_run.R")
#
#  Needs: your OpenGWAS token in ~/.Renviron (OPENGWAS_JWT=...), valid until ~28 Dec 2026,
#         and the local LD reference in <project>/ld_ref/EUR.* (already downloaded).
#  Data are fetched from the OpenGWAS API (no large downloads). Clumping is local.
#  Results: <project>/indication_audit/UKB_<pair>_*.tsv and UKB_OVERVIEW_all_pairs.tsv
#  Finished pairs are skipped on re-run (delete their _overview.tsv to re-run).
# =============================================================================

# ============================== SETTINGS =====================================
proj <- "/Users/zjan/Documents/MR_ADR_pipeline"
LD_REF_BFILE <- file.path(proj, "ld_ref", "EUR")

# Medication-use GWAS (UK Biobank, BOLT-LMM, linear 0/1 scale) - Supplementary Table 2b
DRUGS <- list(
  Atorvastatin = list(id = "ukb-b-10008", ncase = 13850, ncontrol = 449100),
  Simvastatin  = list(id = "ukb-b-11268", ncase = 52430, ncontrol = 410500),
  Rosuvastatin = list(id = "ukb-b-13664", ncase = 2870,  ncontrol = 460100),
  Lipitor      = list(id = "ukb-b-18062", ncase = 3349,  ncontrol = 459600),
  Ezetimibe    = list(id = "ukb-b-6474",  ncase = 2701,  ncontrol = 460200),
  Ramipril     = list(id = "ukb-b-11895", ncase = 21450, ncontrol = 441500),
  Salbutamol   = list(id = "ukb-b-12301", ncase = 5499,  ncontrol = 457400),
  Metformin    = list(id = "ukb-b-14609", ncase = 11550, ncontrol = 451400),
  Insulin      = list(id = "ukb-b-15445", ncase = 4537,  ncontrol = 458400),
  Aspirin      = list(id = "ukb-b-8755",  ncase = 61700, ncontrol = 401200)
)

# ADR GWAS. scale = "linear" -> converted with K (Supplementary Table 2b); "logodds" as is
ADRS <- list(
  chole_GCST889  = list(id = "ebi-a-GCST90013889", scale = "logodds"),
  chole_ukb559   = list(id = "ukb-a-559",          scale = "linear", K = 0.02072),
  dizziness      = list(id = "ukb-b-5655",         scale = "linear", K = 0.003363),
  allergy_GCST899 = list(id = "ebi-a-GCST90013899", scale = "logodds"),
  allergy_GCST949 = list(id = "ebi-a-GCST90013949", scale = "logodds"),
  insomnia       = list(id = "ebi-a-GCST90013884", scale = "logodds")
)

# Indications. Fixed IDs are those of Supplementary Table 6c; "search" entries
# are found in OpenGWAS (largest UK Biobank ukb-b GWAS whose trait matches).
INDS <- list(
  LDL    = list(id = "ukb-d-30780_irnt", type = "quant"),
  SBP    = list(id = "ukb-b-20175", type = "quant"),
  BMI    = list(id = "ukb-b-19953", type = "quant"),
  ASTHMA = list(id = "ukb-b-18113", type = "cc", ncase = 53600, ncontrol = 409300),
  DIAB   = list(id = "ukb-b-10753", type = "cc", ncase = 22340, ncontrol = 439200),
  ANGINA = list(id = "ukb-b-8468",  type = "cc", ncase = 14830, ncontrol = 447100),
  HICHOL = list(search = "self-reported: high cholesterol$", type = "cc"),
  HTN    = list(search = "self-reported: hypertension$", type = "cc"),
  COPD   = list(search = "self-reported: (copd|chronic obstructive)", type = "cc"),
  T2D    = list(search = "self-reported: type 2 diabetes$", type = "cc"),
  T1D    = list(search = "self-reported: type 1 diabetes$", type = "cc"),
  MI     = list(search = "diagnosed by doctor: heart attack$", type = "cc")
)

# Indications audited for each drug (labelled indication first)
DRUG_INDS <- list(
  Atorvastatin = c("LDL", "HICHOL", "ANGINA"), Simvastatin = c("LDL", "HICHOL", "ANGINA"),
  Rosuvastatin = c("LDL", "HICHOL", "ANGINA"), Lipitor     = c("LDL", "HICHOL", "ANGINA"),
  Ezetimibe    = c("LDL", "HICHOL", "ANGINA"),
  Ramipril     = c("SBP", "HTN"),
  Salbutamol   = c("ASTHMA", "COPD"),
  Metformin    = c("DIAB", "T2D", "BMI"),
  Insulin      = c("DIAB", "T1D", "T2D"),
  Aspirin      = c("ANGINA", "MI")
)

# The 17 FDR-significant pairs (Supplementary Table 6a) with the published univariable OR
PAIRS17 <- list(
  c("Atorvastatin", "chole_GCST889", 0.8812), c("Atorvastatin", "chole_ukb559", 0.8678),
  c("Simvastatin",  "chole_GCST889", 0.8180), c("Simvastatin",  "chole_ukb559", 0.7981),
  c("Rosuvastatin", "chole_GCST889", 0.8816), c("Rosuvastatin", "chole_ukb559", 0.8614),
  c("Lipitor",      "chole_ukb559",  0.8354), c("Ezetimibe",    "chole_ukb559", 0.8829),
  c("Ramipril",     "dizziness",     1.847),
  c("Salbutamol",   "chole_GCST889", 1.139),  c("Salbutamol",   "allergy_GCST899", 1.450),
  c("Salbutamol",   "allergy_GCST949", 1.455),
  c("Metformin",    "insomnia",      1.432),  c("Metformin",    "chole_GCST889", 1.077),
  c("Insulin",      "allergy_GCST899", 1.086), c("Insulin",     "allergy_GCST949", 1.087),
  c("Aspirin",      "chole_GCST889", 0.6677)
)

RUN_ONLY  <- NULL    # e.g. "UKB_Ramipril_dizziness_SBP"; NULL = all
SKIP_DONE <- TRUE
P_MAIN <- 5e-8; P_FALLBACK <- 5e-6; MIN_SNPS <- 5; MIN_F <- 10
CLUMP_KB <- 10000; CLUMP_R2 <- 0.001
N_NULL_SNPS <- 5000  # random variants used to estimate the sample-overlap correlation
# =============================================================================


# ------------------------------- packages ------------------------------------
options(timeout = 3600)
for (p in c("data.table", "remotes", "bigsnpr"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
repos_mr <- c("https://mrcieu.r-universe.dev", "https://cloud.r-project.org")
for (p in c("TwoSampleMR", "ieugwasr"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p, repos = repos_mr)
if (!requireNamespace("MVMR", quietly = TRUE)) remotes::install_github("WSpiller/MVMR", upgrade = "never")
suppressPackageStartupMessages({ library(data.table); library(TwoSampleMR); library(MVMR) })

say <- function(...) cat(sprintf(...), "\n")
out_dir <- file.path(proj, "indication_audit"); dir.create(out_dir, showWarnings = FALSE)
if (Sys.getenv("OPENGWAS_JWT") == "") stop("OpenGWAS token not found. Add OPENGWAS_JWT to ~/.Renviron and restart R.")
if (!file.exists(paste0(LD_REF_BFILE, ".bed"))) stop("LD reference not found at ", LD_REF_BFILE)

# ------------------------------- API helpers ---------------------------------
retry <- function(expr_fun, tries = 4) {
  for (k in seq_len(tries)) {
    r <- tryCatch(expr_fun(), error = function(e) e)
    if (!inherits(r, "error")) return(r)
    say("    API retry %d (%s)", k, conditionMessage(r)); Sys.sleep(10 * k)
  }
  stop("OpenGWAS API failed: ", conditionMessage(r))
}

GWASINFO <- NULL
resolve_indication <- function(key) {
  x <- INDS[[key]]
  if (!is.null(x$id) && (x$type == "quant" || !is.null(x$ncase))) {
    if (x$type == "quant" && is.null(x$n)) {
      gi <- retry(function() ieugwasr::gwasinfo(x$id)); x$n <- gi$sample_size
    }
    INDS[[key]] <<- x; return(x)
  }
  if (is.null(GWASINFO)) GWASINFO <<- as.data.table(retry(function() ieugwasr::gwasinfo()))
  hit <- GWASINFO[grepl("^ukb-b-", id) & grepl(x$search, trait, ignore.case = TRUE)]
  if (!nrow(hit)) { say("  no OpenGWAS GWAS found for indication %s", key); return(NULL) }
  hit <- hit[order(-sample_size)][1]
  x$id <- hit$id; x$ncase <- hit$ncase; x$ncontrol <- hit$ncontrol; x$trait <- hit$trait
  say("  indication %s -> %s (%s; %s cases)", key, x$id, x$trait, format(x$ncase, big.mark = ","))
  INDS[[key]] <<- x; x
}

TOP_CACHE <- new.env()
tophits_all <- function(id, pval) {
  k <- paste(id, pval)
  if (!is.null(TOP_CACHE[[k]])) return(TOP_CACHE[[k]])
  x <- as.data.table(retry(function() ieugwasr::tophits(id, pval = pval, clump = 0)))
  assign(k, x, envir = TOP_CACHE); x
}

ASSOC_CACHE <- new.env()
assoc <- function(rsids, id) {
  rsids <- unique(rsids[grepl("^rs", rsids)])
  have <- if (!is.null(ASSOC_CACHE[[id]])) ASSOC_CACHE[[id]] else data.table()
  need <- setdiff(rsids, have$rsid)
  if (length(need)) {
    chunks <- split(need, ceiling(seq_along(need) / 400))
    got <- rbindlist(lapply(chunks, function(ch)
      as.data.table(retry(function() ieugwasr::associations(ch, id, proxies = 0)))), fill = TRUE)
    if (nrow(got)) {
      got <- got[, .(rsid, chr = as.integer(chr), pos = as.numeric(position), ea = toupper(ea),
                     nea = toupper(nea), eaf = as.numeric(eaf), beta = as.numeric(beta),
                     se = as.numeric(se), p = as.numeric(p))]
      got <- got[!duplicated(rsid)]
    }
    have <- rbind(have, got, fill = TRUE)
    assign(id, have, envir = ASSOC_CACHE)
  }
  have[rsid %in% rsids]
}

# --------------------------------- clumping ----------------------------------
BIM <- fread(paste0(LD_REF_BFILE, ".bim"), header = FALSE,
             col.names = c("chr", "rsid", "cm", "pos", "a1", "a2"))
clump_local <- function(rsid, pval) {
  dat <- data.table(rsid, pval)[!duplicated(rsid)]
  dat[, idx := match(rsid, BIM$rsid)]; dat <- dat[!is.na(idx)][order(idx)]
  if (nrow(dat) <= 1) return(dat$rsid)
  kept <- unlist(lapply(split(dat, BIM$chr[dat$idx]), function(dc) {
    if (nrow(dc) == 1) return(dc$rsid)
    tmp <- tempfile("ldclump_")
    rds <- bigsnpr::snp_readBed2(paste0(LD_REF_BFILE, ".bed"), backingfile = tmp, ind.col = dc$idx)
    obj <- bigsnpr::snp_attach(rds)
    G <- bigsnpr::snp_fastImputeSimple(obj$genotypes, method = "mean2")
    keep <- bigsnpr::snp_clumping(G, infos.chr = as.integer(BIM$chr[dc$idx]), infos.pos = BIM$pos[dc$idx],
                                  S = -log10(pmax(dc$pval, 1e-300)), thr.r2 = CLUMP_R2, size = CLUMP_KB)
    rm(obj, G); unlink(paste0(tmp, c(".bk", ".rds")))
    dc$rsid[keep]
  }))
  kept
}

INST_CACHE <- new.env()
instruments <- function(id) {
  if (!is.null(INST_CACHE[[id]])) return(INST_CACHE[[id]])
  res <- NULL
  for (thr in c(P_MAIN, P_FALLBACK)) {
    th <- tophits_all(id, thr)
    th <- th[grepl("^rs", rsid) & (as.numeric(beta) / as.numeric(se))^2 > MIN_F]
    kept <- clump_local(th$rsid, as.numeric(th$p))
    res <- list(rsid = kept, threshold = thr)
    if (length(kept) >= MIN_SNPS) break
  }
  assign(id, res, envir = INST_CACHE); res
}

# ------------------------------- harmonising ---------------------------------
to_logodds <- function(dt, K) { dt[, `:=`(beta = beta / (K * (1 - K)), se = se / (K * (1 - K)))]; dt }

align <- function(ref, x) {
  # ref: rsid, ea, nea ; returns x's beta/se/p aligned to ref's effect allele
  m <- merge(ref[, .(rsid, ea_r = ea, nea_r = nea)], x[, .(rsid, ea, nea, beta, se, p)], by = "rsid")
  m[ea == nea_r & nea == ea_r, beta := -beta]
  m <- m[(ea == ea_r & nea == nea_r) | (ea == nea_r & nea == ea_r)]
  m[, .(rsid, beta, se, p)]
}

# ------------------------------ statistics -----------------------------------
in_mhc <- function(chr, pos) chr == 6 & pos > 25e6 & pos < 34e6
ivw <- function(b_out, se_out, b_exp) {
  if (length(b_out) < 3) return(c(b = NA, se = NA, p = NA))
  fit <- lm(b_out ~ 0 + b_exp, weights = 1 / se_out^2)
  s <- summary(fit); b <- unname(coef(fit)[1]); se <- s$coefficients[1, 2] / min(1, s$sigma)
  c(b = b, se = se, p = 2 * pnorm(-abs(b / se)))
}
r_trait <- function(b, se, eaf, m) {
  if (m$type == "cc") abs(get_r_from_lor(b, eaf, m$ncase, m$ncontrol, m$ncase / (m$ncase + m$ncontrol)))
  else abs(get_r_from_bsen(b, se, m$n))
}
n_trait <- function(m) if (m$type == "cc") m$ncase + m$ncontrol else m$n

audit_instruments <- function(d, med_meta, ind_meta) {
  d <- copy(d); n <- nrow(d)
  d[, F.med := (beta.med / se.med)^2]
  d[, r.med := r_trait(beta.med, se.med, eaf, med_meta)]
  d[, r.ind := r_trait(beta.ind, se.ind, eaf, ind_meta)]
  d[, steiger.z := (atanh(r.ind) - atanh(r.med)) / sqrt(1 / (n_trait(ind_meta) - 3) + 1 / (n_trait(med_meta) - 3))]
  d[, ind.primary := steiger.z > qnorm(0.975)]
  d[, ind.share := r.ind^2 / (r.ind^2 + r.med^2)]
  d[, ind.assoc := p.ind < 0.05 / n]
  d[, mhc := in_mhc(chr, pos)]
  fit <- lm(beta.med ~ beta.ind, data = d, weights = 1 / se.med^2)
  list(summary = data.table(
         nsnp = n, mean_F = mean(d$F.med), min_F = min(d$F.med),
         prop_ind_p5e8 = mean(d$p.ind < 5e-8), prop_ind_p1e5 = mean(d$p.ind < 1e-5),
         prop_ind_bonf = mean(d$ind.assoc),
         prop_ind_concordant = mean(d$ind.assoc & sign(d$beta.med) == sign(d$beta.ind)),
         prop_ind_primary_steiger = mean(d$ind.primary, na.rm = TRUE),
         median_ind_share = median(d$ind.share, na.rm = TRUE),
         R2_med_on_ind = summary(fit)$r.squared, n_mhc = sum(d$mhc)),
       snps = d)
}

shared_loci <- function(med, ind, window = 5e5) {
  hit <- med[, .(shared = any(ind$chr == chr & abs(ind$pos - pos) < window)), by = .(rsid, chr, pos)]
  data.table(n_med_loci = nrow(hit), n_shared_with_ind = sum(hit$shared), prop_shared = mean(hit$shared))
}

exclusion_sensitivity <- function(s) {
  sets <- list(all = rep(TRUE, nrow(s)),
               excl_ind_p5e8 = s$p.ind >= 5e-8, excl_ind_p1e5 = s$p.ind >= 1e-5,
               excl_ind_bonf = !s$ind.assoc, excl_ind_steiger = !s$ind.primary,
               excl_mhc = !s$mhc, excl_bonf_and_mhc = !s$ind.assoc & !s$mhc,
               only_ind_assoc = s$ind.assoc)
  rbindlist(lapply(names(sets), function(k) {
    dd <- s[which(sets[[k]])]; e <- ivw(dd$beta.out, dd$se.out, dd$beta.med)
    mF <- if (nrow(dd)) mean(dd$F.med) else NA_real_
    data.table(set = k, nsnp = nrow(dd), mean_F = mF, b = e[["b"]], se = e[["se"]], p = e[["p"]],
               OR = exp(e[["b"]]), lci = exp(e[["b"]] - 1.96 * e[["se"]]), uci = exp(e[["b"]] + 1.96 * e[["se"]]),
               identifiable = nrow(dd) >= MIN_SNPS && isTRUE(mF >= MIN_F) && !is.na(e[["b"]]))
  }))
}

indication_interaction <- function(s) {
  dd <- copy(s)[, flag := as.numeric(ind.assoc)]
  if (sum(dd$flag) < 2 || sum(1 - dd$flag) < 2)
    return(data.table(term = "too few SNPs in one group", b = NA_real_, se = NA_real_, p = NA_real_))
  fit <- lm(beta.out ~ 0 + beta.med + beta.med:flag, data = dd, weights = 1 / se.out^2)
  sm <- summary(fit); cf <- sm$coefficients; se <- cf[, 2] / min(1, sm$sigma)
  dd[, `:=`(wr = beta.out / beta.med, wr.se = se.out / abs(beta.med))]
  ct <- summary(lm(wr ~ ind.share, data = dd, weights = 1 / wr.se^2))$coefficients
  data.table(term = c("effect_in_non_indication_SNPs", "difference_in_indication_SNPs", "trend_with_indication_share"),
             b = c(cf[, 1], ct[2, 1]), se = c(se, ct[2, 2]), p = c(2 * pnorm(-abs(cf[, 1] / se)), ct[2, 4]))
}

conditional_F <- function(dm, rho) {
  bx <- as.matrix(dm[, .(beta.med, beta.ind)]); sx <- as.matrix(dm[, .(se.med, se.ind)])
  r_in <- format_mvmr(BXGs = bx, BYG = dm$beta.out, seBXGs = sx, seBYG = dm$se.out, RSID = dm$rsid)
  f0 <- suppressWarnings(strength_mvmr(r_in, gencov = 0))
  f1 <- strength_mvmr(r_in, gencov = phenocov_mvmr(matrix(c(1, rho, rho, 1), 2), sx))
  est <- ivw_mvmr(r_in)
  data.table(nsnp = nrow(dm), rho_null_snps = rho,
             condF_drug_gencov0 = f0[[1]], condF_ind_gencov0 = f0[[2]],
             condF_drug_overlap = f1[[1]], condF_ind_overlap = f1[[2]],
             b_drug_adj = est[1, 1], se_drug_adj = est[1, 2], p_drug_adj = est[1, 4],
             b_ind_adj = est[2, 1], se_ind_adj = est[2, 2], p_ind_adj = est[2, 4])
}

# random variants for the sample-overlap correlation
set.seed(1)
NULL_RSIDS <- sample(BIM$rsid[grepl("^rs", BIM$rsid)], N_NULL_SNPS)
RHO_CACHE <- new.env()
overlap_rho <- function(id1, id2, K1 = NULL, K2 = NULL) {
  k <- paste(id1, id2); if (!is.null(RHO_CACHE[[k]])) return(RHO_CACHE[[k]])
  a <- assoc(NULL_RSIDS, id1); b <- assoc(NULL_RSIDS, id2)
  ab <- merge(a[, .(rsid, ea, nea, z1 = beta / se, p1 = p)], align(a, b)[, .(rsid, z2 = beta / se, p2 = p)], by = "rsid")
  ab <- ab[p1 > 0.5 & p2 > 0.5]
  r <- if (nrow(ab) > 50) cor(ab$z1, ab$z2) else 0
  assign(k, r, envir = RHO_CACHE); r
}

# =============================== MAIN LOOP ===================================
ci <- function(b, se) sprintf("%.2f (%.2f-%.2f)", exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se))

for (pp in PAIRS17) {
  drug <- pp[1]; adr <- pp[2]; ms_or <- as.numeric(pp[3])
  for (ik in DRUG_INDS[[drug]]) {
    lab <- sprintf("UKB_%s_%s_%s", drug, adr, ik)
    if (!is.null(RUN_ONLY) && !lab %in% RUN_ONLY) next
    pre <- file.path(out_dir, lab)
    if (SKIP_DONE && file.exists(paste0(pre, "_overview.tsv"))) { say("[skip] %s already done", lab); next }
    say("\n==================== %s ====================", lab)
    ok <- tryCatch({
      dm_meta <- DRUGS[[drug]]; dm_meta$type <- "cc"
      Kd <- dm_meta$ncase / (dm_meta$ncase + dm_meta$ncontrol)
      im <- resolve_indication(ik); if (is.null(im)) stop("indication not available")
      Ki <- if (im$type == "cc") im$ncase / (im$ncase + im$ncontrol) else NA
      ad <- ADRS[[adr]]

      # instruments
      i_med <- instruments(dm_meta$id); i_ind <- instruments(im$id)
      say("  drug instruments: %d (P < %g) | indication instruments: %d", length(i_med$rsid), i_med$threshold, length(i_ind$rsid))

      # union for MVMR (clump jointly on the smaller P)
      pm <- assoc(c(i_med$rsid, i_ind$rsid), dm_meta$id); pin <- assoc(c(i_med$rsid, i_ind$rsid), im$id)
      up <- merge(pm[, .(rsid, p1 = p)], pin[, .(rsid, p2 = p)], by = "rsid", all = TRUE)
      up[, pbest := pmin(p1, p2, na.rm = TRUE)]
      uni <- clump_local(up$rsid, up$pbest)

      allr <- unique(c(i_med$rsid, i_ind$rsid, uni))
      med <- assoc(allr, dm_meta$id); to_logodds(med, Kd)
      ind <- copy(assoc(allr, im$id)); if (im$type == "cc") to_logodds(ind, Ki)
      out <- copy(assoc(allr, ad$id)); if (ad$scale == "linear") to_logodds(out, ad$K)
      med <- copy(med)
      a_ind <- align(med, ind); setnames(a_ind, c("beta", "se", "p"), c("beta.ind", "se.ind", "p.ind"))
      a_out <- align(med, out); setnames(a_out, c("beta", "se", "p"), c("beta.out", "se.out", "p.out"))
      all3 <- Reduce(function(a, b) merge(a, b, by = "rsid"),
                     list(med[, .(rsid, chr, pos, eaf, beta.med = beta, se.med = se, p.med = p)], a_ind, a_out))
      d <- all3[rsid %in% i_med$rsid]; dmv <- all3[rsid %in% uni]; dind <- all3[rsid %in% i_ind$rsid]

      rho <- overlap_rho(dm_meta$id, im$id)

      a  <- audit_instruments(d, dm_meta, im)
      sl <- shared_loci(d[, .(rsid, chr, pos)], dind[, .(rsid, chr, pos)])
      ex <- exclusion_sensitivity(a$snps)
      ia <- indication_interaction(a$snps)
      cf <- tryCatch(suppressMessages(conditional_F(dmv, rho)), error = function(e) data.table(error = conditionMessage(e)))
      # indication -> ADR (per unit of the indication: log-odds or SD)
      io <- ivw(dind$beta.out, dind$se.out, dind$beta.ind)
      io <- data.table(nsnp = nrow(dind), b = io[["b"]], se = io[["se"]], p = io[["p"]], OR = exp(io[["b"]]))

      or_all <- ex[set == "all", OR]
      say("  CHECK: univariable OR = %.2f ; manuscript = %.2f (%s)", or_all, ms_or,
          if (isTRUE(abs(log(or_all) - log(ms_or)) < 0.1)) "matches" else "DIFFERENT - tell Claude")
      say("  %s-adjusted OR = %s (condF drug %.1f) | excl. indication SNPs OR = %s | %s -> ADR OR = %.2f (P = %.2g)",
          ik, if ("b_drug_adj" %in% names(cf)) ci(cf$b_drug_adj, cf$se_drug_adj) else "NA",
          if ("condF_drug_overlap" %in% names(cf)) cf$condF_drug_overlap else NA_real_,
          ci(ex[set == "excl_ind_bonf", b], ex[set == "excl_ind_bonf", se]), ik, io$OR, io$p)

      fwrite(cbind(pair = lab, a$summary, sl, p_threshold = i_med$threshold), paste0(pre, "_step1_audit.tsv"), sep = "\t")
      fwrite(cbind(pair = lab, cf), paste0(pre, "_step1_conditionalF.tsv"), sep = "\t")
      fwrite(cbind(pair = lab, ex), paste0(pre, "_step3_exclusion.tsv"), sep = "\t")
      fwrite(cbind(pair = lab, ia), paste0(pre, "_step3_interaction.tsv"), sep = "\t")
      fwrite(cbind(pair = lab, io), paste0(pre, "_step3_indication_to_ADR.tsv"), sep = "\t")
      fwrite(a$snps, paste0(pre, "_per_SNP.tsv"), sep = "\t")

      exr <- function(k) ex[set == k]
      ov <- data.table(
        pair = lab, drug = drug, adr = adr, indication = ik, indication_id = im$id, nsnp = nrow(d),
        mean_F = a$summary$mean_F, OR_all = ci(exr("all")$b, exr("all")$se), p_all = exr("all")$p,
        manuscript_OR = ms_or,
        prop_ind_bonf = a$summary$prop_ind_bonf, prop_ind_steiger = a$summary$prop_ind_primary_steiger,
        R2_med_on_ind = a$summary$R2_med_on_ind, prop_loci_shared = sl$prop_shared, n_mhc = a$summary$n_mhc,
        rho = rho,
        condF_drug_gencov0 = if ("condF_drug_gencov0" %in% names(cf)) cf$condF_drug_gencov0 else NA_real_,
        condF_drug_overlap = if ("condF_drug_overlap" %in% names(cf)) cf$condF_drug_overlap else NA_real_,
        OR_adj = if ("b_drug_adj" %in% names(cf)) ci(cf$b_drug_adj, cf$se_drug_adj) else NA_character_,
        p_adj = if ("p_drug_adj" %in% names(cf)) cf$p_drug_adj else NA_real_,
        nsnp_excl_ind = exr("excl_ind_bonf")$nsnp, OR_excl_ind = ci(exr("excl_ind_bonf")$b, exr("excl_ind_bonf")$se),
        p_excl_ind = exr("excl_ind_bonf")$p,
        OR_excl_mhc = ci(exr("excl_mhc")$b, exr("excl_mhc")$se), p_excl_mhc = exr("excl_mhc")$p,
        OR_only_ind_snps = ci(exr("only_ind_assoc")$b, exr("only_ind_assoc")$se),
        p_interaction = ia$p[2],
        ind_to_ADR = ci(io$b, io$se), p_ind_to_ADR = io$p,
        ind_to_ADR_unit = if (im$type == "cc") "per log-odds of indication" else "per SD of indication")
      fwrite(ov, paste0(pre, "_overview.tsv"), sep = "\t")
      TRUE
    }, error = function(e) { say("  ERROR in %s: %s", lab, conditionMessage(e)); NULL })
  }
}

# ------------------------------- overview ------------------------------------
ovf <- list.files(out_dir, pattern = "^UKB_.*_overview\\.tsv$", full.names = TRUE)
if (length(ovf)) {
  overview <- rbindlist(lapply(ovf, fread), fill = TRUE)
  fwrite(overview, file.path(out_dir, "UKB_OVERVIEW_all_pairs.tsv"), sep = "\t")
  say("\n==================== UKB OVERVIEW ====================")
  print(overview[, .(pair, nsnp, OR_all, ms = manuscript_OR, ind_bonf = round(prop_ind_bonf, 2),
                     R2 = round(R2_med_on_ind, 2), condF = round(condF_drug_overlap, 1),
                     OR_adj, OR_excl_ind, p_int = signif(p_interaction, 2), p_ind = signif(p_ind_to_ADR, 2))])
}
say("\nDone. Overview written: UKB_OVERVIEW_all_pairs.tsv (in %s)", out_dir)
