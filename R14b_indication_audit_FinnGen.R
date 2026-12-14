# =============================================================================
#  INDICATION-LIABILITY AUDIT  -  all FinnGen pairs + drug-specificity control
#  Project: /Users/zjan/Documents/MR_ADR_pipeline
#
#  HOW TO RUN (always this way - do NOT paste the code or use Cmd+Enter):
#     source("/Users/zjan/Documents/MR_ADR_pipeline/indication_audit_run.R")
#
#  First run only: downloads the 1000 Genomes EUR LD reference (~1 GB) into
#  <project>/ld_ref and installs PLINK, so clumping runs on your Mac.
#  Results: <project>/indication_audit/<pair>_*.tsv  (one set of files per pair;
#  re-running a pair overwrites only that pair's files).
# =============================================================================

# ============================== SETTINGS =====================================
proj      <- "/Users/zjan/Documents/MR_ADR_pipeline"
data_dirs <- c(proj, "~/Downloads/MR_ADR_pipeline", "~/Downloads")

# Case / control counts (FinnGen R12, Risteys). Controls = 500,348 - cases
# (approximate; only affects the scale of the Steiger measure, not MR estimates).
N_FG <- 500348
cc <- function(ncase) c(ncase = ncase, ncontrol = N_FG - ncase)
COUNTS <- list(
  RX_CROHN_1STLINE     = cc(109609),
  RX_CROHN_2NDLINE     = cc(29351),
  RX_PARACETAMOL_NSAID = cc(442635),
  RX_RHEUMA_BIOLOGICAL = cc(6959),
  K11_IBD_STRICT       = cc(11298),
  M13_RHEUMA           = cc(16741),
  J10_ASTHMA_EXMORE    = cc(59100),
  G6_MIGRAINE          = cc(27950),
  M13_ARTHROSIS        = cc(104119),
  M13_DORSALGIA        = cc(87011)
)

# File-name shortcuts
fg <- function(x) paste0("finngen_R12_", x, ".gz")
CD1 <- fg("RX_CROHN_1STLINE"); CD2 <- fg("RX_CROHN_2NDLINE")
NSAID <- fg("RX_PARACETAMOL_NSAID"); BIO <- fg("RX_RHEUMA_BIOLOGICAL")
IBD <- fg("K11_IBD_STRICT"); RA <- fg("M13_RHEUMA"); ASTHMA <- fg("J10_ASTHMA_EXMORE")
MIGR <- fg("G6_MIGRAINE"); OA <- fg("M13_ARTHROSIS"); BACK <- fg("M13_DORSALGIA")
ANAPH <- fg("ANAPH_SHOCK_ADVER_EFFECT_CORRE_DRUG_MEDICAM_PROPE_ADMINISTE")
SKIN  <- fg("GENERALI_SKIN_ERUPT_DRUGS_MEDICAM")
URT   <- fg("L12_URTICA_ALLERG")
TACHY <- fg("I9_PAROXTAC")
AGRAN <- fg("D3_AGRANULOCYTOSIS")
TINN  <- fg("H8_TINNITUS")

pair_def <- function(label, med, ind, out, ms_or) list(label = label, med = med, ind = ind, out = out, manuscript_OR = ms_or)

# All FinnGen candidate pairs x indications (grouped so files are re-used).
# Pairs whose files are missing (e.g. asthma before download) are skipped.
PAIRS <- list(
  pair_def("FG_CD1_anaphylaxis_IBD",    CD1, IBD,    ANAPH, 1.86),
  pair_def("FG_CD1_anaphylaxis_RA",     CD1, RA,     ANAPH, 1.86),
  pair_def("FG_CD1_anaphylaxis_ASTHMA", CD1, ASTHMA, ANAPH, 1.86),
  pair_def("FG_CD1_skin_IBD",           CD1, IBD,    SKIN,  1.67),
  pair_def("FG_CD1_skin_RA",            CD1, RA,     SKIN,  1.67),
  pair_def("FG_CD1_skin_ASTHMA",        CD1, ASTHMA, SKIN,  1.67),
  pair_def("FG_CD1_urticaria_IBD",      CD1, IBD,    URT,   1.23),
  pair_def("FG_CD1_urticaria_RA",       CD1, RA,     URT,   1.23),
  pair_def("FG_CD1_urticaria_ASTHMA",   CD1, ASTHMA, URT,   1.23),
  pair_def("FG_CD1_tachycardia_IBD",    CD1, IBD,    TACHY, 1.18),
  pair_def("FG_CD1_tachycardia_RA",     CD1, RA,     TACHY, 1.18),
  pair_def("FG_CD1_tachycardia_ASTHMA", CD1, ASTHMA, TACHY, 1.18),
  pair_def("FG_CD2_agranulocytosis_IBD", CD2, IBD,   AGRAN, 1.22),
  pair_def("FG_CD2_agranulocytosis_RA",  CD2, RA,    AGRAN, 1.22),
  pair_def("FG_CD2_skin_IBD",           CD2, IBD,    SKIN,  1.28),
  pair_def("FG_CD2_skin_RA",            CD2, RA,     SKIN,  1.28),
  pair_def("FG_NSAID_tinnitus_MIGRAINE", NSAID, MIGR, TINN, 1.50),
  pair_def("FG_NSAID_tinnitus_OA",       NSAID, OA,   TINN, 1.50),
  pair_def("FG_NSAID_tinnitus_BACKPAIN", NSAID, BACK, TINN, 1.50),
  pair_def("FG_BIO_agranulocytosis_RA",  BIO, RA,     AGRAN, 1.16),
  pair_def("FG_BIO_urticaria_RA",        BIO, RA,     URT,   0.89)
)

# Drug-specificity control: every drug exposure against every candidate ADR
SPEC_EXPOSURES <- c(CD1 = CD1, CD2 = CD2, NSAID = NSAID, BIO = BIO)
SPEC_OUTCOMES  <- c(anaphylaxis = ANAPH, skin_eruption = SKIN, urticaria = URT,
                    tachycardia = TACHY, agranulocytosis = AGRAN, tinnitus = TINN)

RUN_ONLY  <- NULL   # e.g. "FG_CD1_skin_RA" to run one pair; NULL = all
SKIP_DONE <- TRUE   # skip pairs already finished (delete their files to re-run)
RUN_SPECIFICITY <- FALSE   # already done in the first run; set TRUE to redo

# Instrument rules (same as the manuscript)
P_MAIN <- 5e-8; P_FALLBACK <- 5e-6; MIN_SNPS <- 5; MIN_F <- 10
CLUMP_KB <- 10000; CLUMP_R2 <- 0.001
# =============================================================================


# ------------------------------- packages ------------------------------------
options(timeout = 3600)
for (p in c("data.table", "R.utils", "remotes"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
repos_mr <- c("https://mrcieu.r-universe.dev", "https://cloud.r-project.org")
for (p in c("TwoSampleMR", "ieugwasr"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p, repos = repos_mr)
if (!requireNamespace("MVMR", quietly = TRUE))
  remotes::install_github("WSpiller/MVMR", upgrade = "never")
if (!requireNamespace("bigsnpr", quietly = TRUE)) install.packages("bigsnpr")
suppressPackageStartupMessages({ library(data.table); library(TwoSampleMR); library(MVMR) })

say <- function(...) cat(sprintf(...), "\n")
out_dir <- file.path(proj, "indication_audit")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ------------------------- local LD reference + PLINK ------------------------
ref_dir <- file.path(proj, "ld_ref")
LD_REF_BFILE <- file.path(ref_dir, "EUR")
PLINK <- NULL
setup_ld <- function() {
  if (!file.exists(paste0(LD_REF_BFILE, ".bed"))) {
    say("Downloading 1000 Genomes EUR LD reference (~1 GB, one time only) ...")
    dir.create(ref_dir, showWarnings = FALSE)
    tgz <- file.path(ref_dir, "1kg.v3.tgz")
    download.file("http://fileserve.mrcieu.ac.uk/ld/1kg.v3.tgz", tgz, mode = "wb")
    untar(tgz, exdir = ref_dir)
    f <- list.files(ref_dir, pattern = "^EUR\\.bed$", recursive = TRUE, full.names = TRUE)
    if (length(f)) LD_REF_BFILE <<- sub("\\.bed$", "", f[1])
  }
  # No PLINK needed: clumping is done inside R with bigsnpr (CRAN, no admin rights)
  if (!requireNamespace("bigsnpr", quietly = TRUE)) install.packages("bigsnpr")
}
ld_ok <- tryCatch({ setup_ld(); file.exists(paste0(LD_REF_BFILE, ".bed")) },
                  error = function(e) { say("LD reference setup failed: %s", conditionMessage(e)); FALSE })
say("LD reference: %s", if (ld_ok) paste("local,", LD_REF_BFILE) else "NOT available - will try OpenGWAS server")

# ------------------------------ file finding ---------------------------------
search_dirs <- unique(path.expand(data_dirs[dir.exists(path.expand(data_dirs))]))
ALL_FILES <- unique(unlist(lapply(search_dirs, list.files, recursive = TRUE, full.names = TRUE,
                                  pattern = "\\.(gz|tsv|txt|bgz)$", ignore.case = TRUE)))
ALL_FILES <- ALL_FILES[!grepl("indication_audit|ld_ref", ALL_FILES)]
locate <- function(name) {
  hit <- ALL_FILES[basename(ALL_FILES) == name]
  if (!length(hit)) return(NA_character_)
  hit[1]
}
pheno_of <- function(f) sub("\\.(gz|bgz|tsv|txt)$", "", sub("^finngen_R[0-9]+_", "", basename(f)))
get_counts <- function(f) {
  ph <- pheno_of(f)
  if (is.null(COUNTS[[ph]])) stop("Add case/control counts for ", ph, " to COUNTS in SETTINGS.")
  COUNTS[[ph]]
}

# ------------------------------ reading GWAS ---------------------------------
COLS <- list(chr = c("#chrom", "chrom", "chr", "chromosome", "#chr"),
             pos = c("pos", "position", "bp", "base_pair_location", "pos_b38"),
             rsid = c("rsids", "rsid", "snp", "rs_id", "variant_id"),
             ea  = c("alt", "effect_allele", "ea", "a1", "allele1"),
             oa  = c("ref", "other_allele", "oa", "a2", "nea", "allele0"),
             beta = c("beta", "b", "effect"),
             se  = c("sebeta", "se", "standard_error", "se_beta"),
             p   = c("pval", "p", "p_value", "pvalue", "p_bolt_lmm"),
             eaf = c("af_alt", "eaf", "effect_allele_frequency", "af", "a1freq"))

GWAS_CACHE <- new.env(); CACHE_ORDER <- character(0)
read_gwas <- function(f) {
  if (!is.null(GWAS_CACHE[[f]])) { CACHE_ORDER <<- c(setdiff(CACHE_ORDER, f), f); return(GWAS_CACHE[[f]]) }
  say("  reading %s ...", basename(f))
  hdr <- names(fread(f, nrows = 0)); low <- tolower(hdr)
  map <- sapply(COLS, function(v) { h <- hdr[match(v, low)]; h[!is.na(h)][1] })
  miss <- setdiff(names(map)[is.na(map)], "rsid")
  if (length(miss)) stop(basename(f), ": cannot find column(s) ", paste(miss, collapse = ", "))
  x <- fread(f, select = unname(map[!is.na(map)]), showProgress = FALSE)
  setnames(x, unname(map[!is.na(map)]), names(map)[!is.na(map)])
  if (!"rsid" %in% names(x)) x[, rsid := NA_character_]
  x[, chr := as.integer(sub("X", "23", sub("^chr", "", as.character(chr))))]
  x[, rsid := sub(",.*$", "", as.character(rsid))]
  x[, `:=`(ea = toupper(ea), oa = toupper(oa))]
  x[, key := paste(chr, pos, pmin(ea, oa), pmax(ea, oa), sep = ":")]
  x <- x[!is.na(beta) & !is.na(se) & se > 0 & !duplicated(key)]
  setkeyv(x, "key")
  # keep at most 3 files in memory (each FinnGen file is ~1-2 GB)
  CACHE_ORDER <<- c(setdiff(CACHE_ORDER, f), f)
  while (length(CACHE_ORDER) > 3) {
    rm(list = CACHE_ORDER[1], envir = GWAS_CACHE); CACHE_ORDER <<- CACHE_ORDER[-1]; invisible(gc())
  }
  assign(f, x, envir = GWAS_CACHE)
  x
}

align_to <- function(ref, x) {
  m <- x[J(ref$key), .(key, ea2 = ea, beta, se, p), nomatch = NULL]
  m <- m[ref[, .(key, ea)], on = "key", nomatch = NULL]
  m[ea2 != ea, beta := -beta]
  m[, .(key, beta, se, p)]
}

# ------------------------------ instruments ----------------------------------
prune_distance <- function(x, kb = 1000) {
  x <- x[order(p)]; keep <- logical(nrow(x))
  for (i in seq_len(nrow(x)))
    if (!any(keep & x$chr == x$chr[i] & abs(x$pos - x$pos[i]) < kb * 1e3)) keep[i] <- TRUE
  x[keep]
}

BIM <- NULL
clump_local <- function(dat) {
  # LD clumping in R (bigsnpr) against the local 1000G EUR reference.
  # Like PLINK, variants absent from the reference are dropped.
  if (is.null(BIM))
    BIM <<- fread(paste0(LD_REF_BFILE, ".bim"), header = FALSE,
                  col.names = c("chr", "rsid", "cm", "pos", "a1", "a2"))
  dat <- dat[!duplicated(dat$rsid), , drop = FALSE]
  idx <- match(dat$rsid, BIM$rsid)
  ok <- !is.na(idx); dat <- dat[ok, , drop = FALSE]; idx <- idx[ok]
  if (length(idx) <= 1) return(dat$rsid)
  o <- order(idx); dat <- dat[o, , drop = FALSE]; idx <- idx[o]
  tmp <- tempfile("ldclump_")
  rds <- bigsnpr::snp_readBed2(paste0(LD_REF_BFILE, ".bed"), backingfile = tmp, ind.col = idx)
  obj <- bigsnpr::snp_attach(rds)
  G <- bigsnpr::snp_fastImputeSimple(obj$genotypes, method = "mean2")
  keep <- bigsnpr::snp_clumping(G, infos.chr = as.integer(BIM$chr[idx]),
                                infos.pos = BIM$pos[idx],
                                S = -log10(pmax(dat$pval, 1e-300)),
                                thr.r2 = CLUMP_R2, size = CLUMP_KB)
  rm(obj, G); unlink(paste0(tmp, c(".bk", ".rds")))
  dat$rsid[keep]
}

clump_chr <- function(dat) {
  if (nrow(dat) == 1) return(dat$rsid)
  if (ld_ok) return(clump_local(dat))
  for (k in 1:3) {
    r <- tryCatch(ieugwasr::ld_clump(dat, clump_kb = CLUMP_KB, clump_r2 = CLUMP_R2, pop = "EUR"),
                  error = function(e) NULL)
    if (!is.null(r)) return(r$rsid)
    Sys.sleep(5)
  }
  stop("server clumping failed")
}

clump <- function(x) {
  x <- x[!is.na(rsid) & grepl("^rs", rsid)]
  if (nrow(x) <= 1) return(list(x = x, method = "none"))
  kept <- tryCatch(
    unlist(lapply(split(x, x$chr), function(xc)
      suppressMessages(clump_chr(data.frame(rsid = xc$rsid, pval = xc$p))))),
    error = function(e) NULL)
  if (!is.null(kept))
    return(list(x = x[rsid %in% kept],
                method = sprintf("LD clumping (r2 < %g, %d kb; %s)", CLUMP_R2, CLUMP_KB,
                                 if (ld_ok) "local 1000G EUR" else "OpenGWAS server")))
  warning("LD clumping failed - using 1 Mb distance pruning (APPROXIMATE).")
  list(x = prune_distance(x), method = "distance pruning (1 Mb) - APPROXIMATE")
}

INST_CACHE <- new.env()
select_instruments <- function(g, f) {
  if (!is.null(INST_CACHE[[f]])) return(INST_CACHE[[f]])
  cl <- NULL
  for (thr in c(P_MAIN, P_FALLBACK)) {
    s <- g[p < thr & (beta / se)^2 > MIN_F]
    cl <- clump(s); cl$threshold <- thr
    if (nrow(cl$x) >= MIN_SNPS) break
  }
  assign(f, cl, envir = INST_CACHE)
  cl
}

# ------------------------------ statistics -----------------------------------
in_mhc <- function(chr, pos) chr == 6 & pos > 25e6 & pos < 34e6

ivw <- function(b_out, se_out, b_exp) {
  if (length(b_out) < 3) return(c(b = NA, se = NA, p = NA))
  fit <- lm(b_out ~ 0 + b_exp, weights = 1 / se_out^2)
  s <- summary(fit); b <- unname(coef(fit)[1])
  se <- s$coefficients[1, 2] / min(1, s$sigma)
  c(b = b, se = se, p = 2 * pnorm(-abs(b / se)))
}

audit_instruments <- function(d, meta) {
  d <- copy(d); n <- nrow(d)
  r_of <- function(b, m) abs(get_r_from_lor(b, d$eaf, m$ncase, m$ncontrol, m$prev))
  d[, F.med := (beta.med / se.med)^2]
  d[, r.med := r_of(beta.med, meta$med)]
  d[, r.ind := r_of(beta.ind, meta$ind)]
  N.med <- meta$med$ncase + meta$med$ncontrol; N.ind <- meta$ind$ncase + meta$ind$ncontrol
  d[, steiger.z := (atanh(r.ind) - atanh(r.med)) / sqrt(1 / (N.ind - 3) + 1 / (N.med - 3))]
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

shared_loci <- function(med_leads, ind_leads, window = 5e5) {
  hit <- med_leads[, .(shared = any(ind_leads$chr == chr & abs(ind_leads$pos - pos) < window)),
                   by = .(rsid, chr, pos)]
  data.table(n_med_loci = nrow(hit), n_shared_with_ind = sum(hit$shared),
             prop_shared = mean(hit$shared))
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
               OR = exp(e[["b"]]), lci = exp(e[["b"]] - 1.96 * e[["se"]]),
               uci = exp(e[["b"]] + 1.96 * e[["se"]]),
               identifiable = nrow(dd) >= MIN_SNPS && isTRUE(mF >= MIN_F) && !is.na(e[["b"]]))
  }))
}

indication_interaction <- function(s) {
  dd <- copy(s)[, flag := as.numeric(ind.assoc)]
  if (sum(dd$flag) < 2 || sum(1 - dd$flag) < 2)
    return(data.table(term = "too few SNPs in one group", b = NA, se = NA, p = NA))
  fit <- lm(beta.out ~ 0 + beta.med + beta.med:flag, data = dd, weights = 1 / se.out^2)
  sm <- summary(fit); cf <- sm$coefficients
  se <- cf[, 2] / min(1, sm$sigma)
  dd[, `:=`(wr = beta.out / beta.med, wr.se = se.out / abs(beta.med))]
  ct <- summary(lm(wr ~ ind.share, data = dd, weights = 1 / wr.se^2))$coefficients
  data.table(term = c("effect_in_non_indication_SNPs", "difference_in_indication_SNPs",
                      "trend_with_indication_share"),
             b = c(cf[, 1], ct[2, 1]), se = c(se, ct[2, 2]),
             p = c(2 * pnorm(-abs(cf[, 1] / se)), ct[2, 4]))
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
             OR_drug_adj = exp(est[1, 1]),
             b_ind_adj = est[2, 1], se_ind_adj = est[2, 2], p_ind_adj = est[2, 4])
}

# =============================== MAIN LOOP ===================================
pairs_to_run <- if (is.null(RUN_ONLY)) PAIRS else Filter(function(p) p$label %in% RUN_ONLY, PAIRS)

for (pr in pairs_to_run) {
  lab <- pr$label
  pre <- file.path(out_dir, lab)
  if (SKIP_DONE && file.exists(paste0(pre, "_overview.tsv"))) {
    say("\n[skip] %s already done (delete %s_overview.tsv to re-run)", lab, lab); next
  }
  f <- list(med = locate(pr$med), ind = locate(pr$ind), out = locate(pr$out))
  if (anyNA(unlist(f))) {
    say("\n[skip] %s - file not found: %s", lab,
        paste(c(pr$med, pr$ind, pr$out)[is.na(unlist(f))], collapse = ", "))
    next
  }
  say("\n==================== %s ====================", lab)
  res <- tryCatch({
    mk <- function(c) list(ncase = c[["ncase"]], ncontrol = c[["ncontrol"]],
                           prev = c[["ncase"]] / (c[["ncase"]] + c[["ncontrol"]]))
    meta <- list(med = mk(get_counts(f$med)), ind = mk(get_counts(f$ind)))

    g_med <- read_gwas(f$med); g_ind <- read_gwas(f$ind)
    im <- select_instruments(g_med, f$med); ii <- select_instruments(g_ind, f$ind)
    say("  drug-use instruments: %d (P < %g; %s)", nrow(im$x), im$threshold, im$method)
    say("  indication instruments: %d (%s)", nrow(ii$x), ii$method)

    set.seed(1)
    nul <- g_med[p > 0.5]; nul <- nul[sample(.N, min(.N, 1e6))]
    nul_i <- align_to(nul, g_ind)[p > 0.5]
    nn <- merge(nul[, .(key, z1 = beta / se)], nul_i[, .(key, z2 = beta / se)], by = "key")
    rho <- cor(nn$z1, nn$z2); rm(nul, nul_i, nn)

    uni <- rbind(im$x[, .(key, rsid, chr, pos, p)], ii$x[, .(key, rsid, chr, pos, p)])
    uni <- clump(uni[order(p)][!duplicated(key)])$x

    keys <- unique(c(im$x$key, uni$key, ii$x$key))
    base <- g_med[J(keys), nomatch = NULL][, .(key, rsid, chr, pos, ea, eaf,
                                               beta.med = beta, se.med = se, p.med = p)]
    a_ind <- align_to(base, g_ind); setnames(a_ind, c("beta", "se", "p"), c("beta.ind", "se.ind", "p.ind"))
    g_out <- read_gwas(f$out)
    a_out <- align_to(base, g_out); setnames(a_out, c("beta", "se", "p"), c("beta.out", "se.out", "p.out"))

    all3 <- Reduce(function(a, b) merge(a, b, by = "key"), list(base, a_ind, a_out))
    d <- all3[key %in% im$x$key]; dm <- all3[key %in% uni$key]; dind <- all3[key %in% ii$x$key]

    a  <- audit_instruments(d, meta)
    sl <- shared_loci(im$x[, .(rsid, chr, pos)], ii$x[, .(rsid, chr, pos)])
    ex <- exclusion_sensitivity(a$snps)
    ia <- indication_interaction(a$snps)
    cf <- tryCatch(suppressMessages(conditional_F(dm, rho)),
                   error = function(e) data.table(error = conditionMessage(e)))
    io <- ivw(dind$beta.out, dind$se.out, dind$beta.ind)
    io <- data.table(nsnp = nrow(dind), b = io[["b"]], se = io[["se"]], p = io[["p"]], OR = exp(io[["b"]]))

    or_all <- ex[set == "all", OR]
    say("  CHECK: univariable OR = %.2f ; manuscript = %.2f (%s)", or_all, pr$manuscript_OR,
        if (abs(log(or_all) - log(pr$manuscript_OR)) < 0.1) "matches" else "DIFFERENT - tell Claude")
    say("  IND-adjusted OR = %.2f (condF drug %.1f) | excl. indication SNPs OR = %.2f | indication -> ADR OR = %.2f (P = %.2g)",
        if ("OR_drug_adj" %in% names(cf)) cf$OR_drug_adj else NA,
        if ("condF_drug_overlap" %in% names(cf)) cf$condF_drug_overlap else NA,
        ex[set == "excl_ind_bonf", OR], io$OR, io$p)

    fwrite(cbind(pair = lab, a$summary, sl, instrument_method = im$method, p_threshold = im$threshold),
           paste0(pre, "_step1_audit.tsv"), sep = "\t")
    fwrite(cbind(pair = lab, cf), paste0(pre, "_step1_conditionalF.tsv"), sep = "\t")
    fwrite(cbind(pair = lab, ex), paste0(pre, "_step3_exclusion.tsv"), sep = "\t")
    fwrite(cbind(pair = lab, ia), paste0(pre, "_step3_interaction.tsv"), sep = "\t")
    fwrite(cbind(pair = lab, io), paste0(pre, "_step3_indication_to_ADR.tsv"), sep = "\t")
    fwrite(a$snps, paste0(pre, "_per_SNP.tsv"), sep = "\t")

    ci <- function(b, se) sprintf("%.2f (%.2f-%.2f)", exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se))
    exr <- function(k) ex[set == k]
    ov <- data.table(
      pair = lab, instruments = im$method, nsnp = nrow(d), mean_F = a$summary$mean_F,
      OR_all = ci(exr("all")$b, exr("all")$se), p_all = exr("all")$p,
      prop_ind_bonf = a$summary$prop_ind_bonf, prop_ind_steiger = a$summary$prop_ind_primary_steiger,
      R2_med_on_ind = a$summary$R2_med_on_ind, prop_loci_shared = sl$prop_shared, n_mhc = a$summary$n_mhc,
      condF_drug_gencov0 = if ("condF_drug_gencov0" %in% names(cf)) cf$condF_drug_gencov0 else NA_real_,
      condF_drug_overlap = if ("condF_drug_overlap" %in% names(cf)) cf$condF_drug_overlap else NA_real_,
      OR_adj = if ("b_drug_adj" %in% names(cf)) ci(cf$b_drug_adj, cf$se_drug_adj) else NA_character_,
      p_adj = if ("p_drug_adj" %in% names(cf)) cf$p_drug_adj else NA_real_,
      nsnp_excl_ind = exr("excl_ind_bonf")$nsnp, OR_excl_ind = ci(exr("excl_ind_bonf")$b, exr("excl_ind_bonf")$se),
      p_excl_ind = exr("excl_ind_bonf")$p,
      OR_excl_mhc = ci(exr("excl_mhc")$b, exr("excl_mhc")$se), p_excl_mhc = exr("excl_mhc")$p,
      OR_excl_ind_mhc = ci(exr("excl_bonf_and_mhc")$b, exr("excl_bonf_and_mhc")$se),
      OR_only_ind_snps = ci(exr("only_ind_assoc")$b, exr("only_ind_assoc")$se),
      p_interaction = ia$p[2],
      OR_ind_to_ADR = ci(io$b, io$se), p_ind_to_ADR = io$p)
    fwrite(ov, paste0(pre, "_overview.tsv"), sep = "\t")
    rm(g_med, g_ind, g_out, all3, base); invisible(gc())
    TRUE
  }, error = function(e) { say("  ERROR in %s: %s", lab, conditionMessage(e)); NULL })
}

# ------------------------- drug-specificity control --------------------------
if (RUN_SPECIFICITY) {
  say("\n==================== DRUG-SPECIFICITY CONTROL ====================")
  spec_file <- file.path(out_dir, "SPECIFICITY_drug_by_ADR.tsv")
  spec <- list()
  # 1) instruments of each exposure (each exposure file read once)
  inst <- list()
  for (en in names(SPEC_EXPOSURES)) {
    fe <- locate(SPEC_EXPOSURES[[en]]); if (is.na(fe)) { say("[skip] %s not found", en); next }
    g_e <- read_gwas(fe); ie <- select_instruments(g_e, fe)
    inst[[en]] <- g_e[J(ie$x$key), nomatch = NULL][, .(key, chr, pos, ea, beta.med = beta, se.med = se)]
    rm(g_e); invisible(gc())
  }
  # 2) each outcome file read once, all exposures tested against it
  for (on in names(SPEC_OUTCOMES)) {
    fo <- locate(SPEC_OUTCOMES[[on]]); if (is.na(fo)) { say("[skip] %s not found", on); next }
    g_o <- read_gwas(fo)
    for (en in names(inst)) {
      base <- inst[[en]]
      ao <- align_to(base, g_o)
      dd <- merge(base, ao[, .(key, beta.out = beta, se.out = se)], by = "key")
      e_all <- ivw(dd$beta.out, dd$se.out, dd$beta.med)
      d2 <- dd[!in_mhc(chr, pos)]
      e_nm <- ivw(d2$beta.out, d2$se.out, d2$beta.med)
      spec[[paste(en, on)]] <- data.table(
        exposure = en, outcome = on, nsnp = nrow(dd),
        OR = exp(e_all[["b"]]), lci = exp(e_all[["b"]] - 1.96 * e_all[["se"]]),
        uci = exp(e_all[["b"]] + 1.96 * e_all[["se"]]), p = e_all[["p"]],
        nsnp_noMHC = nrow(d2), OR_noMHC = exp(e_nm[["b"]]), p_noMHC = e_nm[["p"]])
      say("  %-6s -> %-16s OR %.2f (P = %.2g); without MHC OR %.2f (P = %.2g)",
          en, on, exp(e_all[["b"]]), e_all[["p"]], exp(e_nm[["b"]]), e_nm[["p"]])
    }
    rm(g_o); invisible(gc())
  }
  if (length(spec)) {
    spec <- rbindlist(spec); fwrite(spec, spec_file, sep = "\t")
    say("\n  Specificity matrix (OR; * = P < 0.05):")
    spec[, cell := sprintf("%.2f%s", OR, ifelse(p < 0.05, "*", ""))]
    print(dcast(spec, exposure ~ outcome, value.var = "cell"))
  }
}

# ------------------------------- overview ------------------------------------
ovf <- list.files(out_dir, pattern = "_overview\\.tsv$", full.names = TRUE)
if (length(ovf)) {
  overview <- rbindlist(lapply(ovf, fread), fill = TRUE)
  fwrite(overview, file.path(out_dir, "OVERVIEW_all_pairs.tsv"), sep = "\t")
  say("\n==================== OVERVIEW (all pairs done so far) ====================")
  print(overview[, .(pair, nsnp, OR_all, prop_ind_bonf = round(prop_ind_bonf, 2),
                     R2 = round(R2_med_on_ind, 2), condF = round(condF_drug_overlap, 1),
                     OR_adj, OR_excl_ind, p_int = signif(p_interaction, 2),
                     OR_ind_to_ADR, p_ind = signif(p_ind_to_ADR, 2))])
}
say("\nDone. Results are in %s", out_dir)
say("Send Claude: OVERVIEW_all_pairs.tsv and SPECIFICITY_drug_by_ADR.tsv")
