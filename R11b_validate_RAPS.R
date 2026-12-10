options(warn = 1, timeout = 7200)
suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
})
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
if (!dir.exists(file.path("UKB_drug_ADR", "cache", "pairs"))) stop("Run setwd(\"zjan/MR_ADR_pipeline\") first.")

start_step <- function(out) {
    OUT <<- out
    CACHE <<- file.path(out, "cache")
    for (d in c(OUT, CACHE)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
    LOGF <<- file.path(OUT, sprintf("log_%s.txt", format(Sys.time(), "%Y%m%d_%H%M")))
}
msg <- function(...) {
    m <- sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...))
    message(m)
    if (exists("LOGF"))
        cat(m, "\n", file = LOGF, append = TRUE)
}
safe <- function(x) gsub("[^A-Za-z0-9_.-]+", "_", x)
fp <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.001, formatC(p, format = "e", digits = 1), formatC(p,
    format = "f", digits = 3)))
cached <- function(name, fun) {
    f <- file.path(CACHE, paste0(safe(name), ".rds"))
    if (file.exists(f))
        return(readRDS(f))
    v <- fun()
    saveRDS(v, f)
    v
}
ALPHA <- 0.05

use_opengwas <- function() {
    suppressPackageStartupMessages({
        library(TwoSampleMR)
        library(ieugwasr)
    })
    if (!nzchar(Sys.getenv("OPENGWAS_JWT")) && file.exists("MR_UKB_drug_ADR.R")) {
        tl <- grep("^MY_TOKEN <- \"", readLines("MR_UKB_drug_ADR.R", warn = FALSE), value = TRUE)
        tok <- sub("^MY_TOKEN <- \"([^\"]*)\".*$", "\\1", tl[1] %||% "")
        if (nzchar(tok))
            Sys.setenv(OPENGWAS_JWT = tok)
    }
    ok <- tryCatch({
        invisible(ieugwasr::user())
        TRUE
    }, error = function(e) FALSE)
    if (!ok)
        stop("OpenGWAS token missing or expired: make a new one at https://api.opengwas.io, then Sys.setenv(OPENGWAS_JWT = \"...\").")
    invisible(TRUE)
}
retry <- function(fun, what, waits = c(30, 90, 180, 300, 600)) {
    for (k in 0:length(waits)) {
        r <- tryCatch(list(ok = TRUE, v = fun()), error = function(e) list(ok = FALSE, e = conditionMessage(e)))
        if (r$ok)
            return(r$v)
        if (grepl("401|403|unauthori[sz]ed|jwt", r$e, ignore.case = TRUE))
            stop("TOKEN problem (expired?): make a new token at https://api.opengwas.io. ", r$e)
        if (k == length(waits))
            stop(r$e)
        msg("   ", what, ": connection problem - waiting ", waits[k + 1], " s")
        Sys.sleep(waits[k + 1])
    }
}
gwasinfo_all <- function() {
    f <- file.path("UKB_drug_ADR", "cache", "mvmr", "opengwas_gwasinfo_all.rds")
    as.data.table(if (file.exists(f))
        readRDS(f)
    else cached("gwasinfo_all", function() retry(function() as.data.table(ieugwasr::gwasinfo()), "gwasinfo")))
}
case_K <- function() {
    f <- file.path("UKB_drug_ADR", "cache", "case_fractions.csv")
    if (file.exists(f))
        fread(f)[, .(id, K = as.numeric(ncase)/(as.numeric(ncase) + as.numeric(ncontrol)))]
    else data.table(id = character(), K = numeric())
}
sfac <- function(i, KT, GI = NULL) {
    k <- KT$K[match(i, KT$id)]
    if (!is.finite(k) && !is.null(GI) && "ncase" %in% names(GI)) {
        g <- GI[id == i]
        if (nrow(g))
            k <- as.numeric(g$ncase)/(as.numeric(g$ncase) + as.numeric(g$ncontrol))
    }
    if (grepl("^ukb-[abd]-", i) && is.finite(k))
        k * (1 - k)
    else 1
}
get_instr <- function(id, p1 = 5e-08, p2 = 5e-06, min_snps = 3, pop = "EUR") cached(paste("instr", id,
    pop, sep = "__"), function() {
    thr <- p1
    x <- retry(function() extract_instruments(id, p1 = p1, clump = TRUE, r2 = 0.001, kb = 10000), paste("instruments",
        id))
    if (is.null(x) || nrow(x) < min_snps) {
        y <- retry(function() extract_instruments(id, p1 = p2, clump = TRUE, r2 = 0.001, kb = 10000),
            paste("instruments", id))
        if (!is.null(y) && (is.null(x) || nrow(y) > nrow(x))) {
            x <- y
            thr <- p2
        }
    }
    if (is.null(x))
        return(NULL)
    x <- x[(x$beta.exposure/x$se.exposure)^2 > 10, ]
    if (!nrow(x))
        return(NULL)
    attr(x, "threshold") <- thr
    x
})
get_out <- function(snps, oid, proxies = TRUE) cached(paste("out", oid, length(snps), substr(safe(paste(sort(snps),
    collapse = "")), 1, 40), sep = "__"), function() retry(function() extract_outcome_data(snps, oid,
    proxies = proxies, rsq = 0.8), paste("outcome", oid)))
mr_std <- function(h) {
    meth <- if (nrow(h) == 1)
        "mr_wald_ratio"
    else if (nrow(h) == 2)
        "mr_ivw"
    else c("mr_ivw", "mr_egger_regression", "mr_weighted_median", "mr_weighted_mode")
    m <- as.data.table(suppressMessages(mr(h, method_list = meth)))
    het <- if (nrow(h) >= 3)
        tryCatch(as.data.table(mr_heterogeneity(h))[method == "Inverse variance weighted"], error = function(e) NULL)
    else NULL
    ple <- if (nrow(h) >= 3)
        tryCatch(as.data.table(mr_pleiotropy_test(h)), error = function(e) NULL)
    else NULL
    main <- m[method %in% c("Inverse variance weighted", "Wald ratio")][1]
    g <- function(mm, w) {
        x <- m[method == mm][[w]]
        if (length(x))
            x[1]
        else NA_real_
    }
    data.table(nsnp = nrow(h), b = main$b, se = main$se, p = main$pval, egger_b = g("MR Egger", "b"),
        egger_p = g("MR Egger", "pval"), wm_b = g("Weighted median", "b"), wm_p = g("Weighted median",
            "pval"), wmode_b = g("Weighted mode", "b"), wmode_p = g("Weighted mode", "pval"), Q_p = het$Q_pval %||%
            NA_real_, egger_int_p = ple$pval %||% NA_real_)
}

FG_URL <- "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_%s.gz"
FG_RAW <- file.path("Final_MVMR", "raw")
fg_get <- function(code) {
    dir.create(FG_RAW, recursive = TRUE, showWarnings = FALSE)
    dest <- file.path(FG_RAW, paste0("finngen_R12_", code, ".gz"))
    if (file.exists(dest) && file.size(dest) > 1e+06)
        return(dest)
    msg("   downloading finngen_R12_", code, ".gz (5-10 min) ...")
    ok <- tryCatch({
        utils::download.file(sprintf(FG_URL, code), dest, mode = "wb", quiet = TRUE)
        TRUE
    }, error = function(e) FALSE)
    if (!ok || !file.exists(dest) || file.size(dest) < 1e+06) {
        if (file.exists(dest))
            file.remove(dest)
        return(NA_character_)
    }
    dest
}
fg_stream <- function(path, pmax = NULL, keys = NULL) {
    hdr <- strsplit(suppressWarnings(system(sprintf("gunzip -c %s 2>/dev/null | head -1", shQuote(path)),
        intern = TRUE))[1], "\t")[[1]]
    ci <- function(n) match(n, hdr)
    cc <- c(chr = ci("#chrom"), pos = ci("pos"), ref = ci("ref"), alt = ci("alt"), rs = ci("rsids"),
        p = ci("pval"), b = ci("beta"), se = ci("sebeta"), af = ci("af_alt"))
    if (anyNA(cc))
        stop("unexpected columns in ", basename(path))
    kf <- tempfile(fileext = ".txt")
    writeLines(if (length(keys))
        keys
    else "none", kf)
    cond <- paste(c(if (!is.null(pmax)) sprintf("($%d+0 < %g)", cc["p"], pmax), if (length(keys)) sprintf("(($%d\":\"$%d\":\"$%d\":\"$%d) in K)",
        cc["chr"], cc["pos"], cc["ref"], cc["alt"])), collapse = " || ")
    awk <- sprintf("awk -F'\\t' 'NR==FNR{K[$1];next} FNR==1 || %s' %s -", cond, shQuote(kf))
    d <- fread(cmd = sprintf("gunzip -c %s | %s", shQuote(path), awk), sep = "\t", showProgress = FALSE,
        header = TRUE, select = unname(cc), colClasses = list(character = unname(cc[c("chr", "pos", "ref",
            "alt", "rs")])))
    setnames(d, names(cc)[order(cc)])
    d[, `:=`(p = as.numeric(p), b = as.numeric(b), se = as.numeric(se), af = as.numeric(af))]
    d[, key := paste(chr, pos, ref, alt, sep = ":")][, SNP := sub(",.*$", "", rs)]
    unlink(kf)
    d[!duplicated(key)]
}
fg_clump <- function(d, r2 = 0.001, kb = 10000) {
    d <- d[grepl("^rs", SNP) & !(chr == "6" & as.numeric(pos) > 2.5e+07 & as.numeric(pos) < 3.4e+07)][order(p)][!duplicated(SNP)]
    if (nrow(d) <= 1)
        return(d$key)
    keep <- retry(function() ieugwasr::ld_clump(data.frame(rsid = d$SNP, pval = d$p), clump_kb = kb,
        clump_r2 = r2, pop = "EUR")$rsid, "clumping")
    if (!length(keep))
        stop("LD clumping returned nothing - check the OpenGWAS token")
    d[SNP %in% keep, key]
}
fg_harm <- function(ex, ou, exp_lab, out_lab) {
    m <- merge(ex[, .(key, SNP, bx = b, sx = se, px = p, af)], ou[, .(key, by = b, sy = se, py = p)],
        by = "key")
    m <- m[is.finite(bx) & is.finite(by) & sx > 0 & sy > 0]
    if (!nrow(m))
        return(NULL)
    data.frame(SNP = m$SNP, beta.exposure = m$bx, se.exposure = m$sx, pval.exposure = m$px, beta.outcome = m$by,
        se.outcome = m$sy, pval.outcome = m$py, effect_allele.exposure = "A", other_allele.exposure = "G",
        effect_allele.outcome = "A", other_allele.outcome = "G", eaf.exposure = m$af, eaf.outcome = m$af,
        exposure = exp_lab, outcome = out_lab, id.exposure = exp_lab, id.outcome = out_lab, mr_keep = TRUE)
}

COH_COL <- c(`UK Biobank` = "#1F4E79", FinnGen = "#2E8B57", `BioBank Japan` = "#C0392B")
IS_MAC <- Sys.info()[["sysname"]] == "Darwin" && isTRUE(capabilities("aqua"))
PDF_DEV <- if (IS_MAC) function(filename, width, height, ...) grDevices::quartz(type = "pdf", file = filename,
    width = width, height = height) else function(filename, width, height, ...) grDevices::pdf(filename,
    width, height, useDingbats = FALSE)
save_fig <- function(p, name, w, h) {
    f <- file.path(OUT, name)
    tryCatch(ggsave(paste0(f, ".pdf"), p, width = w, height = h, device = PDF_DEV, limitsize = FALSE),
        error = function(e) msg("PDF failed: ", conditionMessage(e)))
    tryCatch(ggsave(paste0(f, ".png"), p, width = w, height = h, dpi = 600, bg = "white", limitsize = FALSE),
        error = function(e) msg("PNG failed: ", conditionMessage(e)))
    msg("   figure: ", f, ".pdf/.png")
}
theme_pub <- function(base = 8) theme_classic(base_size = base) + theme(axis.text = element_text(size = base -
    1, colour = "black"), axis.title = element_text(size = base), legend.text = element_text(size = base -
    1), legend.title = element_text(size = base - 0.5), strip.background = element_blank(), strip.text = element_text(size = base,
    face = "bold", hjust = 0), plot.tag = element_text(size = base + 2, face = "bold"), plot.title = element_text(size = base +
    0.5, face = "bold"))
write_xlsx <- function(sheets, file) {
    if (!requireNamespace("openxlsx", quietly = TRUE)) {
        for (n in names(sheets)) fwrite(sheets[[n]], sub("\\.xlsx$", paste0("_", n, ".csv"), file))
        return(invisible())
    }
    wb <- openxlsx::createWorkbook()
    hs <- openxlsx::createStyle(fontColour = "white", fgFill = "#0B4F8A", textDecoration = "bold", wrapText = TRUE)
    for (n in names(sheets)) {
        df <- sheets[[n]]
        if (is.null(df) || !nrow(df))
            next
        df <- as.data.frame(df)
        for (c in names(df)) {
            if (is.list(df[[c]]))
                df[[c]] <- vapply(df[[c]], paste, "", collapse = ";")
            if (is.numeric(df[[c]]))
                df[[c]] <- signif(df[[c]], 4)
        }
        openxlsx::addWorksheet(wb, n)
        openxlsx::writeData(wb, n, df, headerStyle = hs, withFilter = TRUE)
        openxlsx::freezePane(wb, n, firstRow = TRUE)
        openxlsx::setColWidths(wb, n, seq_len(ncol(df)), "auto")
    }
    openxlsx::saveWorkbook(wb, file, overwrite = TRUE)
    msg("   workbook: ", file)
}
pair_rows <- function(dir) rbindlist(lapply(list.files(dir, "\\.rds$", full.names = TRUE), function(f) readRDS(f)$row),
    fill = TRUE)

UKB_STATINS <- c("ukb-b-10008", "ukb-b-11268", "ukb-b-18062", "ukb-b-13664")
UKB_BP <- c("ukb-b-11895", "ukb-b-12095", "ukb-b-9207", "ukb-b-11632", "ukb-b-18799")
FG_CAND <- data.table(drug = c("RX_CROHN_1STLINE", "RX_CROHN_1STLINE", "RX_CROHN_1STLINE", "RX_CROHN_1STLINE",
    "RX_CROHN_2NDLINE", "RX_CROHN_2NDLINE", "RX_PARACETAMOL_NSAID"), adr = c("ANAPH_SHOCK_ADVER_EFFECT_CORRE_DRUG_MEDICAM_PROPE_ADMINISTE",
    "GENERALI_SKIN_ERUPT_DRUGS_MEDICAM", "L12_URTICA_ALLERG", "I9_PAROXTAC", "D3_AGRANULOCYTOSIS", "GENERALI_SKIN_ERUPT_DRUGS_MEDICAM",
    "H8_TINNITUS"), drug_lab = c(rep("First-line Crohn medication", 4), rep("Second-line Crohn medication",
    2), "Paracetamol or NSAID"), adr_lab = c("Anaphylactic shock due to drug", "Generalised drug skin eruption",
    "Allergic urticaria", "Paroxysmal tachycardia", "Agranulocytosis", "Generalised drug skin eruption",
    "Tinnitus"))


KT <- case_K()

pf <- function(dir, a, b) file.path(dir, "cache", "pairs", paste0(safe(a), "__", safe(b), ".rds"))
KEY <- rbindlist(list(data.table(cohort = "UK Biobank", group = "Statins → cholelithiasis", dir = "UKB_drug_ADR",
    drug = rep(UKB_STATINS, 2), adr = rep(c("ebi-a-GCST90013889", "ukb-a-559"), each = 4)), data.table(cohort = "UK Biobank",
    group = "ACE inhibitors → dizziness", dir = "UKB_drug_ADR", drug = rep(c("ukb-b-11895", "ukb-b-12095"),
        2), adr = rep(c("ukb-b-20542", "ukb-b-5655"), each = 2)), data.table(cohort = "FinnGen", group = "Statins → cholelithiasis",
    dir = "FinnGen_drug_ADR", drug = "RX_STATIN", adr = "CHOLELITH_BROAD"), data.table(cohort = "FinnGen",
    group = "Antihypertensives → dizziness", dir = "FinnGen_drug_ADR", drug = "RX_ANTIHYP", adr = "R18_DIZZI_GIDDI"),
    data.table(cohort = "FinnGen", group = "FinnGen candidate ADRs", dir = "FinnGen_drug_ADR", drug = FG_CAND$drug,
        adr = FG_CAND$adr), data.table(cohort = "BioBank Japan", group = "Statins → cholelithiasis",
        dir = "BBJ_drug_ADR", drug = "C10AA", adr = "ebi-a-GCST90018599")))
LAB <- c(setNames(FG_CAND$drug_lab, FG_CAND$drug), setNames(FG_CAND$adr_lab, FG_CAND$adr), `ukb-b-10008` = "Atorvastatin",
    `ukb-b-11268` = "Simvastatin", `ukb-b-18062` = "Lipitor", `ukb-b-13664` = "Rosuvastatin", `ukb-b-11895` = "Ramipril",
    `ukb-b-12095` = "Lisinopril", `ebi-a-GCST90013889` = "Cholelithiasis (Firth)", `ukb-a-559` = "Cholelithiasis",
    `ukb-b-20542` = "Dizziness (R42)", `ukb-b-5655` = "Dizziness", RX_STATIN = "Statin medication", CHOLELITH_BROAD = "Cholelithiasis",
    RX_ANTIHYP = "Antihypertensive medication", R18_DIZZI_GIDDI = "Dizziness", C10AA = "Statins (ATC C10AA)",
    `ebi-a-GCST90018599` = "Cholelithiasis")
lab <- function(x) ifelse(x %in% names(LAB), LAB[x], x)


start_step("Final_MVMR")
suppressPackageStartupMessages(library(TwoSampleMR))
set.seed(20261209)

if (!requireNamespace("mr.raps", quietly = TRUE)) {
    msg("Trying to install mr.raps from r-universe ...")
    try(install.packages("mr.raps", repos = c("https://mrcieu.r-universe.dev", "https://qingyuanzhao.r-universe.dev",
        "https://cloud.r-project.org")), silent = TRUE)
}
if (!requireNamespace("mr.raps", quietly = TRUE) && requireNamespace("remotes", quietly = TRUE)) {
    msg("Trying to install mr.raps from GitHub (qingyuanzhao/mr.raps) ...")
    try(remotes::install_github("qingyuanzhao/mr.raps", upgrade = "never", quiet = TRUE), silent = TRUE)
}
HAS_RAPS <- requireNamespace("mr.raps", quietly = TRUE)
HAS_DIVW <- requireNamespace("MendelianRandomization", quietly = TRUE) && "mr_divw" %in% getNamespaceExports("MendelianRandomization")
msg("official mr.raps available: ", HAS_RAPS, if (HAS_RAPS) paste0(" (version ", utils::packageVersion("mr.raps"),
    ")") else "", " | MendelianRandomization::mr_divw available: ", HAS_DIVW)

raps_builtin <- function(bx, by, sx, sy) {
    nll <- function(b, t2) {
        v <- t2 + sy^2 + b^2 * sx^2
        sum((by - b * bx)^2/v + log(v))
    }
    b0 <- sum(bx * by/sy^2)/sum(bx^2/sy^2)
    fit <- optim(c(b0, log(1e-08 + var(by)/100)), function(p) nll(p[1], exp(p[2])), method = "BFGS",
        hessian = TRUE)
    if (fit$convergence != 0)
        return(NULL)
    H <- tryCatch(solve(fit$hessian/2), error = function(e) NULL)
    if (is.null(H))
        return(NULL)
    list(beta.hat = fit$par[1], beta.se = sqrt(H[1, 1]))
}
est_builtin <- function(bx, by, sx, sy) {
    r <- tryCatch(raps_builtin(bx, by, sx, sy), error = function(e) NULL)
    if (is.null(r))
        c(NA, NA)
    else c(r$beta.hat, r$beta.se)
}
est_ivw <- function(bx, by, sx, sy) {
    w <- bx^2/sy^2
    b <- sum(bx * by/sy^2)/sum(w)
    se <- sqrt(1/sum(w))
    phi <- max(1, sum((by - b * bx)^2/sy^2)/(length(bx) - 1))
    c(b, se * sqrt(phi))
}
est_divw <- function(bx, by, sx, sy) {
    if (!HAS_DIVW)
        return(c(NA, NA))
    r <- tryCatch(suppressWarnings(MendelianRandomization::mr_divw(MendelianRandomization::mr_input(bx = bx,
        bxse = sx, by = by, byse = sy), over.dispersion = TRUE)), error = function(e) NULL)
    if (is.null(r))
        c(NA, NA)
    else c(r@Estimate, r@StdError)
}
est_raps <- function(bx, by, sx, sy, loss = "l2") {
    if (!HAS_RAPS)
        return(c(NA, NA))
    fun <- if (loss == "l2")
        "mr.raps.overdispersed"
    else "mr.raps.overdispersed.robust"
    tries <- list(function() getExportedValue("mr.raps", fun)(bx, by, sx, sy), function() mr.raps::mr.raps(bx,
        by, sx, sy, over.dispersion = TRUE, loss.function = loss), function() mr.raps::mr.raps(data.frame(beta.exposure = bx,
        beta.outcome = by, se.exposure = sx, se.outcome = sy), over.dispersion = TRUE, loss.function = loss,
        diagnostics = FALSE))
    for (f in tries) {
        r <- tryCatch(suppressWarnings(suppressMessages(f())), error = function(e) NULL)
        if (!is.null(r) && is.finite(r$beta.hat[1]) && is.finite(r$beta.se[1]))
            return(c(r$beta.hat[1], r$beta.se[1]))
    }
    c(NA, NA)
}
METHODS <- list(IVW = est_ivw, Builtin_PL = est_builtin, dIVW = est_divw, RAPS_l2 = function(...) est_raps(...,
    loss = "l2"), RAPS_huber = function(...) est_raps(..., loss = "huber"))

msg("==== PART A: built-in estimator versus official packages on the 21 key estimates ====")
REAL <- list()
for (i in seq_len(nrow(KEY))) {
    k <- KEY[i]
    f <- pf(k$dir, k$drug, k$adr)
    if (!file.exists(f))
        next
    x <- readRDS(f)
    if (!isTRUE(x$ran) || is.null(x$dat))
        next
    d <- as.data.frame(x$dat)
    d <- d[d$mr_keep, ]
    if ("outlier" %in% names(d))
        d <- d[!d$outlier, ]
    if (nrow(d) < 3)
        next
    row <- data.table(cohort = k$cohort, drug = lab(k$drug), outcome = lab(k$adr), nsnp = nrow(d))
    for (m in names(METHODS)) {
        e <- METHODS[[m]](d$beta.exposure, d$beta.outcome, d$se.exposure, d$se.outcome)
        row[, (paste0(m, "_b")) := e[1]][, (paste0(m, "_se")) := e[2]][, (paste0(m, "_p")) :=
            2 * pnorm(-abs(e[1]/e[2]))]
    }
    REAL[[length(REAL) + 1]] <- row
}
REAL <- rbindlist(REAL, fill = TRUE)
cmp <- function(ref) {
    ok <- is.finite(REAL[[paste0(ref, "_b")]])
    if (!any(ok))
        return(sprintf("   built-in vs %-10s: not available", ref))
    db <- REAL$Builtin_PL_b[ok] - REAL[[paste0(ref, "_b")]][ok]
    rel <- abs(db)/abs(REAL[[paste0(ref, "_b")]][ok])
    sameDir <- sign(REAL$Builtin_PL_b[ok]) == sign(REAL[[paste0(ref, "_b")]][ok])
    sameSig <- (REAL$Builtin_PL_p[ok] < 0.05) == (REAL[[paste0(ref, "_p")]][ok] < 0.05)
    sprintf("   built-in vs %-10s: %d pairs | correlation of log-OR %.3f | median abs. difference %.4f (%.1f%% of the estimate) | same direction %d/%d | same significance %d/%d",
        ref, sum(ok), cor(REAL$Builtin_PL_b[ok], REAL[[paste0(ref, "_b")]][ok]), median(abs(db)), 100 *
            median(rel), sum(sameDir), sum(ok), sum(sameSig), sum(ok))
}
for (ref in c("RAPS_l2", "RAPS_huber", "dIVW", "IVW")) msg(cmp(ref))

msg("==== PART B: simulation (500 replicates per scenario) ====")
NREP <- 500
J <- 30
SX <- 0.01
SY <- 0.01
SC <- CJ(beta = c(0, 0.2), meanF = c(20, 50), tau = c(0, 0.005))
SIM <- list()
for (s in seq_len(nrow(SC))) {
    sc <- SC[s]
    res <- matrix(NA_real_, NREP, 2 * length(METHODS))
    for (r in seq_len(NREP)) {
        bx_true <- rnorm(J, 0, SX * sqrt(sc$meanF - 1))
        bx <- bx_true + rnorm(J, 0, SX)
        by <- sc$beta * bx_true + rnorm(J, 0, sc$tau) + rnorm(J, 0, SY)
        sx <- rep(SX, J)
        sy <- rep(SY, J)
        res[r, ] <- unlist(lapply(METHODS, function(f) f(bx, by, sx, sy)))
    }
    for (j in seq_along(METHODS)) {
        b <- res[, 2 * j - 1]
        se <- res[, 2 * j]
        ok <- is.finite(b) & is.finite(se)
        if (!any(ok))
            next
        cover <- mean(abs(b[ok] - sc$beta) <= 1.96 * se[ok])
        SIM[[length(SIM) + 1]] <- data.table(true_beta = sc$beta, mean_F = sc$meanF, tau = sc$tau, method = names(METHODS)[j],
            n_ok = sum(ok), mean_estimate = mean(b[ok]), bias = mean(b[ok]) - sc$beta, empirical_SD = sd(b[ok]),
            mean_SE = mean(se[ok]), coverage_95 = cover, rejection_rate = mean(abs(b[ok]/se[ok]) > 1.96))
    }
    msg(sprintf("   scenario %d/%d done (beta %.1f, mean F %d, tau %.3f)", s, nrow(SC), sc$beta, sc$meanF,
        sc$tau))
}
SIM <- rbindlist(SIM)
for (m in intersect(c("Builtin_PL", "RAPS_l2", "RAPS_huber", "dIVW", "IVW"), SIM$method)) {
    z <- SIM[method == m]
    msg(sprintf("   %-10s | coverage %.1f-%.1f%% | max |relative bias| at beta 0.2: %.1f%% | type I error (beta 0): %.1f-%.1f%%",
        m, 100 * min(z$coverage_95), 100 * max(z$coverage_95), 100 * max(abs(z[true_beta == 0.2]$bias)/0.2),
        100 * min(z[true_beta == 0]$rejection_rate), 100 * max(z[true_beta == 0]$rejection_rate)))
}

write_xlsx(list(Real_data_comparison = REAL, Simulation = SIM, README = data.table(Item = c("Builtin_PL",
    "RAPS_l2", "RAPS_huber", "dIVW", "IVW", "Simulation"), Meaning = c("Built-in profile-likelihood estimator used in R11 (l2 loss, additive over-dispersion)",
    "Official mr.raps, over-dispersion, l2 loss (the same model as the built-in)", "Official mr.raps, over-dispersion, Huber loss (robust to outlying SNPs)",
    "Debiased IVW, MendelianRandomization::mr_divw (Ye et al. 2021), with over-dispersion", "Multiplicative random-effects IVW",
    sprintf("%d SNPs, se(bx) = se(by) = %.2f, %d replicates; bx ~ N(0, (F-1) se^2); tau = SD of pleiotropic over-dispersion",
        J, SX, NREP)))), file.path(OUT, "R11b_RAPS_validation.xlsx"))
msg("==== R11b MR-RAPS VALIDATION DONE ====")
