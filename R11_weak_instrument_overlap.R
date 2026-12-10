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

suppressPackageStartupMessages(library(TwoSampleMR))
if (!requireNamespace("mr.raps", quietly = TRUE)) {
    msg("Installing the mr.raps package (one time) ...")
    tryCatch(install.packages("mr.raps", repos = "https://cloud.r-project.org"), error = function(e) msg("   could not install mr.raps: ",
        conditionMessage(e)))
}
HAS_RAPS <- requireNamespace("mr.raps", quietly = TRUE)
msg("mr.raps package available: ", HAS_RAPS, if (HAS_RAPS) paste0(" (version ", utils::packageVersion("mr.raps"),
    ")") else "")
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
raps <- function(d) {
    if (nrow(d) < 3)
        return(c(b = NA, se = NA, p = NA))
    dd <- data.frame(beta.exposure = d$beta.exposure, beta.outcome = d$beta.outcome, se.exposure = d$se.exposure,
        se.outcome = d$se.outcome)
    tries <- list(function() mr.raps::mr.raps(dd, diagnostics = FALSE), function() mr.raps::mr.raps(d$beta.exposure,
        d$beta.outcome, d$se.exposure, d$se.outcome, over.dispersion = TRUE, loss.function = "huber"),
        function() mr.raps::mr.raps.overdispersed.robust(d$beta.exposure, d$beta.outcome, d$se.exposure,
            d$se.outcome), function() {
            m <- suppressMessages(TwoSampleMR::mr(d, method_list = "mr_raps"))
            list(beta.hat = m$b, beta.se = m$se)
        })
    tries[[5]] <- function() raps_builtin(d$beta.exposure, d$beta.outcome, d$se.exposure, d$se.outcome)
    for (k in seq_along(tries)) {
        if (k < 4 && !HAS_RAPS)
            next
        if (k == 4 && !requireNamespace("mr.raps", quietly = TRUE))
            next
        r <- tryCatch(suppressWarnings(suppressMessages(tries[[k]]())), error = function(e) {
            if (!exists("RAPS_ERR"))
                RAPS_ERR <<- conditionMessage(e)
            NULL
        })
        if (is.null(r))
            next
        b <- r$beta.hat %||% r$beta %||% r$b
        se <- r$beta.se %||% r$se
        if (length(b) && length(se) && is.finite(b[1]) && is.finite(se[1])) {
            RAPS_HOW <<- k
            return(c(b = b[1], se = se[1], p = 2 * pnorm(-abs(b[1]/se[1]))))
        }
    }
    c(b = NA, se = NA, p = NA)
}
isq_gx <- function(bx, sx) {
    bx <- abs(bx)
    w <- 1/sx^2
    mu <- sum(w * bx)/sum(w)
    Q <- sum(w * (bx - mu)^2)
    max(0, (Q - (length(bx) - 1))/Q)
}

RES <- list()
for (i in seq_len(nrow(KEY))) {
    k <- KEY[i]
    f <- pf(k$dir, k$drug, k$adr)
    if (!file.exists(f)) {
        msg("   not found: ", f)
        next
    }
    x <- readRDS(f)
    if (!isTRUE(x$ran) || is.null(x$dat)) {
        msg("   not run: ", basename(f))
        next
    }
    d <- as.data.frame(x$dat)
    d <- d[d$mr_keep, ]
    if ("outlier" %in% names(d))
        d <- d[!d$outlier, ]
    if (nrow(d) < 3)
        next
    Fs <- (d$beta.exposure/d$se.exposure)^2
    iv <- suppressMessages(mr(d, method_list = "mr_ivw"))
    rp <- raps(d)
    conv <- if (k$cohort == "UK Biobank")
        sfac(k$drug, KT)/sfac(k$adr, KT)
    else 1
    ci <- function(b, se) sprintf("%.2f (%.2f–%.2f)", exp(b * conv), exp((b - 1.96 * se) * conv), exp((b +
        1.96 * se) * conv))
    row <- data.table(cohort = k$cohort, group = k$group, drug = lab(k$drug), outcome = lab(k$adr), nsnp = nrow(d),
        mean_F = mean(Fs), min_F = min(Fs), n_F_below_10 = sum(Fs < 10), I2GX = isq_gx(d$beta.exposure,
            d$se.exposure), max_overlap_bias_pct = 100/mean(Fs), IVW_OR = exp(iv$b * conv), IVW_lci = exp((iv$b -
            1.96 * iv$se) * conv), IVW_uci = exp((iv$b + 1.96 * iv$se) * conv), IVW_p = iv$pval, RAPS_OR = exp(rp[["b"]] *
            conv), RAPS_lci = exp((rp[["b"]] - 1.96 * rp[["se"]]) * conv), RAPS_uci = exp((rp[["b"]] +
            1.96 * rp[["se"]]) * conv), RAPS_p = rp[["p"]])
    row[, RAPS_vs_IVW_pct := 100 * (log(RAPS_OR) - log(IVW_OR))/abs(log(IVW_OR))]
    row[, agree := !is.na(RAPS_p) & sign(log(RAPS_OR)) == sign(log(IVW_OR)) & ((RAPS_p < ALPHA) ==
        (IVW_p < ALPHA))]
    RES[[length(RES) + 1]] <- row
    msg(sprintf("   %-14s %-30s -> %-30s %3d SNPs | mean F %5.1f | max overlap bias %4.1f%% | IVW %s P %s | RAPS %s P %s",
        k$cohort, row$drug, row$outcome, nrow(d), row$mean_F, row$max_overlap_bias_pct, ci(iv$b, iv$se),
        fp(iv$pval), if (is.na(rp[["b"]]))
            "NA"
        else ci(rp[["b"]], rp[["se"]]), fp(rp[["p"]])))
}
R <- rbindlist(RES, fill = TRUE)
if (all(is.na(R$RAPS_p))) msg("   MR-RAPS could not be estimated. First error: ", if (exists("RAPS_ERR")) RAPS_ERR else "package not available") else msg("   MR-RAPS estimated with ",
    if (RAPS_HOW == 5) "the built-in profile-likelihood implementation" else paste("mr.raps call style",
        RAPS_HOW))
if (!nrow(R)) stop("No cached pair found - run setwd(\"path/to/MR_ADR_pipeline\") first.")
write_xlsx(list(Weak_instrument_overlap = R, README = data.table(Column = c("mean_F / min_F", "max_overlap_bias_pct",
    "I2GX", "RAPS_*", "agree"), Meaning = c("Instrument strength (F = beta^2/se^2 per SNP)", "With complete sample overlap, the expected bias is at most ~1/F of the confounded observational association (Burgess 2016)",
    "Regression dilution for MR-Egger (NOME); > 0.9 is adequate", "MR-RAPS with over-dispersion and Huber loss (robust to weak instruments and outliers)",
    "Same direction and same significance (P < 0.05) as IVW"))), file.path(OUT, "R11_weak_instrument_overlap.xlsx"))

P <- melt(R[, .(lab = sprintf("%s: %s → %s", cohort, drug, outcome), group, IVW_OR, IVW_lci, IVW_uci,
    RAPS_OR, RAPS_lci, RAPS_uci)], id.vars = c("lab", "group"), measure.vars = patterns(OR = "_OR$",
    lci = "_lci$", uci = "_uci$"), variable.name = "method")
P[, method := factor(c("IVW", "MR-RAPS")[method], c("IVW", "MR-RAPS"))]
P <- P[is.finite(OR)][, lab := factor(lab, rev(unique(lab)))]
g <- ggplot(P, aes(OR, lab, colour = method)) + geom_vline(xintercept = 1, linetype = 2, linewidth = 0.3,
    colour = "grey50") + geom_errorbar(aes(xmin = lci, xmax = uci), width = 0, linewidth = 0.45, orientation = "y",
    position = position_dodge(width = 0.6)) + geom_point(size = 1.6, position = position_dodge(width = 0.6)) +
    scale_colour_manual(values = c(IVW = "#0B4F8A", `MR-RAPS` = "#C0392B"), name = NULL) + scale_x_log10() +
    facet_grid(group ~ ., scales = "free_y", space = "free_y") + labs(x = "Odds ratio (95% CI), log scale",
    y = NULL, title = "Key findings: IVW versus weak-instrument-robust MR-RAPS") + theme_pub() + theme(legend.position = "top",
    strip.text.y = element_text(angle = 0, hjust = 0))
save_fig(g, "R11_weak_instrument_overlap_forest", 7.2, 1.4 + 0.22 * nrow(R))
msg("Summary: ", nrow(R), " key estimates | mean F range ", round(min(R$mean_F), 1), "-", round(max(R$mean_F),
    1), " | max overlap bias ", round(min(R$max_overlap_bias_pct), 1), "-", round(max(R$max_overlap_bias_pct),
    1), "% | MR-RAPS agrees with IVW: ", R[agree == TRUE, .N], "/", R[!is.na(RAPS_p), .N])
msg("==== R11 WEAK-INSTRUMENT / OVERLAP DONE ====")
