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

HAS_MR <- requireNamespace("MendelianRandomization", quietly = TRUE)
HAS_MVMR <- requireNamespace("MVMR", quietly = TRUE)
GI <- gwasinfo_all()
KT <- case_K()
MIN_SNPS <- 5
P_INSTR <- 5e-06
MIN_CASES <- 100
UKB <- GI[(grepl("^ukb-[abd]-", id) & grepl("European", population, ignore.case = TRUE)) | id %in% c("ebi-a-GCST90013889",
    "ebi-a-GCST90013884")]
UKB[, nc := suppressWarnings(as.numeric(ncase))][is.na(nc), nc := 0]
UKB[, ss := suppressWarnings(as.numeric(sample_size))][is.na(ss), ss := 0]

pick_bin <- function(pat, lab, excl = NULL) {
    x <- UKB[grepl(pat, trait, ignore.case = TRUE) & grepl("^ukb-", id)]
    if (!is.null(excl))
        x <- x[!grepl(excl, trait, ignore.case = TRUE)]
    x <- x[order(-nc)]
    if (!nrow(x)) {
        msg("   NOT FOUND in UK Biobank: ", lab)
        return(data.table(label = lab, id = NA_character_, trait = NA_character_, ncase = NA_real_, note = "no UK Biobank GWAS"))
    }
    data.table(label = lab, id = x$id[1], trait = x$trait[1], ncase = x$nc[1], note = if (x$nc[1] < MIN_CASES)
        sprintf("only %d cases - not analysed", as.integer(x$nc[1]))
    else "")
}
pick_cont <- function(pat, lab, prefer = NULL) {
    x <- UKB[grepl(pat, trait, ignore.case = TRUE) & grepl("^ukb-", id)]
    if (!nrow(x)) {
        msg("   NOT FOUND: ", lab)
        return(NULL)
    }
    if (!is.null(prefer) && any(grepl(prefer, x$trait)))
        x <- x[grepl(prefer, trait)]
    x <- x[order(-ss)]
    data.table(label = lab, id = x$id[1], trait = x$trait[1])
}
run_mr <- function(eid, oid) {
    ins <- tryCatch(get_instr(eid, min_snps = MIN_SNPS), error = function(e) NULL)
    if (is.null(ins) || nrow(ins) < 3)
        return(list(status = "too few instruments"))
    o <- tryCatch(get_out(ins$SNP, oid), error = function(e) NULL)
    if (is.null(o) || !nrow(o))
        return(list(status = "no outcome data"))
    h <- suppressMessages(harmonise_data(ins, o, action = 2))
    h <- h[h$mr_keep, ]
    if (nrow(h) < 3)
        return(list(status = sprintf("only %d SNPs after harmonisation", nrow(h))))
    r <- mr_std(h)
    conv <- sfac(eid, KT, GI)/sfac(oid, KT, GI)
    r[, `:=`(b = b * conv, se = se * conv, wm_b = wm_b * conv, egger_b = egger_b * conv)]
    list(status = "Run", r = r, thr = attr(ins, "threshold") %||% NA_real_)
}
mvmr_fit <- function(bx, bxse, by, byse, j) {
    fit <- lm(by ~ bx - 1, weights = 1/byse^2)
    cf <- summary(fit)$coefficients
    sig <- summary(fit)$sigma
    se <- cf[, 2]/min(1, sig)
    b <- cf[, 1]
    res <- list(b = unname(b[j]), se = unname(se[j]), p = unname(2 * pnorm(-abs(b[j]/se[j]))), nsnp = nrow(bx),
        condF = NA_real_)
    if (HAS_MVMR) {
        fm <- tryCatch(MVMR::format_mvmr(BXGs = bx, BYG = by, seBXGs = bxse, seBYG = byse, RSID = seq_len(nrow(bx))),
            error = function(e) NULL)
        if (!is.null(fm)) {
            sf <- tryCatch(suppressWarnings(suppressMessages(MVMR::strength_mvmr(fm, gencov = 0))), error = function(e) NULL)
            if (!is.null(sf))
                res$condF <- as.numeric(sf[1, j])
        }
    }
    res
}
run_mvmr <- function(eid, cid, oid, tag) cached(paste("mv", tag, eid, cid, oid, sep = "__"), function() {
    ex <- retry(function() mv_extract_exposures(c(eid, cid), pval_threshold = P_INSTR, clump_r2 = 0.001,
        clump_kb = 10000, harmonise_strictness = 2, find_proxies = TRUE), paste("mv exposures", tag))
    if (is.null(ex) || !nrow(ex))
        return(NULL)
    oc <- retry(function() extract_outcome_data(unique(ex$SNP), oid, proxies = TRUE, rsq = 0.8), paste("mv outcome",
        oid))
    if (is.null(oc) || !nrow(oc))
        return(NULL)
    mv <- mv_harmonise_data(ex, oc, harmonise_strictness = 2)
    if (nrow(mv$exposure_beta) < MIN_SNPS)
        return(list(b = NULL, nsnp = nrow(mv$exposure_beta)))
    mvmr_fit(mv$exposure_beta, mv$exposure_se, mv$outcome_beta, mv$outcome_se, match(eid, colnames(mv$exposure_beta)))
})
orow <- function(b, se) list(OR = exp(b), lci = exp(b - 1.96 * se), uci = exp(b + 1.96 * se))

msg("==== PART A: drugs without a FinnGen counterpart -> UK Biobank outcomes ====")
DRUGS <- data.table(id = c("ukb-b-17918", "ukb-b-9971", "ukb-b-14609", "ukb-b-18799", "ukb-b-15895"),
    drug = c("Levothyroxine", "Thyroxine product", "Metformin", "Bendroflumethiazide", "Allopurinol"),
    indication = c("Hypothyroidism", "Hypothyroidism", "Diabetes", "High blood pressure", "Gout"))
OUTS <- rbindlist(list(pick_bin("J84|interstitial pulmonary|pulmonary fibrosis|fibrosing alveolitis",
    "Pulmonary fibrosis / ILD"), pick_bin("L51|erythema multiforme", "Erythema multiforme"), pick_bin("G62|G61|polyneuropathy|peripheral neuropathy",
    "Polyneuropathy"), pick_bin("G47\\.3|sleep apno|sleep apne", "Sleep apnoea"), pick_bin("M81|M80|osteoporosis",
    "Osteoporosis", excl = "fracture|medication"), pick_bin("D70|agranulocytosis", "Agranulocytosis"),
    data.table(label = "Cholelithiasis", id = "ebi-a-GCST90013889", trait = "Cholelithiasis (gall stones), UK Biobank (Firth)",
        ncase = UKB[id == "ebi-a-GCST90013889", nc][1] %||% NA_real_, note = "")))
for (i in seq_len(nrow(OUTS))) msg("   ", OUTS$label[i], ": ", OUTS$id[i] %||% "-", " = '", OUTS$trait[i],
    "', cases ", OUTS$ncase[i], " ", OUTS$note[i])
OK_OUT <- OUTS[!is.na(id) & note == ""]

A <- list()
for (i in seq_len(nrow(DRUGS))) for (j in seq_len(nrow(OK_OUT))) {
    d <- DRUGS[i]
    o <- OK_OUT[j]
    x <- tryCatch(run_mr(d$id, o$id), error = function(e) list(status = paste("error:", conditionMessage(e))))
    if (x$status != "Run") {
        msg("   ", d$drug, " -> ", o$label, ": ", x$status)
        A[[length(A) + 1]] <- data.table(drug = d$drug, drug_id = d$id, outcome = o$label, outcome_id = o$id,
            status = x$status)
        next
    }
    r <- x$r
    ci <- orow(r$b, r$se)
    A[[length(A) + 1]] <- data.table(drug = d$drug, drug_id = d$id, indication = d$indication, outcome = o$label,
        outcome_id = o$id, status = "Run", nsnp = r$nsnp, OR = ci$OR, lci = ci$lci, uci = ci$uci, p = r$p,
        WM_OR = exp(r$wm_b), WM_p = r$wm_p, Egger_OR = exp(r$egger_b), Egger_p = r$egger_p, Egger_intercept_p = r$egger_int_p,
        Q_p = r$Q_p, b = r$b, se = r$se)
    msg("   ", d$drug, " -> ", o$label, ": OR ", round(ci$OR, 3), " (", round(ci$lci, 3), "-", round(ci$uci,
        3), "), P ", fp(r$p), ", ", r$nsnp, " SNPs")
}
A <- rbindlist(A, fill = TRUE)
if ("p" %in% names(A)) A[status == "Run", FDR_q := p.adjust(p, "BH")]

msg("---- indication-adjusted MVMR (pairs with P < 0.05) ----")
IND <- rbindlist(list(cbind(indication = "Hypothyroidism", pick_cont("hypothyroidism|myxoedema", "Hypothyroidism")),
    cbind(indication = "Diabetes", pick_cont("^Diabetes diagnosed by doctor$|type 2 diabetes", "Diabetes",
        prefer = "^Diabetes diagnosed by doctor$")), cbind(indication = "High blood pressure", pick_cont("High blood pressure|hypertension",
        "High blood pressure", prefer = "Vascular/heart problems diagnosed by doctor: High blood pressure")),
    cbind(indication = "Gout", pick_cont("gout", "Gout", prefer = "self-reported: gout"))), fill = TRUE)
for (i in seq_len(nrow(IND))) msg("   indication ", IND$indication[i], ": ", IND$id[i], " = '", IND$trait[i],
    "'")
AM <- list()
SIG <- if ("p" %in% names(A)) A[status == "Run" & p < ALPHA] else A[0]
for (i in seq_len(nrow(SIG))) {
    r <- SIG[i]
    cid <- IND[indication == r$indication, id][1]
    if (is.na(cid %||% NA))
        next
    res <- tryCatch(run_mvmr(r$drug_id, cid, r$outcome_id, "A"), error = function(e) {
        msg("   PROBLEM ", r$drug, " -> ", r$outcome, ": ", conditionMessage(e))
        NULL
    })
    if (is.null(res) || is.null(res$b)) {
        msg("   ", r$drug, " -> ", r$outcome, " + ", r$indication, ": too few SNPs")
        next
    }
    conv <- sfac(r$drug_id, KT, GI)/sfac(r$outcome_id, KT, GI)
    mb <- res$b * conv
    ms <- res$se * conv
    ci <- orow(mb, ms)
    AM[[length(AM) + 1]] <- data.table(drug = r$drug, outcome = r$outcome, adjusted_for = r$indication,
        nsnp = res$nsnp, uv_OR = r$OR, uv_p = r$p, mv_OR = ci$OR, mv_lci = ci$lci, mv_uci = ci$uci, mv_p = res$p,
        conditional_F_drug = res$condF)
    msg("   ", r$drug, " -> ", r$outcome, " | + ", r$indication, ": OR ", round(r$OR, 2), " -> ", round(ci$OR,
        2), " (P ", fp(res$p), ", condF ", round(res$condF, 1), ")")
}
AM <- rbindlist(AM, fill = TRUE)

msg("==== PART B: air pollution (UK Biobank) ====")
POL <- rbindlist(list(pick_cont("Particulate matter air pollution \\(pm2\\.5\\)", "PM2.5", prefer = "2010"),
    pick_cont("Particulate matter air pollution \\(pm10\\)", "PM10", prefer = "2010"), pick_cont("Particulate matter air pollution \\(pm2\\.5-10\\)|pm2\\.5-10",
        "PM2.5-10", prefer = "2010"), pick_cont("Nitrogen dioxide air pollution", "NO2", prefer = "2010"),
    pick_cont("Nitrogen oxides air pollution", "NOx", prefer = "2010")))
for (i in seq_len(nrow(POL))) msg("   ", POL$label[i], ": ", POL$id[i], " = '", POL$trait[i], "'")
KEY <- data.table(id = c("ebi-a-GCST90013889", "ukb-a-559", "ukb-b-5655", "ukb-b-20542", "ukb-b-8855",
    "ukb-b-3229", "ukb-a-383", "ebi-a-GCST90013884", "ebi-a-GCST90013899"), label = c("Cholelithiasis (Firth)",
    "Cholelithiasis", "Dizziness", "Dizziness (R42)", "Hypotension", "Agranulocytosis", "Tinnitus", "Insomnia",
    "Allergy/anaphylaxis"))
B <- list()
for (i in seq_len(nrow(POL))) {
    ins <- tryCatch(get_instr(POL$id[i], min_snps = 3), error = function(e) NULL)
    msg("   ", POL$label[i], ": ", if (is.null(ins))
        0
    else nrow(ins), " instruments", if (!is.null(ins))
        paste0(" (P < ", attr(ins, "threshold"), ")")
    else "")
    for (j in seq_len(nrow(KEY))) {
        x <- tryCatch(run_mr(POL$id[i], KEY$id[j]), error = function(e) list(status = paste("error:",
            conditionMessage(e))))
        if (x$status != "Run") {
            B[[length(B) + 1]] <- data.table(pollutant = POL$label[i], outcome = KEY$label[j], status = x$status)
            next
        }
        r <- x$r
        ci <- orow(r$b, r$se)
        B[[length(B) + 1]] <- data.table(pollutant = POL$label[i], pollutant_id = POL$id[i], outcome = KEY$label[j],
            outcome_id = KEY$id[j], status = "Run", instr_threshold = x$thr, nsnp = r$nsnp, OR = ci$OR,
            lci = ci$lci, uci = ci$uci, p = r$p, WM_p = r$wm_p, Egger_intercept_p = r$egger_int_p, Q_p = r$Q_p)
        msg("      -> ", KEY$label[j], ": OR ", round(ci$OR, 3), ", P ", fp(r$p), " (", r$nsnp, " SNPs)")
    }
}
B <- rbindlist(B, fill = TRUE)
if ("p" %in% names(B)) B[status == "Run", FDR_q := p.adjust(p, "BH")]

msg("---- drug + pollutant MVMR ----")
PAIRS <- data.table(drug_id = c("ukb-b-10008", "ukb-b-11268", "ukb-b-11895", "ukb-b-11895"), drug = c("Atorvastatin",
    "Simvastatin", "Ramipril", "Ramipril"), outcome_id = c("ebi-a-GCST90013889", "ebi-a-GCST90013889",
    "ukb-b-5655", "ukb-b-20542"), outcome = c("Cholelithiasis", "Cholelithiasis", "Dizziness", "Dizziness (R42)"))
BM <- list()
for (i in seq_len(nrow(PAIRS))) {
    pr <- PAIRS[i]
    uv <- tryCatch(run_mr(pr$drug_id, pr$outcome_id), error = function(e) list(status = "error"))
    if (uv$status != "Run") {
        msg("   ", pr$drug, ": univariable MR not available")
        next
    }
    for (k in seq_len(nrow(POL))) {
        res <- tryCatch(run_mvmr(pr$drug_id, POL$id[k], pr$outcome_id, "B"), error = function(e) {
            msg("   PROBLEM ", pr$drug, " + ", POL$label[k], ": ", conditionMessage(e))
            NULL
        })
        if (is.null(res) || is.null(res$b)) {
            msg("   ", pr$drug, " -> ", pr$outcome, " + ", POL$label[k], ": too few SNPs")
            next
        }
        conv <- sfac(pr$drug_id, KT, GI)/sfac(pr$outcome_id, KT, GI)
        mb <- res$b * conv
        ms <- res$se * conv
        ci <- orow(mb, ms)
        BM[[length(BM) + 1]] <- data.table(drug = pr$drug, outcome = pr$outcome, adjusted_for = POL$label[k],
            nsnp = res$nsnp, uv_OR = exp(uv$r$b), uv_p = uv$r$p, mv_OR = ci$OR, mv_lci = ci$lci, mv_uci = ci$uci,
            mv_p = res$p, conditional_F_drug = res$condF)
        msg("   ", pr$drug, " -> ", pr$outcome, " | + ", POL$label[k], ": OR ", round(exp(uv$r$b), 2),
            " -> ", round(ci$OR, 2), " (P ", fp(res$p), ")")
    }
}
BM <- rbindlist(BM, fill = TRUE)

msg("==== PART C: smoking-stratified GWAS of the outcomes? ====")
ADRPAT <- "gall|cholelith|dizz|tinnitus|agranulocyt|anaphyla|urticaria|hypotension|insomnia|neutropen|skin eruption|tachycard"
GTXT <- do.call(paste, GI[, intersect(c("trait", "note", "subcategory"), names(GI)), with = FALSE])
C <- GI[grepl(ADRPAT, trait, ignore.case = TRUE) & grepl("smok", GTXT, ignore.case = TRUE), intersect(c("id",
    "trait", "population", "sample_size"), names(GI)), with = FALSE]
msg("   smoking-stratified ADR GWAS found: ", nrow(C), if (nrow(C)) paste0(" (", paste(head(C$trait,
    5), collapse = "; "), ")") else " - smoking can only be adjusted for (MVMR), not stratified")

write_xlsx(list(Outcomes_found = OUTS, Drug_MR = A, Indication_MVMR = AM, Pollutants = POL, Pollution_MR = B,
    Drug_pollutant_MVMR = BM, Smoking_stratified_search = if (nrow(C)) C else data.table(result = "No smoking-stratified GWAS of the ADR outcomes found in OpenGWAS")),
    file.path(OUT, "R10_UKB_extension.xlsx"))
FR <- rbindlist(list(if (nrow(A) && "p" %in% names(A)) A[status == "Run", .(panel = "a  Drugs without a FinnGen counterpart",
    lab = paste(drug, "→", outcome), OR, lci, uci, p, FDR_q)], if (nrow(B) && "p" %in% names(B)) B[status ==
    "Run", .(panel = "b  Air pollution (per unit)", lab = paste(pollutant, "→", outcome), OR, lci,
    uci, p, FDR_q)]), fill = TRUE)
if (!is.null(FR) && nrow(FR)) {
    FR[, sig := fifelse(FDR_q < ALPHA, "FDR < 0.05", fifelse(p < ALPHA, "P < 0.05", "P ≥ 0.05"))]
    FR <- FR[order(panel, -OR)][, lab := factor(lab, rev(unique(lab)))]
    lim <- c(0.25, 4)
    FR[, `:=`(lcp = pmax(lci, lim[1]), ucp = pmin(uci, lim[2]), ORp = pmin(pmax(OR, lim[1]), lim[2]))]
    FR[, lab := factor(paste0(as.character(lab), fifelse(OR < lim[1] | OR > lim[2], sprintf("  [OR %.2g, off scale]",
        OR), "")), levels = rev(unique(paste0(as.character(lab), fifelse(OR < lim[1] | OR > lim[2], sprintf("  [OR %.2g, off scale]",
        OR), "")))))]
    g <- ggplot(FR, aes(OR, lab)) + geom_vline(xintercept = 1, linetype = 2, linewidth = 0.3, colour = "grey50") +
        geom_errorbar(aes(xmin = lcp, xmax = ucp), width = 0, linewidth = 0.4, orientation = "y", colour = "grey35") +
        geom_point(aes(x = ORp, fill = sig), shape = 22, size = 1.9) + scale_fill_manual(values = c(`FDR < 0.05` = "#0B4F8A",
        `P < 0.05` = "#8FB3D9", `P ≥ 0.05` = "white"), name = NULL) + scale_x_log10(limits = lim) +
        facet_grid(panel ~ ., scales = "free_y", space = "free_y") + labs(x = "Odds ratio (95% CI), log scale; intervals clipped to the axis",
        y = NULL, title = "UK Biobank-only extension") + theme_pub() + theme(legend.position = "bottom",
        strip.text.y = element_text(angle = 0, hjust = 0))
    save_fig(g, "R10_UKB_extension_forest", 7.2, 1.6 + 0.16 * nrow(FR))
}
msg("Summary: Part A ", A[status == "Run", .N], " drug tests (P < 0.05: ", if ("p" %in% names(A)) A[status ==
    "Run" & p < ALPHA, .N] else 0, ", FDR < 0.05: ", if ("FDR_q" %in% names(A)) A[FDR_q < ALPHA, .N] else 0,
    ") | MVMR ", nrow(AM), " | Part B ", if (nrow(B)) B[status == "Run", .N] else 0, " pollution tests (FDR < 0.05: ",
    if ("FDR_q" %in% names(B)) B[FDR_q < ALPHA, .N] else 0, ") | drug + pollutant MVMR ", nrow(BM), " | smoking-stratified GWAS found: ",
    nrow(C))
msg("==== R10 UKB EXTENSION DONE ====")
