options(warn = 1, timeout = 7200)
suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
})
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
if (!dir.exists(file.path("UKB_drug_ADR", "cache", "pairs"))) stop("Run setwd(\"path/to/MR_ADR_pipeline\") first.")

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
HAS_PW <- requireNamespace("patchwork", quietly = TRUE)
PD <- file.path("FinnGen_drug_ADR", "cache", "pairs")
SUM <- list()
LOO_ALL <- list()
pages <- list()
for (i in seq_len(nrow(FG_CAND))) {
    cd <- FG_CAND[i]
    f <- file.path(PD, paste0(safe(cd$drug), "__", safe(cd$adr), ".rds"))
    if (!file.exists(f)) {
        msg("   not found: ", basename(f))
        next
    }
    x <- readRDS(f)
    if (!isTRUE(x$ran))
        next
    d <- as.data.frame(x$dat)
    if ("outlier" %in% names(d))
        d <- d[!d$outlier, ]
    d <- d[d$mr_keep, ]
    lab <- sprintf("%s → %s", cd$drug_lab, cd$adr_lab)
    ivw <- suppressMessages(mr(d, method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median")))
    loo <- as.data.table(suppressMessages(mr_leaveoneout(d)))[!grepl("^All", SNP)]
    ss <- as.data.table(suppressMessages(mr_singlesnp(d)))[!grepl("^All", SNP)]
    b0 <- ivw$b[ivw$method == "Inverse variance weighted"]
    se0 <- ivw$se[ivw$method == "Inverse variance weighted"]
    SUM[[length(SUM) + 1]] <- data.table(pair = lab, nsnp = nrow(d), OR = exp(b0), lci = exp(b0 - 1.96 *
        se0), uci = exp(b0 + 1.96 * se0), LOO_OR_min = exp(min(loo$b)), LOO_OR_max = exp(max(loo$b)),
        LOO_all_P_below_0.05 = all(loo$p < ALPHA), LOO_most_influential_SNP = loo$SNP[which.max(abs(loo$b -
            b0))], LOO_max_shift_pct = 100 * max(abs(exp(loo$b) - exp(b0))/exp(b0)), single_SNP_same_direction_pct = 100 *
            mean(sign(ss$b) == sign(b0)), single_SNP_P_below_0.05 = sum(ss$p < ALPHA))
    LOO_ALL[[length(LOO_ALL) + 1]] <- loo[, pair := lab]
    msg(sprintf("   %-60s %2d SNPs | OR %.2f | leave-one-out range %.2f-%.2f | all LOO P<0.05: %s | %3.0f%% of SNPs same direction",
        lab, nrow(d), exp(b0), exp(min(loo$b)), exp(max(loo$b)), all(loo$p < ALPHA), 100 * mean(sign(ss$b) ==
            sign(b0))))
    dd <- data.table(bx = d$beta.exposure, by = d$beta.outcome, sx = d$se.exposure, sy = d$se.outcome)[,
        s := sign(bx)][, `:=`(bx = bx * s, by = by * s)]
    eg <- ivw[ivw$method == "MR Egger", ]
    eint <- tryCatch(mr_pleiotropy_test(d)$egger_intercept, error = function(e) 0)
    lines <- data.table(method = c("IVW", "MR-Egger", "Weighted median"), slope = c(b0, eg$b %||% NA,
        ivw$b[ivw$method == "Weighted median"] %||% NA), intercept = c(0, eint %||% 0, 0))
    pa <- ggplot(dd, aes(bx, by)) + geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey70") +
        geom_errorbar(aes(ymin = by - 1.96 * sy, ymax = by + 1.96 * sy), width = 0, colour = "grey75",
            linewidth = 0.3) + geom_errorbar(aes(xmin = bx - 1.96 * sx, xmax = bx + 1.96 * sx), width = 0,
        colour = "grey75", linewidth = 0.3, orientation = "y") + geom_point(size = 1.1, colour = "#2E8B57") +
        geom_abline(data = lines[!is.na(slope)], aes(slope = slope, intercept = intercept, linetype = method),
            linewidth = 0.45) + scale_linetype_manual(values = c(IVW = 1, `MR-Egger` = 2, `Weighted median` = 3),
        name = NULL) + labs(x = "SNP effect on drug use", y = "SNP effect on ADR", tag = "a") + theme_pub(7) +
        theme(legend.position = c(0.02, 0.98), legend.justification = c(0, 1), legend.key.height = unit(0.25,
            "cm"))
    ssf <- copy(ss)[, prec := 1/se]
    pb <- ggplot(ssf, aes(b, prec)) + geom_vline(xintercept = b0, linewidth = 0.4) + geom_point(size = 1.1,
        colour = "#2E8B57", alpha = 0.8) + labs(x = "Single-SNP estimate (log OR)", y = "Precision (1/SE)",
        tag = "b") + theme_pub(7)
    lo <- copy(loo)[order(b)][, SNP := factor(SNP, SNP)]
    pc <- ggplot(lo, aes(exp(b), SNP)) + geom_vline(xintercept = c(1, exp(b0)), linetype = c(2, 1), linewidth = 0.3,
        colour = c("grey50", "#2E8B57")) + geom_errorbar(aes(xmin = exp(b - 1.96 * se), xmax = exp(b +
        1.96 * se)), width = 0, linewidth = 0.3, orientation = "y", colour = "grey40") + geom_point(size = 0.8) +
        scale_x_log10() + labs(x = "OR with SNP left out", y = NULL, tag = "c") + theme_pub(7) + theme(axis.text.y = element_text(size = if (nrow(lo) >
        40)
        3.5
    else 5))
    sso <- copy(ss)[order(b)][, SNP := factor(SNP, SNP)]
    pdd <- ggplot(sso, aes(exp(b), SNP)) + geom_vline(xintercept = c(1, exp(b0)), linetype = c(2, 1),
        linewidth = 0.3, colour = c("grey50", "#2E8B57")) + geom_errorbar(aes(xmin = exp(b - 1.96 * se),
        xmax = exp(b + 1.96 * se)), width = 0, linewidth = 0.3, orientation = "y", colour = "grey40") +
        geom_point(size = 0.8) + scale_x_log10() + coord_cartesian(xlim = c(0.05, 20)) + labs(x = "Single-SNP OR (Wald ratio)",
        y = NULL, tag = "d") + theme_pub(7) + theme(axis.text.y = element_text(size = if (nrow(sso) >
        40)
        3.5
    else 5))
    if (HAS_PW) {
        pg <- patchwork::wrap_plots(pa, pb, pc, pdd, ncol = 2, heights = c(1, 1.6)) + patchwork::plot_annotation(title = lab,
            subtitle = sprintf("FinnGen R12 | %d SNPs | IVW OR %.2f (%.2f-%.2f)", nrow(d), exp(b0), exp(b0 -
                1.96 * se0), exp(b0 + 1.96 * se0)), theme = theme(plot.title = element_text(size = 9,
                face = "bold"), plot.subtitle = element_text(size = 7.5)))
        save_fig(pg, paste0("R4_pair_", safe(cd$drug), "__", safe(cd$adr)), 7.2, 7.5)
    }
}
S <- rbindlist(SUM)
if (!nrow(S)) stop("No FinnGen candidate pair found in FinnGen_drug_ADR/cache/pairs.")
write_xlsx(list(Summary = S, Leave_one_out = rbindlist(LOO_ALL, fill = TRUE)), file.path(OUT, "R4_loo_single_snp.xlsx"))
P <- copy(S)[, pair := factor(pair, rev(pair))]
g <- ggplot(P, aes(y = pair)) + geom_vline(xintercept = 1, linetype = 2, linewidth = 0.3, colour = "grey50") +
    geom_errorbar(aes(xmin = lci, xmax = uci), width = 0, linewidth = 0.45, colour = "grey30", orientation = "y") +
    geom_errorbar(aes(xmin = LOO_OR_min, xmax = LOO_OR_max), width = 0, linewidth = 2.6, colour = "#2E8B57",
        alpha = 0.45, orientation = "y") + geom_point(aes(x = OR), shape = 15, size = 2) + scale_x_log10() +
    labs(x = "OR (95% CI, thin line); range of leave-one-out estimates (thick band)", y = NULL, title = "FinnGen candidate ADRs: influence of single variants") +
    theme_pub()
save_fig(g, "R4_loo_summary", 7.2, 1.3 + 0.3 * nrow(P))
msg("Summary: ", nrow(S), " candidate pairs | leave-one-out estimates all P < 0.05 in ", S[LOO_all_P_below_0.05 ==
    TRUE, .N], " pairs")
msg("==== R4 LEAVE-ONE-OUT DONE ====")
