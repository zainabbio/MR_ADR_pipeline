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

pow <- function(b, se, a = ALPHA) {
    z <- qnorm(1 - a/2)
    pnorm(abs(b)/se - z) + pnorm(-abs(b)/se - z)
}

XL <- file.path("ThreeCohort", "ThreeCohort_results.xlsx")
if (!file.exists(XL)) stop("Run MR_three_cohort.R first (ThreeCohort/ThreeCohort_results.xlsx not found).")
E <- as.data.table(openxlsx::read.xlsx(XL, sheet = "Cohort_estimates"))
U <- E[cohort == "UK Biobank", .(concept, b_ukb = b)]
A <- merge(E[cohort != "UK Biobank", .(concept, cohort, b, se, p)], U, by = "concept")
A[, `:=`(power_full = pow(b_ukb, se), power_half = pow(b_ukb/2, se), MDOR80 = exp(sign(b_ukb) * 2.8 *
    se), observed_OR = exp(b), discovery_OR = exp(b_ukb))]
for (i in seq_len(nrow(A))) msg(sprintf("   %-45s %-14s power for discovery OR %.2f = %3.0f%%  (half effect: %3.0f%%), observed OR %.2f",
    A$concept[i], A$cohort[i], A$discovery_OR[i], 100 * A$power_full[i], 100 * A$power_half[i], A$observed_OR[i]))

dirs <- c(`UK Biobank` = file.path("UKB_drug_ADR", "cache", "pairs"), FinnGen = file.path("FinnGen_drug_ADR",
    "cache", "pairs"), `BioBank Japan` = file.path("BBJ_drug_ADR", "cache", "pairs"))
KT <- case_K()
M <- rbindlist(lapply(names(dirs), function(co) {
    if (!dir.exists(dirs[[co]]))
        return(NULL)
    x <- pair_rows(dirs[[co]])[status == "Run"]
    if (co == "UK Biobank") {
        conv <- mapply(function(d, o) {
            kd <- KT$K[match(d, KT$id)]
            ko <- KT$K[match(o, KT$id)]
            (if (is.finite(kd))
                kd * (1 - kd)
            else NA)/(if (grepl("^ukb-", o) && is.finite(ko))
                ko * (1 - ko)
            else 1)
        }, x$drug_id, x$adr_id)
        x[, se := se * conv]
    }
    x[is.finite(se), .(cohort = co, drug, adr, nsnp = nsnp_final, se, MDOR80 = exp(2.8 * se))]
}), fill = TRUE)
S <- M[, .(tests = .N, median_MDOR = median(MDOR80), q25 = quantile(MDOR80, 0.25), q75 = quantile(MDOR80,
    0.75), share_MDOR_below_1.2 = mean(MDOR80 < 1.2)), by = cohort]
for (i in seq_len(nrow(S))) msg(sprintf("   %-14s %3d tests, median minimum detectable OR %.2f (IQR %.2f-%.2f); %.0f%% of tests could detect OR 1.2",
    S$cohort[i], S$tests[i], S$median_MDOR[i], S$q25[i], S$q75[i], 100 * S$share_MDOR_below_1.2[i]))
write_xlsx(list(Replication_power = A, MDOR_all_tests = M, MDOR_summary = S), file.path(OUT, "R3_power.xlsx"))

A[, lab := factor(concept, rev(unique(concept)))]
PA <- melt(A[, .(lab, cohort, `Discovery effect` = power_full, `Half the discovery effect` = power_half)],
    id.vars = c("lab", "cohort"), variable.name = "assumed", value.name = "power")
g1 <- ggplot(PA, aes(power, lab, fill = cohort, alpha = assumed)) + geom_col(position = position_dodge2(width = 0.8,
    preserve = "single"), width = 0.75) + geom_vline(xintercept = 0.8, linetype = 2, linewidth = 0.3) +
    scale_fill_manual(values = COH_COL[c("FinnGen", "BioBank Japan")], name = NULL) + scale_alpha_manual(values = c(1,
    0.45), name = "Assumed true effect") + scale_x_continuous(labels = scales::percent, limits = c(0,
    1), expand = c(0, 0)) + labs(x = "Power (two-sided α = 0.05)", y = NULL, tag = "a") + theme_pub() +
    theme(legend.position = "bottom", legend.box = "vertical")
M[, cohort := factor(cohort, names(COH_COL))]
g2 <- ggplot(M, aes(cohort, MDOR80, colour = cohort)) + geom_hline(yintercept = c(1.2, 1.5), linetype = 3,
    linewidth = 0.3, colour = "grey40") + geom_jitter(width = 0.18, height = 0, size = 0.8, alpha = 0.55) +
    geom_boxplot(fill = NA, outlier.shape = NA, width = 0.45, colour = "black", linewidth = 0.35) + scale_colour_manual(values = COH_COL,
    guide = "none") + scale_y_log10(breaks = c(1.1, 1.2, 1.5, 2, 3, 5, 10)) + coord_cartesian(ylim = c(1.02,
    10)) + labs(x = NULL, y = "Minimum detectable OR at 80% power", tag = "b") + theme_pub()
fig <- if (requireNamespace("patchwork", quietly = TRUE)) patchwork::wrap_plots(g1, g2, widths = c(1.6,
    1)) else g1
save_fig(fig, "R3_power", 7.2, max(3.2, 1.6 + 0.28 * length(unique(A$concept))))
msg("==== R3 POWER DONE ====")
