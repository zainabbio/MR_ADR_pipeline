
options(warn = 1, timeout = 3600)
suppressPackageStartupMessages({
    library(TwoSampleMR)
    library(ieugwasr)
    library(data.table)
    library(ggplot2)
})
HAS_XL <- requireNamespace("openxlsx", quietly = TRUE)
HAS_REPEL <- requireNamespace("ggrepel", quietly = TRUE)

TARGETS <- c("HMGCR", "PCSK9", "LDLR")
LDL_ID <- "ukb-d-30780_irnt"
GALL_ID <- "ebi-a-GCST90013889"
TOP_K <- 20
ALPHA <- 0.05
ROOT <- "UKB_drug_ADR"
DTC <- file.path(ROOT, "cache", "drugtarget")
CACHE <- file.path(ROOT, "cache", "metab")
OUT <- "Metabolite_signature"
if (!dir.exists(DTC)) stop("Run setwd(\"path/to/MR_ADR_pipeline\") first, and MR_drug_target_expanded.R before this script.")
for (d in c(CACHE, OUT)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
LOGF <- file.path(OUT, sprintf("log_%s.txt", format(Sys.time(), "%Y%m%d_%H%M")))
msg <- function(...) {
    m <- sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...))
    message(m)
    cat(m, "\n", file = LOGF, append = TRUE)
}
safe <- function(x) gsub("[^A-Za-z0-9_.-]+", "_", x)
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
fp <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.001, formatC(p, format = "e", digits = 1), formatC(p,
    format = "f", digits = 3)))

if (!nzchar(Sys.getenv("OPENGWAS_JWT")) && file.exists("MR_UKB_drug_ADR.R")) {
    tl <- grep("^MY_TOKEN <- \"", readLines("MR_UKB_drug_ADR.R", warn = FALSE), value = TRUE)
    tok <- sub("^MY_TOKEN <- \"([^\"]*)\".*$", "\\1", tl[1] %||% "")
    if (nzchar(tok))
        Sys.setenv(OPENGWAS_JWT = tok)
}
if (!nzchar(Sys.getenv("OPENGWAS_JWT"))) stop("No OpenGWAS token (put it in MY_TOKEN in MR_UKB_drug_ADR.R).")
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
cached <- function(name, fun) {
    f <- file.path(CACHE, paste0(safe(name), ".rds"))
    if (file.exists(f))
        return(readRDS(f))
    v <- fun()
    saveRDS(v, f)
    v
}

GI_F <- file.path(ROOT, "cache", "mvmr", "opengwas_gwasinfo_all.rds")
GI <- as.data.table(if (file.exists(GI_F)) readRDS(GI_F) else cached("gwasinfo_all", function() retry(function() as.data.table(ieugwasr::gwasinfo()),
    "gwasinfo")))
MET <- GI[grepl("^met-d-", id), .(id, trait, N = as.numeric(sample_size))]
if (!nrow(MET)) stop("No met-d (UK Biobank NMR) GWAS found in the OpenGWAS list.")
MET[, code := sub("^met-d-", "", id)]
MET[, type := fifelse(grepl("_pct$|_by_|ratio", code, ignore.case = TRUE), "Ratio/percentage", "Absolute")]
cls <- function(c) {
    if (grepl("_size$", c))
        return("Lipoprotein particle size")
    if (grepl("^(XXL|XL|L|M|S|XS)_(VLDL|LDL|HDL)_|^IDL_", c))
        return("Lipoprotein subclasses")
    if (grepl("^Apo", c))
        return("Apolipoproteins")
    if (grepl("TG", c))
        return("Triglycerides")
    if (grepl("(^|_)C$|_C_|Clinical_LDL|Total_C|Remnant|Free_C|Esterified|Cholesterol", c))
        return("Cholesterol")
    if (grepl("PL|Phosphoglyc|Cholines|Sphingo|Phosphatidylc", c))
        return("Phospholipids")
    if (grepl("FA|Omega|PUFA|MUFA|SFA|^LA|DHA|Unsaturation", c))
        return("Fatty acids")
    if (grepl("GlycA|Albumin|Creatinine", c))
        return("Other")
    if (grepl("^(Ala|Gly|His|Ile|Leu|Val|Phe|Tyr|Gln|Total_BCAA)", c))
        return("Amino acids")
    if (grepl("Glucose|Lactate|Pyruvate|Citrate", c))
        return("Glycolysis")
    if (grepl("bOHbutyrate|Acetate|Acetoacetate|Acetone", c))
        return("Ketone bodies")
    if (grepl("Albumin|Creatinine|GlycA", c))
        return("Other")
    if (grepl("_P$|_L$|_CE$|_FC$", c))
        return("Lipoprotein totals")
    "Other"
}
MET[, class := vapply(code, cls, "")]
MET[, short := fifelse(nchar(trait) > 38, paste0(substr(trait, 1, 36), "…"), trait)]
msg("UK Biobank NMR measures: ", nrow(MET), " (", sum(MET$type == "Absolute"), " absolute, ", sum(MET$type !=
    "Absolute"), " ratios/percentages)")

INS <- list()
for (g in TARGETS) {
    f <- file.path(DTC, paste0(safe(paste0("instr_", g, "_", LDL_ID)), ".rds"))
    if (!file.exists(f)) {
        msg("  ", g, ": cached instrument not found (run MR_drug_target_expanded.R first) - skipped")
        next
    }
    x <- readRDS(f)$dat
    if (is.null(x) || !nrow(x)) {
        msg("  ", g, ": no instrument - skipped")
        next
    }
    x$id.exposure <- g
    x$exposure <- g
    INS[[g]] <- x
    msg("  ", g, ": ", nrow(x), " cis-SNP(s)")
}
if (length(INS) < 2) stop("Need at least two targets with instruments.")
SNPS <- unique(unlist(lapply(INS, function(x) x$SNP)))

msg("==== Step 1: ", length(INS), " targets x ", nrow(MET), " metabolites (", length(SNPS), " SNPs) ====")
chunks <- split(MET$id, ceiling(seq_along(MET$id)/25))
OD <- rbindlist(lapply(seq_along(chunks), function(k) {
    d <- cached(sprintf("metout_chunk%02d_n%d", k, length(SNPS)), function() {
        msg("   metabolite chunk ", k, "/", length(chunks))
        as.data.table(retry(function() extract_outcome_data(SNPS, chunks[[k]], proxies = TRUE, rsq = 0.8),
            paste("metabolites chunk", k)))
    })
    d
}), fill = TRUE)
if (!nrow(OD)) stop("No metabolite data extracted.")
S1 <- rbindlist(lapply(names(INS), function(g) {
    e <- INS[[g]]
    rbindlist(lapply(MET$id, function(mid) {
        o <- OD[id.outcome == mid]
        if (!nrow(o))
            return(NULL)
        h <- suppressMessages(harmonise_data(e, as.data.frame(o), action = 2))
        h <- h[h$mr_keep, ]
        if (!nrow(h))
            return(NULL)
        h$beta.exposure <- -h$beta.exposure
        m <- suppressMessages(mr(h, method_list = if (nrow(h) == 1)
            "mr_wald_ratio"
        else "mr_ivw"))
        data.table(target = g, id = mid, nsnp = nrow(h), b = m$b[1], se = m$se[1], p = m$pval[1])
    }))
}))
S1[, FDR_q := p.adjust(p, "BH"), by = target]
S1 <- merge(S1, MET[, .(id, trait, short, code, class, type)], by = "id")
for (g in names(INS)) msg("  ", g, ": metabolites with FDR < 0.05 = ", S1[target == g & FDR_q < ALPHA,
    .N], " / ", S1[target == g, .N])
ldlc <- S1[grepl("^LDL_C$|^Clinical_LDL_C$", code), .(target, code, b = round(b, 2))]
if (nrow(ldlc)) msg("  sanity check, LDL-C itself (should be about -1 SD for every target): ", paste(ldlc$target,
    ldlc$code, ldlc$b, collapse = "; "))

W <- dcast(S1, id + trait + short + code + class + type ~ target, value.var = c("b", "se", "p", "FDR_q"))
CMP <- intersect(setdiff(names(INS), "HMGCR"), c("PCSK9", "LDLR"))
if (!"HMGCR" %in% names(INS)) stop("HMGCR instrument missing.")
for (c2 in CMP) {
    bh <- W[["b_HMGCR"]]
    sh <- W[["se_HMGCR"]]
    bc <- W[[paste0("b_", c2)]]
    sc <- W[[paste0("se_", c2)]]
    d <- bh - bc
    s <- sqrt(sh^2 + sc^2)
    W[, (paste0("diff_vs_", c2)) := d][, (paste0("diff_se_vs_", c2)) := s][, (paste0("diff_p_vs_",
        c2)) := 2 * pnorm(-abs(d/s))]
    W[, (paste0("diff_FDR_vs_", c2)) := p.adjust(get(paste0("diff_p_vs_", c2)), "BH")]
    msg("  HMGCR vs ", c2, ": metabolites differing at FDR < 0.05 = ", sum(W[[paste0("diff_FDR_vs_",
        c2)]] < ALPHA, na.rm = TRUE))
}
W[, hmgcr_specific := if ("PCSK9" %in% CMP) diff_FDR_vs_PCSK9 < ALPHA & FDR_q_HMGCR < ALPHA else FALSE]
W[is.na(hmgcr_specific), hmgcr_specific := FALSE]
setorderv(W, if ("PCSK9" %in% CMP) "diff_p_vs_PCSK9" else "p_HMGCR")

S3 <- NULL
top <- head(W[hmgcr_specific == TRUE & type == "Absolute", id], TOP_K)
if (length(top)) {
    msg("==== Step 3: ", length(top), " HMGCR-specific metabolites -> cholelithiasis ====")
    S3 <- rbindlist(lapply(top, function(mid) {
        e <- tryCatch(cached(paste0("metinstr_", mid), function() {
            x <- retry(function() extract_instruments(mid, p1 = 5e-08, clump = TRUE, r2 = 0.001, kb = 10000),
                paste("instruments", mid))
            if (is.null(x))
                NULL
            else x[(x$beta.exposure/x$se.exposure)^2 > 10, ]
        }), error = function(e) {
            msg("   PROBLEM ", mid, ": ", conditionMessage(e))
            NULL
        })
        if (is.null(e) || nrow(e) < 3)
            return(NULL)
        o <- tryCatch(cached(paste0("gallout_", mid), function() retry(function() extract_outcome_data(e$SNP,
            GALL_ID, proxies = TRUE, rsq = 0.8), "gallstones")), error = function(e) NULL)
        if (is.null(o) || !nrow(o))
            return(NULL)
        h <- suppressMessages(harmonise_data(e, o, action = 2))
        h <- h[h$mr_keep, ]
        if (nrow(h) < 3)
            return(NULL)
        m <- as.data.table(suppressMessages(mr(h, method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))))
        pl <- tryCatch(as.data.table(mr_pleiotropy_test(h)), error = function(e) NULL)
        iv <- m[method == "Inverse variance weighted"]
        r <- data.table(id = mid, nsnp = nrow(h), b = iv$b, se = iv$se, p = iv$pval, OR = exp(iv$b),
            lci = exp(iv$b - 1.96 * iv$se), uci = exp(iv$b + 1.96 * iv$se), wm_OR = exp(m[method == "Weighted median",
                b]), wm_p = m[method == "Weighted median", pval], egger_OR = exp(m[method == "MR Egger",
                b]), egger_p = m[method == "MR Egger", pval], egger_int_p = pl$pval %||% NA_real_)
        msg("   ", MET[id == mid, code], ": OR per 1-SD ", round(r$OR, 2), " (", round(r$lci, 2), "-",
            round(r$uci, 2), "), P ", fp(r$p), ", ", r$nsnp, " SNPs")
        r
    }), fill = TRUE)
    if (nrow(S3)) {
        S3[, FDR_q := p.adjust(p, "BH")]
        S3 <- merge(S3, W[, .(id, trait, short, code, class, b_HMGCR, b_PCSK9 = if ("b_PCSK9" %in% names(W))
            b_PCSK9
        else NA_real_)], by = "id")
        S3[, consistent_with_HMGCR_protection := sign(b_HMGCR) * sign(b) < 0]
    }
} else msg("No HMGCR-specific metabolite at FDR < 0.05 - step 3 skipped.")

README <- data.table(Item = c("Question", "Targets", "Metabolites", "Scale", "HMGCR vs comparator", "Step 3",
    "Caveats"), Detail = c("Which metabolic effects of HMGCR inhibition are not shared by PCSK9/LDLR LDL-lowering, and do they relate to gallstones?",
    "cis instruments (+/-100 kb, P < 5e-8, r2 < 0.1, F > 10) from the UK Biobank LDL-C GWAS, as in MR_drug_target_expanded.R.",
    "UK Biobank Nightingale NMR measures on OpenGWAS (met-d-*), inverse-normal transformed.", "SD change in the metabolite per 1-SD lower LDL-C through the target (IVW, or Wald ratio with one SNP).",
    "Difference of effects (z-test), BH-FDR across metabolites. Same LDL-C scale, so a difference is an effect beyond LDL-C lowering.",
    "HMGCR-specific absolute measures -> cholelithiasis (GCST90013889) with genome-wide metabolite instruments (P < 5e-8, r2 < 0.001); IVW, MR-Egger, weighted median.",
    "NMR measures are highly correlated (FDR is conservative for them); metabolite instruments are pleiotropic; exposure and outcome GWAS overlap within UK Biobank."))
if (HAS_XL) {
    wb <- openxlsx::createWorkbook()
    hs <- openxlsx::createStyle(fontColour = "white", fgFill = "#0B4F8A", textDecoration = "bold", wrapText = TRUE)
    addS <- function(nm, df) {
        if (is.null(df) || !nrow(df))
            return(invisible())
        df <- as.data.frame(df)
        for (c in names(df)) if (is.numeric(df[[c]]))
            df[[c]] <- signif(df[[c]], 4)
        openxlsx::addWorksheet(wb, nm)
        openxlsx::writeData(wb, nm, df, headerStyle = hs, withFilter = TRUE)
        openxlsx::freezePane(wb, nm, firstRow = TRUE)
        openxlsx::setColWidths(wb, nm, seq_len(ncol(df)), "auto")
    }
    addS("README", README)
    addS("HMGCR_vs_comparators", W)
    addS("Target_metabolite_MR", S1)
    addS("Specific_metab_to_gallstones", S3)
    openxlsx::saveWorkbook(wb, file.path(OUT, "Metabolite_signature_results.xlsx"), overwrite = TRUE)
}
fwrite(W, file.path(OUT, "HMGCR_vs_comparators.csv"))
if (!is.null(S3)) fwrite(S3, file.path(OUT, "Specific_metabolites_gallstones.csv"))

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
}
th <- theme_classic(base_size = 8) + theme(axis.text = element_text(size = 7, colour = "black"), legend.text = element_text(size = 7),
    strip.background = element_blank(), strip.text = element_text(size = 7.5, face = "bold"))
CLS_COL <- c(`Lipoprotein subclasses` = "#1F4E79", `Lipoprotein totals` = "#5B9BD5", Cholesterol = "#C0392B",
    Triglycerides = "#E67E22", Phospholipids = "#8E44AD", Apolipoproteins = "#16A085", `Fatty acids` = "#2E8B57",
    `Lipoprotein particle size` = "#7F8C8D", `Amino acids` = "#B7950B", Glycolysis = "#AF601A", `Ketone bodies` = "#D35400",
    Other = "#555555")

if ("b_PCSK9" %in% names(W)) {
    P1 <- W[type == "Absolute" & is.finite(b_HMGCR) & is.finite(b_PCSK9)]
    P1[, sig := fifelse(hmgcr_specific, "Differs (FDR < 0.05)", "Similar")]
    lim <- range(c(P1$b_HMGCR, P1$b_PCSK9))
    lim <- c(min(lim[1], -1.2), max(lim[2], 0.5))
    g1 <- ggplot(P1, aes(b_PCSK9, b_HMGCR)) + geom_abline(slope = 1, intercept = 0, linetype = 2, linewidth = 0.3,
        colour = "grey50") + geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey70") + geom_vline(xintercept = 0,
        linewidth = 0.2, colour = "grey70") + geom_point(aes(colour = class, shape = sig, size = sig),
        alpha = 0.85) + scale_shape_manual(values = c(`Differs (FDR < 0.05)` = 17, Similar = 16), name = NULL) +
        scale_size_manual(values = c(`Differs (FDR < 0.05)` = 2, Similar = 1.1), name = NULL) + scale_colour_manual(values = CLS_COL,
        name = NULL) + coord_equal(xlim = lim, ylim = lim) + labs(x = "PCSK9: SD change per 1-SD lower LDL-C",
        y = "HMGCR: SD change per 1-SD lower LDL-C") + th + theme(legend.position = "right")
    lab <- head(P1[sig == "Differs (FDR < 0.05)"][order(diff_p_vs_PCSK9)], 12)
    if (nrow(lab))
        g1 <- g1 + (if (HAS_REPEL)
            ggrepel::geom_text_repel(data = lab, aes(label = short), size = 2.1, max.overlaps = 30, min.segment.length = 0,
                seed = 1)
        else geom_text(data = lab, aes(label = short), size = 2.1, vjust = -0.8))
    save_fig(g1, "FigM1_HMGCR_vs_PCSK9_metabolites", 7.2, 5)
}

TOPD <- head(W[type == "Absolute"], 25)
if (nrow(TOPD)) {
    P2 <- melt(TOPD[, c("id", "short", "class", grep("^(b|se)_", names(TOPD), value = TRUE)), with = FALSE],
        id.vars = c("id", "short", "class"), measure.vars = patterns("^b_", "^se_"), value.name = c("b",
            "se"), variable.name = "k")
    bcols <- grep("^b_", names(TOPD), value = TRUE)
    P2[, target := factor(sub("^b_", "", bcols)[as.integer(k)], names(INS))]
    P2[, short := factor(short, rev(unique(TOPD$short)))]
    g2 <- ggplot(P2, aes(b, short, colour = target)) + geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3,
        colour = "grey50") + geom_pointrange(aes(xmin = b - 1.96 * se, xmax = b + 1.96 * se), position = position_dodge(width = 0.6),
        size = 0.15, linewidth = 0.4) + scale_colour_manual(values = c(HMGCR = "#C0392B", PCSK9 = "#1F4E79",
        LDLR = "#7F8C8D"), name = NULL) + labs(x = "SD change in metabolite per 1-SD lower LDL-C through the target (95% CI)",
        y = NULL) + th + theme(legend.position = "bottom")
    save_fig(g2, "FigM2_top_differing_metabolites", 7.2, 1.2 + 0.2 * nrow(TOPD))
}

if (!is.null(S3) && nrow(S3)) {
    P3 <- copy(S3)[order(OR)][, short := factor(short, unique(short))]
    g3 <- ggplot(P3, aes(OR, short)) + geom_vline(xintercept = 1, linetype = 2, linewidth = 0.3, colour = "grey50") +
        geom_linerange(aes(xmin = lci, xmax = uci), linewidth = 0.4, colour = "grey30") + geom_point(aes(fill = consistent_with_HMGCR_protection,
        shape = p < ALPHA), size = 1.9, colour = "grey10") + scale_shape_manual(values = c(`TRUE` = 22,
        `FALSE` = 21), labels = c(`TRUE` = "P < 0.05", `FALSE` = "P ≥ 0.05"), name = NULL) + scale_fill_manual(values = c(`TRUE` = "#C0392B",
        `FALSE` = "white"), labels = c(`TRUE` = "Direction fits HMGCR protection", `FALSE` = "Does not fit"),
        name = NULL) + scale_x_log10() + labs(x = "Odds ratio of cholelithiasis per 1-SD higher metabolite (95% CI)",
        y = NULL) + th + theme(legend.position = "bottom")
    save_fig(g3, "FigM3_specific_metabolites_gallstones", 7.2, 1.3 + 0.2 * nrow(P3))
}
writeLines(c("Figure M1. Metabolic effects of HMGCR versus PCSK9 LDL-lowering in UK Biobank.", "Each point is one absolute NMR measure: SD change per 1-SD lower LDL-C proxied by cis-variants in PCSK9 (x) and HMGCR (y). Points on the dashed identity line are affected equally per unit LDL-C lowering; triangles differ at FDR < 0.05 and are also changed by HMGCR at FDR < 0.05.",
    "", "Figure M2. The 25 measures that differ most between HMGCR and PCSK9, with the effect of each target (95% CI).",
    "", "Figure M3. HMGCR-specific measures and cholelithiasis: two-sample MR (IVW) per 1-SD higher metabolite. Red: the metabolite moves under HMGCR inhibition in the direction associated with lower gallstone risk."),
    file.path(OUT, "Figure_legends.txt"))

msg("Summary: HMGCR-specific metabolites (differ from PCSK9 at FDR < 0.05): ", sum(W$hmgcr_specific),
    if (!is.null(S3) && nrow(S3)) paste0(" | of these, related to gallstones at P < 0.05: ", S3[p < ALPHA,
        .N], " (direction fits HMGCR protection: ", S3[p < ALPHA & consistent_with_HMGCR_protection ==
        TRUE, .N], ")") else "")
msg("==== METABOLITE SIGNATURE DONE ====  ", OUT)
