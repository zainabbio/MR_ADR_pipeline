suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
    library(patchwork)
    library(openxlsx)
})

OUT <- "ThreeCohort"
dir.create(OUT, showWarnings = FALSE)
P_UKB <- file.path("UKB_drug_ADR", "cache", "pairs")
P_FG <- file.path("FinnGen_drug_ADR", "cache", "pairs")
P_BBJ <- file.path("BBJ_drug_ADR", "cache", "pairs")
K_UKB <- file.path("UKB_drug_ADR", "cache", "case_fractions.csv")
for (p in c(P_UKB, P_FG, P_BBJ, K_UKB)) if (!file.exists(p)) stop("Not found: ", p, "  (run setwd() to the pipeline folder first)")
msg <- function(...) message(sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...)))
safe <- function(x) gsub("[^A-Za-z0-9_.-]+", "_", x)
ALPHA <- 0.05

CONCEPTS <- rbindlist(list(list(concept = "Statins → Cholelithiasis", ukb_drugs = "ukb-b-10008;ukb-b-11268;ukb-b-18062;ukb-b-13664",
    ukb_adr = "ebi-a-GCST90013889", fg_drug = "RX_STATIN", fg_adr = "CHOLELITH_BROAD", bbj_drug = "C10AA",
    bbj_adr = "ebi-a-GCST90018599", note = "Supported by HMGCR drug-target MR (UKB)"), list(concept = "BP-lowering drugs → Dizziness",
    ukb_drugs = "ukb-b-11895;ukb-b-12095;ukb-b-9207;ukb-b-11632;ukb-b-18799", ukb_adr = "ukb-b-5655",
    fg_drug = "RX_ANTIHYP", fg_adr = "R18_DIZZI_GIDDI", bbj_drug = NA, bbj_adr = NA, note = "Positive control; persists after SBP adjustment (UKB MVMR, ramipril)"),
    list(concept = "BP-lowering drugs → Hypotension", ukb_drugs = "ukb-b-11895;ukb-b-12095;ukb-b-9207;ukb-b-11632;ukb-b-18799",
        ukb_adr = "ukb-b-8855", fg_drug = "RX_ANTIHYP", fg_adr = "HYPOTE_DRUGS", bbj_drug = NA, bbj_adr = NA,
        note = "On-target adverse effect (positive control)"), list(concept = "Statins → Dizziness",
        ukb_drugs = "ukb-b-10008;ukb-b-11268;ukb-b-18062;ukb-b-13664", ukb_adr = "ukb-b-5655", fg_drug = "RX_STATIN",
        fg_adr = "R18_DIZZI_GIDDI", bbj_drug = NA, bbj_adr = NA, note = "Possible cardiovascular-indication confounding"),
    list(concept = "Glucose-lowering drugs → Cholelithiasis", ukb_drugs = "ukb-b-15445;ukb-b-14609;ukb-b-8602",
        ukb_adr = "ebi-a-GCST90013889", fg_drug = "KELA_DIAB_INSUL_EXMORE", fg_adr = "CHOLELITH_BROAD",
        bbj_drug = "A10", bbj_adr = "ebi-a-GCST90018599", note = "Explained by diabetes/BMI in UKB MVMR (indication)"),
    list(concept = "Glucose-lowering drugs → Insomnia", ukb_drugs = "ukb-b-15445;ukb-b-14609;ukb-b-8602",
        ukb_adr = "ebi-a-GCST90013884", fg_drug = "KELA_DIAB_INSUL_EXMORE", fg_adr = "F5_INSOMNIA", bbj_drug = "A10",
        bbj_adr = "ebi-a-GCST90018649", note = "Attenuated by diabetes/BMI in UKB MVMR (indication)"),
    list(concept = "Glucose-lowering drugs → Allergy/urticaria", ukb_drugs = "ukb-b-15445;ukb-b-14609;ukb-b-8602",
        ukb_adr = "ebi-a-GCST90013949", fg_drug = "KELA_DIAB_INSUL_EXMORE", fg_adr = "L12_URTICA_ALLERG",
        bbj_drug = "A10", bbj_adr = "ebi-a-GCST90018716", note = ""), list(concept = "Aspirin/antithrombotics → Cholelithiasis",
        ukb_drugs = "ukb-b-8755", ukb_adr = "ebi-a-GCST90013889", fg_drug = NA, fg_adr = NA, bbj_drug = "B01A",
        bbj_adr = "ebi-a-GCST90018599", note = "No aspirin exposure GWAS in FinnGen R12"), list(concept = "Inhaled β2-agonists → Allergy/urticaria",
        ukb_drugs = "ukb-b-12301", ukb_adr = "ebi-a-GCST90013949", fg_drug = NA, fg_adr = NA, bbj_drug = "R03A",
        bbj_adr = "ebi-a-GCST90018716", note = "Explained by asthma in UKB MVMR (indication)"), list(concept = "Paracetamol/NSAIDs → Tinnitus",
        ukb_drugs = "ukb-b-8147", ukb_adr = "ukb-a-383", fg_drug = "RX_PARACETAMOL_NSAID", fg_adr = "H8_TINNITUS",
        bbj_drug = NA, bbj_adr = NA, note = "Salicylate/NSAID ototoxicity (FinnGen signal)")), fill = TRUE)

KT <- fread(K_UKB)[, K := ncase/(ncase + ncontrol)]
kk <- function(i) {
    k <- KT$K[match(i, KT$id)]
    ifelse(is.finite(k), k * (1 - k), NA_real_)
}
read_pair <- function(dir, did, oid) {
    if (is.na(did) || is.na(oid))
        return(NULL)
    f <- file.path(dir, paste0(safe(did), "__", safe(oid), ".rds"))
    if (!file.exists(f))
        return(NULL)
    r <- readRDS(f)$row
    if (!isTRUE(r$status == "Run"))
        return(data.table(status = r$status, reason = r$reason %||% NA_character_))
    r
}
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

ukb_all <- list()
EST <- list()
for (i in seq_len(nrow(CONCEPTS))) {
    cc <- CONCEPTS[i]
    u <- rbindlist(lapply(strsplit(cc$ukb_drugs, ";")[[1]], function(d) {
        r <- read_pair(P_UKB, d, cc$ukb_adr)
        if (is.null(r) || !isTRUE(r$status == "Run"))
            return(NULL)
        conv <- kk(d)/(if (grepl("^ukb-", cc$ukb_adr))
            kk(cc$ukb_adr)
        else 1)
        data.table(concept = cc$concept, ukb_drug = r$drug, ukb_drug_id = d, adr = r$adr, nsnp = r$nsnp_final,
            b = r$b * conv, se = r$se * conv, p = r$p, conv = conv)
    }), fill = TRUE)
    if (nrow(u)) {
        u <- u[is.finite(se)]
        ukb_all[[i]] <- u
        best <- u[which.min(p)]
        EST[[length(EST) + 1]] <- data.table(concept = cc$concept, cohort = "UK Biobank", exposure = best$ukb_drug,
            outcome = best$adr, nsnp = best$nsnp, b = best$b, se = best$se, p = best$p)
    }
    for (co in list(list("FinnGen", P_FG, cc$fg_drug, cc$fg_adr), list("BioBank Japan", P_BBJ, cc$bbj_drug,
        cc$bbj_adr))) {
        r <- read_pair(co[[2]], co[[3]], co[[4]])
        if (!is.null(r) && isTRUE(r$status == "Run"))
            EST[[length(EST) + 1]] <- data.table(concept = cc$concept, cohort = co[[1]], exposure = r$drug,
                outcome = r$adr, nsnp = r$nsnp_final, b = r$b, se = r$se, p = r$p)
    }
}
E <- rbindlist(EST, fill = TRUE)
UALL <- rbindlist(ukb_all, fill = TRUE)
if (!nrow(E)) stop("No cached estimates found for any concept.")
msg("Estimates found: ", nrow(E), " (", paste(names(table(E$cohort)), table(E$cohort), sep = " = ", collapse = ", "),
    ")")

meta <- function(b, se) {
    ok <- is.finite(b) & is.finite(se) & se > 0
    b <- b[ok]
    se <- se[ok]
    k <- length(b)
    if (k == 0)
        return(list(k = 0L, b = NA_real_, se = NA_real_, p = NA_real_, bR = NA_real_, seR = NA_real_,
            pR = NA_real_, Q = NA_real_, Qp = NA_real_, I2 = NA_real_, tau2 = NA_real_))
    w <- 1/se^2
    bF <- sum(w * b)/sum(w)
    seF <- sqrt(1/sum(w))
    Q <- sum(w * (b - bF)^2)
    df <- k - 1
    tau2 <- if (k > 1)
        max(0, (Q - df)/(sum(w) - sum(w^2)/sum(w)))
    else 0
    wr <- 1/(se^2 + tau2)
    bR <- sum(wr * b)/sum(wr)
    seR <- sqrt(1/sum(wr))
    list(k = k, b = bF, se = seF, p = 2 * pnorm(-abs(bF/seF)), bR = bR, seR = seR, pR = 2 * pnorm(-abs(bR/seR)),
        Q = if (k > 1) Q else NA_real_, Qp = if (k > 1) pchisq(Q, df, lower.tail = FALSE) else NA_real_,
        I2 = if (k > 1 && Q > 0) max(0, (Q - df)/Q) else if (k > 1) 0 else NA_real_, tau2 = tau2)
}
S <- rbindlist(lapply(CONCEPTS$concept, function(cn) {
    e <- E[concept == cn]
    g <- function(co, w) if (nrow(e[cohort == co]))
        e[cohort == co][[w]]
    else NA_real_
    rep <- e[cohort != "UK Biobank"]
    mr <- meta(rep$b, rep$se)
    ma <- meta(e$b, e$se)
    ub <- g("UK Biobank", "b")
    up <- g("UK Biobank", "p")
    grade <- if (!is.finite(ub))
        "No UK Biobank estimate"
    else if (mr$k == 0)
        "Not testable outside UK Biobank"
    else if (!isTRUE(up < ALPHA)) {
        if (isTRUE(mr$p < ALPHA))
            "Signal in replication cohort(s) only (UKB null)"
        else "No consistent signal"
    }
    else {
        same <- sign(mr$b) == sign(ub)
        if (same && mr$p < ALPHA && (mr$k == 1 || isTRUE(mr$Qp >= ALPHA)))
            if (mr$k > 1)
                "Replicated across ancestries"
            else "Replicated in one cohort"
        else if (same && mr$p < ALPHA)
            "Replicated, heterogeneous"
        else if (same)
            "Directionally consistent, not significant"
        else "Not replicated (opposite direction)"
    }
    data.table(concept = cn, note = CONCEPTS[concept == cn, note], UKB_OR = exp(ub), UKB_p = g("UK Biobank",
        "p"), FinnGen_OR = exp(g("FinnGen", "b")), FinnGen_p = g("FinnGen", "p"), BBJ_OR = exp(g("BioBank Japan",
        "b")), BBJ_p = g("BioBank Japan", "p"), rep_k = mr$k, rep_OR = exp(mr$b), rep_lci = exp(mr$b -
        1.96 * mr$se), rep_uci = exp(mr$b + 1.96 * mr$se), rep_p = mr$p, rep_het_p = mr$Qp, all_k = ma$k,
        all_OR_FE = exp(ma$b), all_lci_FE = exp(ma$b - 1.96 * ma$se), all_uci_FE = exp(ma$b + 1.96 *
            ma$se), all_p_FE = ma$p, all_OR_RE = exp(ma$bR), all_lci_RE = exp(ma$bR - 1.96 * ma$seR),
        all_uci_RE = exp(ma$bR + 1.96 * ma$seR), all_p_RE = ma$pR, all_Q_p = ma$Qp, all_I2 = ma$I2, evidence = grade,
        .rep_b = mr$b, .rep_se = mr$se, .all_b = ma$bR, .all_se = ma$seR)
}))
msg("Evidence grades:")
for (i in seq_len(nrow(S))) msg("  ", S$concept[i], ": ", S$evidence[i], if (is.finite(S$rep_p[i])) sprintf("  (replication OR %.2f, P = %.2g)",
    S$rep_OR[i], S$rep_p[i]) else "")

ARW <- "→"
IS_MAC <- Sys.info()[["sysname"]] == "Darwin" && isTRUE(capabilities("aqua"))
PDF_DEV <- if (IS_MAC) function(filename, width, height, ...) grDevices::quartz(type = "pdf", file = filename,
    width = width, height = height) else if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf else function(filename,
    width, height, ...) grDevices::pdf(filename, width, height, useDingbats = FALSE)
save_fig <- function(p, name, w, h) {
    f <- file.path(OUT, name)
    tryCatch(ggsave(paste0(f, ".pdf"), p, width = w, height = h, device = PDF_DEV, limitsize = FALSE),
        error = function(e) msg("PDF failed: ", conditionMessage(e)))
    tryCatch(ggsave(paste0(f, ".png"), p, width = w, height = h, dpi = 600, bg = "white", limitsize = FALSE),
        error = function(e) msg("PNG failed: ", conditionMessage(e)))
}
peq <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, sprintf("%.1e", p), sprintf("%.3f", p)))
orci <- function(o, l, u) sprintf("%.2f (%.2f–%.2f)", o, l, u)

ord <- S[order(match(evidence, c("Replicated across ancestries", "Replicated in one cohort", "Replicated, heterogeneous",
    "Directionally consistent, not significant", "Signal in replication cohort(s) only (UKB null)", "Not replicated (opposite direction)",
    "No consistent signal", "Not testable outside UK Biobank", "No UK Biobank estimate"))), concept]
rows <- list()
y <- 0
for (cn in rev(ord)) {
    s <- S[concept == cn]
    e <- E[concept == cn]
    add <- function(lab, kind, b, se, p) {
        y <<- y + 1
        rows[[length(rows) + 1]] <<- data.table(concept = cn, y = y, lab = lab, kind = kind, OR = exp(b),
            lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), p = p)
    }
    if (is.finite(s$.all_b) && s$all_k > 1)
        add("All cohorts (random effects)", "Meta (all)", s$.all_b, s$.all_se, s$all_p_RE)
    if (is.finite(s$.rep_b) && s$rep_k > 1)
        add("FinnGen + BBJ (replication)", "Meta (replication)", s$.rep_b, s$.rep_se, s$rep_p)
    for (co in c("BioBank Japan", "FinnGen", "UK Biobank")) {
        x <- e[cohort == co]
        if (nrow(x))
            add(sprintf("%s: %s", co, x$exposure), co, x$b, x$se, x$p)
        else add(sprintf("%s: not available", co), "none", NA, NA, NA)
    }
    y <- y + 1
    rows[[length(rows) + 1]] <- data.table(concept = cn, y = y, lab = cn, kind = "header", OR = NA, lo = NA,
        hi = NA, p = NA)
    y <- y + 0.6
}
FD <- rbindlist(rows, fill = TRUE)
FD[, txt := fifelse(is.finite(OR), orci(OR, lo, hi), "")][, ptxt := fifelse(is.finite(p), peq(p),
    "")]
FD[kind == "header", txt := S$evidence[match(concept, S$concept)]]

COLS <- c(`UK Biobank` = "#1F4E79", FinnGen = "#2E8B57", `BioBank Japan` = "#C0392B", `Meta (replication)` = "#7F7F7F",
    `Meta (all)` = "#000000")
XMIN <- 0.33
XMAX <- 3
BRK <- c(0.33, 0.5, 0.67, 0.8, 1, 1.25, 1.5, 2, 3)
xr <- c(max(XMIN, min(FD$lo, na.rm = TRUE)), min(XMAX, max(FD$hi, na.rm = TRUE)))
xr <- c(min(xr[1], 0.8), max(xr[2], 1.25))
xr <- c(max(BRK[BRK <= xr[1] + 1e-09]), min(BRK[BRK >= xr[2] - 1e-09]))
cl <- function(v) pmin(pmax(v, xr[1]), xr[2])
FD[, `:=`(lo_c = cl(lo), hi_c = cl(hi), OR_c = cl(OR), cut_lo = lo < xr[1], cut_hi = hi > xr[2])]
pts <- FD[kind %in% c("UK Biobank", "FinnGen", "BioBank Japan") & is.finite(OR)]
dia <- FD[kind %in% c("Meta (replication)", "Meta (all)") & is.finite(OR)]
dpoly <- if (nrow(dia)) rbindlist(lapply(seq_len(nrow(dia)), function(i) data.table(id = i, kind = dia$kind[i],
    x = c(dia$lo_c[i], dia$OR_c[i], dia$hi_c[i], dia$OR_c[i]), yy = dia$y[i] + c(0, 0.3, 0, -0.3)))) else NULL
arr <- arrow(length = unit(0.06, "inches"), type = "closed")
brk <- BRK[BRK >= xr[1] - 1e-09 & BRK <= xr[2] + 1e-09]

base <- 8
pf <- ggplot() + geom_vline(xintercept = 1, linewidth = 0.3, linetype = 2, colour = "grey40") + geom_segment(data = pts,
    aes(x = lo_c, xend = hi_c, y = y, yend = y, colour = kind), linewidth = 0.5, show.legend = FALSE) +
    {
        if (any(pts$cut_hi))
            geom_segment(data = pts[cut_hi == TRUE], aes(x = OR_c, xend = hi_c, y = y, yend = y, colour = kind),
                linewidth = 0.5, arrow = arr, show.legend = FALSE)
    } + {
    if (any(pts$cut_lo))
        geom_segment(data = pts[cut_lo == TRUE], aes(x = OR_c, xend = lo_c, y = y, yend = y, colour = kind),
            linewidth = 0.5, arrow = arr, show.legend = FALSE)
} + geom_point(data = pts, aes(x = OR_c, y = y, colour = kind), shape = 15, size = 1.8) + {
    if (!is.null(dpoly))
        geom_polygon(data = dpoly, aes(x = x, y = yy, group = id, fill = kind), colour = NA)
} + scale_colour_manual(values = COLS, breaks = c("UK Biobank", "FinnGen", "BioBank Japan"), name = NULL) +
    scale_fill_manual(values = COLS, breaks = c("Meta (replication)", "Meta (all)"), labels = c("FinnGen + BBJ (replication)",
        "All cohorts (random effects)"), name = NULL) + scale_x_log10(limits = xr, breaks = brk, labels = function(x) format(x,
    drop0trailing = TRUE)) + scale_y_continuous(limits = c(0.4, max(FD$y) + 1.4), expand = c(0, 0)) +
    labs(x = "Odds ratio (log scale)", y = NULL) + theme_classic(base_size = base) + theme(axis.text.y = element_blank(),
    axis.ticks.y = element_blank(), axis.line.y = element_blank(), axis.text.x = element_text(colour = "black",
        size = base - 1), legend.position = "bottom", legend.text = element_text(size = base - 1), legend.key.size = unit(0.3,
        "cm"), plot.margin = margin(4, 4, 4, 2)) + guides(colour = guide_legend(order = 1, override.aes = list(size = 2)),
    fill = guide_legend(order = 2))

lab_panel <- ggplot(FD) + geom_text(aes(x = 0, y = y, label = lab, fontface = ifelse(kind == "header",
    "bold", ifelse(grepl("^Meta", kind), "italic", "plain"))), hjust = 0, size = (base - 1)/.pt) + scale_x_continuous(limits = c(0,
    1), expand = c(0, 0)) + scale_y_continuous(limits = c(0.4, max(FD$y) + 1.4), expand = c(0, 0)) +
    theme_void() + theme(plot.margin = margin(4, 2, 4, 10))
txt_panel <- ggplot() + geom_text(data = FD[kind != "header"], aes(x = 0, y = y, label = txt), hjust = 0,
    size = (base - 1)/.pt) + geom_text(data = FD[kind != "header"], aes(x = 0.72, y = y, label = ptxt),
    hjust = 0, size = (base - 1)/.pt) + geom_text(data = FD[kind == "header"], aes(x = 0, y = y, label = txt),
    hjust = 0, fontface = "italic", colour = "grey30", size = (base - 1)/.pt) + annotate("text", x = c(0,
    0.72), y = max(FD$y) + 1, label = c("OR (95% CI)", "P"), hjust = 0, fontface = "bold", size = (base -
    1)/.pt) + scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = c(0.4,
    max(FD$y) + 1.4), expand = c(0, 0)) + theme_void() + theme(plot.margin = margin(4, 4, 4, 2))
fig <- lab_panel + pf + txt_panel + plot_layout(widths = c(1.05, 1, 0.85))
H <- max(4, 0.17 * max(FD$y) + 1)
save_fig(fig, "Fig6_three_cohort_forest", 9.5, H)
msg("Figure: ", file.path(OUT, "Fig6_three_cohort_forest.pdf"), " (", round(H, 1), " in tall)")

writeLines(c("Figure 6. Genetic liability to drug use and adverse drug reactions across three biobanks.",
    "Two-sample MR estimates (IVW after outlier handling) in UK Biobank (European; discovery), FinnGen R12 (Finnish) and BioBank Japan (East Asian).",
    "Exposure and outcome GWAS come from the same cohort in every analysis. UK Biobank estimates were converted from the linear to the log-odds scale",
    "using case fractions; where several UK Biobank drugs map to one drug group, the discovery estimate (smallest P) is shown. Squares, cohort estimates with 95% CI;",
    "grey diamond, fixed-effect meta-analysis of the replication cohorts (FinnGen + BBJ); black diamond, random-effects meta-analysis of all cohorts",
    "(includes the discovery cohort and is therefore subject to winner's curse); arrows mark CIs beyond the plotted range. Drug exposures differ between cohorts (individual drugs in UK Biobank,",
    "drug classes in FinnGen and BBJ), so estimates are compared for direction and consistency rather than magnitude. Evidence grade in brackets."),
    file.path(OUT, "Fig6_legend.txt"))

wb <- createWorkbook()
hdr <- createStyle(textDecoration = "bold", fgFill = "#DDEBF7", border = "bottom")
put <- function(name, d) {
    d <- as.data.frame(d)
    for (c in names(d)) if (is.numeric(d[[c]]))
        d[[c]] <- signif(d[[c]], 4)
    addWorksheet(wb, name)
    writeData(wb, name, d, headerStyle = hdr, withFilter = ncol(d) > 1)
    freezePane(wb, name, firstRow = TRUE)
    setColWidths(wb, name, seq_len(ncol(d)), "auto")
}
put("README", data.table(Item = c("What", "Scale", "UK Biobank choice", "Replication meta", "All-cohort meta",
    "Evidence grade", "Caveat"), Detail = c("Drug -> ADR MR estimates matched across UK Biobank, FinnGen R12 and BioBank Japan (same-cohort exposure and outcome in each).",
    "Log-odds; UK Biobank linear-scale estimates converted with case fractions (Lloyd-Jones 2018).",
    "Discovery estimate: the UK Biobank drug with the smallest P among those mapped to the concept (selected, so subject to winner's curse); all are in sheet UKB_all_drugs.",
    "FinnGen + BBJ, fixed-effect IVW; independent of discovery, so free of winner's curse.", "UKB + FinnGen + BBJ, fixed and DerSimonian-Laird random effects, Cochran's Q and I2.",
    "Replication cohorts vs UK Biobank direction: replicated (P<0.05, same direction, no heterogeneity), directionally consistent, or not replicated.",
    "Drug definitions differ between cohorts; replication does not remove confounding by indication (see notes and UKB MVMR).")))
put("Summary", S[, !grepl("^\\.", names(S)), with = FALSE])
put("Cohort_estimates", E[, `:=`(OR = exp(b), lci = exp(b - 1.96 * se), uci = exp(b + 1.96 * se))][])
if (nrow(UALL)) put("UKB_all_drugs", UALL[, `:=`(OR = exp(b), lci = exp(b - 1.96 * se), uci = exp(b +
    1.96 * se))][])
XL <- file.path(OUT, "ThreeCohort_results.xlsx")
saveWorkbook(wb, XL, overwrite = TRUE)
fwrite(S[, !grepl("^\\.", names(S)), with = FALSE], file.path(OUT, "ThreeCohort_summary.csv"))
msg("==== THREE-COHORT DONE ====  ", XL)
