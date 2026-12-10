suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
    library(patchwork)
})
for (p in c("openxlsx", "ggrepel")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
HAS_RAGG <- requireNamespace("ragg", quietly = TRUE)
if (!HAS_RAGG) {
    try(install.packages("ragg"), silent = TRUE)
    HAS_RAGG <- requireNamespace("ragg", quietly = TRUE)
}

OUT <- "Manuscript_figures"
dir.create(OUT, showWarnings = FALSE)
msg <- function(...) message(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ...)
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
fp <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, gsub("e-0?", "×10^-", formatC(p, format = "e",
    digits = 1)), formatC(p, format = "f", digits = 3)))
fp_plain <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, formatC(p, format = "e", digits = 1),
    formatC(p, format = "f", digits = 3)))
f2 <- function(x) formatC(x, format = "f", digits = 2)
orci <- function(o, l, u) sprintf("%s (%s–%s)", f2(o), f2(l), f2(u))
read_x <- function(f, sheet) as.data.table(openxlsx::read.xlsx(f, sheet = sheet, sep.names = " ", check.names = FALSE))

IS_MAC <- Sys.info()[["sysname"]] == "Darwin"
FONT <- if (IS_MAC) "Helvetica" else "sans"
BASE <- 7
LW <- 0.3
W_FULL <- 183
COL <- c(UKB = "#0072B2", FG = "#009E73", BBJ = "#D55E00", META_REP = "#6E6E6E", META_ALL = "#111111",
    ORANGE = "#E69F00", GREY = "#9A9A9A")
DIV_LO <- "#2166AC"
DIV_MID <- "#F7F7F7"
DIV_HI <- "#B2182B"

theme_nat <- function(base = BASE) theme_classic(base_size = base, base_family = FONT) + theme(text = element_text(colour = "black"),
    axis.line = element_line(linewidth = LW, colour = "black"), axis.ticks = element_line(linewidth = LW,
        colour = "black"), axis.ticks.length = unit(1.1, "mm"), axis.text = element_text(size = base -
        0.5, colour = "black"), axis.title = element_text(size = base), legend.text = element_text(size = base -
        0.5), legend.title = element_text(size = base - 0.5), legend.key.size = unit(3, "mm"), legend.background = element_blank(),
    legend.key = element_blank(), strip.background = element_blank(), strip.text = element_text(size = base,
        face = "bold"), panel.grid = element_blank(), plot.title = element_blank(), plot.subtitle = element_blank(),
    plot.caption = element_blank(), plot.margin = margin(2, 3, 2, 2), plot.tag = element_text(size = base +
        1, face = "bold", family = FONT))
theme_blank_panel <- theme_void(base_size = BASE, base_family = FONT) + theme(plot.margin = margin(2,
    0, 2, 0))
TXT <- (BASE - 0.5)/.pt
add_tags <- function(p) (p + plot_annotation(tag_levels = "a")) & theme(plot.tag = element_text(size = BASE +
    1, face = "bold", family = FONT))

save_fig <- function(p, name, w_mm, h_mm) {
    f <- file.path(OUT, name)
    pdf_dev <- if (IS_MAC)
        function(filename, width, height, ...) grDevices::quartz(type = "pdf", file = filename, width = width,
            height = height, family = FONT)
    else if (isTRUE(capabilities("cairo")))
        grDevices::cairo_pdf
    else function(filename, width, height, ...) grDevices::pdf(filename, width, height, useDingbats = FALSE)
    ok <- TRUE
    tryCatch(ggsave(paste0(f, ".pdf"), p, width = w_mm, height = h_mm, units = "mm", device = pdf_dev,
        limitsize = FALSE), error = function(e) {
        ok <<- FALSE
        msg("   PDF failed: ", conditionMessage(e))
    })
    if (HAS_RAGG) {
        ggsave(paste0(f, ".png"), p, width = w_mm, height = h_mm, units = "mm", dpi = 600, device = ragg::agg_png,
            bg = "white", limitsize = FALSE)
        ggsave(paste0(f, ".tiff"), p, width = w_mm, height = h_mm, units = "mm", dpi = 600, device = ragg::agg_tiff,
            compression = "lzw", bg = "white", limitsize = FALSE)
    }
    else {
        ggsave(paste0(f, ".png"), p, width = w_mm, height = h_mm, units = "mm", dpi = 600, bg = "white",
            limitsize = FALSE)
        ggsave(paste0(f, ".tiff"), p, width = w_mm, height = h_mm, units = "mm", dpi = 600, compression = "lzw",
            bg = "white", limitsize = FALSE)
    }
    msg("   saved ", f, ".pdf / .png / .tiff  (", w_mm, " x ", round(h_mm), " mm)")
}
run_fig <- function(name, need, fun) {
    miss <- need[!file.exists(need)]
    if (length(miss)) {
        msg(name, ": SKIPPED - missing ", paste(miss, collapse = ", "))
        return(invisible(FALSE))
    }
    msg(name, " ...")
    tryCatch({
        fun()
        TRUE
    }, error = function(e) {
        msg(name, ": FAILED - ", conditionMessage(e))
        FALSE
    })
}

F2_IN <- "UKB_drug_ADR/UKB_drug_ADR_RESULTS_v2_logodds.xlsx"
ADR_ORDER <- c("Cholelithiasis (GCST90013889)", "Cholelithiasis (ukb-a-559)", "Noninfective gastroenteritis/colitis",
    "Agranulocytosis", "Bradycardia", "Supraventricular tachycardia", "Hypotension", "Allergy/anaphylaxis (GCST90013899)",
    "Allergy/anaphylaxis (GCST90013949)", "Psoriasis", "Dizziness (self-report)", "Dizziness (ICD-10 R42)",
    "Continuous tinnitus", "Insomnia", "Medication adverse effects (asthma)", "Medication adverse effects (asthma/COPD)")
ADR_NICE <- c("Cholelithiasis (GWAS 1)", "Cholelithiasis (GWAS 2)", "Gastroenteritis/colitis", "Agranulocytosis",
    "Bradycardia", "Supraventricular tachycardia", "Hypotension", "Allergy/anaphylaxis (GWAS 1)", "Allergy/anaphylaxis (GWAS 2)",
    "Psoriasis", "Dizziness (self-report)", "Dizziness (ICD-10 R42)", "Tinnitus", "Insomnia", "Medication adverse effect (asthma)",
    "Medication adverse effect (asthma/COPD)")
CAT_ORDER <- c("Hepatobiliary", "Gastrointestinal", "Haematological", "Cardiovascular", "Immune/skin",
    "Neurological", "General ADR")
CAT_SHORT <- c(Hepatobiliary = "Hepato-\nbiliary", Gastrointestinal = "GI", Haematological = "Haem.",
    Cardiovascular = "Cardio-\nvascular", `Immune/skin` = "Immune/\nskin", Neurological = "Neuro-\nlogical",
    `General ADR` = "General")
CLASS_ORDER <- c("Thyroid", "Respiratory", "Glucose-lowering", "Lipid-lowering", "Antithrombotic", "Antihypertensive",
    "Other")

fig2 <- function() {
    U <- read_x(F2_IN, "Final_Summary_logodds")
    setnames(U, c("Drug", "Drug class", "ADR", "ADR category", "log OR", "SE", "P", "FDR q", "Final SNPs",
        "Flags"), c("drug", "class", "adr", "cat", "b", "se", "p", "q", "nsnp", "flags"), skip_absent = TRUE)
    U[, adr_n := ADR_NICE[match(adr, ADR_ORDER)]][is.na(adr_n), adr_n := adr]
    U[, adr_n := factor(adr_n, unique(c(ADR_NICE, adr_n)))]
    U[, class := factor(class, CLASS_ORDER)][, cat := factor(cat, CAT_ORDER)][, cat_s := factor(CAT_SHORT[as.character(cat)],
        CAT_SHORT[CAT_ORDER])]
    dl <- unique(U[order(class, drug), drug])
    U[, drug := factor(drug, rev(dl))]

    LIM <- ceiling(10 * max(0.5, quantile(abs(U$b), 0.95, na.rm = TRUE)))/10
    U[, bf := pmax(pmin(b, LIM), -LIM)][, lp := pmin(-log10(p), 8)]
    U[, sig := factor(fifelse(q < 0.05, "FDR q < 0.05", fifelse(p < 0.05, "P < 0.05", "P ≥ 0.05")),
        c("FDR q < 0.05", "P < 0.05", "P ≥ 0.05"))]
    pa <- ggplot(U, aes(adr_n, drug)) + geom_point(aes(size = lp, fill = bf, colour = sig, stroke = as.numeric(sig ==
        "FDR q < 0.05") * 0.45 + 0.2), shape = 21) + facet_grid(class ~ cat_s, scales = "free", space = "free",
        switch = "y") + scale_fill_gradient2(low = DIV_LO, mid = DIV_MID, high = DIV_HI, midpoint = 0,
        limits = c(-LIM, LIM), breaks = c(-LIM, 0, LIM), labels = c(paste0("≤", -LIM), "0", paste0("≥",
            LIM)), name = "log OR") + scale_size_continuous(range = c(0.5, 3.6), limits = c(0, 8), breaks = c(1.3,
        3, 5, 8), labels = c("1.3", "3", "5", "≥8"), name = expression(-log[10] * italic(P))) + scale_colour_manual(values = c(`FDR q < 0.05` = "black",
        `P < 0.05` = "grey45", `P ≥ 0.05` = "grey80"), name = NULL, drop = FALSE) + guides(fill = guide_colourbar(order = 1,
        barheight = unit(18, "mm"), barwidth = unit(2.2, "mm"), ticks.colour = "black", frame.colour = "black",
        frame.linewidth = 0.2), size = guide_legend(order = 2, override.aes = list(fill = "grey70", colour = "grey40")),
        colour = guide_legend(order = 3, override.aes = list(size = 2.4, fill = "white", stroke = 0.6))) +
        labs(x = NULL, y = NULL) + theme_nat() + theme(axis.text.x = element_text(angle = 45, hjust = 1,
        vjust = 1), axis.line = element_blank(), axis.ticks = element_blank(), panel.border = element_rect(fill = NA,
        colour = "grey80", linewidth = 0.25), panel.grid.major = element_line(colour = "grey93", linewidth = 0.2),
        panel.spacing = unit(0.8, "mm"), strip.placement = "outside", strip.text.y.left = element_text(angle = 0,
            hjust = 1, face = "bold"), strip.text.x = element_text(vjust = 0), strip.clip = "off", legend.position = "right",
        legend.spacing.y = unit(1.5, "mm"))

    D <- U[q < 0.05][order(cat, adr_n, p)]
    rows <- list()
    y <- 0
    for (cg in levels(droplevels(D$cat))) {
        y <- y + 1
        rows[[length(rows) + 1]] <- data.table(y = y, type = "head", txt = cg)
        for (i in which(D$cat == cg)) {
            y <- y + 1
            rows[[length(rows) + 1]] <- cbind(data.table(y = y, type = "row", txt = ""), D[i])
        }
    }
    L <- rbindlist(rows, fill = TRUE)
    n <- max(L$y)
    L[, yy := n - y + 1]
    R <- L[type == "row"][, `:=`(OR = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se))]
    R[, robust := factor(fifelse(is.na(flags) | flags %in% c("", "none"), "All sensitivity checks passed",
        "≥1 sensitivity flag"), c("All sensitivity checks passed", "≥1 sensitivity flag"))]
    xr <- range(c(R$lo, R$hi, 1), na.rm = TRUE)
    xl <- c(max(xr[1], 0.1), min(xr[2], 10))
    xl <- exp(log(xl) + c(-0.06, 0.06) * diff(log(xl)))
    R[, `:=`(loc = pmax(lo, xl[1]), hic = pmin(hi, xl[2]))]
    yl <- c(0.4, n + 1.6)
    hy <- n + 1.05
    left <- ggplot() + theme_blank_panel + coord_cartesian(xlim = c(0, 1), ylim = yl, expand = FALSE,
        clip = "off") + geom_text(data = L[type == "head"], aes(0, yy, label = txt), hjust = 0, fontface = "bold",
        size = TXT, family = FONT) + geom_text(data = R, aes(0.03, yy, label = drug), hjust = 0, size = TXT,
        family = FONT) + geom_text(data = R, aes(0.4, yy, label = adr_n), hjust = 0, size = TXT, family = FONT) +
        geom_text(data = R, aes(0.99, yy, label = nsnp), hjust = 1, size = TXT, family = FONT) + annotate("text",
        x = c(0.03, 0.4, 0.99), y = hy, label = c("Drug", "Adverse drug reaction", "SNPs"), hjust = c(0,
            0, 1), fontface = "bold", size = TXT, family = FONT)
    mid <- ggplot(R, aes(y = yy)) + geom_vline(xintercept = 1, linetype = "22", linewidth = LW, colour = "grey45") +
        geom_segment(aes(x = loc, xend = hic, yend = yy), linewidth = 0.4, colour = COL[["UKB"]]) + geom_point(aes(x = OR,
        shape = robust), size = 1.7, fill = COL[["UKB"]], colour = COL[["UKB"]], stroke = 0.5) + scale_shape_manual(values = c(22,
        0), name = NULL, drop = FALSE) + scale_x_log10(breaks = c(0.1, 0.25, 0.5, 1, 2, 4, 10), labels = c("0.1",
        "0.25", "0.5", "1", "2", "4", "10")) + coord_cartesian(xlim = xl, ylim = yl, expand = FALSE,
        clip = "off") + labs(x = "OR (95% CI)", y = NULL) + theme_nat() + theme(axis.line.y = element_blank(),
        axis.ticks.y = element_blank(), axis.text.y = element_blank(), legend.position = "bottom", legend.direction = "vertical",
        legend.margin = margin(0, 0, 0, 0))
    right <- ggplot() + theme_blank_panel + coord_cartesian(xlim = c(0, 1), ylim = yl, expand = FALSE,
        clip = "off") + geom_text(data = R, aes(0.04, yy, label = orci(OR, lo, hi)), hjust = 0, size = TXT,
        family = FONT) + geom_text(data = R, aes(0.78, yy, label = fp_plain(p)), hjust = 1, size = TXT,
        family = FONT) + geom_text(data = R, aes(0.995, yy, label = fp_plain(q)), hjust = 1, size = TXT,
        family = FONT) + annotate("text", x = c(0.04, 0.78, 0.995), y = hy, label = c("OR (95% CI)",
        "P", "FDR q"), hjust = c(0, 1, 1), fontface = "bold", size = TXT, family = FONT)
    pb <- left + mid + right + plot_layout(widths = c(3.6, 1.6, 2))
    ha <- 118
    hb <- 14 + 3.4 * (n + 2)
    fig <- add_tags(wrap_elements(full = pa)/wrap_elements(full = pb) + plot_layout(heights = c(ha, hb)))
    save_fig(fig, "Figure2", W_FULL, ha + hb)
}

F3_IN <- "ThreeCohort/ThreeCohort_results.xlsx"
EVID_ORDER <- c("Replicated across ancestries", "Replicated in one cohort", "Replicated, heterogeneous",
    "Directionally consistent, not significant", "Signal in replication cohort(s) only (UKB null)", "Not replicated (opposite direction)",
    "No consistent signal", "Not testable outside UK Biobank", "No UK Biobank estimate")
EVID_NICE <- c("Replicated in both replication biobanks", "Replicated in one biobank", "Replicated, heterogeneous",
    "Same direction, not significant", "Signal outside UK Biobank only", "Not replicated (opposite direction)",
    "Not replicated", "Not testable outside UK Biobank", "No UK Biobank estimate")
fig3 <- function() {
    S <- read_x(F3_IN, "Summary")
    E <- read_x(F3_IN, "Cohort_estimates")
    S <- S[order(match(evidence, EVID_ORDER))]
    S[, concept := gsub("\\s*(→|->)\\s*", " – ", concept)]
    E[, concept := gsub("\\s*(→|->)\\s*", " – ", concept)]
    rows <- list()
    y <- 0
    for (cn in rev(S$concept)) {
        s <- S[concept == cn]
        e <- E[concept == cn]
        add <- function(lab, kind, OR, lo, hi, p) {
            y <<- y + 1
            rows[[length(rows) + 1]] <<- data.table(concept = cn, y = y, lab = lab, kind = kind, OR = OR,
                lo = lo, hi = hi, p = p)
        }
        if (isTRUE(s$all_k > 1))
            add("All cohorts (random effects)", "Meta (all)", s$all_OR_RE, s$all_lci_RE, s$all_uci_RE,
                s$all_p_RE)
        if (isTRUE(s$rep_k > 1))
            add("FinnGen + BioBank Japan", "Meta (replication)", s$rep_OR, s$rep_lci, s$rep_uci, s$rep_p)
        for (co in c("BioBank Japan", "FinnGen", "UK Biobank")) {
            x <- e[cohort == co]
            if (nrow(x))
                add(sprintf("%s: %s", co, x$exposure[1]), co, x$OR[1], x$lci[1], x$uci[1], x$p[1])
            else add(sprintf("%s: not available", co), "none", NA, NA, NA, NA)
        }
        y <- y + 1
        rows[[length(rows) + 1]] <- data.table(concept = cn, y = y, lab = cn, kind = "header", ev = EVID_NICE[match(s$evidence,
            EVID_ORDER)] %||% s$evidence)
        y <- y + 0.55
    }
    FD <- rbindlist(rows, fill = TRUE)
    XB <- c(0.33, 0.5, 0.67, 1, 1.5, 2, 3)
    xr <- c(0.33, 3)
    cl <- function(v) pmin(pmax(v, xr[1]), xr[2])
    FD[, `:=`(loc = cl(lo), hic = cl(hi), ORc = cl(OR), cut_lo = lo < xr[1], cut_hi = hi > xr[2])]
    pts <- FD[kind %in% c("UK Biobank", "FinnGen", "BioBank Japan") & is.finite(OR)]
    dia <- FD[grepl("^Meta", kind) & is.finite(OR)]
    dpoly <- if (nrow(dia))
        rbindlist(lapply(seq_len(nrow(dia)), function(i) data.table(id = i, kind = dia$kind[i], x = c(dia$loc[i],
            dia$ORc[i], dia$hic[i], dia$ORc[i]), yy = dia$y[i] + c(0, 0.32, 0, -0.32))))
    else data.table(id = integer(), kind = character(), x = numeric(), yy = numeric())
    CC <- c(`UK Biobank` = COL[["UKB"]], FinnGen = COL[["FG"]], `BioBank Japan` = COL[["BBJ"]], `Meta (replication)` = COL[["META_REP"]],
        `Meta (all)` = COL[["META_ALL"]])
    arr <- arrow(length = unit(1.1, "mm"), type = "closed")
    yl <- c(0.4, max(FD$y) + 1.3)
    pf <- ggplot() + geom_vline(xintercept = 1, linetype = "22", linewidth = LW, colour = "grey45") +
        geom_segment(data = pts, aes(x = loc, xend = hic, y = y, yend = y, colour = kind), linewidth = 0.45,
            show.legend = FALSE) + geom_segment(data = pts[cut_hi %in% TRUE], aes(x = ORc, xend = hic,
        y = y, yend = y, colour = kind), linewidth = 0.45, arrow = arr, show.legend = FALSE) + geom_segment(data = pts[cut_lo %in%
        TRUE], aes(x = ORc, xend = loc, y = y, yend = y, colour = kind), linewidth = 0.45, arrow = arr,
        show.legend = FALSE) + geom_point(data = pts, aes(x = ORc, y = y, colour = kind), shape = 15,
        size = 1.6) + geom_polygon(data = dpoly, aes(x = x, y = yy, group = id, fill = kind), colour = NA) +
        scale_colour_manual(values = CC, breaks = c("UK Biobank", "FinnGen", "BioBank Japan"), name = NULL) +
        scale_fill_manual(values = CC, breaks = c("Meta (replication)", "Meta (all)"), labels = c("Replication meta-analysis (fixed effect)",
            "All cohorts (random effects)"), name = NULL) + scale_x_log10(breaks = XB, labels = function(x) format(x,
        drop0trailing = TRUE)) + coord_cartesian(xlim = xr, ylim = yl, expand = FALSE, clip = "off") +
        labs(x = "OR (95% CI)", y = NULL) + theme_nat() + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.line.y = element_blank(), legend.position = "bottom", legend.box = "vertical", legend.margin = margin(0,
            0, 0, 0), legend.spacing.y = unit(0, "mm")) + guides(colour = guide_legend(order = 1, override.aes = list(size = 2)),
        fill = guide_legend(order = 2))
    labp <- ggplot(FD) + theme_blank_panel + coord_cartesian(xlim = c(0, 1), ylim = yl, expand = FALSE,
        clip = "off") + geom_text(aes(x = fifelse(kind == "header", 0, 0.04), y = y, label = lab, fontface = fifelse(kind ==
        "header", "bold", fifelse(grepl("^Meta", kind), "italic", "plain"))), hjust = 0, size = TXT,
        family = FONT)
    txtp <- ggplot() + theme_blank_panel + coord_cartesian(xlim = c(0, 1), ylim = yl, expand = FALSE,
        clip = "off") + geom_text(data = FD[kind != "header" & is.finite(OR)], aes(0.03, y, label = orci(OR,
        lo, hi)), hjust = 0, size = TXT, family = FONT) + geom_text(data = FD[kind != "header" & is.finite(OR)],
        aes(0.98, y, label = fp_plain(p)), hjust = 1, size = TXT, family = FONT) + geom_text(data = FD[kind ==
        "header"], aes(0.03, y, label = ev), hjust = 0, fontface = "italic", colour = "grey35", size = TXT,
        family = FONT) + annotate("text", x = c(0.03, 0.98), y = max(FD$y) + 0.95, label = c("OR (95% CI)",
        "P"), hjust = c(0, 1), fontface = "bold", size = TXT, family = FONT)
    fig <- labp + pf + txtp + plot_layout(widths = c(1.25, 1, 0.95))
    save_fig(fig, "Figure3", W_FULL, 16 + 3.3 * max(FD$y))
}

F4_IN <- "DrugTarget_expanded/DrugTarget_all_tests.csv"
fmt_or <- function(x) ifelse(is.na(x), "", ifelse(x >= 100, ">100", ifelse(x < 0.01, "<0.01", formatC(x,
    format = "f", digits = 2))))
orci2 <- function(o, l, u) sprintf("%s (%s–%s)", fmt_or(o), fmt_or(l), fmt_or(u))
OUT_NICE <- function(x) {
    x <- sub("Cholelithiasis \\(GCST90013889\\)", "Cholelithiasis (GWAS 1)", x)
    x <- sub("Cholelithiasis \\(ukb-a-559\\)", "Cholelithiasis (GWAS 2)", x)
    x <- sub("Allergy/anaphylaxis \\(GCST90013899\\)", "Allergy/anaphylaxis (GWAS 1)", x)
    x <- sub("Allergy/anaphylaxis \\(GCST90013949\\)", "Allergy/anaphylaxis (GWAS 2)", x)
    gsub("\\s*\\(ebi-a-[^)]*\\)|\\s*\\(ukb-[^)]*\\)", "", x)
}
fig4 <- function() {
    R <- fread(F4_IN)
    for (cc in c("control", "primary", "target_valid")) if (cc %in% names(R))
        R[, (cc) := as.logical(get(cc))]
    D <- R[tier %in% c("Primary", "Positive control")]
    D[, tg := fifelse(gene == "GW_LDL", "LDL-C", gene)]
    D[, drug_c := gsub("\\s*\\(([^()]*)\\)", ", \\1", drug)][, drug_c := sub(paste0("^", gene,
        "(,\\s*|$)"), "", drug_c), by = gene]
    D[, drug_c := gsub(",\\s*(comparator|exploratory)", "", drug_c)]
    D[drug_c %in% c("", "comparator", "exploratory"), drug_c := "Comparator target"]
    D[gene == "GW_LDL", drug_c := "Genome-wide instruments"]
    D[, out_c := fifelse(control, paste0(OUT_NICE(outcome), " (control)"), OUT_NICE(outcome))]
    setorder(D, class, gene, -control, outcome)
    rows <- list()
    y <- 0
    for (cg in unique(D$class)) {
        y <- y + 1
        rows[[length(rows) + 1]] <- data.table(y = y, type = "head", txt = cg)
        for (i in which(D$class == cg)) {
            y <- y + 1
            rows[[length(rows) + 1]] <- cbind(data.table(y = y, type = "row", txt = ""), D[i])
        }
    }
    L <- rbindlist(rows, fill = TRUE)
    n <- max(L$y)
    L[, yy := n - y + 1]
    Rr <- L[type == "row"]
    XL <- c(0.1, 10)
    Rr[, `:=`(loc = pmax(lci, XL[1]), hic = pmin(uci, XL[2]), ORc = pmin(pmax(OR, XL[1]), XL[2]))]
    KIND <- c("ADR, P < 0.05, valid target", "ADR, P < 0.05, positive control failed", "ADR, P ≥ 0.05",
        "Positive control")
    Rr[, kind := factor(fifelse(control, KIND[4], fifelse(p < 0.05 & target_valid, KIND[1], fifelse(p <
        0.05, KIND[2], KIND[3]))), KIND)]
    arr <- arrow(length = unit(1.1, "mm"), type = "closed")
    yl <- c(0.4, n + 1.6)
    hy <- n + 1.05
    left <- ggplot() + theme_blank_panel + coord_cartesian(xlim = c(0, 1), ylim = yl, expand = FALSE,
        clip = "off") + geom_text(data = L[type == "head"], aes(0, yy, label = txt), hjust = 0, fontface = "bold",
        size = TXT, family = FONT) + geom_text(data = Rr, aes(0.03, yy, label = tg), hjust = 0, size = TXT,
        family = FONT, fontface = "italic") + geom_text(data = Rr, aes(0.16, yy, label = drug_c), hjust = 0,
        size = TXT, family = FONT) + geom_text(data = Rr, aes(0.5, yy, label = out_c), hjust = 0, size = TXT,
        family = FONT) + annotate("text", x = c(0.03, 0.16, 0.5), y = hy, label = c("Target", "Drug",
        "Outcome"), hjust = 0, fontface = "bold", size = TXT, family = FONT)
    mid <- ggplot(Rr, aes(y = yy)) + geom_vline(xintercept = 1, linetype = "22", linewidth = LW, colour = "grey45") +
        geom_segment(aes(x = loc, xend = hic, yend = yy), linewidth = 0.4, colour = "grey25") + geom_segment(data = Rr[uci >
        XL[2]], aes(x = pmax(ORc, XL[2]/1.6), xend = XL[2], yend = yy), linewidth = 0.4, colour = "grey25",
        arrow = arr) + geom_segment(data = Rr[lci < XL[1]], aes(x = pmin(ORc, XL[1] * 1.6), xend = XL[1],
        yend = yy), linewidth = 0.4, colour = "grey25", arrow = arr) + geom_point(aes(x = ORc, shape = kind,
        fill = kind), size = 1.7, colour = "grey10", stroke = 0.4) + scale_shape_manual(values = setNames(c(22,
        22, 22, 21), KIND), drop = FALSE, name = NULL) + scale_fill_manual(values = setNames(c(COL[["UKB"]],
        COL[["ORANGE"]], "white", COL[["GREY"]]), KIND), drop = FALSE, name = NULL) + scale_x_log10(breaks = c(0.1,
        0.25, 0.5, 1, 2, 4, 10), labels = c("0.1", "0.25", "0.5", "1", "2", "4", "10")) + coord_cartesian(xlim = XL,
        ylim = yl, expand = FALSE, clip = "off") + labs(x = "OR (95% CI) per 1-SD drug-like change in the biomarker",
        y = NULL) + theme_nat() + theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.y = element_blank(), legend.position = "bottom", legend.margin = margin(0, 0, 0, 0)) +
        guides(shape = guide_legend(nrow = 2), fill = guide_legend(nrow = 2))
    right <- ggplot() + theme_blank_panel + coord_cartesian(xlim = c(0, 1), ylim = yl, expand = FALSE,
        clip = "off") + geom_text(data = Rr, aes(0.05, yy, label = orci2(OR, lci, uci)), hjust = 0, size = TXT,
        family = FONT) + geom_text(data = Rr, aes(0.99, yy, label = fp_plain(p)), hjust = 1, size = TXT,
        family = FONT) + annotate("text", x = c(0.05, 0.99), y = hy, label = c("OR (95% CI)", "P"), hjust = c(0,
        1), fontface = "bold", size = TXT, family = FONT)
    fig <- left + mid + right + plot_layout(widths = c(4.3, 1.9, 1.75))
    save_fig(fig, "Figure4", W_FULL, 24 + 3.3 * (n + 2))
}

F5_BBJ <- "DrugTarget_expanded/DrugTarget_BBJ.csv"
F5_PROT <- "Final_MVMR/R6_protein_pQTL_MR.xlsx"
F5_LIFE <- "Final_MVMR/Final_MVMR_results.xlsx"
F5_POLL <- "Final_MVMR/R10_UKB_extension.xlsx"
GALL1 <- "ebi-a-GCST90013889"
is_gall <- function(x) grepl("chole|gall", x, ignore.case = TRUE)
se_from_p <- function(b, p) {
    z <- qnorm(1 - p/2)
    ifelse(is.finite(z) & z > 0.05, abs(b)/z, NA_real_)
}

tbl_forest <- function(D, xlim, breaks, xlab, extra = NULL) {
    grps <- levels(droplevels(factor(D$grp, levels = unique(D$grp))))
    rows <- rbindlist(lapply(seq_along(grps), function(i) {
        x <- D[grp == grps[i]]
        rbind(data.table(lab = grps[i], head = TRUE, gi = i), x[, .(lab, head = FALSE, gi = i, OR, lci,
            uci, filled, etxt)], fill = TRUE)
    }), fill = TRUE)
    n <- nrow(rows)
    rows[, y := n - seq_len(n) + 1]
    top <- n + 1.3
    YL <- c(0.4, top + 0.6)
    band <- rows[, .(ymin = min(y) - 0.5, ymax = max(y) + 0.5), by = gi][gi%%2 == 0]
    R <- rows[head == FALSE]
    R[, `:=`(loc = pmax(lci, xlim[1]), hic = pmin(uci, xlim[2]), shp = factor(filled, c(TRUE, FALSE)),
        txt = orci(OR, lci, uci))]
    ybase <- scale_y_continuous(limits = YL, expand = c(0, 0))
    bands <- function(x0 = -Inf, x1 = Inf) if (nrow(band))
        geom_rect(data = band, aes(xmin = x0, xmax = x1, ymin = ymin, ymax = ymax), fill = "grey94",
            colour = NA, inherit.aes = FALSE)
    left <- ggplot(rows) + bands() + geom_text(aes(x = ifelse(head, 0.02, 0.09), y = y, label = lab,
        fontface = ifelse(head, "bold", "plain")), hjust = 0, size = TXT, family = FONT) + scale_x_continuous(limits = c(0,
        1), expand = c(0, 0)) + ybase + coord_cartesian(clip = "off") + theme_blank_panel
    mid <- ggplot(R) + bands(1e-04, 10000) + geom_vline(xintercept = 1, linetype = "22", linewidth = LW,
        colour = "grey45") + geom_linerange(aes(y = y, xmin = loc, xmax = hic), linewidth = 0.45, colour = COL[["UKB"]]) +
        geom_point(aes(OR, y, shape = shp), size = 1.6, colour = COL[["UKB"]], fill = "white", stroke = 0.5) +
        scale_shape_manual(values = c(`TRUE` = 15, `FALSE` = 22), guide = "none", drop = FALSE) + scale_x_log10(breaks = breaks,
        labels = format(breaks, drop0trailing = TRUE, trim = TRUE)) + ybase + coord_cartesian(xlim = xlim) +
        labs(x = xlab, y = NULL) + theme_nat() + theme(axis.line.y = element_blank(), axis.text.y = element_blank(),
        axis.ticks.y = element_blank())
    right <- ggplot(R) + bands() + geom_text(aes(x = 0.03, y = y, label = txt), hjust = 0, size = TXT,
        family = FONT) + annotate("text", x = 0.03, y = top, label = "OR (95% CI)", hjust = 0, fontface = "bold",
        size = TXT, family = FONT) + scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + ybase +
        theme_blank_panel
    if (!is.null(extra))
        right <- right + geom_text(aes(x = 0.86, y = y, label = etxt), hjust = 0.5, size = TXT, family = FONT,
            colour = "grey25") + annotate("text", x = 0.86, y = top, label = extra, hjust = 0.5, fontface = "bold",
            size = TXT, family = FONT)
    left + mid + right + plot_layout(widths = if (is.null(extra))
        c(1.6, 1.3, 0.95)
    else c(1.6, 1.3, 1.1))
}

fig5a <- function(R) {
    LDLG <- c("HMGCR", "NPC1L1", "PCSK9", "LDLR", "APOB", "CETP", "GW_LDL")
    D <- R[gene %in% LDLG & (control | outcome_id == GALL1), .(cohort, gene, control, OR, lci, uci, p)]
    if (file.exists(F5_BBJ)) {
        B <- fread(F5_BBJ)
        B[, control := as.logical(control)]
        D <- rbind(D, B[, .(cohort, gene, control, OR, lci, uci, p)], fill = TRUE)
    }
    D[, panel := factor(fifelse(control, "Coronary heart disease (positive control)", "Cholelithiasis"),
        c("Cholelithiasis", "Coronary heart disease (positive control)"))]
    D[, glab := factor(fifelse(gene == "GW_LDL", "Genome-wide LDL-C", gene), rev(c("HMGCR", "NPC1L1",
        "PCSK9", "LDLR", "APOB", "CETP", "Genome-wide LDL-C")))]
    D[, cohort := factor(cohort, c("UK Biobank", "BioBank Japan"))]
    D[, `:=`(loc = pmax(lci, 0.2), hic = pmin(uci, 5))][, sig := factor(fifelse(p < 0.05, "P < 0.05",
        "P ≥ 0.05"), c("P < 0.05", "P ≥ 0.05"))]
    pd <- position_dodge(width = 0.6)
    ggplot(D, aes(OR, glab, colour = cohort, group = cohort)) + geom_vline(xintercept = 1, linetype = "22",
        linewidth = LW, colour = "grey45") + geom_linerange(aes(xmin = loc, xmax = hic), linewidth = 0.45,
        position = pd) + geom_point(aes(shape = sig), size = 1.8, fill = "white", stroke = 0.5, position = pd) +
        scale_shape_manual(values = c(`P < 0.05` = 15, `P ≥ 0.05` = 22), name = NULL, drop = FALSE) +
        scale_colour_manual(values = c(`UK Biobank` = COL[["UKB"]], `BioBank Japan` = COL[["BBJ"]]),
            name = NULL, drop = FALSE) + scale_x_log10(breaks = c(0.25, 0.5, 1, 2, 4), labels = c("0.25",
        "0.5", "1", "2", "4")) + coord_cartesian(xlim = c(0.2, 5)) + facet_grid(. ~ panel) + labs(x = "OR (95% CI) per 1-SD lower LDL cholesterol through the target",
        y = NULL) + theme_nat() + theme(legend.position = "bottom", panel.spacing = unit(5, "mm"), legend.margin = margin(0,
        0, 0, 0))
}

fig5b <- function(R) {
    G <- R[gene %in% c("HMGCR", "PCSK9", "LDLR", "GW_LDL") & !control & is_gall(outcome)]
    G <- G[, .SD[1], by = .(gene, outcome_id)]
    ids <- unique(G$outcome_id)
    gall2 <- setdiff(ids, GALL1)
    msg("   Fig 5b: cholelithiasis GWAS found: ", paste(ids, collapse = ", "))
    rows <- list()
    for (g in unique(G$gene)) {
        x1 <- G[gene == g & outcome_id == GALL1]
        if (nrow(x1)) {
            rows[[length(rows) + 1]] <- x1[, .(gene, est = "IVW, gallstone GWAS 1", OR, lci, uci, p)]
            se <- if (all(c("wm_OR", "wm_p") %in% names(x1)) && is.finite(x1$wm_OR))
                se_from_p(log(x1$wm_OR), x1$wm_p)
            else NA_real_
            if (is.finite(se)) {
                rows[[length(rows) + 1]] <- data.table(gene = g, est = "Weighted median, GWAS 1", OR = x1$wm_OR,
                  lci = exp(log(x1$wm_OR) - 1.96 * se), uci = exp(log(x1$wm_OR) + 1.96 * se), p = x1$wm_p)
            }
        }
        if (length(gall2)) {
            x2 <- G[gene == g & outcome_id == gall2[1]]
            if (nrow(x2))
                rows[[length(rows) + 1]] <- x2[, .(gene, est = "IVW, gallstone GWAS 2", OR, lci, uci,
                  p)]
        }
    }
    D <- rbindlist(rows, fill = TRUE)
    if (file.exists(F5_PROT)) {
        P <- read_x(F5_PROT, "Protein_MR")
        P[, control := as.logical(control)]
        P <- P[gene == "PCSK9" & !control & is_gall(outcome)][, .SD[1], by = outcome_id]
        if (nrow(P))
            D <- rbind(D, P[, .(gene = "PCSK9_protein", est = fifelse(outcome_id == GALL1, "IVW, gallstone GWAS 1",
                "IVW, gallstone GWAS 2"), OR, lci, uci, p)], fill = TRUE)
        else msg("   Fig 5b: no PCSK9 protein rows for cholelithiasis in ", F5_PROT)
    }
    D[, grp := factor(c(HMGCR = "HMGCR", PCSK9 = "PCSK9", LDLR = "LDLR", GW_LDL = "Genome-wide LDL-C",
        PCSK9_protein = "Circulating PCSK9 (pQTL)")[gene], c("HMGCR", "PCSK9", "LDLR", "Genome-wide LDL-C",
        "Circulating PCSK9 (pQTL)"))]
    D[, ord := match(est, c("IVW, gallstone GWAS 1", "Weighted median, GWAS 1", "IVW, gallstone GWAS 2"))]
    setorder(D, grp, ord)
    D[, `:=`(lab = est, filled = p < 0.05, etxt = NA_character_)]
    tbl_forest(D, xlim = c(0.25, 4), breaks = c(0.25, 0.5, 1, 2, 4), xlab = "OR (95% CI) for cholelithiasis per 1-SD lower LDL-C\n(circulating PCSK9: per 1-SD lower PCSK9)")
}

fig5c <- function() {
    if (!file.exists(F5_LIFE)) {
        msg("   Fig 5c: ", F5_LIFE, " missing")
        return(NULL)
    }
    L <- read_x(F5_LIFE, "Lifestyle_UKB")
    msg("   Fig 5c: Lifestyle_UKB drugs: ", paste(unique(L$drug), collapse = "; "), " | adjusted_for: ",
        paste(unique(L$adjusted_for), collapse = "; "))
    L <- L[grepl("simva|atorva", drug, ignore.case = TRUE) & is_gall(adr)]
    if (!nrow(L)) {
        msg("   Fig 5c: no simvastatin/atorvastatin cholelithiasis rows - panel skipped")
        return(NULL)
    }
    L[, dlab := fifelse(grepl("simva", drug, ignore.case = TRUE), "Simvastatin", "Atorvastatin")]
    U <- L[, .SD[1], by = dlab][, .(dlab, adj = "None (univariable)", OR = uv_OR, lci = uv_lci, uci = uv_uci,
        Fc = NA_real_)]
    A <- L[, .(dlab, adj = paste0("+ ", adjusted_for), OR = mv_OR, lci = mv_lci, uci = mv_uci, Fc = conditional_F_drug)]
    D <- rbind(U, A)
    if (file.exists(F5_POLL)) {
        Q <- tryCatch(read_x(F5_POLL, "Drug_pollutant_MVMR"), error = function(e) NULL)
        if (!is.null(Q)) {
            msg("   Fig 5c: pollutant models: ", paste(unique(Q$adjusted_for), collapse = "; "))
            Q <- Q[grepl("simva|atorva", drug, ignore.case = TRUE) & is_gall(outcome)]
            if (nrow(Q))
                D <- rbind(D, Q[, .(dlab = fifelse(grepl("simva", drug, ignore.case = TRUE), "Simvastatin",
                  "Atorvastatin"), adj = paste0("+ ", adjusted_for), OR = mv_OR, lci = mv_lci, uci = mv_uci,
                  Fc = conditional_F_drug)])
        }
    }
    D <- unique(D, by = c("dlab", "adj"))
    D[, adj := gsub("_", " ", adj)]
    lev <- unique(D$adj)
    lev <- c("None (univariable)", setdiff(lev, "None (univariable)"))
    D[, adj := factor(adj, rev(lev))][, dlab := factor(dlab, c("Simvastatin", "Atorvastatin"))]
    D[, `:=`(grp = dlab, lab = as.character(adj), filled = is.na(Fc) | Fc >= 10, etxt = fifelse(is.na(Fc),
        "", sprintf("%.0f", Fc)))]
    D[, ord := match(as.character(adj), lev)]
    setorder(D, grp, ord)
    tbl_forest(D, xlim = c(0.4, 1.6), breaks = c(0.5, 0.75, 1, 1.25), extra = "F", xlab = "OR (95% CI) for cholelithiasis per unit log-odds\nof genetic liability to statin use")
}

fig5 <- function() {
    R <- fread(F4_IN)
    R[, control := as.logical(control)]
    if (!"cohort" %in% names(R))
        R[, cohort := "UK Biobank"]
    pa <- fig5a(R)
    pb <- tryCatch(fig5b(R), error = function(e) {
        msg("   Fig 5b failed: ", conditionMessage(e))
        NULL
    })
    pc <- tryCatch(fig5c(), error = function(e) {
        msg("   Fig 5c failed: ", conditionMessage(e))
        NULL
    })
    bottom <- Filter(Negate(is.null), list(pb, pc))
    if (!length(bottom)) {
        save_fig(pa, "Figure5", W_FULL, 78)
        return(invisible(TRUE))
    }
    bottom <- lapply(bottom, function(x) wrap_elements(full = x))
    low <- if (length(bottom) == 2)
        bottom[[1]] + bottom[[2]] + plot_layout(widths = c(1, 1.08))
    else bottom[[1]]
    fig <- add_tags(wrap_elements(full = pa)/low + plot_layout(heights = c(0.78, 1)))
    save_fig(fig, "Figure5", W_FULL, 180)
}

F6_IN <- "Metabolite_signature/HMGCR_vs_comparators.csv"
CLS_COL <- c(`Lipoprotein subclasses` = "#0072B2", `Lipoprotein totals` = "#56B4E9", Cholesterol = "#D55E00",
    Triglycerides = "#E69F00", Phospholipids = "#CC79A7", Apolipoproteins = "#009E73", `Fatty acids` = "#1B7837",
    `Lipoprotein particle size` = "#8C8C8C", `Amino acids` = "#B8860B", Glycolysis = "#8C510A", `Ketone bodies` = "#F0A3A3",
    Other = "#4D4D4D")
fig6 <- function() {
    W <- fread(F6_IN)
    P <- W[type == "Absolute" & is.finite(b_HMGCR) & is.finite(b_PCSK9)]
    P[, hmgcr_specific := as.logical(hmgcr_specific)]
    P[, sig := factor(fifelse(hmgcr_specific %in% TRUE, "Differs (FDR < 0.05)", "Similar"), c("Differs (FDR < 0.05)",
        "Similar"))]
    P[!class %in% names(CLS_COL), class := "Other"]
    P[, class := factor(class, intersect(names(CLS_COL), unique(class)))]
    lim <- range(c(P$b_HMGCR, P$b_PCSK9))
    lim <- c(min(lim[1], -1.1), max(lim[2], 0.4))
    lab <- head(P[sig == "Differs (FDR < 0.05)"][order(diff_p_vs_PCSK9)], 10)
    fig <- ggplot(P, aes(b_PCSK9, b_HMGCR)) + geom_abline(slope = 1, intercept = 0, linetype = "22",
        linewidth = LW, colour = "grey45") + geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey80") +
        geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey80") + geom_point(data = P[sig == "Similar"],
        aes(colour = class), shape = 16, size = 1, alpha = 0.55) + geom_point(data = P[sig != "Similar"],
        aes(fill = class), shape = 24, size = 1.9, colour = "black", stroke = 0.3) + ggrepel::geom_text_repel(data = lab,
        aes(label = short), size = TXT * 0.95, family = FONT, max.overlaps = 30, min.segment.length = 0,
        segment.size = 0.2, segment.colour = "grey50", box.padding = 0.3, seed = 1) + scale_colour_manual(values = CLS_COL,
        name = NULL, drop = TRUE, aesthetics = c("colour", "fill")) + coord_equal(xlim = lim, ylim = lim) +
        labs(x = "PCSK9: SD change per 1-SD lower LDL cholesterol", y = "HMGCR: SD change per 1-SD lower LDL cholesterol") +
        theme_nat() + theme(legend.position = "right", legend.key.size = unit(2.6, "mm")) + guides(colour = guide_legend(override.aes = list(size = 1.8,
        alpha = 1, shape = 16)))
    save_fig(fig, "Figure6", 140, 105)
}


F8_MV <- "Final_MVMR/Final_MVMR_results.xlsx"
F8_MHC <- "Final_MVMR/R12b_MHC_check.xlsx"
F8_FA <- "Final_MVMR/R5b_FAERS_within_indication.xlsx"
CAND8 <- data.table(lab = c("First-line Crohn’s medication", "First-line Crohn’s medication", "First-line Crohn’s medication",
    "Second-line Crohn’s medication", "First-line Crohn’s medication", "Second-line Crohn’s medication",
    "First-line Crohn’s medication", "Paracetamol or NSAIDs"), event = c("Anaphylaxis", "Urticaria",
    "Drug skin eruption", "Drug skin eruption", "Tachycardia", "Agranulocytosis", "x", "Tinnitus"), drug_re = c("first",
    "first", "first", "second", "first", "second", "none", "paracetamol"), adr_re = c("anaphyla", "urtica",
    "skin erup", "skin erup", "tachycard", "agranulo", "none", "tinnitus"), adj_re = c("bowel", "bowel",
    "bowel", "bowel", "bowel", "bowel", "none", "migraine"), mhc_re = c("1st line -> anaph", "1st line -> allergic urt",
    "1st line -> drug skin", "2nd line -> drug skin", "1st line -> parox", "2nd line -> agranulo", "none",
    "tinnitus"))[event != "x"]
EV_ORDER <- c("Agranulocytosis", "Anaphylaxis", "Drug skin eruption", "Urticaria", "Tachycardia", "Tinnitus")
fig8 <- function() {
    MV <- read_x(F8_MV, "Indication_FinnGen")
    MH <- read_x(F8_MHC, "Candidates_with_without_MHC")
    pick <- function(d, col, re) d[grepl(re, get(col), ignore.case = TRUE)]
    A <- rbindlist(lapply(seq_len(nrow(CAND8)), function(i) {
        c8 <- CAND8[i]
        m <- pick(pick(pick(MV, "drug", c8$drug_re), "adr", c8$adr_re), "adjusted_for", c8$adj_re)
        h <- pick(MH, "pair", gsub(" -> ", ".*", c8$mhc_re, fixed = TRUE))
        if (!nrow(m)) {
            msg("   Fig 8: no MVMR row for ", c8$lab, " / ", c8$event)
            return(NULL)
        }
        m <- m[1]
        out <- data.table(lab = c8$lab, event = c8$event, model = c("FinnGen MR", "Adjusted for indication (MVMR)",
            "Without HLA-region instruments"), OR = c(m$uv_OR, m$mv_OR, if (nrow(h)) h$OR_noMHC[1] else NA),
            lci = c(m$uv_lci, m$mv_lci, if (nrow(h)) h$lci_noMHC[1] else NA), uci = c(m$uv_uci, m$mv_uci,
                if (nrow(h)) h$uci_noMHC[1] else NA))
        out
    }))
    A[, event := factor(event, EV_ORDER)]
    A[, row := factor(paste(event, lab, sep = "||"), rev(unique(paste(A[order(event, lab)]$event,
        A[order(event, lab)]$lab, sep = "||"))))]
    A[, model := factor(model, c("FinnGen MR", "Adjusted for indication (MVMR)", "Without HLA-region instruments"))]
    XA <- c(0.7, 4)
    A[, `:=`(loc = pmax(lci, XA[1]), hic = pmin(uci, XA[2]))]
    MCOL <- c(`FinnGen MR` = COL[["FG"]], `Adjusted for indication (MVMR)` = COL[["UKB"]], `Without HLA-region instruments` = "#CC79A7")
    pd <- position_dodge(width = 0.7)
    arr <- arrow(length = unit(1.1, "mm"), type = "closed")
    pa <- ggplot(A[is.finite(OR)], aes(OR, row, colour = model, group = model)) + geom_vline(xintercept = 1,
        linetype = "22", linewidth = LW, colour = "grey45") + geom_linerange(aes(xmin = loc, xmax = hic),
        linewidth = 0.45, position = pd) + geom_point(shape = 15, size = 1.6, position = pd) + scale_colour_manual(values = MCOL,
        name = NULL) + scale_y_discrete(labels = function(x) sub(".*\\|\\|", "", x)) + scale_x_log10(breaks = c(0.75,
        1, 1.5, 2, 3, 4), labels = c("0.75", "1", "1.5", "2", "3", "4")) + coord_cartesian(xlim = XA) +
        facet_grid(event ~ ., scales = "free_y", space = "free_y", switch = "y") + labs(x = "OR (95% CI) per unit increase in log-odds of drug use",
        y = NULL) + theme_nat() + theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0,
        hjust = 1, face = "bold"), panel.spacing = unit(1.2, "mm"), legend.position = "bottom", legend.direction = "vertical",
        legend.margin = margin(0, 0, 0, 0))

    FA <- read_x(F8_FA, "Within_indication")[level == "class" & event %in% EV_ORDER]
    CL_NICE <- c(Aminosalicylate = "Aminosalicylates", Thiopurine = "Thiopurines", Antimetabolite = "Methotrexate",
        `Anti-TNF biologic` = "Anti-TNF agents", Corticosteroid = "Budesonide", NSAID = "NSAIDs", Paracetamol = "Paracetamol")
    FA[, cls := factor(CL_NICE[drug_or_class] %||% drug_or_class, rev(CL_NICE))][, event := factor(event,
        EV_ORDER)]
    B <- rbind(FA[, .(event, cls, cmp = "All FAERS reports", ROR = ROR_overall, lci = lci_overall, uci = uci_overall)],
        FA[, .(event, cls, cmp = "Same indication (active comparator)", ROR = ROR_within, lci = lci_within,
            uci = uci_within)])
    B[, cmp := factor(cmp, c("All FAERS reports", "Same indication (active comparator)"))]
    XB <- c(0.1, 10)
    B[, `:=`(loc = pmax(lci, XB[1]), hic = pmin(uci, XB[2]), RORc = pmin(pmax(ROR, XB[1]), XB[2]))]
    pb <- ggplot(B[is.finite(ROR)], aes(RORc, cls, colour = cmp, group = cmp)) + geom_vline(xintercept = 1,
        linetype = "22", linewidth = LW, colour = "grey45") + geom_linerange(aes(xmin = loc, xmax = hic),
        linewidth = 0.45, position = pd) + geom_point(aes(shape = cmp), size = 1.6, position = pd, fill = "white",
        stroke = 0.5) + scale_colour_manual(values = c(`All FAERS reports` = "grey55", `Same indication (active comparator)` = "#111111"),
        name = NULL) + scale_shape_manual(values = c(`All FAERS reports` = 21, `Same indication (active comparator)` = 16),
        name = NULL) + scale_x_log10(breaks = c(0.1, 0.25, 0.5, 1, 2, 4, 10), labels = c("0.1", "0.25",
        "0.5", "1", "2", "4", "10")) + coord_cartesian(xlim = XB) + facet_grid(event ~ ., scales = "free_y",
        space = "free_y", switch = "y") + labs(x = "Reporting odds ratio in FAERS (95% CI)", y = NULL) +
        theme_nat() + theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0,
        hjust = 1, face = "bold"), panel.spacing = unit(1.2, "mm"), legend.position = "bottom", legend.direction = "vertical",
        legend.margin = margin(0, 0, 0, 0))
    fig <- add_tags(pa + pb + plot_layout(widths = c(1, 1)))
    save_fig(fig, "Figure7", W_FULL, 125)
}

ok <- c(Figure2 = run_fig("Figure 2", F2_IN, fig2), Figure3 = run_fig("Figure 3", F3_IN, fig3), Figure4 = run_fig("Figure 4",
    F4_IN, fig4), Figure5 = run_fig("Figure 5", F4_IN, fig5), Figure6 = run_fig("Figure 6", F6_IN, fig6),
    Figure7 = run_fig("Figure 7", c(F8_MV, F8_MHC, F8_FA), fig8))
msg("Done: ", paste(names(ok), ifelse(ok, "OK", "not made"), collapse = " | "))
msg("Figure 1 is the BioRender schematic (not drawn here). Files are in ", normalizePath(OUT))
