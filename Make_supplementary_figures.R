suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
    library(patchwork)
})
for (p in c("officer", "png", "openxlsx")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
msg <- function(...) message(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ...)
SUP <- file.path("Manuscript_figures", "Supplementary")
dir.create(SUP, recursive = TRUE, showWarnings = FALSE)

REDRAW <- TRUE

ggsave <- function(filename, plot = ggplot2::last_plot(), ...) {
    if (inherits(plot, "patchwork")) {
        for (k in c("title", "subtitle", "caption")) plot$patches$annotation[k] <- list(NULL)
        plot <- plot & theme(plot.title = element_blank(), plot.subtitle = element_blank(), plot.caption = element_blank())
    }
    else if (inherits(plot, "ggplot")) {
        plot <- plot + labs(title = NULL, subtitle = NULL, caption = NULL) + theme(plot.title = element_blank(),
            plot.subtitle = element_blank(), plot.caption = element_blank())
    }
    ggplot2::ggsave(filename, plot, ...)
}
OUT <- "Final_MVMR"
CACHE <- file.path(OUT, "cache")
dir.create(CACHE, recursive = TRUE, showWarnings = FALSE)
LOGF <- file.path(OUT, sprintf("log_suppfig_%s.txt", format(Sys.time(), "%Y%m%d_%H%M")))
if (!nzchar(Sys.getenv("OPENGWAS_JWT")) && file.exists("MR_UKB_drug_ADR.R")) {
    tl <- grep("^MY_TOKEN <- \"", readLines("MR_UKB_drug_ADR.R", warn = FALSE), value = TRUE)
    tok <- sub("^MY_TOKEN <- \"([^\"]*)\".*$", "\\1", tl[1])
    if (length(tok) && !is.na(tok) && nzchar(tok))
        Sys.setenv(OPENGWAS_JWT = tok)
}
find_script <- function(script) {
    places <- c(".", "standalone", path.expand(c("~/Downloads", "~/Desktop", "~/Documents")))
    for (d in places) {
        f <- file.path(d, script)
        if (file.exists(f))
            return(normalizePath(f))
    }
    hit <- list.files(path.expand("~/Downloads"), pattern = paste0("^", sub("\\.R$", "", script), ".*\\.R$"),
        full.names = TRUE, recursive = FALSE)
    if (length(hit))
        return(normalizePath(hit[which.max(file.mtime(hit))]))
    NA_character_
}
REDRAWN <- character()
rerun <- function(script) {
    f <- find_script(script)
    if (is.na(f)) {
        msg("   ", script, " NOT FOUND (put it in the pipeline folder) - old image with title kept")
        return(invisible(FALSE))
    }
    msg("Re-drawing without titles: ", f, " ...")
    ok <- tryCatch({
        source(f, local = new.env())
        TRUE
    }, error = function(e) {
        msg("   ", script, " STOPPED: ", conditionMessage(e), " - old image kept")
        FALSE
    })
    if (ok)
        REDRAWN <<- c(REDRAWN, script)
    invisible(ok)
}
if (REDRAW) for (s in c("R1_reverse_MR.R", "R2_negative_controls.R", "R3_power.R", "R4_loo_single_snp.R",
    "R5_pharmacovigilance_FAERS.R", "R6_figure_fix.R", "R7_coloc_susie_HMGCR.R", "R9_figure_fix.R", "R10_UKB_extension.R",
    "R12_pathway_enrichment.R", "R13_pharmacogene_BBJ.R")) rerun(s)

FONT <- if (Sys.info()[["sysname"]] == "Darwin") "Helvetica" else "sans"
s11 <- function() {
    a <- as.data.table(openxlsx::read.xlsx("Final_MVMR/R11_weak_instrument_overlap.xlsx", sheet = 1,
        sep.names = "_"))
    b <- as.data.table(openxlsx::read.xlsx("Final_MVMR/R11b_RAPS_validation.xlsx", sheet = "Real_data_comparison",
        sep.names = "_"))
    d <- merge(b, a[, .(cohort, drug, outcome, group, IVW_OR)], by = c("cohort", "drug", "outcome"))
    d[, conv := log(IVW_OR)/IVW_b][!is.finite(conv), conv := 1]
    L <- rbindlist(list(d[, .(cohort, drug, outcome, group, method = "IVW", b = IVW_b * conv, se = IVW_se *
        abs(conv))], d[, .(cohort, drug, outcome, group, method = "MR-RAPS", b = RAPS_huber_b * conv,
        se = RAPS_huber_se * abs(conv))], d[, .(cohort, drug, outcome, group, method = "Debiased IVW",
        b = dIVW_b * conv, se = dIVW_se * abs(conv))]))
    L <- L[is.finite(b) & is.finite(se)]
    L[, `:=`(OR = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se))]
    L[, lab := sprintf("%s: %s – %s", cohort, drug, outcome)][, lab := factor(lab, rev(unique(lab)))]
    L[, method := factor(method, c("IVW", "MR-RAPS", "Debiased IVW"))]
    L[, group := gsub("\\s*(→|->)\\s*", " – ", group)]
    XL <- c(0.25, 4)
    L[, `:=`(loc = pmax(lo, XL[1]), hic = pmin(hi, XL[2]), ORc = pmin(pmax(OR, XL[1]), XL[2]))]
    pd <- position_dodge(width = 0.7)
    g <- ggplot(L, aes(ORc, lab, colour = method)) + geom_vline(xintercept = 1, linetype = "22", linewidth = 0.3,
        colour = "grey45") + geom_linerange(aes(xmin = loc, xmax = hic), linewidth = 0.4, position = pd) +
        geom_point(shape = 15, size = 1.4, position = pd) + scale_colour_manual(values = c(IVW = "#0072B2",
        `MR-RAPS` = "#D55E00", `Debiased IVW` = "#009E73"), name = NULL) + scale_x_log10(breaks = c(0.25,
        0.5, 1, 2, 4), labels = c("0.25", "0.5", "1", "2", "4")) + coord_cartesian(xlim = XL) + facet_grid(group ~
        ., scales = "free_y", space = "free_y") + labs(x = "OR (95% CI)", y = NULL) + theme_classic(base_size = 7,
        base_family = FONT) + theme(axis.text = element_text(colour = "black", size = 6.5), axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3), strip.background = element_blank(), strip.text.y = element_text(angle = 0,
            hjust = 0, face = "bold"), legend.position = "bottom", panel.spacing = unit(1, "mm"))
    ggplot2::ggsave(file.path(SUP, "S11.png"), g, width = 183, height = 40 + 3.2 * length(levels(L$lab)),
        units = "mm", dpi = 600, bg = "white")
    TRUE
}
S11_OK <- tryCatch(s11(), error = function(e) {
    msg("S11 could not be drawn: ", conditionMessage(e))
    FALSE
})
if (isTRUE(S11_OK)) msg("S11 drawn (IVW, MR-RAPS, debiased IVW)")

R4P <- sort(list.files("Final_MVMR", "^R4_pair_.*\\.png$", full.names = TRUE))
SRC <- list(S1 = "UKB_drug_ADR/figures_publication/Fig3_method_agreement_FDR_pairs.png", S2 = "UKB_drug_ADR/MVMR/Fig4_univariable_vs_MVMR.png",
    S3 = "Final_MVMR/R1_reverse_MR_forest.png", S4 = "Final_MVMR/R2_negative_controls_forest.png", S5 = c("Final_MVMR/R4_loo_summary.png",
        R4P), S6 = "Final_MVMR/R5_FAERS_ROR_labels.png", S7 = "Final_MVMR/R7_coloc_susie_HMGCR_UK_Biobank.png",
    S8 = "Final_MVMR/R6_protein_MR_forest.png", S9 = "Final_MVMR/R9_PheWAS_plot.png", S10 = "Final_MVMR/R10_UKB_extension_forest.png",
    S11 = file.path(SUP, "S11.png"), S12 = "Final_MVMR/R12_pathway_bubble.png", S13 = "Final_MVMR/R12_pathway_genes.png",
    S14 = "Final_MVMR/R13_pharmacogene_forest.png", S15 = "Final_MVMR/R3_power.png")
LEG <- list(S1 = c("Agreement of MR estimators.", "Agreement of IVW, MR-Egger, weighted median and weighted mode estimates for the FDR-significant UK Biobank pairs."),
    S2 = c("Indication-adjusted multivariable MR in UK Biobank.", "Univariable and indication-adjusted multivariable MR estimates for the FDR-significant UK Biobank pairs, with conditional F-statistics."),
    S3 = c("Reverse Mendelian randomization.", "Genetic liability to each principal adverse outcome against use of the corresponding drug, in UK Biobank and FinnGen. Points are IVW estimates with 95% confidence intervals."),
    S4 = c("Negative-control outcomes.", "Drug-use instruments against pigmentation traits (UK Biobank) and myopia and inguinal hernia (FinnGen). Points are IVW estimates with 95% confidence intervals; triangles mark FDR < 0.05 (none)."),
    S5 = c("Leave-one-out and single-SNP analyses for the FinnGen candidate pairs.", "First panel: IVW estimate (point and thin line, 95% CI) and range of leave-one-out estimates (thick band) for each candidate pair. Following panels, one per pair: scatter plot, funnel plot, leave-one-out IVW and single-SNP Wald ratios."),
    S6 = c("Pharmacovigilance triangulation.", "FAERS reporting odds ratios with 95% confidence intervals for each drug-event pair against all other reports, marked by whether the event appears on the current FDA label."),
    S7 = c("HMGCR regional association and colocalisation (UK Biobank).", "(a) LDL cholesterol and (b) cholelithiasis association across the HMGCR region (±250 kb, GRCh37), coloured by LD (r²) with the lead LDL variant rs12916 (1000 Genomes EUR); the shaded band marks the HMGCR gene body. (c) SuSiE posterior inclusion probabilities. (d) Genes in the region. (e) Z-scores for the two traits. (f) coloc.abf posterior probabilities for hypotheses H0–H4 (H0, no association; H1, LDL only; H2, cholelithiasis only; H3, two distinct variants; H4, one shared variant)."),
    S8 = c("Protein-level drug-target MR.", "Odds ratios (95% CI) per 1-SD drug-like change in circulating ACE, PCSK9 and GDF15, instrumented by cis-pQTLs from the UK Biobank Pharma Proteomics Project, against UK Biobank outcomes. Filled squares mark P < 0.05 with a valid instrument; grey squares mark the GDF15 instrument, which did not reproduce its positive control (BMI), so its estimates are exploratory."),
    S9 = c("Phenome-wide associations of the drug-target variants.", "Each point is one trait associated with HMGCR rs12916, PCSK9 rs11591147 or ACE rs4343 at P < 1 × 10⁻⁵, in UK Biobank (circles), FinnGen (triangles) or BioBank Japan (squares). Traits are grouped by domain; the dashed line marks P = 5 × 10⁻⁸, and values above −log₁₀ P = 50 are shown at 50."),
    S10 = c("UK Biobank-only extension.", "(a) Drugs without a FinnGen counterpart against UK Biobank outcomes. (b) Genetically proxied residential air pollution against the key ADRs. Odds ratios with 95% CI; estimates outside the axis are drawn at its edge and labelled with their value."),
    S11 = c("Weak-instrument-robust estimation of the key findings.", "Inverse-variance weighted (IVW), MR-RAPS (Huber loss, over-dispersion) and debiased IVW odds ratios (95% CI) for the key estimates in UK Biobank, FinnGen and BioBank Japan. UK Biobank estimates are on the log-odds scale."),
    S12 = c("Biological pathways carried by the drug-use instruments.", "Columns are drug exposures (FG, FinnGen; UKB, UK Biobank; BBJ, BioBank Japan); rows are GO biological process, KEGG and Reactome terms, up to six strongest per exposure. Bubble area is the number of instrument genes in the term; colour is −log₁₀ of the g:SCS-adjusted P value (all P < 0.05)."),
    S13 = c("Genes shared between drug-use instruments.", "Filled cells mark genes that are the nearest protein-coding gene of at least one instrument SNP for that exposure; only genes appearing in two or more exposures are shown."),
    S14 = c("Pharmacogene variants and the candidate ADRs in FinnGen.", "Odds ratios (95% CI) per copy of the minor, decreased-function allele of TPMT, NUDT15, NAT2 and CYP2C9 for the pharmacologically pre-specified ADRs. Diamonds mark Bonferroni-corrected P < 0.05 across the pre-specified pairs."),
    S15 = c("Statistical power.", "Minimum detectable odds ratio at 80% power (two-sided α = 0.05) for each drug–ADR test in UK Biobank, FinnGen and BioBank Japan, and power of each replication test to detect the UK Biobank discovery estimate and half of it."))

FOUND <- list()
for (k in names(SRC)) {
    f <- SRC[[k]][file.exists(SRC[[k]])]
    if (!length(f)) {
        msg(k, ": image not found (", SRC[[k]][1], ")")
        next
    }
    dest <- if (length(f) == 1)
        file.path(SUP, paste0(k, ".png"))
    else file.path(SUP, sprintf("%s_%02d.png", k, seq_along(f)))
    for (i in seq_along(f)) if (normalizePath(f[i]) != normalizePath(dest[i], mustWork = FALSE))
        file.copy(f[i], dest[i], overwrite = TRUE)
    FOUND[[k]] <- dest
}
msg("Re-drawn without titles: ", if (length(REDRAWN)) paste(REDRAWN, collapse = ", ") else "NONE (see messages above)")
msg("Images collected: ", length(FOUND), " of ", length(SRC), " figures -> ", SUP)

library(officer)
img_dims <- function(f) {
    d <- dim(png::readPNG(f, native = TRUE))
    c(w = d[2], h = d[1])
}
MAXW <- 6.5
MAXH <- 7.6
cap_title <- fp_text(font.family = "Arial", font.size = 10, bold = TRUE)
cap_body <- fp_text(font.family = "Arial", font.size = 10)
par_left <- fp_par(text.align = "justify", padding.top = 4)

doc <- read_docx()
doc <- body_add_fpar(doc, fpar(ftext("Supplementary Figures", fp_text(font.family = "Arial", font.size = 16,
    bold = TRUE)), fp_p = fp_par(text.align = "center", padding.bottom = 6)))
doc <- body_add_fpar(doc, fpar(ftext("Same-cohort, cross-ancestry Mendelian randomization of commonly prescribed drugs and adverse drug reactions",
    fp_text(font.family = "Arial", font.size = 11, italic = TRUE)), fp_p = fp_par(text.align = "center")))
PAIR_DRUG <- c(RX_CROHN_1STLINE = "First-line Crohn's disease medication", RX_CROHN_2NDLINE = "Second-line Crohn's disease medication",
    RX_PARACETAMOL_NSAID = "Paracetamol or NSAID use")
PAIR_ADR <- c(ANAPH_SHOCK_ADVER_EFFECT_CORRE_DRUG_MEDICAM_PROPE_ADMINISTE = "anaphylactic shock due to a drug",
    GENERALI_SKIN_ERUPT_DRUGS_MEDICAM = "generalised drug skin eruption", L12_URTICA_ALLERG = "allergic urticaria",
    I9_PAROXTAC = "paroxysmal tachycardia", D3_AGRANULOCYTOSIS = "agranulocytosis", H8_TINNITUS = "tinnitus")
pair_name <- function(f) {
    key <- sub("\\.png$", "", sub("^R4_pair_", "", basename(f)))
    parts <- strsplit(key, "__", fixed = TRUE)[[1]]
    d <- if (parts[1] %in% names(PAIR_DRUG))
        PAIR_DRUG[[parts[1]]]
    else parts[1]
    a <- if (length(parts) > 1 && parts[2] %in% names(PAIR_ADR))
        PAIR_ADR[[parts[2]]]
    else if (length(parts) > 1)
        parts[2]
    else ""
    paste0(d, " and ", a)
}
add_fig <- function(doc, label, f, title, body) {
    doc <- body_add_break(doc)
    doc <- body_add_fpar(doc, fpar(ftext(label, fp_text(font.family = "Arial", font.size = 12, bold = TRUE)),
        fp_p = fp_par(padding.bottom = 6)))
    if (is.null(f)) {
        doc <- body_add_par(doc, "[Figure file not found - run the script that makes it, then run this script again]",
            style = "Normal")
    }
    else {
        d <- img_dims(f)
        w <- MAXW
        h <- w * d[["h"]]/d[["w"]]
        if (h > MAXH) {
            w <- w * MAXH/h
            h <- MAXH
        }
        doc <- body_add_img(doc, src = f, width = w, height = h, style = "centered")
    }
    body_add_fpar(doc, fpar(ftext(paste0(label, ". ", title, " "), cap_title), ftext(body, cap_body),
        fp_p = par_left))
}
for (k in names(LEG)) {
    num <- sub("^S", "", k)
    lab <- paste0("Supplementary Figure S", num)
    if (k == "S5" && length(FOUND[[k]]) > 1) {
        fs <- FOUND[[k]]
        srcs <- SRC[[k]][file.exists(SRC[[k]])]
        doc <- add_fig(doc, paste0(lab, "a"), fs[1], "Leave-one-out summary for the FinnGen candidate pairs.",
            "For each candidate pair, the IVW estimate (point and thin line, 95% CI) and the range of leave-one-out estimates (thick band).")
        for (i in seq_along(fs)[-1]) {
            doc <- add_fig(doc, paste0(lab, letters[i]), fs[i], paste0(pair_name(srcs[i]), " (FinnGen R12)."),
                "(a) Scatter plot of SNP effects on drug use against SNP effects on the ADR, with MR regression lines; (b) funnel plot of single-SNP estimates against their precision; (c) leave-one-out IVW estimates; (d) single-SNP Wald ratios. Odds ratios are per unit increase in the log-odds of genetic liability to drug use.")
        }
    }
    else {
        f <- FOUND[[k]]
        if (!is.null(f) && length(f) > 1)
            f <- f[1]
        doc <- add_fig(doc, lab, f, LEG[[k]][1], LEG[[k]][2])
    }
}
f_doc <- file.path("Manuscript_figures", "Supplementary_Figures.docx")
print(doc, target = f_doc)
msg("Done. Word file: ", normalizePath(f_doc), "  |  images: ", normalizePath(SUP))
