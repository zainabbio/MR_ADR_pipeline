suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
    library(openxlsx)
    library(ggrepel)
})
PH <- as.data.table(read.xlsx("Final_MVMR/R9_PheWAS.xlsx", sheet = "PheWAS"))
dom_of <- function(t) {
    t <- tolower(t)
    fcase(grepl("ldl|cholesterol|lipoprotein|apolipo|apoliprotein|triglycer|lipid|hdl|vldl|idl|fatty acid|phospholipid|cholesteryl|hypercholest|statin|cholesterol lowering",
        t), "Lipids & lipid-lowering", grepl("blood pressure|hypertens|systolic|diastolic|heart|coronary|angina|myocard|cardi|vascular|stroke|revascular|angio|cabg|aortic|atrial",
        t), "Cardiovascular & BP", grepl("diabet|glucose|hba1c|insulin|glycat|metabolic", t), "Diabetes & metabolic",
        grepl("body mass|bmi|weight|waist|hip|fat|obes|height|impedance", t), "Body size", grepl("gall|chole|liver|bilirubin|alanine|aspartate|gamma glut|alkaline",
            t), "Liver & gallbladder", default = "Other")
}
DOMS <- c("Lipids & lipid-lowering", "Cardiovascular & BP", "Diabetes & metabolic", "Body size", "Liver & gallbladder",
    "Other")
DCOL <- c(`Lipids & lipid-lowering` = "#1F4E79", `Cardiovascular & BP` = "#C0392B", `Diabetes & metabolic` = "#D68910",
    `Body size` = "#239B56", `Liver & gallbladder` = "#7D3C98", Other = "grey55")
PH[, trait_s := gsub("^Medication for cholesterol, blood pressure or diabetes: ", "Medication: ",
    trait)]
PH[, trait_s := gsub("^(Vascular/heart problems diagnosed by doctor|Non-cancer illness code,? +self-reported): ",
    "", trait_s)]
PH[, trait_s := gsub("Disorders of lipoprotein metabolism and other lipidaemias", "Lipoprotein disorders",
    trait_s)]
PH[, trait_s := gsub("Apoliprotein", "Apolipoprotein", trait_s)]
PH[, trait_s := gsub("Low-density-lipoprotein cholesterol", "LDL cholesterol", trait_s)]
PH[, domain := factor(dom_of(trait_s), DOMS)]
PH <- PH[domain != "Other" | grepl("^Medication", trait_s) | -log10(p) > 7.3]
PH[, lp := -log10(p)]
CAP <- 50
PH[, capped := lp > CAP]
PH[, lpc := pmin(lp, CAP)]
PH[, cohort := factor(cohort, c("UK Biobank", "FinnGen", "BioBank Japan"))]
setorder(PH, gene, domain, -lp)
PH[, x := as.numeric(domain) + if (.N > 1) (seq_len(.N) - 1)/(.N - 1) * 0.7 - 0.35 else 0, by = .(gene,
    domain)]
PH[, panel := factor(sprintf("%s (%s)  –  %s", gene, rsid, drug), unique(sprintf("%s (%s)  –  %s",
    gene, rsid, drug)[order(match(gene, c("HMGCR", "PCSK9", "ACE")))]))]
lab <- PH[order(-lp)][, head(.SD, 2), by = .(gene, domain)]
lab[, lab := fifelse(nchar(trait_s) > 30, paste0(substr(trait_s, 1, 28), "…"), trait_s)]
lab[, lab := paste0(lab, " (", c(`UK Biobank` = "UKB", FinnGen = "FG", `BioBank Japan` = "BBJ")[as.character(cohort)],
    ")")]
g <- ggplot(PH, aes(x, lpc)) + geom_hline(yintercept = -log10(5e-08), linetype = "dashed", colour = "grey45",
    linewidth = 0.35) + geom_point(aes(fill = domain, shape = cohort), size = 2.1, colour = "white",
    stroke = 0.3, alpha = 0.95) + scale_shape_manual(values = c(`UK Biobank` = 21, FinnGen = 24, `BioBank Japan` = 22),
    name = "Cohort", drop = FALSE) + scale_fill_manual(values = DCOL, guide = "none", drop = FALSE) +
    scale_x_continuous(breaks = seq_along(DOMS), labels = gsub(" & ", " &\n", DOMS), limits = c(0.5,
        length(DOMS) + 0.5), expand = c(0, 0)) + scale_y_continuous(breaks = function(l) {
    b <- pretty(l, 5)
    b[b >= 5]
}, labels = function(b) ifelse(b >= CAP, "≥50", as.character(b)), expand = expansion(mult = c(0.04,
    0.18))) + ggrepel::geom_text_repel(data = lab, aes(label = lab, colour = domain), size = 2.25, min.segment.length = 0,
    segment.size = 0.25, box.padding = 0.4, ylim = c(-log10(1e-05), NA), max.overlaps = 30, seed = 2,
    show.legend = FALSE) + scale_colour_manual(values = DCOL, guide = "none") + facet_wrap(~panel, ncol = 1,
    scales = "free_y") + labs(x = NULL, y = expression(-log[10] ~ italic(P)), title = "Phenome-wide associations of drug-target variants",
    subtitle = "Traits at P < 1e-5, each cohort analysed separately; dashed line = P 5e-8; values above 50 shown at 50") +
    guides(shape = guide_legend(override.aes = list(fill = "grey40", size = 2.6))) + theme_classic(base_size = 8.5) +
    theme(legend.position = "top", legend.justification = "left", strip.background = element_rect(fill = "grey94",
        colour = NA), strip.text = element_text(face = "bold", hjust = 0, size = 8.5), axis.text.x = element_text(colour = "black",
        size = 7.5), panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3), plot.title = element_text(face = "bold",
        size = 10), plot.subtitle = element_text(size = 7.5, colour = "grey30"), panel.spacing = unit(0.8,
        "lines"))
H <- 8.2
ggsave("Final_MVMR/R9_PheWAS_plot.png", g, width = 7.2, height = H, dpi = 600, bg = "white")
tryCatch(ggsave("Final_MVMR/R9_PheWAS_plot.pdf", g, width = 7.2, height = H, device = cairo_pdf), error = function(e) message("PDF skipped (PNG is saved)"))
message("R9 figure saved: Final_MVMR/R9_PheWAS_plot.png")
