suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
    library(openxlsx)
    library(patchwork)
})
P <- as.data.table(read.xlsx("Final_MVMR/R6_protein_pQTL_MR.xlsx", sheet = "Protein_MR"))[control ==
    FALSE & primary == TRUE]
OLAB <- c(`ukb-b-5655` = "Dizziness", `ukb-b-20542` = "Dizziness and giddiness (ICD-10 R42)", `ukb-b-8855` = "Hypotension (ICD-10 I95.9)",
    `ebi-a-GCST90013889` = "Cholelithiasis (Firth GWAS)", `ukb-a-559` = "Cholelithiasis (ICD-10 K80)",
    `ebi-a-GCST90013884` = "Insomnia (Firth GWAS)")
P[, olab := fifelse(outcome_id %in% names(OLAB), OLAB[outcome_id], outcome)]
P[, glab := sprintf("%s  →  %s%s", gene, drug, fifelse(valid, "", " *"))]
P <- P[order(gene, olab)]
G <- unique(P[, .(gene, glab)])
rows <- list()
y <- 0
for (k in seq_len(nrow(G))) {
    y <- y + 1
    rows[[length(rows) + 1]] <- data.table(y = y, type = "head", text = G$glab[k], gene = G$gene[k])
    sub <- P[gene == G$gene[k]]
    for (j in seq_len(nrow(sub))) {
        y <- y + 1
        rows[[length(rows) + 1]] <- cbind(data.table(y = y, type = "row", text = sub$olab[j]), sub[j])
    }
    y <- y + 0.4
}
D <- rbindlist(rows, fill = TRUE)
D[, y := max(y) + 1 - y]
R <- D[type == "row"]
R[, status := fifelse(!valid, "Exploratory *", fifelse(p < 0.05, "P < 0.05", "Not significant"))]
R[, txt := sprintf("%.2f (%.2f–%.2f)", OR, lci, uci)]
R[, ptxt := fifelse(p < 0.001, formatC(p, format = "e", digits = 1), formatC(p, format = "f", digits = 3))]
yl <- c(min(D$y) - 0.6, max(D$y) + 1.3)
th <- theme_void(base_size = 8) + theme(plot.margin = margin(0, 2, 0, 2))
pl <- ggplot(D) + geom_text(data = D[type == "head"], aes(0, y, label = text), hjust = 0, fontface = "bold",
    size = 2.9) + geom_text(data = R, aes(0.06, y, label = text), hjust = 0, size = 2.7) + annotate("text",
    0, max(D$y) + 0.9, label = "Protein (drug mimicked) / outcome", hjust = 0, fontface = "bold", size = 2.7,
    colour = "grey30") + scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = yl,
    expand = c(0, 0)) + th
pf <- ggplot(R, aes(OR, y)) + annotate("rect", xmin = 0, xmax = Inf, ymin = -Inf, ymax = Inf, fill = NA) +
    geom_vline(xintercept = 1, linetype = 2, linewidth = 0.35, colour = "grey45") + geom_errorbar(aes(xmin = lci,
    xmax = uci), width = 0, linewidth = 0.55, orientation = "y", colour = "grey25") + geom_point(aes(fill = status),
    shape = 22, size = 2.7, stroke = 0.5) + scale_fill_manual(values = c(`P < 0.05` = "#0B4F8A", `Not significant` = "white",
    `Exploratory *` = "grey70"), name = NULL) + scale_x_log10(breaks = c(0.8, 1, 1.25, 1.5, 2, 2.5),
    labels = c("0.8", "1", "1.25", "1.5", "2", "2.5")) + scale_y_continuous(limits = yl, expand = c(0,
    0)) + labs(x = "OR per 1-SD drug-like change\nin circulating protein (95% CI)", y = NULL) + theme_classic(base_size = 8) +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_blank(),
        axis.text.x = element_text(colour = "black"), legend.position = "bottom", legend.text = element_text(size = 7),
        plot.margin = margin(0, 4, 0, 4))
pt <- ggplot(R) + geom_text(aes(0, y, label = txt), hjust = 0, size = 2.7) + geom_text(aes(0.68, y, label = ptxt),
    hjust = 0, size = 2.7) + annotate("text", 0, max(D$y) + 0.9, label = "OR (95% CI)", hjust = 0, fontface = "bold",
    size = 2.7, colour = "grey30") + annotate("text", 0.68, max(D$y) + 0.9, label = "P", hjust = 0, fontface = "bold",
    size = 2.7, colour = "grey30") + scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = yl,
    expand = c(0, 0)) + th
g <- patchwork::wrap_plots(pl, pf, pt, widths = c(1.3, 1, 0.66)) + patchwork::plot_annotation(title = "Protein-level drug-target MR (UKB-PPP cis-pQTLs; UK Biobank outcomes)",
    caption = "* Instrument did not reproduce its positive control (GDF15 → BMI); estimates are exploratory.",
    theme = theme(plot.title = element_text(face = "bold", size = 9.5), plot.caption = element_text(hjust = 0,
        size = 6.8, colour = "grey30")))
H <- 1.5 + 0.27 * nrow(D)
ggsave("Final_MVMR/R6_protein_MR_forest.png", g, width = 7.2, height = H, dpi = 600, bg = "white")
tryCatch(ggsave("Final_MVMR/R6_protein_MR_forest.pdf", g, width = 7.2, height = H, device = cairo_pdf),
    error = function(e) message("PDF skipped (PNG is saved)"))
message("R6 figure saved: Final_MVMR/R6_protein_MR_forest.png")
