suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
    library(ieugwasr)
    library(openxlsx)
})
HAS_REPEL <- requireNamespace("ggrepel", quietly = TRUE)
OUT <- "Final_MVMR"
dir.create(OUT, showWarnings = FALSE)
msg <- function(...) message(format(Sys.time(), "[%H:%M:%S] "), ...)
ok <- tryCatch({
    invisible(ieugwasr::user())
    TRUE
}, error = function(e) FALSE)
if (!ok) stop("OpenGWAS token not working - make a new token at https://api.opengwas.io and put it in .Renviron as OPENGWAS_JWT, then restart R.")

VARS <- data.table(rsid = c("rs12916", "rs11591147", "rs4343"), gene = c("HMGCR", "PCSK9", "ACE"), drug = c("Statins",
    "PCSK9 inhibitors", "ACE inhibitors"))
BATCH <- c("ukb-a", "ukb-b", "ukb-d", "finn-b", "bbj-a")
P_SUGG <- 1e-05
P_GW <- 5e-08

retry <- function(f, what, n = 4) {
    for (i in seq_len(n)) {
        r <- tryCatch(f(), error = function(e) e)
        if (!inherits(r, "error"))
            return(r)
        msg("   retry ", i, " (", what, "): ", conditionMessage(r))
        Sys.sleep(5 * i)
    }
    stop("failed: ", what)
}

msg("PheWAS lookups (P < ", P_SUGG, ") ...")
PH <- rbindlist(lapply(seq_len(nrow(VARS)), function(i) {
    v <- VARS[i]
    r <- retry(function() ieugwasr::phewas(v$rsid, pval = P_SUGG, batch = BATCH), v$rsid)
    r <- as.data.table(r)
    msg("   ", v$gene, " ", v$rsid, ": ", nrow(r), " associations")
    if (!nrow(r))
        return(NULL)
    cbind(v[, .(gene, drug)], r)
}), fill = TRUE)
if (!nrow(PH)) stop("No associations returned.")
PH[, cohort := fcase(grepl("^ukb-", id), "UK Biobank", grepl("^finn-b", id), "FinnGen", grepl("^bbj-a",
    id), "BioBank Japan")]
PH <- PH[!is.na(cohort)]

msg("Trait categories ...")
GI <- as.data.table(retry(function() ieugwasr::gwasinfo(unique(PH$id)), "gwasinfo"))
keep <- intersect(c("id", "category", "subcategory", "ncase", "ncontrol", "sample_size"), names(GI))
PH <- merge(PH, GI[, ..keep], by = "id", all.x = TRUE)
PH[, trait_clean := sub("^(Treatment/medication code|Diagnoses - (main|secondary) ICD10|Non-cancer illness code, self-reported|Cholesterol lowering medication.*?): *",
    "", trait)]
PH[, tkey := tolower(trait_clean)]
PH <- PH[order(p)][!duplicated(PH[order(p)], by = c("gene", "cohort", "tkey"))][, tkey := NULL]
PH[, category := fifelse(is.na(category) | category %in% c("", "NA"), "Other", category)]
PH[, sig := fifelse(p < P_GW, "P < 5e-8", "P < 1e-5")]
setorder(PH, gene, cohort, p)

msg("Workbook ...")
wb <- createWorkbook()
addWorksheet(wb, "README")
writeData(wb, "README", data.table(Item = c("What", "Variants", "Cohorts", "Threshold", "Note"), Detail = c("PheWAS of the lead cis variant of each drug target (OpenGWAS ieugwasr::phewas)",
    paste(VARS$gene, VARS$rsid, collapse = "; "), "UK Biobank, FinnGen (R5 in OpenGWAS), BioBank Japan - kept separate",
    "Associations with P < 1e-5 shown; P < 5e-8 = genome-wide", "Beta sign is for the effect allele given in column ea")))
addWorksheet(wb, "PheWAS")
writeData(wb, "PheWAS", PH[, .(gene, drug, rsid, cohort, category, trait = trait_clean, id, ea, nea,
    beta, se, p, n, sig)])
SUMM <- PH[, .(n_assoc = .N, n_gw = sum(p < P_GW), top_traits = paste(head(trait_clean, 5), collapse = "; ")),
    by = .(gene, rsid, cohort)]
addWorksheet(wb, "Summary")
writeData(wb, "Summary", SUMM)
saveWorkbook(wb, file.path(OUT, "R9_PheWAS.xlsx"), overwrite = TRUE)

msg("Figure ...")
PH[, lp := pmin(-log10(p), 60)]
PH[, category := factor(category)]
PH[, x := as.numeric(category) + runif(.N, -0.35, 0.35)]
lab <- PH[order(p)][, head(.SD, 4), by = .(gene, cohort)]
cols <- c(`UK Biobank` = "#1F4E79", FinnGen = "#C0392B", `BioBank Japan` = "#7D3C98")
g <- ggplot(PH, aes(x, lp, colour = cohort)) + geom_hline(yintercept = -log10(P_GW), linetype = "dashed",
    colour = "grey50", linewidth = 0.4) + geom_point(size = 1.6, alpha = 0.85) + scale_colour_manual(values = cols,
    name = NULL) + scale_x_continuous(breaks = seq_along(levels(PH$category)), labels = levels(PH$category)) +
    facet_wrap(~paste0(gene, " (", rsid, ") - ", drug), ncol = 1, scales = "free_y") + labs(x = NULL,
    y = expression(-log[10] ~ italic(P)), title = "PheWAS of drug-target variants", subtitle = "Each point = one trait in one cohort; dashed line = P 5e-8; -log10 P capped at 60") +
    theme_classic(base_size = 9) + theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 7),
    legend.position = "top", strip.background = element_blank(), strip.text = element_text(face = "bold",
        hjust = 0), plot.title = element_text(face = "bold"))
if (HAS_REPEL) g <- g + ggrepel::geom_text_repel(data = lab, aes(label = substr(trait_clean, 1, 35)),
    size = 2.3, show.legend = FALSE, max.overlaps = 20, min.segment.length = 0, seed = 1)
H <- 2.6 * nrow(VARS) + 1.2
ggsave(file.path(OUT, "R9_PheWAS_plot.pdf"), g, width = 7.2, height = H)
ggsave(file.path(OUT, "R9_PheWAS_plot.png"), g, width = 7.2, height = H, dpi = 600, bg = "white")
print(SUMM)
msg("Summary: ", nrow(PH), " associations (P < 1e-5) across ", nrow(VARS), " variants; genome-wide: ",
    PH[p < P_GW, .N])
msg("==== R9 PheWAS DONE ====")
