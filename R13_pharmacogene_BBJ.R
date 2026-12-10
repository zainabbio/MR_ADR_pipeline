options(timeout = 7200)
suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
})
if (!requireNamespace("openxlsx", quietly = TRUE)) install.packages("openxlsx")
OUT <- "Final_MVMR"
RAW <- file.path("Final_MVMR", "raw")
dir.create(RAW, recursive = TRUE, showWarnings = FALSE)
msg <- function(...) message(format(Sys.time(), "[%H:%M:%S] "), ...)
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
fp <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.001, formatC(p, format = "e", digits = 1), formatC(p,
    format = "f", digits = 3)))

PGX <- data.table(rsid = c("rs1142345", "rs1800460", "rs1800462", "rs116855232", "rs1801280", "rs1799930",
    "rs1799931", "rs1799853", "rs1057910"), gene = c("TPMT", "TPMT", "TPMT", "NUDT15", "NAT2", "NAT2",
    "NAT2", "CYP2C9", "CYP2C9"), allele_name = c("TPMT*3C (A719G)", "TPMT*3B (G460A)", "TPMT*2 (G238C)",
    "NUDT15 R139C", "NAT2*5 (T341C)", "NAT2*6 (G590A)", "NAT2*7 (G857A)", "CYP2C9*2 (R144C)", "CYP2C9*3 (I359L)"),
    drug = c(rep("Thiopurines", 4), rep("Sulfasalazine", 3), rep("NSAIDs", 2)))
OUTC <- data.table(code = c("D3_AGRANULOCYTOSIS", "DRUGADVERS_NEUTROPENIA", "ANAPH_SHOCK_ADVER_EFFECT_CORRE_DRUG_MEDICAM_PROPE_ADMINISTE",
    "GENERALI_SKIN_ERUPT_DRUGS_MEDICAM", "L12_URTICA_ALLERG", "H8_TINNITUS"), outcome = c("Agranulocytosis",
    "Drug-induced neutropenia", "Anaphylactic shock due to drug", "Generalised drug skin eruption", "Allergic urticaria",
    "Tinnitus"))
HYP <- rbind(data.table(gene = c("TPMT", "NUDT15"), outcome = rep(c("Agranulocytosis", "Drug-induced neutropenia"),
    each = 2)), data.table(gene = "NAT2", outcome = c("Agranulocytosis", "Drug-induced neutropenia",
    "Anaphylactic shock due to drug", "Generalised drug skin eruption", "Allergic urticaria")), data.table(gene = "CYP2C9",
    outcome = "Tinnitus"))[, prespecified := TRUE]

fg_get <- function(code) {
    dest <- file.path(RAW, paste0("finngen_R12_", code, ".gz"))
    if (file.exists(dest) && file.size(dest) > 1e+06)
        return(dest)
    for (alt in list.files(".", paste0("finngen_R12_", code, "\\.gz$"), recursive = TRUE, full.names = TRUE)) if (file.size(alt) >
        1e+06)
        return(alt)
    msg("   downloading finngen_R12_", code, ".gz (5-10 min) ...")
    ok <- tryCatch({
        utils::download.file(sprintf("https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_%s.gz",
            code), dest, mode = "wb", quiet = TRUE)
        TRUE
    }, error = function(e) FALSE)
    if (!ok || !file.exists(dest) || file.size(dest) < 1e+06) {
        if (file.exists(dest))
            file.remove(dest)
        return(NA_character_)
    }
    dest
}
fg_rs <- function(path, rsids) {
    hdr <- strsplit(suppressWarnings(system(sprintf("gunzip -c %s 2>/dev/null | head -1", shQuote(path)),
        intern = TRUE))[1], "\t")[[1]]
    rc <- match("rsids", hdr)
    if (is.na(rc))
        stop("no rsids column in ", basename(path))
    kf <- tempfile(fileext = ".txt")
    writeLines(rsids, kf)
    awk <- sprintf("awk -F'\\t' 'NR==FNR{K[$1];next} FNR==1{print;next} {n=split($%d,a,\",\"); for(i=1;i<=n;i++) if(a[i] in K){print; break}}' %s -",
        rc, shQuote(kf))
    d <- fread(cmd = sprintf("gunzip -c %s | %s", shQuote(path), awk), sep = "\t", header = TRUE, showProgress = FALSE,
        colClasses = "character")
    unlink(kf)
    setnames(d, sub("^#", "", names(d)))
    d
}
msg("==== PART A: pharmacogene lookup in FinnGen R12 ====")
A <- list()
for (j in seq_len(nrow(OUTC))) {
    path <- fg_get(OUTC$code[j])
    if (is.na(path)) {
        msg("   could not obtain ", OUTC$code[j])
        next
    }
    d <- tryCatch(fg_rs(path, PGX$rsid), error = function(e) {
        msg("   PROBLEM ", OUTC$code[j], ": ", conditionMessage(e))
        NULL
    })
    if (is.null(d) || !nrow(d)) {
        msg("   ", OUTC$outcome[j], ": none of the variants found")
        next
    }
    d[, rsid := vapply(strsplit(rsids, ","), function(x) intersect(x, PGX$rsid)[1], "")]
    d <- d[!is.na(rsid)][, .(rsid, chrom, pos, ref, alt, af = as.numeric(af_alt), beta = as.numeric(beta),
        se = as.numeric(sebeta), p = as.numeric(pval))]
    d[, flip := af > 0.5]
    d[, `:=`(minor = fifelse(flip, ref, alt), maf = fifelse(flip, 1 - af, af), b = fifelse(flip, -beta,
        beta))]
    A[[length(A) + 1]] <- cbind(outcome = OUTC$outcome[j], code = OUTC$code[j], d)
    msg("   ", OUTC$outcome[j], ": ", nrow(d), " of ", nrow(PGX), " variants found")
}
A <- rbindlist(A, fill = TRUE)
if (nrow(A)) {
    A <- merge(PGX, A, by = "rsid")
    A <- merge(A, HYP, by = c("gene", "outcome"), all.x = TRUE)[is.na(prespecified), prespecified :=
        FALSE]
    A[, `:=`(OR = exp(b), lci = exp(b - 1.96 * se), uci = exp(b + 1.96 * se))]
    npre <- A[prespecified == TRUE, .N]
    A[, p_bonf_prespecified := fifelse(prespecified, pmin(1, p * npre), NA_real_)]
    setorder(A, gene, rsid, outcome)
    for (i in which(A$prespecified)) msg(sprintf("   %-8s %-18s -> %-32s minor %s (MAF %.3f): OR %.2f (%.2f-%.2f), P %s",
        A$gene[i], A$allele_name[i], A$outcome[i], A$minor[i], A$maf[i], A$OR[i], A$lci[i], A$uci[i],
        fp(A$p[i])))
}

msg("==== PART B: BioBank Japan replication of the candidate ADRs ====")
BD <- data.table(code = c("L04", "M01A", "N02BE"), drug = c("Immunosuppressants (L04)", "NSAIDs (M01A)",
    "Paracetamol (N02BE)"))
BO <- data.table(id = c("ebi-a-GCST90018716", "bbj-a-111", "ebi-a-GCST90018707", "ebi-a-GCST90018574"),
    outcome = c("Urticaria", "Drug eruption", "Stevens-Johnson syndrome", "Aplastic anaemia"))
zipdir <- "bbj_manual"
B <- list()
STATUS <- list()
for (i in seq_len(nrow(BD))) {
    z <- list.files(zipdir, paste0("^hum0197\\.v3\\.BBJ\\.", BD$code[i], "\\.v1\\.zip$"), full.names = TRUE)
    ins <- file.path("BBJ_drug_ADR", "cache", "instruments", paste0(BD$code[i], ".rds"))
    st <- if (!length(z))
        "GWAS file not downloaded"
    else if (!file.exists(ins))
        "downloaded, not yet analysed"
    else {
        x <- readRDS(ins)
        if (is.null(x$dat))
            sprintf("too few instruments (%d SNPs at P < %g)", x$info$snps_final, x$info$threshold_used)
        else sprintf("analysed (%d SNPs, mean F %.0f)", x$info$snps_final, x$info$mean_F)
    }
    STATUS[[i]] <- data.table(drug = BD$drug[i], status = st, download_url = sprintf("https://humandbs.dbcls.jp/files/hum0197/hum0197.v3.BBJ.%s.v1.zip",
        BD$code[i]))
    msg("   ", BD$drug[i], ": ", st)
    for (j in seq_len(nrow(BO))) {
        f <- file.path("BBJ_drug_ADR", "cache", "pairs", paste0(BD$code[i], "__", BO$id[j], ".rds"))
        if (!file.exists(f))
            next
        r <- readRDS(f)$row
        if (!identical(r$status, "Run"))
            next
        B[[length(B) + 1]] <- data.table(drug = BD$drug[i], outcome = BO$outcome[j], nsnp = r$nsnp_final %||%
            r$nsnp, OR = r$OR, lci = r$lci, uci = r$uci, p = r$p, WM_p = r$wm_p, Egger_intercept_p = r$egger_intercept_p)
        msg(sprintf("      -> %-26s OR %.2f (%.2f-%.2f), P %s", BO$outcome[j], r$OR, r$lci, r$uci, fp(r$p)))
    }
}
B <- rbindlist(B, fill = TRUE)
STATUS <- rbindlist(STATUS)
if (any(grepl("not downloaded|not yet analysed", STATUS$status))) {
    msg("   To add BBJ replication: download the missing zip file(s) listed in the workbook (sheet BBJ_status) into the folder '",
        zipdir, "', run MR_BBJ_drug_ADR.R again (finished pairs are cached), then run this script again.")
}

openxlsx::write.xlsx(list(README = data.table(Item = c("Part A", "Orientation", "Pre-specified", "Part B"),
    Detail = c("Pharmacogene variants looked up in FinnGen R12 GWAS of the candidate ADRs (population GWAS, all participants)",
        "OR per copy of the minor allele; for these variants the minor allele in Europeans is the decreased-function allele",
        "Gene-outcome pairs pre-specified from pharmacology; Bonferroni correction across pre-specified pairs only",
        "BioBank Japan MR of L04 / M01A / N02BE drug use on hypersensitivity and blood outcomes, read from the BBJ pipeline cache")),
    Pharmacogenes_FinnGen = if (nrow(A)) A[, .(gene, allele_name, drug, rsid, outcome, prespecified,
        minor, maf, OR, lci, uci, p, p_bonf_prespecified, chrom, pos, ref, alt)] else data.table(note = "no data"),
    BBJ_status = STATUS, BBJ_replication = if (nrow(B)) B else data.table(note = "no BBJ results for these drug classes yet")),
    file.path(OUT, "R13_pharmacogene_BBJ.xlsx"), overwrite = TRUE)
msg("   workbook: ", file.path(OUT, "R13_pharmacogene_BBJ.xlsx"))

if (nrow(A) && A[prespecified == TRUE, .N]) {
    P <- A[prespecified == TRUE & maf >= 0.005]
    msg("   figure: ", A[prespecified == TRUE & maf < 0.005, uniqueN(rsid)], " variant(s) with MAF < 0.5% left out of the figure (kept in the workbook)")
    P[, row := sprintf("%s  %s", allele_name, rsid)]
    P[, outcome := factor(outcome, OUTC$outcome)]
    P[, gene := factor(gene, c("TPMT", "NUDT15", "NAT2", "CYP2C9"))]
    P <- P[order(gene, rsid, outcome)]
    P[, lab := factor(paste(row, outcome, sep = " | "), rev(unique(paste(row, outcome, sep = " | "))))]
    P[, sig := fifelse(p_bonf_prespecified < 0.05, "Bonferroni < 0.05", fifelse(p < 0.05, "P < 0.05",
        "P ≥ 0.05"))]
    P[, txt := sprintf("%.2f (%.2f–%.2f)", OR, lci, uci)]
    lim <- c(max(0.2, min(P$lci, na.rm = TRUE) * 0.9), min(6, max(P$uci, na.rm = TRUE) * 1.1))
    P[, `:=`(lcp = pmax(lci, lim[1]), ucp = pmin(uci, lim[2]))]
    OCOL <- c(Agranulocytosis = "#B03A2E", `Drug-induced neutropenia` = "#E07B39", `Anaphylactic shock due to drug` = "#6C3483",
        `Generalised drug skin eruption` = "#2874A6", `Allergic urticaria` = "#17A589", Tinnitus = "#34495E")
    g <- ggplot(P, aes(OR, lab)) + geom_vline(xintercept = 1, linetype = 2, linewidth = 0.3, colour = "grey50") +
        geom_errorbar(aes(xmin = lcp, xmax = ucp, colour = outcome), width = 0, linewidth = 0.55, orientation = "y") +
        geom_point(aes(fill = outcome, shape = sig), size = 2.3, colour = "grey15", stroke = 0.3) + geom_text(aes(x = lim[2] *
        1.06, label = txt), hjust = 0, size = 2.4, colour = "grey20") + scale_shape_manual(values = c(`Bonferroni < 0.05` = 23,
        `P < 0.05` = 21, `P ≥ 0.05` = 22), name = NULL, drop = FALSE) + scale_fill_manual(values = OCOL,
        name = NULL) + scale_colour_manual(values = OCOL, guide = "none") + scale_x_log10() + coord_cartesian(xlim = lim,
        clip = "off") + scale_y_discrete(labels = function(x) sub(" \\| ", "   ", x)) + facet_grid(gene ~
        ., scales = "free_y", space = "free_y", switch = "y") + labs(x = "Odds ratio per minor (decreased-function) allele, 95% CI",
        y = NULL) + guides(fill = guide_legend(override.aes = list(shape = 21, size = 2.6), order = 1),
        shape = guide_legend(override.aes = list(fill = "grey40"), order = 2)) + theme_classic(base_size = 8) +
        theme(strip.placement = "outside", strip.background = element_rect(fill = "grey94", colour = NA),
            strip.text.y.left = element_text(angle = 0, face = "bold.italic", hjust = 1), axis.text.y = element_text(colour = "black",
                size = 6.8), axis.text.x = element_text(colour = "black"), legend.position = "bottom",
            legend.box = "vertical", legend.text = element_text(size = 7), legend.key.height = unit(0.32,
                "cm"), plot.margin = margin(5, 95, 5, 5))
    H <- 2.1 + 0.22 * nrow(P)
    ggsave(file.path(OUT, "R13_pharmacogene_forest.png"), g, width = 7.2, height = H, dpi = 600, bg = "white")
    tryCatch(ggsave(file.path(OUT, "R13_pharmacogene_forest.pdf"), g, width = 7.2, height = H, device = if (Sys.info()[["sysname"]] ==
        "Darwin")
        function(filename, width, height, ...) grDevices::quartz(type = "pdf", file = filename, width = width,
            height = height)
    else grDevices::cairo_pdf), error = function(e) msg("PDF skipped: ", conditionMessage(e)))
    writeLines("Figure legend (draft) - R13_pharmacogene_forest: Association of known pharmacogene variants with the candidate adverse drug reactions in FinnGen R12. Odds ratios per copy of the minor allele, which for these variants is the decreased-function allele (TPMT and NUDT15, thiopurine metabolism; NAT2, slow acetylation of sulfasalazine; CYP2C9, NSAID metabolism). Only pharmacologically pre-specified gene-outcome pairs and variants with minor allele frequency of at least 0.5% are shown; diamonds mark Bonferroni-corrected P < 0.05 across these pairs. Estimates come from population GWAS that include participants not taking the drugs, so effects are expected to be diluted.",
        file.path(OUT, "R13_figure_legend.txt"))
    msg("   figure: ", file.path(OUT, "R13_pharmacogene_forest"), ".pdf/.png")
}
if (!nrow(A)) A <- data.table(prespecified = logical(), p = numeric(), p_bonf_prespecified = numeric())
msg("Summary: Part A ", A[prespecified == TRUE, .N], " pre-specified pharmacogene tests (P < 0.05: ",
    A[prespecified == TRUE & p < 0.05, .N], ", Bonferroni < 0.05: ", A[prespecified == TRUE & p_bonf_prespecified <
        0.05, .N], ") | Part B BBJ tests: ", nrow(B))
msg("==== R13 PHARMACOGENE / BBJ DONE ====")
