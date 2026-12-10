suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
    library(jsonlite)
})
for (p in c("curl", "openxlsx", "patchwork")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
OUT <- "Final_MVMR"
CACHE <- file.path("Robustness", "R12_pathway", "cache")
dir.create(OUT, showWarnings = FALSE)
dir.create(CACHE, recursive = TRUE, showWarnings = FALSE)
msg <- function(...) message(format(Sys.time(), "[%H:%M:%S] "), ...)
safe <- function(x) gsub("[^A-Za-z0-9_.-]+", "_", x)
cached <- function(name, fun) {
    f <- file.path(CACHE, paste0(safe(name), ".rds"))
    if (file.exists(f))
        return(readRDS(f))
    v <- fun()
    saveRDS(v, f)
    v
}
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

EXPO <- data.table(ek = c("FG_CROHN1", "FG_CROHN2", "FG_NSAID", "FG_STATIN", "FG_ANTIHYP", "UKB_STATIN",
    "UKB_RAMIPRIL", "BBJ_STATIN"), label = c("Crohn medication, 1st line (FinnGen)", "Crohn medication, 2nd line (FinnGen)",
    "Paracetamol or NSAID (FinnGen)", "Statins (FinnGen)", "Antihypertensives (FinnGen)", "Statins (UK Biobank)",
    "Ramipril (UK Biobank)", "Statins (BioBank Japan)"), short = c("Crohn 1st line", "Crohn 2nd line",
    "Paracetamol/NSAID", "Statins", "Antihypertensives", "Statins", "Ramipril", "Statins"), cohort = c(rep("FinnGen",
    5), "UK Biobank", "UK Biobank", "BioBank Japan"), dir = c(rep("FinnGen_drug_ADR", 5), "UKB_drug_ADR",
    "UKB_drug_ADR", "BBJ_drug_ADR"), pat = c("^RX_CROHN_1STLINE__", "^RX_CROHN_2NDLINE__", "^RX_PARACETAMOL_NSAID__",
    "^RX_STATIN__", "^RX_ANTIHYP__", "^ukb-b-(10008|11268|18062|13664)__", "^ukb-b-11895__", "^C10AA__"))
get_snps <- function(dir, pat) {
    fs <- list.files(file.path(dir, "cache", "pairs"), pattern = pat, full.names = TRUE)
    unique(unlist(lapply(fs, function(f) {
        x <- tryCatch(readRDS(f), error = function(e) NULL)
        if (is.null(x$dat))
            return(NULL)
        d <- as.data.frame(x$dat)
        d$SNP[grepl("^rs", d$SNP)]
    })))
}
INS <- rbindlist(lapply(seq_len(nrow(EXPO)), function(i) {
    s <- get_snps(EXPO$dir[i], EXPO$pat[i])
    if (!length(s))
        return(NULL)
    data.table(ek = EXPO$ek[i], SNP = s)
}))
if (!nrow(INS)) stop("No cached instrument data found - is the working folder correct?")
for (k in EXPO$ek) msg("   ", EXPO[ek == k, label], ": ", INS[ek == k, .N], " instrument SNPs")

rest_post <- function(url, body) {
    h <- curl::new_handle()
    curl::handle_setheaders(h, `Content-Type` = "application/json", Accept = "application/json")
    curl::handle_setopt(h, postfields = toJSON(body, auto_unbox = TRUE))
    for (k in 1:6) {
        r <- tryCatch(curl::curl_fetch_memory(url, handle = h), error = function(e) NULL)
        if (!is.null(r) && r$status_code == 200) {
            x <- tryCatch(fromJSON(rawToChar(r$content), simplifyVector = FALSE), error = function(e) NULL)
            if (!is.null(x))
                return(x)
        }
        Sys.sleep(3 * k)
    }
    stop("request failed: ", url, if (!is.null(r))
        paste0(" (HTTP ", r$status_code, ")")
    else "")
}
rest_get <- function(url) {
    for (k in 1:6) {
        r <- tryCatch(curl::curl_fetch_memory(url, handle = curl::new_handle(httpheader = c(Accept = "application/json",
            `Content-Type` = "application/json"))), error = function(e) NULL)
        if (!is.null(r) && r$status_code == 200) {
            x <- tryCatch(fromJSON(rawToChar(r$content), simplifyVector = FALSE), error = function(e) NULL)
            if (!is.null(x))
                return(x)
        }
        Sys.sleep(if (!is.null(r) && r$status_code == 429)
            5
        else 2 * k)
    }
    NULL
}
snps <- unique(INS$SNP)
msg("Locating ", length(snps), " SNPs (Ensembl, GRCh38) ...")
POS <- rbindlist(lapply(split(snps, ceiling(seq_along(snps)/150)), function(ch) cached(paste("pos", ch[1],
    length(ch), ch[length(ch)], sep = "_"), function() {
    x <- rest_post("https://rest.ensembl.org/variation/homo_sapiens", list(ids = ch))
    rbindlist(lapply(names(x), function(id) {
        m <- x[[id]]$mappings
        m <- Filter(function(z) (z$assembly_name %||% "") == "GRCh38" && grepl("^([0-9]+|X)$", z$seq_region_name %||%
            ""), m)
        if (!length(m))
            return(NULL)
        data.table(SNP = id, chr = m[[1]]$seq_region_name, pos = as.numeric(m[[1]]$start))
    }))
})), fill = TRUE)
msg("   located: ", nrow(POS), " of ", length(snps))
WIN <- 1e+05
msg("Finding nearest protein-coding genes (+/- 100 kb) ...")
FAILED <- 0L
GENE <- rbindlist(lapply(seq_len(nrow(POS)), function(i) {
    p <- POS[i]
    f <- file.path(CACHE, paste0("gene_", safe(p$SNP), ".rds"))
    if (file.exists(f))
        return(readRDS(f))
    Sys.sleep(0.08)
    g <- rest_get(sprintf("https://rest.ensembl.org/overlap/region/human/%s:%d-%d?feature=gene;biotype=protein_coding;content-type=application/json",
        p$chr, as.integer(max(1, p$pos - WIN)), as.integer(p$pos + WIN)))
    if (is.null(g)) {
        FAILED <<- FAILED + 1L
        return(data.table(SNP = p$SNP, gene = NA_character_, dist = NA_real_))
    }
    res <- if (!length(g))
        data.table(SNP = p$SNP, gene = NA_character_, dist = NA_real_)
    else {
        gg <- rbindlist(lapply(g, function(z) data.table(gene = z$external_name %||% z$id, start = as.numeric(z$start),
            end = as.numeric(z$end))))
        gg[, dist := fifelse(p$pos >= start & p$pos <= end, 0, pmin(abs(p$pos - start), abs(p$pos -
            end)))]
        gg <- gg[order(dist)][1]
        data.table(SNP = p$SNP, gene = gg$gene, dist = gg$dist)
    }
    saveRDS(res, f)
    if (i%%50 == 0)
        msg("   ", i, " of ", nrow(POS), " SNPs done")
    res
}), fill = TRUE)
if (FAILED > 0) msg("   Ensembl did not answer for ", FAILED, " SNPs (server busy). They are left unmapped now; run the script again later to fill them in.")
MAP <- merge(INS, merge(POS, GENE, by = "SNP", all.x = TRUE), by = "SNP", all.x = TRUE)
msg("   SNPs mapped to a gene: ", MAP[!is.na(gene), uniqueN(SNP)], " of ", uniqueN(MAP$SNP))

gost <- function(genes, k) cached(paste0("gost_", k, "_", length(genes)), function() {
    x <- rest_post("https://biit.cs.ut.ee/gprofiler/api/gost/profile/", list(organism = "hsapiens", query = genes,
        sources = c("GO:BP", "KEGG", "REAC"), user_threshold = 0.05, significance_threshold_method = "g_SCS",
        domain_scope = "annotated", no_evidences = TRUE, all_results = FALSE))
    r <- x$result
    if (!length(r))
        return(data.table())
    rbindlist(lapply(r, function(z) data.table(term_id = z$native, term = z$name, source = z$source,
        p = z$p_value, term_size = z$term_size, query_size = z$query_size, overlap = z$intersection_size)),
        fill = TRUE)
})
EN <- rbindlist(lapply(EXPO$ek, function(k) {
    g <- unique(na.omit(MAP[ek == k, gene]))
    if (length(g) < 3) {
        msg("   ", k, ": fewer than 3 genes - skipped")
        return(NULL)
    }
    e <- tryCatch(gost(g, k), error = function(e) {
        msg("   ", k, ": g:Profiler problem - ", conditionMessage(e))
        NULL
    })
    msg("   ", EXPO[ek == k, label], ": ", length(g), " genes -> ", if (is.null(e))
        0
    else nrow(e), " enriched terms (g:SCS < 0.05)")
    if (is.null(e) || !nrow(e))
        return(NULL)
    cbind(ek = k, n_genes = length(g), e)
}), fill = TRUE)

openxlsx::write.xlsx(list(README = data.table(Item = c("Instruments", "Gene mapping", "Enrichment", "Caveat"),
    Detail = c("Drug-use instrument SNPs from the cached MR analyses (MHC excluded in FinnGen)", "Nearest protein-coding gene within 100 kb (Ensembl REST, GRCh38)",
        "g:Profiler g:GOSt, GO:BP + KEGG + Reactome, annotated-gene background, g:SCS-adjusted P < 0.05",
        "Instruments for drug use largely capture the genetics of the indication; enrichment describes the instruments, not the ADR mechanism")),
    Instruments = merge(MAP, EXPO[, .(ek, label)], by = "ek")[order(label, chr, pos)], Enrichment = if (nrow(EN)) merge(EN,
        EXPO[, .(ek, label)], by = "ek")[order(label, p)] else data.table(note = "no enriched terms")),
    file.path(OUT, "R12_pathway_enrichment.xlsx"), overwrite = TRUE)
msg("   workbook: ", file.path(OUT, "R12_pathway_enrichment.xlsx"))

PDF_DEV <- if (Sys.info()[["sysname"]] == "Darwin") function(filename, width, height, ...) grDevices::quartz(type = "pdf",
    file = filename, width = width, height = height) else function(filename, width, height, ...) grDevices::cairo_pdf(filename,
    width, height)
save2 <- function(g, name, w, h) {
    tryCatch(ggsave(file.path(OUT, paste0(name, ".pdf")), g, width = w, height = h, device = PDF_DEV),
        error = function(e) msg("PDF skipped: ", conditionMessage(e)))
    ggsave(file.path(OUT, paste0(name, ".png")), g, width = w, height = h, dpi = 600, bg = "white")
    msg("   figure: ", file.path(OUT, name), ".pdf/.png")
}
SRC_LAB <- c(`GO:BP` = "GO biological process", KEGG = "KEGG", REAC = "Reactome")
if (nrow(EN)) {
    E <- merge(EN, EXPO[, .(ek, short, cohort)], by = "ek")
    E[, `:=`(lp = -log10(p), ratio = overlap/query_size)]
    E <- E[term_size <= 1000]
    top <- unique(E[order(p)][, head(.SD, 6), by = ek]$term_id)
    T <- E[term_id %in% top]
    ord <- T[, .(best = min(p), first = ek[which.min(p)]), by = .(term_id, term, source)]
    ord[, first := factor(first, EXPO$ek)]
    ord <- ord[order(first, best)]
    if (nrow(ord) > 34)
        ord <- ord[order(best)][1:34][order(first, best)]
    T <- T[term_id %in% ord$term_id]
    wrap <- function(x, n = 46) vapply(x, function(s) paste(strwrap(s, n), collapse = "\n"), "")
    ord[, tl := paste0(wrap(term), "  ")]
    T <- merge(T, ord[, .(term_id, tl)], by = "term_id")
    T[, tl := factor(tl, rev(ord$tl))]
    T[, col := factor(paste0(short, " (", c(FinnGen = "FG", `UK Biobank` = "UKB", `BioBank Japan` = "BBJ")[cohort],
        ")"), unique(EXPO[, paste0(short, " (", c(FinnGen = "FG", `UK Biobank` = "UKB", `BioBank Japan` = "BBJ")[cohort],
        ")")]))]
    T[, source := factor(SRC_LAB[source], SRC_LAB)]
    g1 <- ggplot(T, aes(col, tl)) + geom_point(aes(size = overlap, fill = lp), shape = 21, colour = "grey20",
        stroke = 0.25) + scale_fill_gradientn(colours = c("#DCE9F5", "#7FB2DC", "#2E75B6", "#123B6D",
        "#08162B"), name = expression(-log[10] ~ italic(P)[adj])) + scale_size_area(max_size = 6.5, name = "Genes in term",
        breaks = function(l) unique(pmax(1, round(pretty(l, 4))))) + facet_grid(source ~ ., scales = "free_y",
        space = "free_y", switch = "y") + scale_x_discrete(position = "top", drop = FALSE) + labs(x = NULL,
        y = NULL) + theme_minimal(base_size = 8.5) + theme(panel.grid.major = element_line(colour = "grey92",
        linewidth = 0.3), axis.text.x.top = element_text(face = "bold", size = 7.2, colour = "black",
        angle = 40, hjust = 0, vjust = 0), axis.text.y = element_text(size = 7, colour = "grey10", lineheight = 0.85),
        strip.placement = "outside", strip.text.y.left = element_text(angle = 90, face = "bold", size = 7.5),
        strip.background = element_rect(fill = "grey95", colour = NA), panel.border = element_rect(fill = NA,
            colour = "grey80", linewidth = 0.3), legend.position = "right", legend.title = element_text(size = 7.5),
        legend.text = element_text(size = 7), plot.title = element_text(face = "bold", size = 10), plot.title.position = "plot",
        plot.caption = element_text(size = 6.5, colour = "grey35", hjust = 0), plot.caption.position = "plot",
        plot.margin = margin(30, 5, 5, 5))
    save2(g1, "R12_pathway_bubble", 7.2, max(4.5, 1.9 + 0.27 * nrow(ord) + 0.06 * sum(nchar(ord$tl) >
        48)))
}
G <- unique(merge(MAP[!is.na(gene) & !grepl("^ENSG", gene)], EXPO[, .(ek, short, cohort)], by = "ek")[,
    .(gene, col = paste0(short, " (", c(FinnGen = "FG", `UK Biobank` = "UKB", `BioBank Japan` = "BBJ")[cohort],
        ")"))])
shared <- G[, .N, by = gene][N >= 2]
if (nrow(shared)) {
    GG <- G[gene %in% shared$gene][, col := factor(col, unique(EXPO[, paste0(short, " (", c(FinnGen = "FG",
        `UK Biobank` = "UKB", `BioBank Japan` = "BBJ")[cohort], ")")]))]
    ordg <- GG[, .(n = .N, first = min(as.integer(col))), by = gene][order(first, -n, gene)]
    if (nrow(ordg) > 45)
        ordg <- ordg[order(-n)][1:45][order(first, -n, gene)]
    GG <- GG[gene %in% ordg$gene][, gene := factor(gene, rev(ordg$gene))]
    g2 <- ggplot(GG, aes(col, gene)) + geom_tile(fill = "#2E75B6", colour = "white", linewidth = 0.6,
        width = 0.92, height = 0.85) + scale_x_discrete(position = "top", drop = FALSE) + labs(x = NULL,
        y = NULL) + theme_minimal(base_size = 8.5) + theme(panel.grid = element_blank(), axis.text.x.top = element_text(face = "bold",
        size = 7.2, colour = "black", angle = 40, hjust = 0, vjust = 0), axis.text.y = element_text(face = "italic",
        size = 7, colour = "grey10"), plot.title = element_text(face = "bold", size = 10), plot.title.position = "plot",
        plot.subtitle = element_text(size = 7.5, colour = "grey35"), plot.caption = element_text(size = 6.5,
            colour = "grey35", hjust = 0), plot.caption.position = "plot", panel.border = element_rect(fill = NA,
            colour = "grey80", linewidth = 0.3), plot.margin = margin(30, 5, 5, 5))
    save2(g2, "R12_pathway_genes", 7.2, max(3.2, 1.7 + 0.16 * nrow(ordg)))
}
writeLines(c("Figure legend (draft) - R12_pathway_bubble: Biological pathways over-represented among genes nearest to the drug-use instrument SNPs. Columns are drug exposures (FG, FinnGen; UKB, UK Biobank; BBJ, BioBank Japan); rows are GO biological process, KEGG and Reactome terms (up to six strongest per exposure). Bubble area is the number of instrument genes in the term; colour is -log10 of the g:SCS-adjusted P value (all P < 0.05). Each SNP was mapped to the nearest protein-coding gene within 100 kb (Ensembl, GRCh38); enrichment used g:Profiler with annotated genes as background. Drug-use instruments largely reflect the genetics of the indication.",
    "", "Figure legend (draft) - R12_pathway_genes: Genes shared between drug-use instruments. Each filled cell marks a gene that is the nearest protein-coding gene of at least one instrument SNP for that exposure; only genes appearing in two or more exposures are shown."),
    file.path(OUT, "R12_figure_legends.txt"))
SUMM <- rbindlist(lapply(EXPO$ek, function(k) {
    e <- if (nrow(EN))
        EN[ek == k]
    else data.table()
    data.table(label = EXPO[ek == k, label], snps = INS[ek == k, .N], genes = MAP[ek == k & !is.na(gene),
        uniqueN(gene)], terms = nrow(e), top_term = if (nrow(e))
        e[which.min(p), sprintf("%s (P %.1e)", term, p)]
    else "")
}))
print(SUMM[, .(label, snps, genes, terms, top_term)])
msg("==== R12 PATHWAY ENRICHMENT DONE ====")
