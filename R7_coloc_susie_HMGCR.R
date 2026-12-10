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

for (p in c("coloc", "susieR", "patchwork")) if (!requireNamespace(p, quietly = TRUE)) stop("Please install.packages('",
    p, "')")
HAS_REPEL <- requireNamespace("ggrepel", quietly = TRUE)
GI <- gwasinfo_all()
GENE <- "HMGCR"
CHR <- "5"
G_START <- 74632154
G_END <- 74657929
FLANK <- 250000
REG <- c(G_START - FLANK, G_END + FLANK)
bbj_ldl <- GI[grepl("East Asian", population, ignore.case = TRUE) & grepl("^bbj-a-", id) & grepl("^LDL",
    trait, ignore.case = TRUE)][order(-as.numeric(sample_size))]$id[1]
STUDIES <- list(list(cohort = "UK Biobank", pop = "EUR", t1 = "ukb-d-30780_irnt", t1_lab = "LDL cholesterol",
    t2 = "ebi-a-GCST90013889", t2_lab = "Cholelithiasis"), list(cohort = "BioBank Japan", pop = "EAS",
    t1 = bbj_ldl, t1_lab = "LDL cholesterol", t2 = "ebi-a-GCST90018599", t2_lab = "Cholelithiasis"))
LZ_COL <- c(`0.8-1.0` = "#D43F3A", `0.6-0.8` = "#EEA236", `0.4-0.6` = "#5CB85C", `0.2-0.4` = "#46B8DA",
    `0.0-0.2` = "#357EBD", `no LD info` = "grey75")
r2_bin <- function(r2) factor(ifelse(is.na(r2), "no LD info", as.character(cut(r2, c(-0.01, 0.2, 0.4,
    0.6, 0.8, 1.01), labels = rev(names(LZ_COL)[1:5])))), levels = names(LZ_COL))
comp <- c(A = "T", T = "A", C = "G", G = "C")

genes_in_region <- cached("genes_region", function() {
    u <- sprintf("https://grch37.rest.ensembl.org/overlap/region/human/%s:%d-%d?feature=gene;content-type=application/json",
        CHR, REG[1], REG[2])
    g <- tryCatch(as.data.table(jsonlite::fromJSON(u)), error = function(e) NULL)
    if (is.null(g) || !nrow(g))
        return(data.table(name = GENE, start = G_START, end = G_END, strand = 1))
    g <- g[biotype == "protein_coding" & !is.na(external_name)]
    g[, .(name = external_name, start, end, strand)]
})

run_one <- function(S) {
    if (is.na(S$t1)) {
        msg("   ", S$cohort, ": LDL GWAS not found - skipped")
        return(NULL)
    }
    msg("==== ", S$cohort, " (", S$pop, " LD): ", S$t1_lab, " [", S$t1, "] vs ", S$t2_lab, " [", S$t2,
        "] ====")
    rg <- sprintf("%s:%d-%d", CHR, REG[1], REG[2])
    a <- cached(paste("assoc", S$t1, sep = "__"), function() as.data.table(retry(function() ieugwasr::associations(rg,
        S$t1, proxies = 0), "region LDL")))
    b <- cached(paste("assoc", S$t2, sep = "__"), function() as.data.table(retry(function() ieugwasr::associations(rg,
        S$t2, proxies = 0), "region gallstones")))
    m <- merge(a[, .(rsid, pos = as.numeric(position), ea1 = toupper(ea), nea1 = toupper(nea), eaf1 = as.numeric(eaf),
        b1 = as.numeric(beta), s1 = as.numeric(se), p1 = as.numeric(p), n1 = as.numeric(n))], b[, .(rsid,
        ea2 = toupper(ea), nea2 = toupper(nea), b2 = as.numeric(beta), s2 = as.numeric(se), p2 = as.numeric(p))],
        by = "rsid")
    m <- m[grepl("^rs", rsid) & is.finite(b1) & is.finite(b2) & s1 > 0 & s2 > 0][!duplicated(rsid)]
    m[ea2 == nea1 & nea2 == ea1, b2 := -b2]
    m <- m[(ea2 == ea1 & nea2 == nea1) | (ea2 == nea1 & nea2 == ea1)]
    m <- m[!(ea1 == comp[nea1] & !is.na(eaf1) & eaf1 > 0.4 & eaf1 < 0.6)]
    m <- m[is.na(eaf1) | (eaf1 > 0.01 & eaf1 < 0.99)]
    full <- copy(m)[order(pos)]
    m <- m[order(pmin(p1, p2))][seq_len(min(.N, 500))][order(pos)]
    msg("   ", nrow(m), " shared variants (max 500, most significant kept)")
    L <- cached(paste("ld", S$pop, nrow(m), substr(safe(paste(m$rsid, collapse = "")), 1, 40), sep = "__"),
        function() retry(function() ieugwasr::ld_matrix(m$rsid, with_alleles = TRUE, pop = S$pop), "LD matrix"))
    nm <- do.call(rbind, strsplit(rownames(L), "_"))
    ref <- data.table(rsid = nm[, 1], A1 = nm[, 2], A2 = nm[, 3], idx = seq_len(nrow(nm)))
    m <- merge(m, ref, by = "rsid")
    m[ea1 == A2 & nea1 == A1, `:=`(b1 = -b1, b2 = -b2, eaf1 = 1 - eaf1, ea1 = A1, nea1 = A2)]
    m <- m[ea1 == A1 & nea1 == A2][order(pos)]
    R <- L[m$idx, m$idx, drop = FALSE]
    rownames(R) <- colnames(R) <- m$rsid
    msg("   ", nrow(m), " variants aligned to the ", S$pop, " LD panel")
    N1 <- max(m$n1, na.rm = TRUE)
    if (!is.finite(N1))
        N1 <- as.numeric(GI[id == S$t1, sample_size][1])
    g2 <- GI[id == S$t2]
    N2 <- as.numeric(g2$sample_size[1])
    K2 <- as.numeric(g2$ncase[1])/(as.numeric(g2$ncase[1]) + as.numeric(g2$ncontrol[1]))
    D1 <- list(beta = m$b1, varbeta = m$s1^2, snp = m$rsid, position = m$pos, type = "quant", sdY = 1,
        N = N1, LD = R)
    D2 <- list(beta = m$b2, varbeta = m$s2^2, snp = m$rsid, position = m$pos, type = "cc", s = if (is.finite(K2)) K2 else 0.1,
        N = N2, LD = R)
    abf <- suppressWarnings(suppressMessages({
        invisible(utils::capture.output(x <- coloc::coloc.abf(D1, D2)))
        x
    }))
    S1 <- tryCatch(suppressWarnings(suppressMessages(coloc::runsusie(D1, repeat_until_convergence = FALSE,
        maxit = 1000))), error = function(e) {
        msg("   SuSiE LDL: ", conditionMessage(e))
        NULL
    })
    S2 <- tryCatch(suppressWarnings(suppressMessages(coloc::runsusie(D2, repeat_until_convergence = FALSE,
        maxit = 1000))), error = function(e) {
        msg("   SuSiE gallstones: ", conditionMessage(e))
        NULL
    })
    ncs <- function(s) if (is.null(s) || is.null(s$sets$cs))
        0L
    else length(s$sets$cs)
    msg("   SuSiE credible sets: LDL ", ncs(S1), ", cholelithiasis ", ncs(S2))
    cs <- NULL
    if (ncs(S1) > 0 && ncs(S2) > 0)
        cs <- as.data.table(suppressMessages(coloc::coloc.susie(S1, S2))$summary)
    msg(sprintf("   coloc.abf: PP.H3 = %.2f, PP.H4 = %.2f", abf$summary[["PP.H3.abf"]], abf$summary[["PP.H4.abf"]]))
    if (!is.null(cs) && nrow(cs))
        for (i in seq_len(nrow(cs))) msg(sprintf("   coloc.susie %s x %s: PP.H3 = %.2f, PP.H4 = %.2f",
            cs$hit1[i], cs$hit2[i], cs$PP.H3.abf[i], cs$PP.H4.abf[i]))
    else msg("   coloc.susie: not estimable (no credible set for one trait) - coloc.abf is reported")
    pip <- function(s) if (is.null(s))
        rep(NA_real_, nrow(m))
    else as.numeric(susieR::susie_get_pip(s))[match(m$rsid, names(susieR::susie_get_pip(s)) %||% m$rsid)]
    csm <- function(s) {
        v <- rep(NA_character_, nrow(m))
        if (ncs(s))
            for (k in seq_along(s$sets$cs)) v[s$sets$cs[[k]]] <- paste0("CS", k)
        v
    }
    m[, `:=`(pip1 = pip(S1), pip2 = pip(S2), cs1 = csm(S1), cs2 = csm(S2), z1 = b1/s1, z2 = b2/s2)]
    lead <- m[which.min(p1), rsid]
    m[, r2 := R[lead, rsid]^2]
    others <- setdiff(full$rsid, lead)
    chunks <- split(others, ceiling(seq_along(others)/499))
    r2all <- rbindlist(lapply(seq_along(chunks), function(k) cached(paste("ldlead", S$pop, lead, k, length(chunks),
        length(others), sep = "__"), function() {
        L2 <- tryCatch(retry(function() ieugwasr::ld_matrix(c(lead, chunks[[k]]), with_alleles = FALSE,
            pop = S$pop), "LD with lead"), error = function(e) NULL)
        if (is.null(L2) || !lead %in% rownames(L2))
            return(data.table(rsid = character(), r2 = numeric()))
        data.table(rsid = colnames(L2), r2 = as.numeric(L2[lead, ])^2)
    })))
    full <- merge(full, r2all[!duplicated(rsid)], by = "rsid", all.x = TRUE)[rsid == lead, r2 := 1]
    full <- merge(full, m[, .(rsid, b1a = b1, b2a = b2, pip1, pip2, cs1, cs2)], by = "rsid", all.x = TRUE)
    full[!is.na(b1a), `:=`(b1 = b1a, b2 = b2a)][, `:=`(b1a = NULL, b2a = NULL, z1 = b1/s1, z2 = b2/s2)]
    msg("   regional plot: ", nrow(full), " variants (", full[!is.na(r2), .N], " with LD to the lead)")
    list(S = S, m = m, full = full[order(pos)], lead = lead, abf = abf$summary, cs = cs, ncs = c(ncs(S1),
        ncs(S2)))
}

plot_one <- function(o) {
    S <- o$S
    d0 <- copy(o$full %||% o$m)
    d0[, bin := r2_bin(r2)][, mb := pos/1e+06]
    lead <- o$lead
    xl <- REG/1e+06
    GW <- -log10(5e-08)
    axis_off <- theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line.x = element_blank())
    manh <- function(pcol, title, cscol, tag) {
        d <- copy(d0)[, lp := -log10(get(pcol))][order(-as.integer(bin))]
        top <- max(d$lp, na.rm = TRUE)
        yl <- c(0, max(top * 1.14, 3))
        g <- ggplot(d, aes(mb, lp)) + {
            if (top >= GW * 0.8)
                geom_hline(yintercept = GW, linetype = 2, linewidth = 0.25, colour = "grey50")
        } + annotate("rect", xmin = G_START/1e+06, xmax = G_END/1e+06, ymin = -Inf, ymax = Inf, fill = "#C0392B",
            alpha = 0.05) + geom_point(aes(fill = bin), shape = 21, size = 1.35, stroke = 0.12, colour = "grey25",
            alpha = 0.95) + geom_point(data = d[!is.na(get(cscol))], shape = 21, size = 2.6, stroke = 0.55,
            colour = "black", fill = NA) + geom_point(data = d[rsid == lead], shape = 23, size = 3.2,
            fill = "#9632B8", colour = "black", stroke = 0.45) + scale_fill_manual(values = LZ_COL, drop = TRUE,
            name = expression(italic(r)^2 ~ "with lead")) + scale_x_continuous(limits = xl, expand = c(0.004,
            0)) + scale_y_continuous(limits = yl, expand = c(0, 0)) + labs(x = NULL, y = expression(-log[10] ~
            italic(P)), title = title, tag = tag) + theme_pub(7) + axis_off + theme(panel.grid.major.y = element_line(colour = "grey93",
            linewidth = 0.25), legend.key.size = unit(0.32, "cm"))
        lab <- d[rsid == lead]
        if (HAS_REPEL)
            g + ggrepel::geom_label_repel(data = lab, aes(label = rsid), size = 2.2, label.size = 0.15,
                label.padding = 0.12, nudge_x = -0.06, nudge_y = top * 0.05, segment.size = 0.25, min.segment.length = 0,
                seed = 1)
        else g + geom_text(data = lab, aes(label = rsid), size = 2.2, vjust = -1.2)
    }
    pa <- manh("p1", sprintf("%s (%s)", S$t1_lab, S$cohort), "cs1", "a")
    pb <- manh("p2", sprintf("%s (%s)", S$t2_lab, S$cohort), "cs2", "b")
    pp <- melt(d0[, .(mb, rsid, `LDL cholesterol` = pip1, Cholelithiasis = pip2)], id.vars = c("mb",
        "rsid"), variable.name = "trait", value.name = "PIP")
    pp <- pp[!is.na(PIP)][, keep := any(PIP > 0.05), by = trait][keep == TRUE]
    pc <- ggplot(pp, aes(mb, PIP, colour = trait)) + geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey70") +
        geom_segment(data = pp[PIP > 0.01], aes(xend = mb, yend = 0), linewidth = 0.35) + geom_point(data = pp[PIP >
        0.01], size = 1.3) + scale_colour_manual(values = c(`LDL cholesterol` = "#1F4E79", Cholelithiasis = "#C0392B"),
        name = "SuSiE PIP", drop = TRUE) + scale_x_continuous(limits = xl, expand = c(0.004, 0)) + scale_y_continuous(limits = c(0,
        1.18), breaks = c(0, 0.5, 1), expand = c(0, 0)) + labs(x = NULL, y = "PIP", tag = "c") + theme_pub(7) +
        axis_off + theme(legend.key.size = unit(0.3, "cm"))
    if (HAS_REPEL && nrow(pp[PIP > 0.5]))
        pc <- pc + ggrepel::geom_text_repel(data = pp[PIP > 0.5], aes(label = rsid), size = 2, nudge_y = 0.12,
            segment.size = 0.2, show.legend = FALSE, seed = 1)
    if (!nrow(pp))
        pc <- pc + annotate("text", x = mean(xl), y = 0.5, label = "No SuSiE credible set", size = 2.4,
            colour = "grey40")
    gn <- copy(genes_in_region)[, `:=`(s = pmax(start, REG[1])/1e+06, e = pmin(end, REG[2])/1e+06)][order(s)]
    gn[, row := {
        r <- integer(.N)
        ends <- numeric()
        for (k in seq_len(.N)) {
            j <- which(ends < s[k] - 0.03)[1]
            if (is.na(j)) {
                ends <- c(ends, e[k])
                j <- length(ends)
            }
            else ends[j] <- e[k]
            r[k] <- j
        }
        r
    }]
    gn[, lx := pmin(pmax((s + e)/2, xl[1] + 0.03), xl[2] - 0.03)]
    pd <- ggplot(gn) + geom_segment(data = gn[strand > 0], aes(x = s, xend = e, y = -row, yend = -row,
        colour = name == GENE), linewidth = 1.4, arrow = arrow(length = unit(0.045, "inches"), type = "closed")) +
        geom_segment(data = gn[strand < 0], aes(x = e, xend = s, y = -row, yend = -row, colour = name ==
            GENE), linewidth = 1.4, arrow = arrow(length = unit(0.045, "inches"), type = "closed")) +
        geom_text(aes(x = lx, y = -row - 0.48, label = name, fontface = ifelse(name == GENE, "bold.italic",
            "italic")), size = 2.2) + scale_colour_manual(values = c(`TRUE` = "#C0392B", `FALSE` = "grey40"),
        guide = "none") + scale_x_continuous(limits = xl, expand = c(0.004, 0)) + scale_y_continuous(expand = expansion(add = 0.7)) +
        coord_cartesian(clip = "off") + labs(x = sprintf("Chromosome %s position (Mb, GRCh37)", CHR),
        y = NULL, tag = "d") + theme_pub(7) + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.line.y = element_blank())
    pe <- ggplot(d0[order(-as.integer(bin))], aes(z1, z2)) + geom_hline(yintercept = 0, linewidth = 0.2,
        colour = "grey70") + geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey70") + geom_point(aes(fill = bin),
        shape = 21, size = 1.35, stroke = 0.12, colour = "grey25") + geom_point(data = d0[rsid == lead],
        shape = 23, size = 3.2, fill = "#9632B8", colour = "black", stroke = 0.45) + scale_fill_manual(values = LZ_COL,
        drop = TRUE, guide = "none") + labs(x = sprintf("z-score, %s", S$t1_lab), y = sprintf("z-score, %s",
        S$t2_lab), tag = "e") + theme_pub(7)
    pr <- data.table(method = "coloc.abf", H = paste0("H", 0:4), PP = as.numeric(o$abf[paste0("PP.H",
        0:4, ".abf")]))
    if (!is.null(o$cs) && nrow(o$cs)) {
        best <- o$cs[which.max(PP.H4.abf)]
        pr <- rbind(pr, data.table(method = "coloc.susie (best credible-set pair)", H = paste0("H", 0:4),
            PP = as.numeric(best[, paste0("PP.H", 0:4, ".abf"), with = FALSE])))
    }
    pf <- ggplot(pr, aes(H, PP, fill = H)) + geom_col(width = 0.68) + geom_text(aes(label = sprintf("%.2f",
        PP)), vjust = -0.35, size = 2.1) + facet_wrap(~method, ncol = 1) + scale_fill_manual(values = c(H0 = "grey80",
        H1 = "#1F4E79", H2 = "#C0392B", H3 = "grey55", H4 = "#9632B8"), guide = "none") + scale_y_continuous(limits = c(0,
        1.13), breaks = c(0, 0.5, 1), expand = c(0, 0)) + labs(x = NULL, y = "Posterior probability",
        tag = "f") + theme_pub(7)
    design <- "AE\nBE\nCF\nDF"
    patchwork::wrap_plots(A = pa, B = pb, C = pc, D = pd, E = pe, F = pf, design = design, widths = c(2.4,
        1), heights = c(1.2, 1, 0.45, 0.55), guides = "collect") + patchwork::plot_annotation(title = sprintf("%s locus: LDL cholesterol and cholelithiasis (%s)",
        GENE, S$cohort), subtitle = sprintf("%d variants; colour = LD (r²) with the lead LDL variant %s (%s, 1000 Genomes)\nrings = SuSiE credible-set variants; shaded band = %s gene body",
        nrow(d0), lead, S$pop, GENE), caption = "H0 no association; H1 LDL only; H2 cholelithiasis only; H3 two distinct variants; H4 one shared variant",
        theme = theme(plot.title = element_text(size = 9, face = "bold"), plot.subtitle = element_text(size = 6.8,
            colour = "grey25"), plot.caption = element_text(size = 6.3, colour = "grey35")))
}

OUTS <- list()
for (S in STUDIES) {
    o <- tryCatch(run_one(S), error = function(e) {
        msg("   PROBLEM ", S$cohort, ": ", conditionMessage(e))
        NULL
    })
    if (is.null(o))
        next
    OUTS[[S$cohort]] <- o
    save_fig(plot_one(o), paste0("R7_coloc_susie_HMGCR_", gsub(" ", "_", S$cohort)), 7.2, 7.4)
}
if (!length(OUTS)) stop("No region could be analysed.")
SUMM <- rbindlist(lapply(OUTS, function(o) {
    base <- data.table(cohort = o$S$cohort, LD = o$S$pop, variants = nrow(o$m), lead_LDL = o$lead, CS_LDL = o$ncs[1],
        CS_gallstones = o$ncs[2], abf_PP.H3 = o$abf[["PP.H3.abf"]], abf_PP.H4 = o$abf[["PP.H4.abf"]])
    if (!is.null(o$cs) && nrow(o$cs))
        cbind(base, o$cs[, .(susie_hit_LDL = hit1, susie_hit_gallstones = hit2, susie_PP.H3 = PP.H3.abf,
            susie_PP.H4 = PP.H4.abf)])
    else base
}), fill = TRUE)
write_xlsx(c(list(Summary = SUMM), lapply(OUTS, function(o) o$m[, .(rsid, pos, ea = ea1, nea = nea1,
    eaf = eaf1, beta_LDL = b1, se_LDL = s1, p_LDL = p1, beta_gallstones = b2, se_gallstones = s2, p_gallstones = p2,
    r2_with_lead = r2, PIP_LDL = pip1, PIP_gallstones = pip2, CS_LDL = cs1, CS_gallstones = cs2)])),
    file.path(OUT, "R7_coloc_susie_HMGCR.xlsx"))
msg("==== R7 COLOC-SuSiE DONE ====")
