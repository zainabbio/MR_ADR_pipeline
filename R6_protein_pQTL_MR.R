options(warn = 1, timeout = 7200)
suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
})
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
if (!dir.exists(file.path("UKB_drug_ADR", "cache", "pairs"))) stop("Run setwd(\"/MR_ADR_pipeline\") first.")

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

HAS_COLOC <- requireNamespace("coloc", quietly = TRUE)
PPP <- "ukbppp"
if (!dir.exists(PPP)) stop("Create the folder 'ukbppp' in the pipeline folder and put the UKB-PPP files there (see the header of this script).")
GI <- gwasinfo_all()
KT <- case_K()
WIN <- 1e+05
PROT <- data.table(gene = c("ACE", "GDF15", "PCSK9"), chr = c("17", "19", "1"), dir = c(-1, 1, -1), drug = c("ACE inhibitors",
    "Metformin (GDF15)", "PCSK9 inhibitors"), control = c("ukb-b-20175", "ukb-b-19953", "ukb-d-30780_irnt"),
    control_lab = c("Systolic blood pressure", "Body mass index", "LDL cholesterol"), primary = list(c("ukb-b-5655",
        "ukb-b-20542", "ukb-b-8855"), c("ebi-a-GCST90013889", "ukb-a-559", "ebi-a-GCST90013884"), c("ebi-a-GCST90013889",
        "ukb-a-559")))
ADRS <- c("ebi-a-GCST90013889", "ukb-a-559", "ukb-b-3229", "ukb-b-11664", "ukb-b-11748", "ebi-a-GCST90013899",
    "ebi-a-GCST90013949", "ebi-a-GCST90013885", "ebi-a-GCST90013884", "ukb-b-4824", "ukb-b-5655", "ukb-b-20542",
    "ukb-a-383", "ukb-b-8855", "ukb-d-ASTHMA_MEDICATIO_COMORB", "ukb-d-PULM_MEDICATIO_COMORB")
lab_of <- function(i) sub("^Diagnoses - .*?: ", "", GI[id == i, trait][1] %||% i)

gene_pos37 <- function(g) {
    f <- file.path("UKB_drug_ADR", "cache", "drugtarget", paste0("pos_", g, ".rds"))
    if (file.exists(f))
        return(readRDS(f))
    cached(paste0("pos_", g), function() {
        j <- jsonlite::fromJSON(sprintf("https://grch37.rest.ensembl.org/lookup/symbol/homo_sapiens/%s?content-type=application/json",
            g))
        list(chr = j$seq_region_name, start = j$start, end = j$end)
    })
}
read_ppp <- function(g, chr) cached(paste0("ppp_", g), function() {
    tf <- list.files(PPP, paste0("^", g, "_.*\\.tar$"), full.names = TRUE)
    mp <- list.files(PPP, paste0("rsid_map.*chr", chr, "_.*\\.tsv\\.gz$"), full.names = TRUE)
    if (!length(tf))
        stop("no UKB-PPP tar file for ", g, " in ", PPP)
    if (!length(mp))
        stop("no rsID map for chromosome ", chr, " in ", PPP)
    inner <- utils::untar(tf[1], list = TRUE)
    inner <- inner[grepl(paste0("chr", chr, "_"), inner) & grepl("\\.gz$", inner)][1]
    td <- tempfile()
    dir.create(td)
    utils::untar(tf[1], files = inner, exdir = td)
    d <- fread(file.path(td, inner), showProgress = FALSE)
    unlink(td, recursive = TRUE)
    nm <- toupper(names(d))
    setnames(d, nm)
    need <- c("ID", "ALLELE0", "ALLELE1", "A1FREQ", "N", "BETA", "SE", "LOG10P")
    if (!all(need %in% nm))
        stop("unexpected UKB-PPP columns: ", paste(nm, collapse = ","))
    m <- fread(mp[1], showProgress = FALSE)
    setnames(m, toupper(names(m)))
    d <- merge(d[, ..need], m[, .(ID, RSID, POS19 = as.numeric(POS19))], by = "ID")
    d[, `:=`(p = 10^(-LOG10P))]
    d[, .(rsid = RSID, pos = POS19, ea = ALLELE1, nea = ALLELE0, eaf = A1FREQ, beta = BETA, se = SE,
        p, n = N)]
})
RES <- list()
INS <- list()
for (i in seq_len(nrow(PROT))) {
    pr <- PROT[i]
    gp <- gene_pos37(pr$gene)
    d <- tryCatch(read_ppp(pr$gene, pr$chr), error = function(e) {
        msg("   ", pr$gene, ": ", conditionMessage(e))
        NULL
    })
    if (is.null(d))
        next
    reg <- d[pos >= gp$start - WIN & pos <= gp$end + WIN & grepl("^rs", rsid)]
    s <- reg[p < 5e-08]
    if (!nrow(s)) {
        msg("   ", pr$gene, ": no cis-pQTL at P < 5e-8")
        next
    }
    keep <- if (nrow(s) > 1)
        retry(function() ieugwasr::ld_clump(data.frame(rsid = s$rsid, pval = s$p), clump_kb = 250, clump_r2 = 0.1,
            pop = "EUR")$rsid, "clumping")
    else s$rsid
    s <- s[rsid %in% keep][, F := (beta/se)^2][F > 10]
    ex <- format_data(as.data.frame(s), type = "exposure", snp_col = "rsid", beta_col = "beta", se_col = "se",
        effect_allele_col = "ea", other_allele_col = "nea", eaf_col = "eaf", pval_col = "p", samplesize_col = "n")
    ex$exposure <- ex$id.exposure <- pr$gene
    INS[[pr$gene]] <- data.table(gene = pr$gene, nsnp = nrow(ex), mean_F = mean(s$F), SNPs = paste(s$rsid,
        collapse = ";"))
    msg("   ", pr$gene, ": ", nrow(ex), " cis-pQTL(s), mean F = ", round(mean(s$F)))
    for (oid in unique(c(pr$control, ADRS))) {
        o <- tryCatch(get_out(ex$SNP, oid), error = function(e) NULL)
        if (is.null(o) || !nrow(o))
            next
        h <- suppressMessages(harmonise_data(ex, o, action = 2))
        h <- h[h$mr_keep, ]
        if (!nrow(h))
            next
        h$beta.exposure <- pr$dir * h$beta.exposure
        cy <- sfac(oid, KT, GI)
        h$beta.outcome <- h$beta.outcome/cy
        h$se.outcome <- h$se.outcome/cy
        r <- mr_std(h)
        isc <- oid == pr$control
        pp4 <- NA_real_
        if (HAS_COLOC && (isc || r$p < ALPHA))
            pp4 <- tryCatch(cached(paste("coloc", pr$gene, oid, sep = "__"), function() {
                b <- as.data.table(retry(function() ieugwasr::associations(sprintf("%s:%d-%d", pr$chr,
                  gp$start - WIN, gp$end + WIN), oid, proxies = 0), "coloc region"))
                m <- merge(reg[, .(rsid, b1 = beta, s1 = se, n1 = n)], b[, .(rsid, b2 = beta/cy, s2 = se/cy)],
                  by = "rsid")[!duplicated(rsid) & s1 > 0 & s2 > 0]
                if (nrow(m) < 50)
                  return(NA_real_)
                k <- KT$K[match(oid, KT$id)]
                nn <- as.numeric(GI[id == oid, sample_size][1])
                d2 <- if (is.finite(k))
                  list(beta = m$b2, varbeta = m$s2^2, snp = m$rsid, type = "cc", s = k, N = nn)
                else list(beta = m$b2, varbeta = m$s2^2, snp = m$rsid, type = "quant", sdY = 1, N = nn)
                invisible(utils::capture.output(cr <- suppressWarnings(suppressMessages(coloc::coloc.abf(list(beta = m$b1,
                  varbeta = m$s1^2, snp = m$rsid, type = "quant", sdY = 1, N = max(m$n1)), d2)))))
                cr$summary[["PP.H4.abf"]]
            }), error = function(e) NA_real_)
        RES[[length(RES) + 1]] <- cbind(data.table(gene = pr$gene, drug = pr$drug, outcome_id = oid,
            outcome = if (isc)
                pr$control_lab
            else lab_of(oid), control = isc, primary = oid %in% pr$primary[[1]]), r, data.table(PP.H4 = pp4))
        if (isc || r$p < ALPHA)
            msg("     -> ", if (isc)
                paste(pr$control_lab, "[control]")
            else lab_of(oid), ": ", if (isc)
                "beta "
            else "OR ", round(if (isc) r$b else exp(r$b), 3), ", P ", fp(r$p), if (is.finite(pp4))
                sprintf(", PP.H4 %.2f", pp4)
            else "")
    }
}
R <- rbindlist(RES, fill = TRUE)
if (!nrow(R)) stop("No protein MR result (check the files in ukbppp/).")
V <- R[control == TRUE, .(gene, valid = p < ALPHA & b < 0)]
R <- merge(R, V, by = "gene", all.x = TRUE)
R[control == FALSE, FDR_q := p.adjust(p, "BH"), by = primary]
R[, `:=`(OR = fifelse(control, NA_real_, exp(b)), lci = fifelse(control, NA_real_, exp(b - 1.96 * se)),
    uci = fifelse(control, NA_real_, exp(b + 1.96 * se)))]
write_xlsx(list(Protein_MR = R, Instruments = rbindlist(INS, fill = TRUE)), file.path(OUT, "R6_protein_pQTL_MR.xlsx"))
P <- R[control == FALSE & primary == TRUE][, lab := sprintf("%s (%s) → %s", gene, drug, outcome)][,
    lab := factor(lab, rev(unique(lab)))]
if (nrow(P)) {
    g <- ggplot(P, aes(OR, lab)) + geom_vline(xintercept = 1, linetype = 2, linewidth = 0.3, colour = "grey50") +
        geom_errorbar(aes(xmin = lci, xmax = uci), width = 0, linewidth = 0.45, orientation = "y", colour = "grey30") +
        geom_point(aes(fill = valid & p < ALPHA), shape = 22, size = 2) + scale_fill_manual(values = c(`TRUE` = "#0B4F8A",
        `FALSE` = "white"), guide = "none") + scale_x_log10() + labs(x = "OR per 1-SD drug-like change in circulating protein (95% CI)",
        y = NULL, title = "Protein-level drug-target MR (UKB-PPP cis-pQTLs)") + theme_pub()
    save_fig(g, "R6_protein_MR_forest", 7.2, 1.4 + 0.25 * nrow(P))
}
msg("Valid protein instruments (control reproduced): ", paste(V[valid == TRUE, gene], collapse = ", "))
msg("==== R6 PROTEIN MR DONE ====")
