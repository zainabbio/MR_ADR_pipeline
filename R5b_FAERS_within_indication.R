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


start_step("Final_MVMR")
CACHE <- file.path("Final_MVMR", "cache_R5b")
dir.create(CACHE, showWarnings = FALSE)
if (!requireNamespace("jsonlite", quietly = TRUE)) stop("Please install.packages('jsonlite')")
KEY <- Sys.getenv("OPENFDA_KEY")

enc <- function(q) {
    q <- gsub(" ", "+", q, fixed = TRUE)
    q <- gsub("\"", "%22", q, fixed = TRUE)
    gsub("'", "%27", q, fixed = TRUE)
}
api_total <- function(search = NULL) {
    u <- sprintf("https://api.fda.gov/drug/event.json?%slimit=1%s", if (is.null(search))
        ""
    else paste0("search=", enc(search), "&"), if (nzchar(KEY))
        paste0("&api_key=", KEY)
    else "")
    cached(paste("r5b", substr(safe(search %||% "ALL"), 1, 120), nchar(search %||% ""), sum(utf8ToInt(search %||%
        "")), sep = "__"), function() {
        for (k in 1:5) {
            st <- NA_integer_
            txt <- NULL
            if (requireNamespace("curl", quietly = TRUE)) {
                r <- tryCatch(curl::curl_fetch_memory(u), error = function(e) NULL)
                if (!is.null(r)) {
                  st <- r$status_code
                  txt <- rawToChar(r$content)
                }
            }
            else {
                con <- url(u)
                txt <- tryCatch(suppressWarnings(paste(readLines(con, warn = FALSE), collapse = "")),
                  error = function(e) NULL)
                close(con)
                st <- if (is.null(txt))
                  404L
                else 200L
            }
            if (identical(st, 404L))
                return(0)
            if (identical(st, 200L) && !is.null(txt))
                return(as.numeric(jsonlite::fromJSON(txt)$meta$results$total))
            Sys.sleep(3 * k)
        }
        msg("   openFDA query failed: ", u)
        NA_real_
    })
}
OR_ <- function(...) paste0("(", paste(..., sep = "", collapse = "+OR+"), ")")
drug_q <- function(g) OR_(sprintf("patient.drug.openfda.generic_name:\"%s\"", g))
event_q <- function(t) OR_(sprintf("patient.reaction.reactionmeddrapt:\"%s\"", t))
ind_q <- function(t) OR_(sprintf("patient.drug.drugindication:\"%s\"", t))
AND <- function(...) paste(Filter(Negate(is.null), list(...)), collapse = "+AND+")

EVENTS <- list(Agranulocytosis = "agranulocytosis", Anaphylaxis = c("anaphylactic shock", "anaphylactic reaction"),
    `Drug skin eruption` = c("drug eruption", "rash generalised"), Urticaria = "urticaria", Tachycardia = c("tachycardia",
        "supraventricular tachycardia"), Tinnitus = "tinnitus")
SETS <- list(IBD = list(indication = c("CROHN'S DISEASE", "COLITIS ULCERATIVE", "INFLAMMATORY BOWEL DISEASE"),
    drugs = data.table(generic = c("MESALAMINE", "SULFASALAZINE", "BALSALAZIDE", "BUDESONIDE", "AZATHIOPRINE",
        "MERCAPTOPURINE", "METHOTREXATE", "INFLIXIMAB", "ADALIMUMAB"), class = c(rep("Aminosalicylate",
        3), "Corticosteroid", rep("Thiopurine", 2), "Antimetabolite", rep("Anti-TNF biologic", 2))),
    events = c("Agranulocytosis", "Anaphylaxis", "Drug skin eruption", "Urticaria", "Tachycardia")),
    Pain = list(indication = c("PAIN", "OSTEOARTHRITIS", "BACK PAIN", "ARTHRALGIA", "HEADACHE", "MIGRAINE"),
        drugs = data.table(generic = c("IBUPROFEN", "NAPROXEN", "DICLOFENAC", "ACETAMINOPHEN"), class = c(rep("NSAID",
            3), "Paracetamol")), events = "Tinnitus"))

ror <- function(a, nD, nE, N) {
    b <- nD - a
    c <- nE - a
    d <- N - a - b - c
    if (!all(is.finite(c(a, b, c, d))) || min(a, b, c, d) <= 0)
        return(c(ROR = NA, lci = NA, uci = NA))
    r <- (a/b)/(c/d)
    se <- sqrt(1/a + 1/b + 1/c + 1/d)
    c(ROR = r, lci = exp(log(r) - 1.96 * se), uci = exp(log(r) + 1.96 * se))
}

RES <- list()
N_all <- api_total(NULL)
msg("FAERS reports in openFDA: ", format(N_all, big.mark = ","))
for (sn in names(SETS)) {
    S <- SETS[[sn]]
    IQ <- ind_q(S$indication)
    N_ind <- api_total(IQ)
    msg(sprintf("==== %s: %s reports with an indication of %s ====", sn, format(N_ind, big.mark = ","),
        paste(tolower(S$indication), collapse = ", ")))
    units <- c(lapply(seq_len(nrow(S$drugs)), function(i) list(name = S$drugs$generic[i], level = "drug",
        class = S$drugs$class[i], generics = S$drugs$generic[i])), lapply(unique(S$drugs$class), function(cl) list(name = cl,
        level = "class", class = cl, generics = S$drugs[class == cl, generic])))
    for (ev in S$events) {
        nE_all <- api_total(event_q(EVENTS[[ev]]))
        nE_ind <- api_total(AND(IQ, event_q(EVENTS[[ev]])))
        for (u in units) {
            Sys.sleep(0.25)
            DQ <- drug_q(u$generics)
            nD_all <- api_total(DQ)
            a_all <- api_total(AND(DQ, event_q(EVENTS[[ev]])))
            nD_ind <- api_total(AND(IQ, DQ))
            a_ind <- api_total(AND(IQ, DQ, event_q(EVENTS[[ev]])))
            o <- ror(a_all, nD_all, nE_all, N_all)
            w <- ror(a_ind, nD_ind, nE_ind, N_ind)
            RES[[length(RES) + 1]] <- data.table(indication_set = sn, level = u$level, drug_or_class = u$name,
                class = u$class, event = ev, reports_overall = a_all, ROR_overall = o[["ROR"]], lci_overall = o[["lci"]],
                uci_overall = o[["uci"]], reports_within = a_ind, drug_reports_within = nD_ind, ROR_within = w[["ROR"]],
                lci_within = w[["lci"]], uci_within = w[["uci"]])
        }
    }
}
R <- rbindlist(RES)
R[, signal_within := !is.na(lci_within) & lci_within > 1 & reports_within >= 3]
R[, signal_overall := !is.na(lci_overall) & lci_overall > 1 & reports_overall >= 3]
R[, verdict := fifelse(signal_overall & signal_within, "Signal persists within indication", fifelse(signal_overall &
    !signal_within, "Signal lost within indication (possible confounding by indication)", fifelse(!signal_overall &
    signal_within, "Signal only within indication", "No signal")))]
for (i in seq_len(nrow(R))) with(R[i], msg(sprintf("   %-5s %-5s %-18s %-19s overall ROR %5.2f (%5.2f-%5.2f) | within-indication ROR %5.2f (%5.2f-%5.2f), %5d reports | %s",
    indication_set, level, drug_or_class, event, ROR_overall, lci_overall, uci_overall, ROR_within, lci_within,
    uci_within, as.integer(reports_within), verdict)))

write_xlsx(list(Within_indication = R, README = data.table(Item = c("Background", "ROR_within", "ROR_overall",
    "Signal", "Class rows", "Caveats"), Detail = c("IBD: reports in which any drug had an indication of Crohn's disease, ulcerative colitis or inflammatory bowel disease. Pain: pain, osteoarthritis, back pain, arthralgia, headache or migraine.",
    "Drug (or class) versus all other drugs within the same indication background: (a/b)/(c/d) restricted to those reports.",
    "Drug versus all other FAERS reports, as in R5.", "Lower 95% CI > 1 and >= 3 reports.", "A class row pools the drugs of that class (any of them in the report) and is compared with the other drugs in the same background, i.e. the other IBD drug classes or the other analgesics.",
    "openFDA cannot tie an indication to a specific drug within a report, so the background is defined at report level. Spontaneous reports remain subject to notoriety bias and under-reporting; RORs are signal-detection measures, not risks."))),
    file.path(OUT, "R5b_FAERS_within_indication.xlsx"))
msg("Summary: ", R[signal_overall == TRUE, .N], " overall signals; ", R[signal_overall & signal_within,
    .N], " persist within indication; ", R[signal_overall & !signal_within, .N], " lost within indication; ",
    R[!signal_overall & signal_within, .N], " appear only within indication")
msg("==== R5b WITHIN-INDICATION FAERS DONE ====")
