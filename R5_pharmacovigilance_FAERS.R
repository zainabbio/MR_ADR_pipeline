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

if (!requireNamespace("jsonlite", quietly = TRUE)) stop("Please install.packages('jsonlite')")
KEY <- Sys.getenv("OPENFDA_KEY")

DRUGS <- data.table(generic = c("MESALAMINE", "SULFASALAZINE", "BALSALAZIDE", "BUDESONIDE", "AZATHIOPRINE",
    "MERCAPTOPURINE", "METHOTREXATE", "INFLIXIMAB", "ADALIMUMAB", "IBUPROFEN", "NAPROXEN", "DICLOFENAC",
    "ASPIRIN", "ACETAMINOPHEN", "ATORVASTATIN", "SIMVASTATIN", "RAMIPRIL", "LISINOPRIL"), class = c(rep("Aminosalicylate",
    3), "Corticosteroid", rep("Thiopurine", 2), "Antimetabolite", rep("Anti-TNF biologic", 2), rep("NSAID",
    4), "Paracetamol", rep("Statin", 2), rep("ACE inhibitor", 2)), genetic_signal = c(rep("Crohn's medication (FinnGen)",
    9), rep("Paracetamol/NSAIDs (FinnGen)", 5), rep("Control", 4)))
EVENTS <- list(Agranulocytosis = c("agranulocytosis"), Anaphylaxis = c("anaphylactic shock", "anaphylactic reaction"),
    `Drug skin eruption` = c("drug eruption", "rash generalised"), Urticaria = c("urticaria"), Tachycardia = c("tachycardia",
        "supraventricular tachycardia"), Tinnitus = c("tinnitus"), Cholelithiasis = c("cholelithiasis"),
    Dizziness = c("dizziness"))
LABEL_TERM <- list(Agranulocytosis = c("agranulocytosis", "neutropenia", "leukopenia", "myelosuppression",
    "pancytopenia"), Anaphylaxis = c("anaphyla*"), `Drug skin eruption` = c("rash", "eruption"), Urticaria = c("urticaria"),
    Tachycardia = c("tachycardia"), Tinnitus = c("tinnitus"), Cholelithiasis = c("cholelithiasis", "gallstone*"),
    Dizziness = c("dizziness"))
LABEL_FIELDS <- c("boxed_warning", "warnings", "warnings_and_cautions", "precautions", "adverse_reactions")

enc <- function(q) gsub("\"", "%22", gsub(" ", "+", q, fixed = TRUE), fixed = TRUE)
api_total <- function(endpoint, search = NULL) {
    u <- sprintf("https://api.fda.gov/drug/%s.json?%slimit=1%s", endpoint, if (is.null(search))
        ""
    else paste0("search=", enc(search), "&"), if (nzchar(KEY))
        paste0("&api_key=", KEY)
    else "")
    cached(paste("v2", endpoint, substr(safe(search %||% "ALL"), 1, 150), nchar(search %||% ""), sep = "__"),
        function() {
            for (k in 1:4) {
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
drug_q <- function(g) sprintf("patient.drug.openfda.generic_name:\"%s\"", g)
event_q <- function(terms) paste0("(", paste(sprintf("patient.reaction.reactionmeddrapt:\"%s\"", terms),
    collapse = "+OR+"), ")")

msg("==== FAERS disproportionality ====")
N <- api_total("event")
msg("   FAERS reports in openFDA: ", format(N, big.mark = ","))
nd <- setNames(vapply(DRUGS$generic, function(g) {
    Sys.sleep(0.3)
    api_total("event", drug_q(g))
}, 1), DRUGS$generic)
ne <- setNames(vapply(EVENTS, function(t) {
    Sys.sleep(0.3)
    api_total("event", event_q(t))
}, 1), names(EVENTS))
FA <- rbindlist(lapply(DRUGS$generic, function(g) rbindlist(lapply(names(EVENTS), function(ev) {
    Sys.sleep(0.3)
    a <- api_total("event", paste0(drug_q(g), "+AND+", event_q(EVENTS[[ev]])))
    b <- nd[[g]] - a
    c <- ne[[ev]] - a
    d <- N - a - b - c
    ror <- (a/b)/(c/d)
    se <- sqrt(1/a + 1/b + 1/c + 1/d)
    data.table(drug = g, event = ev, reports = a, drug_reports = nd[[g]], event_reports = ne[[ev]], ROR = ror,
        lci = exp(log(ror) - 1.96 * se), uci = exp(log(ror) + 1.96 * se))
}))))
FA[reports == 0, `:=`(ROR = NA, lci = NA, uci = NA)]
FA[, signal := !is.na(lci) & lci > 1 & reports >= 3]

msg("==== FDA drug labels ====")
LB <- rbindlist(lapply(DRUGS$generic, function(g) rbindlist(lapply(names(LABEL_TERM), function(ev) {
    Sys.sleep(0.3)
    ors <- paste(as.vector(outer(LABEL_FIELDS, LABEL_TERM[[ev]], paste, sep = ":")), collapse = "+OR+")
    s <- sprintf("openfda.generic_name:\"%s\"+AND+(%s)", g, ors)
    data.table(drug = g, event = ev, label_mentions = api_total("label", s) > 0)
}))))
R <- merge(FA, LB, by = c("drug", "event"), all = TRUE)
R <- merge(DRUGS[, .(drug = generic, class, genetic_signal)], R, by = "drug")
KEYPAIRS <- data.table(genetic_signal = c(rep("Crohn's medication (FinnGen)", 5), "Paracetamol/NSAIDs (FinnGen)",
    "Control", "Control"), event = c("Agranulocytosis", "Anaphylaxis", "Drug skin eruption", "Urticaria",
    "Tachycardia", "Tinnitus", "Cholelithiasis", "Dizziness"))
R[, genetic_pair := paste(genetic_signal, event) %in% paste(KEYPAIRS$genetic_signal, KEYPAIRS$event)]
for (i in which(R$genetic_pair)) msg(sprintf("   %-15s %-20s reports %6d  ROR %5.2f (%.2f-%.2f)  label: %s",
    R$drug[i], R$event[i], R$reports[i], R$ROR[i], R$lci[i], R$uci[i], if (isTRUE(R$label_mentions[i])) "yes" else "no"))
write_xlsx(list(FAERS_and_labels = R[order(-genetic_pair, genetic_signal, event, drug)], README = data.table(Item = c("Source",
    "ROR", "Signal", "Labels", "Caveats"), Detail = c(sprintf("openFDA FAERS (%s reports) and openFDA drug labels, queried %s.",
    format(N, big.mark = ","), format(Sys.Date())), "(a/b)/(c/d): a = reports with drug and event; b = drug, other events; c = event, other drugs; d = all other reports. 95% CI from the log-ROR standard error.",
    "Lower 95% CI > 1 and >= 3 reports.", "Label mentions the event in the boxed warning, warnings, warnings and precautions, precautions or adverse reactions sections of any current label for the generic name. Agranulocytosis also matched neutropenia, leukopenia, myelosuppression or pancytopenia; drug skin eruption matched rash or eruption.",
    "Spontaneous reports are subject to under-reporting, notoriety bias and confounding by indication; ROR is a signal-detection measure, not a risk estimate. FAERS cannot detect protective effects (e.g. statins and gallstones)."))),
    file.path(OUT, "R5_pharmacovigilance.xlsx"))

P <- R[!is.na(ROR)][, drug_lab := paste0(tools::toTitleCase(tolower(drug)), " (", class, ")")]
P[, drug_lab := factor(drug_lab, rev(unique(drug_lab[order(match(genetic_signal, unique(DRUGS$genetic_signal)),
    class, drug)])))]
P[, event := factor(event, names(EVENTS))][, emph := fifelse(genetic_pair, "Event matching a genetic signal",
    "Other event")]
g <- ggplot(P, aes(ROR, drug_lab)) + geom_vline(xintercept = 1, linetype = 2, linewidth = 0.3, colour = "grey50") +
    geom_errorbar(aes(xmin = pmax(lci, 0.05), xmax = pmin(uci, 200), colour = emph), width = 0, linewidth = 0.4,
        orientation = "y") + geom_point(aes(colour = emph, shape = label_mentions), size = 1.6, fill = "white") +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21), labels = c(`TRUE` = "Listed on FDA label",
        `FALSE` = "Not on label"), name = NULL, na.translate = FALSE) + scale_colour_manual(values = c(`Event matching a genetic signal` = "#C0392B",
    `Other event` = "grey55"), name = NULL) + scale_x_log10(breaks = c(0.1, 0.3, 1, 3, 10, 30, 100),
    labels = function(x) format(x, drop0trailing = TRUE)) + coord_cartesian(xlim = c(0.05, 200)) + facet_wrap(~event,
    nrow = 2) + labs(x = "Reporting odds ratio in FAERS (95% CI, log scale)", y = NULL, title = "Pharmacovigilance triangulation: FDA adverse event reports and drug labels") +
    theme_pub(7) + theme(legend.position = "bottom", panel.spacing.x = unit(3, "mm"))
save_fig(g, "R5_FAERS_ROR_labels", 7.2, 6.2)
msg("Summary: ", R[genetic_pair == TRUE & signal == TRUE, .N], " of ", R[genetic_pair == TRUE, .N], " drug-event pairs matching a genetic signal show a FAERS signal; ",
    R[genetic_pair == TRUE & label_mentions == TRUE, .N], " are listed on the FDA label")
msg("==== R5 PHARMACOVIGILANCE DONE ====")
