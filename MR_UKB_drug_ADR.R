options(error = NULL, warn = 1, timeout = 3600)
suppressPackageStartupMessages({
    library(TwoSampleMR)
    library(ieugwasr)
    library(data.table)
    library(ggplot2)
    library(patchwork)
    library(openxlsx)
})
HAS_PRESSO <- requireNamespace("MRPRESSO", quietly = TRUE)
HAS_REPEL <- requireNamespace("ggrepel", quietly = TRUE)

S <- list(catalog = "MR_ADR_final_catalog.xlsx", out = "UKB_drug_ADR", p1 = 5e-08, p_fallback = 5e-06,
    r2 = 0.001, kb = 10000, F_min = 10, min_snps = 5, proxies = TRUE, rsq = 0.8, alpha = 0.05, presso_nboot = 5000,
    outlier_rounds = 2, seed = 2026, reuse_pipeline_cache = TRUE)

D <- list(root = S$out, instr = file.path(S$out, "cache", "instruments"), outc = file.path(S$out, "cache",
    "outcomes"), pairs = file.path(S$out, "cache", "pairs"), fig = file.path(S$out, "figures"), figp = file.path(S$out,
    "figures", "pairs"), tab = file.path(S$out, "tables"))
for (d in D) dir.create(d, recursive = TRUE, showWarnings = FALSE)

LOGF <- file.path(S$out, sprintf("log_%s.txt", format(Sys.time(), "%Y%m%d_%H%M")))
L <- function(...) {
    m <- sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...))
    message(m)
    cat(m, "\n", file = LOGF, append = TRUE)
}
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || all(is.na(a))) b else a
fp <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.001, formatC(p, format = "e", digits = 2), formatC(p,
    format = "f", digits = 3)))
fn <- function(x, d = 3) ifelse(is.na(x), "NA", formatC(x, format = "f", digits = d))
safe <- function(x) gsub("[^A-Za-z0-9_.-]+", "_", x)
PROBLEMS <- list()
problem <- function(step, item, msg) {
    PROBLEMS[[length(PROBLEMS) + 1]] <<- data.table(step = step, item = item, problem = substr(msg, 1,
        300))
    L("   PROBLEM [", step, "] ", item, ": ", substr(msg, 1, 200))
}
MY_TOKEN <- ""
if (nzchar(MY_TOKEN)) Sys.setenv(OPENGWAS_JWT = MY_TOKEN)
if (!nzchar(Sys.getenv("OPENGWAS_JWT")) || Sys.getenv("OPENGWAS_JWT") == "your_token_here") stop("No OpenGWAS token set. Paste your token into MY_TOKEN near the top of this file, save, and source it again.")
L("Token length: ", nchar(Sys.getenv("OPENGWAS_JWT")), " characters.")
chk <- tryCatch({
    ieugwasr::user()
    "ok"
}, error = function(e) conditionMessage(e))
if (identical(chk, "ok")) {
    L("OpenGWAS token OK.")
} else if (grepl("401|403|unauthori[sz]ed|expired|invalid", chk, ignore.case = TRUE)) {
    stop("OpenGWAS says the token is not valid: ", chk, "\nMake a new token at https://api.opengwas.io, paste it into MY_TOKEN, and run again.")
} else {
    L("WARNING: token check could not reach OpenGWAS (", substr(chk, 1, 200), "). Continuing; downloads will retry automatically.")
}
L("MR-PRESSO available: ", HAS_PRESSO)

retry <- function(fun, what, waits = c(30, 90, 180, 300, 600)) {
    for (k in 0:length(waits)) {
        r <- tryCatch(list(ok = TRUE, v = fun()), error = function(e) list(ok = FALSE, e = conditionMessage(e)))
        if (r$ok)
            return(r$v)
        if (grepl("401|403|unauthori[sz]ed|token|jwt", r$e, ignore.case = TRUE))
            stop("TOKEN problem (expired or invalid). Make a new token at https://api.opengwas.io, ",
                "set it with Sys.setenv(OPENGWAS_JWT = ...), and run again. Details: ", r$e)
        if (k == length(waits))
            stop(r$e)
        L("   ", what, ": server/connection problem - waiting ", waits[k + 1], " s (retry ", k + 1, "/",
            length(waits), ")")
        Sys.sleep(waits[k + 1])
    }
}

DRUGS <- data.table(id = c("ukb-b-17918", "ukb-b-18799", "ukb-b-12301", "ukb-b-9971", "ukb-b-14609",
    "ukb-b-8602", "ukb-b-15445", "ukb-b-11268", "ukb-b-10008", "ukb-b-18062", "ukb-b-13664", "ukb-b-6474",
    "ukb-b-8755", "ukb-b-13248", "ukb-b-9207", "ukb-b-11632", "ukb-b-12095", "ukb-b-11895", "ukb-b-12209",
    "ukb-b-15895", "ukb-b-8147"), name = c("Levothyroxine sodium", "Bendroflumethiazide", "Salbutamol",
    "Thyroxine product", "Metformin", "Gliclazide", "Insulin product", "Simvastatin", "Atorvastatin",
    "Lipitor", "Rosuvastatin", "Ezetimibe", "Aspirin", "Warfarin", "Amlodipine", "Atenolol", "Lisinopril",
    "Ramipril", "Methotrexate", "Allopurinol", "Paracetamol"))
ADRS <- data.table(id = c("ebi-a-GCST90013889", "ukb-a-559", "ukb-b-3229", "ukb-b-11664", "ukb-b-11748",
    "ebi-a-GCST90013899", "ebi-a-GCST90013949", "ebi-a-GCST90013885", "ebi-a-GCST90013884", "ukb-b-4824",
    "ukb-b-5655", "ukb-b-20542", "ukb-a-383", "ukb-b-8855", "ukb-d-ASTHMA_MEDICATIO_COMORB", "ukb-d-PULM_MEDICATIO_COMORB"),
    name = c("Cholelithiasis (gall stones)", "Cholelithiasis", "Agranulocytosis", "Bradycardia", "Supraventricular tachycardia",
        "Allergy/hypersensitivity/anaphylaxis", "Allergy/hypersensitivity/anaphylaxis", "Psoriasis",
        "Insomnia", "Noninfective gastroenteritis and colitis", "Dizziness", "Dizziness and giddiness (ICD10 R42)",
        "Continuous tinnitus", "Hypotension", "Medication-related adverse effects (asthma)", "Medication-related adverse effects (asthma/COPD)"))
if (file.exists(S$catalog)) {
    cat0 <- as.data.table(read.xlsx(S$catalog, sheet = "Catalog_all"))
    d0 <- unique(cat0[arm == "UKB" & module == "drug", .(id, name = trait)], by = "id")
    a0 <- unique(cat0[arm == "UKB" & module == "ADR", .(id, name = trait)], by = "id")
    if (nrow(d0))
        DRUGS <- d0
    if (nrow(a0))
        ADRS <- a0
    L("Drug/ADR lists read from ", S$catalog)
} else L("Catalog file not found in ", getwd(), " - using the built-in UKB drug/ADR lists.")
dupn <- duplicated(ADRS$name) | duplicated(ADRS$name, fromLast = TRUE)
ADRS[dupn, name := paste0(name, " (", id, ")")]
L("UK Biobank: ", nrow(DRUGS), " drugs x ", nrow(ADRS), " ADR outcomes = ", nrow(DRUGS) * nrow(ADRS),
    " pairs")

get_instr <- function(id, name) {
    f <- file.path(D$instr, paste0(safe(id), ".rds"))
    if (file.exists(f))
        return(readRDS(f))
    info <- function(n1, thr, d) data.table(drug = name, id = id, snps_at_5e8 = n1, threshold_used = thr,
        snps_final = if (is.null(d))
            0L
        else nrow(d), mean_F = if (is.null(d) || !nrow(d))
            NA_real_
        else mean(d$Fstat), min_F = if (is.null(d) || !nrow(d))
            NA_real_
        else min(d$Fstat))
    pf <- file.path("cache", "instruments", paste0("UKB__", safe(id), ".rds"))
    if (S$reuse_pipeline_cache && file.exists(pf)) {
        x <- readRDS(pf)
        if (!is.null(x$dat) && nrow(x$dat)) {
            d <- as.data.frame(x$dat)
            d$Fstat <- (d$beta.exposure/d$se.exposure)^2
            d$exposure <- name
            d$id.exposure <- id
            res <- list(dat = d, info = info(x$summary$n_p5e8 %||% NA, x$summary$threshold_used %||%
                NA, d))
            res$info[, eligible := snps_final >= S$min_snps]
            saveRDS(res, f)
            return(res)
        }
    }
    pick <- function(p) {
        d <- retry(function() extract_instruments(outcomes = id, p1 = p, p2 = p, r2 = S$r2, kb = S$kb,
            clump = TRUE), paste("instruments", name))
        if (is.null(d) || !nrow(d))
            return(NULL)
        d <- as.data.frame(d)
        d$Fstat <- (d$beta.exposure/d$se.exposure)^2
        d[d$Fstat > S$F_min, , drop = FALSE]
    }
    d <- pick(S$p1)
    thr <- S$p1
    n1 <- if (is.null(d))
        0L
    else nrow(d)
    if (n1 < S$min_snps) {
        d2 <- pick(S$p_fallback)
        if (!is.null(d2) && nrow(d2) > n1) {
            d <- d2
            thr <- S$p_fallback
        }
    }
    if (!is.null(d) && nrow(d)) {
        d$exposure <- name
        d$id.exposure <- id
    }
    res <- list(dat = if (!is.null(d) && nrow(d) >= S$min_snps) d else NULL, info = info(n1, thr, d))
    res$info[, eligible := snps_final >= S$min_snps]
    saveRDS(res, f)
    res
}

L("==== STEP 1/5: instruments for ", nrow(DRUGS), " drugs ====")
INS <- list()
for (i in seq_len(nrow(DRUGS))) {
    x <- tryCatch(get_instr(DRUGS$id[i], DRUGS$name[i]), error = function(e) {
        problem("instruments", DRUGS$name[i], conditionMessage(e))
        NULL
    })
    if (!is.null(x)) {
        INS[[DRUGS$id[i]]] <- x
        L("  ", DRUGS$name[i], ": ", x$info$snps_final, " SNPs (p<", x$info$threshold_used, ")", if (x$info$eligible)
            ""
        else "  -> NOT eligible (<5)")
    }
}
INSTR <- rbindlist(lapply(INS, `[[`, "info"), fill = TRUE)
ok_drugs <- names(INS)[vapply(INS, function(x) !is.null(x$dat), logical(1))]
L("Eligible drugs (>= ", S$min_snps, " SNPs): ", length(ok_drugs), "/", nrow(DRUGS))
fwrite(INSTR, file.path(D$tab, "instrument_check.csv"))

if (!length(ok_drugs)) stop("No drug has >= ", S$min_snps, " instruments yet (see messages above). Run this file again to retry.")
ALL_SNPS <- unique(unlist(lapply(INS[ok_drugs], function(x) x$dat$SNP)))
get_out <- function(id, name) {
    f <- file.path(D$outc, paste0(safe(id), ".rds"))
    if (file.exists(f)) {
        x <- readRDS(f)
        if (all(ALL_SNPS %in% x$snps))
            return(x$dat)
    }
    pf <- file.path("cache", "outcomes", paste0("UKB__", safe(id), ".rds"))
    if (S$reuse_pipeline_cache && file.exists(pf)) {
        x <- readRDS(pf)
        if (!is.null(x$dat) && all(ALL_SNPS %in% x$snps_queried)) {
            d <- as.data.frame(x$dat)
            d <- d[d$SNP %in% ALL_SNPS, , drop = FALSE]
            d$outcome <- name
            d$id.outcome <- id
            saveRDS(list(dat = d, snps = ALL_SNPS), f)
            return(d)
        }
    }
    d <- retry(function() extract_outcome_data(snps = ALL_SNPS, outcomes = id, proxies = S$proxies, rsq = S$rsq),
        paste("outcome", name))
    if (is.null(d) || !nrow(d))
        stop("server returned no data for this outcome")
    d <- as.data.frame(d)
    d$outcome <- name
    d$id.outcome <- id
    saveRDS(list(dat = d, snps = ALL_SNPS), f)
    d
}

L("==== STEP 2/5: outcome data for ", nrow(ADRS), " ADRs (", length(ALL_SNPS), " SNPs each) ====")
OUT <- list()
for (j in seq_len(nrow(ADRS))) {
    d <- tryCatch(get_out(ADRS$id[j], ADRS$name[j]), error = function(e) {
        problem("outcome data", ADRS$name[j], conditionMessage(e))
        NULL
    })
    if (!is.null(d)) {
        OUT[[ADRS$id[j]]] <- d
        L("  ", ADRS$name[j], ": ", nrow(d), " SNPs found")
    }
}

radial_outliers <- function(dat) {
    bx <- dat$beta.exposure
    ratio <- dat$beta.outcome/bx
    w <- bx^2/dat$se.outcome^2
    q <- w * (ratio - sum(w * ratio)/sum(w))^2
    dat$SNP[pchisq(q, 1, lower.tail = FALSE) < S$alpha/nrow(dat)]
}
run_presso <- function(dat) {
    if (!HAS_PRESSO || nrow(dat) < 4)
        return(NULL)
    set.seed(S$seed)
    r <- tryCatch(suppressWarnings(MRPRESSO::mr_presso(BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure",
        SdOutcome = "se.outcome", SdExposure = "se.exposure", OUTLIERtest = TRUE, DISTORTIONtest = TRUE,
        data = dat, NbDistribution = max(S$presso_nboot, ceiling(nrow(dat)/S$alpha) + 100), SignifThreshold = S$alpha)),
        error = function(e) NULL)
    if (is.null(r))
        return(NULL)
    gl <- r$`MR-PRESSO results`$`Global Test`
    gp <- suppressWarnings(as.numeric(sub("<", "", gl$Pvalue)))
    idx <- tryCatch(r$`MR-PRESSO results`$`Distortion Test`$`Outliers Indices`, error = function(e) NULL)
    if (is.null(idx) || is.character(idx))
        idx <- integer()
    list(global_p = gp, corr_b = r$`Main MR results`$`Causal Estimate`[2], corr_p = r$`Main MR results`$`P-value`[2],
        outliers = if (length(idx) && isTRUE(gp < S$alpha)) dat$SNP[idx] else character())
}
steiger <- function(dat) {
    nx <- dat$samplesize.exposure
    ny <- dat$samplesize.outcome
    if (is.null(nx) || is.null(ny) || all(is.na(nx)) || all(is.na(ny)))
        return(c(correct = NA, p = NA))
    nx[is.na(nx)] <- median(nx, na.rm = TRUE)
    ny[is.na(ny)] <- median(ny, na.rm = TRUE)
    r2 <- function(b, se, n) {
        f <- (b/se)^2
        f/(n - 2 + f)
    }
    rx <- sum(r2(dat$beta.exposure, dat$se.exposure, nx))
    ry <- sum(r2(dat$beta.outcome, dat$se.outcome, ny))
    z <- (atanh(sqrt(rx)) - atanh(sqrt(ry)))/sqrt(1/(mean(nx) - 3) + 1/(mean(ny) - 3))
    c(correct = rx > ry, p = 2 * pnorm(-abs(z)))
}
isq_gx <- function(dat) {
    b <- abs(dat$beta.exposure)
    w <- 1/dat$se.exposure^2
    k <- length(b)
    if (k < 3)
        return(NA_real_)
    Q <- sum(w * (b - sum(w * b)/sum(w))^2)
    max(0, (Q - (k - 1))/Q)
}
analyse <- function(dat) {
    mr <- suppressMessages(mr(dat, method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median",
        "mr_weighted_mode", "mr_simple_mode")))
    het <- tryCatch(suppressMessages(mr_heterogeneity(dat)), error = function(e) NULL)
    ple <- tryCatch(suppressMessages(mr_pleiotropy_test(dat)), error = function(e) NULL)
    ivw <- mr[mr$method == "Inverse variance weighted", ]
    qv <- if (!is.null(het))
        het[het$method == "Inverse variance weighted", ]
    else NULL
    Qp <- qv$Q_pval %||% NA
    pres <- if (isTRUE(Qp < S$alpha) || isTRUE(ivw$pval < S$alpha))
        run_presso(dat)
    else NULL
    st <- steiger(dat)
    list(mr = mr, het = het, ple = ple, presso = pres, nsnp = nrow(dat), b = ivw$b %||% NA, se = ivw$se %||%
        NA, p = ivw$pval %||% NA, Q = qv$Q %||% NA, Qp = Qp, I2 = if (!is.null(qv) && nrow(qv) && qv$Q >
        0) max(0, (qv$Q - qv$Q_df)/qv$Q) else NA, egg_int = ple$egger_intercept %||% NA, egg_p = ple$pval %||%
        NA, isq = isq_gx(dat), steiger_ok = unname(st["correct"]) == 1, steiger_p = unname(st["p"]))
}
mget1 <- function(a, m, w) {
    x <- a$mr[a$mr$method == m, ]
    if (nrow(x))
        x[[w]]
    else NA
}

run_pair <- function(did, dname, oid, oname) {
    f <- file.path(D$pairs, paste0(safe(did), "__", safe(oid), ".rds"))
    if (file.exists(f))
        return(readRDS(f))
    base <- data.table(drug = dname, drug_id = did, adr = oname, adr_id = oid)
    skip <- function(why, n = 0L) {
        r <- list(row = cbind(base, status = "Skipped", reason = why, nsnp = n), ran = FALSE)
        saveRDS(r, f)
        r
    }
    od <- OUT[[oid]]
    ed <- INS[[did]]$dat
    od <- od[od$SNP %in% ed$SNP, , drop = FALSE]
    if (!nrow(od))
        return(skip("ADR GWAS has none of the drug's SNPs"))
    dat <- suppressMessages(harmonise_data(ed, od, action = 2))
    dat <- dat[dat$mr_keep, , drop = FALSE]
    if (nrow(dat) < S$min_snps)
        return(skip(sprintf("only %d SNPs after harmonisation (<%d)", nrow(dat), S$min_snps), nrow(dat)))
    dat$Fstat <- (dat$beta.exposure/dat$se.exposure)^2

    before <- analyse(dat)
    cur <- dat
    res <- before
    removed <- character()
    log_r <- list()
    for (r in seq_len(S$outlier_rounds)) {
        if (r > 1 && !isTRUE(res$Qp < S$alpha))
            break
        o_p <- res$presso$outliers %||% character()
        o_r <- if (is.null(res$presso) && isTRUE(res$Qp < S$alpha))
            radial_outliers(cur)
        else character()
        out <- union(o_p, o_r)
        if (!length(out))
            break
        log_r[[r]] <- data.table(round = r, method = paste(c(if (length(o_p)) "MR-PRESSO", if (length(o_r)) "Radial-IVW"),
            collapse = "+"), removed = paste(out, collapse = ";"))
        removed <- c(removed, out)
        cur <- cur[!cur$SNP %in% out, , drop = FALSE]
        if (nrow(cur) < S$min_snps)
            break
        res <- analyse(cur)
    }
    after <- if (length(removed) && nrow(cur) >= S$min_snps)
        res
    else NULL
    fin <- after %||% before
    dat$outlier <- dat$SNP %in% removed
    sig <- function(p) if (isTRUE(p < S$alpha))
        "Significant"
    else "Not significant"
    st_after <- if (!length(removed))
        "No outliers"
    else if (is.null(after))
        "Too few SNPs after removal"
    else sig(after$p)
    row <- cbind(base, data.table(status = "Run", reason = NA_character_, nsnp = nrow(dat), mean_F = mean(dat$Fstat),
        OR_before = exp(before$b), lci_before = exp(before$b - 1.96 * before$se), uci_before = exp(before$b +
            1.96 * before$se), p_before = before$p, status_before = sig(before$p), Qp_before = before$Qp,
        presso_global_p_before = before$presso$global_p %||% NA, n_outliers = length(removed), outlier_snps = paste(removed,
            collapse = ";"), outlier_method = if (length(log_r))
            paste(unique(rbindlist(log_r)$method), collapse = ", ")
        else NA_character_, status_after = st_after, nsnp_final = fin$nsnp, b = fin$b, se = fin$se, OR = exp(fin$b),
        lci = exp(fin$b - 1.96 * fin$se), uci = exp(fin$b + 1.96 * fin$se), p = fin$p, egger_OR = exp(mget1(fin,
            "MR Egger", "b")), egger_p = mget1(fin, "MR Egger", "pval"), wm_OR = exp(mget1(fin, "Weighted median",
            "b")), wm_p = mget1(fin, "Weighted median", "pval"), wmode_OR = exp(mget1(fin, "Weighted mode",
            "b")), wmode_p = mget1(fin, "Weighted mode", "pval"), smode_p = mget1(fin, "Simple mode",
            "pval"), Q = fin$Q, Qp = fin$Qp, I2 = fin$I2, egger_intercept = fin$egg_int, egger_intercept_p = fin$egg_p,
        I2GX = fin$isq, presso_global_p = fin$presso$global_p %||% NA, presso_corrected_p = fin$presso$corr_p %||%
            NA, steiger_correct = fin$steiger_ok, steiger_p = fin$steiger_p, directions_agree = {
            s <- sign(fin$mr$b[fin$mr$method %in% c("Inverse variance weighted", "MR Egger", "Weighted median",
                "Weighted mode")])
            length(unique(s[!is.na(s)])) == 1
        }))
    out <- list(row = row, ran = TRUE, dat = dat, mr_before = before$mr, mr_after = after$mr, het = fin$het,
        ple = fin$ple, presso_before = before$presso, presso_after = after$presso, rounds = rbindlist(log_r))
    saveRDS(out, f)
    out
}

if (!length(OUT)) stop("No ADR outcome data could be downloaded yet. Run this file again to retry.")
L("==== STEP 3/5: MR for ", length(ok_drugs), " drugs x ", length(OUT), " ADRs ====")
RES <- list()
for (did in ok_drugs) for (oid in names(OUT)) {
    dname <- DRUGS[id == did, name]
    oname <- ADRS[id == oid, name]
    k <- paste(did, oid, sep = "||")
    RES[[k]] <- tryCatch(run_pair(did, dname, oid, oname), error = function(e) {
        problem("MR", paste(dname, "->", oname), conditionMessage(e))
        NULL
    })
}
RES <- RES[!vapply(RES, is.null, logical(1))]
L("Pairs analysed: ", sum(vapply(RES, function(x) isTRUE(x$ran), logical(1))), " | skipped: ", sum(!vapply(RES,
    function(x) isTRUE(x$ran), logical(1))))

TT <- rbindlist(lapply(RES, `[[`, "row"), fill = TRUE)
TT[, key := names(RES)]
if ("p" %in% names(TT)) {
    TT[status == "Run", FDR_q := p.adjust(p, "BH")]
    TT[status == "Run", Bonferroni_p := p.adjust(p, "bonferroni")]
    TT[, flags := ""]
    fl <- function(cond, txt) TT[status == "Run" & cond, flags := trimws(paste(flags, txt, sep = "; "),
        whitespace = "[; ]")]
    fl((TT$egger_intercept_p < S$alpha) %in% TRUE, "Directional pleiotropy (Egger intercept)")
    fl((TT$Qp < S$alpha) %in% TRUE, "Residual heterogeneity")
    fl((TT$presso_global_p < S$alpha) %in% TRUE, "MR-PRESSO global test significant")
    fl(!(TT$directions_agree %in% TRUE), "Methods disagree in direction")
    fl(TT$steiger_correct %in% FALSE, "Steiger: reverse direction")
    TT[status == "Run", verdict := fifelse(FDR_q < S$alpha & flags == "", "Significant - robust",
        fifelse(FDR_q < S$alpha, "Significant (FDR) - check flags", fifelse(p < S$alpha & flags == "",
            "Suggestive (p<0.05) - robust", fifelse(p < S$alpha, "Suggestive (p<0.05) - check flags",
                "Not significant"))))]
    TT[status == "Run", conclusion := sprintf("%s. IVW OR %s (95%% CI %s-%s), p=%s, FDR q=%s, %d SNPs. %s Egger intercept p=%s; Cochran Q p=%s; Steiger %s.%s",
        verdict, fn(OR), fn(lci), fn(uci), fp(p), fp(FDR_q), as.integer(nsnp_final), fifelse(n_outliers >
            0, sprintf("%d outlier(s) removed (%s): before removal %s (p=%s), after removal %s.", as.integer(n_outliers),
            outlier_snps, status_before, fp(p_before), status_after), "No outliers detected."), fp(egger_intercept_p),
        fp(Qp), fifelse(is.na(steiger_correct), "NA", fifelse(steiger_correct, "correct", "REVERSE")),
        fifelse(flags != "", paste0(" Flags: ", flags), ""))]
}
TT[status != "Run", verdict := "Not run"]
fwrite(TT, file.path(D$tab, "all_pairs.csv"))

L("==== STEP 4/5: Excel workbook ====")
R <- TT[status == "Run"]
if (!nrow(R)) stop("No drug-ADR pair could be analysed (see 'Skipped' reasons in UKB_drug_ADR/tables/all_pairs.csv).")
wb <- createWorkbook()
hdr <- createStyle(fontColour = "white", fgFill = "#0B4F8A", textDecoration = "bold", wrapText = TRUE,
    valign = "center")
add <- function(nm, df, colour = FALSE) {
    if (is.null(df) || !nrow(df))
        df <- data.frame(note = "No rows")
    df <- as.data.frame(df)
    for (c in names(df)) if (is.numeric(df[[c]]))
        df[[c]] <- signif(df[[c]], 4)
    addWorksheet(wb, nm, gridLines = FALSE)
    writeData(wb, nm, df, headerStyle = hdr, withFilter = TRUE)
    freezePane(wb, nm, firstRow = TRUE)
    setColWidths(wb, nm, seq_len(ncol(df)), "auto")
    if (colour && "Verdict" %in% names(df)) {
        v <- df$Verdict
        for (x in list(list("^Significant - robust", "#D8EFE3"), list("^Significant \\(FDR\\)", "#E5EEF8"),
            list("^Suggestive.*robust", "#FFF3D6"), list("check flags", "#FBE3E0"))) {
            r <- which(grepl(x[[1]], v)) + 1
            if (length(r))
                addStyle(wb, nm, createStyle(fgFill = x[[2]]), rows = r, cols = seq_len(ncol(df)), gridExpand = TRUE,
                  stack = TRUE)
        }
    }
}
readme <- data.table(Item = c("Population", "Design", "Instruments", "Minimum SNPs", "Methods", "Heterogeneity / pleiotropy",
    "Outliers", "Multiple testing", "Verdicts", "Effect scale"), Detail = c("UK Biobank (European ancestry); exposure and outcome GWAS both from UK Biobank.",
    "Two-sample Mendelian randomisation: genetic liability to drug use -> adverse drug reaction.", sprintf("p<%g (fallback p<%g if fewer than %d SNPs), LD clumping r2<%g within %g kb (EUR), F>%g.",
        S$p1, S$p_fallback, S$min_snps, S$r2, S$kb, S$F_min), sprintf("MR run only when >= %d SNPs remained after clumping, F-filter and harmonisation.",
        S$min_snps), "IVW (main), MR-Egger, weighted median, weighted mode, simple mode.", "Cochran's Q, I2, MR-Egger intercept, I2GX, MR-PRESSO global test, Steiger directionality.",
    "MR-PRESSO outlier test (radial-IVW as fallback); outliers removed and ALL analyses repeated, up to 2 rounds.",
    "Benjamini-Hochberg FDR across all drug-ADR pairs; Bonferroni also reported.", "Robust = FDR<0.05 and no flags; check flags = FDR<0.05 with >=1 failed sensitivity test; Suggestive = p<0.05 only.",
    "Odds ratio of the ADR per unit increase in genetic liability to the drug use."))
add("README", readme)
add("Instrument_Check", INSTR)
FS <- R[order(p), .(Drug = drug, ADR = adr, Verdict = verdict, SNPs = nsnp, `Before: OR (95% CI)` = sprintf("%s (%s-%s)",
    fn(OR_before), fn(lci_before), fn(uci_before)), `Before: p` = p_before, `Before: status` = status_before,
    `Outliers removed` = n_outliers, `Outlier SNPs` = outlier_snps, `Outlier method` = outlier_method,
    `After: status` = status_after, `Final SNPs` = nsnp_final, `Final OR (95% CI)` = sprintf("%s (%s-%s)",
        fn(OR), fn(lci), fn(uci)), `IVW p` = p, `FDR q` = FDR_q, `Bonferroni p` = Bonferroni_p, `MR-Egger p` = egger_p,
    `Weighted median p` = wm_p, `Weighted mode p` = wmode_p, `Directions agree` = directions_agree, `Cochran Q p` = Qp,
    I2 = I2, `Egger intercept p` = egger_intercept_p, I2GX = I2GX, `MR-PRESSO global p` = presso_global_p,
    `Steiger correct` = steiger_correct, `Mean F` = mean_F, Flags = flags, Conclusion = conclusion)]
add("Final_Summary", FS, colour = TRUE)
add("Significant_p05", FS[`IVW p` < S$alpha], colour = TRUE)
add("Outlier_Report", rbindlist(lapply(RES, function(x) if (isTRUE(x$ran) && nrow(x$rounds)) cbind(x$row[,
    .(drug, adr, p_before, status_before)], x$rounds, x$row[, .(p_after = p, status_after)])), fill = TRUE))
longtab <- function(slot, stage) rbindlist(lapply(RES, function(x) {
    y <- x[[slot]]
    if (!isTRUE(x$ran) || is.null(y))
        return(NULL)
    y <- as.data.table(y)
    cbind(x$row[, .(drug, adr)], stage = stage, y[, setdiff(names(y), c("id.exposure", "id.outcome",
        "exposure", "outcome")), with = FALSE])
}), fill = TRUE)
M <- rbind(longtab("mr_before", "before outlier removal"), longtab("mr_after", "after outlier removal"),
    fill = TRUE)
if (nrow(M)) M[, `:=`(OR = exp(b), OR_lci = exp(b - 1.96 * se), OR_uci = exp(b + 1.96 * se))]
add("MR_All_Methods", M)
add("Heterogeneity", longtab("het", "final"))
add("Pleiotropy", longtab("ple", "final"))
add("SNPs_Significant", rbindlist(lapply(RES, function(x) if (isTRUE(x$ran) && isTRUE(x$row$p < S$alpha)) {
    d <- as.data.table(x$dat)
    cbind(x$row[, .(drug, adr)], d[, .(SNP, effect_allele = effect_allele.exposure, other_allele = other_allele.exposure,
        beta_drug = beta.exposure, se_drug = se.exposure, p_drug = pval.exposure, beta_ADR = beta.outcome,
        se_ADR = se.outcome, p_ADR = pval.outcome, F = Fstat, outlier)])
}), fill = TRUE))
add("Skipped_Pairs", TT[status != "Run", .(drug, adr, reason, nsnp)])
add("Problems", rbindlist(PROBLEMS, fill = TRUE))
XL <- file.path(S$out, "UKB_drug_ADR_RESULTS.xlsx")
saveWorkbook(wb, XL, overwrite = TRUE)
L("Excel written: ", XL)

L("==== STEP 5/5: figures ====")
PAL <- c(`Inverse variance weighted` = "#0B4F8A", `MR Egger` = "#D1495B", `Weighted median` = "#00916E",
    `Weighted mode` = "#8E5AA8", `Simple mode` = "#E8A33D")
SH <- c(`Inverse variance weighted` = "IVW", `MR Egger` = "MR-Egger", `Weighted median` = "Weighted median",
    `Weighted mode` = "Weighted mode", `Simple mode` = "Simple mode")
th <- function(b = 10) theme_minimal(base_size = b) + theme(plot.title = element_text(face = "bold",
    size = b + 1), axis.line = element_line(colour = "grey25", linewidth = 0.4), axis.ticks = element_line(colour = "grey25",
    linewidth = 0.4), panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "grey92",
    linewidth = 0.3), legend.position = "bottom", legend.title = element_blank(), plot.margin = margin(8,
    10, 8, 8))
IS_MAC <- Sys.info()[["sysname"]] == "Darwin" && isTRUE(capabilities("aqua"))
PDF_DEV <- if (IS_MAC) {
    function(filename, width, height, ...) grDevices::quartz(type = "pdf", file = filename, width = width,
        height = height)
} else if (isTRUE(tryCatch({
    f <- tempfile(fileext = ".pdf")
    grDevices::cairo_pdf(f)
    grDevices::dev.off()
    TRUE
}, warning = function(w) FALSE, error = function(e) FALSE))) grDevices::cairo_pdf else "pdf"
savefig <- function(p, file, w, h) {
    tryCatch(ggsave(paste0(file, ".pdf"), p, width = w, height = h, device = PDF_DEV), error = function(e) L("   pdf failed: ",
        conditionMessage(e)))
    tryCatch(ggsave(paste0(file, ".png"), p, width = w, height = h, dpi = 600, bg = "white"), error = function(e) L("   png failed: ",
        conditionMessage(e)))
}
wrapl <- function(x, n = 40) vapply(x, function(s) paste(strwrap(s, n), collapse = "\n"), "")

pair_figure <- function(x) {
    r <- x$row
    dat <- x$dat
    fin <- if (r$n_outliers > 0 && !is.null(x$mr_after))
        dat[!dat$outlier, ]
    else dat
    mrf <- x$mr_after %||% x$mr_before
    n <- nrow(fin)
    s <- sign(fin$beta.exposure)
    s[s == 0] <- 1
    fin$bx <- fin$beta.exposure * s
    fin$by <- fin$beta.outcome * s
    int <- if (!is.null(x$ple) && nrow(x$ple))
        x$ple$egger_intercept
    else 0
    ln <- data.frame(method = mrf$method, slope = mrf$b, intercept = ifelse(mrf$method == "MR Egger",
        int, 0))
    ln$lab <- sprintf("%s (p=%s)", SH[ln$method], fp(mrf$pval))
    pA <- ggplot(fin, aes(bx, by)) + geom_hline(yintercept = 0, colour = "grey70") + geom_vline(xintercept = 0,
        colour = "grey70") + geom_errorbar(aes(ymin = by - 1.96 * se.outcome, ymax = by + 1.96 * se.outcome),
        colour = "grey75", width = 0) + geom_errorbar(aes(xmin = bx - 1.96 * se.exposure, xmax = bx +
        1.96 * se.exposure), colour = "grey75", width = 0, orientation = "y") + geom_abline(data = ln,
        aes(slope = slope, intercept = intercept, colour = lab), linewidth = 0.8) + geom_point(shape = 21,
        fill = "#2E3A4B", colour = "white", size = 2.2) + scale_colour_manual(values = setNames(PAL[ln$method],
        ln$lab)) + guides(colour = guide_legend(nrow = 2)) + labs(title = "A  Scatter plot", x = paste("SNP effect on",
        r$drug), y = paste("SNP effect on ADR (log OR)")) + th()
    ss <- suppressMessages(mr_singlesnp(fin, all_method = c("mr_ivw", "mr_egger_regression", "mr_weighted_median")))
    ss <- ss[!is.na(ss$b), ]
    ss$type <- ifelse(grepl("^rs", ss$SNP), "SNP", "Pooled")
    ss$SNP <- sub("^All - ", "", ss$SNP)
    ss$SNP <- ifelse(ss$SNP %in% names(SH), SH[ss$SNP], ss$SNP)
    ss <- rbind(ss[ss$type == "SNP", ][order(ss$b[ss$type == "SNP"]), ], ss[ss$type == "Pooled", ])
    ss$SNP <- factor(ss$SNP, levels = rev(unique(ss$SNP)))
    pB <- ggplot(ss, aes(exp(b), SNP)) + geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
        geom_errorbar(aes(xmin = exp(b - 1.96 * se), xmax = exp(b + 1.96 * se), colour = type), width = 0,
            orientation = "y") + geom_point(aes(shape = type, fill = type), size = 2, colour = "white") +
        scale_shape_manual(values = c(SNP = 21, Pooled = 23), guide = "none") + scale_fill_manual(values = c(SNP = "#2E3A4B",
        Pooled = "#0B4F8A"), guide = "none") + scale_colour_manual(values = c(SNP = "grey55", Pooled = "#0B4F8A"),
        guide = "none") + scale_x_log10() + labs(title = "B  Single-SNP and pooled estimates", x = "OR (95% CI)",
        y = NULL) + th() + theme(axis.text.y = element_text(size = if (n > 40)
        5
    else 7.5))
    lo <- suppressMessages(mr_leaveoneout(fin))
    lo <- lo[!is.na(lo$b), ]
    full <- lo[lo$SNP == "All", ]
    lo <- lo[lo$SNP != "All", ]
    lo <- lo[order(lo$b), ]
    lo$SNP <- factor(lo$SNP, levels = lo$SNP)
    pC <- ggplot(lo, aes(exp(b), SNP)) + annotate("rect", xmin = exp(full$b - 1.96 * full$se), xmax = exp(full$b +
        1.96 * full$se), ymin = -Inf, ymax = Inf, fill = "#0B4F8A", alpha = 0.1) + geom_vline(xintercept = exp(full$b),
        colour = "#0B4F8A") + geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") + geom_errorbar(aes(xmin = exp(b -
        1.96 * se), xmax = exp(b + 1.96 * se)), colour = "grey55", width = 0, orientation = "y") + geom_point(shape = 21,
        fill = "#2E3A4B", colour = "white", size = 1.8) + scale_x_log10() + labs(title = "C  Leave-one-out",
        x = "IVW OR leaving out SNP", y = NULL) + th() + theme(axis.text.y = element_text(size = if (n >
        40)
        5
    else 7.5))
    sn <- suppressMessages(mr_singlesnp(fin))
    sn <- sn[grepl("^rs", sn$SNP) & !is.na(sn$b), ]
    v <- mrf[mrf$method %in% c("Inverse variance weighted", "MR Egger", "Weighted median"), ]
    pD <- ggplot(sn, aes(b, 1/se)) + geom_vline(data = v, aes(xintercept = b, colour = method), linewidth = 0.7) +
        geom_point(shape = 21, fill = "#2E3A4B", colour = "white", size = 2) + scale_colour_manual(values = PAL,
        labels = function(z) unname(SH[z])) + labs(title = "D  Funnel plot", x = "Wald ratio (log OR)",
        y = "1 / SE") + th()
    h <- max(4, min(13, 1.2 + n * 0.15))
    fig <- (pA | pD)/(pB | pC) + plot_layout(heights = c(4.2, h)) + plot_annotation(title = sprintf("%s  →  %s  (UK Biobank)",
        r$drug, r$adr), subtitle = sprintf("IVW OR %s (95%% CI %s-%s), p=%s, FDR q=%s | %d SNPs%s | Egger intercept p=%s | Cochran Q p=%s",
        fn(r$OR), fn(r$lci), fn(r$uci), fp(r$p), fp(r$FDR_q), as.integer(r$nsnp_final), if (r$n_outliers >
            0)
            sprintf(" (%d outlier(s) removed)", as.integer(r$n_outliers))
        else "", fp(r$egger_intercept_p), fp(r$Qp)), theme = theme(plot.title = element_text(face = "bold",
        size = 13), plot.subtitle = element_text(size = 9, colour = "grey30")))
    base <- file.path(D$figp, substr(safe(paste(r$drug, "to", r$adr)), 1, 150))
    savefig(fig, base, 12, 5.6 + h)
    if (r$n_outliers > 0 && !is.null(x$mr_after)) {
        d0 <- dat
        s0 <- sign(d0$beta.exposure)
        s0[s0 == 0] <- 1
        d0$bx <- d0$beta.exposure * s0
        d0$by <- d0$beta.outcome * s0
        d0$grp <- ifelse(d0$outlier, "Outlier (removed)", "Kept")
        po <- ggplot(d0, aes(bx, by)) + geom_hline(yintercept = 0, colour = "grey70") + geom_vline(xintercept = 0,
            colour = "grey70") + geom_abline(slope = x$mr_before$b[x$mr_before$method == "Inverse variance weighted"],
            intercept = 0, colour = "grey40", linetype = "dashed") + geom_abline(slope = x$mr_after$b[x$mr_after$method ==
            "Inverse variance weighted"], intercept = 0, colour = "#0B4F8A", linewidth = 0.9) + geom_point(aes(fill = grp),
            shape = 21, colour = "white", size = 2.6) + scale_fill_manual(values = c(Kept = "#2E3A4B",
            `Outlier (removed)` = "#C0392B")) + {
            if (HAS_REPEL)
                ggrepel::geom_text_repel(data = d0[d0$outlier, ], aes(label = SNP), colour = "#C0392B",
                  size = 2.8, seed = 1)
            else geom_text(data = d0[d0$outlier, ], aes(label = SNP), colour = "#C0392B", size = 2.8,
                vjust = -1)
        } + labs(title = sprintf("%s → %s: outlier removal", r$drug, r$adr), subtitle = sprintf("Dashed: IVW before (p=%s) | solid: IVW after removing %d outlier(s) (p=%s) | %s",
            fp(r$p_before), as.integer(r$n_outliers), fp(r$p), r$status_after), x = paste("SNP effect on",
            r$drug), y = "SNP effect on ADR (log OR)") + th()
        savefig(po, paste0(base, "_outliers"), 8, 6)
    }
}
for (x in RES) if (isTRUE(x$ran) && isTRUE(x$row$p < S$alpha)) {
    x$row <- TT[key == paste(x$row$drug_id, x$row$adr_id, sep = "||")]
    tryCatch(pair_figure(x), error = function(e) L("   figure failed for ", x$row$drug, " -> ", x$row$adr,
        ": ", conditionMessage(e)))
}

SG <- R[p < S$alpha][order(drug, p)]
if (nrow(SG)) {
    SG[, lab := sprintf("%s → %s", drug, adr)]
    SG[, lab := factor(lab, levels = rev(unique(lab)))]
    SG[, cls := fifelse(FDR_q < S$alpha, "FDR < 0.05", "p < 0.05")]
    pf <- ggplot(SG, aes(OR, lab)) + geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
        geom_errorbar(aes(xmin = lci, xmax = uci), width = 0, colour = "grey40", orientation = "y") +
        geom_point(aes(fill = cls), shape = 22, size = 2.8, colour = "white") + geom_text(aes(x = max(uci,
        na.rm = TRUE) * 1.15, label = sprintf("%s (%s-%s)  p=%s", fn(OR, 2), fn(lci, 2), fn(uci, 2),
        fp(p))), hjust = 0, size = 2.7) + scale_fill_manual(values = c(`FDR < 0.05` = "#0B4F8A", `p < 0.05` = "#7FA7CF")) +
        scale_x_log10(expand = expansion(mult = c(0.05, 0.9))) + labs(title = "Genetic liability to drug use and adverse drug reactions (UK Biobank)",
        subtitle = "IVW odds ratios after outlier removal; pairs with p < 0.05", x = "Odds ratio (95% CI, log scale)",
        y = NULL) + th() + theme(panel.grid.major.y = element_blank())
    savefig(pf, file.path(D$fig, "Forest_significant_pairs"), 11, max(3.5, 1.5 + nrow(SG) * 0.3))
}
if (nrow(R)) {
    H <- copy(R)
    H[, z := sign(b) * pmin(-log10(p), 8)]
    H[, star := fifelse(FDR_q < S$alpha, "**", fifelse(p < S$alpha, "*", ""))]
    lim <- max(2, max(abs(H$z), na.rm = TRUE))
    ph <- ggplot(H, aes(wrapl(adr, 28), drug, fill = z)) + geom_tile(colour = "white", linewidth = 0.6) +
        geom_text(aes(label = star), size = 3.5, vjust = 0.75) + scale_fill_gradientn(colours = c("#1F4E8C",
        "#7FA7CF", "#F4F4F4", "#E8A08F", "#B2182B"), limits = c(-lim, lim), name = "direction ×\n-log10(p)") +
        labs(title = "Drug use → ADR (UK Biobank)", subtitle = "* p < 0.05   ** FDR q < 0.05", x = NULL,
            y = NULL) + th(9) + theme(axis.text.x = element_text(angle = 50, hjust = 1, size = 7.5),
        axis.line = element_blank(), panel.grid = element_blank(), legend.position = "right")
    savefig(ph, file.path(D$fig, "Heatmap_drug_ADR"), 11, 8)
}
if (nrow(INSTR)) {
    INS2 <- copy(INSTR)[, drug := factor(drug, levels = drug[order(snps_final)])]
    p_inst <- ggplot(INS2, aes(snps_final, drug, fill = eligible)) + geom_col(width = 0.7) + geom_vline(xintercept = S$min_snps,
        linetype = "dashed", colour = "#C0392B") + geom_text(aes(label = ifelse(is.na(mean_F), "", sprintf("F=%.0f",
        mean_F))), hjust = -0.15, size = 2.6) + scale_fill_manual(values = c(`TRUE` = "#0B4F8A", `FALSE` = "#9AA5B1"),
        labels = c(`TRUE` = "Eligible", `FALSE` = "< 5 SNPs")) + scale_x_continuous(expand = expansion(mult = c(0,
        0.15))) + labs(title = "Instrument strength per drug (UK Biobank)", x = "Independent SNPs (F > 10)",
        y = NULL) + th()
    savefig(p_inst, file.path(D$fig, "Instrument_strength"), 8, 6)
}

L("==== DONE ====")
L("Pairs run: ", nrow(R), " | p<0.05: ", sum(R$p < S$alpha, na.rm = TRUE), " | FDR<0.05: ", sum(R$FDR_q <
    S$alpha, na.rm = TRUE), " | robust: ", sum(R$verdict == "Significant - robust", na.rm = TRUE))
if (length(PROBLEMS)) L("Some items had problems (see sheet 'Problems'). Run source(\"MR_UKB_drug_ADR.R\") again to retry them.")
L("Results: ", XL, "  |  Figures: ", D$fig)
