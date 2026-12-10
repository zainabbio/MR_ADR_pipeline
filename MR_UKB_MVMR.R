options(warn = 1, timeout = 3600)
suppressPackageStartupMessages({
    library(TwoSampleMR)
    library(ieugwasr)
    library(data.table)
    library(ggplot2)
})
HAS_MR <- requireNamespace("MendelianRandomization", quietly = TRUE)
HAS_MVMR <- requireNamespace("MVMR", quietly = TRUE)
HAS_XL <- requireNamespace("openxlsx", quietly = TRUE)

TARGET <- "FDR"
P_INSTR <- 5e-08
MIN_SNPS <- 10
ALPHA <- 0.05
ROOT <- "UKB_drug_ADR"
OUT <- file.path(ROOT, "MVMR")
CACHE <- file.path(ROOT, "cache", "mvmr")
for (d in c(OUT, CACHE)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(file.path(ROOT, "cache", "pairs"))) stop("Run setwd(\"path/to/MR_ADR_pipeline\") first.")
LOGF <- file.path(OUT, sprintf("log_MVMR_%s.txt", format(Sys.time(), "%Y%m%d_%H%M")))
msg <- function(...) {
    m <- sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...))
    message(m)
    cat(m, "\n", file = LOGF, append = TRUE)
}
fp <- function(p) ifelse(is.na(p), "NA", ifelse(p < 9.99999999999999e-301, "<1e-300", ifelse(p < 0.001,
    formatC(p, format = "e", digits = 1), formatC(p, format = "f", digits = 3))))
f2 <- function(x) ifelse(is.na(x), "NA", formatC(x, format = "f", digits = 2))
safe <- function(x) gsub("[^A-Za-z0-9_.-]+", "_", x)
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

if (!nzchar(Sys.getenv("OPENGWAS_JWT")) && file.exists("MR_UKB_drug_ADR.R")) {
    tl <- grep("^MY_TOKEN <- \"", readLines("MR_UKB_drug_ADR.R", warn = FALSE), value = TRUE)
    tok <- sub("^MY_TOKEN <- \"([^\"]*)\".*$", "\\1", tl[1] %||% "")
    if (nzchar(tok))
        Sys.setenv(OPENGWAS_JWT = tok)
}
if (!nzchar(Sys.getenv("OPENGWAS_JWT"))) stop("No OpenGWAS token: put it in MY_TOKEN in MR_UKB_drug_ADR.R, or run Sys.setenv(OPENGWAS_JWT = \"...\").")
retry <- function(fun, what, waits = c(30, 90, 180, 300, 600)) {
    for (k in 0:length(waits)) {
        r <- tryCatch(list(ok = TRUE, v = fun()), error = function(e) list(ok = FALSE, e = conditionMessage(e)))
        if (r$ok)
            return(r$v)
        if (grepl("401|403|unauthori[sz]ed|jwt", r$e, ignore.case = TRUE))
            stop("TOKEN problem (expired or invalid). Make a new token at https://api.opengwas.io and put it in MY_TOKEN. Details: ",
                r$e)
        if (k == length(waits))
            stop(r$e)
        msg("   ", what, ": connection problem - waiting ", waits[k + 1], " s (", r$e, ")")
        Sys.sleep(waits[k + 1])
    }
}

CONF <- list(LDL = list(label = "LDL cholesterol", cand = c("ukb-d-30780_irnt"), pattern = "LDL", exclude = "medication|treatment"),
    DIAB = list(label = "Diabetes (doctor-diagnosed)", cand = c("ukb-b-10753"), pattern = "^Diabetes diagnosed by doctor",
        exclude = "age|gestational"), BMI = list(label = "Body mass index", cand = c("ukb-b-19953"),
        pattern = "^Body mass index", exclude = "impedance"), ASTHMA = list(label = "Asthma", cand = character(),
        pattern = "asthma$", exclude = "medication|COMORB|age|treatment"), SBP = list(label = "Systolic blood pressure",
        cand = c("ukb-b-20175"), pattern = "^Systolic blood pressure, automated", exclude = "manual"),
    CVD = list(label = "Heart attack/angina", cand = character(), pattern = "heart attack|angina", exclude = "age|medication"),
    AF = list(label = "Atrial fibrillation", cand = character(), pattern = "atrial fibrillation", exclude = "medication|age"),
    HYPOT = list(label = "Hypothyroidism", cand = character(), pattern = "hypothyroidism|myxoedema",
        exclude = "medication|age|treatment"), GOUT = list(label = "Gout", cand = character(), pattern = "^gout$|: gout$|gout$",
        exclude = "medication|age|treatment"), RA = list(label = "Rheumatoid arthritis", cand = character(),
        pattern = "rheumatoid arthritis", exclude = "medication|age|treatment"))
DRUG_CONF <- list(`ukb-b-11268` = "LDL", `ukb-b-10008` = "LDL", `ukb-b-18062` = "LDL", `ukb-b-13664` = "LDL",
    `ukb-b-6474` = "LDL", `ukb-b-14609` = c("DIAB", "BMI"), `ukb-b-8602` = c("DIAB", "BMI"), `ukb-b-15445` = c("DIAB",
        "BMI"), `ukb-b-12301` = "ASTHMA", `ukb-b-18799` = "SBP", `ukb-b-9207` = "SBP", `ukb-b-11632` = "SBP",
    `ukb-b-12095` = "SBP", `ukb-b-11895` = "SBP", `ukb-b-8755` = "CVD", `ukb-b-13248` = "AF", `ukb-b-17918` = "HYPOT",
    `ukb-b-9971` = "HYPOT", `ukb-b-15895` = "GOUT", `ukb-b-12209` = "RA")
DRUG_LAB <- c(`ukb-b-17918` = "Levothyroxine", `ukb-b-9971` = "Thyroxine (product)", `ukb-b-12301` = "Salbutamol",
    `ukb-b-14609` = "Metformin", `ukb-b-8602` = "Gliclazide", `ukb-b-15445` = "Insulin (product)", `ukb-b-11268` = "Simvastatin",
    `ukb-b-10008` = "Atorvastatin", `ukb-b-18062` = "Lipitor (atorvastatin)", `ukb-b-13664` = "Rosuvastatin",
    `ukb-b-6474` = "Ezetimibe", `ukb-b-8755` = "Aspirin", `ukb-b-13248` = "Warfarin", `ukb-b-18799` = "Bendroflumethiazide",
    `ukb-b-9207` = "Amlodipine", `ukb-b-11632` = "Atenolol", `ukb-b-12095` = "Lisinopril", `ukb-b-11895` = "Ramipril",
    `ukb-b-12209` = "Methotrexate", `ukb-b-15895` = "Allopurinol", `ukb-b-8147` = "Paracetamol")
ADR_LAB <- c(`ebi-a-GCST90013889` = "Cholelithiasis (GCST90013889)", `ukb-a-559` = "Cholelithiasis (ukb-a-559)",
    `ukb-b-3229` = "Agranulocytosis", `ukb-b-11664` = "Bradycardia", `ukb-b-11748` = "Supraventricular tachycardia",
    `ukb-b-8855` = "Hypotension", `ebi-a-GCST90013899` = "Allergy/anaphylaxis (GCST90013899)", `ebi-a-GCST90013949` = "Allergy/anaphylaxis (GCST90013949)",
    `ebi-a-GCST90013885` = "Psoriasis", `ukb-b-4824` = "Noninfective gastroenteritis/colitis", `ukb-b-5655` = "Dizziness (self-report)",
    `ukb-b-20542` = "Dizziness (ICD-10 R42)", `ukb-a-383` = "Continuous tinnitus", `ebi-a-GCST90013884` = "Insomnia",
    `ukb-d-ASTHMA_MEDICATIO_COMORB` = "Medication adverse effects (asthma)", `ukb-d-PULM_MEDICATIO_COMORB` = "Medication adverse effects (asthma/COPD)")

files <- list.files(file.path(ROOT, "cache", "pairs"), "\\.rds$", full.names = TRUE)
RES <- lapply(files, readRDS)
TT <- rbindlist(lapply(RES, `[[`, "row"), fill = TRUE)
R <- TT[status == "Run"]
R[, FDR_q := p.adjust(p, "BH")]
PAIRS <- if (TARGET == "FDR") R[FDR_q < ALPHA] else R[p < ALPHA]
msg("MVMR target: ", nrow(PAIRS), " drug-ADR pairs (", TARGET, ").")

KF <- file.path(ROOT, "cache", "case_fractions.csv")
if (!file.exists(KF)) stop("Run MR_UKB_figures.R first (it creates ", KF, ").")
KT <- fread(KF)

GI_F <- file.path(CACHE, "opengwas_gwasinfo_all.rds")
GI <- if (file.exists(GI_F)) readRDS(GI_F) else {
    msg("Downloading the OpenGWAS dataset list (once) ...")
    g <- retry(function() as.data.table(ieugwasr::gwasinfo()), "gwasinfo")
    saveRDS(g, GI_F)
    g
}
for (cc in c("ncase", "ncontrol", "sample_size", "population", "trait")) if (!cc %in% names(GI)) GI[,
    (cc) := NA]
UKB <- GI[grepl("^ukb-[abd]-", id) & grepl("European", population, ignore.case = TRUE)]
pick_conf <- function(key) {
    cf <- CONF[[key]]
    ok <- UKB[id %in% cf$cand & grepl(cf$pattern, trait, ignore.case = TRUE)]
    how <- "candidate ID"
    if (!nrow(ok)) {
        ok <- UKB[grepl(cf$pattern, trait, ignore.case = TRUE) & !grepl(cf$exclude, trait, ignore.case = TRUE)]
        how <- "searched (largest UK Biobank GWAS)"
    }
    if (!nrow(ok))
        return(data.table(conf_key = key, label = cf$label, id = NA_character_, trait = NA_character_,
            how = "NOT FOUND"))
    ok[, size := fifelse(!is.na(ncase), as.numeric(ncase), as.numeric(sample_size))]
    b <- ok[order(-size)][1]
    data.table(conf_key = key, label = cf$label, id = b$id, trait = b$trait, ncase = as.numeric(b$ncase),
        ncontrol = as.numeric(b$ncontrol), N = as.numeric(b$sample_size), how = how)
}
need_keys <- unique(unlist(DRUG_CONF[unique(PAIRS$drug_id)]))
CF_USED <- rbindlist(lapply(need_keys, pick_conf), fill = TRUE)
fwrite(CF_USED, file.path(OUT, "confounders_used.csv"))
msg("Indication GWAS used (check these!):")
for (i in seq_len(nrow(CF_USED))) msg("   ", CF_USED$label[i], ": ", CF_USED$id[i], " = '", CF_USED$trait[i],
    "' [", CF_USED$how[i], "]")
KT <- rbind(KT, CF_USED[!is.na(id) & !id %in% KT$id, .(id, ncase, ncontrol)], fill = TRUE)
KT[, K := ncase/(ncase + ncontrol)]
Kof <- function(i) KT$K[match(i, KT$id)]
scale_factor <- function(i) {
    k <- Kof(i)
    if (grepl("^ukb-", i) && is.finite(k))
        k * (1 - k)
    else 1
}

get_exposures <- function(ids) {
    f <- file.path(CACHE, paste0("exp__", safe(paste(ids, collapse = "__")), ".rds"))
    if (file.exists(f))
        return(readRDS(f))
    e <- retry(function() mv_extract_exposures(ids, pval_threshold = P_INSTR, clump_r2 = 0.001, clump_kb = 10000,
        harmonise_strictness = 2, find_proxies = TRUE), paste("instruments", paste(ids, collapse = "+")))
    saveRDS(e, f)
    e
}
get_outcome <- function(snps, oid) {
    f <- file.path(CACHE, paste0("out__", safe(oid), "__", length(snps), "_", substr(safe(paste(sort(snps),
        collapse = "")), 1, 40), ".rds"))
    if (file.exists(f))
        return(readRDS(f))
    o <- retry(function() extract_outcome_data(snps, oid, proxies = TRUE, rsq = 0.8), paste("outcome",
        oid))
    saveRDS(o, f)
    o
}
run_mvmr <- function(row) {
    did <- row$drug_id
    oid <- row$adr_id
    keys <- DRUG_CONF[[did]]
    conf <- CF_USED[conf_key %in% keys & !is.na(id)]
    base <- data.table(drug = DRUG_LAB[[did]] %||% row$drug, drug_id = did, adr = ADR_LAB[[oid]] %||%
        row$adr, adr_id = oid, adjusted_for = paste(conf$label, collapse = " + "))
    if (!nrow(conf))
        return(list(row = cbind(base, status = "No indication GWAS found")))
    f <- file.path(CACHE, paste0("res__", safe(did), "__", safe(oid), "__", safe(paste(conf$id, collapse = "_")),
        ".rds"))
    if (file.exists(f))
        return(readRDS(f))
    ids <- c(did, conf$id)
    ex <- get_exposures(ids)
    oc <- get_outcome(unique(ex$SNP), oid)
    if (is.null(oc) || !nrow(oc)) {
        r <- list(row = cbind(base, status = "Outcome has none of the SNPs"))
        saveRDS(r, f)
        return(r)
    }
    mv <- mv_harmonise_data(ex, oc, harmonise_strictness = 2)
    ns <- nrow(mv$exposure_beta)
    if (ns < MIN_SNPS) {
        r <- list(row = cbind(base, status = sprintf("Too few SNPs (%d)", ns), nsnp = ns))
        saveRDS(r, f)
        return(r)
    }
    ivw <- as.data.table(mv_multiple(mv, plots = FALSE)$result)
    cy <- scale_factor(oid)
    ivw[, conv := vapply(id.exposure, scale_factor, 1)/cy]
    ivw[, `:=`(b_c = b * conv, se_c = se * conv)]
    j <- match(did, colnames(mv$exposure_beta))
    egg <- med <- NULL
    if (HAS_MR) {
        inp <- MendelianRandomization::mr_mvinput(bx = mv$exposure_beta, bxse = mv$exposure_se, by = mv$outcome_beta,
            byse = mv$outcome_se)
        egg <- tryCatch(MendelianRandomization::mr_mvegger(inp), error = function(e) NULL)
        med <- tryCatch(MendelianRandomization::mr_mvmedian(inp, iterations = 2000, seed = 2026), error = function(e) NULL)
    }
    condF <- Qp <- NA
    if (HAS_MVMR) {
        fm <- tryCatch(MVMR::format_mvmr(BXGs = mv$exposure_beta, BYG = mv$outcome_beta, seBXGs = mv$exposure_se,
            seBYG = mv$outcome_se, RSID = rownames(mv$exposure_beta)), error = function(e) NULL)
        if (!is.null(fm)) {
            sf <- tryCatch(suppressWarnings(MVMR::strength_mvmr(fm, gencov = 0)), error = function(e) NULL)
            if (!is.null(sf))
                condF <- as.numeric(sf[1, j])
            pq <- tryCatch(suppressWarnings(MVMR::pleiotropy_mvmr(fm, gencov = 0)), error = function(e) NULL)
            if (!is.null(pq))
                Qp <- pq$Qpval
        }
    }
    k_d <- ivw$conv[ivw$id.exposure == did]
    d <- ivw[id.exposure == did]
    conv_uv <- scale_factor(did)/cy
    uv_b <- row$b * conv_uv
    uv_se <- row$se * conv_uv
    out_row <- cbind(base, data.table(status = "Run", nsnp = ns, uv_OR = exp(uv_b), uv_lci = exp(uv_b -
        1.96 * uv_se), uv_uci = exp(uv_b + 1.96 * uv_se), uv_p = row$p, uv_FDR_q = row$FDR_q, mv_b = d$b_c,
        mv_se = d$se_c, mv_OR = exp(d$b_c), mv_lci = exp(d$b_c - 1.96 * d$se_c), mv_uci = exp(d$b_c +
            1.96 * d$se_c), mv_p = d$pval, mvegger_OR = if (!is.null(egg))
            exp(egg@Estimate[j] * k_d)
        else NA_real_, mvegger_p = if (!is.null(egg))
            egg@Pvalue.Est[j]
        else NA_real_, mvegger_intercept_p = if (!is.null(egg))
            egg@Pvalue.Int
        else NA_real_, mvmedian_OR = if (!is.null(med))
            exp(med@Estimate[j] * k_d)
        else NA_real_, mvmedian_p = if (!is.null(med))
            med@Pvalue[j]
        else NA_real_, conditional_F_drug = condF, Q_pleiotropy_p = Qp, attenuation_pct = 100 * (1 -
            d$b_c/uv_b)))
    conf_tab <- cbind(base[, .(drug, adr)], ivw[, .(exposure, id.exposure, nsnp, OR = exp(b_c), lci = exp(b_c -
        1.96 * se_c), uci = exp(b_c + 1.96 * se_c), p = pval)])
    r <- list(row = out_row, coefs = conf_tab)
    saveRDS(r, f)
    r
}

msg("==== Running MVMR for ", nrow(PAIRS), " pairs ====")
OUTL <- list()
for (i in seq_len(nrow(PAIRS))) {
    row <- PAIRS[i]
    lab <- paste0(DRUG_LAB[[row$drug_id]] %||% row$drug, " -> ", ADR_LAB[[row$adr_id]] %||% row$adr)
    r <- tryCatch(run_mvmr(row), error = function(e) {
        msg("   PROBLEM ", lab, ": ", conditionMessage(e))
        NULL
    })
    if (!is.null(r)) {
        OUTL[[length(OUTL) + 1]] <- r
        msg("   ", lab, ": ", r$row$status, if (identical(r$row$status, "Run"))
            sprintf("  (MVMR OR %s, P %s; univariable OR %s)", f2(r$row$mv_OR), fp(r$row$mv_p), f2(r$row$uv_OR))
        else "")
    }
}
S <- rbindlist(lapply(OUTL, `[[`, "row"), fill = TRUE)
CO <- rbindlist(lapply(OUTL, `[[`, "coefs"), fill = TRUE)
if (!nrow(S) || !"mv_p" %in% names(S)) stop("No MVMR model could be fitted (see messages above). Run again to retry.")
S[status == "Run", interpretation := fifelse(mv_p < ALPHA & sign(mv_b) == sign(log(uv_OR)), "Persists after adjustment",
    fifelse(sign(mv_b) != sign(log(uv_OR)) | attenuation_pct >= 75, "Explained by indication (estimate moved to the null)",
        fifelse(attenuation_pct >= 25, "Partly attenuated (no longer significant)", "Estimate unchanged but imprecise (inconclusive)")))]
S[status == "Run" & !is.na(conditional_F_drug) & conditional_F_drug < 10, interpretation := paste0(interpretation,
    "; weak conditional instruments for drug (F < 10)")]

README <- data.table(Item = c("Aim", "Population", "Instruments", "Model", "Scale", "Columns", "Caveat"),
    Detail = c("Test whether drug -> ADR associations remain after adjusting for genetic liability to the drug's indication.",
        "UK Biobank only (drug, indication and ADR GWAS all from UK Biobank).", sprintf("SNPs with P < %g for any exposure in the model, clumped r2 < 0.001 within 10,000 kb (mv_extract_exposures); at least %d SNPs.",
            P_INSTR, MIN_SNPS), "MVMR-IVW (main); MV-Egger and MV-median as sensitivity (MendelianRandomization), conditional F and Q (MVMR package) when installed.",
        "Drug and binary-indication effects converted to log-odds (beta / [K(1-K)]); continuous indications per SD. Odds ratios of the ADR.",
        "uv_ = univariable MR (main analysis); mv_ = multivariable direct effect of the drug; attenuation_pct = % reduction of the log OR.",
        "Genetic liability to drug use and to its indication are strongly correlated: a weak conditional F means the direct drug effect cannot be separated well."))
if (HAS_XL) {
    wb <- openxlsx::createWorkbook()
    hs <- openxlsx::createStyle(fontColour = "white", fgFill = "#0B4F8A", textDecoration = "bold", wrapText = TRUE)
    addS <- function(nm, df) {
        df <- as.data.frame(df)
        for (c in names(df)) if (is.numeric(df[[c]]))
            df[[c]] <- signif(df[[c]], 4)
        openxlsx::addWorksheet(wb, nm)
        openxlsx::writeData(wb, nm, df, headerStyle = hs, withFilter = TRUE)
        openxlsx::freezePane(wb, nm, firstRow = TRUE)
        openxlsx::setColWidths(wb, nm, seq_len(ncol(df)), "auto")
    }
    addS("README", README)
    addS("MVMR_summary", S)
    addS("All_coefficients", CO)
    addS("Indication_GWAS_used", CF_USED)
    openxlsx::saveWorkbook(wb, file.path(OUT, "MVMR_results.xlsx"), overwrite = TRUE)
} else {
    fwrite(S, file.path(OUT, "MVMR_summary.csv"))
    fwrite(CO, file.path(OUT, "MVMR_all_coefficients.csv"))
}
msg("Excel written: ", file.path(OUT, "MVMR_results.xlsx"))

IS_MAC <- Sys.info()[["sysname"]] == "Darwin" && isTRUE(capabilities("aqua"))
PDF_DEV <- if (IS_MAC) {
    function(filename, width, height, ...) grDevices::quartz(type = "pdf", file = filename, width = width,
        height = height)
} else {
    function(filename, width, height, ...) grDevices::pdf(filename, width, height, useDingbats = FALSE)
}
FG <- S[status == "Run"]
if (nrow(FG)) {
    FG[, lab := sprintf("%s -> %s\n(adjusted for %s)", drug, adr, adjusted_for)]
    FG[, lab := factor(lab, rev(FG[order(adr, drug), lab]))]
    P <- rbind(FG[, .(lab, model = "Univariable MR", OR = uv_OR, lo = uv_lci, hi = uv_uci)], FG[, .(lab,
        model = "Indication-adjusted MVMR", OR = mv_OR, lo = mv_lci, hi = mv_uci)])
    P[, model := factor(model, c("Univariable MR", "Indication-adjusted MVMR"))]
    xl <- range(c(P$lo, P$hi, 1), na.rm = TRUE)
    xl <- c(max(0.05, xl[1]/1.2), min(20, xl[2] * 1.2))
    P[, `:=`(loc = pmax(lo, xl[1]), hic = pmin(hi, xl[2]))]
    pd <- position_dodge(width = 0.6)
    g <- ggplot(P, aes(y = lab, colour = model, shape = model)) + geom_vline(xintercept = 1, linetype = "dashed",
        linewidth = 0.3, colour = "grey40") + geom_linerange(aes(xmin = loc, xmax = hic), position = pd,
        linewidth = 0.45) + geom_point(aes(x = OR), position = pd, size = 1.8) + scale_colour_manual(values = c(`Univariable MR` = "grey45",
        `Indication-adjusted MVMR` = "#0072B2"), name = NULL) + scale_shape_manual(values = c(`Univariable MR` = 1,
        `Indication-adjusted MVMR` = 15), name = NULL) + scale_x_log10() + coord_cartesian(xlim = xl) +
        labs(x = "Odds ratio of the ADR (95% CI), per unit increase in log-odds of drug use", y = NULL) +
        theme_classic(base_size = 8) + theme(axis.text = element_text(size = 7, colour = "black"), legend.position = "bottom",
        legend.text = element_text(size = 7), panel.grid.major.y = element_line(colour = "grey94", linewidth = 0.3))
    h <- 1.2 + 0.42 * nrow(FG)
    tryCatch(ggsave(file.path(OUT, "Fig4_univariable_vs_MVMR.pdf"), g, width = 7.2, height = h, device = PDF_DEV),
        error = function(e) msg("PDF failed: ", conditionMessage(e)))
    ggsave(file.path(OUT, "Fig4_univariable_vs_MVMR.png"), g, width = 7.2, height = h, dpi = 600, bg = "white")
    writeLines(c("Figure 4. Drug-ADR associations before and after adjustment for genetic liability to the drug's indication (UK Biobank).",
        "Grey open circles: univariable IVW MR (main analysis). Blue squares: direct effect of genetic liability to drug use from multivariable IVW MR including genetic liability to the indication shown in brackets. Odds ratios (95% CI) per unit increase in log-odds of drug use; intervals beyond the axis are cut at its edge."),
        file.path(OUT, "Fig4_legend.txt"))
}
msg("==== DONE ====  ", sum(startsWith(S$interpretation, "Persists"), na.rm = TRUE), " of ", nrow(FG),
    " pairs persist after indication adjustment. Results: ", OUT)
