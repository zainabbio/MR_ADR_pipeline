options(warn = 1, timeout = 3600)
suppressPackageStartupMessages({
    library(TwoSampleMR)
    library(ieugwasr)
    library(data.table)
    library(ggplot2)
})
HAS_COLOC <- requireNamespace("coloc", quietly = TRUE)
HAS_XL <- requireNamespace("openxlsx", quietly = TRUE)

WINDOW <- 1e+05
P_CIS <- 5e-08
P_CIS2 <- 5e-06
CLUMP_R2 <- 0.1
CLUMP_KB <- 250
ALPHA <- 0.05
ROOT <- "UKB_drug_ADR"
OUT <- file.path(ROOT, "DrugTarget")
CACHE <- file.path(ROOT, "cache", "drugtarget")
for (d in c(OUT, CACHE)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(file.path(ROOT, "cache"))) stop("Run setwd(\"path/to/MR_ADR_pipeline\") first.")
LOGF <- file.path(OUT, sprintf("log_drugtarget_%s.txt", format(Sys.time(), "%Y%m%d_%H%M")))
msg <- function(...) {
    m <- sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...))
    message(m)
    cat(m, "\n", file = LOGF, append = TRUE)
}
fp <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.001, formatC(p, format = "e", digits = 1), formatC(p,
    format = "f", digits = 3)))
safe <- function(x) gsub("[^A-Za-z0-9_.-]+", "_", x)
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

if (!nzchar(Sys.getenv("OPENGWAS_JWT")) && file.exists("MR_UKB_drug_ADR.R")) {
    tl <- grep("^MY_TOKEN <- \"", readLines("MR_UKB_drug_ADR.R", warn = FALSE), value = TRUE)
    tok <- sub("^MY_TOKEN <- \"([^\"]*)\".*$", "\\1", tl[1] %||% "")
    if (nzchar(tok))
        Sys.setenv(OPENGWAS_JWT = tok)
}
if (!nzchar(Sys.getenv("OPENGWAS_JWT"))) stop("No OpenGWAS token (put it in MY_TOKEN in MR_UKB_drug_ADR.R).")
retry <- function(fun, what, waits = c(30, 90, 180, 300, 600)) {
    for (k in 0:length(waits)) {
        r <- tryCatch(list(ok = TRUE, v = fun()), error = function(e) list(ok = FALSE, e = conditionMessage(e)))
        if (r$ok)
            return(r$v)
        if (grepl("401|403|unauthori[sz]ed|jwt", r$e, ignore.case = TRUE))
            stop("TOKEN problem: ", r$e)
        if (k == length(waits))
            stop(r$e)
        msg("   ", what, ": connection problem - waiting ", waits[k + 1], " s")
        Sys.sleep(waits[k + 1])
    }
}
cached <- function(name, fun) {
    f <- file.path(CACHE, paste0(safe(name), ".rds"))
    if (file.exists(f))
        return(readRDS(f))
    v <- fun()
    saveRDS(v, f)
    v
}

GWAS <- list(LDL = list(cand = "ukb-d-30780_irnt", pattern = "LDL", label = "LDL cholesterol"), SBP = list(cand = "ukb-b-20175",
    pattern = "^Systolic blood pressure, automated", label = "Systolic blood pressure"), HBA1C = list(cand = "ukb-d-30750_irnt",
    pattern = "Glycated haemoglobin|HbA1c", label = "HbA1c"), CHD = list(cand = "ukb-d-I9_CHD", pattern = "coronary heart disease|ischaemic heart disease|I9_CHD",
    label = "Coronary heart disease (positive control)"), DIAB = list(cand = "ukb-b-10753", pattern = "^Diabetes diagnosed by doctor",
    label = "Diabetes (positive control)"))
GI_F <- file.path(ROOT, "cache", "mvmr", "opengwas_gwasinfo_all.rds")
GI <- if (file.exists(GI_F)) readRDS(GI_F) else cached("gwasinfo_all", function() retry(function() as.data.table(ieugwasr::gwasinfo()),
    "gwasinfo"))
GI <- as.data.table(GI)
UKB <- GI[grepl("^ukb-[abd]-", id) & grepl("European", population, ignore.case = TRUE)]
resolve <- function(k) {
    g <- GWAS[[k]]
    ok <- UKB[id == g$cand & grepl(g$pattern, trait, ignore.case = TRUE)]
    how <- "candidate ID"
    if (!nrow(ok)) {
        ok <- UKB[grepl(g$pattern, trait, ignore.case = TRUE) & !grepl("age|medication|treatment", trait,
            ignore.case = TRUE)]
        how <- "searched"
    }
    if (!nrow(ok))
        stop("No UK Biobank GWAS found for ", g$label)
    ok[, size := fifelse(!is.na(ncase), as.numeric(ncase), as.numeric(sample_size))]
    b <- ok[order(-size)][1]
    data.table(key_name = k, label = g$label, id = b$id, trait = b$trait, N = as.numeric(b$sample_size),
        ncase = as.numeric(b$ncase), ncontrol = as.numeric(b$ncontrol), how = how)
}
GU <- rbindlist(lapply(names(GWAS), resolve), fill = TRUE)
msg("GWAS used (please check):")
for (i in seq_len(nrow(GU))) msg("   ", GU$label[i], ": ", GU$id[i], " = '", GU$trait[i], "' [", GU$how[i],
    "]")
gid <- function(k) GU$id[GU$key_name == k]

ADR_LAB <- c(`ebi-a-GCST90013889` = "Cholelithiasis (GCST90013889)", `ukb-a-559` = "Cholelithiasis (ukb-a-559)",
    `ebi-a-GCST90013884` = "Insomnia", `ukb-b-5655` = "Dizziness (self-report)", `ukb-b-20542` = "Dizziness (ICD-10 R42)",
    `ukb-b-8855` = "Hypotension")
GALL <- c("ebi-a-GCST90013889", "ukb-a-559")
TARGETS <- rbindlist(list(data.table(gene = "HMGCR", drug = "Statins", marker = "LDL", outcomes = list(c(GALL,
    gid("CHD")))), data.table(gene = "NPC1L1", drug = "Ezetimibe", marker = "LDL", outcomes = list(c(GALL,
    gid("CHD")))), data.table(gene = "ACE", drug = "ACE inhibitors", marker = "SBP", outcomes = list(c("ukb-b-5655",
    "ukb-b-20542", "ukb-b-8855", gid("CHD")))), data.table(gene = c("PRKAA1", "PRKAA2", "PRKAB1", "PRKAB2",
    "PRKAG1", "PRKAG2", "PRKAG3", "GPD1", "ETFDH", "SLC47A1", "ACACB", "GDF15"), drug = "Metformin",
    marker = "HBA1C", outcomes = list(c(GALL, "ebi-a-GCST90013884", gid("DIAB"))))), fill = TRUE)

FALLBACK_POS <- list(HMGCR = c(5, 74632154, 74657929), NPC1L1 = c(7, 44552134, 44580929), ACE = c(17,
    61554422, 61575741))
gene_pos <- function(g) cached(paste0("pos_", g), function() {
    u <- sprintf("https://grch37.rest.ensembl.org/lookup/symbol/homo_sapiens/%s?content-type=application/json",
        g)
    j <- tryCatch(jsonlite::fromJSON(u), error = function(e) NULL)
    if (!is.null(j) && !is.null(j$start))
        return(list(chr = j$seq_region_name, start = j$start, end = j$end, ensg = j$id, src = "Ensembl GRCh37"))
    fb <- FALLBACK_POS[[g]]
    if (is.null(fb))
        stop("Could not get coordinates of ", g, " from Ensembl (check internet).")
    list(chr = as.character(fb[1]), start = fb[2], end = fb[3], ensg = NA, src = "built-in GRCh37")
})

KF <- file.path(ROOT, "cache", "case_fractions.csv")
KT <- if (file.exists(KF)) fread(KF) else data.table(id = character(), ncase = numeric(), ncontrol = numeric())
KT <- rbind(KT, GU[!is.na(ncase) & !id %in% KT$id, .(id, ncase, ncontrol)], fill = TRUE)
need <- setdiff(unique(unlist(TARGETS$outcomes)), KT$id)
if (length(need)) {
    gi <- as.data.table(GI)[id %in% need]
    for (cc in c("ncase", "ncontrol")) if (!cc %in% names(gi))
        gi[, (cc) := NA]
    KT <- rbind(KT, gi[, .(id, ncase = as.numeric(ncase), ncontrol = as.numeric(ncontrol))], fill = TRUE)
}
KT[, K := ncase/(ncase + ncontrol)]
cy_of <- function(i) {
    k <- KT$K[match(i, KT$id)]
    if (grepl("^ukb-", i) && is.finite(k))
        k * (1 - k)
    else 1
}
K_of <- function(i) KT$K[match(i, KT$id)]

cis_instruments <- function(gene, marker_id) cached(paste0("instr_", gene, "_", marker_id), function() {
    ps <- gene_pos(gene)
    reg <- sprintf("%s:%d-%d", ps$chr, max(1, as.integer(ps$start) - WINDOW), as.integer(ps$end) + WINDOW)
    a <- retry(function() as.data.table(ieugwasr::associations(reg, marker_id, proxies = 0)), paste("region",
        gene))
    if (!nrow(a))
        return(list(dat = NULL, region = reg, thr = NA, all = a))
    thr <- P_CIS
    s <- a[p < thr]
    if (!nrow(s)) {
        thr <- P_CIS2
        s <- a[p < thr]
    }
    if (!nrow(s))
        return(list(dat = NULL, region = reg, thr = NA, all = a))
    cl <- retry(function() ieugwasr::ld_clump(data.frame(rsid = s$rsid, pval = s$p, id = marker_id),
        clump_kb = CLUMP_KB, clump_r2 = CLUMP_R2, pop = "EUR"), paste("clump", gene))
    s <- s[rsid %in% cl$rsid][, Fstat := (beta/se)^2][Fstat > 10]
    if (!nrow(s))
        return(list(dat = NULL, region = reg, thr = thr, all = a))
    e <- format_data(as.data.frame(s), type = "exposure", snp_col = "rsid", beta_col = "beta", se_col = "se",
        effect_allele_col = "ea", other_allele_col = "nea", eaf_col = "eaf", pval_col = "p", samplesize_col = "n")
    e$exposure <- paste(gene, "->", marker_id)
    e$id.exposure <- paste0(gene, "_", marker_id)
    list(dat = e, region = reg, thr = thr, all = a, F = s$Fstat)
})

mr_one <- function(e, oid, gene, marker) {
    o <- cached(paste0("out_", gene, "_", oid), function() retry(function() extract_outcome_data(e$SNP,
        oid, proxies = TRUE, rsq = 0.8), paste("outcome", oid)))
    if (is.null(o) || !nrow(o))
        return(NULL)
    h <- suppressMessages(harmonise_data(e, o, action = 2))
    h <- h[h$mr_keep, ]
    if (!nrow(h))
        return(NULL)
    h$beta.exposure <- -h$beta.exposure
    cy <- cy_of(oid)
    h$beta.outcome <- h$beta.outcome/cy
    h$se.outcome <- h$se.outcome/cy
    meth <- if (nrow(h) == 1)
        "mr_wald_ratio"
    else if (nrow(h) == 2)
        "mr_ivw"
    else c("mr_ivw", "mr_egger_regression", "mr_weighted_median")
    m <- as.data.table(suppressMessages(mr(h, method_list = meth)))
    het <- if (nrow(h) >= 3)
        tryCatch(as.data.table(mr_heterogeneity(h))[method == "Inverse variance weighted"], error = function(e) NULL)
    else NULL
    main <- m[method %in% c("Inverse variance weighted", "Wald ratio")][1]
    data.table(gene = gene, outcome_id = oid, nsnp = nrow(h), method = main$method, b = main$b, se = main$se,
        p = main$pval, OR = exp(main$b), lci = exp(main$b - 1.96 * main$se), uci = exp(main$b + 1.96 *
            main$se), egger_p = m[method == "MR Egger", pval][1] %||% NA_real_, wm_OR = exp(m[method ==
            "Weighted median", b][1] %||% NA_real_), wm_p = m[method == "Weighted median", pval][1] %||%
            NA_real_, Q_p = het$Q_pval %||% NA_real_)
}

coloc_one <- function(ins, marker_id, oid, gene) {
    if (!HAS_COLOC)
        return(NULL)
    cached(paste0("coloc_", gene, "_", oid), function() {
        a <- ins$all[!is.na(beta) & !is.na(se) & se > 0]
        b <- retry(function() as.data.table(ieugwasr::associations(ins$region, oid, proxies = 0)), paste("coloc region",
            oid))
        b <- b[!is.na(beta) & !is.na(se) & se > 0]
        cy <- cy_of(oid)
        b[, `:=`(beta = beta/cy, se = se/cy)]
        m <- merge(a[, .(rsid, b1 = beta, s1 = se, n1 = n, ea1 = ea)], b[, .(rsid, b2 = beta, s2 = se,
            n2 = n, ea2 = ea)], by = "rsid")
        m <- m[!duplicated(rsid)]
        if (nrow(m) < 50)
            return(data.table(gene = gene, outcome_id = oid, coloc_nsnp = nrow(m), PP.H3 = NA, PP.H4 = NA))
        k <- K_of(oid)
        d1 <- list(beta = m$b1, varbeta = m$s1^2, snp = m$rsid, type = "quant", sdY = 1, N = max(m$n1,
            na.rm = TRUE))
        d2 <- if (is.finite(k))
            list(beta = m$b2, varbeta = m$s2^2, snp = m$rsid, type = "cc", s = k, N = max(m$n2, na.rm = TRUE))
        else list(beta = m$b2, varbeta = m$s2^2, snp = m$rsid, type = "quant", sdY = 1, N = max(m$n2,
            na.rm = TRUE))
        r <- tryCatch({
            invisible(utils::capture.output(cr <- suppressWarnings(suppressMessages(coloc::coloc.abf(d1,
                d2)))))
            cr$summary
        }, error = function(e) NULL)
        if (is.null(r))
            return(data.table(gene = gene, outcome_id = oid, coloc_nsnp = nrow(m), PP.H3 = NA, PP.H4 = NA))
        data.table(gene = gene, outcome_id = oid, coloc_nsnp = nrow(m), PP.H3 = r[["PP.H3.abf"]], PP.H4 = r[["PP.H4.abf"]])
    })
}

RES <- list()
COL <- list()
INS <- list()
for (i in seq_len(nrow(TARGETS))) {
    t <- TARGETS[i]
    mid <- gid(t$marker)
    ins <- tryCatch(cis_instruments(t$gene, mid), error = function(e) {
        msg("   PROBLEM ", t$gene, ": ", conditionMessage(e))
        NULL
    })
    if (is.null(ins) || is.null(ins$dat)) {
        msg("  ", t$gene, ": no cis instrument with F > 10 - skipped")
        INS[[t$gene]] <- data.table(gene = t$gene, drug = t$drug, marker = t$marker, nsnp = 0L)
        next
    }
    ps <- gene_pos(t$gene)
    INS[[t$gene]] <- data.table(gene = t$gene, drug = t$drug, marker = GU[key_name == t$marker, label],
        marker_id = mid, region = ins$region, coords = ps$src, threshold = ins$thr, nsnp = nrow(ins$dat),
        mean_F = mean(ins$F), SNPs = paste(ins$dat$SNP, collapse = ";"))
    msg("  ", t$gene, " (", t$drug, "): ", nrow(ins$dat), " cis-SNP(s), P < ", ins$thr, ", mean F = ",
        round(mean(ins$F)))
    for (oid in unlist(t$outcomes)) {
        r <- tryCatch(mr_one(ins$dat, oid, t$gene, t$marker), error = function(e) {
            msg("   PROBLEM ", t$gene, " -> ", oid, ": ", conditionMessage(e))
            NULL
        })
        if (is.null(r))
            msg("     -> ", if (oid %in% names(ADR_LAB))
                ADR_LAB[[oid]]
            else oid, ": instrument SNP(s) not available in this outcome GWAS")
        if (!is.null(r)) {
            RES[[length(RES) + 1]] <- cbind(r, drug = t$drug, marker = t$marker)
            msg("     -> ", if (oid %in% names(ADR_LAB))
                ADR_LAB[[oid]]
            else oid, ": OR ", round(r$OR, 2), " (", round(r$lci, 2), "-", round(r$uci, 2), "), P ",
                fp(r$p))
        }
        cc <- tryCatch(coloc_one(ins, mid, oid, t$gene), error = function(e) NULL)
        if (!is.null(cc))
            COL[[length(COL) + 1]] <- cc
    }
}
R <- rbindlist(RES, fill = TRUE)
C <- rbindlist(COL, fill = TRUE)
IN <- rbindlist(INS, fill = TRUE)
if (!nrow(R)) stop("No drug-target MR result could be computed (see messages).")
if (nrow(C)) R <- merge(R, C, by = c("gene", "outcome_id"), all.x = TRUE) else R[, `:=`(PP.H3 = NA_real_,
    PP.H4 = NA_real_)]
R[, outcome := vapply(outcome_id, function(i) {
    l <- ADR_LAB[i]
    if (!is.na(l))
        l
    else {
        g <- GU$label[match(i, GU$id)]
        if (is.na(g))
            i
        else g
    }
}, "")]
R[, control := outcome_id %in% GU[key_name %in% c("CHD", "DIAB"), id]]
R[control == FALSE, FDR_q := p.adjust(p, "BH")]
R[, evidence := fifelse(control, fifelse(p < ALPHA, "Positive control works", "Positive control NOT reproduced - weak proxy"),
    fifelse(p < ALPHA & !is.na(PP.H4) & PP.H4 > 0.8, "MR + colocalisation (strong)", fifelse(p < ALPHA &
        !is.na(PP.H4) & PP.H4 > 0.5, "MR + likely colocalisation", fifelse(p < ALPHA, "MR only (no colocalisation support)",
        "No evidence"))))]
setorder(R, drug, gene, control, outcome)

README <- data.table(Item = c("Design", "Instruments", "Effect scale", "Positive controls", "Colocalisation",
    "Multiple testing", "Note"), Detail = c("Drug-target (cis) MR in UK Biobank: variants within +/-100 kb of the target gene (GRCh37), weighted by the drug's biomarker GWAS.",
    sprintf("P < %g (fallback %g, flagged in 'threshold'), clumped r2 < %g within %d kb (EUR), F > 10.",
        P_CIS, P_CIS2, CLUMP_R2, CLUMP_KB), "Odds ratio of the outcome per 1-SD LOWER biomarker through the target gene (mimicking the drug). Linear UK Biobank outcomes converted to log-odds.",
    "HMGCR/NPC1L1/ACE -> coronary heart disease; metformin targets -> diabetes. A target whose positive control fails is a weak proxy.",
    "coloc.abf on the same region (default priors). PP.H4 > 0.8 = shared causal variant; PP.H3 high = distinct variants.",
    "Benjamini-Hochberg FDR across all non-control target-outcome tests.", "cis-SNPs at r2 < 0.1 can still be weakly correlated; IVW may be slightly over-precise. Wald ratio when only one SNP."))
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
    addS("DrugTarget_MR", R)
    addS("Instruments", IN)
    addS("GWAS_used", GU)
    openxlsx::saveWorkbook(wb, file.path(OUT, "DrugTarget_results.xlsx"), overwrite = TRUE)
} else {
    fwrite(R, file.path(OUT, "DrugTarget_MR.csv"))
    fwrite(IN, file.path(OUT, "DrugTarget_instruments.csv"))
}

IS_MAC <- Sys.info()[["sysname"]] == "Darwin" && isTRUE(capabilities("aqua"))
PDF_DEV <- if (IS_MAC) {
    function(filename, width, height, ...) grDevices::quartz(type = "pdf", file = filename, width = width,
        height = height)
} else {
    function(filename, width, height, ...) grDevices::pdf(filename, width, height, useDingbats = FALSE)
}
P <- copy(R)[, lab := sprintf("%s (%s)", gene, drug)]
P[, outcome := factor(outcome, unique(c(setdiff(unique(outcome), unique(outcome[control])), unique(outcome[control]))))]
P[, kind := factor(fifelse(control, "Positive control", fifelse(evidence == "No evidence", "ADR outcome",
    "ADR outcome, P < 0.05")), c("ADR outcome, P < 0.05", "ADR outcome", "Positive control"))]
P[, lab := factor(lab, rev(unique(P[order(drug, gene), lab])))]
xl <- range(c(P$lci, P$uci, 1), na.rm = TRUE)
xl <- c(max(0.1, xl[1]/1.2), min(10, xl[2] * 1.2))
P[, `:=`(loc = pmax(lci, xl[1]), hic = pmin(uci, xl[2]))]
g <- ggplot(P, aes(OR, lab)) + geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.3, colour = "grey40") +
    geom_linerange(aes(xmin = loc, xmax = hic), linewidth = 0.4, colour = "grey30") + geom_point(aes(shape = kind,
    fill = kind), size = 1.8, colour = "grey10") + scale_shape_manual(values = c(`ADR outcome, P < 0.05` = 22,
    `ADR outcome` = 22, `Positive control` = 21), name = NULL) + scale_fill_manual(values = c(`ADR outcome, P < 0.05` = "#0B4F8A",
    `ADR outcome` = "white", `Positive control` = "grey60"), name = NULL) + facet_grid(. ~ outcome, labeller = label_wrap_gen(16)) +
    scale_x_log10() + coord_cartesian(xlim = xl) + labs(x = "Odds ratio (95% CI) per 1-SD lower biomarker through the target gene",
    y = NULL) + theme_classic(base_size = 8) + theme(axis.text = element_text(size = 7, colour = "black"),
    strip.background = element_blank(), strip.text = element_text(size = 7, face = "bold"), legend.position = "bottom",
    panel.spacing = unit(2, "mm"), panel.border = element_rect(fill = NA, colour = "grey85", linewidth = 0.3),
    axis.line = element_blank())
h <- 1.6 + 0.22 * length(unique(P$lab))
w <- 7.2
tryCatch(ggsave(file.path(OUT, "Fig5_drug_target_MR.pdf"), g, width = w, height = h, device = PDF_DEV),
    error = function(e) msg("PDF failed: ", conditionMessage(e)))
ggsave(file.path(OUT, "Fig5_drug_target_MR.png"), g, width = w, height = h, dpi = 600, bg = "white")
writeLines(c("Figure 5. Drug-target Mendelian randomization in UK Biobank.", "Odds ratios (95% CI) per 1-SD lower LDL cholesterol (HMGCR, NPC1L1), systolic blood pressure (ACE) or HbA1c (metformin targets) proxied by cis-variants within +/-100 kb of each gene. Filled squares: P < 0.05; open squares: P >= 0.05; grey circles: positive-control outcomes (coronary heart disease; diabetes). Colocalisation posterior probabilities are given in Supplementary Table (DrugTarget_results.xlsx)."),
    file.path(OUT, "Fig5_legend.txt"))
msg("==== DONE ====  targets with instruments: ", sum(IN$nsnp > 0), "/", nrow(IN), " | ADR tests with P<0.05: ",
    sum(!R$control & R$p < ALPHA), " | results: ", OUT)
