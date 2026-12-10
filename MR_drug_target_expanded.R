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
CACHE <- file.path(ROOT, "cache", "drugtarget")
OUT <- "DrugTarget_expanded"
if (!dir.exists(file.path(ROOT, "cache", "pairs"))) stop("Run setwd(\"path/to/MR_ADR_pipeline\") first.")
for (d in c(OUT, CACHE)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
LOGF <- file.path(OUT, sprintf("log_%s.txt", format(Sys.time(), "%Y%m%d_%H%M")))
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
            stop("TOKEN problem (expired?): make a new token at https://api.opengwas.io. ", r$e)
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
tryCatch(invisible(ieugwasr::user()), error = function(e) stop("OpenGWAS token rejected - make a new one at https://api.opengwas.io. ",
    conditionMessage(e)))

GI_F <- file.path(ROOT, "cache", "mvmr", "opengwas_gwasinfo_all.rds")
GI <- as.data.table(if (file.exists(GI_F)) readRDS(GI_F) else cached("gwasinfo_all", function() retry(function() as.data.table(ieugwasr::gwasinfo()),
    "gwasinfo")))
UKBGI <- GI[grepl("^ukb-[abd]-", id) & grepl("European", population, ignore.case = TRUE)]
BBJGI <- GI[grepl("East Asian", population, ignore.case = TRUE) & grepl("^bbj-a-|^ebi-a-GCST9001", id)]
MARKERS <- list(LDL = list("UKB", "ukb-d-30780_irnt", "LDL direct|LDL cholesterol", "LDL cholesterol"),
    SBP = list("UKB", "ukb-b-20175", "^Systolic blood pressure, automated", "Systolic blood pressure"),
    HBA1C = list("UKB", "ukb-d-30750_irnt", "Glycated haemoglobin|HbA1c", "HbA1c"), URATE = list("UKB",
        "ukb-d-30880_irnt", "^Urate", "Serum urate"), HR = list("UKB", "", "^Pulse rate, automated reading",
        "Heart rate"), FEV1 = list("UKB", "", "Forced expiratory volume in 1-second \\(FEV1\\), Best measure|^Forced expiratory volume in 1-second \\(FEV1\\)$",
        "FEV1"), CHD = list("UKB", "ukb-d-I9_CHD", "coronary heart disease|ischaemic heart disease|I9_CHD",
        "Coronary heart disease"), DIAB = list("UKB", "ukb-b-10753", "^Diabetes diagnosed by doctor",
        "Diabetes"), GOUT = list("UKB", "", "gout", "Gout"), ASTHMA = list("UKB", "ukb-b-18113", "asthma",
        "Asthma"), BBJ_LDL = list("BBJ", "", "^LDL cholesterol|^LDL-C|Low density lipoprotein", "LDL cholesterol (BBJ)"),
    BBJ_CAD = list("BBJ", "", "^Coronary artery disease", "Coronary artery disease (BBJ)"), BBJ_GALL = list("BBJ",
        "ebi-a-GCST90018599", "Cholelithiasis|gallstone", "Cholelithiasis (BBJ)"))
resolve <- function(k) {
    g <- MARKERS[[k]]
    pool <- if (g[[1]] == "UKB")
        UKBGI
    else BBJGI
    ok <- pool[id == g[[2]]]
    how <- "candidate ID"
    if (!nrow(ok)) {
        ok <- pool[grepl(g[[3]], trait, ignore.case = TRUE) & !grepl("age |medication|treatment|operation|father|mother|sibling",
            trait, ignore.case = TRUE)]
        how <- "searched"
    }
    if (!nrow(ok)) {
        msg("   NOT FOUND on OpenGWAS: ", g[[4]], " - targets using it are skipped")
        return(NULL)
    }
    ok[, size := fifelse(!is.na(ncase), as.numeric(ncase), as.numeric(sample_size))]
    b <- ok[order(-size)][1]
    data.table(key_name = k, cohort = g[[1]], label = g[[4]], id = b$id, trait = b$trait, N = as.numeric(b$sample_size),
        ncase = as.numeric(b$ncase %||% NA), ncontrol = as.numeric(b$ncontrol %||% NA), how = how)
}
GU <- rbindlist(lapply(names(MARKERS), resolve), fill = TRUE)
msg("GWAS used (please check):")
for (i in seq_len(nrow(GU))) msg("   ", GU$label[i], ": ", GU$id[i], " = '", GU$trait[i], "' [", GU$how[i],
    "]")
gid <- function(k) GU$id[GU$key_name == k][1] %||% NA_character_

ADRS <- data.table(id = c("ebi-a-GCST90013889", "ukb-a-559", "ukb-b-3229", "ukb-b-11664", "ukb-b-11748",
    "ebi-a-GCST90013899", "ebi-a-GCST90013949", "ebi-a-GCST90013885", "ebi-a-GCST90013884", "ukb-b-4824",
    "ukb-b-5655", "ukb-b-20542", "ukb-a-383", "ukb-b-8855", "ukb-d-ASTHMA_MEDICATIO_COMORB", "ukb-d-PULM_MEDICATIO_COMORB"),
    label = c("Cholelithiasis (GCST90013889)", "Cholelithiasis (ukb-a-559)", "Agranulocytosis", "Bradycardia",
        "Supraventricular tachycardia", "Allergy/anaphylaxis (GCST90013899)", "Allergy/anaphylaxis (GCST90013949)",
        "Psoriasis", "Insomnia", "Noninfective gastroenteritis/colitis", "Dizziness (self-report)", "Dizziness (ICD-10 R42)",
        "Tinnitus", "Hypotension", "Asthma medication adverse effects", "Pulmonary medication adverse effects"))

STATINS <- c("ukb-b-10008", "ukb-b-11268", "ukb-b-18062", "ukb-b-13664")
T0 <- function(gene, drug, marker, dir, control, drugs, class) data.table(gene = gene, drug = drug, marker = marker,
    dir = dir, control = control, drug_ids = list(drugs), class = class)
TARGETS <- rbindlist(list(T0("HMGCR", "Statins", "LDL", -1, "CHD", STATINS, "Lipid-lowering"), T0("NPC1L1",
    "Ezetimibe", "LDL", -1, "CHD", c("ukb-b-6474", STATINS), "Lipid-lowering"), T0("PCSK9", "PCSK9 inhibitors (comparator)",
    "LDL", -1, "CHD", STATINS, "Lipid-lowering"), T0("LDLR", "LDLR (comparator)", "LDL", -1, "CHD", STATINS,
    "Lipid-lowering"), T0("APOB", "APOB (comparator)", "LDL", -1, "CHD", STATINS, "Lipid-lowering"),
    T0("CETP", "CETP inhibitors (comparator)", "LDL", -1, "CHD", STATINS, "Lipid-lowering"), T0("GW_LDL",
        "Genome-wide LDL-C", "LDL", -1, "CHD", STATINS, "Lipid-lowering"), T0("ACE", "ACE inhibitors",
        "SBP", -1, "CHD", c("ukb-b-11895", "ukb-b-12095"), "Antihypertensive"), T0("CACNA1C", "Amlodipine (CCB)",
        "SBP", -1, "CHD", "ukb-b-9207", "Antihypertensive"), T0("CACNA1D", "Amlodipine (CCB)", "SBP",
        -1, "CHD", "ukb-b-9207", "Antihypertensive"), T0("CACNB2", "Amlodipine (CCB)", "SBP", -1, "CHD",
        "ukb-b-9207", "Antihypertensive"), T0("SLC12A3", "Thiazides", "SBP", -1, "CHD", "ukb-b-18799",
        "Antihypertensive"), T0("ADRB1", "Atenolol (beta-blocker)", "HR", -1, "CHD", "ukb-b-11632", "Antihypertensive"),
    T0("ABCC8", "Gliclazide (sulfonylurea)", "HBA1C", -1, "DIAB", "ukb-b-8602", "Glucose-lowering"),
    T0("KCNJ11", "Gliclazide (sulfonylurea)", "HBA1C", -1, "DIAB", "ukb-b-8602", "Glucose-lowering"),
    T0(c("PRKAA1", "PRKAA2", "PRKAB1", "PRKAB2", "PRKAG1", "PRKAG2", "PRKAG3", "GPD1", "ETFDH", "SLC47A1",
        "ACACB", "GDF15"), "Metformin", "HBA1C", -1, "DIAB", "ukb-b-14609", "Glucose-lowering"), T0("XDH",
        "Allopurinol", "URATE", -1, "GOUT", "ukb-b-15895", "Urate-lowering"), T0("ADRB2", "Salbutamol (exploratory)",
        "FEV1", +1, "ASTHMA", "ukb-b-12301", "Bronchodilator")), fill = TRUE)
TARGETS[, marker_id := vapply(marker, gid, "")][, control_id := vapply(control, gid, "")]
miss <- TARGETS[is.na(marker_id)]
if (nrow(miss)) msg("Skipped (biomarker GWAS not found): ", paste(miss$gene, collapse = ", "))
TARGETS <- TARGETS[!is.na(marker_id)]

UP <- rbindlist(lapply(list.files(file.path(ROOT, "cache", "pairs"), "\\.rds$", full.names = TRUE), function(f) readRDS(f)$row),
    fill = TRUE)[status == "Run"]
UP[, FDR_q := p.adjust(p, "BH")]
prim_of <- function(ids) unique(UP[drug_id %in% ids & FDR_q < ALPHA, adr_id])
TARGETS[, primary := lapply(drug_ids, prim_of)]
for (i in seq_len(nrow(TARGETS))) if (length(TARGETS$primary[[i]])) msg("   primary for ", TARGETS$gene[i],
    ": ", paste(ADRS$label[match(TARGETS$primary[[i]], ADRS$id)], collapse = "; "))

FALLBACK_POS <- list(HMGCR = c(5, 74632154, 74657929), NPC1L1 = c(7, 44552134, 44580929), ACE = c(17,
    61554422, 61575741), PCSK9 = c(1, 55505221, 55530525), LDLR = c(19, 11200038, 11244492), APOB = c(2,
    21224301, 21266945), CETP = c(16, 56995762, 57017757))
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
KT <- if (file.exists(KF)) fread(KF)[, .(id, ncase = as.numeric(ncase), ncontrol = as.numeric(ncontrol))] else data.table(id = character(),
    ncase = numeric(), ncontrol = numeric())
allo <- unique(c(ADRS$id, TARGETS$control_id, gid("BBJ_GALL"), gid("BBJ_CAD")))
gi2 <- GI[id %in% setdiff(allo, KT$id)]
for (cc in c("ncase", "ncontrol")) if (!cc %in% names(gi2)) gi2[, (cc) := NA]
KT <- rbind(KT, gi2[, .(id, ncase = as.numeric(ncase), ncontrol = as.numeric(ncontrol))], fill = TRUE)[,
    K := ncase/(ncase + ncontrol)]
cy_of <- function(i) {
    k <- KT$K[match(i, KT$id)]
    if (grepl("^ukb-", i) && is.finite(k))
        k * (1 - k)
    else 1
}
K_of <- function(i) KT$K[match(i, KT$id)]
N_of <- function(i) as.numeric(GI$sample_size[match(i, GI$id)])

fmt_exp <- function(s, lab) {
    e <- format_data(as.data.frame(s), type = "exposure", snp_col = "rsid", beta_col = "beta", se_col = "se",
        effect_allele_col = "ea", other_allele_col = "nea", eaf_col = "eaf", pval_col = "p", samplesize_col = "n")
    e$exposure <- lab
    e$id.exposure <- safe(lab)
    e
}
cis_instruments <- function(gene, marker_id, pop, key = paste0("instr_", gene, "_", marker_id)) cached(key,
    function() {
        ps <- gene_pos(gene)
        reg <- sprintf("%s:%d-%d", ps$chr, max(1, as.integer(ps$start) - WINDOW), as.integer(ps$end) +
            WINDOW)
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
            clump_kb = CLUMP_KB, clump_r2 = CLUMP_R2, pop = pop), paste("clump", gene))
        s <- s[rsid %in% cl$rsid][, Fstat := (beta/se)^2][Fstat > 10]
        if (!nrow(s))
            return(list(dat = NULL, region = reg, thr = thr, all = a))
        list(dat = fmt_exp(s, paste(gene, marker_id)), region = reg, thr = thr, all = a, F = s$Fstat)
    })
gw_instruments <- function(marker_id, pop) cached(paste0("instr_GW_", marker_id, "_", pop), function() {
    if (pop == "EUR") {
        s <- retry(function() as.data.table(ieugwasr::tophits(marker_id, pval = 5e-08, clump = 1, r2 = 0.001,
            kb = 10000)), "genome-wide LDL")
    }
    else {
        d <- retry(function() as.data.table(ieugwasr::tophits(marker_id, pval = 5e-08, clump = 0)), "genome-wide LDL")
        cl <- retry(function() ieugwasr::ld_clump(data.frame(rsid = d$rsid, pval = d$p, id = marker_id),
            clump_kb = 10000, clump_r2 = 0.001, pop = pop), "clump GW")
        s <- d[rsid %in% cl$rsid]
    }
    s <- s[, Fstat := (beta/se)^2][Fstat > 10]
    list(dat = fmt_exp(s, paste("GW", marker_id)), region = NA, thr = 5e-08, all = NULL, F = s$Fstat)
})

mr_one <- function(e, oid, key, dir, proxies) {
    o <- cached(paste0("out_", key, "_", oid), function() retry(function() extract_outcome_data(e$SNP,
        oid, proxies = proxies, rsq = 0.8), paste("outcome", oid)))
    if (is.null(o) || !nrow(o))
        return(NULL)
    h <- suppressMessages(harmonise_data(e, o, action = 2))
    h <- h[h$mr_keep, ]
    if (!nrow(h))
        return(NULL)
    h$beta.exposure <- dir * h$beta.exposure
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
    data.table(outcome_id = oid, nsnp = nrow(h), method = main$method, b = main$b, se = main$se, p = main$pval,
        OR = exp(main$b), lci = exp(main$b - 1.96 * main$se), uci = exp(main$b + 1.96 * main$se), egger_p = m[method ==
            "MR Egger", pval][1] %||% NA_real_, wm_OR = exp(m[method == "Weighted median", b][1] %||%
            NA_real_), wm_p = m[method == "Weighted median", pval][1] %||% NA_real_, Q_p = het$Q_pval %||%
            NA_real_)
}
coloc_one <- function(ins, marker_id, oid, key) {
    if (!HAS_COLOC || is.null(ins$all) || is.na(ins$region))
        return(NULL)
    cached(paste0("coloc_", key, "_", oid), function() {
        a <- ins$all[!is.na(beta) & !is.na(se) & se > 0]
        b <- retry(function() as.data.table(ieugwasr::associations(ins$region, oid, proxies = 0)), paste("coloc region",
            oid))
        if (!nrow(b))
            return(data.table(outcome_id = oid, coloc_nsnp = 0L, PP.H3 = NA_real_, PP.H4 = NA_real_))
        b <- b[!is.na(beta) & !is.na(se) & se > 0]
        cy <- cy_of(oid)
        b[, `:=`(beta = beta/cy, se = se/cy)]
        m <- merge(a[, .(rsid, b1 = beta, s1 = se, n1 = n)], b[, .(rsid, b2 = beta, s2 = se, n2 = n)],
            by = "rsid")[!duplicated(rsid)]
        if (nrow(m) < 50)
            return(data.table(outcome_id = oid, coloc_nsnp = nrow(m), PP.H3 = NA_real_, PP.H4 = NA_real_))
        nn <- function(x, id) {
            v <- suppressWarnings(max(as.numeric(x), na.rm = TRUE))
            if (is.finite(v))
                v
            else N_of(id)
        }
        k <- K_of(oid)
        d1 <- list(beta = m$b1, varbeta = m$s1^2, snp = m$rsid, type = "quant", sdY = 1, N = nn(m$n1,
            marker_id))
        d2 <- if (is.finite(k))
            list(beta = m$b2, varbeta = m$s2^2, snp = m$rsid, type = "cc", s = k, N = nn(m$n2, oid))
        else list(beta = m$b2, varbeta = m$s2^2, snp = m$rsid, type = "quant", sdY = 1, N = nn(m$n2,
            oid))
        r <- tryCatch({
            invisible(utils::capture.output(cr <- suppressWarnings(suppressMessages(coloc::coloc.abf(d1,
                d2)))))
            cr$summary
        }, error = function(e) NULL)
        data.table(outcome_id = oid, coloc_nsnp = nrow(m), PP.H3 = if (is.null(r))
            NA_real_
        else r[["PP.H3.abf"]], PP.H4 = if (is.null(r))
            NA_real_
        else r[["PP.H4.abf"]])
    })
}
olab <- function(i) {
    l <- ADRS$label[match(i, ADRS$id)]
    if (!is.na(l))
        l
    else {
        g <- GU$label[match(i, GU$id)]
        if (is.na(g))
            i
        else g
    }
}

msg("==== UK Biobank: ", nrow(TARGETS), " targets x (16 ADRs + positive control) ====")
RES <- list()
INS <- list()
for (i in seq_len(nrow(TARGETS))) {
    t <- TARGETS[i]
    key <- t$gene
    ins <- tryCatch(if (t$gene == "GW_LDL")
        gw_instruments(t$marker_id, "EUR")
    else cis_instruments(t$gene, t$marker_id, "EUR"), error = function(e) {
        msg("   PROBLEM ", t$gene, ": ", conditionMessage(e))
        NULL
    })
    if (is.null(ins) || is.null(ins$dat) || !nrow(ins$dat)) {
        msg("  ", t$gene, ": no instrument with F > 10 - skipped")
        INS[[key]] <- data.table(cohort = "UK Biobank", gene = t$gene, drug = t$drug, marker = t$marker,
            nsnp = 0L)
        next
    }
    INS[[key]] <- data.table(cohort = "UK Biobank", gene = t$gene, drug = t$drug, marker = t$marker,
        marker_id = t$marker_id, region = ins$region, threshold = ins$thr, nsnp = nrow(ins$dat), mean_F = mean(ins$F),
        SNPs = paste(head(ins$dat$SNP, 50), collapse = ";"))
    msg("  ", t$gene, " (", t$drug, "): ", nrow(ins$dat), " SNP(s), P < ", ins$thr, ", mean F = ", round(mean(ins$F)))
    for (oid in unique(c(t$control_id, ADRS$id))) {
        r <- tryCatch(mr_one(ins$dat, oid, key, t$dir, TRUE), error = function(e) {
            msg("   PROBLEM ", t$gene, " -> ", oid, ": ", conditionMessage(e))
            NULL
        })
        if (is.null(r))
            next
        isc <- oid == t$control_id
        if (isc || r$p < ALPHA) {
            cc <- tryCatch(coloc_one(ins, t$marker_id, oid, key), error = function(e) NULL)
            if (!is.null(cc))
                r <- cbind(r, cc[, .(coloc_nsnp, PP.H3, PP.H4)])
            msg("     -> ", olab(oid), if (isc)
                " [control]"
            else "", ": OR ", round(r$OR, 2), " (", round(r$lci, 2), "-", round(r$uci, 2), "), P ", fp(r$p),
                if (!is.null(r$PP.H4) && is.finite(r$PP.H4))
                  sprintf(", PP.H4 %.2f", r$PP.H4)
                else "")
        }
        RES[[length(RES) + 1]] <- cbind(data.table(cohort = "UK Biobank", gene = t$gene, drug = t$drug,
            class = t$class, marker = t$marker, control = isc, primary = oid %in% t$primary[[1]]), r)
    }
}
R <- rbindlist(RES, fill = TRUE)
if (!nrow(R)) stop("No drug-target MR result could be computed (see messages).")
for (cc in c("coloc_nsnp", "PP.H3", "PP.H4")) if (!cc %in% names(R)) R[, (cc) := NA_real_]
R[, outcome := vapply(outcome_id, olab, "")]
CTRL <- R[control == TRUE, .(gene, control_OR = OR, control_p = p)]
R <- merge(R, CTRL, by = "gene", all.x = TRUE)
R[, target_valid := !is.na(control_p) & control_p < ALPHA & control_OR < 1]
R[control == FALSE & primary == TRUE, FDR_primary := p.adjust(p, "BH")]
R[control == FALSE & primary == FALSE, FDR_exploratory := p.adjust(p, "BH")]
R[, FDR_q := fifelse(primary, FDR_primary, FDR_exploratory)]
R[, evidence := fifelse(control, fifelse(target_valid, "Positive control works", "Positive control NOT reproduced - weak proxy"),
    fifelse(p >= ALPHA, "No evidence", fifelse(!target_valid, "P < 0.05 but target invalid (control fails)",
        fifelse(!is.na(PP.H4) & PP.H4 > 0.8, "MR + colocalisation (strong)", fifelse(!is.na(PP.H4) &
            PP.H4 > 0.5, "MR + likely colocalisation", "MR only (no colocalisation support)")))))]
R[, tier := fifelse(control, "Positive control", fifelse(primary, "Primary", "Exploratory"))]
setorder(R, class, gene, -control, -primary, p)

B <- NULL
BINS <- NULL
if (!is.na(gid("BBJ_LDL")) && !is.na(gid("BBJ_GALL"))) {
    msg("==== BioBank Japan replication: LDL targets -> cholelithiasis (EAS LD, no proxies) ====")
    bl <- list()
    bi <- list()
    for (g in c("HMGCR", "PCSK9", "NPC1L1", "GW_LDL")) {
        key <- paste0("BBJ_", g)
        ins <- tryCatch(if (g == "GW_LDL")
            gw_instruments(gid("BBJ_LDL"), "EAS")
        else cis_instruments(g, gid("BBJ_LDL"), "EAS", key = paste0("instr_", key)), error = function(e) {
            msg("   PROBLEM BBJ ", g, ": ", conditionMessage(e))
            NULL
        })
        if (is.null(ins) || is.null(ins$dat) || !nrow(ins$dat)) {
            msg("  BBJ ", g, ": no instrument - skipped")
            next
        }
        bi[[g]] <- data.table(cohort = "BioBank Japan", gene = g, marker_id = gid("BBJ_LDL"), threshold = ins$thr,
            nsnp = nrow(ins$dat), mean_F = mean(ins$F))
        msg("  BBJ ", g, ": ", nrow(ins$dat), " SNP(s), mean F = ", round(mean(ins$F)))
        for (oid in na.omit(c(gid("BBJ_CAD"), gid("BBJ_GALL")))) {
            r <- tryCatch(mr_one(ins$dat, oid, key, -1, FALSE), error = function(e) {
                msg("   PROBLEM BBJ ", g, " -> ", oid, ": ", conditionMessage(e))
                NULL
            })
            if (is.null(r))
                next
            cc <- tryCatch(coloc_one(ins, gid("BBJ_LDL"), oid, key), error = function(e) NULL)
            if (!is.null(cc))
                r <- cbind(r, cc[, .(coloc_nsnp, PP.H3, PP.H4)])
            bl[[length(bl) + 1]] <- cbind(data.table(cohort = "BioBank Japan", gene = g, control = oid ==
                gid("BBJ_CAD"), outcome = olab(oid)), r)
            msg("     -> ", olab(oid), ": OR ", round(r$OR, 2), " (", round(r$lci, 2), "-", round(r$uci,
                2), "), P ", fp(r$p))
        }
    }
    B <- rbindlist(bl, fill = TRUE)
    BINS <- rbindlist(bi, fill = TRUE)
    if (nrow(B))
        for (cc in c("coloc_nsnp", "PP.H3", "PP.H4")) if (!cc %in% names(B))
            B[, (cc) := NA_real_]
} else msg("BBJ LDL or cholelithiasis GWAS not found on OpenGWAS - BBJ replication skipped.")

IN <- rbind(rbindlist(INS, fill = TRUE), BINS, fill = TRUE)
README <- data.table(Item = c("Design", "Instruments", "Effect scale", "Positive controls", "Target validity",
    "Tiers and FDR", "Colocalisation", "BBJ replication", "Not feasible"), Detail = c("Drug-target (cis) MR: variants within +/-100 kb of the target gene (GRCh37), weighted by the drug's biomarker GWAS from the same cohort as the outcome.",
    sprintf("P < %g (fallback %g), clumped r2 < %g within %d kb, F > 10. Genome-wide LDL-C: P < 5e-8, r2 < 0.001 within 10 Mb.",
        P_CIS, P_CIS2, CLUMP_R2, CLUMP_KB), "OR per 1-SD change in the biomarker in the drug's direction (lower LDL/SBP/heart rate/HbA1c/urate; higher FEV1 for ADRB2). Linear UK Biobank outcomes converted to log-odds.",
    "LDL/SBP/heart-rate targets -> coronary heart disease; HbA1c targets -> diabetes; XDH -> gout; ADRB2 -> asthma.",
    "A target is valid only if its drug-like effect lowers the treated disease (control P < 0.05, OR < 1). ADR results of invalid targets are not interpreted.",
    "Primary = ADRs FDR-significant for the target's drug in the UK Biobank drug-use MR (LDL comparators take the statin ADRs); exploratory = all other tests. BH-FDR within each tier.",
    "coloc.abf (default priors) on the cis region for every test with P < 0.05 and for controls. PP.H4 > 0.8 = shared causal variant.",
    "BBJ LDL GWAS -> BBJ cholelithiasis and coronary artery disease; East Asian LD; no proxies.", "Aspirin (PTGS1), warfarin (VKORC1), levothyroxine (THRB), methotrexate (DHFR), paracetamol and insulin: no suitable UK Biobank biomarker GWAS."))
if (HAS_XL) {
    wb <- openxlsx::createWorkbook()
    hs <- openxlsx::createStyle(fontColour = "white", fgFill = "#0B4F8A", textDecoration = "bold", wrapText = TRUE)
    addS <- function(nm, df) {
        if (is.null(df) || !nrow(df))
            return(invisible())
        df <- as.data.frame(df)
        for (c in names(df)) {
            if (is.list(df[[c]]))
                df[[c]] <- vapply(df[[c]], paste, "", collapse = ";")
            if (is.numeric(df[[c]]))
                df[[c]] <- signif(df[[c]], 4)
        }
        openxlsx::addWorksheet(wb, nm)
        openxlsx::writeData(wb, nm, df, headerStyle = hs, withFilter = TRUE)
        openxlsx::freezePane(wb, nm, firstRow = TRUE)
        openxlsx::setColWidths(wb, nm, seq_len(ncol(df)), "auto")
    }
    addS("README", README)
    addS("Targets_valid", R[control == TRUE, .(class, gene, drug, marker, control_outcome = outcome,
        nsnp, OR, lci, uci, p, PP.H4, valid = target_valid)])
    addS("Primary", R[tier == "Primary"])
    addS("Significant_any", R[control == FALSE & p < ALPHA])
    addS("All_tests", R)
    addS("BBJ_replication", B)
    addS("Instruments", IN)
    addS("GWAS_used", GU)
    openxlsx::saveWorkbook(wb, file.path(OUT, "DrugTarget_expanded_results.xlsx"), overwrite = TRUE)
}
fwrite(R, file.path(OUT, "DrugTarget_all_tests.csv"))
if (!is.null(B)) fwrite(B, file.path(OUT, "DrugTarget_BBJ.csv"))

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
}
th <- theme_classic(base_size = 8) + theme(axis.text = element_text(size = 7, colour = "black"), strip.background = element_blank(),
    strip.text = element_text(size = 7.5, face = "bold"), legend.position = "bottom", legend.text = element_text(size = 7),
    panel.spacing = unit(3, "mm"))
clampx <- function(d, lo = 0.2, hi = 5) d[, `:=`(lo_c = pmax(lci, lo), hi_c = pmin(uci, hi))]

LDLG <- c("HMGCR", "NPC1L1", "PCSK9", "LDLR", "APOB", "CETP", "GW_LDL")
F7 <- rbind(R[gene %in% LDLG & (control | outcome_id == "ebi-a-GCST90013889"), .(cohort, gene, panel = fifelse(control,
    "Coronary heart disease (positive control)", "Cholelithiasis"), OR, lci, uci, p, PP.H4)], if (!is.null(B) &&
    nrow(B)) B[, .(cohort, gene, panel = fifelse(control, "Coronary heart disease (positive control)",
    "Cholelithiasis"), OR, lci, uci, p, PP.H4)], fill = TRUE)
if (nrow(F7)) {
    F7[, glab := factor(fifelse(gene == "GW_LDL", "Genome-wide LDL-C", gene), rev(c("HMGCR", "NPC1L1",
        "PCSK9", "LDLR", "APOB", "CETP", "Genome-wide LDL-C")))]
    F7[, panel := factor(panel, c("Cholelithiasis", "Coronary heart disease (positive control)"))]
    F7[, cohort := factor(cohort, c("UK Biobank", "BioBank Japan"))]
    clampx(F7)
    F7[, ptxt := sprintf("%.2f (%.2f–%.2f)", OR, lci, uci)]
    g7 <- ggplot(F7, aes(OR, glab, colour = cohort)) + geom_vline(xintercept = 1, linetype = 2, linewidth = 0.3,
        colour = "grey40") + geom_linerange(aes(xmin = lo_c, xmax = hi_c), linewidth = 0.5, position = position_dodge(width = 0.55)) +
        geom_point(aes(shape = p < ALPHA), size = 1.9, position = position_dodge(width = 0.55), fill = "white") +
        scale_shape_manual(values = c(`TRUE` = 15, `FALSE` = 22), labels = c(`TRUE` = "P < 0.05", `FALSE` = "P ≥ 0.05"),
            name = NULL) + scale_colour_manual(values = c(`UK Biobank` = "#1F4E79", `BioBank Japan` = "#C0392B"),
        name = NULL, drop = FALSE) + scale_x_log10(breaks = c(0.25, 0.5, 1, 2, 4)) + coord_cartesian(xlim = c(0.2,
        5)) + facet_grid(. ~ panel) + labs(x = "Odds ratio (95% CI) per 1-SD lower LDL cholesterol through the target",
        y = NULL) + th
    save_fig(g7, "Fig7_LDL_targets_gallstones", 7.2, 3.2)
}

F5 <- R[tier %in% c("Primary", "Positive control")][order(class, gene, -control)]
if (nrow(F5)) {
    F5[, tg := fifelse(gene == "GW_LDL", "Genome-wide LDL-C", gene)]
    F5[, row := sprintf("%s → %s", fifelse(gene == "GW_LDL", tg, paste0(tg, " (", drug, ")")), fifelse(control,
        paste0(outcome, " [control]"), outcome))]
    F5[, row := factor(row, rev(unique(row)))]
    clampx(F5)
    F5[, kind := factor(fifelse(control, "Positive control", fifelse(p < ALPHA & target_valid, "ADR, P < 0.05 (valid target)",
        fifelse(p < ALPHA, "ADR, P < 0.05 (invalid target)", "ADR, P ≥ 0.05"))), c("ADR, P < 0.05 (valid target)",
        "ADR, P < 0.05 (invalid target)", "ADR, P ≥ 0.05", "Positive control"))]
    F5[, txt := sprintf("%.2f (%.2f–%.2f)  %s", OR, lci, uci, fp(p))]
    g5 <- ggplot(F5, aes(OR, row)) + geom_vline(xintercept = 1, linetype = 2, linewidth = 0.3, colour = "grey40") +
        geom_linerange(aes(xmin = lo_c, xmax = hi_c), linewidth = 0.4, colour = "grey30") + geom_point(aes(shape = kind,
        fill = kind), size = 1.8, colour = "grey10") + geom_text(aes(x = 7, label = txt), hjust = 0,
        size = 2.2) + scale_shape_manual(values = c(22, 22, 22, 21), drop = FALSE, name = NULL) + scale_fill_manual(values = c("#0B4F8A",
        "#E8A33D", "white", "grey60"), drop = FALSE, name = NULL) + scale_x_log10(breaks = c(0.25, 0.5,
        1, 2, 4)) + coord_cartesian(xlim = c(0.2, 5), clip = "off") + labs(x = "Odds ratio (95% CI) per 1-SD drug-like change in the biomarker through the target",
        y = NULL) + th + theme(plot.margin = margin(5, 95, 5, 5)) + guides(shape = guide_legend(nrow = 2),
        fill = guide_legend(nrow = 2))
    save_fig(g5, "Fig5_drug_target_primary", 9, 1.6 + 0.16 * nrow(F5))
}

H <- R[control == FALSE]
if (nrow(H)) {
    H[, row := factor(fifelse(gene == "GW_LDL", "Genome-wide LDL-C", gene), rev(unique(fifelse(gene ==
        "GW_LDL", "Genome-wide LDL-C", gene))))]
    H[, z := pmax(pmin(b/se, 6), -6)][, star := fifelse(!is.na(FDR_q) & FDR_q < ALPHA, "*", fifelse(p <
        ALPHA, "·", ""))]
    H[, outcome := factor(outcome, ADRS$label)]
    H[, valid := fifelse(target_valid, "Valid target", "Control not reproduced")]
    gh <- ggplot(H, aes(outcome, row, fill = z)) + geom_tile(colour = "white", linewidth = 0.3) + geom_text(aes(label = star),
        size = 3, vjust = 0.75) + scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
        midpoint = 0, limits = c(-6, 6), name = "Z (drug-like)") + facet_grid(valid ~ ., scales = "free_y",
        space = "free_y") + labs(x = NULL, y = NULL) + th + theme(axis.text.x = element_text(angle = 45,
        hjust = 1), axis.line = element_blank(), axis.ticks = element_blank(), legend.position = "right",
        strip.text.y = element_text(angle = 0))
    save_fig(gh, "FigS_drug_target_heatmap", 7.2, 1.6 + 0.17 * length(unique(H$row)) + 1.2)
}
writeLines(c("Figure 5. Drug-target Mendelian randomization in UK Biobank (pre-specified ADRs).", "Odds ratios (95% CI) per 1-SD drug-like change in the biomarker proxied by cis-variants within +/-100 kb of each target gene. Blue: P < 0.05 with a valid target (positive control reproduced); orange: P < 0.05 but the target's positive control failed; open: P >= 0.05; grey circles: positive controls.",
    "", "Figure 7. Lipid-lowering drug targets and cholelithiasis in UK Biobank and BioBank Japan.",
    "Odds ratios per 1-SD lower LDL cholesterol proxied by variants in HMGCR (statins), NPC1L1 (ezetimibe), PCSK9, LDLR, APOB, CETP, or genome-wide LDL-C instruments, for cholelithiasis (left) and coronary heart disease as positive control (right). Each cohort uses its own LDL, gallstone and CHD GWAS. Filled squares P < 0.05.",
    "", "Supplementary Figure. Z-scores (drug-like direction) for every target x ADR test. *, FDR < 0.05 within its tier; dot, P < 0.05."),
    file.path(OUT, "Figure_legends.txt"))

v <- R[control == TRUE]
msg("Valid targets (positive control reproduced): ", sum(v$target_valid), "/", nrow(v), "  [", paste(v[target_valid ==
    TRUE, gene], collapse = ", "), "]")
msg("Primary tests: ", nrow(R[tier == "Primary"]), " | P<0.05: ", nrow(R[tier == "Primary" & p < ALPHA]),
    " | FDR<0.05: ", nrow(R[tier == "Primary" & FDR_q < ALPHA]))
msg("Exploratory tests with FDR<0.05 and valid target: ", nrow(R[tier == "Exploratory" & FDR_q < ALPHA &
    target_valid]))
msg("==== DRUG-TARGET EXPANDED DONE ====  ", OUT)
