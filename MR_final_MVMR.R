RUN_PART_A <- TRUE
RUN_PART_B <- TRUE
RUN_PART_C <- TRUE

options(warn = 1, timeout = 7200)
suppressPackageStartupMessages({
    library(TwoSampleMR)
    library(ieugwasr)
    library(data.table)
    library(ggplot2)
})
HAS_MR <- requireNamespace("MendelianRandomization", quietly = TRUE)
HAS_MVMR <- requireNamespace("MVMR", quietly = TRUE)
HAS_XL <- requireNamespace("openxlsx", quietly = TRUE)
ALPHA <- 0.05
P_INSTR <- 5e-08
P_FALLBACK <- 5e-06
MIN_SNPS <- 10
OUT <- "Final_MVMR"
CACHE <- file.path(OUT, "cache")
RAW <- file.path(OUT, "raw")
if (!dir.exists(file.path("UKB_drug_ADR", "cache", "pairs"))) stop("Run setwd(\"zjan/MR_ADR_pipeline\") first.")
for (d in c(OUT, CACHE, RAW)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
LOGF <- file.path(OUT, sprintf("log_%s.txt", format(Sys.time(), "%Y%m%d_%H%M")))
msg <- function(...) {
    m <- sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...))
    message(m)
    cat(m, "\n", file = LOGF, append = TRUE)
}
safe <- function(x) gsub("[^A-Za-z0-9_.-]+", "_", x)
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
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

if (!nzchar(Sys.getenv("OPENGWAS_JWT")) && file.exists("MR_UKB_drug_ADR.R")) {
    tl <- grep("^MY_TOKEN <- \"", readLines("MR_UKB_drug_ADR.R", warn = FALSE), value = TRUE)
    tok <- sub("^MY_TOKEN <- \"([^\"]*)\".*$", "\\1", tl[1] %||% "")
    if (nzchar(tok))
        Sys.setenv(OPENGWAS_JWT = tok)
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

mvmr_fit <- function(bx, bxse, by, byse, target) {
    w <- 1/byse^2
    fit <- lm(by ~ bx - 1, weights = w)
    cf <- summary(fit)$coefficients
    sig <- summary(fit)$sigma
    se <- cf[, 2]/min(1, sig)
    b <- cf[, 1]
    p <- 2 * pnorm(-abs(b/se))
    j <- target
    res <- list(b = unname(b[j]), se = unname(se[j]), p = unname(p[j]), all_b = b, all_se = se, nsnp = nrow(bx))
    res$egg_b <- res$egg_p <- res$egg_int_p <- res$med_b <- res$med_p <- res$condF <- res$Qp <- NA_real_
    if (HAS_MR) {
        inp <- MendelianRandomization::mr_mvinput(bx = bx, bxse = bxse, by = by, byse = byse)
        eg <- tryCatch(MendelianRandomization::mr_mvegger(inp), error = function(e) NULL)
        if (!is.null(eg)) {
            res$egg_b <- eg@Estimate[j]
            res$egg_p <- eg@Pvalue.Est[j]
            res$egg_int_p <- eg@Pvalue.Int
        }
        md <- tryCatch(MendelianRandomization::mr_mvmedian(inp, iterations = 2000, seed = 2026), error = function(e) NULL)
        if (!is.null(md)) {
            res$med_b <- md@Estimate[j]
            res$med_p <- md@Pvalue[j]
        }
    }
    if (HAS_MVMR) {
        fm <- tryCatch(MVMR::format_mvmr(BXGs = bx, BYG = by, seBXGs = bxse, seBYG = byse, RSID = rownames(bx) %||%
            seq_len(nrow(bx))), error = function(e) NULL)
        if (!is.null(fm)) {
            sf <- tryCatch(suppressWarnings(suppressMessages(MVMR::strength_mvmr(fm, gencov = 0))), error = function(e) NULL)
            if (!is.null(sf))
                res$condF <- as.numeric(sf[1, j])
            pq <- tryCatch(suppressWarnings(suppressMessages(MVMR::pleiotropy_mvmr(fm, gencov = 0))),
                error = function(e) NULL)
            if (!is.null(pq))
                res$Qp <- pq$Qpval
        }
    }
    res
}
verdict <- function(uv_b, mv_b, mv_p, condF) {
    att <- 1 - mv_b/uv_b
    v <- if (is.na(mv_b))
        "Not estimable"
    else if (sign(mv_b) != sign(uv_b) || att >= 0.75)
        "Explained by adjustment"
    else if (mv_p < ALPHA && att < 0.25)
        "Persists"
    else if (mv_p < ALPHA)
        "Persists, attenuated"
    else if (att >= 0.25)
        "Attenuated, imprecise"
    else "Unchanged but imprecise"
    if (!is.na(condF) && condF < 10)
        v <- paste0(v, " (weak conditional instruments)")
    v
}
ALL <- list()

if (RUN_PART_A) {
    msg("==== PART A: UK Biobank - smoking / alcohol / BMI adjustment ====")
    if (!nzchar(Sys.getenv("OPENGWAS_JWT")))
        stop("No OpenGWAS token (put it in MY_TOKEN in MR_UKB_drug_ADR.R).")
    GI_F <- file.path("UKB_drug_ADR", "cache", "mvmr", "opengwas_gwasinfo_all.rds")
    GI <- as.data.table(if (file.exists(GI_F))
        readRDS(GI_F)
    else cached("gwasinfo_all", function() retry(function() as.data.table(ieugwasr::gwasinfo()), "gwasinfo")))
    UKB <- GI[grepl("^ukb-[abd]-", id) & grepl("European", population, ignore.case = TRUE)]
    pickg <- function(cand, pat, lab) {
        x <- UKB[id == cand]
        if (!nrow(x))
            x <- UKB[grepl(pat, trait, ignore.case = TRUE)][order(-as.numeric(sample_size))][1]
        if (!nrow(x) || is.na(x$id)) {
            msg("   NOT FOUND: ", lab)
            return(NULL)
        }
        data.table(conf = lab, id = x$id, trait = x$trait)
    }
    CONF <- rbindlist(list(pickg("ukb-b-20261", "^Ever smoked$", "Smoking (ever)"), pickg("ukb-b-5779",
        "^Alcohol intake frequency", "Alcohol intake frequency"), pickg("ukb-b-19953", "^Body mass index \\(BMI\\)$",
        "BMI")))
    for (i in seq_len(nrow(CONF))) msg("   ", CONF$conf[i], ": ", CONF$id[i], " = '", CONF$trait[i],
        "'")
    MODELS <- list(Smoking = "Smoking (ever)", Alcohol = "Alcohol intake frequency", `Smoking + alcohol` = c("Smoking (ever)",
        "Alcohol intake frequency"), `Smoking + alcohol + BMI` = c("Smoking (ever)", "Alcohol intake frequency",
        "BMI"))
    STATINS <- c("ukb-b-10008", "ukb-b-11268", "ukb-b-18062", "ukb-b-13664")
    BPDRUGS <- c("ukb-b-11895", "ukb-b-12095", "ukb-b-9207", "ukb-b-11632", "ukb-b-18799")
    U <- rbindlist(lapply(list.files(file.path("UKB_drug_ADR", "cache", "pairs"), "\\.rds$", full.names = TRUE),
        function(f) readRDS(f)$row), fill = TRUE)[status == "Run"]
    U[, FDR_q := p.adjust(p, "BH")]
    PA <- U[FDR_q < ALPHA & ((drug_id %in% STATINS & adr_id %in% c("ebi-a-GCST90013889", "ukb-a-559")) |
        (drug_id %in% BPDRUGS & adr_id %in% c("ukb-b-5655", "ukb-b-20542")))]
    msg("   pairs: ", nrow(PA), " (", paste(sprintf("%s -> %s", PA$drug, PA$adr), collapse = "; "), ")")
    KT <- fread(file.path("UKB_drug_ADR", "cache", "case_fractions.csv"))[, K := ncase/(ncase + ncontrol)]
    sfac <- function(i) {
        k <- KT$K[match(i, KT$id)]
        if (grepl("^ukb-", i) && is.finite(k))
            k * (1 - k)
        else 1
    }
    for (i in seq_len(nrow(PA))) {
        r <- PA[i]
        conv <- sfac(r$drug_id)/sfac(r$adr_id)
        uv_b <- r$b * conv
        uv_se <- r$se * conv
        for (mn in names(MODELS)) {
            cf <- CONF[conf %in% MODELS[[mn]]]
            if (nrow(cf) < length(MODELS[[mn]]))
                next
            ids <- c(r$drug_id, cf$id)
            res <- tryCatch(cached(paste("A", r$drug_id, r$adr_id, paste(cf$id, collapse = "_"), sep = "__"),
                function() {
                  ex <- retry(function() mv_extract_exposures(ids, pval_threshold = P_INSTR, clump_r2 = 0.001,
                    clump_kb = 10000, harmonise_strictness = 2, find_proxies = TRUE), paste("exposures",
                    mn))
                  oc <- retry(function() extract_outcome_data(unique(ex$SNP), r$adr_id, proxies = TRUE,
                    rsq = 0.8), paste("outcome", r$adr_id))
                  if (is.null(oc) || !nrow(oc))
                    return(NULL)
                  mv <- mv_harmonise_data(ex, oc, harmonise_strictness = 2)
                  if (nrow(mv$exposure_beta) < MIN_SNPS)
                    return(list(nsnp = nrow(mv$exposure_beta)))
                  mvmr_fit(mv$exposure_beta, mv$exposure_se, mv$outcome_beta, mv$outcome_se, match(r$drug_id,
                    colnames(mv$exposure_beta)))
                }), error = function(e) {
                msg("   PROBLEM ", r$drug, " -> ", r$adr, " [", mn, "]: ", conditionMessage(e))
                NULL
            })
            if (is.null(res) || is.null(res$b)) {
                msg("   ", r$drug, " -> ", r$adr, " [", mn, "]: too few SNPs")
                next
            }
            mb <- res$b * conv
            ms <- res$se * conv
            v <- verdict(uv_b, mb, res$p, res$condF)
            ALL[[length(ALL) + 1]] <- data.table(part = "A: UK Biobank lifestyle", cohort = "UK Biobank",
                drug = r$drug, adr = r$adr, adjusted_for = mn, nsnp = res$nsnp, uv_OR = exp(uv_b), uv_lci = exp(uv_b -
                  1.96 * uv_se), uv_uci = exp(uv_b + 1.96 * uv_se), uv_p = r$p, mv_OR = exp(mb), mv_lci = exp(mb -
                  1.96 * ms), mv_uci = exp(mb + 1.96 * ms), mv_p = res$p, attenuation_pct = 100 * (1 -
                  mb/uv_b), mvegger_OR = exp(res$egg_b * conv), mvegger_p = res$egg_p, mvegger_intercept_p = res$egg_int_p,
                mvmedian_OR = exp(res$med_b * conv), mvmedian_p = res$med_p, conditional_F_drug = res$condF,
                Q_pleiotropy_p = res$Qp, verdict = v)
            msg("   ", r$drug, " -> ", r$adr, " | + ", mn, ": OR ", round(exp(uv_b), 2), " -> ", round(exp(mb),
                2), " (P ", fp(res$p), ", condF ", round(res$condF, 1), ") ", v)
        }
    }
}

if (RUN_PART_B) {
    msg("==== PART B: FinnGen R12 - indication-adjusted MVMR ====")
    FG_URL <- "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_%s.gz"
    INDIC <- list(RX_CROHN_1STLINE = list(c("K11_IBD_STRICT", "K11_IBD")), RX_CROHN_2NDLINE = list(c("K11_IBD_STRICT",
        "K11_IBD")), RX_RHEUMA_BIOLOGICAL = list(c("M13_RHEUMA", "RHEUMA_SEROPOS_OTH")), RX_PARACETAMOL_NSAID = list(c("M13_ARTHROSIS",
        "M13_ARTHROSIS_KNEE"), c("M13_DORSALGIA", "M13_LOWBACKPAIN"), c("G6_MIGRAINE")))
    ONLY_ADR <- list(RX_PARACETAMOL_NSAID = "H8_TINNITUS")
    INDIC_LAB <- c(K11_IBD_STRICT = "Inflammatory bowel disease", K11_IBD = "Inflammatory bowel disease",
        M13_RHEUMA = "Rheumatoid arthritis", RHEUMA_SEROPOS_OTH = "Seropositive rheumatoid arthritis",
        M13_ARTHROSIS = "Osteoarthritis", M13_ARTHROSIS_KNEE = "Knee osteoarthritis", M13_DORSALGIA = "Back pain (dorsalgia)",
        M13_LOWBACKPAIN = "Low back pain", G6_MIGRAINE = "Migraine")
    FP <- file.path("FinnGen_drug_ADR", "cache", "pairs")
    if (!dir.exists(FP))
        stop("FinnGen results not found (FinnGen_drug_ADR/cache/pairs).")
    FR <- rbindlist(lapply(list.files(FP, "\\.rds$", full.names = TRUE), function(f) readRDS(f)$row),
        fill = TRUE)[status == "Run"]
    FR[, FDR_q := p.adjust(p, "BH")]
    PB <- FR[FDR_q < ALPHA & drug_id %in% names(INDIC) & !adr_id %in% c("K11_ENERCOLNONINF")]
    for (d0 in names(ONLY_ADR)) PB <- PB[drug_id != d0 | adr_id %in% ONLY_ADR[[d0]]]
    msg("   pairs: ", nrow(PB), " (", paste(sprintf("%s -> %s", PB$drug, PB$adr), collapse = "; "), ")")

    fg_get <- function(code) {
        dest <- file.path(RAW, paste0("finngen_R12_", code, ".gz"))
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
            header = TRUE, select = unname(cc), colClasses = list(character = unname(cc[c("chr", "pos",
                "ref", "alt", "rs")])))
        setnames(d, names(cc)[order(cc)])
        d[, `:=`(p = as.numeric(p), b = as.numeric(b), se = as.numeric(se), af = as.numeric(af))]
        d[, key := paste(chr, pos, ref, alt, sep = ":")][, SNP := sub(",.*$", "", rs)]
        unlink(kf)
        d[!duplicated(key)]
    }
    clump_keys <- function(d) {
        d <- d[grepl("^rs", SNP) & !(chr == "6" & as.numeric(pos) > 2.5e+07 & as.numeric(pos) < 3.4e+07)][order(p)][!duplicated(SNP)]
        if (nrow(d) <= 1)
            return(d$key)
        keep <- retry(function() ieugwasr::ld_clump(data.frame(rsid = d$SNP, pval = d$p), clump_kb = 10000,
            clump_r2 = 0.001, pop = "EUR")$rsid, "clumping")
        if (!length(keep))
            stop("LD clumping returned nothing - is the OpenGWAS token still valid? (ieugwasr::user())")
        d[SNP %in% keep, key]
    }
    KEEP <- list()
    for (drug in unique(PB$drug_id)) for (grp in INDIC[[drug]]) {
        sel_rows <- PB$drug_id == drug
        pr <- PB[sel_rows]
        ind <- NA_character_
        for (cand in grp) {
            pth <- fg_get(cand)
            if (!is.na(pth)) {
                ind <- cand
                break
            }
        }
        dpath <- fg_get(drug)
        if (is.na(ind) || is.na(dpath)) {
            msg("   ", drug, ": FinnGen file(s) not available for ", paste(grp, collapse = "/"), " - skipped")
            next
        }
        msg("   ", drug, " adjusted for ", INDIC_LAB[[ind]], " (", ind, ")")
        st <- tryCatch(cached(paste("B_instr", drug, ind, sep = "__"), function() {
            hd <- fg_stream(dpath, pmax = P_FALLBACK)
            hi <- fg_stream(file.path(RAW, paste0("finngen_R12_", ind, ".gz")), pmax = P_FALLBACK)
            thr <- if (nrow(hd[p < P_INSTR]) >= 5)
                P_INSTR
            else P_FALLBACK
            cand <- rbind(hd[p < thr, .(key, SNP, chr, pos, p)], hi[p < P_INSTR, .(key, SNP, chr, pos,
                p)])
            cand <- cand[order(p)][!duplicated(key)]
            keys <- clump_keys(cand)
            list(keys = keys, thr = thr)
        }), error = function(e) {
            msg("   PROBLEM instruments ", drug, " + ", ind, ": ", conditionMessage(e))
            NULL
        })
        if (is.null(st))
            next
        keys <- st$keys
        msg("   instruments: ", length(keys), " SNPs (drug P < ", st$thr, ", indication P < ", P_INSTR,
            "); ADR pairs: ", nrow(pr))
        if (length(keys) < MIN_SNPS) {
            msg("   too few instruments (", length(keys), ")")
            next
        }
        ex <- cached(paste("B_exp", drug, ind, length(keys), sep = "__"), function() list(d = fg_stream(dpath,
            keys = keys), i = fg_stream(file.path(RAW, paste0("finngen_R12_", ind, ".gz")), keys = keys)))
        for (k in seq_len(nrow(pr))) {
            oid <- pr$adr_id[k]
            od <- cached(paste("B_out", oid, drug, ind, length(keys), sep = "__"), function() {
                op <- fg_get(oid)
                if (is.na(op))
                  return(NULL)
                x <- fg_stream(op, keys = keys)
                KEEP[[oid]] <<- op
                x
            })
            if (is.null(od)) {
                msg("   outcome ", oid, " not available")
                next
            }
            m <- Reduce(function(a, b) merge(a, b, by = "key"), list(ex$d[, .(key, SNP, bd = b, sd = se)],
                ex$i[, .(key, bi = b, si = se)], od[, .(key, by = b, sy = se)]))
            m <- m[is.finite(bd) & is.finite(bi) & is.finite(by) & sd > 0 & si > 0 & sy > 0]
            if (nrow(m) < MIN_SNPS) {
                msg("   ", pr$adr[k], ": too few SNPs (", nrow(m), ")")
                next
            }
            bx <- as.matrix(m[, .(bd, bi)])
            bxse <- as.matrix(m[, .(sd, si)])
            rownames(bx) <- rownames(bxse) <- m$SNP
            colnames(bx) <- colnames(bxse) <- c(drug, ind)
            res <- mvmr_fit(bx, bxse, m$by, m$sy, 1)
            uv_b <- pr$b[k]
            uv_se <- pr$se[k]
            v <- verdict(uv_b, res$b, res$p, res$condF)
            ALL[[length(ALL) + 1]] <- data.table(part = "B: FinnGen indication", cohort = "FinnGen R12",
                drug = pr$drug[k], adr = pr$adr[k], adjusted_for = INDIC_LAB[[ind]], nsnp = res$nsnp,
                uv_OR = exp(uv_b), uv_lci = exp(uv_b - 1.96 * uv_se), uv_uci = exp(uv_b + 1.96 * uv_se),
                uv_p = pr$p[k], mv_OR = exp(res$b), mv_lci = exp(res$b - 1.96 * res$se), mv_uci = exp(res$b +
                  1.96 * res$se), mv_p = res$p, attenuation_pct = 100 * (1 - res$b/uv_b), mvegger_OR = exp(res$egg_b),
                mvegger_p = res$egg_p, mvegger_intercept_p = res$egg_int_p, mvmedian_OR = exp(res$med_b),
                mvmedian_p = res$med_p, conditional_F_drug = res$condF, Q_pleiotropy_p = res$Qp, indication_OR = exp(res$all_b[2]),
                indication_p = 2 * pnorm(-abs(res$all_b[2]/res$all_se[2])), verdict = v)
            msg("   ", pr$drug[k], " -> ", pr$adr[k], " | + ", INDIC_LAB[[ind]], ": OR ", round(exp(uv_b),
                2), " -> ", round(exp(res$b), 2), " (P ", fp(res$p), ", condF ", round(res$condF, 1),
                ") ", v)
        }
    }
    msg("   raw FinnGen files kept in ", RAW, " until the run is complete; delete that folder afterwards to free space.")
}


if (RUN_PART_C) {
    msg("==== PART C: UK Biobank check of FinnGen candidate signals ====")
    if (!exists("GI")) {
        GI_F <- file.path("UKB_drug_ADR", "cache", "mvmr", "opengwas_gwasinfo_all.rds")
        GI <- as.data.table(if (file.exists(GI_F))
            readRDS(GI_F)
        else cached("gwasinfo_all", function() retry(function() as.data.table(ieugwasr::gwasinfo()),
            "gwasinfo")))
    }
    UKBM <- GI[grepl("^ukb-b-", id) & grepl("^Treatment/medication code", trait)]
    CAND <- list(list(signal = "Crohn / immunomodulators -> agranulocytosis", drugs = "azathioprine|mercaptopurine|mesalazine|sulfasalazine|methotrexate",
        outs = c("ukb-b-3229")), list(signal = "Crohn / immunomodulators -> drug allergy or anaphylaxis",
        drugs = "azathioprine|mesalazine|sulfasalazine|methotrexate", outs = c("ebi-a-GCST90013899",
            "ebi-a-GCST90013949")), list(signal = "NSAIDs / paracetamol -> tinnitus", drugs = "ibuprofen|naproxen|diclofenac|co-codamol|paracetamol",
        outs = c("ukb-a-383")))
    KTc <- tryCatch(fread(file.path("UKB_drug_ADR", "cache", "case_fractions.csv"))[, K := ncase/(ncase +
        ncontrol)], error = function(e) NULL)
    kfac <- function(i) {
        k <- if (!is.null(KTc))
            KTc$K[match(i, KTc$id)]
        else NA
        if (!is.finite(k)) {
            g <- GI[id == i]
            if (nrow(g) && "ncase" %in% names(g))
                k <- as.numeric(g$ncase)/(as.numeric(g$ncase) + as.numeric(g$ncontrol))
        }
        if (grepl("^ukb-", i) && is.finite(k))
            k * (1 - k)
        else 1
    }
    for (cs in CAND) {
        dr <- UKBM[grepl(cs$drugs, trait, ignore.case = TRUE)]
        if (!nrow(dr)) {
            msg("   ", cs$signal, ": no UK Biobank medication GWAS found")
            next
        }
        for (j in seq_len(nrow(dr))) {
            did <- dr$id[j]
            dlab <- sub("^Treatment/medication code: ", "", dr$trait[j])
            ins <- tryCatch(cached(paste("C_instr", did, sep = "__"), function() {
                x <- retry(function() extract_instruments(did, p1 = P_INSTR, clump = TRUE, r2 = 0.001,
                  kb = 10000), paste("instruments", dlab))
                if (is.null(x) || nrow(x) < 5) {
                  y <- retry(function() extract_instruments(did, p1 = P_FALLBACK, clump = TRUE, r2 = 0.001,
                    kb = 10000), paste("instruments", dlab))
                  if (!is.null(y) && (is.null(x) || nrow(y) > nrow(x)))
                    x <- y
                }
                if (is.null(x))
                  NULL
                else x[(x$beta.exposure/x$se.exposure)^2 > 10, ]
            }), error = function(e) NULL)
            if (is.null(ins) || nrow(ins) < 3) {
                msg("   ", dlab, ": fewer than 3 instruments - skipped")
                next
            }
            for (oid in cs$outs) {
                o <- tryCatch(cached(paste("C_out", did, oid, sep = "__"), function() retry(function() extract_outcome_data(ins$SNP,
                  oid, proxies = TRUE, rsq = 0.8), paste("outcome", oid))), error = function(e) NULL)
                if (is.null(o) || !nrow(o))
                  next
                h <- suppressMessages(harmonise_data(ins, o, action = 2))
                h <- h[h$mr_keep, ]
                if (nrow(h) < 3)
                  next
                m <- as.data.table(suppressMessages(mr(h, method_list = c("mr_ivw", "mr_egger_regression",
                  "mr_weighted_median"))))
                iv <- m[method == "Inverse variance weighted"]
                conv <- kfac(did)/kfac(oid)
                b <- iv$b * conv
                se <- iv$se * conv
                ALL[[length(ALL) + 1]] <- data.table(part = "C: UK Biobank check of FinnGen signals",
                  cohort = "UK Biobank", drug = dlab, adr = oid, adjusted_for = paste0("none (", cs$signal,
                    ")"), nsnp = nrow(h), uv_OR = exp(b), uv_lci = exp(b - 1.96 * se), uv_uci = exp(b +
                    1.96 * se), uv_p = iv$pval, mvegger_OR = exp(m[method == "MR Egger", b] * conv),
                  mvegger_p = m[method == "MR Egger", pval], mvmedian_OR = exp(m[method == "Weighted median",
                    b] * conv), mvmedian_p = m[method == "Weighted median", pval], verdict = if (iv$pval <
                    ALPHA)
                    "Associated in UK Biobank"
                  else "Not associated in UK Biobank")
                msg("   ", dlab, " -> ", oid, ": OR ", round(exp(b), 2), " (", round(exp(b - 1.96 * se),
                  2), "-", round(exp(b + 1.96 * se), 2), "), P ", fp(iv$pval), ", ", nrow(h), " SNPs")
            }
        }
    }
}

R <- rbindlist(ALL, fill = TRUE)
if (!nrow(R)) stop("No MVMR model could be estimated (see messages).")
README <- data.table(Item = c("Part A", "Part B", "Part C", "Estimator", "Verdict", "Scale"), Detail = c("UK Biobank: FDR-significant statin -> cholelithiasis and BP-drug -> dizziness pairs, adjusted for smoking (ever), alcohol intake frequency and BMI (singly and jointly). Instruments P < 5e-8, r2 < 0.001 (mv_extract_exposures).",
    "FinnGen R12: FDR-significant Crohn / rheumatology drug -> ADR pairs (excluding the indication itself), adjusted for genetic liability to IBD or rheumatoid arthritis. Instruments: union of drug (P < 5e-8, fallback 5e-6) and indication (P < 5e-8) hits, r2 < 0.001 (EUR), MHC excluded.",
    "UK Biobank: medication-use GWAS for the drugs behind the FinnGen candidate signals (immunomodulators, NSAIDs/paracetamol) -> UK Biobank agranulocytosis, allergy/anaphylaxis and tinnitus; univariable MR (IVW, MR-Egger, weighted median), instruments P < 5e-8 (fallback 5e-6), >= 3 SNPs.",
    "MV-IVW (multiplicative random effects); MV-Egger and MV-median (MendelianRandomization); conditional F and Q (MVMR).",
    "Persists (P < 0.05, < 25% attenuation); Persists, attenuated; Attenuated, imprecise (>= 25%); Explained by adjustment (>= 75% or sign change); suffix when conditional F < 10.",
    "UK Biobank linear-scale estimates converted to log-odds with case fractions; FinnGen estimates are log-odds."))
if (HAS_XL) {
    wb <- openxlsx::createWorkbook()
    hs <- openxlsx::createStyle(fontColour = "white", fgFill = "#0B4F8A", textDecoration = "bold", wrapText = TRUE)
    addS <- function(nm, df) {
        if (is.null(df) || !nrow(df))
            return(invisible())
        df <- as.data.frame(df)
        for (c in names(df)) if (is.numeric(df[[c]]))
            df[[c]] <- signif(df[[c]], 4)
        openxlsx::addWorksheet(wb, nm)
        openxlsx::writeData(wb, nm, df, headerStyle = hs, withFilter = TRUE)
        openxlsx::freezePane(wb, nm, firstRow = TRUE)
        openxlsx::setColWidths(wb, nm, seq_len(ncol(df)), "auto")
    }
    addS("README", README)
    addS("Lifestyle_UKB", R[part == "A: UK Biobank lifestyle"])
    addS("Indication_FinnGen", R[part == "B: FinnGen indication"])
    addS("UKB_check_FinnGen_signals", R[part == "C: UK Biobank check of FinnGen signals"])
    openxlsx::saveWorkbook(wb, file.path(OUT, "Final_MVMR_results.xlsx"), overwrite = TRUE)
}
fwrite(R, file.path(OUT, "Final_MVMR_results.csv"))

IS_MAC <- Sys.info()[["sysname"]] == "Darwin" && isTRUE(capabilities("aqua"))
PDF_DEV <- if (IS_MAC) function(filename, width, height, ...) grDevices::quartz(type = "pdf", file = filename,
    width = width, height = height) else function(filename, width, height, ...) grDevices::pdf(filename,
    width, height, useDingbats = FALSE)
RF <- R[part != "C: UK Biobank check of FinnGen signals"]
P <- rbind(RF[, .(part, pair = sprintf("%s → %s", drug, adr), model = "Unadjusted", OR = uv_OR, lci = uv_lci,
    uci = uv_uci)], R[, .(part, pair = sprintf("%s → %s", drug, adr), model = paste("+", adjusted_for),
    OR = mv_OR, lci = mv_lci, uci = mv_uci)])
P <- unique(P, by = c("pair", "model"))
P[, model := factor(model, unique(c("Unadjusted", sort(setdiff(unique(model), "Unadjusted")))))]
P[, pair := factor(pair, rev(unique(pair)))][, `:=`(lo = pmax(lci, 0.2), hi = pmin(uci, 5))]
g <- ggplot(P, aes(OR, pair, colour = model)) + geom_vline(xintercept = 1, linetype = 2, linewidth = 0.3,
    colour = "grey50") + geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.7),
    size = 0.18, linewidth = 0.4) + scale_x_log10(breaks = c(0.25, 0.5, 1, 2, 4)) + coord_cartesian(xlim = c(0.2,
    5)) + facet_grid(part ~ ., scales = "free_y", space = "free_y") + scale_colour_brewer(palette = "Dark2",
    name = NULL) + labs(x = "Odds ratio (95% CI)", y = NULL) + theme_classic(base_size = 8) + theme(axis.text = element_text(size = 7,
    colour = "black"), legend.position = "bottom", strip.background = element_blank(), strip.text.y = element_text(angle = 0,
    face = "bold", hjust = 0), legend.text = element_text(size = 7)) + guides(colour = guide_legend(nrow = 2))
h <- 1.8 + 0.42 * length(unique(P$pair))
tryCatch(ggsave(file.path(OUT, "FigS_final_MVMR.pdf"), g, width = 7.2, height = h, device = PDF_DEV),
    error = function(e) msg("PDF failed: ", conditionMessage(e)))
ggsave(file.path(OUT, "FigS_final_MVMR.png"), g, width = 7.2, height = h, dpi = 600, bg = "white")
writeLines(c("Supplementary Figure. Multivariable MR sensitivity analyses.", "Top: UK Biobank drug -> ADR associations unadjusted and adjusted for genetic liability to smoking, alcohol intake and BMI. Bottom: FinnGen R12 Crohn / rheumatology drug -> ADR associations unadjusted and adjusted for genetic liability to the indication (IBD or rheumatoid arthritis). Odds ratios with 95% CI; MV-IVW. Conditional F-statistics are given in the Supplementary Table."),
    file.path(OUT, "FigS_final_MVMR_legend.txt"))
msg("Summary: ", nrow(R), " models | ", paste(names(table(sub(" \\(weak.*", "", R$verdict))), table(sub(" \\(weak.*",
    "", R$verdict)), sep = " = ", collapse = "; "))
msg("==== FINAL MVMR DONE ====  ", OUT)
