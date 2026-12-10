suppressPackageStartupMessages(library(data.table))
f <- "Final_MVMR/R12_pathway_enrichment.xlsx"
if (!file.exists(f)) stop("Run R12 first (", f, " not found).")
M <- as.data.table(openxlsx::read.xlsx(f, "Instruments"))
M[, mhc := as.character(chr) == "6" & as.numeric(pos) > 2.5e+07 & as.numeric(pos) < 3.4e+07]
cat("\n--- Instrument SNPs in the extended MHC (chr6:25-34 Mb) ---\n")
print(M[, .(snps = uniqueN(SNP), in_MHC = uniqueN(SNP[mhc %in% TRUE]), MHC_genes = paste(unique(na.omit(gene[mhc %in%
    TRUE])), collapse = ", ")), by = label])
MHC_SNPS <- unique(M[mhc %in% TRUE, SNP])

CAND <- data.table(drug = c("RX_CROHN_1STLINE", "RX_CROHN_1STLINE", "RX_CROHN_1STLINE", "RX_CROHN_1STLINE",
    "RX_CROHN_2NDLINE", "RX_CROHN_2NDLINE", "RX_PARACETAMOL_NSAID"), adr = c("ANAPH_SHOCK_ADVER_EFFECT_CORRE_DRUG_MEDICAM_PROPE_ADMINISTE",
    "GENERALI_SKIN_ERUPT_DRUGS_MEDICAM", "L12_URTICA_ALLERG", "I9_PAROXTAC", "D3_AGRANULOCYTOSIS", "GENERALI_SKIN_ERUPT_DRUGS_MEDICAM",
    "H8_TINNITUS"), label = c("Crohn 1st line -> anaphylactic shock", "Crohn 1st line -> drug skin eruption",
    "Crohn 1st line -> allergic urticaria", "Crohn 1st line -> paroxysmal tachycardia", "Crohn 2nd line -> agranulocytosis",
    "Crohn 2nd line -> drug skin eruption", "Paracetamol/NSAID -> tinnitus"))
ivw <- function(d) {
    w <- d$beta.exposure^2/d$se.outcome^2
    r <- d$beta.outcome/d$beta.exposure
    b <- sum(w * r)/sum(w)
    se <- 1/sqrt(sum(w))
    n <- nrow(d)
    if (n > 2) {
        Q <- sum(w * (r - b)^2)
        se <- se * max(1, sqrt(Q/(n - 1)))
    }
    c(b = b, se = se, p = 2 * pnorm(-abs(b/se)), n = n)
}
R <- rbindlist(lapply(seq_len(nrow(CAND)), function(i) {
    fp <- file.path("FinnGen_drug_ADR", "cache", "pairs", paste0(CAND$drug[i], "__", CAND$adr[i], ".rds"))
    if (!file.exists(fp))
        return(data.table(pair = CAND$label[i], note = "pair file not found"))
    d <- as.data.frame(readRDS(fp)$dat)
    d <- d[d$mr_keep, ]
    if ("outlier" %in% names(d))
        d <- d[!d$outlier, ]
    a <- ivw(d)
    x <- d[!d$SNP %in% MHC_SNPS, ]
    b <- if (nrow(x) >= 3)
        ivw(x)
    else c(b = NA, se = NA, p = NA, n = nrow(x))
    data.table(pair = CAND$label[i], snps_all = a[["n"]], MHC_snps = sum(d$SNP %in% MHC_SNPS), OR_all = exp(a[["b"]]),
        P_all = a[["p"]], snps_noMHC = b[["n"]], OR_noMHC = exp(b[["b"]]), lci_noMHC = exp(b[["b"]] -
            1.96 * b[["se"]]), uci_noMHC = exp(b[["b"]] + 1.96 * b[["se"]]), P_noMHC = b[["p"]])
}), fill = TRUE)
cat("\n--- FinnGen candidate pairs (univariable IVW, random effects) with and without MHC SNPs ---\n")
print(R[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)])
openxlsx::write.xlsx(list(MHC_by_exposure = M[, .(snps = uniqueN(SNP), in_MHC = uniqueN(SNP[mhc %in%
    TRUE])), by = label], MHC_snps = M[mhc %in% TRUE], Candidates_with_without_MHC = R), "Final_MVMR/R12b_MHC_check.xlsx",
    overwrite = TRUE)
message("==== R12b MHC CHECK DONE ====  Final_MVMR/R12b_MHC_check.xlsx")
