suppressPackageStartupMessages(library(data.table))
if (!requireNamespace("openxlsx", quietly = TRUE)) install.packages("openxlsx")
library(openxlsx)
OUT <- "Manuscript_tables"
dir.create(OUT, showWarnings = FALSE)
msg <- function(...) message(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ...)

TABLES <- list(list(t = "UK Biobank medication-use GWAS screened for eligibility", d = "The 149 UK Biobank medication-use GWAS screened, number of independent instruments, and the 21 drugs retained (>= 5 instruments).",
    files = "results/UKB_drug_screening.xlsx", fallback = list(file = "UKB_drug_ADR/UKB_drug_ADR_RESULTS.xlsx",
        sheets = "Instrument_Check", t = "Genetic instruments for the 21 UK Biobank medication-use exposures",
        d = "Number of independent genome-wide significant instruments and mean F-statistic for each of the 21 eligible UK Biobank medication-use GWAS (selected from 149 screened; >= 5 instruments required).")),
    list(t = "UK Biobank: genetic liability to 21 drugs and 16 ADR outcomes (discovery)", d = "All 294 analysed drug-ADR pairs: IVW, MR-Egger, weighted median and mode, heterogeneity, pleiotropy, MR-PRESSO, Steiger; estimates on the log-odds scale; FDR and robustness flags. Case fractions used for scale conversion.",
        files = "UKB_drug_ADR/UKB_drug_ADR_RESULTS_v2_logodds.xlsx", sheets = c("Final_Summary_logodds",
            "Case_fractions")), list(t = "FinnGen R12: drug-class use and ADR outcomes", d = "Same-cohort MR of FinnGen drug-purchase GWAS against FinnGen ADR endpoints, with sensitivity estimators and FDR.",
        files = "FinnGen_drug_ADR/FinnGen_drug_ADR_RESULTS.xlsx"), list(t = "BioBank Japan: ATC drug-class use and ADR outcomes",
        d = "Same-cohort MR of BioBank Japan medication-use GWAS (9 ATC classes) against 13 BioBank Japan outcomes, and replication of UK Biobank findings in BioBank Japan.",
        files = "BBJ_drug_ADR/BBJ_drug_ADR_RESULTS.xlsx"), list(t = "Replication across the three biobanks",
        d = "Pre-specified drug-ADR concepts: UK Biobank discovery, FinnGen and BioBank Japan estimates, replication (fixed-effect) and all-cohort (random-effects) meta-analysis, heterogeneity and evidence grade.",
        files = "ThreeCohort/ThreeCohort_results.xlsx"), list(t = "Indication-adjusted multivariable MR in UK Biobank",
        d = "MVMR of the 17 FDR-significant UK Biobank pairs adjusted for genetic liability to the indication; conditional F-statistics for every exposure; all coefficients.",
        files = "UKB_drug_ADR/MVMR/MVMR_results.xlsx"), list(t = "Lifestyle-adjusted (UK Biobank) and indication-adjusted (FinnGen) multivariable MR",
        d = "Statin-cholelithiasis and antihypertensive-dizziness pairs adjusted for smoking, alcohol and BMI; FinnGen candidate ADRs adjusted for inflammatory bowel disease, osteoarthritis, back pain, migraine or rheumatoid arthritis; conditional F for drug and adjustment trait; UK Biobank check of FinnGen signals.",
        files = "Final_MVMR/Final_MVMR_results.xlsx"), list(t = "Drug-target Mendelian randomization",
        d = "Cis instruments for 30 drug targets, positive controls, primary and exploratory ADR tests, colocalisation, BioBank Japan replication and GWAS used.",
        files = "DrugTarget_expanded/DrugTarget_expanded_results.xlsx"), list(t = "Plasma metabolic signature of HMGCR versus PCSK9 and LDLR",
        d = "Effects of cis-HMGCR, PCSK9 and LDLR LDL lowering on 249 NMR measures, differences between targets, and MR of HMGCR-specific measures on cholelithiasis.",
        files = "Metabolite_signature/Metabolite_signature_results.xlsx"), list(t = "Reverse Mendelian randomization",
        d = "Genetic liability to each principal ADR against use of the corresponding drug (UK Biobank and FinnGen).",
        files = "Final_MVMR/R1_reverse_MR.xlsx"), list(t = "Negative-control outcomes", d = "Drug-use instruments against pigmentation traits (UK Biobank) and myopia and inguinal hernia (FinnGen).",
        files = "Final_MVMR/R2_negative_controls.xlsx"), list(t = "Statistical power", d = "Power of each replication test to detect the discovery effect and half of it; minimum detectable OR at 80% power for every test.",
        files = "Final_MVMR/R3_power.xlsx"), list(t = "Leave-one-out and single-SNP analyses of the FinnGen candidate pairs",
        d = "Leave-one-out IVW, single-SNP Wald ratios and direction consistency.", files = "Final_MVMR/R4_loo_single_snp.xlsx"),
    list(t = "FAERS disproportionality and FDA drug labels", d = "Reporting odds ratios against all other FAERS reports for each drug-event pair, and whether the event is listed on the current FDA label.",
        files = "Final_MVMR/R5_pharmacovigilance.xlsx"), list(t = "Within-indication (active-comparator) FAERS analysis",
        d = "Reporting odds ratios restricted to reports for the same indication (IBD; pain), by drug and drug class, compared with overall RORs.",
        files = "Final_MVMR/R5b_FAERS_within_indication.xlsx"), list(t = "Protein-level drug-target MR (UKB-PPP cis-pQTLs)",
        d = "Circulating ACE, PCSK9 and GDF15 instrumented by cis-pQTLs, with positive controls and colocalisation.",
        files = "Final_MVMR/R6_protein_pQTL_MR.xlsx"), list(t = "Colocalisation and fine-mapping at HMGCR",
        d = "SuSiE credible sets and coloc.abf posterior probabilities for LDL cholesterol and cholelithiasis.",
        files = "Final_MVMR/R7_coloc_susie_HMGCR.xlsx"), list(t = "Phenome-wide associations of the drug-target variants",
        d = "Associations of HMGCR rs12916, PCSK9 rs11591147 and ACE rs4343 at P < 1e-5 in UK Biobank, FinnGen and BioBank Japan.",
        files = "Final_MVMR/R9_PheWAS.xlsx"), list(t = "UK Biobank-only extension: further drugs and residential air pollution",
        d = "Drugs without a FinnGen counterpart, indication-adjusted MVMR, air-pollution MR and drug-plus-pollutant MVMR.",
        files = "Final_MVMR/R10_UKB_extension.xlsx"), list(t = "Instrument strength, sample-overlap bias and weak-instrument-robust estimates",
        d = "Mean and minimum F, maximum overlap bias, I2GX, IVW and MR-RAPS estimates for the 21 key findings.",
        files = "Final_MVMR/R11_weak_instrument_overlap.xlsx"), list(t = "Validation of weak-instrument-robust estimators",
        d = "Real-data comparison of IVW, MR-RAPS (l2 and Huber loss), debiased IVW and a profile-likelihood estimator; simulation of bias, coverage and type I error.",
        files = "Final_MVMR/R11b_RAPS_validation.xlsx"), list(t = "Pathway enrichment of the drug-use instruments",
        d = "Nearest protein-coding genes of the instrument SNPs and g:Profiler enrichment (GO, KEGG, Reactome).",
        files = "Final_MVMR/R12_pathway_enrichment.xlsx"), list(t = "Instruments in the MHC region and estimates without them",
        d = "Number of instrument SNPs in the extended MHC (chr6:25-34 Mb) and FinnGen candidate estimates with and without them.",
        files = "Final_MVMR/R12b_MHC_check.xlsx"), list(t = "Pharmacogene lookup and BioBank Japan check of the candidate ADRs",
        d = "Decreased-function alleles of TPMT, NUDT15, NAT2 and CYP2C9 against the candidate ADRs in FinnGen; BioBank Japan estimates for immunosuppressants, NSAIDs and paracetamol.",
        files = "Final_MVMR/R13_pharmacogene_BBJ.xlsx"))

wb <- createWorkbook()
HDR <- createStyle(fontName = "Arial", fontSize = 9, fontColour = "white", fgFill = "#1F3B5C", textDecoration = "bold",
    wrapText = TRUE, valign = "center", border = "bottom")
BODY <- createStyle(fontName = "Arial", fontSize = 9)
TTL <- createStyle(fontName = "Arial", fontSize = 11, textDecoration = "bold")
NOTE <- createStyle(fontName = "Arial", fontSize = 9, fontColour = "#555555", textDecoration = "italic",
    wrapText = TRUE)
WRAP <- createStyle(fontName = "Arial", fontSize = 9, wrapText = TRUE, valign = "top")
LINK <- createStyle(fontName = "Arial", fontSize = 9, fontColour = "#0563C1", textDecoration = "underline",
    valign = "top")

skip_sheet <- function(s) grepl("^(readme|notes?|legend|problems|skipped_pairs|snps_significant|significant_p05|significant_any|fdr_significant)$",
    tolower(s))
clean <- function(df) {
    df <- as.data.frame(df, check.names = FALSE)
    for (c in names(df)) {
        if (is.list(df[[c]]))
            df[[c]] <- vapply(df[[c]], paste, "", collapse = ";")
        if (is.numeric(df[[c]]))
            df[[c]] <- signif(df[[c]], 4)
    }
    df
}

addWorksheet(wb, "Contents", gridLines = FALSE)
IDX <- list()
for (i in seq_along(TABLES)) {
    TB <- TABLES[[i]]
    id <- paste0("ST", i)
    f <- TB$files[1]
    if (!file.exists(f) && !is.null(TB$fallback) && file.exists(TB$fallback$file)) {
        f <- TB$fallback$file
        TB$sheets <- TB$fallback$sheets
        TB$t <- TB$fallback$t
        TB$d <- TB$fallback$d
    }
    if (!file.exists(f)) {
        msg(id, ": source not found - ", f)
        IDX[[length(IDX) + 1]] <- data.table(Table = paste0("Supplementary Table ", i), Sheet = "-",
            Title = TB$t, Description = TB$d, Source = f, Rows = NA_integer_, Notes = "SOURCE FILE NOT FOUND - run the script that makes it, then run this again")
        next
    }
    sh <- getSheetNames(f)
    sh <- if (!is.null(TB$sheets))
        intersect(TB$sheets, sh)
    else sh[!skip_sheet(sh)]
    readme <- intersect(c("README", "Readme", "readme"), getSheetNames(f))
    rtxt <- if (length(readme)) {
        r <- tryCatch(read.xlsx(f, sheet = readme[1]), error = function(e) NULL)
        if (!is.null(r) && ncol(r) >= 2)
            paste(paste0(r[[1]], ": ", r[[2]]), collapse = " | ")
        else ""
    }
    else ""
    for (k in seq_along(sh)) {
        sid <- if (length(sh) > 1)
            paste0(id, letters[k])
        else id
        d <- tryCatch(read.xlsx(f, sheet = sh[k], sep.names = " ", check.names = FALSE), error = function(e) NULL)
        if (is.null(d) || !nrow(d)) {
            msg(sid, ": empty sheet ", sh[k], " skipped")
            next
        }
        d <- clean(d)
        part <- if (length(sh) > 1)
            paste0(" (", gsub("_", " ", sh[k]), ")")
        else ""
        addWorksheet(wb, sid)
        writeData(wb, sid, paste0("Supplementary Table ", sub("^ST", "", sid), ". ", TB$t, part), startRow = 1)
        addStyle(wb, sid, TTL, rows = 1, cols = 1)
        writeData(wb, sid, TB$d, startRow = 2)
        addStyle(wb, sid, NOTE, rows = 2, cols = 1)
        writeData(wb, sid, d, startRow = 4, headerStyle = HDR, withFilter = TRUE)
        addStyle(wb, sid, BODY, rows = 5:(nrow(d) + 4), cols = seq_len(ncol(d)), gridExpand = TRUE)
        freezePane(wb, sid, firstActiveRow = 5)
        setColWidths(wb, sid, seq_len(ncol(d)), widths = pmin(40, pmax(9, nchar(names(d)) + 2)))
        setRowHeights(wb, sid, 4, 30)
        IDX[[length(IDX) + 1]] <- data.table(Table = paste0("Supplementary Table ", sub("^ST", "", sid)),
            Sheet = sid, Title = paste0(TB$t, part), Description = TB$d, Source = paste0(f, " [", sh[k],
                "]"), Rows = nrow(d), Notes = if (nzchar(rtxt) && k == 1)
                paste("Notes from source:", substr(rtxt, 1, 1500))
            else "")
        msg(sid, ": ", nrow(d), " rows <- ", f, " [", sh[k], "]")
    }
}

IDX <- rbindlist(IDX, fill = TRUE)
IDX_ALL <- copy(IDX)
IDX <- IDX[Sheet != "-", .(Table, Sheet, Title, Description, Rows)]
writeData(wb, "Contents", "Supplementary Tables", startRow = 1)
addStyle(wb, "Contents", createStyle(fontName = "Arial", fontSize = 14, textDecoration = "bold"), rows = 1,
    cols = 1)
writeData(wb, "Contents", paste("Same-cohort, cross-ancestry Mendelian randomization of commonly prescribed drugs and adverse drug reactions.",
    "Odds ratios are per unit increase in the log-odds of genetic liability to drug use unless stated otherwise.",
    "Click a sheet name to open the table."), startRow = 2)
addStyle(wb, "Contents", NOTE, rows = 2, cols = 1)
writeData(wb, "Contents", IDX, startRow = 4, headerStyle = HDR)
addStyle(wb, "Contents", WRAP, rows = 5:(nrow(IDX) + 4), cols = 1:ncol(IDX), gridExpand = TRUE)
for (r in seq_len(nrow(IDX))) if (IDX$Sheet[r] != "-") {
    writeFormula(wb, "Contents", startRow = r + 4, startCol = 2, x = makeHyperlinkString(sheet = IDX$Sheet[r],
        row = 1, col = 1, text = IDX$Sheet[r]))
    addStyle(wb, "Contents", LINK, rows = r + 4, cols = 2)
}
setColWidths(wb, "Contents", 1:5, widths = c(24, 8, 55, 90, 8))
freezePane(wb, "Contents", firstActiveRow = 5)

fwrite(IDX_ALL, file.path(OUT, "Supplementary_Tables_sources_PRIVATE.csv"))
f_out <- file.path(OUT, "Supplementary_Tables.xlsx")
saveWorkbook(wb, f_out, overwrite = TRUE)
msg("Done: ", nrow(IDX), " sheets from ", length(unique(gsub("[a-z]$", "", IDX$Sheet))), " tables; ",
    nrow(IDX_ALL[Sheet == "-"]), " tables missing a source file.")
msg("Workbook: ", normalizePath(f_out))
