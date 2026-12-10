source("config.R")
for (f in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) source(f)
check_packages()
dirs_init(CONFIG)
log_init(CONFIG$out_dir)
check_opengwas_token()

info <- opengwas_all_info(CONFIG)
med <- info[startsWith(id, "ukb-b-") & grepl("treatment/medication code", trait, ignore.case = TRUE)]
med[, drug := trimws(sub(".*treatment/medication code:?", "", trait, ignore.case = TRUE))]
log_msg("UK Biobank medication-use GWAS found in OpenGWAS: ", nrow(med))

your_ids <- as.data.table(openxlsx::read.xlsx(CONFIG$catalog_file, sheet = CONFIG$catalog_sheet))[arm ==
    "UKB" & module == "drug", id]

res <- rbindlist(lapply(seq_len(nrow(med)), function(i) {
    row <- data.table(arm = "UKB", module = "drug", id = med$id[i], trait = med$drug[i], source_type = "opengwas",
        access = "OpenGWAS")
    row[, key := paste(arm, safe_name(id), sep = "__")]
    x <- tryCatch(get_instruments(row, CONFIG), error = function(e) NULL)
    if (is.null(x))
        return(data.table(id = med$id[i], drug = med$drug[i], status = "Error"))
    if (i%%20 == 0)
        log_msg("Screened ", i, "/", nrow(med))
    cbind(data.table(drug = med$drug[i], ncase = med$ncase[i], ncontrol = med$ncontrol[i]), x$summary[,
        .(id, n_p5e8, threshold_used, n_clumped, n_after_F, mean_F, status)])
}), fill = TRUE)

res[, eligible := !is.na(n_after_F) & n_after_F >= CONFIG$min_snps]
res[, eligible_at_5e8 := eligible & threshold_used == CONFIG$p_threshold]
res[, in_your_21 := id %in% your_ids]
res <- res[order(-eligible, -n_after_F)]

summ <- data.table(Item = c("UKB medication-use GWAS screened", "Eligible (>=5 SNPs, any threshold)",
    "  ...eligible at p<5e-8", "  ...eligible only at fallback p<5e-6", "Not eligible", "Your 21 drugs: eligible",
    "Eligible drugs NOT in your 21"), N = c(nrow(res), sum(res$eligible), sum(res$eligible_at_5e8), sum(res$eligible &
    !res$eligible_at_5e8), sum(!res$eligible), sum(res$eligible & res$in_your_21), sum(res$eligible &
    !res$in_your_21)))
print(summ)

f <- file.path(CONFIG$out_dir, "UKB_drug_screening.xlsx")
wb <- openxlsx::createWorkbook()
for (nm in c("Summary", "All_screened", "Eligible_not_in_your_list")) openxlsx::addWorksheet(wb, nm)
openxlsx::writeData(wb, "Summary", summ)
openxlsx::writeData(wb, "All_screened", res, withFilter = TRUE)
openxlsx::writeData(wb, "Eligible_not_in_your_list", res[eligible & !in_your_21], withFilter = TRUE)
openxlsx::saveWorkbook(wb, f, overwrite = TRUE)
log_msg("Screening done: ", f)
