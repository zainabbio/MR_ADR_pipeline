options(warn = 1)
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
HAS_XL    <- requireNamespace("openxlsx", quietly = TRUE)
HAS_REPEL <- requireNamespace("ggrepel", quietly = TRUE)

ROOT      <- "UKB_drug_ADR"
OUT       <- file.path(ROOT, "figures_publication")
ALPHA     <- 0.05
SCALE_PER <- "unit"      # "unit" = per 1-unit log-odds of drug use; "doubling" = per doubling of the odds (x ln2)
WIDTH     <- 7.2         # inches = full page width (183 mm); one column = 3.5
BASE      <- 8           # base font size (pt); smallest text is BASE - 1 = 7 pt
dir.create(file.path(OUT, "pairs"), recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(file.path(ROOT, "cache", "pairs")))
  stop("Folder ", file.path(ROOT, "cache", "pairs"), 
msg <- function(...) message(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ...)
fp  <- function(p) ifelse(is.na(p), "NA", ifelse(p < 1e-300, "<1e-300", ifelse(p < 0.001, formatC(p, format = "e", digits = 1), formatC(p, format = "f", digits = 3))))
f2  <- function(x) ifelse(is.na(x), "NA", ifelse(abs(x) >= 100, formatC(x, format = "e", digits = 1), formatC(x, format = "f", digits = 2)))
peq <- function(p) ifelse(!is.na(p) & p < 1e-300, "< 1e-300", paste("=", fp(p)))   # "P = 0.002" / "P < 1e-300"
SUP <- c("-" = "\u207b", "0" = "\u2070", "1" = "\u00b9", "2" = "\u00b2", "3" = "\u00b3", "4" = "\u2074",
         "5" = "\u2075", "6" = "\u2076", "7" = "\u2077", "8" = "\u2078", "9" = "\u2079")
lab_or <- function(x) vapply(x, function(v) {
  if (is.na(v)) return(NA_character_)
  if (v >= 0.01 && v <= 1000) return(format(signif(v, 2), scientific = FALSE, drop0trailing = TRUE, trim = TRUE))
  e <- as.character(round(log10(v)))
  paste0("10", paste(SUP[strsplit(e, "")[[1]]], collapse = ""))
}, "")
safe <- function(x) gsub("[^A-Za-z0-9_.-]+", "_", x)
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

IS_MAC <- Sys.info()[["sysname"]] == "Darwin" && isTRUE(capabilities("aqua"))
CAIRO_OK <- !IS_MAC && isTRUE(tryCatch({ f <- tempfile(fileext = ".pdf"); grDevices::cairo_pdf(f); grDevices::dev.off(); TRUE },
                                        warning = function(w) FALSE, error = function(e) FALSE))
PDF_DEV <- if (IS_MAC) {
  function(filename, width, height, ...) grDevices::quartz(type = "pdf", file = filename, width = width, height = height)
} else if (CAIRO_OK) {
  grDevices::cairo_pdf
} else {
  function(filename, width, height, ...) grDevices::pdf(filename, width, height, useDingbats = FALSE)
}
ARW <- if (IS_MAC || CAIRO_OK) " \u2192 " else " -> "
save_fig <- function(p, name, w, h) {
  f <- file.path(OUT, name)
  tryCatch(ggsave(paste0(f, ".pdf"), p, width = w, height = h, device = PDF_DEV, limitsize = FALSE),
           error = function(e) msg("  PDF failed for ", name, ": ", conditionMessage(e)))
  tryCatch(ggsave(paste0(f, ".png"), p, width = w, height = h, dpi = 600, bg = "white", limitsize = FALSE),
           error = function(e) msg("  PNG failed for ", name, ": ", conditionMessage(e)))
}
th <- function(base = BASE) theme_classic(base_size = base) + theme(
  text = element_text(colour = "black"), axis.text = element_text(size = base - 1, colour = "black"),
  axis.line = element_line(linewidth = 0.35), axis.ticks = element_line(linewidth = 0.35),
  legend.text = element_text(size = base - 1), legend.title = element_text(size = base - 1),
  strip.background = element_blank(), strip.text = element_text(size = base - 1, face = "bold"),
  plot.tag = element_text(size = base + 1, face = "bold"), plot.margin = margin(4, 6, 4, 4))

DRUG_META <- data.table(
  id = c("ukb-b-17918","ukb-b-9971","ukb-b-12301","ukb-b-14609","ukb-b-8602","ukb-b-15445",
         "ukb-b-11268","ukb-b-10008","ukb-b-18062","ukb-b-13664","ukb-b-6474","ukb-b-8755","ukb-b-13248",
         "ukb-b-18799","ukb-b-9207","ukb-b-11632","ukb-b-12095","ukb-b-11895","ukb-b-12209","ukb-b-15895","ukb-b-8147"),
  label = c("Levothyroxine","Thyroxine (product)","Salbutamol","Metformin","Gliclazide","Insulin (product)",
            "Simvastatin","Atorvastatin","Lipitor (atorvastatin)","Rosuvastatin","Ezetimibe","Aspirin","Warfarin",
            "Bendroflumethiazide","Amlodipine","Atenolol","Lisinopril","Ramipril","Methotrexate","Allopurinol","Paracetamol"),
  class = c("Thyroid","Thyroid","Respiratory","Glucose-lowering","Glucose-lowering","Glucose-lowering",
            rep("Lipid-lowering", 5), "Antithrombotic","Antithrombotic", rep("Antihypertensive", 5), rep("Other", 3)))
CLASS_ORDER <- c("Thyroid","Respiratory","Glucose-lowering","Lipid-lowering","Antithrombotic","Antihypertensive","Other")
ADR_META <- data.table(
  id = c("ebi-a-GCST90013889","ukb-a-559","ukb-b-3229","ukb-b-11664","ukb-b-11748","ukb-b-8855",
         "ebi-a-GCST90013899","ebi-a-GCST90013949","ebi-a-GCST90013885","ukb-b-4824",
         "ukb-b-5655","ukb-b-20542","ukb-a-383","ebi-a-GCST90013884","ukb-d-ASTHMA_MEDICATIO_COMORB","ukb-d-PULM_MEDICATIO_COMORB"),
  label = c("Cholelithiasis (GCST90013889)","Cholelithiasis (ukb-a-559)","Agranulocytosis","Bradycardia",
            "Supraventricular tachycardia","Hypotension","Allergy/anaphylaxis (GCST90013899)","Allergy/anaphylaxis (GCST90013949)",
            "Psoriasis","Noninfective gastroenteritis/colitis","Dizziness (self-report)","Dizziness (ICD-10 R42)",
            "Continuous tinnitus","Insomnia","Medication adverse effects (asthma)","Medication adverse effects (asthma/COPD)"),
  category = c("Hepatobiliary","Hepatobiliary","Haematological","Cardiovascular","Cardiovascular","Cardiovascular",
               "Immune/skin","Immune/skin","Immune/skin","Gastrointestinal","Neurological","Neurological","Neurological",
               "Neurological","General ADR","General ADR"))
CAT_ORDER <- c("Hepatobiliary","Gastrointestinal","Haematological","Cardiovascular","Immune/skin","Neurological","General ADR")
CAT_SHORT <- c("Hepatobiliary" = "Hepato-\nbiliary", "Gastrointestinal" = "GI", "Haematological" = "Haem.",
               "Cardiovascular" = "Cardio-\nvascular", "Immune/skin" = "Immune/\nskin", "Neurological" = "Neuro-\nlogical",
               "General ADR" = "General\nADR")

files <- list.files(file.path(ROOT, "cache", "pairs"), "\\.rds$", full.names = TRUE)
RES <- lapply(files, readRDS)
TT  <- rbindlist(lapply(RES, `[[`, "row"), fill = TRUE)
TT[, key := paste(drug_id, adr_id, sep = "||")]; names(RES) <- TT$key
msg("Loaded ", nrow(TT), " drug-ADR pairs (", sum(TT$status == "Run"), " analysed).")

dm <- DRUG_META[match(TT$drug_id, id)]; am <- ADR_META[match(TT$adr_id, id)]
TT[, drug_lab := fifelse(is.na(dm$label), drug, dm$label)]
TT[, class    := factor(fifelse(is.na(dm$class), "Other", dm$class), CLASS_ORDER)]
TT[, adr_lab  := fifelse(is.na(am$label), adr, am$label)]
TT[, category := factor(fifelse(is.na(am$category), "General ADR", am$category), CAT_ORDER)]

KF <- file.path(ROOT, "cache", "case_fractions.csv")
ids <- unique(c(TT$drug_id, TT$adr_id))
KT <- if (file.exists(KF)) fread(KF) else data.table(id = character(), ncase = numeric(), ncontrol = numeric())
need <- setdiff(ids, KT[!is.na(ncase) & !is.na(ncontrol), id])
if (length(need)) {
  if (!nzchar(Sys.getenv("OPENGWAS_JWT")) && file.exists("MR_UKB_drug_ADR.R")) {
    tl <- grep('^MY_TOKEN <- "', readLines("MR_UKB_drug_ADR.R", warn = FALSE), value = TRUE)
    tok <- sub('^MY_TOKEN <- "([^"]*)".*$', "\\1", tl[1] %||% "")
    if (nzchar(tok)) Sys.setenv(OPENGWAS_JWT = tok)
  }
  msg("Reading case/control numbers for ", length(need), " GWAS from OpenGWAS ...")
  gi <- NULL
  for (k in 1:4) {
    gi <- tryCatch(as.data.table(ieugwasr::gwasinfo(need)), error = function(e) { msg("  OpenGWAS: ", conditionMessage(e)); NULL })
    if (!is.null(gi)) break
    Sys.sleep(30 * k)
  }
  if (is.null(gi)) stop("case numbers")
  for (cc in c("ncase", "ncontrol")) if (!cc %in% names(gi)) gi[, (cc) := NA_real_]
  KT <- rbind(KT[!id %in% gi$id], gi[, .(id, ncase = as.numeric(ncase), ncontrol = as.numeric(ncontrol))], fill = TRUE)
  fwrite(KT, KF)
}
KT[, K := ncase / (ncase + ncontrol)]
miss <- setdiff(ids, KT[is.finite(K), id])
if (length(miss)) msg("  No case numbers for: ", paste(miss, collapse = ", "),
                      " - their pairs keep the original (unconverted) scale and are flagged. ",
                      "ncase/ncontrol into ", KF, " and run again.")

# linear-scale GWAS: all UK Biobank Neale (ukb-a, ukb-d) and BOLT-LMM (ukb-b) datasets
is_linear <- function(id) grepl("^ukb-", id)
Kof <- function(id) KT$K[match(id, KT$id)]
TT[, Kx := Kof(drug_id)][, Ky := Kof(adr_id)]
TT[, cx := Kx * (1 - Kx)][, cy := fifelse(is_linear(adr_id), Ky * (1 - Ky), 1)]
TT[, conv := cx / cy * (if (SCALE_PER == "doubling") log(2) else 1)]
TT[, scale_note := fifelse(is.finite(conv), "converted to log-odds", "NOT converted (case numbers missing)")]
TT[!is.finite(conv), conv := 1]
CONV <- setNames(TT$conv, TT$key); CX <- setNames(fifelse(is.finite(TT$cx), TT$cx, 1), TT$key)
CY <- setNames(fifelse(is.finite(TT$cy), TT$cy, 1), TT$key)

R <- TT[status == "Run"]
R[, `:=`(b_c = b * conv, se_c = se * conv)]
R[, `:=`(OR_c = exp(b_c), lci_c = exp(b_c - 1.96 * se_c), uci_c = exp(b_c + 1.96 * se_c))]
R[, `:=`(OR_before_c = exp(log(OR_before) * conv),
         lci_before_c = exp(log(lci_before) * conv), uci_before_c = exp(log(uci_before) * conv))]
R[, FDR_q := p.adjust(p, "BH")][, Bonferroni_p := p.adjust(p, "bonferroni")]
R[, flags := ""]
addf <- function(cond, txt) R[cond %in% TRUE, flags := fifelse(flags == "", txt, paste(flags, txt, sep = "; "))]
addf(R$egger_intercept_p < ALPHA, "Egger"); addf(R$Qp < ALPHA, "Het")
addf(R$presso_global_p < ALPHA, "PRESSO"); addf(!(R$directions_agree %in% TRUE), "Dir")
addf(R$steiger_correct %in% FALSE, "Steiger")
R[, verdict := fifelse(FDR_q < ALPHA & flags == "", "Significant - robust",
               fifelse(FDR_q < ALPHA, "Significant (FDR) - check flags",
               fifelse(p < ALPHA & flags == "", "Suggestive (p<0.05) - robust",
               fifelse(p < ALPHA, "Suggestive (p<0.05) - check flags", "Not significant"))))]
UNIT <- if (SCALE_PER == "doubling") "per doubling in odds of drug use" else "per unit increase in log-odds of drug use"
msg("Pairs: ", nrow(R), " | p<0.05: ", sum(R$p < ALPHA), " | FDR<0.05: ", sum(R$FDR_q < ALPHA),
    " | robust: ", sum(R$verdict == "Significant - robust"))

H <- copy(TT)[, .(key, drug_lab, class, adr_lab, category, status)]
H <- R[, .(key, b_c, p, FDR_q)][H, on = "key"]
H[, lp := pmin(-log10(p), 10)]
LIM <- ceiling(10 * max(0.5, quantile(abs(H$b_c), 0.95, na.rm = TRUE))) / 10
H[, bfill := pmax(pmin(b_c, LIM), -LIM)]
H[, sig := factor(fifelse(status != "Run", "Not tested",
               fifelse(FDR_q < ALPHA, "FDR q < 0.05", fifelse(p < ALPHA, "P < 0.05", "P \u2265 0.05"))),
               c("FDR q < 0.05", "P < 0.05", "P \u2265 0.05", "Not tested"))]
if (!(IS_MAC || CAIRO_OK)) levels(H$sig)[3] <- "P >= 0.05"
H[, drug_lab := factor(drug_lab, rev(DRUG_META$label[order(match(DRUG_META$class, CLASS_ORDER))]))]
H[, adr_lab := factor(adr_lab, ADR_META$label[order(match(ADR_META$category, CAT_ORDER))])]
H[, cat_s := factor(CAT_SHORT[as.character(category)], CAT_SHORT[CAT_ORDER])]
f1 <- ggplot(H[status == "Run"], aes(adr_lab, drug_lab)) +
  geom_point(aes(size = lp, fill = bfill, colour = sig), shape = 21, stroke = 0.6) +
  geom_point(data = H[status != "Run"], shape = 4, size = 1.2, colour = "grey60") +
  facet_grid(class ~ cat_s, scales = "free", space = "free", switch = "y") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                       limits = c(-LIM, LIM), breaks = c(-LIM, 0, LIM), labels = c(paste0("\u2264", -LIM), "0", paste0("\u2265", LIM)),
                       name = paste0("MR estimate\n(log OR, ", if (SCALE_PER == "doubling") "per doubling" else "per log-odds", ")")) +
  scale_size_continuous(range = c(0.6, 4.2), limits = c(0, 10), breaks = c(1.3, 3, 6, 10),
                        labels = c("1.3", "3", "6", "\u226510"), name = expression(-log[10]~italic(P))) +
  scale_colour_manual(values = c("FDR q < 0.05" = "black", "P < 0.05" = "grey45", "P \u2265 0.05" = "grey80",
                                 "P >= 0.05" = "grey80"), drop = FALSE, name = "Significance") +
  guides(colour = guide_legend(override.aes = list(size = 3, fill = "white", stroke = 0.9), order = 3),
         size = guide_legend(order = 2), fill = guide_colourbar(order = 1, barheight = unit(25, "mm"), barwidth = unit(3, "mm"))) +
  labs(x = NULL, y = NULL) + th() +
  theme(axis.text.x = element_text(angle = 50, hjust = 1, vjust = 1), panel.spacing = unit(1.2, "mm"),
        strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1),
        strip.text.x = element_text(size = BASE - 1, face = "bold", vjust = 0), strip.clip = "off",
        panel.border = element_rect(fill = NA, colour = "grey85", linewidth = 0.3),
        panel.grid.major = element_line(colour = "grey94", linewidth = 0.25), axis.line = element_blank(),
        legend.position = "right", legend.key.size = unit(3.5, "mm"))
if (!(IS_MAC || CAIRO_OK)) f1 <- f1 + scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                       limits = c(-LIM, LIM), name = "MR estimate\n(log OR)")
save_fig(f1, "Fig1_drug_ADR_matrix", WIDTH, 6.6)
msg("Figure 1 (drug x ADR matrix) saved.")
                                     
forest_table <- function(D, file, title_note) {
  D <- copy(D)[order(category, adr_lab, p)]
  rows <- list(); y <- 0
  for (cg in levels(droplevels(D$category))) {
    y <- y + 1; rows[[length(rows) + 1]] <- data.table(y = y, type = "head", txt = cg)
    for (i in which(D$category == cg)) { y <- y + 1; rows[[length(rows) + 1]] <- cbind(data.table(y = y, type = "row", txt = ""), D[i]) }
  }
  L <- rbindlist(rows, fill = TRUE); n <- max(L$y); L[, yy := n - y + 1]
  Lr <- L[type == "row"]
  Lr[, robust := factor(fifelse(flags == "", "All sensitivity checks passed", "At least one sensitivity flag"),
                        c("All sensitivity checks passed", "At least one sensitivity flag"))]
  xr <- range(c(Lr$lci_c, Lr$uci_c, 1), na.rm = TRUE)
  xl <- c(max(xr[1], 0.05), min(xr[2], 20)); xl <- exp(log(xl) + c(-0.08, 0.08) * diff(log(xl)))
  Lr[, `:=`(lo = pmax(lci_c, xl[1]), hi = pmin(uci_c, xl[2]))]
  hdr_y <- n + 1.2
  tab_theme <- theme_void(base_size = BASE) + theme(plot.margin = margin(4, 0, 4, 0))
  ylim <- c(0.4, n + 1.7)
  left <- ggplot() + tab_theme + coord_cartesian(xlim = c(0, 1), ylim = ylim, expand = FALSE, clip = "off") +
    geom_text(data = L[type == "head"], aes(0, yy, label = txt), hjust = 0, fontface = "bold", size = BASE / .pt) +
    geom_text(data = Lr, aes(0.02, yy, label = drug_lab), hjust = 0, size = (BASE - 1) / .pt) +
    geom_text(data = Lr, aes(0.335, yy, label = adr_lab), hjust = 0, size = (BASE - 1) / .pt) +
    geom_text(data = Lr, aes(0.99, yy, label = nsnp_final), hjust = 1, size = (BASE - 1) / .pt) +
    annotate("text", x = c(0.02, 0.335, 0.99), y = hdr_y, label = c("Drug", "Adverse drug reaction", "SNPs"),
             hjust = c(0, 0, 1), fontface = "bold", size = (BASE - 1) / .pt)
  mid <- ggplot(Lr, aes(y = yy)) +
    geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.3, colour = "grey40") +
    geom_segment(aes(x = lo, xend = hi, yend = yy), linewidth = 0.4) +
    geom_segment(data = Lr[uci_c > xl[2]], aes(x = hi, xend = hi * 1.0001, yend = yy), linewidth = 0.4,
                 arrow = arrow(length = unit(1.2, "mm"), type = "closed")) +
    geom_segment(data = Lr[lci_c < xl[1]], aes(x = lo, xend = lo / 1.0001, yend = yy), linewidth = 0.4,
                 arrow = arrow(length = unit(1.2, "mm"), type = "closed")) +
    geom_point(aes(x = OR_c, shape = robust), size = 1.9, fill = "#0B4F8A", colour = "#0B4F8A", stroke = 0.6) +
    scale_shape_manual(values = c("All sensitivity checks passed" = 22, "At least one sensitivity flag" = 0), name = NULL) +
    scale_x_log10(breaks = c(0.1, 0.25, 0.5, 1, 2, 4, 10), labels = c("0.1", "0.25", "0.5", "1", "2", "4", "10")) +
    coord_cartesian(xlim = xl, ylim = ylim, expand = FALSE, clip = "off") +
    labs(x = "OR (95% CI)", y = NULL) + th() +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_blank(),
          legend.position = "bottom", legend.direction = "vertical", legend.margin = margin(0, 0, 0, 0),
          legend.key.size = unit(3, "mm"), plot.margin = margin(4, 4, 4, 4))
  right <- ggplot() + tab_theme + coord_cartesian(xlim = c(0, 1), ylim = ylim, expand = FALSE, clip = "off") +
    geom_text(data = Lr, aes(0.04, yy, label = sprintf("%s (%s\u2013%s)", f2(OR_c), f2(lci_c), f2(uci_c))), hjust = 0, size = (BASE - 1) / .pt) +
    geom_text(data = Lr, aes(0.77, yy, label = fp(p)), hjust = 1, size = (BASE - 1) / .pt) +
    geom_text(data = Lr, aes(0.995, yy, label = fp(FDR_q)), hjust = 1, size = (BASE - 1) / .pt) +
    annotate("text", x = c(0.04, 0.77, 0.995), y = hdr_y, label = c("OR (95% CI)", "P", "FDR q"),
             hjust = c(0, 1, 1), fontface = "bold", size = (BASE - 1) / .pt)
  p <- left + mid + right + plot_layout(widths = c(3.65, 1.45, 2.1))
  h <- 1.1 + 0.17 * (n + 2)
  save_fig(p, file, WIDTH, h)
  invisible(Lr)
}
if (!(IS_MAC || CAIRO_OK)) ARW <- " -> "
RF <- R[FDR_q < ALPHA]
if (nrow(RF)) { forest_table(RF, "Fig2_forest_FDR_significant", ""); msg("Figure 2 (forest, FDR-significant) saved.") }
RN <- R[p < ALPHA]
if (nrow(RN)) { forest_table(RN, "FigS1_forest_nominal_p05", ""); msg("Figure S1 (forest, all P<0.05) saved.") }

MCOL <- c("IVW" = "#0072B2", "MR-Egger" = "#D55E00", "Weighted median" = "#009E73",
          "Weighted mode" = "#CC79A7", "Simple mode" = "#E69F00")
MMAP <- c("Inverse variance weighted" = "IVW", "MR Egger" = "MR-Egger", "Weighted median" = "Weighted median",
          "Weighted mode" = "Weighted mode", "Simple mode" = "Simple mode")
if (nrow(RF)) {
  M <- rbindlist(lapply(RF$key, function(k) {
    x <- RES[[k]]; m <- as.data.table(x$mr_after %||% x$mr_before)
    m[, .(key = k, method = MMAP[method], b = b * CONV[[k]], se = se * CONV[[k]], pval)] }))
  M <- M[!is.na(method)]
  M <- RF[, .(key, lab = paste0(drug_lab, ARW, adr_lab))][M, on = "key"]
  ordk <- RF[order(category, adr_lab, p), paste0(drug_lab, ARW, adr_lab)]
  M[, lab := factor(lab, rev(unique(ordk)))][, method := factor(method, names(MCOL))]
  M[, `:=`(OR = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se))]
  xl <- range(c(M$OR, RF$lci_c, RF$uci_c, 1), na.rm = TRUE)
  xl <- c(max(0.05, xl[1] / 1.3), min(20, xl[2] * 1.3))
  M[, `:=`(loc = pmax(lo, xl[1]), hic = pmin(hi, xl[2]), ORc = pmin(pmax(OR, xl[1]), xl[2]))]
  pd <- position_dodge(width = 0.75)
  f3 <- ggplot(M, aes(y = lab, colour = method)) +
    geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.3, colour = "grey40") +
    geom_linerange(aes(xmin = loc, xmax = hic), position = pd, linewidth = 0.4) +
    geom_point(aes(x = ORc, shape = method), position = pd, size = 1.4) +
    scale_colour_manual(values = MCOL, name = NULL) + scale_shape_manual(values = c(15, 17, 16, 18, 4), name = NULL) +
    scale_x_log10(breaks = c(0.1, 0.25, 0.5, 1, 2, 4, 10), labels = c("0.1", "0.25", "0.5", "1", "2", "4", "10")) +
    coord_cartesian(xlim = xl) +
    labs(x = paste0("Odds ratio (95% CI), ", UNIT, "\n(intervals that run past the axis are cut at its edge)"), y = NULL) + th() +
    theme(legend.position = "bottom", panel.grid.major.y = element_line(colour = "grey94", linewidth = 0.3)) +
    guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))
  save_fig(f3, "Fig3_method_agreement_FDR_pairs", WIDTH, 1.3 + 0.32 * length(unique(M$lab)))
  msg("Figure 3 (agreement of MR methods) saved.")
}

IF <- list.files(file.path(ROOT, "cache", "instruments"), "\\.rds$", full.names = TRUE)
if (length(IF)) {
  I <- rbindlist(lapply(IF, function(f) readRDS(f)$info), fill = TRUE)
  im <- DRUG_META[match(I$id, id)]
  I[, `:=`(lab = fifelse(is.na(im$label), drug, im$label), class = factor(fifelse(is.na(im$class), "Other", im$class), CLASS_ORDER))]
  I[, lab := factor(lab, I[order(class, snps_final), lab])]
  fs2 <- ggplot(I, aes(snps_final, lab)) +
    geom_col(fill = "#0B4F8A", width = 0.7) +
    geom_vline(xintercept = 5, linetype = "dashed", linewidth = 0.3, colour = "grey30") +
    geom_text(aes(label = sprintf("F = %.0f", mean_F)), hjust = -0.15, size = (BASE - 1) / .pt) +
    facet_grid(class ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.22))) +
    labs(x = "Independent SNP instruments", y = NULL) + th() +
    theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1), panel.spacing = unit(1, "mm"))
  save_fig(fs2, "FigS2_instrument_strength", 5.5, 4.6)
  msg("Figure S2 (instrument strength) saved.")
}

wrapc <- function(x, n = 120) paste(strwrap(x, n), collapse = "\n")
ivw <- function(bx, by, sy) {
  w <- 1 / sy^2; b <- sum(w * bx * by) / sum(w * bx^2); se <- sqrt(1 / sum(w * bx^2))
  if (length(bx) > 1) { res <- (by - b * bx) / sy; s <- sqrt(sum(res^2) / (length(bx) - 1)); se <- se * max(1, s) }
  c(b = b, se = se)
}
pair_fig <- function(k) {
  x <- RES[[k]]; r <- R[key == k]
  d <- as.data.table(x$dat); cx <- CX[[k]]; cy <- CY[[k]]
  d[, `:=`(bx = beta.exposure / cx, sx = se.exposure / cx, by = beta.outcome / cy, sy = se.outcome / cy)]
  s <- sign(d$bx); s[s == 0] <- 1; d[, `:=`(bx = bx * s, by = by * s)]
  fin <- if (r$n_outliers > 0 && !is.null(x$mr_after)) d[outlier == FALSE] else d
  m <- as.data.table(x$mr_after %||% x$mr_before)[, .(method = MMAP[method], b = b * cx / cy, se = se * cx / cy, pval)]
  m <- m[!is.na(method)]
  icpt <- if (!is.null(x$ple) && NROW(x$ple)) x$ple$egger_intercept[1] / cy else 0
  ln <- m[, .(method, slope = b, intercept = fifelse(method == "MR-Egger", icpt, 0))]
  ln[, lab := factor(sprintf("%s (P %s)", method, peq(m$pval)), sprintf("%s (P %s)", method, peq(m$pval)))]
  colmap <- setNames(MCOL[as.character(ln$method)], levels(ln$lab))
  pA <- ggplot(fin, aes(bx, by)) +
    geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey60") + geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey60") +
    geom_linerange(aes(ymin = by - 1.96 * sy, ymax = by + 1.96 * sy), colour = "grey70", linewidth = 0.3) +
    geom_linerange(aes(xmin = bx - 1.96 * sx, xmax = bx + 1.96 * sx), colour = "grey70", linewidth = 0.3) +
    geom_abline(data = ln, aes(slope = slope, intercept = intercept, colour = lab), linewidth = 0.6) +
    geom_point(size = 1.2, colour = "grey15") +
    scale_colour_manual(values = colmap, name = NULL) + guides(colour = guide_legend(ncol = 2)) +
    labs(x = "SNP effect on drug use (log-odds)", y = "SNP effect on ADR (log-odds)", tag = "a") + th() +
    theme(legend.position = "bottom", legend.key.height = unit(3, "mm"), legend.key.width = unit(5, "mm"),
          legend.margin = margin(0, 0, 0, 0))
  ss <- fin[, .(SNP, b = by / bx, se = sy / abs(bx))][order(b)]
  pooled <- m[method %in% c("IVW", "MR-Egger", "Weighted median"), .(SNP = method, b, se)]
  sp <- rbind(ss[, type := "SNP"], pooled[, type := "Pooled"])
  sp[, SNP := factor(SNP, rev(unique(SNP)))]
  pB <- ggplot(sp, aes(exp(b), SNP)) + geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.3, colour = "grey40") +
    geom_linerange(aes(xmin = exp(b - 1.96 * se), xmax = exp(b + 1.96 * se), colour = type), linewidth = 0.35) +
    geom_point(aes(shape = type, colour = type), size = 1.3) +
    scale_colour_manual(values = c(SNP = "grey25", Pooled = "#0072B2"), guide = "none") +
    scale_shape_manual(values = c(SNP = 16, Pooled = 18), guide = "none") +
    scale_x_log10(labels = lab_or) + labs(x = "OR (95% CI), single SNP", y = NULL, tag = "b") + th()
  lo <- rbindlist(lapply(seq_len(nrow(fin)), function(i) { e <- ivw(fin$bx[-i], fin$by[-i], fin$sy[-i]); data.table(SNP = fin$SNP[i], b = e[["b"]], se = e[["se"]]) }))
  al <- ivw(fin$bx, fin$by, fin$sy); lo <- lo[order(b)][, SNP := factor(SNP, SNP)]
  pC <- ggplot(lo, aes(exp(b), SNP)) +
    annotate("rect", xmin = exp(al[["b"]] - 1.96 * al[["se"]]), xmax = exp(al[["b"]] + 1.96 * al[["se"]]), ymin = -Inf, ymax = Inf, fill = "#0072B2", alpha = 0.12) +
    geom_vline(xintercept = exp(al[["b"]]), colour = "#0072B2", linewidth = 0.4) +
    geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.3, colour = "grey40") +
    geom_linerange(aes(xmin = exp(b - 1.96 * se), xmax = exp(b + 1.96 * se)), colour = "grey45", linewidth = 0.35) +
    geom_point(size = 1.1, colour = "grey15") + scale_x_log10(labels = lab_or) +
    labs(x = "IVW OR (95% CI) leaving out each SNP", y = NULL, tag = "c") + th()
  vv <- m[method %in% c("IVW", "MR-Egger", "Weighted median")]
  pD <- ggplot(ss, aes(b, 1 / se)) +
    geom_vline(data = vv, aes(xintercept = b, colour = method), linewidth = 0.5) +
    geom_point(size = 1.2, colour = "grey15") + scale_colour_manual(values = MCOL, name = NULL) +
    labs(x = "Single-SNP estimate (log OR)", y = "Precision (1/SE)", tag = "d") + th() +
    theme(legend.position = "bottom", legend.key.width = unit(5, "mm"), legend.margin = margin(0, 0, 0, 0))
  nr <- nrow(sp); hB <- max(2.4, 0.11 * nr + 0.6)
  fig <- (pA | pD) / (pB | pC) + plot_layout(heights = c(3.2, hB)) +
    plot_annotation(caption = wrapc(sprintf("%s%s%s (UK Biobank). IVW OR %s (95%% CI %s\u2013%s) %s; P %s; FDR q %s; %d SNPs%s.",
      r$drug_lab, ARW, r$adr_lab, f2(r$OR_c), f2(r$lci_c), f2(r$uci_c), UNIT, peq(r$p), peq(r$FDR_q), as.integer(r$nsnp_final),
      if (r$n_outliers > 0) sprintf(" after removing %d outlier(s)", as.integer(r$n_outliers)) else "")),
      theme = theme(plot.caption = element_text(size = BASE - 1, hjust = 0)))
  nm <- paste0(if (r$FDR_q < ALPHA) "FDR_" else "P05_", substr(safe(paste(r$drug_lab, "to", r$adr_lab)), 1, 120))
  save_fig(fig, file.path("pairs", nm), WIDTH, 4.1 + hB)
  if (r$n_outliers > 0 && !is.null(x$mr_after)) {
    b0 <- m0 <- as.data.table(x$mr_before)[method == "Inverse variance weighted", b * cx / cy]
    b1 <- as.data.table(x$mr_after)[method == "Inverse variance weighted", b * cx / cy]
    d[, grp := factor(fifelse(outlier, "Outlier (removed)", "Retained"), c("Retained", "Outlier (removed)"))]
    lab_geom <- if (HAS_REPEL) ggrepel::geom_text_repel(data = d[outlier == TRUE], aes(label = SNP), size = (BASE - 1) / .pt,
                                                         colour = "#D55E00", min.segment.length = 0, seed = 1, segment.size = 0.25)
                else geom_text(data = d[outlier == TRUE], aes(label = SNP), size = (BASE - 1) / .pt, colour = "#D55E00", vjust = -0.8)
    po <- ggplot(d, aes(bx, by)) +
      geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey60") + geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey60") +
      geom_abline(aes(slope = b0, intercept = 0, linetype = "IVW before removal"), colour = "grey40", linewidth = 0.5) +
      geom_abline(aes(slope = b1, intercept = 0, linetype = "IVW after removal"), colour = "#0072B2", linewidth = 0.6) +
      geom_point(aes(colour = grp, shape = grp), size = 1.6) + lab_geom +
      scale_colour_manual(values = c("Retained" = "grey20", "Outlier (removed)" = "#D55E00"), name = NULL) +
      scale_shape_manual(values = c("Retained" = 16, "Outlier (removed)" = 17), name = NULL) +
      scale_linetype_manual(values = c("IVW before removal" = "dashed", "IVW after removal" = "solid"), name = NULL) +
      labs(x = "SNP effect on drug use (log-odds)", y = "SNP effect on ADR (log-odds)",
           caption = wrapc(sprintf("%s%s%s: IVW P %s before and P %s after removing %d outlier(s) (%s).",
                             r$drug_lab, ARW, r$adr_lab, peq(r$p_before), peq(r$p), as.integer(r$n_outliers), r$status_after), 85)) +
      th() + theme(legend.position = "bottom", legend.box = "vertical", legend.margin = margin(0, 0, 0, 0),
                   plot.caption = element_text(size = BASE - 1, hjust = 0))
    save_fig(po, file.path("pairs", paste0(nm, "_outliers")), 4.8, 4.4)
  }
}
PAIR_LIMIT <- if (exists("PAIR_LIMIT")) PAIR_LIMIT else Inf   # set PAIR_LIMIT <- 3 before source() for a quick test
for (k in head(R[order(p)][p < ALPHA, key], PAIR_LIMIT)) tryCatch(pair_fig(k), error = function(e) msg("  figure failed for ", k, ": ", conditionMessage(e)))
msg("Per-pair figures saved: ", min(PAIR_LIMIT, nrow(R[p < ALPHA])), " pairs (FDR_* = FDR-significant, P05_* = nominal).")

FS <- R[order(p), .(Drug = drug_lab, `Drug class` = class, ADR = adr_lab, `ADR category` = category, Verdict = verdict,
  SNPs = nsnp, `Outliers removed` = n_outliers, `Outlier SNPs` = outlier_snps, `Before: status` = status_before,
  `After: status` = status_after,
  `Before: OR (95% CI)` = sprintf("%s (%s-%s)", f2(OR_before_c), f2(lci_before_c), f2(uci_before_c)), `Before: P` = p_before,
  `Final SNPs` = nsnp_final, `OR (95% CI)` = sprintf("%s (%s-%s)", f2(OR_c), f2(lci_c), f2(uci_c)),
  `log OR` = b_c, SE = se_c, P = p, `FDR q` = FDR_q, `Bonferroni P` = Bonferroni_p,
  `MR-Egger OR` = exp(log(egger_OR) * conv), `MR-Egger P` = egger_p, `Weighted median OR` = exp(log(wm_OR) * conv),
  `Weighted median P` = wm_p, `Weighted mode OR` = exp(log(wmode_OR) * conv), `Weighted mode P` = wmode_p,
  `Directions agree` = directions_agree, `Cochran Q P` = Qp, I2, `Egger intercept P` = egger_intercept_p, I2GX,
  `MR-PRESSO global P` = presso_global_p, `Steiger correct` = steiger_correct, `Mean F` = mean_F,
  Flags = fifelse(flags == "", "none", flags), `Drug case fraction` = Kx, `ADR case fraction` = Ky,
  `ADR GWAS scale` = fifelse(is_linear(adr_id), "linear (converted)", "log-odds"), `Scale` = scale_note)]
LEG <- data.table(Item = c("Effect scale", "Conversion", "Flags", "Unchanged", "Original workbook"),
  Detail = c(paste0("Odds ratio of the ADR ", UNIT, "."),
             "UKB drug GWAS (BOLT-LMM) and ukb-a/b/d ADR GWAS are on the linear 0/1 scale; betas were divided by K(1-K), K = case fraction (Lloyd-Jones et al., Genetics 2018). ebi-a-GCST ADR GWAS are already log-odds.",
             "Egger = MR-Egger intercept P<0.05; Het = Cochran Q P<0.05; PRESSO = MR-PRESSO global P<0.05; Dir = methods disagree in direction; Steiger = reverse direction.",
             "P-values, FDR, heterogeneity, pleiotropy, MR-PRESSO, Steiger and outlier results are identical to UKB_drug_ADR_RESULTS.xlsx (they do not depend on scale).",
             "UKB_drug_ADR_RESULTS.xlsx keeps the unconverted estimates; use this v2 file for effect sizes."))
if (HAS_XL) {
  wb <- openxlsx::createWorkbook(); hs <- openxlsx::createStyle(fontColour = "white", fgFill = "#0B4F8A", textDecoration = "bold", wrapText = TRUE)
  addS <- function(nm, df) { df <- as.data.frame(df); for (c in names(df)) if (is.numeric(df[[c]])) df[[c]] <- signif(df[[c]], 4)
    openxlsx::addWorksheet(wb, nm); openxlsx::writeData(wb, nm, df, headerStyle = hs, withFilter = TRUE)
    openxlsx::freezePane(wb, nm, firstRow = TRUE); openxlsx::setColWidths(wb, nm, seq_len(ncol(df)), "auto") }
  addS("README", LEG); addS("Final_Summary_logodds", FS); addS("FDR_significant", FS[`FDR q` < ALPHA])
  addS("Case_fractions", KT)
  openxlsx::saveWorkbook(wb, file.path(ROOT, "UKB_drug_ADR_RESULTS_v2_logodds.xlsx"), overwrite = TRUE)
} else fwrite(FS, file.path(ROOT, "UKB_drug_ADR_RESULTS_v2_logodds.csv"))

LG <- c(
 "Figure 1. Genetic liability to 21 commonly used drugs and 16 adverse drug reaction (ADR) outcomes in UK Biobank.",
 sprintf("Each circle is one two-sample MR analysis (IVW, after outlier removal). Fill: log odds ratio of the ADR %s (blue = lower risk, red = higher risk; values beyond +/-%s shown at the limit). Size: -log10 P. Black outline: Benjamini-Hochberg FDR q < 0.05 across %d tests; grey outline: P < 0.05. Crosses: not tested (fewer than 5 SNPs after harmonisation). Drugs are grouped by therapeutic class and ADRs by organ system.", UNIT, LIM, nrow(R)),
 "",
 sprintf("Figure 2. Drug-ADR associations surviving FDR correction (q < 0.05; %d of %d tests).", nrow(RF), nrow(R)),
 sprintf("Odds ratios (95%% CI) %s from IVW MR after removal of MR-PRESSO/radial outliers. Filled squares: all sensitivity checks passed; open squares: at least one flag (Egger = MR-Egger intercept P < 0.05; Het = Cochran Q P < 0.05; PRESSO = MR-PRESSO global P < 0.05; Dir = methods disagree in direction; Steiger = reverse direction). Arrows: interval continues beyond the axis.", UNIT),
 "",
 "Figure 3. Agreement of five MR methods for FDR-significant drug-ADR pairs (IVW, MR-Egger, weighted median, weighted mode, simple mode).",
 "",
 sprintf("Figure S1. All drug-ADR associations with P < 0.05 (%d of %d), layout as Figure 2.", nrow(RN), nrow(R)),
 "Figure S2. Number of independent genome-wide significant instruments per drug and mean F-statistic; dashed line: minimum of 5 SNPs required for MR.",
 "",
 "Per-pair figures (pairs/): a, scatter of SNP effects on drug use and ADR (log-odds scale) with slopes of the five MR methods; b, single-SNP and pooled estimates; c, leave-one-out IVW; d, funnel plot. *_outliers: SNPs removed by MR-PRESSO/radial IVW and IVW slopes before and after removal.")
writeLines(LG, file.path(OUT, "FIGURE_LEGENDS.txt"))
msg("==== DONE ====  Figures: ", OUT, "   Legends: FIGURE_LEGENDS.txt")
