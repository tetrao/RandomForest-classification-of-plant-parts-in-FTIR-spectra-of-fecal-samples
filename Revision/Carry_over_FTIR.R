#______________________________________________________________________________#
# Carry-over-Analyse (Silhouette nach Rousseeuw 1987) für Losungsspektren
# - Fütterungsblöcke werden automatisch aus Datum + Futter (sp + part) gebildet
# - alle Spektren (alle Pflanzenteile, alle Arten, auch Mischfutter)
# - zwei Ebenen: Band-Features (15 Banden-Höhen) und Vollspektrum (SNV)
#
# Je Losungsprobe i (Mittel der technischen Replikate), Euklidische Abstände:
#   a(i) = mittlerer Abstand zu den übrigen Proben des eigenen Blocks
#   b(i) = mittlerer Abstand zu den Proben des letzten Sammeltags des Vorgängerblocks
#   s(i) = (b - a) / max(a, b): +1 = wie eigenes Futter, -1 = wie Vorgängerfutter
# Carry-over: s an Tag 1 niedriger als an späteren Tagen desselben Blocks.
#______________________________________________________________________________#

rm(list = ls())
library(tidyverse)
library(lme4)

##### Einstellungen ############################################################
DATA_FILE     <- "IBK_L_raw_FTIR_data.csv"   # nur EINE Datei
#DATA_FILE   <- "FK_L_raw_FTIR_data.csv"
REMOVE_REGION <- c(1800, 2500)               # vor der SNV entfernt
ID_COL        <- "ID"                        # Losungsprobe (Replikate werden gemittelt)
PART_COL      <- "part"
FEED_SP_COL   <- "sp"
DATE_COL      <- "date"
MAX_GAP_DAYS  <- 1      # Block beginnt neu bei Futterwechsel ODER Lücke > MAX_GAP_DAYS;
                        # Vorgänger gilt nur, wenn er höchstens MAX_GAP_DAYS vorher endet
RUN_FULL_SPECTRUM <- TRUE

##### Bandfenster (identisch zur RF-Pipeline v9 halten!) #######################
make_default_bands <- function() list(
  #list(name = "OH_3490_3080",              lower = 3080, upper = 3490),
  list(name = "TriGly_1750_1738",          lower = 1738, upper = 1750),
  #list(name = "Lipids_1470_1445",          lower = 1445, upper = 1470),
  list(name = "AmideI_1653_1645",          lower = 1645, upper = 1653),
  list(name = "AmideII_1580_1520",         lower = 1520, upper = 1580),
  list(name = "Phenolics_1606_1600",       lower = 1600, upper = 1606),
  list(name = "Lignin_1515_1500",          lower = 1500, upper = 1515),
  list(name = "Cellu_1060_1050",           lower = 1050, upper = 1060),
  #list(name = "Carb_1035_1020",            lower = 1020, upper = 1035),
  list(name = "Cellu_1011_1000",           lower = 1000, upper = 1011),
  list(name = "Cellu_997_980",             lower =  980, upper =  997),
  list(name = "FructoseOx_780_773",        lower =  773, upper =  780),
  list(name = "Oxalate_1320_1310",         lower = 1320, upper = 1320),
 # list(name = "Tannin_1724_1716",          lower = 1716, upper = 1724),
  list(name = "Resin_Phenolics_1495_1475", lower = 1475, upper = 1495)
)

lin_baseline <- function(x, y) {
  y0 <- y[1]; y1 <- y[length(y)]; x0 <- x[1]; x1 <- x[length(x)]
  if (!is.finite(y0) || !is.finite(y1) || x1 == x0) return(y)
  m <- (y1 - y0) / (x1 - x0); y - (m * x + (y0 - m * x0))
}

# Banden-Höhe nach linearer Basislinie (wie v9: "_height"-Features)
band_heights <- function(x_wn, y, bands, expand_step = 2, max_expands = 3) {
  o <- order(x_wn); x <- x_wn[o]; y <- y[o]
  vapply(bands, function(b) {
    lo <- min(b$lower, b$upper); hi <- max(b$lower, b$upper)
    sel <- which(x >= lo & x <= hi); ex <- 0
    while (length(sel) < 1 && ex < max_expands) {
      ex <- ex + 1; lo <- lo - expand_step; hi <- hi + expand_step
      sel <- which(x >= lo & x <= hi)
    }
    if (length(sel) == 0) return(NA_real_)
    max(lin_baseline(x[sel], y[sel]), na.rm = TRUE)
  }, numeric(1))
}

##### Daten laden ##############################################################
setwd("C:/Users/schae/Desktop/FWF Grouse/Feeding Experiment FK IBK/Revision/data")
data <- read.csv(DATA_FILE, header = TRUE, dec = ",", sep = ";", stringsAsFactors = FALSE)

miss <- setdiff(c(ID_COL, PART_COL, FEED_SP_COL, DATE_COL), names(data))
if (length(miss) > 0) stop("Spalten fehlen: ", paste(miss, collapse = ", "))

parse_date <- function(x) {
  x <- trimws(as.character(x))
  for (f in c("%Y-%m-%d","%d.%m.%Y","%d.%m.%y","%d/%m/%Y","%Y/%m/%d","%m/%d/%Y")) {
    d <- as.Date(x, format = f); if (all(!is.na(d[x != ""]))) return(d)
  }
  stop("Datum nicht lesbar. Beispiele: ", paste(head(unique(x)), collapse = ", "))
}

data <- data %>%
  mutate(ID      = as.character(.data[[ID_COL]]),
         part    = trimws(.data[[PART_COL]]),
         sp      = trimws(.data[[FEED_SP_COL]]),
         .date   = parse_date(.data[[DATE_COL]]),
         futter  = ifelse(endsWith(sp, paste0("_", part)) | endsWith(sp, paste0(" ", part)),
                          sp, paste(sp, part)))
cat("Spektren:", nrow(data), "| Proben (IDs):", n_distinct(data$ID), "\n")

# Konsistenz: je ID ein Datum und ein Futter
id_chk <- data %>% group_by(ID) %>%
  summarise(n_date = n_distinct(.date), n_futter = n_distinct(futter), .groups = "drop")
if (any(id_chk$n_date > 1 | id_chk$n_futter > 1))
  warning("IDs mit mehreren Daten oder Futtern: ",
          paste(head(id_chk$ID[id_chk$n_date > 1 | id_chk$n_futter > 1], 10), collapse = ", "))

##### Fütterungsblöcke automatisch aus Datum + Futter ##########################
# Sammeltage chronologisch; ein neuer Block beginnt bei Futterwechsel oder wenn
# zum vorherigen Sammeltag mehr als MAX_GAP_DAYS Tage liegen.
tage <- data %>% distinct(.date, futter) %>% arrange(.date, futter)

parallel <- tage %>% count(.date) %>% filter(n > 1)
if (nrow(parallel) > 0)
  warning("An ", nrow(parallel), " Tag(en) mehrere Futter gleichzeitig (z. B. ",
          paste(head(format(parallel$.date), 5), collapse = ", "),
          "). Vorgängerzuordnung dort prüfen!")

tage <- tage %>%
  mutate(luecke = as.integer(.date - lag(.date)),
         neu    = is.na(lag(futter)) | futter != lag(futter) | luecke > MAX_GAP_DAYS,
         block  = sprintf("B%03d", cumsum(neu)))
data <- data %>% left_join(select(tage, .date, futter, block), by = c(".date", "futter"))

blocks <- data %>%
  group_by(block) %>%
  summarise(futter = first(futter), start = min(.date), ende = max(.date),
            n_tage = as.integer(max(.date) - min(.date)) + 1L,
            n_ids = n_distinct(ID), .groups = "drop") %>%
  arrange(start) %>%
  mutate(vorg_block   = lag(block),
         vorg_futter  = lag(futter),
         luecke_tage  = as.integer(start - lag(ende)),
         vorg_gueltig = !is.na(vorg_block) & !is.na(luecke_tage) &
                        luecke_tage >= 1 & luecke_tage <= MAX_GAP_DAYS)

cat("\n=== Automatisch gebildete Fütterungsblöcke (bitte gegen Protokoll prüfen) ===\n")
print(as.data.frame(blocks), row.names = FALSE)

# Vergleich mit vorhandener Blockspalte (falls noch in der Datei)
if ("feeding_block" %in% names(data)) {
  vgl <- data %>% distinct(block, feeding_block = trimws(feeding_block)) %>%
    group_by(block) %>% summarise(feeding_blocks = paste(feeding_block, collapse = " + "),
                                  n = n(), .groups = "drop")
  if (any(vgl$n > 1)) warning("Automatische Blöcke über mehrere feeding_blocks: ",
                              paste(vgl$block[vgl$n > 1], collapse = ", "))
  blocks <- blocks %>% left_join(select(vgl, block, feeding_blocks), by = "block")
}

OUT_DIR <- file.path(getwd(), paste0("Carry_over_", tools::file_path_sans_ext(DATA_FILE)))
dir.create(OUT_DIR, showWarnings = FALSE)
write.csv2(blocks, file.path(OUT_DIR, "fuetterungsbloecke_auto.csv"), row.names = FALSE)

# Auswertbare Blöcke: gültiger Vorgänger mit anderem Futter
bl_eval <- blocks %>% filter(vorg_gueltig, futter != vorg_futter)
id_info <- data %>% distinct(ID, block, .date) %>%
  mutate(tag = as.integer(.date - blocks$start[match(block, blocks$block)]) + 1L)
cat("\nBlöcke mit gültigem Vorgänger und Futterwechsel:", nrow(bl_eval), "\n")

##### Spektren: Artefaktregion entfernen, dann SNV #############################
spec_cols <- grep("^X?[0-9]+([.,][0-9]+)?$", names(data), value = TRUE)
wn <- as.numeric(gsub(",", ".", sub("^X", "", spec_cols)))
if (anyNA(wn)) stop("Wellenzahlen nicht lesbar: ", paste(head(spec_cols[is.na(wn)]), collapse = ", "))
keep_wn <- !(wn >= min(REMOVE_REGION) & wn <= max(REMOVE_REGION))
spectra <- as.matrix(data[, spec_cols[keep_wn]]); storage.mode(spectra) <- "numeric"
wn <- wn[keep_wn]

snv <- function(x) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
spectra_snv <- t(apply(spectra, 1, snv))
colnames(spectra_snv) <- paste0("wn_", wn)

# Band-Features
bands  <- make_default_bands()
F_band <- t(apply(spectra_snv, 1, function(y) band_heights(wn, y, bands)))
colnames(F_band) <- paste0(vapply(bands, `[[`, "", "name"), "_height")

# Mittleres, z-standardisiertes Profil je Losungsprobe
make_profile <- function(X) {
  X <- scale(X)
  X <- X[, apply(X, 2, function(v) all(is.finite(v))), drop = FALSE]
  P <- rowsum(X, data$ID)
  P / as.vector(table(data$ID)[rownames(P)])
}

##### Carry-over-Funktion ######################################################
eucl <- function(a, b) sqrt(sum((a - b)^2))

run_carryover <- function(prof, label, dir) {
  dir.create(dir, showWarnings = FALSE)
  cat("\n############ Carry-over:", label, "(", ncol(prof), "Variablen ) ############\n")

  cf_id <- map_dfr(seq_len(nrow(bl_eval)), function(k) {
    b <- bl_eval$block[k]; vb <- bl_eval$vorg_block[k]
    prev_ids <- id_info %>% filter(block == vb) %>% filter(.date == max(.date)) %>% pull(ID)
    own_ids  <- id_info %>% filter(block == b) %>% pull(ID)
    if (length(prev_ids) == 0 || length(own_ids) < 2) return(NULL)
    map_dfr(own_ids, function(i) {
      a_i <- mean(vapply(setdiff(own_ids, i), function(j) eucl(prof[i, ], prof[j, ]), numeric(1)))
      b_i <- mean(vapply(prev_ids,            function(j) eucl(prof[i, ], prof[j, ]), numeric(1)))
      tibble(ID = i, block = b, tag = id_info$tag[id_info$ID == i][1],
             futter = bl_eval$futter[k], vorg_futter = bl_eval$vorg_futter[k],
             a_eigen = a_i, b_vorg = b_i, s = (b_i - a_i) / max(a_i, b_i))
    })
  }) %>%
    mutate(tag_gruppe = factor(ifelse(tag == 1, "Tag 1", ifelse(tag == 2, "Tag 2", "Tag 3+")),
                               levels = c("Tag 1", "Tag 2", "Tag 3+")),
           tag1 = factor(ifelse(tag == 1, "Tag 1", "Tag 2+"), levels = c("Tag 2+", "Tag 1")))
  write.csv2(cf_id, file.path(dir, "carry_over_je_ID.csv"), row.names = FALSE)
  cat("Auswertbare Blöcke:", n_distinct(cf_id$block), "| Proben:", nrow(cf_id), "\n")

  cf_tag <- cf_id %>% group_by(tag_gruppe) %>%
    summarise(n_ids = n(), n_bloecke = n_distinct(block),
              s_mittel = mean(s), s_median = median(s), s_sd = sd(s),
              a_eigen_mittel = mean(a_eigen), b_vorg_mittel = mean(b_vorg), .groups = "drop")
  print(as.data.frame(cf_tag), digits = 3, row.names = FALSE)
  write.csv2(cf_tag, file.path(dir, "carry_over_je_tag.csv"), row.names = FALSE)

  # Tests: gepaart je Block (Tag 1 vs. Mittel Tag 2+) und LMM mit Block als Zufallseffekt
  tests <- list()
  paar <- cf_id %>% group_by(block, tag1) %>% summarise(s = mean(s), .groups = "drop") %>%
    pivot_wider(names_from = tag1, values_from = s) %>% filter(!is.na(`Tag 1`), !is.na(`Tag 2+`))
  if (nrow(paar) >= 3) {
    w <- suppressWarnings(wilcox.test(paar$`Tag 1`, paar$`Tag 2+`, paired = TRUE, exact = FALSE))
    tests$paar <- tibble(test = paste0("Wilcoxon gepaart je Block, Tag 1 vs. Tag 2+ (n = ", nrow(paar), ")"),
                         differenz = mean(paar$`Tag 1` - paar$`Tag 2+`),
                         ci_unten = NA_real_, ci_oben = NA_real_,
                         anteil_bloecke_tag1_niedriger = mean(paar$`Tag 1` < paar$`Tag 2+`),
                         chisq = NA_real_, p = w$p.value)
  }
  if (n_distinct(cf_id$block) >= 3) {
    m <- tryCatch(lmer(s ~ tag1 + (1 | block), data = cf_id, REML = FALSE),
                  error = function(e) { message("LMM: ", conditionMessage(e)); NULL })
    if (!is.null(m)) {
      a  <- anova(update(m, . ~ . - tag1), m)
      ci <- tryCatch(confint(m, parm = "tag1Tag 1", method = "profile", quiet = TRUE),
                     error = function(e) confint(m, parm = "tag1Tag 1", method = "Wald"))
      tests$lmm <- tibble(test = paste0("LMM s ~ Tag1 + (1|Block), LRT (n = ", nrow(cf_id), " Proben)"),
                          differenz = fixef(m)[["tag1Tag 1"]],
                          ci_unten = ci[1, 1], ci_oben = ci[1, 2],
                          anteil_bloecke_tag1_niedriger = NA_real_,
                          chisq = a$Chisq[2], p = a$`Pr(>Chisq)`[2])
    }
  }
  tests_df <- bind_rows(tests)
  cat("\nTests (negative Differenz = Tag 1 näher am Vorgängerfutter):\n")
  print(as.data.frame(tests_df), digits = 3, row.names = FALSE)
  write.csv2(tests_df, file.path(dir, "carry_over_tests.csv"), row.names = FALSE)

  p <- ggplot(cf_id, aes(x = tag_gruppe, y = s)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
    geom_boxplot(outlier.shape = NA, fill = "grey90", width = 0.5) +
    geom_line(aes(group = block), colour = "grey60", alpha = 0.6) +
    geom_point(alpha = 0.7, size = 1.8) +
    scale_y_continuous(limits = c(-1, 1)) +
    labs(title = paste("Carry-over:", label),
         subtitle = paste0(n_distinct(cf_id$block), " Blöcke, ", nrow(cf_id),
                           " Proben; Linien verbinden Proben desselben Blocks"),
         x = NULL, y = "Silhouette s = (b - a) / max(a, b)") +
    theme_minimal()
  print(p)
  ggsave(file.path(dir, "carry_over.png"), p, width = 7, height = 5, dpi = 300, bg = "white")

  invisible(list(je_ID = cf_id, je_tag = cf_tag, tests = tests_df))
}

##### Ausführen ################################################################
res_feat <- run_carryover(make_profile(F_band), "Band-Features",
                          file.path(OUT_DIR, "features"))
if (RUN_FULL_SPECTRUM)
  res_full <- run_carryover(make_profile(spectra_snv), "Vollspektrum (SNV)",
                            file.path(OUT_DIR, "vollspektrum"))

# Gegenüberstellung
alle_tests <- bind_rows(res_feat$tests %>% mutate(ebene = "Features", .before = 1),
                        if (RUN_FULL_SPECTRUM) res_full$tests %>% mutate(ebene = "Vollspektrum", .before = 1))
cat("\n### Gegenüberstellung ###\n")
print(as.data.frame(alle_tests), digits = 3, row.names = FALSE)
write.csv2(alle_tests, file.path(OUT_DIR, "carry_over_tests_beide_ebenen.csv"), row.names = FALSE)
cat("Ergebnisse gespeichert in:", OUT_DIR, "\n")
