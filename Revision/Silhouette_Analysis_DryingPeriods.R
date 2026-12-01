# R Script to investigate systematic spectral differences between two drying periods
# Comparison of spectra of the same diet types (species + plant part) between
# periods; permutation test at both the feature AND the full-spectrum level.
#
# v2: - diet taken directly from column sp (+ part), no block column needed
#     - period derived from columns season + year (e.g. "autumn" + 2022 -> "autumn_22")
#     - blocks (= permutation units) are formed automatically:
#       consecutive days with the same diet

rm(list = ls())

library(tidyverse)
library(cluster)

setwd("https://raw.githubusercontent.com/tetrao/RandomForest-classification-of-plant-parts-in-FTIR-spectra-of-fecal-samples/refs/heads/main/Revision") # Adapt path

##### Settings ############################################################
#DATA_FILE     <- "IBK_L_raw_FTIR_data.csv"   # nur EINE Datei
 DATA_FILE   <- "FK_L_raw_FTIR_data.csv"
REMOVE_REGION <- c(1800, 2500)
ID_COL        <- "ID"
PART_COL      <- "part"
FEED_SP_COL   <- "sp"
DATE_COL      <- "date"
SEASON_COL    <- "season"     # z. B. "autumn"
YEAR_COL      <- "year"       # z. B. 2022 oder 22
MAX_GAP_DAYS  <- 1            # Lücke > 1 Tag beginnt einen neuen Block desselben Futters
SEED          <- 7

# Trocknungsperioden: period 1 = autumn 2022 - spring 2023; period 2 = autumn 2023 - autumn 2024
PERIOD_MAP <- list(
  P1 = c("autumn_22", "summer_23"),
  P2 = c("autumn_23", "summer_24", "autumn_24")
)
# Saisons, die hier fehlen (z. B. summer_23), werden mit Warnung ausgeschlossen.

N_PERM_TEST        <- 999
MIN_IDS_PER_PERIOD <- 2
#keep_parts         <- c("berries", "needles", "leaves")

####### Feature Aggregation ####################################################
trapz <- function(x, y) { nx <- length(x); if (nx < 2) return(NA_real_)
sum((x[-1] - x[-nx]) * (y[-1] + y[-nx])) / 2 }

lin_baseline <- function(x, y) {
  y0 <- y[1]; y1 <- y[length(y)]; x0 <- x[1]; x1 <- x[length(x)]
  if (!is.finite(y0) || !is.finite(y1) || x1 == x0) return(y)
  m <- (y1 - y0) / (x1 - x0); y - (m * x + (y0 - m * x0))
}
centroid <- function(x, y_pos) { S <- sum(y_pos)
if (!is.finite(S) || S <= 0) return(NA_real_); sum(x * y_pos) / S }

band_features_one <- function(x_wn, y_abs, bands,
                              min_points_area = 2, min_points_height = 1,
                              expand_step = 2, max_expands = 3) {
  o <- order(x_wn); x <- x_wn[o]; y <- y_abs[o]; out <- list()
  for (b in bands) {
    lo <- min(b$lower, b$upper); hi <- max(b$lower, b$upper)
    sel <- which(x >= lo & x <= hi); ex <- 0
    while (length(sel) < min_points_height && ex < max_expands) {
      ex <- ex + 1; lo <- lo - expand_step; hi <- hi + expand_step
      sel <- which(x >= lo & x <= hi)
    }
    A <- NA_real_; H <- NA_real_; Cen <- NA_real_
    if (length(sel) >= min_points_height) {
      xx <- x[sel]; yy_bc <- lin_baseline(xx, y[sel]); H <- max(yy_bc, na.rm = TRUE)
      if (length(sel) >= min_points_area) {
        yy_pos <- pmax(yy_bc, 0); A <- trapz(xx, yy_pos); S <- sum(yy_pos)
        if (is.finite(S) && S > 0) Cen <- centroid(xx, yy_pos)
      } else A <- 0
    }
    vals <- c(A, H, Cen)
    names(vals) <- paste0(b$name, c("_area", "_height", "_centroid"))
    out[[b$name]] <- vals
  }
  unlist(unname(out))
}

# Bandfenster: identisch zur RF-Pipeline (v9) halten!
make_default_bands <- function() list(
  list(name = "OH_3490_3080",              lower = 3080, upper = 3490),
  list(name = "TriGly_1750_1738",          lower = 1738, upper = 1750),
  list(name = "Lipids_1470_1445",          lower = 1445, upper = 1470),
  list(name = "AmideI_1670_1625",          lower = 1625, upper = 1670),
  list(name = "AmideII_1580_1520",         lower = 1520, upper = 1580),
  list(name = "Phenolics_1606_1600",       lower = 1600, upper = 1606),
  list(name = "Lignin_1515_1500",          lower = 1500, upper = 1515),
  list(name = "Cellu_1060_1050",           lower = 1050, upper = 1060),
  list(name = "Carb_1035_1020",            lower = 1020, upper = 1035),
  list(name = "Cellu_1011_1000",           lower = 1000, upper = 1011),
  list(name = "Cellu_997_980",             lower =  980, upper =  997),
  list(name = "FructoseOx_780_773",        lower =  773, upper =  780),
  list(name = "Oxalate_1320_1310",         lower = 1310, upper = 1320),
  list(name = "Tannin_1724_1716",          lower = 1716, upper = 1724),
  list(name = "Resin_Phenolics_1495_1475", lower = 1475, upper = 1495)
)

aggregate_bands_df <- function(df, meta_cols, bands = make_default_bands()) {
  spec_cols <- setdiff(seq_len(ncol(df)), meta_cols)
  wn_vals <- suppressWarnings(as.numeric(sub(".*?(\\d+\\.?\\d*).*", "\\1",
                                             colnames(df)[spec_cols])))
  mat <- as.matrix(df[, spec_cols, drop = FALSE])
  feat_mat <- do.call(rbind, lapply(seq_len(nrow(mat)),
                                    function(i) band_features_one(wn_vals, mat[i, ], bands)))
  cbind(df[, meta_cols, drop = FALSE], as.data.frame(feat_mat, check.names = TRUE))
}

##### Daten laden ##############################################################
setwd("C:/Users/schae/Desktop/FWF Grouse/Feeding Experiment FK IBK/Revision/data")
data <- read.csv(DATA_FILE, header = TRUE, dec = ",", sep = ";", stringsAsFactors = FALSE)

need <- c(ID_COL, PART_COL, FEED_SP_COL, DATE_COL, SEASON_COL, YEAR_COL)
miss <- setdiff(need, names(data))
if (length(miss) > 0) stop("Spalten fehlen: ", paste(miss, collapse = ", "))

parse_date <- function(x) {
  x <- trimws(as.character(x))
  for (f in c("%Y-%m-%d","%d.%m.%Y","%d.%m.%y","%d/%m/%Y","%Y/%m/%d","%m/%d/%Y")) {
    d <- as.Date(x, format = f); if (all(!is.na(d[x != ""]))) return(d)
  }
  stop("Datum nicht lesbar.")
}

data <- data %>%
  mutate(part    = trimws(.data[[PART_COL]]),
         sp      = trimws(.data[[FEED_SP_COL]]),
         .date   = parse_date(.data[[DATE_COL]]),
         # Saison-Kürzel aus season + year: "autumn" + 2022 -> "autumn_22"
         saison  = paste0(tolower(trimws(.data[[SEASON_COL]])), "_",
                          sprintf("%02d", as.integer(.data[[YEAR_COL]]) %% 100)),
         # Futter = Art + Pflanzenteil (Teil nicht doppeln, falls sp ihn schon enthält)
         futter  = ifelse(endsWith(sp, paste0("_", part)) | endsWith(sp, paste0(" ", part)),
                          sp, paste(sp, part)))

##### Perioden zuordnen ########################################################
dopp <- intersect(PERIOD_MAP$P1, PERIOD_MAP$P2)
if (length(dopp) > 0) stop("Saison in beiden Perioden: ", paste(dopp, collapse = ", "),
                           " -> PERIOD_MAP anpassen")
saison_map <- unlist(lapply(names(PERIOD_MAP),
                            function(p) setNames(rep(p, length(PERIOD_MAP[[p]])), PERIOD_MAP[[p]])))
data$periode <- unname(saison_map[data$saison])

cat("Saisons in den Daten und ihre Periode:\n")
print(as.data.frame(data %>% distinct(ID = .data[[ID_COL]], saison, periode) %>% count(saison, periode)),
      row.names = FALSE)
ohne <- unique(data$saison[is.na(data$periode)])
if (length(ohne) > 0) warning("Saisons ohne Periode (werden ausgeschlossen): ", paste(ohne, collapse = ", "))

##### Automatische Blöcke (Permutationseinheit) ################################
# Je Futter: Sammeltage aufsteigend; ein neuer Block beginnt, wenn zum vorherigen
# Sammeltag desselben Futters mehr als MAX_GAP_DAYS Tage liegen. Funktioniert auch,
# wenn mehrere Futter parallel gefüttert wurden.
tage <- data %>%
  distinct(futter, periode, .date) %>%
  arrange(futter, .date) %>%
  group_by(futter) %>%
  mutate(neu   = is.na(lag(.date)) | as.integer(.date - lag(.date)) > MAX_GAP_DAYS |
           periode != lag(periode, default = first(periode)),
         block = paste0(futter, "_b", cumsum(neu))) %>%
  ungroup()
data <- data %>% left_join(select(tage, futter, .date, block), by = c("futter", ".date"))

# Kontrolle: automatische Blöcke vs. vorhandene Blockspalte (falls vorhanden)
if ("feeding_block" %in% names(data)) {
  vgl <- data %>% distinct(block, feeding_block) %>% count(block, name = "n_feeding_blocks")
  if (any(vgl$n_feeding_blocks > 1))
    warning("Automatische Blöcke, die mehrere feeding_blocks umfassen: ",
            paste(vgl$block[vgl$n_feeding_blocks > 1], collapse = ", "))
}

##### Filtern ##################################################################
data <- data %>% filter(!is.na(periode))
stopifnot(nrow(data) > 0)
cat("Verbleibende Spektren:", nrow(data), "\n")

##### Spektren: Artefaktregion entfernen, dann SNV ############################
spec_cols <- grep("^X?[0-9]+([.,][0-9]+)?$", names(data), value = TRUE)
spectra <- as.matrix(data[, spec_cols]); storage.mode(spectra) <- "numeric"
wn <- suppressWarnings(as.numeric(gsub(",", ".", sub("^[^0-9]*", "", colnames(spectra)))))
keep_wn <- !(wn >= min(REMOVE_REGION) & wn <= max(REMOVE_REGION))
spectra <- spectra[, keep_wn, drop = FALSE]; wn <- wn[keep_wn]

snv <- function(x) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
spectra_snv <- t(apply(spectra, 1, snv))
colnames(spectra_snv) <- paste0("wn_", wn)

ID <- as.character(data[[ID_COL]])

##### Band-Feature-Matrix #####################################################
df_snv <- data.frame(ID = ID, part = data$part, spectra_snv, check.names = FALSE)
agg    <- aggregate_bands_df(df_snv, meta_cols = 1:2)
feat   <- agg[, grepl("_height$", names(agg)), drop = FALSE]
bad    <- vapply(feat, function(v) anyNA(v) || length(unique(v)) <= 1, logical(1))
X_all  <- as.matrix(feat[, !bad, drop = FALSE]); storage.mode(X_all) <- "numeric"
cat("Band-Features:", ncol(X_all), "\n")

##### Proben-Info und Futter in beiden Perioden ################################
id_info <- data %>%
  transmute(ID = as.character(.data[[ID_COL]]), futter, periode, block, saison) %>%
  distinct(ID, .keep_all = TRUE)

uebersicht <- id_info %>%
  group_by(futter, periode) %>%
  summarise(ids = n(), bloecke = n_distinct(block), .groups = "drop") %>%
  pivot_wider(names_from = periode, values_from = c(ids, bloecke), values_fill = 0)
cat("\nProben und Blöcke je Futter und Periode:\n"); print(as.data.frame(uebersicht), row.names = FALSE)

futter_beide <- uebersicht %>%
  filter(ids_P1 >= MIN_IDS_PER_PERIOD, ids_P2 >= MIN_IDS_PER_PERIOD) %>% pull(futter)
cat("\nFutter in beiden Perioden:", length(futter_beide), "-", paste(futter_beide, collapse = ", "), "\n")
if (length(futter_beide) == 0) stop("Kein Futter in beiden Perioden.")

# Anzahl möglicher Periodenzuordnungen (Permutationen der Blocklabels je Futter)
n_zuordnungen <- id_info %>% filter(futter %in% futter_beide) %>%
  distinct(futter, block, periode) %>% group_by(futter) %>%
  summarise(k = choose(n(), sum(periode == "P1")), .groups = "drop") %>%
  pull(k) %>% prod()
cat("Mögliche Periodenzuordnungen der Blöcke:", n_zuordnungen, "\n")

####### Analyse-Funktionen ####################################################
sil_futter_g <- function(prof_mat, info, futter_vec) {
  map_dfr(futter_vec, function(fu) {
    sub <- info %>% filter(futter == fu)
    s <- silhouette(as.integer(factor(sub$periode)), dist(prof_mat[sub$ID, , drop = FALSE]))
    tibble(futter = fu, ID = sub$ID, periode = sub$periode, block = sub$block, s = s[, "sil_width"])
  })
}
period_means_g <- function(prof_mat, info, futter_vec) {
  map(futter_vec, function(fu) {
    sub <- info %>% filter(futter == fu)
    list(m1 = colMeans(prof_mat[sub$ID[sub$periode == "P1"], , drop = FALSE]),
         m2 = colMeans(prof_mat[sub$ID[sub$periode == "P2"], , drop = FALSE]))
  })
}
stat_mean_g  <- function(sil) mean(sil$s)
stat_dist_g  <- function(pm)  mean(vapply(pm, function(x) sqrt(sum((x$m2 - x$m1)^2)), numeric(1)))
stat_bands_g <- function(pm)  Reduce(`+`, lapply(pm, function(x) x$m2 - x$m1)) / length(pm)

run_period_analysis <- function(X_feat, ID_vec, info, futter_vec, label) {
  cat("\n### Periodentest:", label, "(", ncol(X_feat), "Features )\n")
  
  X_z <- scale(X_feat)
  X_z <- X_z[, apply(X_z, 2, function(v) all(is.finite(v))), drop = FALSE]
  cnt <- as.vector(table(ID_vec)[rownames(rowsum(X_z, ID_vec))])
  prof_mat <- (rowsum(X_z, ID_vec) / cnt)[info$ID, , drop = FALSE]
  
  info_beide <- info %>% filter(futter %in% futter_vec)
  sil_obs   <- sil_futter_g(prof_mat, info_beide, futter_vec)
  obs       <- stat_mean_g(sil_obs)
  pm_obs    <- period_means_g(prof_mat, info_beide, futter_vec)
  obs_dist  <- stat_dist_g(pm_obs)
  obs_bands <- stat_bands_g(pm_obs)
  
  # Permutation: Periodenlabels zwischen Blöcken desselben Futters vertauschen
  set.seed(SEED)
  blk_per <- info_beide %>% distinct(futter, block, periode)
  perm <- map(seq_len(N_PERM_TEST), function(i) {
    bp <- blk_per %>% group_by(futter) %>% mutate(periode = sample(periode)) %>% ungroup()
    info_p <- info_beide %>% select(-periode) %>% left_join(select(bp, block, periode), by = "block")
    pm <- period_means_g(prof_mat, info_p, futter_vec)
    list(sil = stat_mean_g(sil_futter_g(prof_mat, info_p, futter_vec)),
         dist = stat_dist_g(pm), bands = stat_bands_g(pm))
  })
  perm_sil   <- vapply(perm, `[[`, numeric(1), "sil")
  perm_dist  <- vapply(perm, `[[`, numeric(1), "dist")
  perm_bands <- do.call(rbind, lapply(perm, `[[`, "bands"))
  pval <- function(o, null) (1 + sum(null >= o)) / (length(null) + 1)
  
  test <- tibble(
    ebene = label,
    statistik = c("Silhouette nach Periode (innerhalb Futter)",
                  "Abstand der Periodenmittelwerte (innerhalb Futter)"),
    beobachtet    = c(obs, obs_dist),
    null_mittel   = c(mean(perm_sil), mean(perm_dist)),
    null_sd       = c(sd(perm_sil), sd(perm_dist)),
    p_permutation = c(pval(obs, perm_sil), pval(obs_dist, perm_dist)),
    n_futter = length(futter_vec), n_ids = nrow(sil_obs),
    n_bloecke = n_distinct(sil_obs$block), n_zuordnungen = n_zuordnungen)
  print(as.data.frame(test), digits = 3, row.names = FALSE)
  
  band_diff <- map_dfr(futter_vec, function(fu) {
    sub <- info_beide %>% filter(futter == fu)
    m1 <- colMeans(prof_mat[sub$ID[sub$periode == "P1"], , drop = FALSE])
    m2 <- colMeans(prof_mat[sub$ID[sub$periode == "P2"], , drop = FALSE])
    tibble(futter = fu, feature = colnames(prof_mat), differenz_P2_minus_P1 = m2 - m1)
  })
  band_p <- vapply(colnames(prof_mat), function(f)
    (1 + sum(abs(perm_bands[, f]) >= abs(obs_bands[f]))) / (N_PERM_TEST + 1), numeric(1))
  band_sum <- band_diff %>% group_by(feature) %>%
    summarise(mittlere_differenz = mean(differenz_P2_minus_P1),
              anteil_P2_hoeher = mean(differenz_P2_minus_P1 > 0),
              n_futter = n(), .groups = "drop") %>%
    mutate(p_permutation = band_p[feature],
           p_bh = p.adjust(p_permutation, method = "BH")) %>%
    arrange(p_permutation, desc(abs(mittlere_differenz)))
  cat("\nFeatures: Differenz P2 - P1 (", label, ") - Top 15:\n", sep = "")
  print(as.data.frame(head(band_sum, 15)), digits = 3, row.names = FALSE)
  
  invisible(list(test = test, band_sum = band_sum))
}

##### Beide Ebenen rechnen ####################################################
res_features <- run_period_analysis(X_all,       ID, id_info, futter_beide, "Features")
res_vollspek <- run_period_analysis(spectra_snv, ID, id_info, futter_beide, "Vollspektrum")

##### Gegenüberstellung und Export ############################################
tests <- bind_rows(res_features$test, res_vollspek$test)
cat("\n### Gegenueberstellung beider Ebenen ###\n")
print(as.data.frame(tests), digits = 3, row.names = FALSE)

 OUT_DIR <- file.path(getwd(), paste0("Periodenvergleich_", tools::file_path_sans_ext(DATA_FILE)))
dir.create(OUT_DIR, showWarnings = FALSE)
write.csv2(tests,                  file.path(OUT_DIR, "perioden_tests.csv"),            row.names = FALSE)
write.csv2(res_features$band_sum,  file.path(OUT_DIR, "perioden_banden_features.csv"),  row.names = FALSE)
write.csv2(uebersicht,             file.path(OUT_DIR, "perioden_uebersicht_futter.csv"), row.names = FALSE)
write.csv2(tage %>% filter(futter %in% futter_beide) %>%
             group_by(futter, periode, block) %>%
             summarise(start = min(.date), ende = max(.date), n_tage = n(), .groups = "drop"),
           file.path(OUT_DIR, "perioden_auto_bloecke.csv"), row.names = FALSE)
cat("Ergebnisse gespeichert in:", OUT_DIR, "\n")
