# Carry-over analysis (silhouette after Rousseeuw 1987) for fecal spectra
# - feeding blocks are derived automatically from date + food type (sp)
# - all spectra (all plant parts, all species, including mixed diets)
# - two levels: band features (11 band heights) and full spectrum (SNV)
#
# For each fecal sample i (mean of technical replicates), Euclidean distances:
#   a(i) = mean distance to the other samples of its own block
#   b(i) = mean distance to the samples from the last collection day of the preceding block
#   s(i) = (b - a) / max(a, b): +1 = resembles own diet, -1 = resembles preceding diet
# Carry-over: s lower on day 1 than on later days of the same block.

rm(list = ls())
library(tidyverse)
library(lme4)

# setwd("C:/path/to/output")   # optional: local folder for output files

##### Settings ############################################################
DATA_URL      <- "https://raw.githubusercontent.com/tetrao/RandomForest-classification-of-plant-parts-in-FTIR-spectra-of-fecal-samples/refs/heads/main/Revision/IBK_L_raw_FTIR_data.csv"
# DATA_URL    <- ".../FK_L_raw_FTIR_data.csv"  
REMOVE_REGION <- c(1800, 2500)   # removed before SNV
ID_COL        <- "ID"            # fecal sample (technical replicates are averaged)
PART_COL      <- "part"
FEED_SP_COL   <- "sp"            # food type (species + plant part)
DATE_COL      <- "date"
MAX_GAP_DAYS  <- 1               # new block at food change or gap > MAX_GAP_DAYS;
                                 # predecessor valid only if it ended at most MAX_GAP_DAYS before
RUN_FULL_SPECTRUM <- TRUE

##### Band aggregates (identical to the classification script) ##############
make_default_bands <- function() list(
  # list(name = "OH_3490_3080",            lower = 3080, upper = 3490),  # removed
  list(name = "TriGly_1750_1738",          lower = 1738, upper = 1750),
  # list(name = "Lipids_1470_1445",        lower = 1445, upper = 1470),  # removed
  list(name = "AmideII_1580_1520",         lower = 1520, upper = 1580),
  list(name = "AmideI_1653_1645",          lower = 1645, upper = 1653),
  list(name = "Phenolics_1606_1600",       lower = 1600, upper = 1606),
  list(name = "Lignin_1515_1500",          lower = 1500, upper = 1515),
  list(name = "Cellu_1060_1050",           lower = 1050, upper = 1060),
  # list(name = "Carb_1035_1020",          lower = 1020, upper = 1035),  # removed
  list(name = "Cellu_1011_1000",           lower = 1000, upper = 1011),
  list(name = "Cellu_997_980",             lower =  980, upper =  997),
  list(name = "FructoseOx_780_773",        lower =  773, upper =  780),
  list(name = "Oxalate_1320_1312",         lower = 1312, upper = 1320),
  # list(name = "Tannin_1724_1716",        lower = 1716, upper = 1724),  # removed
  list(name = "Resin_Phenolics_1495_1475", lower = 1475, upper = 1495)
)

lin_baseline <- function(x, y) {
  y0 <- y[1]; y1 <- y[length(y)]; x0 <- x[1]; x1 <- x[length(x)]
  if (!is.finite(y0) || !is.finite(y1) || x1 == x0) return(y)
  m <- (y1 - y0) / (x1 - x0); y - (m * x + (y0 - m * x0))
}

# Band height after linear baseline correction ("_height" features)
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

##### Load data ##############################################################
data <- read.csv(DATA_URL, header = TRUE, dec = ",", sep = ";", stringsAsFactors = FALSE)

missing_cols <- setdiff(c(ID_COL, PART_COL, FEED_SP_COL, DATE_COL), names(data))
if (length(missing_cols) > 0) stop("Columns missing: ", paste(missing_cols, collapse = ", "))

parse_date <- function(x) {
  x <- trimws(as.character(x))
  for (f in c("%Y-%m-%d","%d.%m.%Y","%d.%m.%y","%d/%m/%Y","%Y/%m/%d","%m/%d/%Y")) {
    d <- as.Date(x, format = f); if (all(!is.na(d[x != ""]))) return(d)
  }
  stop("Date not readable: ", paste(head(unique(x)), collapse = ", "))
}

data <- data %>%
  mutate(ID        = as.character(.data[[ID_COL]]),
         part      = trimws(.data[[PART_COL]]),
         sp        = trimws(.data[[FEED_SP_COL]]),
         .date     = parse_date(.data[[DATE_COL]]),
         food_type = ifelse(endsWith(sp, paste0("_", part)) | endsWith(sp, paste0(" ", part)),
                            sp, paste(sp, part)))
cat("Spectra:", nrow(data), "| Samples (IDs):", n_distinct(data$ID), "\n")

# Consistency: one date and one food type per ID
id_check <- data %>% group_by(ID) %>%
  summarise(n_date = n_distinct(.date), n_food = n_distinct(food_type), .groups = "drop")
if (any(id_check$n_date > 1 | id_check$n_food > 1))
  warning("IDs with several dates or food types: ",
          paste(head(id_check$ID[id_check$n_date > 1 | id_check$n_food > 1], 10), collapse = ", "))

##### Feeding blocks derived from date + food type ###########################
# Sampling days in chronological order; a new block starts at a change of food
# type or if more than MAX_GAP_DAYS days lie between consecutive sampling days.
days <- data %>% distinct(.date, food_type) %>% arrange(.date, food_type)

parallel <- days %>% count(.date) %>% filter(n > 1)
if (nrow(parallel) > 0)
  warning(nrow(parallel), " day(s) with several food types (e.g. ",
          paste(head(format(parallel$.date), 5), collapse = ", "),
          "). Check assignment of preceding blocks!")

days <- days %>%
  mutate(gap       = as.integer(.date - lag(.date)),
         new_block = is.na(lag(food_type)) | food_type != lag(food_type) | gap > MAX_GAP_DAYS,
         block     = sprintf("B%03d", cumsum(new_block)))
data <- data %>% left_join(select(days, .date, food_type, block), by = c(".date", "food_type"))

blocks <- data %>%
  group_by(block) %>%
  summarise(food_type = first(food_type), start = min(.date), end = max(.date),
            n_days = as.integer(max(.date) - min(.date)) + 1L,
            n_ids = n_distinct(ID), .groups = "drop") %>%
  arrange(start) %>%
  mutate(prev_block     = lag(block),
         prev_food_type = lag(food_type),
         gap_days       = as.integer(start - lag(end)),
         prev_valid     = !is.na(prev_block) & !is.na(gap_days) &
                          gap_days >= 1 & gap_days <= MAX_GAP_DAYS)

cat("\n=== Automatically derived feeding blocks ===\n")
print(as.data.frame(blocks), row.names = FALSE)

# Comparison with an existing block column (if present in the file)
if ("feeding_block" %in% names(data)) {
  comp <- data %>% distinct(block, feeding_block = trimws(feeding_block)) %>%
    group_by(block) %>% summarise(feeding_blocks = paste(feeding_block, collapse = " + "),
                                  n = n(), .groups = "drop")
  if (any(comp$n > 1)) warning("Automatic blocks spanning several feeding_blocks: ",
                               paste(comp$block[comp$n > 1], collapse = ", "))
  blocks <- blocks %>% left_join(select(comp, block, feeding_blocks), by = "block")
}

OUT_DIR <- file.path(getwd(), paste0("Carry_over_", tools::file_path_sans_ext(basename(DATA_URL))))
dir.create(OUT_DIR, showWarnings = FALSE)
write.csv2(blocks, file.path(OUT_DIR, "feeding_blocks_auto.csv"), row.names = FALSE)

# Evaluable blocks: valid predecessor with a different food type
bl_eval <- blocks %>% filter(prev_valid, food_type != prev_food_type)
id_info <- data %>% distinct(ID, block, .date) %>%
  mutate(day = as.integer(.date - blocks$start[match(block, blocks$block)]) + 1L)
cat("\nBlocks with valid predecessor and change of food type:", nrow(bl_eval), "\n")

##### Spectra: remove artefact region, then SNV ###############################
spec_cols <- grep("^X?[0-9]+([.,][0-9]+)?$", names(data), value = TRUE)
wn <- as.numeric(gsub(",", ".", sub("^X", "", spec_cols)))
if (anyNA(wn)) stop("Wavenumbers not readable: ", paste(head(spec_cols[is.na(wn)]), collapse = ", "))
keep_wn <- !(wn >= min(REMOVE_REGION) & wn <= max(REMOVE_REGION))
spectra <- as.matrix(data[, spec_cols[keep_wn]]); storage.mode(spectra) <- "numeric"
wn <- wn[keep_wn]

snv <- function(x) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
spectra_snv <- t(apply(spectra, 1, snv))
colnames(spectra_snv) <- paste0("wn_", wn)

# Band features
bands  <- make_default_bands()
F_band <- t(apply(spectra_snv, 1, function(y) band_heights(wn, y, bands)))
colnames(F_band) <- paste0(vapply(bands, `[[`, "", "name"), "_height")

# Mean z-standardised profile per fecal sample
make_profile <- function(X) {
  X <- scale(X)
  X <- X[, apply(X, 2, function(v) all(is.finite(v))), drop = FALSE]
  P <- rowsum(X, data$ID)
  P / as.vector(table(data$ID)[rownames(P)])
}

##### Carry-over function ######################################################
eucl <- function(a, b) sqrt(sum((a - b)^2))

run_carryover <- function(prof, label, dir) {
  dir.create(dir, showWarnings = FALSE)
  cat("\n############ Carry-over:", label, "(", ncol(prof), "variables ) ############\n")

  cf_id <- map_dfr(seq_len(nrow(bl_eval)), function(k) {
    b <- bl_eval$block[k]; pb <- bl_eval$prev_block[k]
    prev_ids <- id_info %>% filter(block == pb) %>% filter(.date == max(.date)) %>% pull(ID)
    own_ids  <- id_info %>% filter(block == b) %>% pull(ID)
    if (length(prev_ids) == 0 || length(own_ids) < 2) return(NULL)
    map_dfr(own_ids, function(i) {
      a_i <- mean(vapply(setdiff(own_ids, i), function(j) eucl(prof[i, ], prof[j, ]), numeric(1)))
      b_i <- mean(vapply(prev_ids,            function(j) eucl(prof[i, ], prof[j, ]), numeric(1)))
      tibble(ID = i, block = b, day = id_info$day[id_info$ID == i][1],
             food_type = bl_eval$food_type[k], prev_food_type = bl_eval$prev_food_type[k],
             a_own = a_i, b_prev = b_i, s = (b_i - a_i) / max(a_i, b_i))
    })
  }) %>%
    mutate(day_group = factor(ifelse(day == 1, "day 1", ifelse(day == 2, "day 2", "day 3+")),
                              levels = c("day 1", "day 2", "day 3+")),
           day1 = factor(ifelse(day == 1, "day 1", "day 2+"), levels = c("day 2+", "day 1")))
  write.csv2(cf_id, file.path(dir, "carry_over_per_ID.csv"), row.names = FALSE)
  cat("Evaluable blocks:", n_distinct(cf_id$block), "| Samples:", nrow(cf_id), "\n")

  cf_day <- cf_id %>% group_by(day_group) %>%
    summarise(n_ids = n(), n_blocks = n_distinct(block),
              s_mean = mean(s), s_median = median(s), s_sd = sd(s),
              a_own_mean = mean(a_own), b_prev_mean = mean(b_prev), .groups = "drop")
  print(as.data.frame(cf_day), digits = 3, row.names = FALSE)
  write.csv2(cf_day, file.path(dir, "carry_over_per_day.csv"), row.names = FALSE)

  # Tests: paired per block (day 1 vs. mean of later days) and LMM with block as random effect
  tests <- list()
  paired <- cf_id %>% group_by(block, day1) %>% summarise(s = mean(s), .groups = "drop") %>%
    pivot_wider(names_from = day1, values_from = s) %>% filter(!is.na(`day 1`), !is.na(`day 2+`))
  if (nrow(paired) >= 3) {
    w <- suppressWarnings(wilcox.test(paired$`day 1`, paired$`day 2+`, paired = TRUE, exact = FALSE))
    tests$paired <- tibble(test = paste0("Wilcoxon paired per block, day 1 vs. day 2+ (n = ", nrow(paired), ")"),
                           difference = mean(paired$`day 1` - paired$`day 2+`),
                           ci_lower = NA_real_, ci_upper = NA_real_,
                           prop_blocks_day1_lower = mean(paired$`day 1` < paired$`day 2+`),
                           chisq = NA_real_, p = w$p.value)
  }
  if (n_distinct(cf_id$block) >= 3) {
    m <- tryCatch(lmer(s ~ day1 + (1 | block), data = cf_id, REML = FALSE),
                  error = function(e) { message("LMM: ", conditionMessage(e)); NULL })
    if (!is.null(m)) {
      a  <- anova(update(m, . ~ . - day1), m)
      ci <- tryCatch(confint(m, parm = "day1day 1", method = "profile", quiet = TRUE),
                     error = function(e) confint(m, parm = "day1day 1", method = "Wald"))
      tests$lmm <- tibble(test = paste0("LMM s ~ day1 + (1|block), LRT (n = ", nrow(cf_id), " samples)"),
                          difference = fixef(m)[["day1day 1"]],
                          ci_lower = ci[1, 1], ci_upper = ci[1, 2],
                          prop_blocks_day1_lower = NA_real_,
                          chisq = a$Chisq[2], p = a$`Pr(>Chisq)`[2])
    }
  }
  tests_df <- bind_rows(tests)
  cat("\nTests (negative difference = day 1 closer to the preceding diet):\n")
  print(as.data.frame(tests_df), digits = 3, row.names = FALSE)
  write.csv2(tests_df, file.path(dir, "carry_over_tests.csv"), row.names = FALSE)

  invisible(list(per_ID = cf_id, per_day = cf_day, tests = tests_df))
}

##### Apply ################################################################
res_feat <- run_carryover(make_profile(F_band), "band features",
                          file.path(OUT_DIR, "features"))
if (RUN_FULL_SPECTRUM)
  res_full <- run_carryover(make_profile(spectra_snv), "full spectrum (SNV)",
                            file.path(OUT_DIR, "full_spectrum"))

# Comparison of both levels
all_tests <- bind_rows(res_feat$tests %>% mutate(level = "features", .before = 1),
                       if (RUN_FULL_SPECTRUM) res_full$tests %>% mutate(level = "full spectrum", .before = 1))
cat("\n### Comparison ###\n")
print(as.data.frame(all_tests), digits = 3, row.names = FALSE)
write.csv2(all_tests, file.path(OUT_DIR, "carry_over_tests_both_levels.csv"), row.names = FALSE)
cat("Results saved in:", OUT_DIR, "\n")

sessionInfo()
