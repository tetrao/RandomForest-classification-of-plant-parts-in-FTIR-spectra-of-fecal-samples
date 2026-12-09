
rm(list = ls())

#### Packages #####
library(ranger)
library(caret)
library(tidyverse)
library(data.table)
library(rsample)

##### Functions for Feature Aggregation  #####
# Helper functions
trapz <- function(x, y) {
  nx <- length(x)
  if (nx < 2) return(NA_real_)
  sum((x[-1] - x[-nx]) * (y[-1] + y[-nx])) / 2
}

lin_baseline <- function(x, y) {
  y0 <- y[1]; y1 <- y[length(y)]
  x0 <- x[1]; x1 <- x[length(x)]
  if (!is.finite(y0) || !is.finite(y1) || x1 == x0) return(y)
  m  <- (y1 - y0) / (x1 - x0)
  b  <- y0 - m * x0
  y - (m * x + b)
}

centroid <- function(x, y_pos) {
  S <- sum(y_pos)
  if (!is.finite(S) || S <= 0) return(NA_real_)
  sum(x * y_pos) / S
}

band_features_one <- function(x_wn, y_abs, bands,
                              min_points_area = 2,
                              min_points_height = 1,
                              adapt_expand = TRUE,
                              expand_step = 2,
                              max_expands = 3) {
  o <- order(x_wn)
  x <- x_wn[o]; y <- y_abs[o]
  out <- list()
  for (b in bands) {
    lo <- min(b$lower, b$upper); hi <- max(b$lower, b$upper)
    sel <- which(x >= lo & x <= hi)
    if (adapt_expand && length(sel) < min_points_height) {
      ex <- 0
      while (length(sel) < min_points_height && ex < max_expands) {
        ex <- ex + 1
        lo <- lo - expand_step
        hi <- hi + expand_step
        sel <- which(x >= lo & x <= hi)
      }
    }
    nm <- b$name

    A <- NA_real_; H <- NA_real_; Cen <- NA_real_
    if (length(sel) >= min_points_height) {
      xx <- x[sel]; yy <- y[sel]
      yy_bc  <- lin_baseline(xx, yy)
      H <- max(yy_bc, na.rm = TRUE)

      if (length(sel) >= min_points_area) {
        yy_pos <- pmax(yy_bc, 0)
        A <- trapz(xx, yy_pos)
        S <- sum(yy_pos)
        if (is.finite(S) && S > 0) Cen <- centroid(xx, yy_pos)
      } else {
        A <- 0
        Cen <- NA_real_
      }
    }
    vals <- c(A, H, Cen)
    names(vals) <- c(paste0(nm, "_area"),
                     paste0(nm, "_height"),
                     paste0(nm, "_centroid"))
    out[[nm]] <- vals
  }
  unlist(unname(out))
}

# Band aggregates
make_default_bands <- function() {
  list(
    # OH
    #  list(name = "OH_3490_3080", lower = 3080, upper = 3490), # removed
    # Lipids
    list(name = "TriGly_1750_1738",   lower = 1738, upper = 1750),
    #  list(name = "Lipids_1470_1445",   lower = 1445, upper = 1470), # removed
    # Proteins
    list(name = "AmideII_1580_1520",  lower = 1520, upper = 1580),
    list(name = "AmideI_1653_1645",   lower = 1645, upper = 1653),
    # Aromatics
    list(name = "Phenolics_1606_1600", lower = 1600, upper = 1606),
    list(name = "Lignin_1515_1500",   lower = 1500, upper = 1515),
    # Carbohydrates
    list(name = "Cellu_1060_1050",    lower = 1050, upper = 1060),
    #  list(name = "Carb_1035_1020",     lower = 1020, upper = 1035), # removed
    list(name = "Cellu_1011_1000",    lower = 1000, upper = 1011),
    list(name = "Cellu_997_980",      lower =  980, upper =  997),
    # Fructose
    list(name = "FructoseOx_780_773", lower =  773, upper =  780),
    # Oxalate
    list(name = "Oxalate_1320_1312",  lower = 1312, upper = 1320),
    # Tannins
    # list(name = "Tannin_1724_1716",   lower = 1716, upper = 1724), # removed
    # Resin
    list(name = "Resin_Phenolics_1495_1475", lower = 1475, upper = 1495)
  )
}

# Main function
aggregate_bands_df <- function(df,
                               meta_cols = 1:6,
                               remove_region = c(2500, 1800),
                               bands = make_default_bands()) {
  stopifnot(all(meta_cols %in% seq_len(ncol(df))))
  spec_cols <- setdiff(seq_len(ncol(df)), meta_cols)
  if (length(spec_cols) < 3) stop("Not enough columns found")

  coln    <- colnames(df)[spec_cols]
  wn_vals <- suppressWarnings(as.numeric(gsub(",", ".", sub("^[^0-9]*", "", coln))))
  if (anyNA(wn_vals)) stop("Colnames must be wavenumbers ('3304.5', '3304,5' or 'wn_3304.5').")

  keep <- rep(TRUE, length(wn_vals))
  if (!is.null(remove_region) && length(remove_region) == 2) {
    lo <- min(remove_region); hi <- max(remove_region)
    keep <- !(wn_vals <= hi & wn_vals >= lo)
  }
  wn_keep <- wn_vals[keep]

  mat <- as.matrix(df[, spec_cols, drop = FALSE])[, keep, drop = FALSE]
  if (!is.numeric(mat)) stop("Spectral data is not numeric.")

  feat_list <- lapply(seq_len(nrow(mat)), function(i) band_features_one(wn_keep, mat[i, ], bands))
  lens <- vapply(feat_list, length, integer(1))
  if (length(unique(lens)) != 1) stop("Band feature vectors have different lengths. Check band windows.")
  feat_df <- as.data.frame(do.call(rbind, feat_list), check.names = TRUE)
  rownames(feat_df) <- rownames(df)

  cbind(df[, meta_cols, drop = FALSE], feat_df)
}


##### Data ####
data <- fread("https://raw.githubusercontent.com/tetrao/RandomForest-classification-of-plant-parts-in-FTIR-spectra-of-fecal-samples/refs/heads/main/Revision/IBK_L_raw_FTIR_data.csv",
             header = TRUE, dec = ",", sep = ";", stringsAsFactors = FALSE)
data <- as.data.frame(data)

# Classification subset: needles, berries, leaves
keep_parts <- c("berries", "needles", "leaves")
data$part <- trimws(data$part)
data$sp   <- trimws(data$sp)
data <- data[data$part %in% keep_parts, ]

table(data$part)
table(data$species)


##### Spectra: 1) remove artefact region, 2) SNV ####
spec_cols <- grep("^X?[0-9]+([.,][0-9]+)?$", names(data), value = TRUE)
wn_all    <- as.numeric(gsub(",", ".", sub("^X", "", spec_cols)))
if (anyNA(wn_all)) stop("Wavenumbers not readable: ", paste(head(spec_cols[is.na(wn_all)]), collapse = ", "))

keep_wn   <- !(wn_all >= 1800 & wn_all <= 2500)
spec_cols <- spec_cols[keep_wn]
wn        <- wn_all[keep_wn]
cat("Spectral columns after removal of the artefact region:", length(spec_cols), "\n")

spectra <- as.matrix(data[, spec_cols]); storage.mode(spectra) <- "numeric"
ID      <- as.character(data[["ID"]])

snv <- function(x) (x - mean(x)) / sd(x)
spectra_snv <- as.data.frame(t(apply(spectra, 1, snv)))
colnames(spectra_snv) <- as.character(wn)

data_snv <- cbind(ID = ID, part = as.character(data[["part"]]), spectra_snv)

##### Aggregate Features ####
result <- aggregate_bands_df(data_snv,
                             meta_cols     = 1:2,
                             remove_region = NULL,   # already removed before SNV
                             bands         = make_default_bands())

feature_cols <- grep("_height$", names(result))
is_constant  <- vapply(result[, feature_cols, drop = FALSE],
                       function(v) all(is.na(v)) || length(unique(v[!is.na(v)])) <= 1, logical(1))
feature_cols <- feature_cols[!is_constant]

X_all <- as.matrix(result[, feature_cols, drop = FALSE]); storage.mode(X_all) <- "numeric"
part  <- as.factor(result$part)
cat("Features:", ncol(X_all), "\n")


##### Split Training/Test Data  #########
# All spectra (technical replicates) of a fecal sample are kept in the same partition
set.seed(7)

id_part   <- aggregate(part ~ ID, data = result, FUN = function(x) unique(x)[1])
id_part   <- id_part[order(id_part$ID), ]
id_groups <- split(id_part$ID, id_part$part)
train_ids <- unlist(lapply(id_groups, function(v) {
  v[sample.int(length(v), size = max(1, round(0.8 * length(v))))]
}), use.names = FALSE)

train_idx <- result$ID %in% train_ids
test_idx  <- !train_idx

train_set <- cbind.data.frame(part = part[train_idx], X_all[train_idx, , drop = FALSE])
test_set  <- cbind.data.frame(part = part[test_idx],  X_all[test_idx,  , drop = FALSE])

# Overview: fecal samples (IDs) and spectra per food type and partition
partition_overview <- tibble(
  food_type = data$sp,
  part      = as.character(part),
  ID        = result$ID,
  partition = ifelse(train_idx, "training", "test")
) %>%
  group_by(part, food_type, partition) %>%
  summarise(ids = n_distinct(ID), spectra = n(), .groups = "drop") %>%
  pivot_wider(names_from = partition, values_from = c(ids, spectra), values_fill = 0) %>%
  select(part, food_type, any_of(c("ids_training", "spectra_training", "ids_test", "spectra_test"))) %>%
  arrange(part, food_type)

totals <- partition_overview %>%
  summarise(across(where(is.numeric), sum)) %>%
  mutate(part = "total", food_type = "")
partition_overview <- bind_rows(partition_overview, totals)

print(as.data.frame(partition_overview), row.names = FALSE)

#### HPO config ####
USE_HPO_BEST    <- FALSE    # TRUE = adopt best parameter combination from HPO
TIE_TOL         <- 0.005   # Tie: simpler model (larger min.node.size, smaller mtry)
MANUAL_MTRY     <- 1       # if USE_HPO_BEST = FALSE
MANUAL_MIN_NODE <- 2       # if USE_HPO_BEST = FALSE
N_TREES_FINAL   <- 1000


#### Hyperparameter Tuning ####
# 10-fold cross-validation on the training set, grouped by fecal sample (ID)
train_set_cv <- cbind.data.frame(ID = result$ID[train_idx], train_set)
set.seed(7)
folds <- group_vfold_cv(train_set_cv, group = ID, v = 10)

tune_grid <- expand.grid(
  mtry          = c(1, 2, 5, 10),
  min.node.size = c(1, 2, 5, 10, 50)
)
tune_grid <- subset(tune_grid, mtry <= ncol(X_all))   # mtry cannot exceed the number of features

cv_results <- tune_grid %>%
  purrr::pmap_dfr(function(mtry, min.node.size) {
    fold_accs <- map_dbl(folds$splits, function(split) {
      train_fold <- analysis(split)   %>% select(-ID)   # ID only used for fold assignment
      val_fold   <- assessment(split) %>% select(-ID)
      model <- ranger(dependent.variable.name = "part", data = train_fold,
                      mtry = mtry, min.node.size = min.node.size, seed = 7)
      mean(predict(model, data = val_fold)$predictions == val_fold$part)
    })
    tibble(mtry = mtry, min.node.size = min.node.size,
           mean_accuracy = mean(fold_accs), sd_accuracy = sd(fold_accs))
  }) %>%
  arrange(desc(mean_accuracy))
print(cv_results, n = Inf)

best_hp <- cv_results %>%
  filter(mean_accuracy >= max(mean_accuracy) - TIE_TOL) %>%
  arrange(desc(min.node.size), mtry, desc(mean_accuracy)) %>%
  slice(1)


#### Random Forest Classification of plant parts in spectra of fecal samples ####
table(train_set$part)
table(test_set$part)

if (USE_HPO_BEST) {
  final_mtry <- best_hp$mtry; final_min_node <- best_hp$min.node.size; hp_source <- "HPO"
} else {
  final_mtry <- MANUAL_MTRY;  final_min_node <- MANUAL_MIN_NODE;       hp_source <- "manual"
}
cat("Final hyperparameters (", hp_source, "): mtry =", final_mtry,
    "| min.node.size =", final_min_node, "| num.trees =", N_TREES_FINAL, "\n")

rf_model <- ranger(
  dependent.variable.name = "part",
  data          = train_set,
  num.trees     = N_TREES_FINAL,
  mtry          = final_mtry,
  min.node.size = final_min_node,
  seed          = 7
)
stopifnot(rf_model$mtry == final_mtry, rf_model$min.node.size == final_min_node)
print(rf_model)


# Test set prediction (spectrum level)
predictions <- predict(rf_model, data = test_set)
conf_matrix <- confusionMatrix(predictions$predictions, test_set$part)
print(conf_matrix)


#### Performance at sample level #####
# Predictions of all replicate spectra of a fecal sample are aggregated by
# majority vote; uncertainty is estimated by a cluster bootstrap over samples.
N_BOOT <- 2000

sample_df <- tibble(ID         = result$ID[test_idx],
                    true_class = as.character(test_set$part),
                    pred       = as.character(predictions$predictions)) %>%
  group_by(ID, true_class) %>%
  summarise(n_spectra            = n(),
            prop_spectra_correct = mean(pred == true_class),
            pred_sample          = names(which.max(table(pred))),   # ties: alphabetically first class
            .groups = "drop")
cat("\nTest samples:", nrow(sample_df), "| Ties in majority vote:",
    sum(sapply(split(as.character(predictions$predictions), result$ID[test_idx]),
               function(p) sum(table(p) == max(table(p))) > 1)), "\n")

cm_sample <- confusionMatrix(factor(sample_df$pred_sample, levels = levels(part)),
                             factor(sample_df$true_class,  levels = levels(part)))
cat("\nConfusion matrix at sample level (rows = prediction, columns = true class):\n")
print(cm_sample$table)
class_metrics_sample <- data.frame(class = levels(part),
                                   cm_sample$byClass[, c("Sensitivity", "Precision", "F1")],
                                   row.names = NULL)
print(class_metrics_sample, digits = 3)

bal_acc <- function(p, t) mean(sapply(unique(t), function(k) mean(p[t == k] == k)))
macro_f <- function(p, t) mean(sapply(unique(t), function(k) {
  tp <- sum(p == k & t == k); fp <- sum(p == k & t != k); fn <- sum(p != k & t == k)
  if (tp == 0) 0 else 2 * tp / (2 * tp + fp + fn) }))

kappa_fn <- function(p, t) {
  lv <- levels(part)
  tab <- table(factor(p, levels = lv), factor(t, levels = lv))
  n <- sum(tab); po <- sum(diag(tab)) / n
  pe <- sum(rowSums(tab) * colSums(tab)) / n^2
  if (pe == 1) NA_real_ else (po - pe) / (1 - pe)
}

spectra_by_id <- split(tibble(true_class = as.character(test_set$part),
                              pred       = as.character(predictions$predictions)),
                       result$ID[test_idx])

metrics <- function(s) {
  sp <- bind_rows(spectra_by_id[s$ID])
  c(accuracy_sample     = mean(s$pred_sample == s$true_class),
    balanced_acc_sample = bal_acc(s$pred_sample, s$true_class),
    macro_f1_sample     = macro_f(s$pred_sample, s$true_class),
    kappa_sample        = kappa_fn(s$pred_sample, s$true_class),
    accuracy_spectra    = mean(sp$pred == sp$true_class),
    kappa_spectra       = kappa_fn(sp$pred, sp$true_class))
}

set.seed(1)
boot <- replicate(N_BOOT, metrics(sample_df[sample(nrow(sample_df), replace = TRUE), ]))
results_sample <- data.frame(metric   = rownames(boot),
                             observed = metrics(sample_df),
                             ci_lower = apply(boot, 1, quantile, 0.025, na.rm = TRUE),
                             ci_upper = apply(boot, 1, quantile, 0.975, na.rm = TRUE),
                             row.names = NULL)
cat("\nTest metrics with 95% CI (cluster bootstrap over samples, ", N_BOOT, " replicates):\n", sep = "")
print(results_sample, digits = 3)


#### Variable importance (sample-grouped cross-validation) #####
vi_num_trees     <- N_TREES_FINAL
vi_mtry          <- final_mtry
vi_min_node_size <- final_min_node

n_repeats <- 5    # repetitions of the grouped 10-fold cross-validation
n_perm    <- 10   # permutations per feature and fold

vi_grouped <- map_dfr(seq_len(n_repeats), function(rep) {
  set.seed(1000 + rep)
  folds_rep <- group_vfold_cv(train_set_cv, group = ID, v = 10)

  map_dfr(seq_along(folds_rep$splits), function(k) {
    split      <- folds_rep$splits[[k]]
    train_fold <- analysis(split)   %>% select(-ID)
    val_fold   <- assessment(split) %>% select(-ID)

    model <- ranger(dependent.variable.name = "part", data = train_fold,
                    num.trees = vi_num_trees, mtry = vi_mtry,
                    min.node.size = vi_min_node_size, seed = 1000 + rep)
    base_acc <- mean(predict(model, val_fold)$predictions == val_fold$part)

    map_dfr(setdiff(names(val_fold), "part"), function(f) {
      drops <- map_dbl(seq_len(n_perm), function(p) {
        vf <- val_fold
        vf[[f]] <- sample(vf[[f]])
        base_acc - mean(predict(model, vf)$predictions == vf$part)
      })
      tibble(repeat_id = rep, fold = k, variable = f, importance = mean(drops))
    })
  })
})

importance_summary <- vi_grouped %>%
  group_by(variable) %>%
  summarise(mean_importance = mean(importance), sd_importance = sd(importance),
            n = n(), .groups = "drop") %>%
  arrange(desc(mean_importance))
print(importance_summary, n = 50)


#### Optional: data sets of SNV-normalized wavenumbers without feature aggregation ####
# Same split as above; can be used to train a model on the full SNV spectra.
X_all_r <- as.matrix(spectra_snv)
is_constant_r <- apply(X_all_r, 2, function(v) length(unique(v[!is.na(v)])) <= 1)
X_all_r <- X_all_r[, !is_constant_r, drop = FALSE]

train_set_r <- cbind.data.frame(part = part[train_idx], X_all_r[train_idx, , drop = FALSE])
test_set_r  <- cbind.data.frame(part = part[test_idx],  X_all_r[test_idx,  , drop = FALSE])


#### Session info (R and package versions) ####
sessionInfo()
