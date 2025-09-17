#### DATA IMPORT, NORMLAIZATION, CLEANING ####

load_package_quietly <- function(package) {suppressMessages(suppressWarnings(library(package, character.only = TRUE)))}
invisible(lapply(c("tidyverse", "ggfortify", "ggbeeswarm", "factoextra", "rlang", "scales", "matrixStats", "purrr", "mixOmics", "caret", "ROCR", "corrplot", "EnhancedVolcano", "pROC", "reshape2", "ComplexHeatmap", "circlize", "umap", "RColorBrewer", "ggpubr", "emmeans"), load_package_quietly))
setwd("~/Downloads")

micromets <- read.csv("~/Downloads/Research/Billiar Lab/Data/PAMPer/micromets.csv")
pamper <- read.csv("~/Downloads/Research/Billiar Lab/Data/PAMPer/Metabolomics layer of PAMPer deduplicated.csv")
pamper_outcomes <- read.csv("~/Downloads/Research/Billiar Lab/Data/PAMPer/Outcomes.csv")
swat <- read.csv("~/Downloads/Research/Billiar Lab/Data/SWAT/SWAT.csv", check.names = FALSE)
swat_outcomes <- read.csv("~/Downloads/Research/Billiar Lab/Data/SWAT/SWAT_clinical.csv")
origins <- read.csv("~/Downloads/Research/Billiar Lab/Data/PAMPer/Origins.csv", check.names = FALSE)

names <- pamper$BIOCHEMICAL
pamper <- dplyr::select(pamper, -c(1:13)) %>%
  t() %>%
  as.data.frame()
pamper[,1] <- replace(pamper[,1], is.na(pamper[,1]), 0)
colnames(pamper) <- names
colnames(pamper)[1] <- "TIME"
pamper <- pamper %>%
  mutate(STATUS = case_when(
    startsWith(rownames(pamper), "M") ~ "Control",
    startsWith(rownames(pamper), "P") ~ "Trauma")) %>%
  mutate(GROUP = case_when(
    STATUS == "Control" ~ "HC",
    STATUS == "Trauma" & TIME == 0 ~ "T0",
    STATUS == "Trauma" & TIME == 24 ~ "T24",
    STATUS == "Trauma" & TIME == 72 ~ "T72")) %>%
  dplyr::select(-c(1, 900))
groups <- pamper$GROUP
pamper <- pamper[,-899] %>%
  log2() %>%
  scale() %>%
  as.data.frame()

CClusters <- pamper_outcomes %>%
  mutate(RESPONDER = case_when(
    !is.na(tdiff) & tdiff <= 3 ~ "Early-Nonsurvivors",
    (!is.na(tdiff) & tdiff > 3) | icu_los >= 7 ~ "Non-resolving",
    is.na(tdiff) ~ "Resolving"
  )) %>%
  mutate(TDM = case_when(
    !is.na(alive_at_30) & alive_at_30 == 1 ~ "Alive",
    !is.na(alive_at_30) & alive_at_30 == 2 ~ "Dead",
    alive_at_30 == 3 | is.na(alive_at_30) ~ NA
  )) %>%
  mutate(TBI = case_when(
    !is.na(traumatic_brain_injury) & traumatic_brain_injury == 1 ~ "Yes",
    !is.na(traumatic_brain_injury) & traumatic_brain_injury == 2 ~ "No" 
  )) %>%
  mutate(TBI_Severity = case_when(
    !is.na(ais_head) & ais_head < 1 ~ "No_TBI",
    !is.na(ais_head) & ais_head >= 1 & ed_highest_gcs >= 13 & ed_highest_gcs <= 15 ~ "Mild_TBI",
    !is.na(ais_head) & ais_head >= 1 & ed_highest_gcs >= 9 & ed_highest_gcs <= 12 ~ "Mod_TBI",
    !is.na(ais_head) & ais_head >= 1 & ed_highest_gcs < 9 ~ "Sev_TBI"
  )) %>%
  mutate(gender = case_when(
    gender == 1 ~ "Male",
    gender == 2 ~ "Female",
    gender == 3 ~ "Unknown"
  ))

data_row_names <- substr(rownames(pamper), 1, 8)
matching_rows <- match(data_row_names, CClusters$`Study.ID`)
matching_indices <- !is.na(matching_rows)
pamper$RESPONDER[matching_indices] <- CClusters$RESPONDER[matching_rows[matching_indices]]
pamper$TDM[matching_indices] <- CClusters$TDM[matching_rows[matching_indices]]
pamper$AGE[matching_indices] <- CClusters$age[matching_rows[matching_indices]]
pamper$GENDER[matching_indices] <- CClusters$gender[matching_rows[matching_indices]]
pamper$TBI[matching_indices] <- CClusters$TBI[matching_rows[matching_indices]]
pamper$GCS[matching_indices] <- CClusters$ed_highest_gcs[matching_rows[matching_indices]]
pamper$AIS_HEAD[matching_indices] <- CClusters$ais_head[matching_rows[matching_indices]]
pamper$TBI_SEVERITY[matching_indices] <- CClusters$TBI_Severity[matching_rows[matching_indices]]
pamper$SBP[matching_indices] <- CClusters$ed_initial_sbp[matching_rows[matching_indices]]
pamper$GROUP <- groups
Responder <- pamper$RESPONDER
TDM <- pamper$TDM
AGE <- pamper$AGE
GENDER <- pamper$GENDER
TBI <- pamper$TBI
GCS <- pamper$GCS
AIS_HEAD <- pamper$AIS_HEAD
TBI_SEVERITY <- pamper$TBI_SEVERITY
whole_pamper <- pamper #### PAMPer whole metabolome

pamper_microbial <- pamper[,-c(899:907)] %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column() %>%
  right_join(micromets, by = c("rowname" = "metabolites")) %>%
  column_to_rownames("rowname") %>%
  t() %>%
  as.data.frame()
pamper_microbial$GROUP <- groups
pamper_microbial$RESPONDER <- Responder
pamper_microbial$TDM <- TDM
pamper_microbial$AGE <- AGE
pamper_microbial$GENDER <- GENDER
pamper_microbial$TBI <- TBI
pamper_microbial$GCS <- GCS
pamper_microbial$AIS_HEAD <- AIS_HEAD
pamper_microbial$TBI_SEVERITY <- TBI_SEVERITY #### PAMPer MicroMets

SClusters <- swat_outcomes %>%
  mutate(RESPONDER = case_when(
    TDM == 1 & Hospital_days <= 3 ~ "Early-Nonsurvivors",
    (TDM == 1 & Hospital_days > 3) | (TDM == 0 & ICU_days > 7) ~ "Non-resolving",
    TDM == 0 & ICU_days <= 7 ~ "Resolving"
  ),
  TBI = case_when(
    !is.na(TBI) & TBI == 1 ~ "Yes",
    !is.na(TBI) & TBI == 0 ~ "No"
  ))

swat <- swat %>%
  left_join(SClusters, by = c("Name" = "Name")) %>%
  column_to_rownames("Name")
times <- swat$`Time point`
resolver <- swat$RESPONDER
age <- swat$Age
gender <- swat$Female
tbi <- swat$TBI

swat <- swat[,-c(1, 1023:1031)] %>%
  log2() %>%
  scale() %>%
  as.data.frame()
swat$TIME <- times
swat$RESPONDER <- resolver
swat$AGE <- age
swat$GENDER <- gender
swat$TBI <- tbi
whole_swat <- swat #### SWAT whole metabolome

swat_microbial <- swat[,-c(1022:1026)] %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column() %>%
  right_join(micromets, by = c("rowname" = "metabolites")) %>%
  column_to_rownames("rowname") %>%
  t() %>%
  as.data.frame()
swat_microbial$TIME <- times
swat_microbial$RESPONDER <- resolver
swat_microbial$AGE <- age
swat_microbial$GENDER <- gender
swat_microbial$TBI <- tbi #### SWAT MicroMets

more_clin <- read.csv("~/Downloads/swat_clin.csv")
data <- swat_microbial %>%
  rownames_to_column() %>%
  left_join(more_clin, by = c("rowname" = "Name")) %>%
  filter(RESPONDER == "Early-Nonsurvivors" & TIME == 0)
sum(data$BLACK == "Checked")

# ------------------------------------------------------------------------------------------------------------------------ #

#### sPLS-DA MICROMET EXTRACTION ####

set.seed(123)
data <- whole_pamper[, -c(900, 903:906)] %>%
    filter(GROUP == "T24" & !is.na(RESPONDER)) %>%
  dplyr::select(-c(900:902))
swat <- whole_swat %>%
  filter(TIME == 24 & !is.na(RESPONDER) & RESPONDER != "Early-Nonsurvivors") %>%
  dplyr::select(-c(1022, 1024:1026))

shared_preds <- intersect(setdiff(names(data), "RESPONDER"), setdiff(names(swat), "RESPONDER"))
data <- data[, c(shared_preds, "RESPONDER")]
swat <- swat[, c(shared_preds, "RESPONDER")]

X <- data.matrix(data[, shared_preds])
Y <- factor(data$RESPONDER)
X_swat <- data.matrix(swat[, shared_preds])
Y_swat <- factor(swat$RESPONDER)

outer_folds <- createFolds(Y, k = 5, list = TRUE)
n_runs      <- length(outer_folds)
fpr_grid    <- seq(0, 1, length.out = 100)
results     <- numeric(n_runs)
tpr_matrix  <- matrix(NA, nrow = n_runs, ncol = length(fpr_grid))

for (i in seq_along(outer_folds)) {
  test_idx <- outer_folds[[i]]
  X_train <- X[-test_idx,]
  Y_train <- Y[-test_idx]
  X_test <- X[test_idx,]
  Y_test <- Y[test_idx]
  
  tune_res <- tune.splsda(X_train, Y_train, ncomp = 5, validation = "Mfold", folds = 3, measure = "AUC",
                          test.keepX = seq(1, 100, 1), nrepeat = 20, progressBar = FALSE)
  ncomp <- tune_res$choice.ncomp$ncomp
  keepX <- tune_res$choice.keepX[[ncomp]]
  
  model <- mixOmics::splsda(X_train, Y_train, ncomp = ncomp, keepX = keepX)
  score <- predict(model, X_test)$predict[, 2, ncomp]
  roc_i <- roc(response = Y_test, predictor = score, quiet = TRUE)
  results[i] <- as.numeric(auc(roc_i))
  coords_i <- coords(roc_i, x = fpr_grid, input = "fpr", ret = "tpr", transpose = FALSE)
  tpr_matrix[i, ] <- as.numeric(unlist(coords_i))
}

mean_auc = mean(results)
paste0("Mean internal AUC: ", mean(results))
boot_aucs <- replicate(10000, mean(sample(results, replace = TRUE)))
paste0("95% CI: ", quantile(boot_aucs, c(0.025, 0.975)))

plot_data <- data.frame(
  fpr      = fpr_grid,
  mean_tpr = colMeans(tpr_matrix),
  ci_lower = apply(tpr_matrix, 2, quantile, probs = 0.025),
  ci_upper = apply(tpr_matrix, 2, quantile, probs = 0.975)
)

tune_res <- tune.splsda(X, Y, ncomp = 5, validation = "Mfold", folds = 5, measure = "AUC", test.keepX = seq(1, 100, 1),
                        nrepeat = 20, progressBar = FALSE)
ncomp <- tune_res$choice.ncomp$ncomp
keepX <- tune_res$choice.keepX[[ncomp]]
model <- mixOmics::splsda(X, Y, ncomp = ncomp, keepX = keepX)
loadings <- model$loadings$X %>%
  as.data.frame() %>%
  arrange(abs(comp1))

train_cols <- colnames(model$X)
swat_al <- X_swat[, train_cols, drop = FALSE]
score <- predict(model, swat_al)$predict[, 2, ncomp]
auc_swat <- as.numeric(roc(response = Y_swat, predictor = score, quiet = TRUE)$auc)
paste0("Validation AUC: ", auc_swat)

roc_swat <- roc(response = Y_swat, predictor = score, quiet = TRUE)
auc_swat <- as.numeric(auc(roc_swat))

coords_s <- coords(roc_swat, x = "all", ret = c("specificity", "sensitivity"), transpose = FALSE)
df_s <- data.frame(fpr = 1 - coords_s$specificity, tpr = coords_s$sensitivity)
interp_tpr <- approx(x = df_s$fpr, y = df_s$tpr, xout = fpr_grid, method = "linear", ties = mean)$y

plot_data_swat <- data.frame(fpr = fpr_grid, tpr = interp_tpr)
plot_int <- data.frame(fpr = plot_data$fpr, tpr = plot_data$mean_tpr)

col_int <- "#D53E4F"  
col_swat <- "#3288BD"

ggplot() +
  geom_ribbon(
    data = plot_data,
    aes(x = fpr, ymin = ci_lower, ymax = ci_upper),
    fill = col_int,
    alpha = 0.4
  ) +
  geom_line(data = plot_data, aes(x = fpr, y = mean_tpr, color = sprintf("Internal (AUC = %.3f)", mean_auc)), size = 1.5, lineend = "round") +
  geom_line(data = plot_data_swat, aes(x = fpr, y = tpr, color = sprintf("SWAT (AUC = %.3f)", auc_swat)), size = 1.5, linetype = "solid",
            lineend = "round") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray70", size = 1) +
  scale_x_continuous("False Positive Rate", labels = percent_format(accuracy = 1), breaks = seq(0, 1, 0.25), limits = c(0, 1)) +
  scale_y_continuous("True Positive Rate", labels = percent_format(accuracy = 1), breaks = seq(0, 1, 0.25), limits = c(0, 1)) +
  scale_color_manual(name = NULL,
                     values = setNames(c(col_int, col_swat), c(sprintf("Internal (AUC = %.3f)", mean_auc),
                                                               sprintf("SWAT (AUC = %.3f)", auc_swat)))) +
  labs(title = "ROC Curves: Internal vs. SWAT Validation", subtitle =
         sprintf("Mean internal AUC over %d folds  |  Validation AUC on held‑out SWAT = %.3f",  n_runs, auc_swat),
       caption  = paste0("Generated on ", format(Sys.Date(), "%B %d, %Y"))) +
  coord_fixed(ratio = 1) +
  theme_minimal(base_size = 14, base_family = "Helvetica") +
  theme(
    plot.title = element_text(face = "bold", size = 20, margin = margin(b = 5)),
    plot.subtitle = element_text(size = 14, margin = margin(b = 10)),
    plot.caption = element_text(size = 9, hjust = 0.5, color = "gray50"),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "gray20"),
    legend.position = c(0.65, 0.25),
    legend.background = element_rect(fill = "transparent"),
    legend.key = element_rect(fill = "transparent"),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank())

# ------------------------------------------------------------------------------------------------------------------------ #

#### MICROMETS sPLS-DA ####

set.seed(123)
data <- pamper_microbial %>%
  filter(GROUP == "T0" & TBI == "Yes" & !is.na(RESPONDER)) %>%
  dplyr::select(c(1:143, RESPONDER))
swat <- swat_microbial %>%
  filter(TIME == 24 & !is.na(RESPONDER) & RESPONDER != "Early-Nonsurvivors") %>%
  dplyr::select(c(1:143, RESPONDER))
X <- data[,-144]
Y <- factor(data$RESPONDER)
X_swat <- swat[,-144]
Y_swat <- factor(swat$RESPONDER)

outer_folds <- createFolds(Y, k = 5, list = TRUE)
n_runs      <- length(outer_folds)
fpr_grid    <- seq(0, 1, length.out = 100)
results     <- numeric(n_runs)
tpr_matrix  <- matrix(NA, nrow = n_runs, ncol = length(fpr_grid))

for (i in seq_along(outer_folds)) {
  test_idx  <- outer_folds[[i]]
  X_tr      <- X[-test_idx,]
  Y_tr      <- Y[-test_idx]
  X_te      <- X[test_idx,]
  Y_te      <- Y[test_idx]
  
  tune_res <- tune.splsda(X_tr, Y_tr, ncomp = 5, validation = "Mfold", folds = 3, measure = "AUC",
                          test.keepX = seq(1, 100, 1), nrepeat = 20, progressBar = FALSE)
  ncomp <- tune_res$choice.ncomp$ncomp
  keepX <- tune_res$choice.keepX[[ncomp]]
  
  model <- mixOmics::splsda(X_tr, Y_tr, ncomp = ncomp, keepX = keepX)
  score <- predict(model, X_te)$predict[, 2, ncomp]
  roc_i <- roc(response = Y_te, predictor = score, quiet = TRUE)
  results[i] <- as.numeric(auc(roc_i))
  coords_i <- coords(roc_i, x = fpr_grid, input = "fpr", ret = "tpr", transpose = FALSE)
  tpr_matrix[i, ] <- as.numeric(unlist(coords_i))
}

mean_auc = mean(results)
paste0("Mean internal AUC: ", mean(results))
paste0("SD: ", sd(results))
boot_aucs <- replicate(10000, mean(sample(results, replace = TRUE)))
paste0("95% CI: ", quantile(boot_aucs, c(0.025, 0.975)))

plot_data <- data.frame(
  fpr      = fpr_grid,
  mean_tpr = colMeans(tpr_matrix),
  ci_lower = apply(tpr_matrix, 2, quantile, probs = 0.025),
  ci_upper = apply(tpr_matrix, 2, quantile, probs = 0.975)
)

tune_res <- tune.splsda(X, Y, ncomp = 5, validation = "Mfold", folds = 5, measure = "AUC", test.keepX = seq(1, 100, 1),
                        nrepeat = 20, progressBar = FALSE)
ncomp <- tune_res$choice.ncomp$ncomp
keepX <- tune_res$choice.keepX[[ncomp]]
model <- mixOmics::splsda(X, Y, ncomp = ncomp, keepX = keepX)

train_cols <- colnames(model$X)
swat_al <- X_swat[, train_cols, drop = FALSE]
score <- predict(model, swat_al)$predict[, 2, ncomp]
auc_swat <- as.numeric(roc(response = Y_swat, predictor = score, quiet = TRUE)$auc)
paste0("Validation AUC: ", auc_swat)

roc_swat <- roc(response = Y_swat, predictor = score, quiet = TRUE)
auc_swat <- as.numeric(auc(roc_swat))

coords_s <- coords(roc_swat, x = "all", ret = c("specificity", "sensitivity"), transpose = FALSE)
df_s <- data.frame(fpr = 1 - coords_s$specificity, tpr = coords_s$sensitivity)
interp_tpr <- approx(x = df_s$fpr, y = df_s$tpr, xout = fpr_grid, method = "linear", ties = mean)$y

plot_data_swat <- data.frame(fpr = fpr_grid, tpr = interp_tpr)
plot_int <- data.frame(fpr = plot_data$fpr, tpr = plot_data$mean_tpr)

col_int <- "#D53E4F"  
col_swat <- "#3288BD"

ggplot() +
  geom_ribbon(
    data = plot_data,
    aes(x = fpr, ymin = ci_lower, ymax = ci_upper),
    fill = col_int,
    alpha = 0.4
  ) +
  geom_line(data = plot_data, aes(x = fpr, y = mean_tpr, color = sprintf("Internal (AUC = %.3f)", mean_auc)), size = 1.5, lineend = "round") +
  geom_line(data = plot_data_swat, aes(x = fpr, y = tpr, color = sprintf("SWAT (AUC = %.3f)", auc_swat)), size = 1.5, linetype = "solid",
            lineend = "round") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray70", size = 1) +
  scale_x_continuous("False Positive Rate", labels = percent_format(accuracy = 1), breaks = seq(0, 1, 0.25), limits = c(0, 1)) +
  scale_y_continuous("True Positive Rate", labels = percent_format(accuracy = 1), breaks = seq(0, 1, 0.25), limits = c(0, 1)) +
  scale_color_manual(name = NULL,
                     values = setNames(c(col_int, col_swat), c(sprintf("Internal (AUC = %.3f)", mean_auc),
                                                               sprintf("SWAT (AUC = %.3f)", auc_swat)))) +
  labs(title = "ROC Curves: Internal vs. SWAT Validation", subtitle =
         sprintf("Mean internal AUC over %d folds  |  Validation AUC on held‑out SWAT = %.3f",  n_runs, auc_swat),
       caption  = paste0("Generated on ", format(Sys.Date(), "%B %d, %Y"))) +
  coord_fixed(ratio = 1) +
  theme_minimal(base_size = 14, base_family = "Helvetica") +
  theme(
    plot.title = element_text(face = "bold", size = 20, margin = margin(b = 5)),
    plot.subtitle = element_text(size = 14, margin = margin(b = 10)),
    plot.caption = element_text(size = 9, hjust = 0.5, color = "gray50"),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "gray20"),
    legend.position = c(0.65, 0.25),
    legend.background = element_rect(fill = "transparent"),
    legend.key = element_rect(fill = "transparent"),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank())

# ------------------------------------------------------------------------------------------------------------------------ #

#### MICROMETS SUPER-PATHWAY DIFFERENCES ####

data <- pamper_microbial[,-c(146:152)] %>%
  filter(!is.na(RESPONDER)) %>%
  mutate(RESPONDER = ifelse(GROUP == "HC", "HC", RESPONDER))
# clin <- data[,c(144:145)]
# data <- data[,-c(144:145)] %>%
#     t() %>%
#     as.data.frame() %>%
#     rownames_to_column() %>%
#     left_join(origins, by = c("rowname" = "BIOCHEMICAL")) %>%
#     filter(`SUPER PATHWAY` == "Xenobiotics") %>%
#     dplyr::select(-c(502:508)) %>%
#     column_to_rownames("rowname") %>%
#     t() %>%
#     as.data.frame() %>%
#     cbind(clin)

data$sample <- row.names(data)

long_df <- data %>%
  pivot_longer(cols = -c(sample, GROUP, RESPONDER), names_to = "Metabolite", values_to = "Zscore")

metabolites <- unique(long_df$Metabolite)
metabolite_to_module <- data.frame(Metabolite = metabolites, Module = "Xenobiotics")
long_df <- long_df %>%
  left_join(metabolite_to_module, by = "Metabolite")

module_scores <- long_df %>%
  group_by(sample, GROUP, RESPONDER) %>%
  summarize(Zscore = mean(Zscore, na.rm = TRUE), .groups = "drop") %>%
  mutate(Module = "Fortnite")

module_scores <- module_scores %>%
  mutate(Time = case_when(
    GROUP == "HC" ~ "HC",
    GROUP == "T0" ~ "0h",
    GROUP == "T24" ~ "24h",
    GROUP == "T72" ~ "72h"
  ))

res <- aov(Zscore ~ RESPONDER * Time, data = module_scores)
em_res <- emmeans(res, ~ RESPONDER | Time)
contrast(em_res, method = "pairwise", by = "Time") %>%
  summary(infer = TRUE)

# ------------------------------------------------------------------------------------------------------------------------ #

#### VOLCANO PLOTS ####

X <- pamper_microbial %>%
  filter(GROUP == "HC") %>%
  dplyr::select(1:143)

Y <- pamper_microbial %>%
  filter(GROUP == "T0") %>%
  dplyr::select(1:143)

volcano <- data.frame(
  feature = colnames(X),
  pvalue  = NA_real_,
  diff = NA_real_,
  stringsAsFactors = FALSE
)

for (i in seq_along(colnames(X))) {
  xi <- X[[i]]
  yi <- Y[[i]]
  if (sd(xi) == 0 || sd(yi) == 0) {
    p_val <- 1
  } else {
    p_val <- t.test(xi, yi)$p.value
  }
  volcano$pvalue[i] <- p_val
  volcano$diff[i]   <- mean(yi) - mean(xi)
}

volcano <- volcano %>%
  mutate(
    pvalue = p.adjust(pvalue, method = "fdr"),
    logP = -log10(pvalue),
    p_cutoff  = 0.05,
    fc_cutoff = 1,
    category = case_when(
      pvalue < p_cutoff & diff >=  fc_cutoff ~ "Up (sig)",
      pvalue < p_cutoff & diff <= -fc_cutoff ~ "Down (sig)",
      TRUE ~ "Not Sig"
    )
  )

ggplot(volcano, aes(x = diff, y = logP)) +
  geom_point(
    aes(color = category),
    size = 2.5,
    alpha = 0.8,
    show.legend = FALSE
  ) +
  geom_vline(
    xintercept = c(-1, 1),
    linetype = "dashed",
    color = "gray50",
    size = 0.5
  ) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    color = "gray50",
    size = 0.5
  ) +
  scale_color_manual(values = c(
    "Up (sig)" = "#D73027",
    "Down (sig)" = "#4575B4",
    "Not Sig"    = "grey70"
  )) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_line(color = "grey90", size = 0.3),
    panel.grid.minor = element_blank(),
    panel.border     = element_rect(
      color = "black",
      fill = NA,
      size = 0.6
    ),
    axis.title       = element_text(face = "bold", size = 15),
    axis.text        = element_text(size = 13, color = "black")
  ) +
  labs(x     = "Mean Difference (T72 Resolving – Non-resolving)",
       y     = expression(-log[10](italic(p))),
       title = "Volcano Plot: T72 Resolving vs. Non-resolving") +
  coord_cartesian(xlim = c(min(volcano$diff) * 1.05, max(volcano$diff) * 1.05),
                  ylim = c(0, max(volcano$logP) * 1.1))

# ------------------------------------------------------------------------------------------------------------------------ #

#### MICROMETS PLS-DA OF OUTCOME ####

set.seed(123)
pamper <- pamper_microbial[,-c(146, 149:152)] %>%
  filter(GROUP == "T24" & !is.na(RESPONDER)) %>%
  dplyr::select(-GROUP)
X <- pamper[,-144]
Y <- pamper[,144]

swat <- swat_microbial[,-148] %>%
  filter(TIME == 24 & !is.na(RESPONDER) & RESPONDER != "Early-Nonsurvivors") %>%
  dplyr::select(-144)
swat_groups <- as.factor(swat$RESPONDER)
swat <- swat[,-144]

plsda_full <- mixOmics::plsda(X, Y, ncomp = 1)
perf_res <- perf(plsda_full, validation = "Mfold", folds = 5, nrepeat = 20, progressBar = FALSE, auc = TRUE)
mean_auc <- sapply(perf_res$auc, mean)
opt_ncomp <- which.max(mean_auc)

final_plsda <- mixOmics::plsda(X, Y, ncomp = opt_ncomp)
train_cols <- colnames(final_plsda$X)
swat_aligned <- swat[, train_cols, drop = FALSE]
as.data.frame(auroc(final_plsda, swat_aligned, swat_groups)$Comp1)$AUC

# ------------------------------------------------------------------------------------------------------------------------ #

#### SPARSE MICROMET LOGISTIC REGRESSION ####

set.seed(123)
clin <- dplyr::select(pamper_microbial, c(144:152))
data <- pamper_microbial[,-c(144:152)] %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column() %>%
  filter(rowname %in% c("(N(1) + N(8))-acetylspermidine")) %>%
  column_to_rownames() %>%
  t() %>%
  as.data.frame() %>%
  cbind(clin) %>%
  filter(GROUP == "T0") %>%
  transmute(across(1), RESPONDER = factor(ifelse(RESPONDER == "Non-resolving", "Non_resolving", "Resolving")))

# Split into train/test
idx   <- createDataPartition(data$RESPONDER, p = 0.7, list = FALSE)
train <- data[idx, ]
test  <- data[-idx, ]

# Define CV with savePredictions to get per‐fold probs
train_control <- trainControl(
  method           = "repeatedcv",
  number           = 5,
  repeats          = 20,
  classProbs       = TRUE,
  summaryFunction  = twoClassSummary,
  savePredictions  = "all"
)

cv_model <- train(
  RESPONDER ~ .,
  data    = train,
  method  = "glm",
  family  = binomial,
  metric  = "ROC",
  trControl = train_control
)

# Extract per‐fold predictions
preds <- cv_model$pred %>%
  # make sure we know which ROC to compute
  mutate(Resample = as.character(Resample)) %>%
  group_by(Resample)

# common FPR grid
fpr_grid <- seq(0, 1, length.out = 101)

# for each Resample, compute ROC perf and interpolate TPR
roc_list <- preds %>%
  group_split(Resample) %>%
  map_df(function(df) {
    pr <- prediction(df$Not_ENS, df$obs)
    perf <- performance(pr, "tpr", "fpr")
    tpr_i <- approx(perf@x.values[[1]], perf@y.values[[1]], xout = fpr_grid)$y
    data.frame(Resample = df$Resample[1], 
               fpr = fpr_grid, 
               tpr = tpr_i)
  })

# summarize: mean and 95% CI at each fpr
plot_data <- roc_list %>%
  group_by(fpr) %>%
  summarise(
    mean_tpr = mean(tpr),
    ci_lower = quantile(tpr, 0.025),
    ci_upper = quantile(tpr, 0.975)
  )

# mean AUC and CI from the cv_model resamples
mean_auc <- mean(cv_model$resample$ROC)
ci_auc   <- t.test(cv_model$resample$ROC)$conf.int

# now the SWAT/test ROC
test_pr <- prediction(predict(cv_model, test, type = "prob")[, "Not_ENS"],
                      test$RESPONDER)
test_perf <- performance(test_pr, "tpr", "fpr")
plot_data_swat <- data.frame(
  fpr = test_perf@x.values[[1]],
  tpr = test_perf@y.values[[1]]
)
auc_swat <- performance(test_pr, "auc")@y.values[[1]]

# plotting
col_int <- "#66C2A5"
col_swat <- "#FC8D62"
n_runs <- length(unique(roc_list$Resample))

ggplot() +
  # ribbon for CI
  geom_ribbon(
    data = plot_data,
    aes(x = fpr, ymin = ci_lower, ymax = ci_upper),
    fill = col_int, alpha = 0.4
  ) +
  # mean internal ROC
  geom_line(
    data = plot_data,
    aes(x = fpr, y = mean_tpr,
        color = sprintf("Internal (AUC = %.3f)", mean_auc)),
    size = 1.5, lineend = "round"
  ) +
  # SWAT/test ROC
  geom_line(
    data = plot_data_swat,
    aes(x = fpr, y = tpr,
        color = sprintf("SWAT (AUC = %.3f)", auc_swat)),
    size = 1.5, lineend = "round"
  ) +
  # random‐guess line
  geom_abline(slope = 1, intercept = 0,
              linetype = "dashed", color = "gray70", size = 1) +
  # axes
  scale_x_continuous("False Positive Rate",
                     labels = percent_format(1),
                     breaks = seq(0, 1, 0.25),
                     limits = c(0, 1)) +
  scale_y_continuous("True Positive Rate",
                     labels = percent_format(1),
                     breaks = seq(0, 1, 0.25),
                     limits = c(0, 1)) +
  # manual legend colors
  scale_color_manual(
    name = NULL,
    values = setNames(
      c(col_int, col_swat),
      c(sprintf("Internal (AUC = %.3f)", mean_auc),
        sprintf("SWAT (AUC = %.3f)", auc_swat))
    )
  ) +
  labs(
    title    = "ROC Curves: Internal vs. SWAT Validation",
    subtitle = sprintf("Mean internal AUC over %d folds  |  Validation AUC on held-out SWAT = %.3f",
                       n_runs, auc_swat),
    caption  = sprintf("Mean internal AUC = %.3f  (95%% CI: %.3f–%.3f)\nGenerated on %s",
                       mean_auc, ci_auc[1], ci_auc[2],
                       format(Sys.Date(), "%B %d, %Y"))
  ) +
  coord_fixed(ratio = 1) +
  theme_minimal(base_size = 14, base_family = "Helvetica") +
  theme(
    plot.title    = element_text(face = "bold", size = 20, margin = margin(b = 5)),
    plot.subtitle = element_text(size = 14, margin = margin(b = 10)),
    plot.caption  = element_text(size = 9, hjust = 0.5, color = "gray50"),
    axis.title    = element_text(face = "bold"),
    axis.text     = element_text(color = "gray20"),
    legend.position = "right",
    legend.background = element_rect(fill = "transparent"),
    legend.key       = element_rect(fill = "transparent"),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  )

#### UNDERNEATH IS THE CODE FOR THE PLOTTING ####

set.seed(123)
metabs <- c("(N(1) + N(8))-acetylspermidine", "kynurenate", "3-(4-hydroxyphenyl)lactate (HPLA)")

clin <- pamper_microbial %>% dplyr::select(144:152)
internal_full <- pamper_microbial %>%
  dplyr::select(-144:-152) %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column(var = "metab") %>%
  dplyr::filter(metab %in% metabs) %>%
  column_to_rownames("metab") %>%
  t() %>%
  as.data.frame() %>%
  bind_cols(clin) %>%
  filter(GROUP == "T24" & !is.na(RESPONDER)) %>%
  mutate(RESPONDER = factor(RESPONDER, levels = c("Resolving","Non-resolving"), labels = c("Resolving","Non_resolving"))) %>%
  dplyr::select(all_of(metabs), RESPONDER, AGE, GENDER)

swat_df <- swat_microbial %>%
  filter(TIME == 24, !is.na(RESPONDER), RESPONDER != "Early-Nonsurvivors") %>%
  mutate(RESPONDER = factor(RESPONDER, levels = c("Resolving","Non-resolving"), labels = c("Resolving","Non_resolving")))

tc <- trainControl(method = "repeatedcv", number = 5, repeats = 20, classProbs = TRUE, summaryFunction = twoClassSummary)
roc_list <- lapply(metabs, function(m) {  
  int_dat <- internal_full %>% dplyr::select(all_of(m), RESPONDER, AGE, GENDER)
  mod <- train(RESPONDER ~ ., data = int_dat, method  = "glm", family  = binomial, trControl = tc, metric  = "ROC")
  
  mean_auc <- mean(mod$resample$ROC)
  swat_prob <- predict(mod, swat_df %>% dplyr::select(all_of(m), AGE, GENDER), type = "prob")[, "Resolving"]
  
  pred_obj <- prediction(swat_prob, swat_df$RESPONDER)
  perf <- performance(pred_obj, "tpr", "fpr")
  auc_swat <- performance(pred_obj, "auc")@y.values[[1]]
  
  metab_label <- sprintf("%s (AUC = %.3f)", m, auc_swat)
  
  data.frame(metab = m, label = metab_label, fpr = perf@x.values[[1]], tpr = perf@y.values[[1]], stringsAsFactors = FALSE)
})

plot_df <- bind_rows(roc_list)
lancet_cols <- ggpubr::get_palette("lancet", length(unique(plot_df$label)))

ggplot(plot_df, aes(x = fpr, y = tpr, color = label)) +
  geom_line(size = 1.2) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray60", size = 1) +
  scale_color_manual(values = lancet_cols, name = "Metabolite (SWAT AUC)") +
  scale_x_continuous("False Positive Rate", breaks = seq(0,1,0.25), limits = c(0,1.02), expand = c(0,0)) +
  scale_y_continuous("True Positive Rate", breaks = seq(0,1,0.25),limits = c(0,1.02), expand = c(0,0)) +
  coord_fixed(ratio = 1) +
  labs(title = "SWAT Validation ROC Curves for 3 Metabolites") +
  theme_minimal(base_size = 14)

# ------------------------------------------------------------------------------------------------------------------------ #

#### PLOTS OF MICROMETS DIFFERENCES ####

data <- pamper_microbial[,-c(146:152)] %>%
  filter(TBI == "Yes" & !is.na(RESPONDER)) %>%
  mutate(RESPONDER = ifelse(GROUP == "HC", "HC", RESPONDER))
clin <- data[,c(144:145)]
data <- data[,-c(144:145)] %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column() %>%
  left_join(origins, by = c("rowname" = "BIOCHEMICAL")) %>%
  filter(rowname %in% "glutarate (C5-DC)") %>%
  dplyr::select(-c(`SUB PATHWAY`, `SUPER PATHWAY`, References, Notes, Origin, HMDB, KEGG)) %>%
  column_to_rownames("rowname") %>%
  t() %>%
  as.data.frame() %>%
  cbind(clin)

data$sample <- row.names(data)

long_df <- data %>%
  pivot_longer(cols = -c(sample, GROUP, RESPONDER), names_to = "Metabolite", values_to = "Zscore")

metabolites <- unique(long_df$Metabolite)
metabolite_to_module <- data.frame(Metabolite = metabolites, Module = "Amino Acid")
long_df <- long_df %>%
  left_join(metabolite_to_module, by = "Metabolite")

module_scores <- long_df %>%
  group_by(sample, GROUP, RESPONDER) %>%
  summarize(Zscore = mean(Zscore, na.rm = TRUE), .groups = "drop") %>%
  mutate(Module = "Amino Acid")

module_scores <- module_scores %>%
  mutate(Time = case_when(
    GROUP == "HC" ~ "HC",
    GROUP == "T0" ~ "0h",
    GROUP == "T24" ~ "24h",
    GROUP == "T72" ~ "72h"
  ))

colors <- c("HC" = "red", "Resolving" = "green", "Non-resolving" = "cyan", "Early-Nonsurvivors" = "purple")
p <- ggline(module_scores, x = "Time", y = "Zscore", add = c("mean_sd"), size = 1, point.size = 2, color = "RESPONDER",
            palette = "lancet") +
  labs(title = "Amino Acid", x = NULL, y = "Mean Z-score") +
  theme_classic(base_size = 24) +
  theme(aspect.ratio = 1, legend.position = "bottom")

print(p)
# stat_summary()

# ------------------------------------------------------------------------------------------------------------------------ #

#### METABOLIC RISK SCORES ####

microbial <- pamper_microbial %>%
  mutate(RESPONDER = case_when(
    RESPONDER == "Resolving" ~ "Resolvers",
    RESPONDER == "Non-resolving" ~ "NonResolvers"
  ))
microbial <- microbial %>%
  mutate(RESPONDER = ifelse(GROUP == "HC", "HC", RESPONDER))

calibration <- microbial %>%
  filter((GROUP == "T24" & !is.na(RESPONDER)))
c.groups <- calibration$RESPONDER 
calibration <- calibration[,-c(144:152)]
#cc.hc <- c.groups == "T24"

m.cp <- mixOmics::splsda(calibration, c.groups)
# plotIndiv(m.cp, style = "ggplot2", ind.names = F, ellipse = T, legend = T, title = "24 hr Cohort sPLS-DA")
loadings <- plotLoadings(m.cp, 
                         contrib = 'max', 
                         method = 'mean', 
                         title = " ")
# title(main = "0 hrs new Metabolite Contribution to sPLS-DA Component 1 Effect", cex.main = 1.3)
# auroc(m.cp)
importance <- vip(m.cp)
actual <- data.frame(loadings$X)
actual$metabolites<- rownames(actual)
calibration$sample<- rownames(calibration)

Resolvers_splsda <- microbial %>%
  filter(GROUP == "T24", RESPONDER == "Resolvers") %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column(var = "Metabolite")

NonRes_splsda <- microbial %>%
  filter(GROUP == "T24", RESPONDER == "NonResolvers") %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column(var = "Metabolite")

MRS_Resolvers <- actual %>%
  rownames_to_column(var = "Metabolite") %>%
  left_join(Resolvers_splsda, by = "Metabolite")

MRS_NonResolvers <- actual %>%
  rownames_to_column(var = "Metabolite") %>%
  left_join(NonRes_splsda, by = "Metabolite")

nonresolvers_MRS <- MRS_NonResolvers[,-c(3:6,8:10)] %>%
  filter(GroupContrib == "NonResolvers") %>%
  mutate(across(-c(Metabolite, NonResolvers, GroupContrib), 
                ~ as.numeric(.) * as.numeric(NonResolvers), 
                .names = "weighted_{.col}")) %>%
  summarise(across(starts_with("weighted_"), sum, .names = "{col}_Total"))

nonresolvers_MRS$mean_MRS <- rowMeans(nonresolvers_MRS, na.rm = TRUE)

numeric_cols <- as.matrix(nonresolvers_MRS[sapply(nonresolvers_MRS, is.numeric)])
nonresolvers_MRS$median_MRS <- rowMedians(numeric_cols, na.rm = TRUE)

resolvers_MRS <- MRS_Resolvers[,-c(2,4:6,8:10)] %>%
  filter(GroupContrib == "Resolvers") %>%
  mutate(across(-c(Metabolite, Resolvers, GroupContrib), 
                ~ as.numeric(.) * as.numeric(Resolvers), 
                .names = "weighted_{.col}")) %>%
  summarise(across(starts_with("weighted_"), sum, .names = "{col}_Total"))

resolvers_MRS$mean_MRS <- rowMeans(resolvers_MRS, na.rm = TRUE)
numeric_cols <- as.matrix(resolvers_MRS[sapply(resolvers_MRS, is.numeric)])
resolvers_MRS$median_MRS <- rowMedians(numeric_cols, na.rm = TRUE)

TOP3 <- MRS_NonResolvers[,-c(3:6,8:10)] %>%
  filter(Metabolite %in% c("kynurenate", "(N(1) + N(8))-acetylspermidine","3-(4-hydroxyphenyl)lactate (HPLA)")) %>%
  filter(GroupContrib == "NonResolvers") %>%
  mutate(across(-c(Metabolite, NonResolvers, GroupContrib), 
                ~ as.numeric(.) * as.numeric(NonResolvers), 
                .names = "weighted_{.col}")) %>%
  summarise(across(starts_with("weighted_"), sum, .names = "{col}_Total"))
TOP3$mean_MRS <- rowMeans(TOP3, na.rm = TRUE)


# MRS PLOT AND DETERMINE ORs

ALL_R_splsda <- microbial %>%
  filter(GROUP == "T24", RESPONDER == "Resolvers")%>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column(var = "Metabolite")

MRS_R_ALL <- actual %>%
  rownames_to_column(var = "Metabolite") %>%
  left_join(ALL_R_splsda, by = "Metabolite")

ALL_R_MRS <- MRS_R_ALL[,-c(3:6,8:10)] %>%
  filter(GroupContrib == "NonResolvers") %>%
  mutate(across(-c(Metabolite, NonResolvers, GroupContrib), 
                ~ as.numeric(.) * as.numeric(NonResolvers), 
                .names = "weighted_{.col}")) %>%
  summarise(across(starts_with("weighted_"), sum, .names = "{col}_Total"))

ALL_N_splsda <- microbial %>%
  filter(GROUP == "T24", RESPONDER == "NonResolvers")%>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column(var = "Metabolite")

MRS_N_ALL <- actual %>%
  rownames_to_column(var = "Metabolite") %>%
  left_join(ALL_N_splsda, by = "Metabolite")

ALL_N_MRS <- MRS_N_ALL[,-c(3:6,8:10)] %>%
  filter(GroupContrib == "NonResolvers") %>%
  mutate(across(-c(Metabolite, NonResolvers, GroupContrib), 
                ~ as.numeric(.) * as.numeric(NonResolvers), 
                .names = "weighted_{.col}")) %>%
  summarise(across(starts_with("weighted_"), sum, .names = "{col}_Total"))

NR_MRS <- t(ALL_N_MRS) %>%
  as.data.frame() %>%
  mutate(Outcome = 1) 

R_MRS <- t(ALL_R_MRS) %>%
  as.data.frame() %>%
  mutate(Outcome = 0) 

combined_MRS <- bind_rows(NR_MRS, R_MRS)
combined_MRS <- bind_rows(
  NR_MRS %>% mutate(Cluster = "NonResolvers"),
  R_MRS %>% mutate(Cluster = "Resolvers")
)

model <- glm(Outcome ~ V1, data = combined_MRS, family = "binomial")
summary(model)

ORs <- exp(coef(model))
print(ORs)
exp(confint(model))

pal <- c(NonResolvers = "#FF6F61", Resolvers = "#6CA0DC")  # Coral and soft blue

ggplot(combined_MRS, aes(x = Cluster, y = V1, fill = Cluster)) +
  geom_boxplot(
    outlier.shape = NA,
    width         = 0.6,
    alpha         = 0.8,
    color         = "gray30"
  ) +
  geom_jitter(
    aes(color = Cluster),
    width        = 0.15,
    size         = 2,
    alpha        = 0.6,
    show.legend  = FALSE
  ) +
  scale_fill_manual(values = pal) +
  scale_color_manual(values = pal) +
  labs(
    title    = "Metabolic Risk Score by Outcome Group",
    x        = NULL,
    y        = "Metabolic Risk Score"
  ) +
  theme_minimal(base_size = 15) +
  theme(
    plot.title        = element_text(face = "bold", size = 18),
    axis.title.y      = element_text(face = "bold", size = 14),
    axis.text         = element_text(size = 12, color = "gray20"),
    axis.text.x       = element_text(face = "bold", size = 13),
    panel.grid.major  = element_line(color = "gray90"),
    panel.grid.minor  = element_blank(),
    legend.position   = "none",
    plot.background   = element_rect(fill = "white", color = NA)
  )
# ------------------------------------------------------------------------------------------------------------------------ #

#### TBI MICROMETS PREDICTIONS ####

set.seed(123)
data <- pamper_microbial %>%
  filter(GROUP == "T0" & TBI == "Yes") %>%
  transmute(across(1:143), RESPONDER = ifelse(RESPONDER == "Early-Nonsurvivors", "ENS", "Not_ENS"))
train_idx <- createDataPartition(data$RESPONDER, p = 0.7, list = FALSE)
X_train <- data[train_idx ,-144]
Y_train <- factor(data[train_idx, 144])
X_test <- data[-train_idx, -144]
Y_test <- factor(data[-train_idx, 144])

outer_folds <- createFolds(Y_train, k = 5, list = TRUE)
n_runs      <- length(outer_folds)
fpr_grid    <- seq(0, 1, length.out = 100)
results     <- numeric(n_runs)
tpr_matrix  <- matrix(NA, nrow = n_runs, ncol = length(fpr_grid))

for (i in seq_along(outer_folds)) {
  test_idx  <- outer_folds[[i]]
  X_tr      <- X_train[-test_idx,]
  Y_tr      <- Y_train[-test_idx]
  X_te      <- X_train[test_idx,]
  Y_te      <- Y_train[test_idx]
  
  tune_res <- tune.splsda(X_tr, Y_tr, ncomp = 5, validation = "Mfold", folds = 3, measure = "AUC",
                          test.keepX = seq(1, 100, 1), nrepeat = 20, progressBar = FALSE)
  ncomp <- tune_res$choice.ncomp$ncomp
  keepX <- tune_res$choice.keepX[[ncomp]]
  
  model <- mixOmics::splsda(X_tr, Y_tr, ncomp = ncomp, keepX = keepX)
  score <- predict(model, X_te)$predict[, 2, ncomp]
  roc_i <- roc(response = Y_te, predictor = score, quiet = TRUE)
  results[i] <- as.numeric(auc(roc_i))
  coords_i <- coords(roc_i, x = fpr_grid, input = "fpr", ret = "tpr", transpose = FALSE)
  tpr_matrix[i, ] <- as.numeric(unlist(coords_i))
}

mean_auc = mean(results)
paste0("Mean internal AUC: ", mean(results))
paste0("SD: ", sd(results))
boot_aucs <- replicate(10000, mean(sample(results, replace = TRUE)))
paste0("95% CI: ", quantile(boot_aucs, c(0.025, 0.975)))

plot_data <- data.frame(
  fpr      = fpr_grid,
  mean_tpr = colMeans(tpr_matrix),
  ci_lower = apply(tpr_matrix, 2, quantile, probs = 0.025),
  ci_upper = apply(tpr_matrix, 2, quantile, probs = 0.975)
)

tune_res <- tune.splsda(X_train, Y_train, ncomp = 5, validation = "Mfold", folds = 5, measure = "AUC", test.keepX = seq(1, 100, 1),
                        nrepeat = 20, progressBar = FALSE)
ncomp <- tune_res$choice.ncomp$ncomp
keepX <- tune_res$choice.keepX[[ncomp]]
model <- mixOmics::splsda(X_train, Y_train, ncomp = ncomp, keepX = keepX)
loadings <- model$loadings$X %>%
  as.data.frame() %>%
  arrange(abs(comp1))

train_cols <- colnames(model$X)
score <- predict(model, X_test)$predict[, 2, ncomp]
auc_swat <- as.numeric(roc(response = Y_test, predictor = score, quiet = TRUE)$auc)
paste0("Validation AUC: ", auc_swat)

roc_swat <- roc(response = Y_test, predictor = score, quiet = TRUE)
auc_swat <- as.numeric(auc(roc_swat))

coords_s <- coords(roc_swat, x = "all", ret = c("specificity", "sensitivity"), transpose = FALSE)
df_s <- data.frame(fpr = 1 - coords_s$specificity, tpr = coords_s$sensitivity)
interp_tpr <- approx(x = df_s$fpr, y = df_s$tpr, xout = fpr_grid, method = "linear", ties = mean)$y

plot_data_swat <- data.frame(fpr = fpr_grid, tpr = interp_tpr)
plot_int <- data.frame(fpr = plot_data$fpr, tpr = plot_data$mean_tpr)

col_int <- "#66C2A5"  
col_swat <- "#FC8D62"

ggplot() +
  geom_ribbon(
    data = plot_data,
    aes(x = fpr, ymin = ci_lower, ymax = ci_upper),
    fill = col_int,
    alpha = 0.4
  ) +
  geom_line(data = plot_data, aes(x = fpr, y = mean_tpr, color = sprintf("Internal (AUC = %.3f)", mean_auc)), size = 1.5, lineend = "round") +
  geom_line(data = plot_data_swat, aes(x = fpr, y = tpr, color = sprintf("SWAT (AUC = %.3f)", auc_swat)), size = 1.5, linetype = "solid",
            lineend = "round") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray70", size = 1) +
  scale_x_continuous("False Positive Rate", labels = percent_format(accuracy = 1), breaks = seq(0, 1, 0.25), limits = c(0, 1)) +
  scale_y_continuous("True Positive Rate", labels = percent_format(accuracy = 1), breaks = seq(0, 1, 0.25), limits = c(0, 1)) +
  scale_color_manual(name = NULL,
                     values = setNames(c(col_int, col_swat), c(sprintf("Internal (AUC = %.3f)", mean_auc),
                                                               sprintf("SWAT (AUC = %.3f)", auc_swat)))) +
  labs(title = "ROC Curves: Internal vs. SWAT Validation", subtitle =
         sprintf("Mean internal AUC over %d folds  |  Validation AUC on held‑out SWAT = %.3f",  n_runs, auc_swat),
       caption  = paste0("Generated on ", format(Sys.Date(), "%B %d, %Y"))) +
  coord_fixed(ratio = 1) +
  theme_minimal(base_size = 14, base_family = "Helvetica") +
  theme(
    plot.title = element_text(face = "bold", size = 20, margin = margin(b = 5)),
    plot.subtitle = element_text(size = 14, margin = margin(b = 10)),
    plot.caption = element_text(size = 9, hjust = 0.5, color = "gray50"),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "gray20"),
    legend.position = NULL,
    legend.background = element_rect(fill = "transparent"),
    legend.key = element_rect(fill = "transparent"),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank())

# ------------------------------------------------------------------------------------------------------------------------ #

#### HEATMAP MICROMETS ####

heatmap <- pamper_microbial %>%
  mutate(GROUP = case_when(
    GROUP == "HC" ~ "HC",
    GROUP == "T0" & RESPONDER == "Early-Nonsurvivors" ~ "Early Nonsurvivors 0h",
    GROUP == "T0" & RESPONDER == "Non-resolving" ~ "Non-resolving 0h",
    GROUP == "T0" & RESPONDER == "Resolving" ~ "Resolving 0h",
    GROUP == "T24" & RESPONDER == "Non-resolving" ~ "Non-resolving 24h",
    GROUP == "T24" & RESPONDER == "Resolving" ~ "Resolving 24h",
    GROUP == "T72" & RESPONDER == "Non-resolving" ~ "Non-resolving 72h",
    GROUP == "T72" & RESPONDER == "Resolving" ~ "Resolving 72h"
  )) %>%
  filter(TBI == "Yes" | GROUP == "HC") %>%
  dplyr::select(-c(145:152)) %>%
  group_by(GROUP) %>%
  summarise_all(list(mean)) %>%
  column_to_rownames("GROUP") %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column() %>%
  left_join(origins, by = c("rowname" = "BIOCHEMICAL")) %>%
  dplyr::select(-c(`SUB PATHWAY`, Notes, References, Origin, HMDB, KEGG)) %>%
  arrange(`SUPER PATHWAY`) %>%
  column_to_rownames("rowname")

# Specify desired order for the columns
desired_order <- c("HC", "Resolving 0h", "Non-resolving 0h", "Early Nonsurvivors 0h", 
                   "Resolving 24h", "Non-resolving 24h", "Resolving 72h", "Non-resolving 72h")

# Reorder the heatmap matrix columns using the desired order
heatmap_means <- as.matrix(heatmap[, desired_order, drop = FALSE])

annot1 <- rowAnnotation(`Pathway` = heatmap$`SUPER PATHWAY`, 
                        show_legend = TRUE, 
                        annotation_name_rot = 45,
                        col = list(`Pathway` = c("Amino Acid" = "red", 
                                                 "Peptide" = "yellow",
                                                 "Cofactors and Vitamins" = "gold",
                                                 "Carbohydrate" = "orange",
                                                 "Energy" = "green",
                                                 "Lipid" = "lightblue",
                                                 "Nucleotide" = "darkblue",
                                                 "Partially Characterized Molecules" = "magenta",
                                                 "Peptide" = "pink",
                                                 "Xenobiotics" = "purple")))

col_fun <- colorRamp2(c(-1, 0, 1), c("blue", "white", "firebrick2"))

Heatmap(heatmap_means,     
        name = "Mean Z-score",
        col = col_fun, 
        column_title = " ",
        width = unit(10, "cm"), 
        height = unit(10, "cm"),
        cluster_rows = FALSE, 
        cluster_columns = FALSE, 
        show_row_names = FALSE,
        left_annotation = annot1,
        # Use factor() to enforce the order of column splits
        column_split = factor(colnames(heatmap_means), levels = desired_order),
        row_split = heatmap$`SUPER PATHWAY`,
        row_title_rot = 0, 
        column_names_rot = 45,
        column_names_gp = grid::gpar(fontsize = 8), 
        row_title_gp = grid::gpar(fontsize = 8),
        row_gap = unit(1, "mm"))

# ------------------------------------------------------------------------------------------------------------------------ #

#### TBI OUTCOME MICROMETS DIFFERENCES OVER TIME ####

data <- pamper_microbial %>%
  filter(!is.na(TBI), GROUP != "Early-Nonsurvivors", GROUP != "HC") %>%
  transmute(across(1:143), GROUP, TBI = ifelse(TBI == "Yes", "TBI", "NBI")) %>%
  group_by(GROUP, TBI) %>%
  summarise_all(list(mean)) %>%
  melt()

lancet_cols <- get_palette("lancet", 2)
ggplot(data, aes(x = GROUP, y = value, fill = TBI)) +
  geom_boxplot(width = 0.3, outlier.shape  = NA, position = position_dodge(width = 0.9), colour = "black", size = 0.4) +
  geom_jitter(aes(color = TBI), size = 1.8, alpha = 0.5, position = position_jitterdodge(
    dodge.width  = 0.9, jitter.width = 0.2, jitter.height= 0)) +
  scale_fill_manual(values = lancet_cols) +
  scale_color_manual(values = lancet_cols) +
  labs(x = NULL, y = "Abundance", title = "Comparison of Abundance by TBI Status Across Timepoints") +
  theme_minimal()

# ------------------------------------------------------------------------------------------------------------------------ #

#### PCA ####

data <- pamper_microbial %>%
  filter(!is.na(RESPONDER) | GROUP == "HC") %>%
  transmute(across(1:143), RESPONDER = case_when(
    GROUP == "HC" ~ "HC",
    RESPONDER == "Resolving" & GROUP == "T0" ~ "Resolving 0h",
    RESPONDER == "Non-resolving" & GROUP == "T0" ~ "Nonresolving 0h",
    RESPONDER == "Early-Nonsurvivors" & GROUP == "T0" ~ "Early-Nonsurvivors 0h",
    RESPONDER == "Resolving" & GROUP == "T24" ~ "Resolving 24h",
    RESPONDER == "Non-resolving" & GROUP == "T24" ~ "Nonresolving 24h",
    RESPONDER == "Resolving" & GROUP == "T72" ~ "Resolving 72h",
    RESPONDER == "Non-resolving" & GROUP == "T72" ~ "Nonresolving 72h"
  ))
pca_data <- data[,-144]
pca_res <- prcomp(pca_data, scale. = FALSE)
autoplot(pca_res, data = data, colour = "RESPONDER") +
  theme_minimal()

explained_var <- summary(pca_res)$importance["Cumulative Proportion", ]
num_pcs <- which(explained_var >= 0.80)[1]

# Step 3: Project data onto top PCs
pca_scores <- as.data.frame(pca_res$x[, 1:num_pcs])
pca_scores$RESPONDER <- data$RESPONDER

# Step 4: Run UMAP on the top PCs
set.seed(123)  # for reproducibility
umap_res <- umap(pca_scores[, 1:num_pcs])
umap_df <- as.data.frame(umap_res$layout)
umap_df$RESPONDER <- pca_scores$RESPONDER

# Step 5: Plot
ggplot(umap_df, aes(x = V1, y = V2, color = RESPONDER)) +
  geom_point(size = 2) +
  theme_minimal() +
  labs(x = "UMAP1", y = "UMAP2", title = "UMAP on Top PCs (≥80% variance)")

# ------------------------------------------------------------------------------------------------------------------------ #

#### TEST ####

set.seed(123)
clin <- pamper_microbial[,c(144:152)]
data <- pamper_microbial[,-c(144:152)] %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column() %>%
  filter(rowname %in% "(N(1) + N(8))-acetylspermidine") %>% 
  column_to_rownames() %>%
  t() %>%
  as.data.frame() %>%
  cbind(clin) %>%
  filter(GROUP == "T24" & !is.na(RESPONDER)) %>%
  mutate(RESPONDER = factor(ifelse(RESPONDER == "Non-resolving", "Non_resolving", "Resolving"))) %>%
  transmute(across(1), RESPONDER)

swat <- swat_microbial %>%
  filter(TIME == 24 & !is.na(RESPONDER) & RESPONDER != "Early-Nonsurvivors") %>%
  mutate(RESPONDER = ifelse(RESPONDER == "Non-resolving", 1, 0)) %>%
  dplyr::select(-144)

train_control <- trainControl(method = "repeatedcv", number = 5, repeats = 20,
                              classProbs = TRUE, summaryFunction = twoClassSummary)

cv_model <- train(RESPONDER ~ ., data = data, method = "glm", family = binomial,
                  trControl = train_control, metric = "ROC")
t.test(cv_model$resample[,1])$conf.int
mean(cv_model$resample[,1])

predictions <- predict(cv_model, swat, type = "prob")
pred <- predictions[, "Non_resolving"]

pred_obj <- prediction(pred, swat$RESPONDER)
auc_value <- performance(pred_obj, measure = "auc")@y.values[[1]]
print(paste("AUC on validation set:", auc_value))


# ------------------------------------------------------------------------------------------------------------------------ #

#### FIGURE 2B ####

data <- pamper_microbial %>%
  filter(!is.na(RESPONDER) | GROUP == "HC") %>%
  transmute(across(1:143), RESPONDER = case_when(
    GROUP == "HC" ~ "HC",
    RESPONDER == "Resolving" & GROUP == "T0" ~ "Resolving 0h",
    RESPONDER == "Non-resolving" & GROUP == "T0" ~ "Nonresolving 0h",
    RESPONDER == "Early-Nonsurvivors" & GROUP == "T0" ~ "Early-Nonsurvivors 0h",
    RESPONDER == "Resolving" & GROUP == "T24" ~ "Resolving 24h",
    RESPONDER == "Non-resolving" & GROUP == "T24" ~ "Nonresolving 24h",
    RESPONDER == "Resolving" & GROUP == "T72" ~ "Resolving 72h",
    RESPONDER == "Non-resolving" & GROUP == "T72" ~ "Nonresolving 72h"
  ))
pca_data <- data[,-144]
pca_res <- prcomp(pca_data, scale. = FALSE)
autoplot(pca_res, data = data, colour = "RESPONDER") +
  theme_minimal()

explained_var <- summary(pca_res)$importance["Cumulative Proportion", ]
num_pcs <- which(explained_var >= 0.80)[1]

pca_scores <- as.data.frame(pca_res$x[, 1:num_pcs])
pca_scores$RESPONDER <- data$RESPONDER

set.seed(123)
umap_res <- umap(pca_scores[, 1:num_pcs])
umap_df <- as.data.frame(umap_res$layout)
umap_df$RESPONDER <- pca_scores$RESPONDER

ggplot(umap_df, aes(x = V1, y = V2, color = RESPONDER)) +
  geom_point(size = 2) +
  theme_test() +
  labs(x = "UMAP 1", y = "UMAP 2", title = "UMAP on Top PCs (≥80% variance)")

# ------------------------------------------------------------------------------------------------------------------------ #

#### FIGURE 2C ####

# ------------------------------------------------------------------------------------------------------------------------ #

#### FIGURE 2D ####

data <- pamper_microbial[,-c(146:152)] %>%
  mutate(RESPONDER = ifelse(GROUP == "HC", "HC", RESPONDER))

data$sample <- row.names(data)

long_df <- data %>%
  pivot_longer(cols = -c(sample, GROUP, RESPONDER), names_to = "Metabolite", values_to = "Zscore")

metabolites <- unique(long_df$Metabolite)
metabolite_to_module <- data.frame(Metabolite = metabolites, Module = "All")
long_df <- long_df %>%
  left_join(metabolite_to_module, by = "Metabolite")

module_scores <- long_df %>%
  group_by(sample, GROUP, RESPONDER) %>%
  summarize(Zscore = mean(Zscore, na.rm = TRUE), .groups = "drop") %>%
  mutate(Module = "All")

module_scores <- module_scores %>%
  mutate(Time = case_when(
    GROUP == "HC" ~ "HC",
    GROUP == "T0" ~ "0h",
    GROUP == "T24" ~ "24h",
    GROUP == "T72" ~ "72h"
  ))

res <- aov(Zscore ~ RESPONDER * Time, data = module_scores)
em_res <- emmeans(res, ~ RESPONDER | Time)
contrast(em_res, method = "pairwise", by = "Time") %>%
  summary(infer = TRUE)

ggline(module_scores, x = "Time", y = "Zscore", add = c("mean_sd"), size = 1, point.size = 2, color = "RESPONDER",
       palette = "lancet") +
  labs(title = "All", x = NULL, y = "Mean Z-score") +
  theme_classic(base_size = 24) +
  theme(aspect.ratio = 1, legend.position = "bottom")

# ------------------------------------------------------------------------------------------------------------------------ #

#### FIGURE 2E ####

data <- pamper_microbial %>%
  transmute(GROUP, across(1:143))
data_groups <- factor(data$GROUP)
data <- data[,-1]
model <- mixOmics::plsda(data, data_groups, ncomp = 2)

plot_data <- data.frame(LV1 = model$variates$X[, 1], LV2 = model$variates$X[, 2],
  Group = factor(data_groups))

x_rng  <- range(plot_data$LV1, na.rm = TRUE)
y_rng  <- range(plot_data$LV2, na.rm = TRUE)
span   <- max(diff(x_rng), diff(y_rng))
x_mid  <- mean(x_rng)
y_mid  <- mean(y_rng)

lims <- list(x = c(x_mid - span/2, x_mid + span/2), y = c(y_mid - span/2, y_mid + span/2))

frac   <- 0.05
offset <- span * frac
lims$x[2] <- lims$x[2] + offset
lims$y[2] <- lims$y[2] + offset

ggplot(plot_data, aes(x = LV1, y = LV2, color = Group, fill = Group)) +
  geom_point(size = 3) + 
  stat_ellipse(type = "norm", level = 0.95) +
  labs(x = "Latent Variable 1 (18% explained var.)", y = "Latent Variable 2 (8% explained var.)") +
  theme_test() +
  scale_color_brewer(palette = "Set1") +
  theme(aspect.ratio = 1)
  # coord_fixed( ratio = 1, xlim = lims$x, ylim = lims$y)

# ------------------------------------------------------------------------------------------------------------------------ #

#### FIGURE 2F ####

heatmap <- pamper_microbial %>%
  mutate(GROUP = case_when(
    GROUP == "HC" ~ "HC",
    GROUP == "T0" & RESPONDER == "Early-Nonsurvivors" ~ "Early Nonsurvivors 0h",
    GROUP == "T0" & RESPONDER == "Non-resolving" ~ "Non-resolving 0h",
    GROUP == "T0" & RESPONDER == "Resolving" ~ "Resolving 0h",
    GROUP == "T24" & RESPONDER == "Non-resolving" ~ "Non-resolving 24h",
    GROUP == "T24" & RESPONDER == "Resolving" ~ "Resolving 24h",
    GROUP == "T72" & RESPONDER == "Non-resolving" ~ "Non-resolving 72h",
    GROUP == "T72" & RESPONDER == "Resolving" ~ "Resolving 72h"
  )) %>%
  filter(TBI == "Yes" | GROUP == "HC") %>%
  dplyr::select(-c(145:152)) %>%
  group_by(GROUP) %>%
  summarise_all(list(mean)) %>%
  column_to_rownames("GROUP") %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column() %>%
  left_join(origins, by = c("rowname" = "BIOCHEMICAL")) %>%
  dplyr::select(-c(`SUB PATHWAY`, Notes, References, Origin, HMDB, KEGG)) %>%
  arrange(`SUPER PATHWAY`) %>%
  column_to_rownames("rowname")

# Specify desired order for the columns
desired_order <- c("HC", "Resolving 0h", "Non-resolving 0h", "Early Nonsurvivors 0h", 
                   "Resolving 24h", "Non-resolving 24h", "Resolving 72h", "Non-resolving 72h")

# Reorder the heatmap matrix columns using the desired order
heatmap_means <- as.matrix(heatmap[, desired_order, drop = FALSE])

annot1 <- rowAnnotation(`Pathway` = heatmap$`SUPER PATHWAY`, 
                        show_legend = TRUE, 
                        annotation_name_rot = 45,
                        col = list(`Pathway` = c("Amino Acid" = "red", 
                                                 "Peptide" = "yellow",
                                                 "Cofactors and Vitamins" = "gold",
                                                 "Carbohydrate" = "orange",
                                                 "Energy" = "green",
                                                 "Lipid" = "lightblue",
                                                 "Nucleotide" = "darkblue",
                                                 "Partially Characterized Molecules" = "magenta",
                                                 "Peptide" = "pink",
                                                 "Xenobiotics" = "purple")))

col_fun <- colorRamp2(c(-1, 0, 1), c("blue", "white", "firebrick2"))

Heatmap(heatmap_means,     
        name = "Mean Z-score",
        col = col_fun, 
        column_title = " ",
        width = unit(10, "cm"), 
        height = unit(10, "cm"),
        cluster_rows = FALSE, 
        cluster_columns = FALSE, 
        show_row_names = FALSE,
        left_annotation = annot1,
        column_split = factor(colnames(heatmap_means), levels = desired_order),
        row_split = heatmap$`SUPER PATHWAY`,
        row_title_rot = 0, 
        column_names_rot = 45,
        column_names_gp = grid::gpar(fontsize = 8), 
        row_title_gp = grid::gpar(fontsize = 8),
        row_gap = unit(1, "mm"))

# ------------------------------------------------------------------------------------------------------------------------ #

#### FIGURE 2G ####

data <- pamper_microbial[,-c(146:152)] %>%
  mutate(RESPONDER = ifelse(GROUP == "HC", "HC", RESPONDER))
clin <- data[,c(144:145)]
data <- data[,-c(144:145)] %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column() %>%
  left_join(origins, by = c("rowname" = "BIOCHEMICAL")) %>%
  filter(`SUPER PATHWAY` == "Xenobiotics") %>%
  dplyr::select(-c(`SUB PATHWAY`, `SUPER PATHWAY`, References, Notes, Origin, HMDB, KEGG)) %>%
  column_to_rownames("rowname") %>%
  t() %>%
  as.data.frame() %>%
  cbind(clin)

data$sample <- row.names(data)
long_df <- data %>%
  pivot_longer(cols = -c(sample, GROUP, RESPONDER), names_to = "Metabolite", values_to = "Zscore")

module_scores <- long_df %>%
  group_by(sample, GROUP, RESPONDER) %>%
  summarize(Zscore = mean(Zscore, na.rm = TRUE), .groups = "drop")

module_scores <- module_scores %>%
  mutate(Time = case_when(
    GROUP == "HC" ~ "HC",
    GROUP == "T0" ~ "0h",
    GROUP == "T24" ~ "24h",
    GROUP == "T72" ~ "72h"
  ))

non_mms <- whole_pamper %>%
  mutate(RESPONDER = ifelse(GROUP == "HC", "HC", RESPONDER))
clin <- non_mms[,c(899, 907)]
non_mms <- whole_pamper[,-c(899:907)] %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column() %>%
  filter(!(rowname %in% unlist(micromets))) %>%
  left_join(origins, by = c("rowname" = "BIOCHEMICAL")) %>%
  filter(`SUPER PATHWAY` == "Xenobiotics") %>%
  dplyr::select(-c(`SUB PATHWAY`, `SUPER PATHWAY`, References, Notes, Origin, HMDB, KEGG)) %>%
  column_to_rownames("rowname") %>%
  t() %>%
  as.data.frame() %>%
  cbind(clin)

non_mms$sample <- row.names(non_mms)
non_long_df <- non_mms %>%
  pivot_longer(cols = -c(sample, GROUP, RESPONDER),
               names_to  = "Metabolite",
               values_to = "Zscore")

non_module_scores <- non_long_df %>%
  group_by(sample, GROUP) %>%
  summarize(Zscore = mean(Zscore, na.rm = TRUE), .groups = "drop") %>%
  mutate(GROUP = case_when(
    GROUP == "HC" ~ "HC",
    GROUP == "T0" ~ "0h",
    GROUP == "T24" ~ "24h",
    GROUP == "T72" ~ "72h"
  ))

p <- ggline(module_scores,
       x      = "Time",
       y      = "Zscore",
       add    = c("mean_sd"),
       size   = 1,
       point.size = 2,
       color  = "RESPONDER",
       palette = "lancet") +
  labs(title = "Xenobiotics", x = NULL, y = "Mean Z-score") +
  theme_classic(base_size = 20) +
  theme(aspect.ratio = 1,
        legend.position = "bottom")

p +
  # errorbars across all timepoints (if you still want HC’s SD bar)
  stat_summary(
    data = non_module_scores,
    aes(x = GROUP, y = Zscore),
    fun    = mean,
    fun.min = function(z) mean(z) - sd(z),
    fun.max = function(z) mean(z) + sd(z),
    geom  = "errorbar",
    width = 0.2,
    linetype = "dashed",
    color = "#984EA3"
  ) +
  # dashed line only for T0, 24h, 72h
  stat_summary(
    data = filter(non_module_scores, GROUP != "HC"),
    aes(x = GROUP, y = Zscore, group = 1),
    fun  = mean, 
    geom = "line",
    linetype = "dashed",
    size = 1,
    color = "#984EA3"
  ) +
  # points at *all* times
  stat_summary(
    data = non_module_scores,
    aes(x = GROUP, y = Zscore),
    fun  = mean,
    geom = "point",
    shape = 17,
    size  = 3,
    color = "#984EA3"
  )

res <- aov(Zscore ~ RESPONDER * Time, data = module_scores)
em_res <- emmeans(res, ~ RESPONDER | Time)
contrast(em_res, method = "pairwise", by = "Time") %>%
  summary(infer = TRUE)










# Prepare module_scores with label
module_scores <- long_df %>%
  group_by(sample, GROUP, RESPONDER) %>%
  summarize(Zscore = mean(Zscore, na.rm = TRUE), .groups = "drop") %>%
  mutate(Time = case_when(
    GROUP == "HC"  ~ "HC",
    GROUP == "T0"  ~ "0h",
    GROUP == "T24" ~ "24h",
    GROUP == "T72" ~ "72h"
  )) %>%
  mutate(Source = "Micromets")

# Prepare non_module_scores with label
non_module_scores <- non_long_df %>%
  group_by(sample, GROUP) %>%
  summarize(Zscore = mean(Zscore, na.rm = TRUE), .groups = "drop") %>%
  mutate(Time = case_when(
    GROUP == "HC"  ~ "HC",
    GROUP == "T0"  ~ "0h",
    GROUP == "T24" ~ "24h",
    GROUP == "T72" ~ "72h"
  )) %>%
  # assign RESPONDER for legend mapping and Source
  mutate(RESPONDER = "Non-micromets", Source = "Non-micromets")

# Combine both datasets for unified plotting
combined_scores <- bind_rows(module_scores, non_module_scores)

# Create the ggplot
p <- ggplot(combined_scores, aes(x = Time, y = Zscore, group = interaction(RESPONDER, Source))) +
  # points
  geom_point(aes(color = RESPONDER, shape = Source), 
             size = 2, position = position_jitter(width = 0.1, height = 0)) +
  # mean lines
  stat_summary(
    aes(color = RESPONDER, linetype = Source),
    fun = mean, geom = "line", size = 1
  ) +
  # error bars (mean ± SD)
  stat_summary(
    aes(color = RESPONDER, linetype = Source),
    fun = mean,
    fun.min = function(z) mean(z) - sd(z),
    fun.max = function(z) mean(z) + sd(z),
    geom = "errorbar", width = 0.2
  ) +
  # manual scales
  scale_color_manual(
    values = c(
      "Resolving"     = "#E64B35",
      "Non-resolving" = "#4DBBD5",
      "HC"            = "#00A087",
      "Non-micromets" = "#984EA3"
    )
  ) +
  scale_shape_manual(
    values = c(
      "Micromets"     = 16,
      "Non-micromets" = 17
    )
  ) +
  scale_linetype_manual(
    values = c(
      "Micromets"     = "solid",
      "Non-micromets" = "dashed"
    )
  ) +
  # labels and theme
  labs(
    title      = "Xenobiotics",
    x          = NULL,
    y          = "Mean Z-score",
    color      = "Responder Status",
    shape      = "Module Type",
    linetype   = "Module Type"
  ) +
  theme_classic(base_size = 20) +
  theme(
    aspect.ratio    = 1,
    legend.position = "bottom"
  )

# Print the plot
p



# ------------------------------------------------------------------------------------------------------------------------ #

#### FIGURE 3A/S3C ####

set.seed(123)
data <- pamper_microbial %>%
  filter(GROUP == "T24") %>%
  dplyr::select(c(1:143, RESPONDER))
swat <- swat_microbial %>%
  filter(TIME == 24 & !is.na(RESPONDER) & RESPONDER != "Early-Nonsurvivors") %>%
  dplyr::select(c(1:143, RESPONDER))
X <- data[,-144]
Y <- factor(data$RESPONDER)
X_swat <- swat[,-144]
Y_swat <- factor(swat$RESPONDER)

outer_folds <- createFolds(Y, k = 5, list = TRUE)
n_runs      <- length(outer_folds)
fpr_grid    <- seq(0, 1, length.out = 100)
results     <- numeric(n_runs)
tpr_matrix  <- matrix(NA, nrow = n_runs, ncol = length(fpr_grid))

for (i in seq_along(outer_folds)) {
  test_idx  <- outer_folds[[i]]
  X_tr      <- X[-test_idx,]
  Y_tr      <- Y[-test_idx]
  X_te      <- X[test_idx,]
  Y_te      <- Y[test_idx]
  
  tune_res <- tune.splsda(X_tr, Y_tr, ncomp = 5, validation = "Mfold", folds = 3, measure = "AUC",
                          test.keepX = seq(1, 100, 1), nrepeat = 20, progressBar = FALSE)
  ncomp <- tune_res$choice.ncomp$ncomp
  keepX <- tune_res$choice.keepX[[ncomp]]
  
  model <- mixOmics::splsda(X_tr, Y_tr, ncomp = ncomp, keepX = keepX)
  score <- predict(model, X_te)$predict[, 2, ncomp]
  roc_i <- roc(response = Y_te, predictor = score, quiet = TRUE)
  results[i] <- as.numeric(auc(roc_i))
  coords_i <- coords(roc_i, x = fpr_grid, input = "fpr", ret = "tpr", transpose = FALSE)
  tpr_matrix[i, ] <- as.numeric(unlist(coords_i))
}

mean_auc = mean(results)
paste0("Mean internal AUC: ", mean(results))
paste0("SD: ", sd(results))
boot_aucs <- replicate(10000, mean(sample(results, replace = TRUE)))
paste0("95% CI: ", quantile(boot_aucs, c(0.025, 0.975)))

plot_data <- data.frame(
  fpr      = fpr_grid,
  mean_tpr = colMeans(tpr_matrix),
  ci_lower = apply(tpr_matrix, 2, quantile, probs = 0.025),
  ci_upper = apply(tpr_matrix, 2, quantile, probs = 0.975)
)

tune_res <- tune.splsda(X, Y, ncomp = 5, validation = "Mfold", folds = 5, measure = "AUC", test.keepX = seq(1, 100, 1),
                        nrepeat = 20, progressBar = FALSE)
ncomp <- tune_res$choice.ncomp$ncomp
keepX <- tune_res$choice.keepX[[ncomp]]
model <- mixOmics::splsda(X, Y, ncomp = ncomp, keepX = keepX)
loadings_df <- as.data.frame(model$loadings$X) %>%
  rownames_to_column(var = "feature") %>%
  dplyr::select(feature, comp1) %>%
  filter(abs(comp1) > 0)

ggplot(loadings_df, aes(x = reorder(feature, comp1), y = comp1)) +
  geom_bar(stat = "identity", fill = "steelblue", width = 0.6) +
  coord_flip() +
  labs(title = "Component 1 Loadings (sPLS-DA)",
       x = "Feature",
       y = "Loading on Comp1") +
  theme_minimal(base_size = 14) +
  theme(
    plot.margin = margin(5, 5, 5, 5),       # Trim margins
    axis.text.y = element_text(size = 12),  # Make labels still readable
    axis.text.x = element_text(size = 10),
    axis.title.y = element_text(margin = margin(r = 5))
  )

train_cols <- colnames(model$X)
swat_al <- X_swat[, train_cols, drop = FALSE]
score <- predict(model, swat_al)$predict[, 2, ncomp]
auc_swat <- as.numeric(roc(response = Y_swat, predictor = score, quiet = TRUE)$auc)
paste0("Validation AUC: ", auc_swat)

roc_swat <- roc(response = Y_swat, predictor = score, quiet = TRUE)
auc_swat <- as.numeric(auc(roc_swat))

coords_s <- coords(roc_swat, x = "all", ret = c("specificity", "sensitivity"), transpose = FALSE)
df_s <- data.frame(fpr = 1 - coords_s$specificity, tpr = coords_s$sensitivity)
interp_tpr <- approx(x = df_s$fpr, y = df_s$tpr, xout = fpr_grid, method = "linear", ties = mean)$y

plot_data_swat <- data.frame(fpr = fpr_grid, tpr = interp_tpr)
plot_int <- data.frame(fpr = plot_data$fpr, tpr = plot_data$mean_tpr)

col_int <- "#D53E4F"  
col_swat <- "#3288BD"

ggplot() +
  geom_ribbon(
    data = plot_data,
    aes(x = fpr, ymin = ci_lower, ymax = ci_upper),
    fill = col_int,
    alpha = 0.4
  ) +
  geom_line(data = plot_data, aes(x = fpr, y = mean_tpr, color = sprintf("Internal (AUC = %.3f)", mean_auc)), size = 1.5, lineend = "round") +
  geom_line(data = plot_data_swat, aes(x = fpr, y = tpr, color = sprintf("SWAT (AUC = %.3f)", auc_swat)), size = 1.5, linetype = "solid",
            lineend = "round") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray70", size = 1) +
  scale_x_continuous("False Positive Rate", labels = percent_format(accuracy = 1), breaks = seq(0, 1, 0.25), limits = c(0, 1)) +
  scale_y_continuous("True Positive Rate", labels = percent_format(accuracy = 1), breaks = seq(0, 1, 0.25), limits = c(0, 1)) +
  scale_color_manual(name = NULL,
                     values = setNames(c(col_int, col_swat), c(sprintf("Internal (AUC = %.3f)", mean_auc),
                                                               sprintf("SWAT (AUC = %.3f)", auc_swat)))) +
  labs(title = "ROC Curves: Internal vs. SWAT Validation", subtitle =
         sprintf("Mean internal AUC over %d folds  |  Validation AUC on held‑out SWAT = %.3f",  n_runs, auc_swat),
       caption  = paste0("Generated on ", format(Sys.Date(), "%B %d, %Y"))) +
  coord_fixed(ratio = 1) +
  theme_minimal(base_size = 14, base_family = "Helvetica") +
  theme(
    plot.title = element_text(face = "bold", size = 20, margin = margin(b = 5)),
    plot.subtitle = element_text(size = 14, margin = margin(b = 10)),
    plot.caption = element_text(size = 9, hjust = 0.5, color = "gray50"),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "gray20"),
    legend.position = NULL,
    legend.background = element_rect(fill = "transparent"),
    legend.key = element_rect(fill = "transparent"),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank())


# ------------------------------------------------------------------------------------------------------------------------ #

#### FIGURE 3B ####

data <- pamper_microbial[,-c(146:152)] %>%
  mutate(RESPONDER = ifelse(GROUP == "HC", "HC", RESPONDER))
clin <- data[,c(144:145)]
data <- data[,-c(144:145)] %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column() %>%
  left_join(origins, by = c("rowname" = "BIOCHEMICAL")) %>%
  filter(rowname %in% "3-(4-hydroxyphenyl)lactate (HPLA)") %>%
  dplyr::select(-c(`SUB PATHWAY`, `SUPER PATHWAY`, References, Notes, Origin, HMDB, KEGG)) %>%
  column_to_rownames("rowname") %>%
  t() %>%
  as.data.frame() %>%
  cbind(clin)

data$sample <- row.names(data)

long_df <- data %>%
  pivot_longer(cols = -c(sample, GROUP, RESPONDER), names_to = "Metabolite", values_to = "Zscore")

metabolites <- unique(long_df$Metabolite)
metabolite_to_module <- data.frame(Metabolite = metabolites, Module = "Amino Acid")
long_df <- long_df %>%
  left_join(metabolite_to_module, by = "Metabolite")

module_scores <- long_df %>%
  group_by(sample, GROUP, RESPONDER) %>%
  summarize(Zscore = mean(Zscore, na.rm = TRUE), .groups = "drop") %>%
  mutate(Module = "Amino Acid")

module_scores <- module_scores %>%
  mutate(Time = case_when(
    GROUP == "HC" ~ "HC",
    GROUP == "T0" ~ "0h",
    GROUP == "T24" ~ "24h",
    GROUP == "T72" ~ "72h"
  ))

ggline(module_scores, x = "Time", y = "Zscore", add = c("mean_sd"), size = 1, point.size = 2, color = "RESPONDER",
       palette = "lancet") +
  labs(title = "Amino Acid", x = NULL, y = "Mean Z-score") +
  theme_classic(base_size = 20) +
  theme(aspect.ratio = 1, legend.position = "bottom")

res <- aov(Zscore ~ RESPONDER * Time, data = module_scores)
em_res <- emmeans(res, ~ RESPONDER | Time)
contrast(em_res, method = "pairwise", by = "Time") %>%
  summary(infer = TRUE)

# ------------------------------------------------------------------------------------------------------------------------ #

#### FIGURE 3C ####

set.seed(123)
metabs <- c("(N(1) + N(8))-acetylspermidine", "kynurenate", "3-(4-hydroxyphenyl)lactate (HPLA)")

clin <- pamper_microbial %>% dplyr::select(144:152)
internal_full <- pamper_microbial %>%
  dplyr::select(-144:-152) %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column(var = "metab") %>%
  dplyr::filter(metab %in% metabs) %>%
  column_to_rownames("metab") %>%
  t() %>%
  as.data.frame() %>%
  bind_cols(clin) %>%
  filter(GROUP == "T24" & !is.na(RESPONDER)) %>%
  mutate(RESPONDER = factor(RESPONDER, levels = c("Resolving","Non-resolving"), labels = c("Resolving","Non_resolving"))) %>%
  dplyr::select(all_of(metabs), RESPONDER)

swat_df <- swat_microbial %>%
  filter(TIME == 24, !is.na(RESPONDER), RESPONDER != "Early-Nonsurvivors") %>%
  mutate(RESPONDER = factor(RESPONDER, levels = c("Resolving","Non-resolving"), labels = c("Resolving","Non_resolving")))

tc <- trainControl(method = "repeatedcv", number = 5, repeats = 20, classProbs = TRUE, summaryFunction = twoClassSummary)
roc_list <- lapply(metabs, function(m) {  
  int_dat <- internal_full %>% dplyr::select(all_of(m), RESPONDER)
  mod <- train(RESPONDER ~ ., data = int_dat, method  = "glm", family  = binomial, trControl = tc, metric  = "ROC")
  
  mean_auc <- mean(mod$resample$ROC)
  swat_prob <- predict(mod, swat_df %>% dplyr::select(all_of(m), AGE, GENDER), type = "prob")[, "Resolving"]
  
  pred_obj <- prediction(swat_prob, swat_df$RESPONDER)
  perf <- performance(pred_obj, "tpr", "fpr")
  auc_swat <- performance(pred_obj, "auc")@y.values[[1]]
  
  metab_label <- sprintf("%s (AUC = %.3f)", m, auc_swat)
  
  data.frame(metab = m, label = metab_label, fpr = perf@x.values[[1]], tpr = perf@y.values[[1]], stringsAsFactors = FALSE)
})

plot_df <- bind_rows(roc_list)
lancet_cols <- ggpubr::get_palette("lancet", length(unique(plot_df$label)))

ggplot(plot_df, aes(x = fpr, y = tpr, color = label)) +
  geom_line(size = 1.5) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray60", size = 1) +
  scale_color_manual(values = lancet_cols, name = "Metabolite (SWAT AUC)") +
  scale_x_continuous("False Positive Rate", breaks = seq(0,1,0.25), limits = c(0,1.02), expand = c(0,0)) +
  scale_y_continuous("True Positive Rate", breaks = seq(0,1,0.25),limits = c(0,1.02), expand = c(0,0)) +
  coord_fixed(ratio = 1, xlim = c(-0.02, 1.02), ylim = c(-0.02, 1.02)) +
  labs(title = "SWAT Validation ROC Curves for 3 Metabolites") +
  theme_minimal(base_size = 14) + 
  theme(legend.position = "none")

# ------------------------------------------------------------------------------------------------------------------------ #

#### FIGURE 3D ####

set.seed(123)
microbial <- pamper_microbial %>%
  transmute(across(1:143), GROUP, RESPONDER = ifelse(GROUP == "HC", "HC", RESPONDER))

calibration <- microbial %>%
  filter(GROUP == "T24" & !is.na(RESPONDER))
c.groups <- calibration$RESPONDER 
calibration <- calibration[,-c(144, 145)]

HCcalibration <- microbial %>%
  filter(GROUP %in% c("T24", "HC")  & !is.na(RESPONDER))
Hc.groups <- HCcalibration$RESPONDER 
HCcalibration <- HCcalibration[,-c(144, 145)]
#cc.hc <- c.groups == "T24"

m.cp <- mixOmics::splsda(HCcalibration, Hc.groups)
plotIndiv(m.cp, style = "ggplot2", ind.names = F, ellipse = T, legend = T, title = "24 hr Cohort sPLS-DA")
loadings <- plotLoadings(m.cp, 
                         contrib = 'max', 
                         method = 'mean', 
                         title = " ")
title(main = "0 hrs new Metabolite Contribution to sPLS-DA Component 1 Effect", cex.main = 1.3)
auroc(m.cp)
importance <- vip(m.cp)
actual <- data.frame(loadings$X)
actual$metabolites<- rownames(actual)
HCcalibration$sample<- rownames(HCcalibration)

Resolvers_splsda <- microbial %>%
  filter(GROUP == "T24", RESPONDER == "Resolving") %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column(var = "Metabolite")

NonRes_splsda <- microbial %>%
  filter(GROUP == "T24", RESPONDER == "Non-resolving") %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column(var = "Metabolite")

MRS_Resolvers <- actual %>%
  rownames_to_column(var = "Metabolite") %>%
  left_join(Resolvers_splsda, by = "Metabolite")

MRS_NonResolvers <- actual %>%
  rownames_to_column(var = "Metabolite") %>%
  left_join(NonRes_splsda, by = "Metabolite")

nonresolvers_MRS <- MRS_NonResolvers[,-c(2, 4:8, 10:12)] %>%
  filter(GroupContrib == "Non-resolving") %>%
  mutate(across(-c(Metabolite, Non.resolving, GroupContrib), 
                ~ as.numeric(.) * as.numeric(Non.resolving), 
                .names = "weighted_{.col}")) %>%
  summarise(across(starts_with("weighted_"), sum, .names = "{col}_Total"))

nonresolvers_MRS$mean_MRS <- rowMeans(nonresolvers_MRS, na.rm = TRUE)

numeric_cols <- as.matrix(nonresolvers_MRS[sapply(nonresolvers_MRS, is.numeric)])
nonresolvers_MRS$median_MRS <- rowMedians(numeric_cols, na.rm = TRUE)

resolvers_MRS <- MRS_Resolvers[,-c(2:3, 5:8, 10:12)] %>%
  filter(GroupContrib == "Resolving") %>%
  mutate(across(-c(Metabolite, Resolving, GroupContrib), 
                ~ as.numeric(.) * as.numeric(Resolving), 
                .names = "weighted_{.col}")) %>%
  summarise(across(starts_with("weighted_"), sum, .names = "{col}_Total"))

resolvers_MRS$mean_MRS <- rowMeans(resolvers_MRS, na.rm = TRUE)
numeric_cols <- as.matrix(resolvers_MRS[sapply(resolvers_MRS, is.numeric)])
resolvers_MRS$median_MRS <- rowMedians(numeric_cols, na.rm = TRUE)

TOP3 <- MRS_NonResolvers[,-c(2, 4:8, 10:12)] %>%
  filter(Metabolite %in% c("kynurenate", "(N(1) + N(8))-acetylspermidine","3-(4-hydroxyphenyl)lactate (HPLA)")) %>%
  filter(GroupContrib == "Non-resolving") %>%
  mutate(across(-c(Metabolite, Non.resolving, GroupContrib), 
                ~ as.numeric(.) * as.numeric(Non.resolving), 
                .names = "weighted_{.col}")) %>%
  summarise(across(starts_with("weighted_"), sum, .names = "{col}_Total"))
TOP3$mean_MRS <- rowMeans(TOP3, na.rm = TRUE)

ALL_R_splsda <- microbial %>%
  filter(GROUP == "T24", RESPONDER == "Resolving") %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column(var = "Metabolite")

MRS_R_ALL <- actual %>%
  rownames_to_column(var = "Metabolite") %>%
  left_join(ALL_R_splsda, by = "Metabolite")

ALL_R_MRS <- MRS_R_ALL[,-c(2, 4:8, 10:12)] %>%
  filter(GroupContrib == "Non-resolving") %>%
  mutate(across(-c(Metabolite, Non.resolving, GroupContrib), 
                ~ as.numeric(.) * as.numeric(Non.resolving), 
                .names = "weighted_{.col}")) %>%
  summarise(across(starts_with("weighted_"), sum, .names = "{col}_Total"))

ALL_N_splsda <- microbial %>%
  filter(GROUP == "T24", RESPONDER == "Non-resolving")%>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column(var = "Metabolite")

MRS_N_ALL <- actual %>%
  rownames_to_column(var = "Metabolite") %>%
  left_join(ALL_N_splsda, by = "Metabolite")

ALL_N_MRS <- MRS_N_ALL[,-c(2, 4:8, 10:12)] %>%
  filter(GroupContrib == "Non-resolving") %>%
  mutate(across(-c(Metabolite, Non.resolving, GroupContrib), 
                ~ as.numeric(.) * as.numeric(Non.resolving), 
                .names = "weighted_{.col}")) %>%
  summarise(across(starts_with("weighted_"), sum, .names = "{col}_Total"))

NR_MRS <- t(ALL_N_MRS) %>%
  as.data.frame() %>%
  mutate(Outcome = 1) 

R_MRS <- t(ALL_R_MRS) %>%
  as.data.frame() %>%
  mutate(Outcome = 0) 
combined_MRS <- bind_rows(NR_MRS, R_MRS)
combined_MRS <- bind_rows(NR_MRS %>% mutate(Cluster = "Non-resolving"),
  R_MRS %>% mutate(Cluster = "Resolving"))

model <- glm(Outcome ~ V1, data = combined_MRS, family = "binomial")
summary(model)

ORs <- exp(coef(model))
print(ORs)
exp(confint(model))

lancet_cols <- get_palette("ucscgb", 2)
ggplot(combined_MRS, aes(x = Cluster, y = V1, fill = Cluster)) +
  geom_boxplot(width = 0.3, outlier.shape  = NA, position = position_dodge(width = 0.9), colour = "black", size = 0.4) +
  geom_jitter(aes(color = Cluster), size = 1.8, alpha = 0.5, position = position_jitterdodge(
    dodge.width  = 0.9, jitter.width = 0.2, jitter.height= 0)) +
  scale_fill_manual(values = lancet_cols) +
  scale_color_manual(values = lancet_cols) +
  labs(x = NULL, y = "Abundance", title = "Comparison of Abundance by TBI Status Across Timepoints") +
  theme_minimal()

# ------------------------------------------------------------------------------------------------------------------------ #

#### FIGURE 3E ####

set.seed(123)
data <- pamper_microbial %>%
  filter(GROUP == "T72" & TBI == "Yes") %>%
  transmute(across(1:143), RESPONDER)
train_idx <- createDataPartition(data$RESPONDER, p = 0.7, list = FALSE)
X_train <- data[train_idx ,-144]
Y_train <- factor(data[train_idx, 144])
X_test <- data[-train_idx, -144]
Y_test <- factor(data[-train_idx, 144])

outer_folds <- createFolds(Y_train, k = 5, list = TRUE)
n_runs      <- length(outer_folds)
fpr_grid    <- seq(0, 1, length.out = 100)
results     <- numeric(n_runs)
tpr_matrix  <- matrix(NA, nrow = n_runs, ncol = length(fpr_grid))

for (i in seq_along(outer_folds)) {
  test_idx  <- outer_folds[[i]]
  X_tr      <- X_train[-test_idx,]
  Y_tr      <- Y_train[-test_idx]
  X_te      <- X_train[test_idx,]
  Y_te      <- Y_train[test_idx]
  
  tune_res <- tune.splsda(X_tr, Y_tr, ncomp = 5, validation = "Mfold", folds = 3, measure = "AUC",
                          test.keepX = seq(1, 100, 1), nrepeat = 20, progressBar = FALSE)
  ncomp <- tune_res$choice.ncomp$ncomp
  keepX <- tune_res$choice.keepX[[ncomp]]
  
  model <- mixOmics::splsda(X_tr, Y_tr, ncomp = ncomp, keepX = keepX)
  score <- predict(model, X_te)$predict[, 2, ncomp]
  roc_i <- roc(response = Y_te, predictor = score, quiet = TRUE)
  results[i] <- as.numeric(auc(roc_i))
  coords_i <- coords(roc_i, x = fpr_grid, input = "fpr", ret = "tpr", transpose = FALSE)
  tpr_matrix[i, ] <- as.numeric(unlist(coords_i))
}

mean_auc = mean(results)
paste0("Mean internal AUC: ", mean(results))
paste0("SD: ", sd(results))
boot_aucs <- replicate(10000, mean(sample(results, replace = TRUE)))
paste0("95% CI: ", quantile(boot_aucs, c(0.025, 0.975)))

plot_data <- data.frame(
  fpr      = fpr_grid,
  mean_tpr = colMeans(tpr_matrix),
  ci_lower = apply(tpr_matrix, 2, quantile, probs = 0.025),
  ci_upper = apply(tpr_matrix, 2, quantile, probs = 0.975)
)

tune_res <- tune.splsda(X_train, Y_train, ncomp = 5, validation = "Mfold", folds = 5, measure = "AUC", test.keepX = seq(1, 100, 1),
                        nrepeat = 20, progressBar = FALSE)
ncomp <- tune_res$choice.ncomp$ncomp
keepX <- tune_res$choice.keepX[[ncomp]]
model <- mixOmics::splsda(X_train, Y_train, ncomp = ncomp, keepX = keepX)
loadings <- model$loadings$X %>%
  as.data.frame() %>%
  arrange(abs(comp1))

train_cols <- colnames(model$X)
score <- predict(model, X_test)$predict[, 2, ncomp]
auc_swat <- as.numeric(roc(response = Y_test, predictor = score, quiet = TRUE)$auc)
paste0("Validation AUC: ", auc_swat)

roc_swat <- roc(response = Y_test, predictor = score, quiet = TRUE)
auc_swat <- as.numeric(auc(roc_swat))

coords_s <- coords(roc_swat, x = "all", ret = c("specificity", "sensitivity"), transpose = FALSE)
df_s <- data.frame(fpr = 1 - coords_s$specificity, tpr = coords_s$sensitivity)
interp_tpr <- approx(x = df_s$fpr, y = df_s$tpr, xout = fpr_grid, method = "linear", ties = mean)$y

plot_data_swat <- data.frame(fpr = fpr_grid, tpr = interp_tpr)
plot_int <- data.frame(fpr = plot_data$fpr, tpr = plot_data$mean_tpr)

col_int <- "#66C2A5"  
col_swat <- "#FC8D62"

ggplot() +
  geom_ribbon(
    data = plot_data,
    aes(x = fpr, ymin = ci_lower, ymax = ci_upper),
    fill = col_int,
    alpha = 0.4
  ) +
  geom_line(data = plot_data, aes(x = fpr, y = mean_tpr, color = sprintf("Internal (AUC = %.3f)", mean_auc)), size = 1.5, lineend = "round") +
  geom_line(data = plot_data_swat, aes(x = fpr, y = tpr, color = sprintf("SWAT (AUC = %.3f)", auc_swat)), size = 1.5, linetype = "solid",
            lineend = "round") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray70", size = 1) +
  scale_x_continuous("False Positive Rate", labels = percent_format(accuracy = 1), breaks = seq(0, 1, 0.25), limits = c(0, 1)) +
  scale_y_continuous("True Positive Rate", labels = percent_format(accuracy = 1), breaks = seq(0, 1, 0.25), limits = c(0, 1)) +
  scale_color_manual(name = NULL,
                     values = setNames(c(col_int, col_swat), c(sprintf("Internal (AUC = %.3f)", mean_auc),
                                                               sprintf("SWAT (AUC = %.3f)", auc_swat)))) +
  labs(title = "ROC Curves: Internal vs. SWAT Validation", subtitle =
         sprintf("Mean internal AUC over %d folds  |  Validation AUC on held‑out SWAT = %.3f",  n_runs, auc_swat),
       caption  = paste0("Generated on ", format(Sys.Date(), "%B %d, %Y"))) +
  coord_fixed(ratio = 1) +
  theme_minimal(base_size = 14, base_family = "Helvetica") +
  theme(
    plot.title = element_text(face = "bold", size = 20, margin = margin(b = 5)),
    plot.subtitle = element_text(size = 14, margin = margin(b = 10)),
    plot.caption = element_text(size = 9, hjust = 0.5, color = "gray50"),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "gray20"),
    legend.position = NULL,
    legend.background = element_rect(fill = "transparent"),
    legend.key = element_rect(fill = "transparent"),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank())

# ------------------------------------------------------------------------------------------------------------------------ #

#### FIGURE S1/S2/S4A ####

X <- pamper_microbial %>%
  filter(GROUP == "T24") %>%
  dplyr::select(1:143)

Y <- pamper_microbial %>%
  filter(GROUP == "T72") %>%
  dplyr::select(1:143)

volcano <- data.frame(
  feature = colnames(X),
  pvalue  = NA_real_,
  diff = NA_real_,
  stringsAsFactors = FALSE
)

for (i in seq_along(colnames(X))) {
  xi <- X[[i]]
  yi <- Y[[i]]
  if (sd(xi) == 0 || sd(yi) == 0) {
    p_val <- 1
  } else {
    p_val <- t.test(xi, yi)$p.value
  }
  volcano$pvalue[i] <- p_val
  volcano$diff[i]   <- mean(yi) - mean(xi)
}

volcano <- volcano %>%
  mutate(
    pvalue = p.adjust(pvalue, method = "fdr"),
    logP = -log10(pvalue),
    p_cutoff  = 0.05,
    fc_cutoff = 1,
    category = case_when(
      pvalue < p_cutoff & diff >=  fc_cutoff ~ "Up (sig)",
      pvalue < p_cutoff & diff <= -fc_cutoff ~ "Down (sig)",
      TRUE ~ "Not Sig"
    )
  )

volcano$label <- ifelse(volcano$category != "Not Sig", volcano$feature, NA)


ggplot(volcano, aes(x = diff, y = logP)) +
  geom_point(
    aes(color = category),
    size = 2.5,
    alpha = 0.8,
    show.legend = FALSE
  ) +
  geom_text_repel(
    aes(label = label),
    max.overlaps = 15,       # increase if many labels
    size = 3.5,
    box.padding = 0.3,
    point.padding = 0.2,
    segment.color = 'gray40'
  ) +
  geom_vline(
    xintercept = c(-1, 1),
    linetype = "dashed",
    color = "gray50",
    size = 0.5
  ) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    color = "gray50",
    size = 0.5
  ) +
  scale_color_manual(values = c(
    "Up (sig)" = "#D73027",
    "Down (sig)" = "#4575B4",
    "Not Sig"    = "grey70"
  )) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_line(color = "grey90", size = 0.3),
    panel.grid.minor = element_blank(),
    panel.border     = element_rect(
      color = "black",
      fill = NA,
      size = 0.6
    ),
    axis.title       = element_text(face = "bold", size = 15),
    axis.text        = element_text(size = 13, color = "black")
  ) +
  labs(x     = "Mean Difference (T72 Resolving – Non-resolving)",
       y     = expression(-log[10](italic(p))),
       title = "Volcano Plot: T72 Resolving vs. Non-resolving") +
  coord_cartesian(xlim = c(min(volcano$diff) * 1.05, max(volcano$diff) * 1.05),
                  ylim = c(0, max(volcano$logP) * 1.1))

# ------------------------------------------------------------------------------------------------------------------------ #

#### FIGURE S3A ####

set.seed(123)
data <- pamper_microbial %>%
  filter(GROUP == "T0" & RESPONDER != "Early-Nonsurvivors") %>%
  dplyr::select(c(1:143, RESPONDER))
swat <- swat_microbial %>%
  filter(TIME == 0 & !is.na(RESPONDER) & RESPONDER != "Early-Nonsurvivors") %>%
  dplyr::select(c(1:143, RESPONDER))
X <- data[,-144]
Y <- factor(data$RESPONDER)
X_swat <- swat[,-144]
Y_swat <- factor(swat$RESPONDER)

outer_folds <- createFolds(Y, k = 5, list = TRUE)
n_runs      <- length(outer_folds)
fpr_grid    <- seq(0, 1, length.out = 100)
results     <- numeric(n_runs)
tpr_matrix  <- matrix(NA, nrow = n_runs, ncol = length(fpr_grid))

for (i in seq_along(outer_folds)) {
  test_idx  <- outer_folds[[i]]
  X_tr      <- X[-test_idx,]
  Y_tr      <- Y[-test_idx]
  X_te      <- X[test_idx,]
  Y_te      <- Y[test_idx]
  
  tune_res <- tune.splsda(X_tr, Y_tr, ncomp = 5, validation = "Mfold", folds = 3, measure = "AUC",
                          test.keepX = seq(1, 100, 1), nrepeat = 20, progressBar = FALSE)
  ncomp <- tune_res$choice.ncomp$ncomp
  keepX <- tune_res$choice.keepX[[ncomp]]
  
  model <- mixOmics::splsda(X_tr, Y_tr, ncomp = ncomp, keepX = keepX)
  score <- predict(model, X_te)$predict[, 2, ncomp]
  roc_i <- roc(response = Y_te, predictor = score, quiet = TRUE)
  results[i] <- as.numeric(auc(roc_i))
  coords_i <- coords(roc_i, x = fpr_grid, input = "fpr", ret = "tpr", transpose = FALSE)
  tpr_matrix[i, ] <- as.numeric(unlist(coords_i))
}

mean_auc = mean(results)
paste0("Mean internal AUC: ", mean(results))
paste0("SD: ", sd(results))
boot_aucs <- replicate(10000, mean(sample(results, replace = TRUE)))
paste0("95% CI: ", quantile(boot_aucs, c(0.025, 0.975)))

plot_data <- data.frame(
  fpr      = fpr_grid,
  mean_tpr = colMeans(tpr_matrix),
  ci_lower = apply(tpr_matrix, 2, quantile, probs = 0.025),
  ci_upper = apply(tpr_matrix, 2, quantile, probs = 0.975)
)

tune_res <- tune.splsda(X, Y, ncomp = 5, validation = "Mfold", folds = 5, measure = "AUC", test.keepX = seq(1, 100, 1),
                        nrepeat = 20, progressBar = FALSE)
ncomp <- tune_res$choice.ncomp$ncomp
keepX <- tune_res$choice.keepX[[ncomp]]
model <- mixOmics::splsda(X, Y, ncomp = ncomp, keepX = keepX)

train_cols <- colnames(model$X)
swat_al <- X_swat[, train_cols, drop = FALSE]
score <- predict(model, swat_al)$predict[, 2, ncomp]
auc_swat <- as.numeric(roc(response = Y_swat, predictor = score, quiet = TRUE)$auc)
paste0("Validation AUC: ", auc_swat)

roc_swat <- roc(response = Y_swat, predictor = score, quiet = TRUE)
auc_swat <- as.numeric(auc(roc_swat))

coords_s <- coords(roc_swat, x = "all", ret = c("specificity", "sensitivity"), transpose = FALSE)
df_s <- data.frame(fpr = 1 - coords_s$specificity, tpr = coords_s$sensitivity)
interp_tpr <- approx(x = df_s$fpr, y = df_s$tpr, xout = fpr_grid, method = "linear", ties = mean)$y

plot_data_swat <- data.frame(fpr = fpr_grid, tpr = interp_tpr)
plot_int <- data.frame(fpr = plot_data$fpr, tpr = plot_data$mean_tpr)

col_int <- "#D53E4F"  
col_swat <- "#3288BD"

ggplot() +
  geom_ribbon(
    data = plot_data,
    aes(x = fpr, ymin = ci_lower, ymax = ci_upper),
    fill = col_int,
    alpha = 0.4
  ) +
  geom_line(data = plot_data, aes(x = fpr, y = mean_tpr, color = sprintf("Internal (AUC = %.3f)", mean_auc)), size = 1.5, lineend = "round") +
  geom_line(data = plot_data_swat, aes(x = fpr, y = tpr, color = sprintf("SWAT (AUC = %.3f)", auc_swat)), size = 1.5, linetype = "solid",
            lineend = "round") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray70", size = 1) +
  scale_x_continuous("False Positive Rate", labels = percent_format(accuracy = 1), breaks = seq(0, 1, 0.25), limits = c(0, 1)) +
  scale_y_continuous("True Positive Rate", labels = percent_format(accuracy = 1), breaks = seq(0, 1, 0.25), limits = c(0, 1)) +
  scale_color_manual(name = NULL,
                     values = setNames(c(col_int, col_swat), c(sprintf("Internal (AUC = %.3f)", mean_auc),
                                                               sprintf("SWAT (AUC = %.3f)", auc_swat)))) +
  labs(title = "ROC Curves: Internal vs. SWAT Validation", subtitle =
         sprintf("Mean internal AUC over %d folds  |  Validation AUC on held‑out SWAT = %.3f",  n_runs, auc_swat),
       caption  = paste0("Generated on ", format(Sys.Date(), "%B %d, %Y"))) +
  coord_fixed(ratio = 1) +
  theme_minimal(base_size = 14, base_family = "Helvetica") +
  theme(
    plot.title = element_text(face = "bold", size = 20, margin = margin(b = 5)),
    plot.subtitle = element_text(size = 14, margin = margin(b = 10)),
    plot.caption = element_text(size = 9, hjust = 0.5, color = "gray50"),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "gray20"),
    legend.position = NULL,
    legend.background = element_rect(fill = "transparent"),
    legend.key = element_rect(fill = "transparent"),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank())

# ------------------------------------------------------------------------------------------------------------------------ #

#### FIGURE S3B ####

set.seed(123)
data <- pamper_microbial %>%
  filter(GROUP == "T72") %>%
  transmute(across(1:143), RESPONDER)
train_idx <- createDataPartition(data$RESPONDER, p = 0.7, list = FALSE)
X_train <- data[train_idx ,-144]
Y_train <- factor(data[train_idx, 144])
X_test <- data[-train_idx, -144]
Y_test <- factor(data[-train_idx, 144])

outer_folds <- createFolds(Y_train, k = 5, list = TRUE)
n_runs      <- length(outer_folds)
fpr_grid    <- seq(0, 1, length.out = 100)
results     <- numeric(n_runs)
tpr_matrix  <- matrix(NA, nrow = n_runs, ncol = length(fpr_grid))

for (i in seq_along(outer_folds)) {
  test_idx  <- outer_folds[[i]]
  X_tr      <- X_train[-test_idx,]
  Y_tr      <- Y_train[-test_idx]
  X_te      <- X_train[test_idx,]
  Y_te      <- Y_train[test_idx]
  
  tune_res <- tune.splsda(X_tr, Y_tr, ncomp = 5, validation = "Mfold", folds = 3, measure = "AUC",
                          test.keepX = seq(1, 100, 1), nrepeat = 20, progressBar = FALSE)
  ncomp <- tune_res$choice.ncomp$ncomp
  keepX <- tune_res$choice.keepX[[ncomp]]
  
  model <- mixOmics::splsda(X_tr, Y_tr, ncomp = ncomp, keepX = keepX)
  score <- predict(model, X_te)$predict[, 2, ncomp]
  roc_i <- roc(response = Y_te, predictor = score, quiet = TRUE)
  results[i] <- as.numeric(auc(roc_i))
  coords_i <- coords(roc_i, x = fpr_grid, input = "fpr", ret = "tpr", transpose = FALSE)
  tpr_matrix[i, ] <- as.numeric(unlist(coords_i))
}

mean_auc = mean(results)
paste0("Mean internal AUC: ", mean(results))
paste0("SD: ", sd(results))
boot_aucs <- replicate(10000, mean(sample(results, replace = TRUE)))
paste0("95% CI: ", quantile(boot_aucs, c(0.025, 0.975)))

plot_data <- data.frame(
  fpr      = fpr_grid,
  mean_tpr = colMeans(tpr_matrix),
  ci_lower = apply(tpr_matrix, 2, quantile, probs = 0.025),
  ci_upper = apply(tpr_matrix, 2, quantile, probs = 0.975)
)

tune_res <- tune.splsda(X_train, Y_train, ncomp = 5, validation = "Mfold", folds = 5, measure = "AUC", test.keepX = seq(1, 100, 1),
                        nrepeat = 20, progressBar = FALSE)
ncomp <- tune_res$choice.ncomp$ncomp
keepX <- tune_res$choice.keepX[[ncomp]]
model <- mixOmics::splsda(X_train, Y_train, ncomp = ncomp, keepX = keepX)
loadings <- model$loadings$X %>%
  as.data.frame() %>%
  arrange(abs(comp1))

train_cols <- colnames(model$X)
score <- predict(model, X_test)$predict[, 2, ncomp]
auc_swat <- as.numeric(roc(response = Y_test, predictor = score, quiet = TRUE)$auc)
paste0("Validation AUC: ", auc_swat)

roc_swat <- roc(response = Y_test, predictor = score, quiet = TRUE)
auc_swat <- as.numeric(auc(roc_swat))

coords_s <- coords(roc_swat, x = "all", ret = c("specificity", "sensitivity"), transpose = FALSE)
df_s <- data.frame(fpr = 1 - coords_s$specificity, tpr = coords_s$sensitivity)
interp_tpr <- approx(x = df_s$fpr, y = df_s$tpr, xout = fpr_grid, method = "linear", ties = mean)$y

plot_data_swat <- data.frame(fpr = fpr_grid, tpr = interp_tpr)
plot_int <- data.frame(fpr = plot_data$fpr, tpr = plot_data$mean_tpr)

col_int <- "#D53E4F"  
col_swat <- "#3288BD"

ggplot() +
  geom_ribbon(
    data = plot_data,
    aes(x = fpr, ymin = ci_lower, ymax = ci_upper),
    fill = col_int,
    alpha = 0.4
  ) +
  geom_line(data = plot_data, aes(x = fpr, y = mean_tpr, color = sprintf("Internal (AUC = %.3f)", mean_auc)), size = 1.5, lineend = "round") +
  geom_line(data = plot_data_swat, aes(x = fpr, y = tpr, color = sprintf("SWAT (AUC = %.3f)", auc_swat)), size = 1.5, linetype = "solid",
            lineend = "round") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray70", size = 1) +
  scale_x_continuous("False Positive Rate", labels = percent_format(accuracy = 1), breaks = seq(0, 1, 0.25), limits = c(0, 1)) +
  scale_y_continuous("True Positive Rate", labels = percent_format(accuracy = 1), breaks = seq(0, 1, 0.25), limits = c(0, 1)) +
  scale_color_manual(name = NULL,
                     values = setNames(c(col_int, col_swat), c(sprintf("Internal (AUC = %.3f)", mean_auc),
                                                               sprintf("SWAT (AUC = %.3f)", auc_swat)))) +
  labs(title = "ROC Curves: Internal vs. SWAT Validation", subtitle =
         sprintf("Mean internal AUC over %d folds  |  Validation AUC on held‑out SWAT = %.3f",  n_runs, auc_swat),
       caption  = paste0("Generated on ", format(Sys.Date(), "%B %d, %Y"))) +
  coord_fixed(ratio = 1) +
  theme_minimal(base_size = 14, base_family = "Helvetica") +
  theme(
    plot.title = element_text(face = "bold", size = 20, margin = margin(b = 5)),
    plot.subtitle = element_text(size = 14, margin = margin(b = 10)),
    plot.caption = element_text(size = 9, hjust = 0.5, color = "gray50"),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "gray20"),
    legend.position = NULL,
    legend.background = element_rect(fill = "transparent"),
    legend.key = element_rect(fill = "transparent"),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank())

# ------------------------------------------------------------------------------------------------------------------------ #

#### FIGURE S3D-F ####

set.seed(123)
clin <- dplyr::select(pamper_microbial, c(144:152))
data <- pamper_microbial[,-c(144:152)] %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column() %>%
  filter(rowname %in% c("kynurenate", "3-(4-hydroxyphenyl)lactate (HPLA)")) %>%
  column_to_rownames() %>%
  t() %>%
  as.data.frame() %>%
  cbind(clin) %>%
  filter(GROUP == "T24") %>%
  transmute(across(1:2), RESPONDER = factor(ifelse(RESPONDER == "Non-resolving", "Non_resolving", "Resolving")))

validation <- swat_microbial %>%
  filter(TIME == 24 & !is.na(RESPONDER) & RESPONDER != "Early-Nonsurvivors") %>%
  mutate(RESPONDER = factor(ifelse(RESPONDER == "Non-resolving", "Non_resolving", "Resolving")))

train_control <- trainControl(method = "repeatedcv", number = 5, repeats = 20, classProbs = TRUE,
  summaryFunction  = twoClassSummary, savePredictions  = "all")

cv_model <- train(RESPONDER ~ ., data = data, method = "glm", family = binomial,
  metric = "ROC", trControl = train_control)

preds <- cv_model$pred %>%
  mutate(Resample = as.character(Resample)) %>%
  group_by(Resample)

fpr_grid <- seq(0, 1, length.out = 101)

roc_list <- preds %>%
  group_split(Resample) %>%
  map_df(function(df) {
    pr <- prediction(df$Resolving, df$obs)
    perf <- performance(pr, "tpr", "fpr")
    tpr_i <- approx(perf@x.values[[1]], perf@y.values[[1]], xout = fpr_grid)$y
    data.frame(Resample = df$Resample[1], 
               fpr = fpr_grid, 
               tpr = tpr_i)
  })

plot_data <- roc_list %>%
  group_by(fpr) %>%
  summarise(mean_tpr = mean(tpr), ci_lower = quantile(tpr, 0.025), ci_upper = quantile(tpr, 0.975))

mean_auc <- mean(cv_model$resample$ROC)
ci_auc <- t.test(cv_model$resample$ROC)$conf.int

mean_auc
ci_auc

test_pr <- prediction(predict(cv_model, validation, type = "prob")[, "Resolving"],
                      validation$RESPONDER)
test_perf <- performance(test_pr, "tpr", "fpr")
plot_data_swat <- data.frame(
  fpr = test_perf@x.values[[1]],
  tpr = test_perf@y.values[[1]])
auc_swat <- performance(test_pr, "auc")@y.values[[1]]

col_int <- "#66C2A5"
col_swat <- "#FC8D62"
n_runs <- length(unique(roc_list$Resample))

ggplot() +
  geom_ribbon(data = plot_data, aes(x = fpr, ymin = ci_lower, ymax = ci_upper),
    fill = col_int, alpha = 0.4) +
  geom_line(data = plot_data, aes(x = fpr, y = mean_tpr,
        color = sprintf("Internal (AUC = %.3f)", mean_auc)), size = 1.5, lineend = "round") +
  geom_line(data = plot_data_swat, aes(x = fpr, y = tpr, color = sprintf("SWAT (AUC = %.3f)", auc_swat)),
    size = 1.5, lineend = "round") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray70", size = 1) +
  scale_x_continuous("False Positive Rate", labels = percent_format(1), breaks = seq(0, 1, 0.25),
                     limits = c(0, 1)) +
  scale_y_continuous("True Positive Rate", labels = percent_format(1), breaks = seq(0, 1, 0.25),
                     limits = c(0, 1)) +
  scale_color_manual(name = NULL, values = setNames(c(col_int, col_swat),
      c(sprintf("Internal (AUC = %.3f)", mean_auc), sprintf("SWAT (AUC = %.3f)", auc_swat)))) +
  labs(title = "ROC Curves: Internal vs. SWAT Validation",
    subtitle = sprintf("Mean internal AUC over %d folds  |  Validation AUC on held-out SWAT = %.3f",
                       n_runs, auc_swat),
    caption  = sprintf("Mean internal AUC = %.3f  (95%% CI: %.3f–%.3f)\nGenerated on %s",
                       mean_auc, ci_auc[1], ci_auc[2], format(Sys.Date(), "%B %d, %Y"))) +
  coord_fixed(ratio = 1) +
  theme_minimal(base_size = 14, base_family = "Helvetica") +
  theme(
    plot.title = element_text(face = "bold", size = 20, margin = margin(b = 5)),
    plot.subtitle = element_text(size = 14, margin = margin(b = 10)),
    plot.caption = element_text(size = 9, hjust = 0.5, color = "gray50"),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "gray20"),
    legend.position = "right",
    legend.background = element_rect(fill = "transparent"),
    legend.key = element_rect(fill = "transparent"),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank())

# ------------------------------------------------------------------------------------------------------------------------ #

#### FIGURE S4F ####

set.seed(123)
data <- pamper_microbial %>%
  filter(GROUP == "T0" & TBI == "Yes") %>%
  transmute(across(1:143), RESPONDER = ifelse(RESPONDER == "Early-Nonsurvivors", "ENS", "Not_ENS"))
train_idx <- createDataPartition(data$RESPONDER, p = 0.7, list = FALSE)
X_train <- data[train_idx ,-144]
Y_train <- factor(data[train_idx, 144])
X_test <- data[-train_idx, -144]
Y_test <- factor(data[-train_idx, 144])

outer_folds <- createFolds(Y_train, k = 5, list = TRUE)
n_runs      <- length(outer_folds)
fpr_grid    <- seq(0, 1, length.out = 100)
results     <- numeric(n_runs)
tpr_matrix  <- matrix(NA, nrow = n_runs, ncol = length(fpr_grid))

for (i in seq_along(outer_folds)) {
  test_idx  <- outer_folds[[i]]
  X_tr      <- X_train[-test_idx,]
  Y_tr      <- Y_train[-test_idx]
  X_te      <- X_train[test_idx,]
  Y_te      <- Y_train[test_idx]
  
  tune_res <- tune.splsda(X_tr, Y_tr, ncomp = 5, validation = "Mfold", folds = 3, measure = "AUC",
                          test.keepX = seq(1, 100, 1), nrepeat = 20, progressBar = FALSE)
  ncomp <- tune_res$choice.ncomp$ncomp
  keepX <- tune_res$choice.keepX[[ncomp]]
  
  model <- mixOmics::splsda(X_tr, Y_tr, ncomp = ncomp, keepX = keepX)
  score <- predict(model, X_te)$predict[, 2, ncomp]
  roc_i <- roc(response = Y_te, predictor = score, quiet = TRUE)
  results[i] <- as.numeric(auc(roc_i))
  coords_i <- coords(roc_i, x = fpr_grid, input = "fpr", ret = "tpr", transpose = FALSE)
  tpr_matrix[i, ] <- as.numeric(unlist(coords_i))
}

mean_auc = mean(results)
paste0("Mean internal AUC: ", mean(results))
paste0("SD: ", sd(results))
boot_aucs <- replicate(10000, mean(sample(results, replace = TRUE)))
paste0("95% CI: ", quantile(boot_aucs, c(0.025, 0.975)))

plot_data <- data.frame(
  fpr      = fpr_grid,
  mean_tpr = colMeans(tpr_matrix),
  ci_lower = apply(tpr_matrix, 2, quantile, probs = 0.025),
  ci_upper = apply(tpr_matrix, 2, quantile, probs = 0.975)
)

tune_res <- tune.splsda(X_train, Y_train, ncomp = 5, validation = "Mfold", folds = 5, measure = "AUC", test.keepX = seq(1, 100, 1),
                        nrepeat = 20, progressBar = FALSE)
ncomp <- tune_res$choice.ncomp$ncomp
keepX <- tune_res$choice.keepX[[ncomp]]
model <- mixOmics::splsda(X_train, Y_train, ncomp = ncomp, keepX = keepX)
loadings <- model$loadings$X %>%
  as.data.frame() %>%
  arrange(abs(comp1))

train_cols <- colnames(model$X)
score <- predict(model, X_test)$predict[, 2, ncomp]
auc_swat <- as.numeric(roc(response = Y_test, predictor = score, quiet = TRUE)$auc)
paste0("Validation AUC: ", auc_swat)

roc_swat <- roc(response = Y_test, predictor = score, quiet = TRUE)
auc_swat <- as.numeric(auc(roc_swat))

coords_s <- coords(roc_swat, x = "all", ret = c("specificity", "sensitivity"), transpose = FALSE)
df_s <- data.frame(fpr = 1 - coords_s$specificity, tpr = coords_s$sensitivity)
interp_tpr <- approx(x = df_s$fpr, y = df_s$tpr, xout = fpr_grid, method = "linear", ties = mean)$y

plot_data_swat <- data.frame(fpr = fpr_grid, tpr = interp_tpr)
plot_int <- data.frame(fpr = plot_data$fpr, tpr = plot_data$mean_tpr)

col_int <- "#66C2A5"  
col_swat <- "#FC8D62"

ggplot() +
  geom_ribbon(
    data = plot_data,
    aes(x = fpr, ymin = ci_lower, ymax = ci_upper),
    fill = col_int,
    alpha = 0.4
  ) +
  geom_line(data = plot_data, aes(x = fpr, y = mean_tpr, color = sprintf("Internal (AUC = %.3f)", mean_auc)), size = 1.5, lineend = "round") +
  geom_line(data = plot_data_swat, aes(x = fpr, y = tpr, color = sprintf("SWAT (AUC = %.3f)", auc_swat)), size = 1.5, linetype = "solid",
            lineend = "round") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray70", size = 1) +
  scale_x_continuous("False Positive Rate", labels = percent_format(accuracy = 1), breaks = seq(0, 1, 0.25), limits = c(0, 1)) +
  scale_y_continuous("True Positive Rate", labels = percent_format(accuracy = 1), breaks = seq(0, 1, 0.25), limits = c(0, 1)) +
  scale_color_manual(name = NULL,
                     values = setNames(c(col_int, col_swat), c(sprintf("Internal (AUC = %.3f)", mean_auc),
                                                               sprintf("SWAT (AUC = %.3f)", auc_swat)))) +
  labs(title = "ROC Curves: Internal vs. SWAT Validation", subtitle =
         sprintf("Mean internal AUC over %d folds  |  Validation AUC on held‑out SWAT = %.3f",  n_runs, auc_swat),
       caption  = paste0("Generated on ", format(Sys.Date(), "%B %d, %Y"))) +
  coord_fixed(ratio = 1) +
  theme_minimal(base_size = 14, base_family = "Helvetica") +
  theme(
    plot.title = element_text(face = "bold", size = 20, margin = margin(b = 5)),
    plot.subtitle = element_text(size = 14, margin = margin(b = 10)),
    plot.caption = element_text(size = 9, hjust = 0.5, color = "gray50"),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "gray20"),
    legend.position = NULL,
    legend.background = element_rect(fill = "transparent"),
    legend.key = element_rect(fill = "transparent"),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank())

# ------------------------------------------------------------------------------------------------------------------------ #

#### FIGURE S4B ####

data <- pamper_microbial %>%
  filter(!is.na(TBI), GROUP != "Early-Nonsurvivors", GROUP != "HC") %>%
  transmute(across(1:143), GROUP, TBI = ifelse(TBI == "Yes", "TBI", "NBI")) %>%
  group_by(GROUP, TBI) %>%
  summarise_all(list(mean)) %>%
  melt()

lancet_cols <- get_palette("lancet", 2)
ggplot(data, aes(x = GROUP, y = value, fill = TBI)) +
  geom_boxplot(width = 0.3, outlier.shape  = NA, position = position_dodge(width = 0.9), colour = "black", size = 0.4) +
  geom_jitter(aes(color = TBI), size = 1.8, alpha = 0.5, position = position_jitterdodge(
    dodge.width  = 0.9, jitter.width = 0.2, jitter.height= 0)) +
  scale_fill_manual(values = lancet_cols) +
  scale_color_manual(values = lancet_cols) +
  labs(x = NULL, y = "Abundance", title = "Comparison of Abundance by TBI Status Across Timepoints") +
  theme_minimal()

# ------------------------------------------------------------------------------------------------------------------------ #

#### FIGURE S4C-E ####

set.seed(123)
data <- pamper_microbial %>%
  filter(GROUP == "T72") %>%
  transmute(across(1:143), TBI)
train_idx <- createDataPartition(data$TBI, p = 0.7, list = FALSE)
X_train <- data[train_idx ,-144]
Y_train <- factor(data[train_idx, 144])
X_test <- data[-train_idx, -144]
Y_test <- factor(data[-train_idx, 144])

outer_folds <- createFolds(Y_train, k = 5, list = TRUE)
n_runs      <- length(outer_folds)
fpr_grid    <- seq(0, 1, length.out = 100)
results     <- numeric(n_runs)
tpr_matrix  <- matrix(NA, nrow = n_runs, ncol = length(fpr_grid))

for (i in seq_along(outer_folds)) {
  test_idx  <- outer_folds[[i]]
  X_tr      <- X_train[-test_idx,]
  Y_tr      <- Y_train[-test_idx]
  X_te      <- X_train[test_idx,]
  Y_te      <- Y_train[test_idx]
  
  tune_res <- tune.splsda(X_tr, Y_tr, ncomp = 5, validation = "Mfold", folds = 3, measure = "AUC",
                          test.keepX = seq(1, 100, 1), nrepeat = 20, progressBar = FALSE)
  ncomp <- tune_res$choice.ncomp$ncomp
  keepX <- tune_res$choice.keepX[[ncomp]]
  
  model <- mixOmics::splsda(X_tr, Y_tr, ncomp = ncomp, keepX = keepX)
  score <- predict(model, X_te)$predict[, 2, ncomp]
  roc_i <- roc(response = Y_te, predictor = score, quiet = TRUE)
  results[i] <- as.numeric(auc(roc_i))
  coords_i <- coords(roc_i, x = fpr_grid, input = "fpr", ret = "tpr", transpose = FALSE)
  tpr_matrix[i, ] <- as.numeric(unlist(coords_i))
}

mean_auc = mean(results)
paste0("Mean internal AUC: ", mean(results))
paste0("SD: ", sd(results))
boot_aucs <- replicate(10000, mean(sample(results, replace = TRUE)))
paste0("95% CI: ", quantile(boot_aucs, c(0.025, 0.975)))

plot_data <- data.frame(
  fpr      = fpr_grid,
  mean_tpr = colMeans(tpr_matrix),
  ci_lower = apply(tpr_matrix, 2, quantile, probs = 0.025),
  ci_upper = apply(tpr_matrix, 2, quantile, probs = 0.975)
)

tune_res <- tune.splsda(X_train, Y_train, ncomp = 5, validation = "Mfold", folds = 5, measure = "AUC", test.keepX = seq(1, 100, 1),
                        nrepeat = 20, progressBar = FALSE)
ncomp <- tune_res$choice.ncomp$ncomp
keepX <- tune_res$choice.keepX[[ncomp]]
model <- mixOmics::splsda(X_train, Y_train, ncomp = ncomp, keepX = keepX)
loadings <- model$loadings$X %>%
  as.data.frame() %>%
  arrange(abs(comp1))

train_cols <- colnames(model$X)
score <- predict(model, X_test)$predict[, 2, ncomp]
auc_swat <- as.numeric(roc(response = Y_test, predictor = score, quiet = TRUE)$auc)
paste0("Validation AUC: ", auc_swat)

roc_swat <- roc(response = Y_test, predictor = score, quiet = TRUE)
auc_swat <- as.numeric(auc(roc_swat))

coords_s <- coords(roc_swat, x = "all", ret = c("specificity", "sensitivity"), transpose = FALSE)
df_s <- data.frame(fpr = 1 - coords_s$specificity, tpr = coords_s$sensitivity)
interp_tpr <- approx(x = df_s$fpr, y = df_s$tpr, xout = fpr_grid, method = "linear", ties = mean)$y

plot_data_swat <- data.frame(fpr = fpr_grid, tpr = interp_tpr)
plot_int <- data.frame(fpr = plot_data$fpr, tpr = plot_data$mean_tpr)

col_int <- "#D53E4F"  
col_swat <- "#3288BD"

ggplot() +
  geom_ribbon(
    data = plot_data,
    aes(x = fpr, ymin = ci_lower, ymax = ci_upper),
    fill = col_int,
    alpha = 0.4
  ) +
  geom_line(data = plot_data, aes(x = fpr, y = mean_tpr, color = sprintf("Internal (AUC = %.3f)", mean_auc)), size = 1.5, lineend = "round") +
  geom_line(data = plot_data_swat, aes(x = fpr, y = tpr, color = sprintf("SWAT (AUC = %.3f)", auc_swat)), size = 1.5, linetype = "solid",
            lineend = "round") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray70", size = 1) +
  scale_x_continuous("False Positive Rate", labels = percent_format(accuracy = 1), breaks = seq(0, 1, 0.25), limits = c(0, 1)) +
  scale_y_continuous("True Positive Rate", labels = percent_format(accuracy = 1), breaks = seq(0, 1, 0.25), limits = c(0, 1)) +
  scale_color_manual(name = NULL,
                     values = setNames(c(col_int, col_swat), c(sprintf("Internal (AUC = %.3f)", mean_auc),
                                                               sprintf("SWAT (AUC = %.3f)", auc_swat)))) +
  labs(title = "ROC Curves: Internal vs. SWAT Validation", subtitle =
         sprintf("Mean internal AUC over %d folds  |  Validation AUC on held‑out SWAT = %.3f",  n_runs, auc_swat),
       caption  = paste0("Generated on ", format(Sys.Date(), "%B %d, %Y"))) +
  coord_fixed(ratio = 1) +
  theme_minimal(base_size = 14, base_family = "Helvetica") +
  theme(
    plot.title = element_text(face = "bold", size = 20, margin = margin(b = 5)),
    plot.subtitle = element_text(size = 14, margin = margin(b = 10)),
    plot.caption = element_text(size = 9, hjust = 0.5, color = "gray50"),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "gray20"),
    legend.position = NULL,
    legend.background = element_rect(fill = "transparent"),
    legend.key = element_rect(fill = "transparent"),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank())

# ------------------------------------------------------------------------------------------------------------------------ #

#### FIGURE S4F ####

data <- pamper_microbial %>%
  filter(!is.na(TBI), GROUP != "Early-Nonsurvivors", GROUP != "HC") %>%
  transmute(across(1:143), GROUP, TBI = ifelse(TBI == "Yes", "TBI", "NBI")) %>%
  group_by(GROUP, TBI) %>%
  summarise_all(list(mean)) %>%
  melt()

lancet_cols <- get_palette("lancet", 2)
ggplot(data, aes(x = GROUP, y = value, fill = TBI)) +
  geom_boxplot(width = 0.3, outlier.shape  = NA, position = position_dodge(width = 0.9), colour = "black", size = 0.4) +
  geom_jitter(aes(color = TBI), size = 1.8, alpha = 0.5, position = position_jitterdodge(
    dodge.width  = 0.9, jitter.width = 0.2, jitter.height= 0)) +
  scale_fill_manual(values = lancet_cols) +
  scale_color_manual(values = lancet_cols) +
  labs(x = NULL, y = "Abundance", title = "Comparison of Abundance by TBI Status Across Timepoints") +
  theme_minimal()

# ------------------------------------------------------------------------------------------------------------------------ #

#### FIGURE S4C-E ####

set.seed(123)
data <- pamper_microbial %>%
  filter(GROUP == "T0" & TBI == "Yes") %>%
  transmute(across(1:143), RESPONDER = ifelse(RESPONDER == "Early-Nonsurvivors", "ENS", "Not_ENS"))
train_idx <- createDataPartition(data$RESPONDER, p = 0.7, list = FALSE)
X_train <- data[train_idx ,-144]
Y_train <- factor(data[train_idx, 144])
X_test <- data[-train_idx, -144]
Y_test <- factor(data[-train_idx, 144])

outer_folds <- createFolds(Y_train, k = 5, list = TRUE)
n_runs      <- length(outer_folds)
fpr_grid    <- seq(0, 1, length.out = 100)
results     <- numeric(n_runs)
tpr_matrix  <- matrix(NA, nrow = n_runs, ncol = length(fpr_grid))

for (i in seq_along(outer_folds)) {
  test_idx  <- outer_folds[[i]]
  X_tr      <- X_train[-test_idx,]
  Y_tr      <- Y_train[-test_idx]
  X_te      <- X_train[test_idx,]
  Y_te      <- Y_train[test_idx]
  
  tune_res <- tune.splsda(X_tr, Y_tr, ncomp = 5, validation = "Mfold", folds = 3, measure = "AUC",
                          test.keepX = seq(1, 100, 1), nrepeat = 20, progressBar = FALSE)
  ncomp <- tune_res$choice.ncomp$ncomp
  keepX <- tune_res$choice.keepX[[ncomp]]
  
  model <- mixOmics::splsda(X_tr, Y_tr, ncomp = ncomp, keepX = keepX)
  score <- predict(model, X_te)$predict[, 2, ncomp]
  roc_i <- roc(response = Y_te, predictor = score, quiet = TRUE)
  results[i] <- as.numeric(auc(roc_i))
  coords_i <- coords(roc_i, x = fpr_grid, input = "fpr", ret = "tpr", transpose = FALSE)
  tpr_matrix[i, ] <- as.numeric(unlist(coords_i))
}

mean_auc = mean(results)
paste0("Mean internal AUC: ", mean(results))
paste0("SD: ", sd(results))
boot_aucs <- replicate(10000, mean(sample(results, replace = TRUE)))
paste0("95% CI: ", quantile(boot_aucs, c(0.025, 0.975)))

plot_data <- data.frame(
  fpr      = fpr_grid,
  mean_tpr = colMeans(tpr_matrix),
  ci_lower = apply(tpr_matrix, 2, quantile, probs = 0.025),
  ci_upper = apply(tpr_matrix, 2, quantile, probs = 0.975)
)

tune_res <- tune.splsda(X_train, Y_train, ncomp = 5, validation = "Mfold", folds = 5, measure = "AUC", test.keepX = seq(1, 100, 1),
                        nrepeat = 20, progressBar = FALSE)
ncomp <- tune_res$choice.ncomp$ncomp
keepX <- tune_res$choice.keepX[[ncomp]]
model <- mixOmics::splsda(X_train, Y_train, ncomp = ncomp, keepX = keepX)
loadings <- model$loadings$X %>%
  as.data.frame() %>%
  arrange(abs(comp1))

train_cols <- colnames(model$X)
score <- predict(model, X_test)$predict[, 2, ncomp]
auc_swat <- as.numeric(roc(response = Y_test, predictor = score, quiet = TRUE)$auc)
paste0("Validation AUC: ", auc_swat)

roc_swat <- roc(response = Y_test, predictor = score, quiet = TRUE)
auc_swat <- as.numeric(auc(roc_swat))

coords_s <- coords(roc_swat, x = "all", ret = c("specificity", "sensitivity"), transpose = FALSE)
df_s <- data.frame(fpr = 1 - coords_s$specificity, tpr = coords_s$sensitivity)
interp_tpr <- approx(x = df_s$fpr, y = df_s$tpr, xout = fpr_grid, method = "linear", ties = mean)$y

plot_data_swat <- data.frame(fpr = fpr_grid, tpr = interp_tpr)
plot_int <- data.frame(fpr = plot_data$fpr, tpr = plot_data$mean_tpr)

col_int <- "#66C2A5"
col_swat <- "#FC8D62"

ggplot() +
  geom_ribbon(
    data = plot_data,
    aes(x = fpr, ymin = ci_lower, ymax = ci_upper),
    fill = col_int,
    alpha = 0.4
  ) +
  geom_line(data = plot_data, aes(x = fpr, y = mean_tpr, color = sprintf("Internal (AUC = %.3f)", mean_auc)), size = 1.5, lineend = "round") +
  geom_line(data = plot_data_swat, aes(x = fpr, y = tpr, color = sprintf("SWAT (AUC = %.3f)", auc_swat)), size = 1.5, linetype = "solid",
            lineend = "round") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray70", size = 1) +
  scale_x_continuous("False Positive Rate", labels = percent_format(accuracy = 1), breaks = seq(0, 1, 0.25), limits = c(0, 1)) +
  scale_y_continuous("True Positive Rate", labels = percent_format(accuracy = 1), breaks = seq(0, 1, 0.25), limits = c(0, 1)) +
  scale_color_manual(name = NULL,
                     values = setNames(c(col_int, col_swat), c(sprintf("Internal (AUC = %.3f)", mean_auc),
                                                               sprintf("SWAT (AUC = %.3f)", auc_swat)))) +
  labs(title = "ROC Curves: Internal vs. SWAT Validation", subtitle =
         sprintf("Mean internal AUC over %d folds  |  Validation AUC on held‑out SWAT = %.3f",  n_runs, auc_swat),
       caption  = paste0("Generated on ", format(Sys.Date(), "%B %d, %Y"))) +
  coord_fixed(ratio = 1) +
  theme_minimal(base_size = 14, base_family = "Helvetica") +
  theme(
    plot.title = element_text(face = "bold", size = 20, margin = margin(b = 5)),
    plot.subtitle = element_text(size = 14, margin = margin(b = 10)),
    plot.caption = element_text(size = 9, hjust = 0.5, color = "gray50"),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "gray20"),
    legend.position = NULL,
    legend.background = element_rect(fill = "transparent"),
    legend.key = element_rect(fill = "transparent"),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank())

# ------------------------------------------------------------------------------------------------------------------------ #

#### FIGURE S4G ####

set.seed(123)
clin <- dplyr::select(pamper_microbial, c(144:152))
data <- pamper_microbial[,-c(144:152)] %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column() %>%
  filter(rowname %in% c("glutarate (C5-DC)")) %>%
  column_to_rownames() %>%
  t() %>%
  as.data.frame() %>%
  cbind(clin) %>%
  filter(GROUP == "T0" & TBI == "Yes") %>%
  transmute(across(1), RESPONDER = factor(ifelse(RESPONDER == "Early-Nonsurvivors", "ENS", "Not_ENS")))

# Split into train/test
idx   <- createDataPartition(data$RESPONDER, p = 0.7, list = FALSE)
train <- data[idx, ]
test  <- data[-idx, ]

# Define CV with savePredictions to get per‐fold probs
train_control <- trainControl(
  method           = "repeatedcv",
  number           = 5,
  repeats          = 20,
  classProbs       = TRUE,
  summaryFunction  = twoClassSummary,
  savePredictions  = "all"
)

cv_model <- train(
  RESPONDER ~ .,
  data    = train,
  method  = "glm",
  family  = binomial,
  metric  = "ROC",
  trControl = train_control
)

# Extract per‐fold predictions
preds <- cv_model$pred %>%
  # make sure we know which ROC to compute
  mutate(Resample = as.character(Resample)) %>%
  group_by(Resample)

# common FPR grid
fpr_grid <- seq(0, 1, length.out = 101)

# for each Resample, compute ROC perf and interpolate TPR
roc_list <- preds %>%
  group_split(Resample) %>%
  map_df(function(df) {
    pr <- prediction(df$Not_ENS, df$obs)
    perf <- performance(pr, "tpr", "fpr")
    tpr_i <- approx(perf@x.values[[1]], perf@y.values[[1]], xout = fpr_grid)$y
    data.frame(Resample = df$Resample[1], 
               fpr = fpr_grid, 
               tpr = tpr_i)
  })

# summarize: mean and 95% CI at each fpr
plot_data <- roc_list %>%
  group_by(fpr) %>%
  summarise(
    mean_tpr = mean(tpr),
    ci_lower = quantile(tpr, 0.025),
    ci_upper = quantile(tpr, 0.975)
  )

# mean AUC and CI from the cv_model resamples
mean_auc <- mean(cv_model$resample$ROC)
ci_auc   <- t.test(cv_model$resample$ROC)$conf.int

mean_auc
ci_auc
auc_swat
# now the SWAT/test ROC
test_pr <- prediction(predict(cv_model, test, type = "prob")[, "Not_ENS"],
                      test$RESPONDER)
test_perf <- performance(test_pr, "tpr", "fpr")
plot_data_swat <- data.frame(
  fpr = test_perf@x.values[[1]],
  tpr = test_perf@y.values[[1]]
)
auc_swat <- performance(test_pr, "auc")@y.values[[1]]

# plotting
col_int <- "#66C2A5"
col_swat <- "#FC8D62"
n_runs <- length(unique(roc_list$Resample))

ggplot() +
  # ribbon for CI
  geom_ribbon(
    data = plot_data,
    aes(x = fpr, ymin = ci_lower, ymax = ci_upper),
    fill = col_int, alpha = 0.4
  ) +
  # mean internal ROC
  geom_line(
    data = plot_data,
    aes(x = fpr, y = mean_tpr,
        color = sprintf("Internal (AUC = %.3f)", mean_auc)),
    size = 1.5, lineend = "round"
  ) +
  # SWAT/test ROC
  geom_line(
    data = plot_data_swat,
    aes(x = fpr, y = tpr,
        color = sprintf("SWAT (AUC = %.3f)", auc_swat)),
    size = 1.5, lineend = "round"
  ) +
  # random‐guess line
  geom_abline(slope = 1, intercept = 0,
              linetype = "dashed", color = "gray70", size = 1) +
  # axes
  scale_x_continuous("False Positive Rate",
                     labels = percent_format(1),
                     breaks = seq(0, 1, 0.25),
                     limits = c(0, 1)) +
  scale_y_continuous("True Positive Rate",
                     labels = percent_format(1),
                     breaks = seq(0, 1, 0.25),
                     limits = c(0, 1)) +
  # manual legend colors
  scale_color_manual(
    name = NULL,
    values = setNames(
      c(col_int, col_swat),
      c(sprintf("Internal (AUC = %.3f)", mean_auc),
        sprintf("SWAT (AUC = %.3f)", auc_swat))
    )
  ) +
  labs(
    title    = "ROC Curves: Internal vs. SWAT Validation",
    subtitle = sprintf("Mean internal AUC over %d folds  |  Validation AUC on held-out SWAT = %.3f",
                       n_runs, auc_swat),
    caption  = sprintf("Mean internal AUC = %.3f  (95%% CI: %.3f–%.3f)\nGenerated on %s",
                       mean_auc, ci_auc[1], ci_auc[2],
                       format(Sys.Date(), "%B %d, %Y"))
  ) +
  coord_fixed(ratio = 1) +
  theme_minimal(base_size = 14, base_family = "Helvetica") +
  theme(
    plot.title    = element_text(face = "bold", size = 20, margin = margin(b = 5)),
    plot.subtitle = element_text(size = 14, margin = margin(b = 10)),
    plot.caption  = element_text(size = 9, hjust = 0.5, color = "gray50"),
    axis.title    = element_text(face = "bold"),
    axis.text     = element_text(color = "gray20"),
    legend.position = "right",
    legend.background = element_rect(fill = "transparent"),
    legend.key       = element_rect(fill = "transparent"),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  )
