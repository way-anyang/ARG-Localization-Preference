# Figure 2A
library(mgcv)
library(dplyr)
library(tidyr)
library(ggplot2)
library(readr)
library(randomForest)
library(xgboost)
library(rpart)
library(pROC)
library(MASS)
library(car)
library(broom)

clean_arg_name <- function(x) {
  gsub("[^[:alnum:]]", "", x)
}

fisher_data_safe <- read.table("ARG_fisher.txt",
                               header = FALSE, sep = "\t", stringsAsFactors = FALSE,
                               fill = TRUE, quote = "") %>%
  dplyr::select(ARG = V1, log_odds_char = V3) %>%
  dplyr::mutate(
    log_odds = ifelse(log_odds_char == "Inf", Inf,
                      ifelse(log_odds_char == "-Inf", -Inf,
                             as.numeric(log_odds_char))),
    clean_arg = clean_arg_name(ARG)
  ) %>%
  dplyr::mutate(
    conversion_ok = !is.na(log_odds) & (is.finite(log_odds) | is.infinite(log_odds))
  )

fisher_data <- fisher_data_safe %>%
  filter(conversion_ok) %>%
  dplyr::select(ARG, log_odds, clean_arg)

transfer_data <- read.table("transfer_results_updated.txt",
                            header = TRUE, sep = "\t", stringsAsFactors = FALSE) %>%
  dplyr::select(ARG = 1, 
                kb5_occurrance = 4,
                mindistance = 6) %>%
  dplyr::mutate(clean_arg = clean_arg_name(ARG))

arg_feature_data <- read.table("condon/ARG_feature.txt",
                               header = TRUE, sep = "\t", stringsAsFactors = FALSE) %>%
  dplyr::select(ARG = 1, GC_percent = 2, ENc = 3, CAI = 5, CAI_SD = 6) %>%
  dplyr::mutate(clean_arg = clean_arg_name(ARG))

ranking_data_raw <- read.table("ARG_ranking.txt",
                               header = TRUE, sep = "\t", stringsAsFactors = FALSE,
                               quote = "", fill = TRUE, na.strings = c("NA", "", " "))

ranking_data <- ranking_data_raw %>%
  dplyr::select(
    ARO_Term,
    Human_accessibility,
    Human_pathogenicity,
    Clinical_availability
  ) %>%
  dplyr::mutate(clean_arg = clean_arg_name(ARO_Term))

core_data <- fisher_data %>%
  inner_join(transfer_data, by = "clean_arg", suffix = c("", "_transfer")) %>%
  inner_join(arg_feature_data, by = "clean_arg", suffix = c("", "_feature")) %>%
  dplyr::select(clean_arg, log_odds, kb5_occurrance, mindistance, 
                GC_percent, ENc, CAI, CAI_SD) %>%
  filter(complete.cases(.))

full_data <- fisher_data %>%
  inner_join(transfer_data, by = "clean_arg", suffix = c("", "_transfer")) %>%
  inner_join(arg_feature_data, by = "clean_arg", suffix = c("", "_feature")) %>%
  inner_join(ranking_data, by = "clean_arg") %>%
  dplyr::select(clean_arg, log_odds, kb5_occurrance, mindistance, 
                GC_percent, ENc, CAI, CAI_SD, 
                Human_accessibility, Human_pathogenicity, Clinical_availability) %>%
  filter(complete.cases(.))

convert_to_binary <- function(data) {
  data$preference_binary <- ifelse(
    data$log_odds > 0 | data$log_odds == Inf, 
    0,  
    1 
  )
  return(data)
}

core_data <- convert_to_binary(core_data)
full_data <- convert_to_binary(full_data)

train_xgboost_model <- function(features, target, model_name) {
  set.seed(123)
  n <- nrow(features)
  train_size <- floor(0.8 * n)
  train_indices <- sample(seq_len(n), size = train_size)
  
  train_features <- features[train_indices, ]
  test_features <- features[-train_indices, ]
  train_target <- as.numeric(as.character(target[train_indices]))
  test_target <- as.numeric(as.character(target[-train_indices]))

  dtrain <- xgb.DMatrix(data = as.matrix(train_features), label = train_target)
  dtest <- xgb.DMatrix(data = as.matrix(test_features), label = test_target)
  
  xgb_params <- list(
    objective = "binary:logistic",
    eval_metric = "logloss",
    max_depth = 6,
    eta = 0.1
  )
  
  xgb_model <- xgb.train(params = xgb_params,
                         data = dtrain,
                         nrounds = 100,
                         verbose = 0)
  
  predictions <- predict(xgb_model, dtest)

  roc_obj <- roc(test_target, predictions)
  auc_value <- auc(roc_obj)
  cat("AUC:", round(auc_value, 3), "\n")

  importance <- xgb.importance(feature_names = colnames(features), model = xgb_model)
  importance_df <- data.frame(
    Variable = importance$Feature,
    Importance = importance$Gain
  )
  
  return(list(
    model = xgb_model,
    auc = auc_value,
    importance = importance_df,
    train_features = train_features,
    train_target = train_target,
    test_features = test_features,
    test_target = test_target
  ))
}

run_logistic_regression <- function(features, target) {
  means <- apply(features, 2, mean)
  sds <- apply(features, 2, sd)
  
  standardize <- function(x, var_name) {
    (x - means[var_name]) / sds[var_name]
  }
  
  standardized_data <- data.frame(preference = target)
  
  for (var in colnames(features)) {
    standardized_data[[paste0(var, "_z")]] <- standardize(features[[var]], var)
  }
  
  formula_str <- paste("preference ~", 
                       paste(paste0(colnames(features), "_z"), collapse = " + "))
  
  logit_model <- glm(as.formula(formula_str),
                     data = standardized_data,
                     family = binomial(link = "logit"))
  
  coefficients <- coef(logit_model)
  conf_intervals <- confint(logit_model)
  
  model_summary <- summary(logit_model)
  p_values <- model_summary$coefficients[, "Pr(>|z|)"]
  
  results <- data.frame(
    Variable = names(coefficients),
    beta = as.numeric(coefficients),
    ci_lower = as.numeric(conf_intervals[, 1]),
    ci_upper = as.numeric(conf_intervals[, 2]),
    p_value = as.numeric(p_values)
  )
  
  results$significance <- ""
  results$significance[results$p_value < 0.001] <- "***"
  results$significance[results$p_value < 0.01 & results$p_value >= 0.001] <- "**"
  results$significance[results$p_value < 0.05 & results$p_value >= 0.01] <- "*"
  results$significance[results$p_value >= 0.05] <- "ns"
  
  results <- results[results$Variable != "(Intercept)", ]
  
  results$Variable <- gsub("_z$", "", results$Variable)
  
  return(results)
}

core_features <- core_data %>% 
  dplyr::select(kb5_occurrance, mindistance, GC_percent, ENc, CAI, CAI_SD)

core_target <- as.factor(core_data$preference_binary)

core_xgb_result <- train_xgboost_model(core_features, core_target, "Core Model")

core_logit_result <- run_logistic_regression(
  core_xgb_result$train_features,
  core_xgb_result$train_target
)

core_final_result <- merge(core_logit_result, core_xgb_result$importance, 
                           by = "Variable", all.x = TRUE)
core_final_result$Model <- "Core Model"

full_features <- full_data %>% 
  dplyr::select(kb5_occurrance, mindistance, GC_percent, ENc, CAI, CAI_SD,
                Human_accessibility, Human_pathogenicity, Clinical_availability)

full_target <- as.factor(full_data$preference_binary)

full_xgb_result <- train_xgboost_model(full_features, full_target, "Full Model")

full_logit_result <- run_logistic_regression(
  full_xgb_result$train_features,
  full_xgb_result$train_target
)

full_final_result <- merge(full_logit_result, full_xgb_result$importance, 
                           by = "Variable", all.x = TRUE)
full_final_result$Model <- "Full Model"
all_results <- bind_rows(core_final_result, full_final_result)



# Figure 2B
variable_info <- data.frame(
  Original_Term = c("mindistance", "kb5_occurrance", "CAI", "CAI_SD", 
                    "GC_percent", "ENc", "Human_accessibility", 
                    "Human_pathogenicity", "Clinical_availability"),
  Final_Name = c("MGE Proximity", "Local MGE Density", "Expression Optimization",
                 "Cross-Host Expression Divergence", "GC Content", "Codon Bias Intensity",
                 "Human accessibility", "Human pathogenicity", "Clinical availability"),
  Category = c("Transfer Potential", "Transfer Potential", "Translational Adaptation",
               "Translational Adaptation", "Structural Sequence Signature", "Translational Adaptation",
               "Environmental Pressure", "Environmental Pressure", "Environmental Pressure"),
  Main_Category = c("Genetic Features", "Genetic Features", "Genetic Features",
                    "Genetic Features", "Genetic Features", "Genetic Features",
                    "Environmental Factors", "Environmental Factors", "Environmental Factors")
)

all_results <- merge(all_results, variable_info, 
                     by.x = "Variable", by.y = "Original_Term", all.x = TRUE)

all_results$Category <- factor(all_results$Category,
                               levels = c("Transfer Potential", 
                                          "Translational Adaptation", 
                                          "Structural Sequence Signature",
                                          "Environmental Pressure"))

all_results$Main_Category <- factor(all_results$Main_Category,
                                    levels = c("Genetic Features", "Environmental Factors"))

category_order <- list(
  "Transfer Potential" = c("MGE Proximity", "Local MGE Density"),
  "Translational Adaptation" = c("Expression Optimization", "Cross-Host Expression Divergence", "Codon Bias Intensity"),
  "Structural Sequence Signature" = c("GC Content"),
  "Environmental Pressure" = c("Human accessibility", "Human pathogenicity", "Clinical availability")
)

ordered_names <- unlist(category_order)
all_results$Final_Name <- factor(all_results$Final_Name, levels = rev(ordered_names))

all_results <- all_results %>%
  arrange(Category, Final_Name, Model) %>%
  group_by(Final_Name) %>%
  mutate(
    group_index = cur_group_id(),
    y_position = group_index * 3 - ifelse(Model == "Core Model", 1, 2)
  ) %>%
  ungroup()

category_centers <- all_results %>%
  group_by(Category) %>%
  summarize(
    y_min = min(y_position),
    y_max = max(y_position),
    y_center = (y_min + y_max) / 2
  )

main_category_centers <- all_results %>%
  group_by(Main_Category) %>%
  summarize(
    y_min = min(y_position),
    y_max = max(y_position),
    y_center = (y_min + y_max) / 2
  )
x_min <- min(all_results$ci_lower, na.rm = TRUE)
x_max <- max(all_results$ci_upper, na.rm = TRUE)
x_range <- x_max - x_min
variable_label_x <- x_min - 0.25 * x_range
category_label_x <- x_min - 0.45 * x_range
main_category_label_x <- x_min - 0.65 * x_range

p_forest <- ggplot(all_results, aes(x = beta, y = y_position)) +
  geom_rect(data = main_category_centers,
            aes(xmin = -Inf, xmax = Inf, 
                ymin = y_min - 0.5, ymax = y_max + 0.5),
            fill = c("#F8F9FA", "#FFFFFF"),
            alpha = 0.3, inherit.aes = FALSE) +
  geom_rect(data = category_centers,
            aes(xmin = -Inf, xmax = Inf, 
                ymin = y_min - 0.25, ymax = y_max + 0.25),
            fill = c("#E8F4F8", "#F5F0FF", "#FFF0F5", "#F0FFF4"),
            alpha = 0.4, inherit.aes = FALSE) +
  geom_vline(xintercept = 0, linetype = "dashed", 
             color = "#6C757D", size = 0.5, alpha = 0.6) +
  geom_errorbarh(aes(xmin = ci_lower, xmax = ci_upper, color = Model),
                 height = 0.15, size = 0.8, alpha = 0.8) +
  geom_point(aes(color = Model, size = Importance),
             shape = 19, alpha = 0.85) +
  geom_text(data = all_results[all_results$significance != "ns" & all_results$significance != "", ],
            aes(label = significance, 
                x = ci_upper + 0.03 * x_range,
                color = Model),
            size = 3.5, vjust = 0.5, hjust = 0,
            fontface = "bold", show.legend = FALSE) +
  geom_text(data = all_results %>% distinct(Final_Name, .keep_all = TRUE),
            aes(x = variable_label_x, y = y_position, label = Final_Name),
            hjust = 1, size = 3.8, fontface = "bold",
            color = "#212529", inherit.aes = FALSE) +
  geom_text(data = category_centers,
            aes(x = category_label_x, y = y_center, label = Category),
            hjust = 0.5, size = 4.0, fontface = "bold", angle = 90,
            color = "#343A40", inherit.aes = FALSE) +
  geom_text(data = main_category_centers,
            aes(x = main_category_label_x, y = y_center, label = Main_Category),
            hjust = 0.5, size = 4.2, fontface = "bold", angle = 90,
            color = "#2C3E50", inherit.aes = FALSE) +
  scale_color_manual(
    values = c("Core Model" = "#4E79A7", "Full Model" = "#F28E2B"),
    labels = c("Core Model", "Full Model")
  ) +
  scale_size_continuous(
    range = c(2, 10),
    guide = guide_legend(title = "XGBoost\nImportance")
  ) +
  scale_y_continuous(
    breaks = NULL,
    labels = NULL,
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  labs(
    title = "Multivariate Logistic Regression Forest Plot",
    subtitle = "Standardized coefficients with 95% confidence intervals",
    x = "Standardized Coefficient (β)",
    y = "",
    color = "Model"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0, face = "bold", size = 16, color = "#2C3E50"),
    plot.subtitle = element_text(hjust = 0, size = 11, color = "#7B8A8B"),
    axis.title.x = element_text(size = 12, face = "bold", color = "#2C3E50"),
    axis.text.x = element_text(size = 10, color = "#495057"),
    axis.text.y = element_blank(),
    axis.ticks.x = element_line(color = "#DEE2E6"),
    axis.ticks.y = element_blank(),
    axis.line.x = element_line(color = "#DEE2E6", size = 0.5),
    legend.position = "right",
    legend.key = element_rect(fill = "white"),
    legend.title = element_text(size = 10, face = "bold", color = "#2C3E50"),
    legend.text = element_text(size = 9, color = "#495057"),
    panel.grid.major.x = element_line(color = "#F1F3F4", size = 0.4),
    panel.grid.minor.x = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank(),
    panel.border = element_blank(),
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA)
  ) +
  coord_cartesian(
    xlim = c(main_category_label_x - 0.05 * x_range, x_max + 0.12 * x_range),
    clip = "off"
  )




# Figure 2C
library(dplyr)
library(ggplot2)
library(patchwork)
clean_arg_name <- function(x) {
  gsub("[^[:alnum:]]", "", x)
}
fisher_data_safe <- read.table("ARG_fisher.txt",
                               header = FALSE, sep = "\t", stringsAsFactors = FALSE,
                               fill = TRUE, quote = "") %>%
  dplyr::select(ARG = V1, log_odds_char = V3) %>%
  dplyr::mutate(
    log_odds = ifelse(log_odds_char == "Inf", Inf,
                      ifelse(log_odds_char == "-Inf", -Inf,
                             as.numeric(log_odds_char))),
    clean_arg = clean_arg_name(ARG)
  ) %>%
  dplyr::mutate(
    conversion_ok = !is.na(log_odds) & (is.finite(log_odds) | is.infinite(log_odds))
  )

fisher_data <- fisher_data_safe %>%
  filter(conversion_ok) %>%
  filter(is.finite(log_odds)) %>%
  dplyr::select(ARG, log_odds, clean_arg)

transfer_data <- read.table("transfer_results_updated.txt",
                            header = TRUE, sep = "\t", stringsAsFactors = FALSE) %>%
  dplyr::select(ARG = 1, 
                kb5_occurrance = 4,
                mindistance = 6) %>%
  dplyr::mutate(clean_arg = clean_arg_name(ARG))

arg_feature_data <- read.table("condon/ARG_feature.txt",
                               header = TRUE, sep = "\t", stringsAsFactors = FALSE) %>%
  dplyr::select(ARG = 1, GC_percent = 2, ENc = 3, CAI = 5, CAI_SD = 6) %>%
  dplyr::mutate(clean_arg = clean_arg_name(ARG))

ranking_data_raw <- read.table("ARG_ranking.txt",
                               header = TRUE, sep = "\t", stringsAsFactors = FALSE,
                               quote = "", fill = TRUE, na.strings = c("NA", "", " "))

ranking_data <- ranking_data_raw %>%
  dplyr::select(
    ARO_Term,
    Human_accessibility,
    Human_pathogenicity,
    Clinical_availability
  ) %>%
  dplyr::mutate(clean_arg = clean_arg_name(ARO_Term))

full_data <- fisher_data %>%
  inner_join(transfer_data, by = "clean_arg", suffix = c("", "_transfer")) %>%
  inner_join(arg_feature_data, by = "clean_arg", suffix = c("", "_feature")) %>%
  inner_join(ranking_data, by = "clean_arg") %>%
  dplyr::select(clean_arg, log_odds, kb5_occurrance, mindistance, 
                GC_percent, ENc, CAI, CAI_SD, 
                Human_accessibility, Human_pathogenicity, Clinical_availability) %>%
  filter(complete.cases(.)) %>%
  mutate(neg_log_odds = -log_odds)

var_mapping <- data.frame(
  Original_Term = c("mindistance", "kb5_occurrance", "CAI", "CAI_SD", 
                    "GC_percent", "ENc", "Human_accessibility", 
                    "Human_pathogenicity", "Clinical_availability"),
  Final_Name = c("MGE Proximity", "Local MGE Density", "Expression Optimization",
                 "Cross-Host Expression Divergence", "GC Content", "Codon Bias Intensity",
                 "Human accessibility", "Human pathogenicity", "Clinical availability")
)

create_scatter_plot <- function(data, x_var, x_label, y_label = "Plasmid Preference") {
  p <- ggplot(data, aes_string(x = x_var, y = "neg_log_odds")) +
    geom_point(alpha = 0.6, size = 1.5, color = "grey70") +
    geom_smooth(method = "lm", formula = y ~ x,  
                color = "#D55E00", linewidth = 1.2,  
                fill = "#D55E00", alpha = 0.3) +
    labs(x = x_label, y = y_label) +
    theme_minimal(base_size = 11) +
    theme(
      panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
      panel.background = element_rect(fill = "white"),
      plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
      axis.title = element_text(size = 11),
      axis.text = element_text(size = 10),
      plot.margin = unit(c(0.3, 0.3, 0.3, 0.3), "cm")
    )
  return(p)

p1 <- create_scatter_plot(full_data, "kb5_occurrance", "Local MGE Density")
p2 <- create_scatter_plot(full_data, "mindistance", "MGE Proximity")
p3 <- create_scatter_plot(full_data, "GC_percent", "GC Content")
p4 <- create_scatter_plot(full_data, "ENc", "Codon Bias Intensity")
p5 <- create_scatter_plot(full_data, "CAI", "Expression Optimization")
p6 <- create_scatter_plot(full_data, "CAI_SD", "Cross-Host Expression Divergence")
p7 <- create_scatter_plot(full_data, "Human_accessibility", "Human accessibility")
p8 <- create_scatter_plot(
  data = full_data %>% 
    filter(!(Human_pathogenicity <= 0.25 & neg_log_odds > 2 |  
               Human_pathogenicity >= 0.8 & neg_log_odds < -1)), 
  x_var = "Human_pathogenicity",
  x_label = "Human pathogenicity"
)
p9 <- create_scatter_plot(full_data, "Clinical_availability", "Clinical availability")
combined_plot <- (p1 + p2 + p3) /
  (p4 + p5 + p6) /
  (p7 + p8 + p9) +
  plot_annotation(
    theme = theme(
      plot.background = element_rect(fill = "white", color = NA)
    )
  )

gam_data <- full_data %>%
  mutate(
    across(c(kb5_occurrance, mindistance, GC_percent, ENc, CAI, CAI_SD,
             Human_accessibility, Human_pathogenicity, Clinical_availability),
           as.numeric)
  ) %>%
  filter(complete.cases(.)) %>%
  rename(
    log_odds = log_odds
  )
gam_model <- gam(log_odds ~ s(kb5_occurrance, k = 10) + 
                   s(mindistance, k = 25) + 
                   s(GC_percent, k = 10) + 
                   s(ENc, k = 10) + 
                   s(CAI, k = 10) + 
                   s(CAI_SD, k = 20) + 
                   s(Human_accessibility, k = 10) + 
                   s(Human_pathogenicity, k = 10) + 
                   s(Clinical_availability, k = 10),
                 data = gam_data,
                 method = "REML")

lm_patho <- lm(log_odds ~ Human_pathogenicity, data = gam_data)
summary(lm_patho)

lm_clinic <- lm(log_odds ~ Clinical_availability, data = gam_data)
summary(lm_clinic)





# Figure 2D
library(RColorBrewer)
library(ggplot2)
library(dplyr)
library(patchwork)

kb5_value <- quantile(gam_data$kb5_occurrance, 0.5)  
mindistance_value <- quantile(gam_data$mindistance, 0.76)  
cai_range <- seq(min(gam_data$CAI), max(gam_data$CAI), length.out = 50)
cai_sd_range <- seq(min(gam_data$CAI_SD), max(gam_data$CAI_SD), length.out = 50)

grid_data_cai <- expand.grid(
  CAI = cai_range,
  CAI_SD = cai_sd_range,
  kb5_occurrance = kb5_value ,
  mindistance = mindistance_value,
  GC_percent = median(gam_data$GC_percent),
  ENc = median(gam_data$ENc),
  Human_accessibility = median(gam_data$Human_accessibility),
  Human_pathogenicity = median(gam_data$Human_pathogenicity),
  Clinical_availability = median(gam_data$Clinical_availability)
)

grid_data_cai$yhat <- predict(gam_model, newdata = grid_data_cai)
interaction_pdp_cai <- grid_data_cai

merged_data_finite_cai <- gam_data %>%
  filter(
    CAI >= min(cai_range) & CAI <= max(cai_range),
    CAI_SD >= min(cai_sd_range) & CAI_SD <= max(cai_sd_range)
  )

mindistance_range <- seq(min(gam_data$mindistance), max(gam_data$mindistance), length.out = 50)
kb5_range <- seq(min(gam_data$kb5_occurrance), max(gam_data$kb5_occurrance), length.out = 50)

grid_data_mindistance <- expand.grid(
  mindistance = mindistance_range,
  kb5_occurrance = kb5_range,
  CAI = median(gam_data$CAI),
  CAI_SD = median(gam_data$CAI_SD),
  GC_percent = median(gam_data$GC_percent),
  ENc = median(gam_data$ENc),
  Human_accessibility = median(gam_data$Human_accessibility),
  Human_pathogenicity = median(gam_data$Human_pathogenicity),
  Clinical_availability = median(gam_data$Clinical_availability)
)

grid_data_mindistance$yhat <- predict(gam_model, newdata = grid_data_mindistance)
interaction_pdp_mindistance <- grid_data_mindistance

merged_data_finite_mindistance <- gam_data %>%
  filter(
    mindistance >= min(mindistance_range) & mindistance <= max(mindistance_range),
    kb5_occurrance >= min(kb5_range) & kb5_occurrance <= max(kb5_range)
  )

all_yhat <- c(interaction_pdp_mindistance$yhat, interaction_pdp_cai$yhat)
color_limits <- range(all_yhat)

p_left <- ggplot(interaction_pdp_mindistance, aes(x = mindistance, y = kb5_occurrance)) +
  geom_raster(aes(fill = yhat), interpolate = TRUE) +
  geom_contour(
    aes(z = yhat),
    color = "#34495E",
    size = 0.4,
    alpha = 0.8,
    bins = 12
  ) +
  geom_point(
    data = merged_data_finite_mindistance,
    aes(x = mindistance, y = kb5_occurrance, color = log_odds),  
    shape = 16, 
    size = 1.2,
    alpha = 1
  ) +
  scale_fill_gradientn(
    colours = c("#046b38", "#58b668", "#ccea9c", "#fef2d6", "#fbd18b", "#f7a049"),
    name = "Predicted\nlog odds",
    limits = color_limits,
    guide = "none"  
  ) +
  scale_color_gradientn(
    colours = c("#154778", "#5fa9d1", "#92c5deff",  "#c8ebf6", "#fddbc7ff", "#f4a582ff", "#d6604dff", "#b2182bff"),
    name = "Observed\nlog odds",
    limits = range(c(merged_data_finite_mindistance$log_odds, 
                     merged_data_finite_cai$log_odds), 
                   na.rm = TRUE),
    guide = "none" 
  ) +
  labs(
    x = "Minimum Distance",
    y = "5kb Occurrence"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_blank(),
    axis.title = element_text(
      face = "bold",
      size = 10,
      color = "#2C3E50"
    ),
    axis.text = element_text(
      size = 8,
      color = "#7F8C8D"
    ),
    panel.grid.major = element_line(color = "#ECF0F1", size = 0.2),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(fill = NA, color = "#BDC3C7", size = 0.6),
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA)
  )

p_right <- ggplot(interaction_pdp_cai, aes(x = CAI, y = CAI_SD)) +
  geom_raster(aes(fill = yhat), interpolate = TRUE) +
  geom_contour(
    aes(z = yhat),
    color = "#34495E",
    size = 0.4,
    alpha = 0.8,
    bins = 12
  ) +
  geom_point(
    data = merged_data_finite_cai,
    aes(x = CAI, y = CAI_SD, color = log_odds),  
    shape = 16, 
    size = 1.2,
    alpha = 1
  ) +
  scale_fill_gradientn(
    colours = c("#2E8B57", "#58b668", "#ccea9c", "#fef2d6", "#fbd18b", "#f7a049"),
    name = "Predicted\nlog odds",
    limits = color_limits,
    guide = "none"  
  ) +
  scale_color_gradientn( 
    colours = c("#154778", "#5fa9d1", "#92c5deff",  "#c8ebf6", "#fddbc7ff", "#f4a582ff", "#d6604dff", "#b2182bff"),
    name = "Observed\nlog odds",
    limits = range(c(merged_data_finite_mindistance$log_odds, 
                     merged_data_finite_cai$log_odds), 
                   na.rm = TRUE)
  ) +
  labs(
    x = "Codon Adaptation Index",
    y = "CAI Standard Deviation"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_blank(),
    axis.title = element_text(
      face = "bold",
      size = 10,
      color = "#2C3E50"
    ),
    axis.text = element_text(
      size = 8,
      color = "#7F8C8D"
    ),
    panel.grid.major = element_line(color = "#ECF0F1", size = 0.2),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(fill = NA, color = "#BDC3C7", size = 0.6),
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    legend.position = "right",
    legend.title = element_text(
      face = "bold",
      size = 9,
      color = "#2C3E50",
      hjust = 0.5
    ),
    legend.text = element_text(size = 7, color = "#7F8C8D"),
    legend.key.height = unit(1.5, "cm"),
    legend.key.width = unit(0.4, "cm")
  )

p_legend_fill <- ggplot(interaction_pdp_cai, aes(x = CAI, y = CAI_SD, fill = yhat)) +
  geom_raster() +
  scale_fill_gradientn(
    colours = c("#2E8B57", "#58b668", "#ccea9c", "#fef2d6", "#fbd18b", "#f7a049"),
    name = "Predicted\nlog odds",
    limits = color_limits
  ) +
  theme_minimal() +
  theme(
    legend.position = "right",
    legend.title = element_text(
      face = "bold",
      size = 9,
      color = "#2C3E50",
      hjust = 0.5
    ),
    legend.text = element_text(size = 7, color = "#7F8C8D"),
    legend.key.height = unit(1.5, "cm"),
    legend.key.width = unit(0.4, "cm"),
    axis.text = element_blank(),
    axis.title = element_blank(),
    panel.grid = element_blank()
  )

final_plot <- (p_left | p_right | p_legend_fill) + 
  plot_layout(widths = c(4, 4, 1))
}

