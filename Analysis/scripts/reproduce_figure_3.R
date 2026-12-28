#!/usr/bin/env Rscript

# Reproduce ICCP 2024 poster Figure 3 and extend the predictor-distribution
# panels to include UROD and FECH. ROC calibration remains HMBS-only because
# in_vitro_HMBS_activity is the experimental reference outcome.

required_packages <- c("cowplot", "dplyr", "ggplot2", "pROC", "tidyr")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
  stop(
    "Install the required R packages first: ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

suppressPackageStartupMessages({
  library(cowplot)
  library(dplyr)
  library(ggplot2)
  library(pROC)
  library(tidyr)
})

find_analysis_dir <- function() {
  # Rscript supplies --file, while source() records the current source file.
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  source_files <- Filter(
    Negate(is.null),
    lapply(sys.frames(), function(frame) frame$ofile)
  )

  starting_points <- getwd()

  # This also works when the script is executed selection-by-selection in
  # RStudio, where source() metadata and the Rscript --file argument are absent.
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    active_document <- tryCatch(
      rstudioapi::getActiveDocumentContext()$path,
      error = function(...) ""
    )
    active_project <- tryCatch(
      rstudioapi::getActiveProject(),
      error = function(...) NULL
    )
    if (nzchar(active_document)) {
      starting_points <- c(starting_points, dirname(active_document))
    }
    if (!is.null(active_project) && nzchar(active_project)) {
      starting_points <- c(starting_points, active_project)
    }
  }

  # Optional explicit override for other interactive environments:
  # Sys.setenv(PORPHYRIA_ANALYSIS_DIR = "C:/path/to/Porphyria-genetics/Analysis")
  configured_analysis_dir <- Sys.getenv("PORPHYRIA_ANALYSIS_DIR", unset = "")
  if (nzchar(configured_analysis_dir)) {
    starting_points <- c(starting_points, configured_analysis_dir)
  }
  if (length(file_arg)) {
    starting_points <- c(
      starting_points,
      dirname(normalizePath(sub("^--file=", "", file_arg[[1]]), mustWork = TRUE))
    )
  }
  if (length(source_files)) {
    starting_points <- c(
      starting_points,
      dirname(normalizePath(tail(source_files, 1)[[1]], mustWork = TRUE))
    )
  }

  candidates <- character()
  for (start in unique(starting_points)) {
    current <- normalizePath(start, mustWork = TRUE)
    repeat {
      candidates <- c(candidates, current, file.path(current, "Analysis"))
      parent <- dirname(current)
      if (identical(parent, current)) break
      current <- parent
    }
  }

  candidates <- unique(candidates)
  expected_script <- file.path("scripts", "reproduce_figure_3.R")
  matches <- candidates[file.exists(file.path(candidates, expected_script))]
  if (!length(matches)) {
    stop(
      "Could not locate the Analysis directory. Use source() on the complete ",
      "script, open the Porphyria-genetics RStudio project, or set ",
      "PORPHYRIA_ANALYSIS_DIR before running selected lines.",
      call. = FALSE
    )
  }
  normalizePath(matches[[1]], mustWork = TRUE)
}

analysis_dir <- find_analysis_dir()

input_file <- file.path(
  analysis_dir,
  "data", "source",
  "Scores_ANNOVAR_2025_MASTER_WvL_functional_UROD_FECH.csv"
)
figure_dir <- file.path(analysis_dir, "outputs", "figures")
table_dir <- file.path(analysis_dir, "outputs", "tables")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(input_file)) {
  stop("Input file not found: ", input_file, call. = FALSE)
}

predictors_all <- c(
  "PP2", "SIFT", "Consurf", "MA", "PROVEAN", "FATHMM", "REVEL", "CADD",
  "AlphaMissense_score", "BayesDel_addAF_score_0.07"
)
predictors_five <- c(
  "AlphaMissense_score", "BayesDel_addAF_score_0.07", "MA", "REVEL", "SIFT"
)
gene_levels <- c("HMBS", "PPOX", "CPOX", "UROD", "FECH")

default_cutoffs <- c(
  AlphaMissense_score = 0.5,
  BayesDel_addAF_score_0.07 = 0.07,
  MA = 3.5,
  REVEL = 0.7,
  SIFT = 0.05
)
optimized_cutoffs <- c(
  AlphaMissense_score = 0.76,
  BayesDel_addAF_score_0.07 = 0.44,
  MA = 2.54,
  REVEL = 0.9,
  SIFT = 0.03
)
pas_thresholds <- c(
  PP2 = 0.908,
  SIFT = 0.05,
  Consurf = 7,
  MA = 3.5,
  PROVEAN = -2.5,
  FATHMM = -2.0,
  REVEL = 0.7,
  CADD = 25,
  AlphaMissense_score = 0.5,
  BayesDel_addAF_score_0.07 = 0.07
)

data <- read.csv(input_file, check.names = FALSE, stringsAsFactors = FALSE) %>%
  filter(Func.refGeneWithVer == "exonic", Gene %in% gene_levels) %>%
  mutate(
    across(all_of(predictors_all), as.numeric),
    Gene = factor(Gene, levels = gene_levels),
    Activity = factor(
      in_vitro_HMBS_activity,
      levels = c("Impaired", "WT"),
      labels = c("Impaired", "Normal")
    )
  )

pass_matrix <- cbind(
  PP2 = data$PP2 > pas_thresholds[["PP2"]],
  SIFT = data$SIFT <= pas_thresholds[["SIFT"]],
  Consurf = data$Consurf >= pas_thresholds[["Consurf"]],
  MA = data$MA > pas_thresholds[["MA"]],
  PROVEAN = data$PROVEAN <= pas_thresholds[["PROVEAN"]],
  FATHMM = data$FATHMM <= pas_thresholds[["FATHMM"]],
  REVEL = data$REVEL > pas_thresholds[["REVEL"]],
  CADD = data$CADD >= pas_thresholds[["CADD"]],
  AlphaMissense_score = data$AlphaMissense_score > pas_thresholds[["AlphaMissense_score"]],
  BayesDel_addAF_score_0.07 =
    data$BayesDel_addAF_score_0.07 > pas_thresholds[["BayesDel_addAF_score_0.07"]]
)
valid_predictors <- rowSums(!is.na(data[predictors_all]))
data$PAS <- ifelse(
  valid_predictors > 0,
  rowSums(pass_matrix, na.rm = TRUE) / valid_predictors * 100,
  NA_real_
)

data$Functional <- case_when(
  data$in_vitro_HMBS_activity == "WT" ~ 0,
  data$in_vitro_HMBS_activity == "Impaired" ~ 1,
  TRUE ~ NA_real_
)
hmbs <- data %>% filter(Gene == "HMBS", !is.na(Functional))

roc_labels <- c(
  PP2 = "PP2", SIFT = "SIFT", Consurf = "CONSURF", MA = "MA",
  PROVEAN = "Provean", FATHMM = "FATHMM", REVEL = "REVEL", CADD = "CADD",
  AlphaMissense_score = "Alpha missense",
  BayesDel_addAF_score_0.07 = "BayesDel", PAS = "PAS"
)
roc_colours <- c(
  PP2 = "#355C9A", SIFT = "#8C2D91", Consurf = "#56B4E9", MA = "#E69F00",
  PROVEAN = "#CC79A7", FATHMM = "#8C564B", REVEL = "#D55E00", CADD = "#00A6D6",
  AlphaMissense_score = "#0072B2", BayesDel_addAF_score_0.07 = "#009E73",
  PAS = "#111111"
)

roc_predictors <- c(predictors_all, "PAS")
roc_objects <- lapply(roc_predictors, function(predictor) {
  complete <- !is.na(hmbs[[predictor]])
  pROC::roc(
    response = hmbs$Functional[complete],
    predictor = hmbs[[predictor]][complete],
    levels = c(0, 1),
    direction = "auto",
    quiet = TRUE
  )
})
names(roc_objects) <- roc_predictors

roc_data <- bind_rows(lapply(names(roc_objects), function(predictor) {
  object <- roc_objects[[predictor]]
  tibble(
    predictor = predictor,
    false_positive_rate = 1 - object$specificities,
    true_positive_rate = object$sensitivities
  )
})) %>%
  arrange(predictor, false_positive_rate, true_positive_rate)
auc_table <- tibble(
  predictor = roc_predictors,
  label = unname(roc_labels[roc_predictors]),
  auc = vapply(roc_objects, function(x) as.numeric(pROC::auc(x)), numeric(1)),
  n = vapply(roc_objects, function(x) length(x$response), integer(1))
) %>% arrange(desc(auc))

panel_a <- ggplot(
  roc_data,
  aes(false_positive_rate, true_positive_rate, colour = predictor)
) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey75") +
  # Connected lines match the original poster. Sorting the pROC coordinates
  # above is essential: pROC returns them in decreasing-specificity order,
  # which otherwise creates downward "stalactite" artefacts in ggplot.
  geom_line(linewidth = 0.65) +
  scale_colour_manual(
    values = roc_colours,
    breaks = auc_table$predictor,
    labels = sprintf("%-14s %.3f", auc_table$label, auc_table$auc)
  ) +
  coord_equal() +
  labs(
    x = "False Positive Rate", y = "True Positive Rate",
    colour = "Predictor       AUC"
  ) +
  theme_classic(base_size = 9) +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.98, 0.02),
    legend.justification = c(1, 0),
    legend.background = element_rect(fill = "white", colour = "grey70"),
    legend.key.height = grid::unit(3.2, "mm"),
    legend.text = element_text(family = "mono", size = 6.5)
  )

long_data <- data %>%
  select(Gene, Activity, all_of(predictors_five)) %>%
  pivot_longer(
    cols = all_of(predictors_five),
    names_to = "Predictor",
    values_to = "Score"
  )

medians <- long_data %>%
  group_by(Gene, Predictor) %>%
  summarise(Median = median(Score, na.rm = TRUE), .groups = "drop")

activity_colours <- c(Impaired = "#E9967A", Normal = "#57C7B6")
gene_fills <- c(
  HMBS = "#73BFA6", PPOX = "#A5D7A7", CPOX = "#91A3D8",
  UROD = "#D6B1DF", FECH = "#E6A6A1"
)
predictor_titles <- c(
  AlphaMissense_score = "Alpha missense",
  BayesDel_addAF_score_0.07 = "BayesDel",
  MA = "MA", REVEL = "REVEL", SIFT = "SIFT"
)

make_distribution_panel <- function(predictor) {
  plot_data <- long_data %>% filter(Predictor == predictor)
  plot_medians <- medians %>% filter(Predictor == predictor)
  ggplot(plot_data, aes(Gene, Score)) +
    geom_violin(
      aes(fill = Gene), trim = FALSE, alpha = 0.45, colour = NA,
      na.rm = TRUE, show.legend = FALSE
    ) +
    geom_jitter(
      aes(colour = Activity), width = 0.16, height = 0,
      size = 0.65, alpha = 0.65, na.rm = TRUE
    ) +
    geom_hline(
      yintercept = default_cutoffs[[predictor]],
      colour = "#3366CC", linewidth = 0.55
    ) +
    geom_hline(
      yintercept = optimized_cutoffs[[predictor]],
      colour = "#D62728", linewidth = 0.55, linetype = "dashed"
    ) +
    geom_crossbar(
      data = plot_medians,
      aes(x = Gene, y = Median, ymin = Median, ymax = Median),
      width = 0.55, colour = "black", linewidth = 0.35,
      inherit.aes = FALSE
    ) +
    scale_fill_manual(values = gene_fills, drop = FALSE) +
    scale_colour_manual(
      values = activity_colours,
      na.value = "grey72",
      breaks = c("Impaired", "Normal"),
      drop = FALSE
    ) +
    labs(title = predictor_titles[[predictor]], x = NULL, y = "Score", colour = "HMBS activity") +
    theme_classic(base_size = 8) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 9),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 6.5),
      legend.position = "none"
    )
}

distribution_panels <- lapply(predictors_five, make_distribution_panel)

make_passes <- function(dataset, cutoffs, suffix) {
  dataset %>% mutate(
    !!paste0("AM_", suffix) := as.integer(AlphaMissense_score > cutoffs[["AlphaMissense_score"]]),
    !!paste0("BayesDel_", suffix) := as.integer(BayesDel_addAF_score_0.07 > cutoffs[["BayesDel_addAF_score_0.07"]]),
    !!paste0("MA_", suffix) := as.integer(MA > cutoffs[["MA"]]),
    !!paste0("REVEL_", suffix) := as.integer(REVEL > cutoffs[["REVEL"]]),
    !!paste0("SIFT_", suffix) := as.integer(SIFT <= cutoffs[["SIFT"]])
  )
}

model_data <- hmbs %>%
  select(Functional, all_of(predictors_five)) %>%
  filter(if_all(everything(), ~ !is.na(.x))) %>%
  make_passes(default_cutoffs, "default") %>%
  make_passes(optimized_cutoffs, "optimized")

default_model <- glm(
  Functional ~ AM_default + BayesDel_default + MA_default + REVEL_default + SIFT_default,
  data = model_data, family = binomial()
)
optimized_model <- glm(
  Functional ~ AM_optimized + BayesDel_optimized + MA_optimized + REVEL_optimized + SIFT_optimized,
  data = model_data, family = binomial()
)
default_roc <- pROC::roc(
  model_data$Functional, predict(default_model, type = "response"),
  levels = c(0, 1), direction = "auto", quiet = TRUE
)
optimized_roc <- pROC::roc(
  model_data$Functional, predict(optimized_model, type = "response"),
  levels = c(0, 1), direction = "auto", quiet = TRUE
)
delong <- pROC::roc.test(default_roc, optimized_roc, method = "delong", paired = TRUE)

comparison_data <- bind_rows(
  tibble(
    model = "Default",
    false_positive_rate = 1 - default_roc$specificities,
    true_positive_rate = default_roc$sensitivities
  ),
  tibble(
    model = "Adjusted",
    false_positive_rate = 1 - optimized_roc$specificities,
    true_positive_rate = optimized_roc$sensitivities
  )
) %>%
  arrange(model, false_positive_rate, true_positive_rate)
comparison_auc <- c(
  Default = as.numeric(pROC::auc(default_roc)),
  Adjusted = as.numeric(pROC::auc(optimized_roc))
)
comparison_labels <- sprintf(
  "%s (AUC: %.3f)", names(comparison_auc), comparison_auc
)

panel_g <- ggplot(
  comparison_data,
  aes(false_positive_rate, true_positive_rate, colour = model)
) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey75") +
  geom_line(linewidth = 0.8) +
  scale_colour_manual(
    values = c(Default = "#3366CC", Adjusted = "#D62728"),
    breaks = names(comparison_auc),
    labels = comparison_labels
  ) +
  annotate(
    "text", x = 0.98, y = 0.08,
    label = sprintf("DeLong p = %.3f", delong$p.value),
    hjust = 1, size = 2.6
  ) +
  coord_equal() +
  labs(x = "False Positive Rate", y = "True Positive Rate", colour = NULL) +
  theme_classic(base_size = 8) +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.98, 0.02),
    legend.justification = c(1, 0),
    legend.background = element_rect(fill = "white", colour = "grey70"),
    legend.text = element_text(size = 6.5)
  )

right_grid <- cowplot::plot_grid(
  distribution_panels[[1]], distribution_panels[[2]], distribution_panels[[3]],
  distribution_panels[[4]], distribution_panels[[5]], panel_g,
  labels = c("B", "C", "D", "E", "F", "G"),
  ncol = 3, align = "hv"
)
figure_3 <- cowplot::plot_grid(
  panel_a, right_grid,
  labels = c("A", ""),
  nrow = 1, rel_widths = c(0.95, 2.05), align = "h"
)

png_file <- file.path(figure_dir, "figure_3_updated_UROD_FECH.png")
pdf_file <- file.path(figure_dir, "figure_3_updated_UROD_FECH.pdf")
ggsave(png_file, figure_3, width = 14, height = 6.2, dpi = 300, bg = "white")
ggsave(pdf_file, figure_3, width = 14, height = 6.2, device = grDevices::cairo_pdf)

write.csv(auc_table, file.path(table_dir, "figure_3_predictor_auc.csv"), row.names = FALSE)
write.csv(
  medians %>% arrange(Predictor, Gene),
  file.path(table_dir, "figure_3_predictor_medians.csv"),
  row.names = FALSE
)
write.csv(
  tibble(
    model = names(comparison_auc),
    auc = unname(comparison_auc),
    n = nrow(model_data),
    delong_p_value = delong$p.value
  ),
  file.path(table_dir, "figure_3_consensus_roc.csv"),
  row.names = FALSE
)

message("Wrote: ", png_file)
message("Wrote: ", pdf_file)
message("HMBS functional observations used for panel A: ", nrow(hmbs))
message("Complete HMBS observations used for panel G: ", nrow(model_data))
