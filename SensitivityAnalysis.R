# =============================================================================
# Sensitivity Analysis Visualization with Replicates
#
# Purpose: Analyze and visualize FSPM sensitivity analysis results across
#          multiple replicates. Loads baseline and variation simulation outputs,
#          computes per-replicate sensitivity indices, summarises mean sensitivity
#          with standard errors, and produces tornado plots for cereal and legume
#          parameter species.
#
# Inputs:  Tab-delimited field data files (data_field.txt, data_field_1.txt, ...)
#          and variation_info.json files produced by the sensitivity analysis
#          pipeline (sensitivity_analysis.jl).
#
# Outputs: Combined tornado plot saved as PNG.
# =============================================================================

library(tidyverse)
library(readr)
library(jsonlite)
library(ggplot2)
library(RColorBrewer)
library(patchwork)


# === Configuration ===

# Set working directory
#setwd(".")

colour_vector <- c(
  "#E69F00", # orange
  "#56B4E9", # sky blue
  "#009E73", # bluish green
  "#CC79A7", # reddish purple
  "#D55E00", # vermillion
  "#0072B2", # blue
  "#000000", # black
  "#F0E442"  # yellow
)

sensitivity_results_path <- "./sensitivity_results/"
rep_suffixes <- c("", "_1", "_2")  # Pattern: data_field, data_field_1, data_field_2


# === Helper Functions ===

# Helper to load multiple files for replicates
load_replicates <- function(data_path, file_prefix = "data_field", rep_suffixes = c("", "_1", "_2")) {
  all_reps <- list()
  replicate_id <- 1

  for (suffix in rep_suffixes) {
    file_path <- file.path(data_path, paste0(file_prefix, suffix, ".txt"))
    if (file.exists(file_path)) {
      df <- read_delim(file_path, delim = "\t", show_col_types = FALSE, col_types = cols()) %>%
        mutate(replicate = replicate_id)
      all_reps[[length(all_reps) + 1]] <- df
      replicate_id <- replicate_id + 1
    }
  }

  if (length(all_reps) == 0) {
    return(NULL)
  }

  bind_rows(all_reps)
}


# === Data Loading ===

# Load and process field data from multiple replicates
load_field_data_replicates <- function(data_path, rep_suffixes = c("", "_1", "_2")) {
  replicate_data <- load_replicates(data_path, "data_field", rep_suffixes)

  if (is.null(replicate_data) || nrow(replicate_data) == 0) {
    warning(paste("No replicate data found in:", data_path))
    return(NULL)
  }

  tryCatch({
    # Get final time point for each replicate
    final_data <- replicate_data %>%
      group_by(replicate) %>%
      filter(time == max(time, na.rm = TRUE)) %>%
      ungroup()

    # Select metrics to track
    metrics_to_track <- c("replicate", "species", "above_ground_biomass", "biomass",
                          "LAI", "yield", "plant_height")
    available_metrics <- intersect(metrics_to_track, names(final_data))
    final_data <- final_data[, available_metrics]

    # Transform to wide format with species-specific columns
    if ("species" %in% names(final_data)) {
      species_labels <- c("1" = "cereal", "2" = "legume")

      final_data_wide <- final_data %>%
        mutate(species_name = recode(as.character(species), !!!species_labels)) %>%
        dplyr::select(-species) %>%
        pivot_longer(cols = -c(replicate, species_name), names_to = "metric", values_to = "value") %>%
        mutate(metric_species = paste(metric, species_name, sep = "_")) %>%
        dplyr::select(replicate, metric = metric_species, value)

      return(final_data_wide)
    }
    return(NULL)
  }, error = function(e) {
    warning(paste("Error processing replicate data from", data_path, ":", e$message))
    return(NULL)
  })
}

# Load variation information from a simulation directory
load_variation_info <- function(variation_dir) {
  info_file <- file.path(variation_dir, "variation_info.json")
  if (!file.exists(info_file)) return(NULL)
  tryCatch(fromJSON(info_file), error = function(e) {
    warning(paste("Error reading variation info:", e$message))
    return(NULL)
  })
}


# === Sensitivity Calculation ===

# Collect all sensitivity analysis results from replicates
collect_sensitivity_replicates <- function(base_path, rep_suffixes = c("", "_1", "_2")) {
  if (!dir.exists(base_path)) {
    stop(paste("Sensitivity results directory not found:", base_path))
  }

  # Load baseline data with replicates
  baseline_path <- file.path(base_path, "baseline")
  baseline_data <- load_field_data_replicates(baseline_path, rep_suffixes)

  if (is.null(baseline_data) || nrow(baseline_data) == 0) {
    stop("Baseline data with replicates could not be loaded.")
  }

  baseline_values <- baseline_data %>%
    dplyr::select(replicate, metric, baseline_value = value)

  all_results <- list()

  # Find all species directories
  species_dirs <- list.dirs(file.path(base_path, "sensitivity_analysis"),
                            full.names = TRUE, recursive = FALSE)

  cat("Processing sensitivity analysis results...\n")
  for (species_dir in species_dirs) {
    species_name <- basename(species_dir)
    cat("  Species:", species_name, "\n")

    param_dirs <- list.dirs(species_dir, full.names = TRUE, recursive = FALSE)

    for (param_dir in param_dirs) {
      param_name <- basename(param_dir)
      variation_dirs <- list.dirs(param_dir, full.names = TRUE, recursive = FALSE)

      for (variation_dir in variation_dirs) {
        variation_info <- load_variation_info(variation_dir)
        field_data <- load_field_data_replicates(variation_dir, rep_suffixes)

        if (!is.null(variation_info) && !is.null(field_data) && nrow(field_data) > 0) {
          result_data <- field_data %>%
            mutate(
              species = species_name,
              parameter = param_name,
              variation_percent = variation_info$variation_percent
            )
          all_results[[length(all_results) + 1]] <- result_data
        }
      }
    }
  }

  all_results_df <- bind_rows(all_results)

  if (nrow(all_results_df) > 0) {
    all_results_df <- all_results_df %>%
      left_join(baseline_values, by = c("replicate", "metric")) %>%
      mutate(
        percent_change = ((value - baseline_value) / baseline_value) * 100,
        sensitivity = abs(percent_change) / abs(variation_percent)
      ) %>%
      filter(!is.na(baseline_value), !is.infinite(sensitivity), !is.na(sensitivity))
  }

  return(all_results_df)
}

# Calculate mean sensitivity and standard error from replicate data
calculate_sensitivity_indices_replicates <- function(results_data) {
  results_data %>%
    rename(parameter_species = species) %>%
    group_by(parameter_species, parameter, metric) %>%
    summarise(
      mean_sensitivity = mean(sensitivity, na.rm = TRUE),
      se = sd(sensitivity, na.rm = TRUE) / sqrt(n()),
      n_reps = n(),
      .groups = "drop"
    ) %>%
    mutate(
      se = ifelse(is.na(se), 0, se),
      response_species = str_to_title(str_extract(metric, "cereal|legume"))
    ) %>%
    arrange(desc(abs(mean_sensitivity)))
}


# === Visualization ===

# Create a single tornado plot for a given species with error bars and response coloring
create_species_tornado_plot <- function(sensitivity_data, parameter_species_filter, top_n = 20) {
  plot_data <- sensitivity_data %>%
    filter(parameter_species == parameter_species_filter) %>%
    slice_max(order_by = abs(mean_sensitivity), n = top_n)

  if (nrow(plot_data) == 0) {
    return(ggplot() + theme_void() + labs(title = paste("No data for", str_to_title(parameter_species_filter))))
  }

  response_colors <- c("Cereal" = colour_vector[1], "Legume" = colour_vector[2])

  plot_data <- plot_data %>%
    mutate(
      param_label_unique = paste0(parameter, "_", response_species),
      # Display labels use the manuscript's SLA-based naming; the underlying
      # model parameters are named after LMA (leaf mass per area, = 1/SLA).
      param_display = parameter %>%
        str_replace("leaf_mass_area", "specific_leaf_area") %>%
        str_replace_all("lma", "sla"),
      param_label_unique = fct_reorder(param_label_unique, mean_sensitivity)
    )

  # Named vector for axis labels (maps unique label to display name)
  axis_labels <- setNames(plot_data$param_display, plot_data$param_label_unique)

  ggplot(plot_data, aes(y = param_label_unique, x = mean_sensitivity, fill = response_species)) +
    geom_col(alpha = 0.85) +
    geom_errorbarh(aes(xmin = mean_sensitivity - se, xmax = mean_sensitivity + se),
                   height = 0.3, color = "gray20", linewidth = 0.5) +
    scale_fill_manual(values = response_colors, name = "Response Species") +
    scale_y_discrete(labels = axis_labels) +
    labs(
      x = "Mean Sensitivity Index",
      y = NULL
    ) +
    theme_minimal(base_size = 11) +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor.x = element_blank(),
      axis.text.y = element_text(size = 9),
      axis.title.x = element_text(size = 10, margin = margin(t = 10)),
      legend.position = "bottom"
    )
}


# === Main Analysis Pipeline ===

# Main function to run sensitivity analysis visualization with replicates
run_sensitivity_visualization_replicates <- function(results_path = sensitivity_results_path,
                                                     output_file = "sensitivity_biomass_replicates.png",
                                                     rep_suffixes = c("", "_1", "_2"),
                                                     exclude_parameters = NULL,
                                                     include_metrics = NULL) {

  all_results <- collect_sensitivity_replicates(results_path, rep_suffixes)

  # Apply filters if specified
  if (!is.null(exclude_parameters)) {
    all_results <- all_results %>%
      filter(!parameter %in% exclude_parameters)
  }

  if (!is.null(include_metrics)) {
    all_results <- all_results %>% filter(metric %in% include_metrics)
  }

  sensitivity_indices <- calculate_sensitivity_indices_replicates(all_results)

  # Print top 10 most sensitive parameters
  top_10 <- sensitivity_indices %>% slice_max(abs(mean_sensitivity), n = 10)

  cereal_plot <- create_species_tornado_plot(
    sensitivity_data = sensitivity_indices,
    parameter_species_filter = "cereal",
    top_n = 20
  )

  legume_plot <- create_species_tornado_plot(
    sensitivity_data = sensitivity_indices,
    parameter_species_filter = "legume",
    top_n = 20
  )

  combined_plot <- cereal_plot + legume_plot +
    plot_layout(ncol = 2, guides = "collect") +
    plot_annotation(
      tag_levels = 'a'
    ) &
    theme(legend.position = "bottom")

  if (!is.null(output_file)) {
    ggsave(output_file, combined_plot, width = 10, height = 14, dpi = 300)
  }

  return(invisible(list(
    raw_results = all_results,
    sensitivity_indices = sensitivity_indices,
    plot = combined_plot
  )))
}


# === Execution ===

results <- run_sensitivity_visualization_replicates(
  exclude_parameters = c("endosperm_release_speed", "petiole_fraction",
                         "specific_petiole_length", "lma_f_steepness",
                         "elongation_mod_steepness", "elongation_mod_min",
                         "new_plastochron", "max_branch_angle", "min_branch_angle"),
  include_metrics = c("above_ground_biomass_cereal", "above_ground_biomass_legume")
)

png("sensitivity_tornado.png", units = "px", width = 7000, height = 4200, res = 600)
results$plot
dev.off()


# === Numbers reported in the text (Methods 2.3.3, Results 3.2) ===
# raw_results: one row per parameter species x parameter x variation x replicate x metric
n_sim <- results$raw_results %>% distinct(species, parameter, variation_percent, replicate)
n_var <- results$raw_results %>% distinct(species, parameter, variation_percent)
cat("\nVaried parameters per species (after exclude_parameters):\n")
print(results$raw_results %>% distinct(species, parameter) %>% count(species, name = "n_parameters"))
cat("Variations per parameter (e.g. +10% and -10%):",
    paste(unique(count(n_var, species, parameter)$n), collapse = ", "), "\n")
cat("Unique simulations (parameter x variation):", nrow(n_var),
    "| with replicates:", nrow(n_sim), "\n")
above_1 <- results$sensitivity_indices %>% filter(mean_sensitivity > 1.0) %>% distinct(parameter_species, parameter)
cat("Parameters with a mean sensitivity index > 1.0 for any response:", nrow(above_1), "\n")
print(count(above_1, parameter_species))
cat("Parameters excluded from the analysis:", 9, "(see exclude_parameters above)\n")
