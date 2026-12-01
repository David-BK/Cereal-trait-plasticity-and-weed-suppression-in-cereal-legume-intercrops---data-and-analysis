# =============================================================================
# SimFieldTraitAnalyses.R
#
# Analyses of simulated field-level traits (LAI and absorbed PAR) across
# cereal trait plasticity scenarios. Loads simulation output from stage 2
# (passive) and stage 3 (active) trait variation experiments, processes
# data for four traits (tiller number, tiller angle, SLA, SIL), applies
# outlier removal, and generates time-series plots of LAI and absorbed PAR
# for each trait at multiple levels.
# =============================================================================

rm(list = ls())

library(tidyverse)
library(ggplot2)
library(readxl)
library(RColorBrewer)
library(patchwork)
library(cowplot)
library(ggrepel)
library(zoo)
library(colorspace)

# Set working directory
#setwd(".")


# === Color Scheme ===

colour_vector <- c(
  "#E69F00", # orange
  "#56B4E9", # sky blue
  "#009E73", # bluish green
  "#CC79A7", # reddish purple
  "#D55E00", # vermillion
  "#0072B2", # blue
  "#666666", # dark grey
  "#E41A1C", # red
  "#000000"  # black
)

model_colors <- c("Cereal" = colour_vector[1],
  "Legume" = colour_vector[2],
  "cereal" = colour_vector[1],
  "legume" = colour_vector[2],
  "Simulated T" = colour_vector[1],
  "Simulated F" = colour_vector[2],
  "Simulated 1T:1F" = colour_vector[3],
  "T" = colour_vector[1],
  "1T:1F" = colour_vector[3],
  "1" = colour_vector[1],
  "2" = colour_vector[2],
  "Weed" = colour_vector[4],
  "weed" = colour_vector[4])

# Define 5-shade palettes for each species (L=lightest, H=darkest, Control=base)
cereal_base <- "#E69F00"
legume_base <- "#56B4E9"
weed_base   <- "#CC79A7"

shade_palettes <- list(
  cereal = c(
    "L"       = lighten(cereal_base, 0.5),
    "ML"      = lighten(cereal_base, 0.30),
    "Control" = darken(cereal_base, 0.10),
    "MH"      = darken(cereal_base, 0.35),
    "H"       = darken(cereal_base, 0.75)
  ),
  legume = c(
    "L"       = lighten(legume_base, 0.5),
    "ML"      = lighten(legume_base, 0.30),
    "Control" = darken(legume_base, 0.10),
    "MH"      = darken(legume_base, 0.35),
    "H"       = darken(legume_base, 0.75)
  ),
  weed = c(
    "L"       = lighten(weed_base, 0.5),
    "ML"      = lighten(weed_base, 0.30),
    "Control" = darken(weed_base, 0.10),
    "MH"      = darken(weed_base, 0.35),
    "H"       = darken(weed_base, 0.75)
  )
)


# === Temperature and Growing Degree Days ===

sowingDate2023 <- as.Date("2023-03-02")
finalHarvestDate2023 <- as.Date("2023-07-18")

tempData2023 <- read_delim("TempData2023.txt") %>%
  mutate(Time = as.integer(as.Date(Date) - sowingDate2023))

cumulativeTemp2023 <- ((tempData2023$TMin + tempData2023$TMax) / 2)
cumulativeTemp2023[which(cumulativeTemp2023 < 0.0)] <- 0
cumulativeTemp2023 <- cumsum(cumulativeTemp2023)

GDDTriticale2023 <- ((tempData2023$TMin + tempData2023$TMax) / 2) - 5
GDDTriticale2023[which(GDDTriticale2023 < 0)] = 0
GDDFaba2023 <- ((tempData2023$TMin + tempData2023$TMax) / 2) - 1
GDDFaba2023[which(GDDTriticale2023 < 0)] = 0
cumulGDDTriticale2023 <- cumsum(GDDTriticale2023)
cumulGDDFaba2023 <- cumsum(GDDFaba2023)

tempData2023 <- tempData2023 %>%
  mutate(CumulTemp = cumulativeTemp2023,
    CumulGDDT = cumulGDDTriticale2023,
    CumulGDDF = cumulGDDFaba2023)


# === Helper Functions ===

# Remove outliers in time series data using rolling median approach
# threshold: number of median absolute deviations (MAD) to consider as outlier
remove_time_series_outliers <- function(data, value_col, time_col = "time",
                                        group_cols = c("species_name", "Treatment"),
                                        threshold = 5, window = 5) {
  data %>%
    group_by(across(all_of(group_cols))) %>%
    arrange(!!sym(time_col)) %>%
    mutate(
      rolling_median = zoo::rollmedian(!!sym(value_col), k = window, fill = NA, align = "center"),
      abs_dev = abs(!!sym(value_col) - rolling_median),
      mad = median(abs_dev, na.rm = TRUE),
      is_outlier = abs_dev > threshold * mad,
      !!value_col := ifelse(!is.na(is_outlier) & is_outlier, rolling_median, !!sym(value_col)),
      prev_val = lag(!!sym(value_col)),
      next_val = lead(!!sym(value_col)),
      !!value_col := ifelse(is.na(!!sym(value_col)), (prev_val + next_val) / 2, !!sym(value_col))
    ) %>%
    dplyr::select(-rolling_median, -abs_dev, -mad, -is_outlier, -prev_val, -next_val) %>%
    ungroup()
}

# Load multiple simulation files and combine them
load_multi_files <- function(base_path, file_name, suffixes = c("", "_1", "_2")) {
  files_list <- lapply(suffixes, function(suffix) {
    file_path <- file.path(base_path, paste0(file_name, suffix, ".txt"))
    if (file.exists(file_path)) {
      read_delim(file_path, delim = "\t", col_names = TRUE) %>%
        mutate(run_id = suffix)
    } else {
      NULL
    }
  })
  bind_rows(files_list)
}


# === Load Simulation Data ===

# --- Stage 2: field-level data ---
simulation_data_control_field <- load_multi_files("data_sim_stage_2/IC_control", "data_field")

simulation_data_TH_field <- load_multi_files("data_sim_stage_2/TH", "data_field")
simulation_data_TL_field <- load_multi_files("data_sim_stage_2/TL", "data_field")
simulation_data_TAH_field <- load_multi_files("data_sim_stage_2/TAH", "data_field")
simulation_data_TAL_field <- load_multi_files("data_sim_stage_2/TAL", "data_field")
simulation_data_LMAH_field <- load_multi_files("data_sim_stage_2/LMAH", "data_field")
simulation_data_LMAL_field <- load_multi_files("data_sim_stage_2/LMAL", "data_field")
simulation_data_SILH_field <- load_multi_files("data_sim_stage_2/SILH", "data_field")
simulation_data_SILL_field <- load_multi_files("data_sim_stage_2/SILL", "data_field")

simulation_data_TMH_field <- load_multi_files("data_sim_stage_2/TMH", "data_field")
simulation_data_TML_field <- load_multi_files("data_sim_stage_2/TML", "data_field")
simulation_data_TAMH_field <- load_multi_files("data_sim_stage_2/TAMH", "data_field")
simulation_data_TAML_field <- load_multi_files("data_sim_stage_2/TAML", "data_field")
simulation_data_LMAMH_field <- load_multi_files("data_sim_stage_2/LMAMH", "data_field")
simulation_data_LMAML_field <- load_multi_files("data_sim_stage_2/LMAML", "data_field")
simulation_data_SILMH_field <- load_multi_files("data_sim_stage_2/SILMH", "data_field")
simulation_data_SILML_field <- load_multi_files("data_sim_stage_2/SILML", "data_field")

# --- Stage 2: plant-level data (for legend labels) ---
simulation_data_control_plants <- load_multi_files("data_sim_stage_2/IC_control", "data_plants")

simulation_data_TH_plants <- load_multi_files("data_sim_stage_2/TH", "data_plants")
simulation_data_TL_plants <- load_multi_files("data_sim_stage_2/TL", "data_plants")
simulation_data_TAH_plants <- load_multi_files("data_sim_stage_2/TAH", "data_plants")
simulation_data_TAL_plants <- load_multi_files("data_sim_stage_2/TAL", "data_plants")
simulation_data_LMAH_plants <- load_multi_files("data_sim_stage_2/LMAH", "data_plants")
simulation_data_LMAL_plants <- load_multi_files("data_sim_stage_2/LMAL", "data_plants")
simulation_data_SILH_plants <- load_multi_files("data_sim_stage_2/SILH", "data_plants")
simulation_data_SILL_plants <- load_multi_files("data_sim_stage_2/SILL", "data_plants")

simulation_data_TMH_plants <- load_multi_files("data_sim_stage_2/TMH", "data_plants")
simulation_data_TML_plants <- load_multi_files("data_sim_stage_2/TML", "data_plants")
simulation_data_TAMH_plants <- load_multi_files("data_sim_stage_2/TAMH", "data_plants")
simulation_data_TAML_plants <- load_multi_files("data_sim_stage_2/TAML", "data_plants")
simulation_data_LMAMH_plants <- load_multi_files("data_sim_stage_2/LMAMH", "data_plants")
simulation_data_LMAML_plants <- load_multi_files("data_sim_stage_2/LMAML", "data_plants")
simulation_data_SILMH_plants <- load_multi_files("data_sim_stage_2/SILMH", "data_plants")
simulation_data_SILML_plants <- load_multi_files("data_sim_stage_2/SILML", "data_plants")

# --- Stage 3: active scenario field-level data ---
simulation_data_control_field_A <- load_multi_files("data_sim_stage_3/IC_control_A", "data_field")

simulation_data_TH_field_A <- load_multi_files("data_sim_stage_3/TH_A", "data_field")
simulation_data_TL_field_A <- load_multi_files("data_sim_stage_3/TL_A", "data_field")
simulation_data_TAH_field_A <- load_multi_files("data_sim_stage_3/TAH_A", "data_field")
simulation_data_TAL_field_A <- load_multi_files("data_sim_stage_3/TAL_A", "data_field")
simulation_data_LMAH_field_A <- load_multi_files("data_sim_stage_3/LMAH_A", "data_field")
simulation_data_LMAL_field_A <- load_multi_files("data_sim_stage_3/LMAL_A", "data_field")
simulation_data_SILH_field_A <- load_multi_files("data_sim_stage_3/SILH_A", "data_field")
simulation_data_SILL_field_A <- load_multi_files("data_sim_stage_3/SILL_A", "data_field")

simulation_data_TMH_field_A <- load_multi_files("data_sim_stage_3/TMH_A", "data_field")
simulation_data_TML_field_A <- load_multi_files("data_sim_stage_3/TML_A", "data_field")
simulation_data_TAMH_field_A <- load_multi_files("data_sim_stage_3/TAMH_A", "data_field")
simulation_data_TAML_field_A <- load_multi_files("data_sim_stage_3/TAML_A", "data_field")
simulation_data_LMAMH_field_A <- load_multi_files("data_sim_stage_3/LMAMH_A", "data_field")
simulation_data_LMAML_field_A <- load_multi_files("data_sim_stage_3/LMAML_A", "data_field")
simulation_data_SILMH_field_A <- load_multi_files("data_sim_stage_3/SILMH_A", "data_field")
simulation_data_SILML_field_A <- load_multi_files("data_sim_stage_3/SILML_A", "data_field")


#################################
#                               #
# LAI (LEAF AREA INDEX) ANALYSIS #
#                               #
#################################

# --- Extract trait values for legend labels (cereal only) ---

ic_tillers <- simulation_data_control_plants %>%
  filter(time == max(time), species == 1) %>%
  pull(nbranches) %>%
  mean() %>%
  round(2) %>%
  sprintf("%.2f", .)

hc_tillers <- simulation_data_TH_plants %>%
  filter(time == max(time), species == 1) %>%
  pull(nbranches) %>%
  mean() %>%
  round(2) %>%
  sprintf("%.2f", .)

nc_tillers <- simulation_data_TL_plants %>%
  filter(time == max(time), species == 1) %>%
  pull(nbranches) %>%
  mean() %>%
  round(2) %>%
  sprintf("%.2f", .)

mhc_tillers <- simulation_data_TMH_plants %>%
  filter(time == max(time), species == 1) %>%
  pull(nbranches) %>%
  mean() %>%
  round(2) %>%
  sprintf("%.2f", .)

mlc_tillers <- simulation_data_TML_plants %>%
  filter(time == max(time), species == 1) %>%
  pull(nbranches) %>%
  mean() %>%
  round(2) %>%
  sprintf("%.2f", .)

# Trait values for tiller angle, SLA (from LMA), and SIL.
# Naming follows the tiller-number labels above: "nc"/"hc" are sourced from
# the low-/high-competition trajectory scenario respectively, "mhc"/"mlc"
# from the medium-high-/medium-low-competition trajectories (see the TH/TL
# competition-level comments in TraitQuantification.R for the same
# convention: e.g. TAH = high competition = narrow angle -> "hc_angle").

ic_angle <- simulation_data_control_plants %>%
  filter(time == max(time), species == 1) %>%
  pull(mean_branch_angle) %>%
  mean() %>%
  round(2) %>%
  sprintf("%.2f", .)

hc_angle <- simulation_data_TAH_plants %>%
  filter(time == max(time), species == 1) %>%
  pull(mean_branch_angle) %>%
  mean() %>%
  round(2) %>%
  sprintf("%.2f", .)

nc_angle <- simulation_data_TAL_plants %>%
  filter(time == max(time), species == 1) %>%
  pull(mean_branch_angle) %>%
  mean() %>%
  round(2) %>%
  sprintf("%.2f", .)

mhc_angle <- simulation_data_TAMH_plants %>%
  filter(time == max(time), species == 1) %>%
  pull(mean_branch_angle) %>%
  mean() %>%
  round(2) %>%
  sprintf("%.2f", .)

mlc_angle <- simulation_data_TAML_plants %>%
  filter(time == max(time), species == 1) %>%
  pull(mean_branch_angle) %>%
  mean() %>%
  round(2) %>%
  sprintf("%.2f", .)

ic_lma <- simulation_data_control_plants %>%
  filter(time == max(time), species == 1) %>%
  pull(mean_LMA) %>%
  mean() %>%
  (function(x) 1 / x)() %>%
  round(3) %>%
  sprintf("%.3f", .)

hc_lma <- simulation_data_LMAH_plants %>%
  filter(time == max(time), species == 1) %>%
  pull(mean_LMA) %>%
  mean() %>%
  (function(x) 1 / x)() %>%
  round(3) %>%
  sprintf("%.3f", .)

nc_lma <- simulation_data_LMAL_plants %>%
  filter(time == max(time), species == 1) %>%
  pull(mean_LMA) %>%
  mean() %>%
  (function(x) 1 / x)() %>%
  round(3) %>%
  sprintf("%.3f", .)

mhc_lma <- simulation_data_LMAMH_plants %>%
  filter(time == max(time), species == 1) %>%
  pull(mean_LMA) %>%
  mean() %>%
  (function(x) 1 / x)() %>%
  round(3) %>%
  sprintf("%.3f", .)

mlc_lma <- simulation_data_LMAML_plants %>%
  filter(time == max(time), species == 1) %>%
  pull(mean_LMA) %>%
  mean() %>%
  (function(x) 1 / x)() %>%
  round(3) %>%
  sprintf("%.3f", .)

ic_sil <- simulation_data_control_plants %>%
  filter(time == max(time), species == 1) %>%
  pull(mean_SIL) %>%
  mean() %>%
  round(3) %>%
  sprintf("%.3f", .)

hc_sil <- simulation_data_SILH_plants %>%
  filter(time == max(time), species == 1) %>%
  pull(mean_SIL) %>%
  mean() %>%
  round(3) %>%
  sprintf("%.3f", .)

nc_sil <- simulation_data_SILL_plants %>%
  filter(time == max(time), species == 1) %>%
  pull(mean_SIL) %>%
  mean() %>%
  round(3) %>%
  sprintf("%.3f", .)

mhc_sil <- simulation_data_SILMH_plants %>%
  filter(time == max(time), species == 1) %>%
  pull(mean_SIL) %>%
  mean() %>%
  round(3) %>%
  sprintf("%.3f", .)

mlc_sil <- simulation_data_SILML_plants %>%
  filter(time == max(time), species == 1) %>%
  pull(mean_SIL) %>%
  mean() %>%
  round(3) %>%
  sprintf("%.3f", .)


# --- Process LAI data for stage 2 (passive) trait scenarios ---

sim_LAI_T <- bind_rows(
  simulation_data_control_field %>% mutate(Treatment = paste0("ICT (", ic_tillers, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_TH_field %>% mutate(Treatment = paste0("LT (", hc_tillers, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_TL_field %>% mutate(Treatment = paste0("HT (", nc_tillers, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_TMH_field %>% mutate(Treatment = paste0("MLT (", mhc_tillers, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_TML_field %>% mutate(Treatment = paste0("MHT (", mlc_tillers, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed")))
) %>%
  mutate(Treatment = factor(Treatment, levels = c(
    paste0("HT (", nc_tillers, ")"),
    paste0("MHT (", mlc_tillers, ")"),
    paste0("ICT (", ic_tillers, ")"),
    paste0("MLT (", mhc_tillers, ")"),
    paste0("LT (", hc_tillers, ")")
  ))) %>%
  dplyr::select(time, species_name, Treatment, LAI, run_id) %>%
  group_by(time, species_name, Treatment) %>%
  summarise(
    LAI_se = sd(LAI, na.rm = TRUE) / sqrt(n()),
    LAI = mean(LAI, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(species_treatment = paste(species_name, "-", Treatment),
    species_treatment = factor(species_treatment, levels = c(
      paste("Cereal -", levels(Treatment)),
      paste("Legume -", levels(Treatment)),
      paste("Weed -", levels(Treatment)))))

sim_LAI_TA <- bind_rows(
  simulation_data_control_field %>% mutate(Treatment = paste0("ICTA (", ic_angle, "\u00B0)"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_TAH_field %>% mutate(Treatment = paste0("LTA (", hc_angle, "\u00B0)"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_TAL_field %>% mutate(Treatment = paste0("HTA (", nc_angle, "\u00B0)"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_TAMH_field %>% mutate(Treatment = paste0("MLTA (", mhc_angle, "\u00B0)"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_TAML_field %>% mutate(Treatment = paste0("MHTA (", mlc_angle, "\u00B0)"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed")))
) %>%
  mutate(Treatment = factor(Treatment, levels = c(
    paste0("HTA (", nc_angle, "\u00B0)"),
    paste0("MHTA (", mlc_angle, "\u00B0)"),
    paste0("ICTA (", ic_angle, "\u00B0)"),
    paste0("MLTA (", mhc_angle, "\u00B0)"),
    paste0("LTA (", hc_angle, "\u00B0)")
  ))) %>%
  dplyr::select(time, species_name, Treatment, LAI, run_id) %>%
  group_by(time, species_name, Treatment) %>%
  summarise(
    LAI_se = sd(LAI, na.rm = TRUE) / sqrt(n()),
    LAI = mean(LAI, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(species_treatment = paste(species_name, "-", Treatment),
    species_treatment = factor(species_treatment, levels = c(
      paste("Cereal -", levels(Treatment)),
      paste("Legume -", levels(Treatment)),
      paste("Weed -", levels(Treatment)))))

sim_LAI_LMA <- bind_rows(
  simulation_data_control_field %>% mutate(Treatment = paste0("ICSLA (", ic_lma, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_LMAH_field %>% mutate(Treatment = paste0("HSLA (", hc_lma, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_LMAL_field %>% mutate(Treatment = paste0("LSLA (", nc_lma, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_LMAMH_field %>% mutate(Treatment = paste0("MHSLA (", mhc_lma, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_LMAML_field %>% mutate(Treatment = paste0("MLSLA (", mlc_lma, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed")))
) %>%
  mutate(Treatment = factor(Treatment, levels = c(
    paste0("LSLA (", nc_lma, ")"),
    paste0("MLSLA (", mlc_lma, ")"),
    paste0("ICSLA (", ic_lma, ")"),
    paste0("MHSLA (", mhc_lma, ")"),
    paste0("HSLA (", hc_lma, ")")
  ))) %>%
  dplyr::select(time, species_name, Treatment, LAI, run_id) %>%
  group_by(time, species_name, Treatment) %>%
  summarise(
    LAI_se = sd(LAI, na.rm = TRUE) / sqrt(n()),
    LAI = mean(LAI, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(species_treatment = paste(species_name, "-", Treatment),
    species_treatment = factor(species_treatment, levels = c(
      paste("Cereal -", levels(Treatment)),
      paste("Legume -", levels(Treatment)),
      paste("Weed -", levels(Treatment)))))

sim_LAI_SIL <- bind_rows(
  simulation_data_control_field %>% mutate(Treatment = paste0("ICSIL (", ic_sil, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_SILH_field %>% mutate(Treatment = paste0("HSIL (", hc_sil, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_SILL_field %>% mutate(Treatment = paste0("LSIL (", nc_sil, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_SILMH_field %>% mutate(Treatment = paste0("MHSIL (", mhc_sil, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_SILML_field %>% mutate(Treatment = paste0("MLSIL (", mlc_sil, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed")))
) %>%
  mutate(Treatment = factor(Treatment, levels = c(
    paste0("LSIL (", nc_sil, ")"),
    paste0("MLSIL (", mlc_sil, ")"),
    paste0("ICSIL (", ic_sil, ")"),
    paste0("MHSIL (", mhc_sil, ")"),
    paste0("HSIL (", hc_sil, ")")
  ))) %>%
  dplyr::select(time, species_name, Treatment, LAI, run_id) %>%
  group_by(time, species_name, Treatment) %>%
  summarise(
    LAI_se = sd(LAI, na.rm = TRUE) / sqrt(n()),
    LAI = mean(LAI, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(species_treatment = paste(species_name, "-", Treatment),
    species_treatment = factor(species_treatment, levels = c(
      paste("Cereal -", levels(Treatment)),
      paste("Legume -", levels(Treatment)),
      paste("Weed -", levels(Treatment)))))


# --- Process LAI data for stage 3 (active) trait scenarios ---

sim_LAI_T_A <- bind_rows(
  simulation_data_control_field_A %>% mutate(Treatment = paste0("ICT (", ic_tillers, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_TH_field_A %>% mutate(Treatment = paste0("LT (", hc_tillers, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_TL_field_A %>% mutate(Treatment = paste0("HT (", nc_tillers, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_TMH_field_A %>% mutate(Treatment = paste0("MLT (", mhc_tillers, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_TML_field_A %>% mutate(Treatment = paste0("MHT (", mlc_tillers, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed")))
) %>%
  mutate(Treatment = factor(Treatment, levels = c(
    paste0("HT (", nc_tillers, ")"),
    paste0("MHT (", mlc_tillers, ")"),
    paste0("ICT (", ic_tillers, ")"),
    paste0("MLT (", mhc_tillers, ")"),
    paste0("LT (", hc_tillers, ")")
  ))) %>%
  dplyr::select(time, species_name, Treatment, LAI, run_id) %>%
  group_by(time, species_name, Treatment) %>%
  summarise(
    LAI_se = sd(LAI, na.rm = TRUE) / sqrt(n()),
    LAI = mean(LAI, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(species_treatment = paste(species_name, "-", Treatment),
    species_treatment = factor(species_treatment, levels = c(
      paste("Cereal -", levels(Treatment)),
      paste("Legume -", levels(Treatment)),
      paste("Weed -", levels(Treatment)))))

sim_LAI_TA_A <- bind_rows(
  simulation_data_control_field_A %>% mutate(Treatment = paste0("ICTA (", ic_angle, "\u00B0)"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_TAH_field_A %>% mutate(Treatment = paste0("LTA (", hc_angle, "\u00B0)"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_TAL_field_A %>% mutate(Treatment = paste0("HTA (", nc_angle, "\u00B0)"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_TAMH_field_A %>% mutate(Treatment = paste0("MLTA (", mhc_angle, "\u00B0)"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_TAML_field_A %>% mutate(Treatment = paste0("MHTA (", mlc_angle, "\u00B0)"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed")))
) %>%
  mutate(Treatment = factor(Treatment, levels = c(
    paste0("HTA (", nc_angle, "\u00B0)"),
    paste0("MHTA (", mlc_angle, "\u00B0)"),
    paste0("ICTA (", ic_angle, "\u00B0)"),
    paste0("MLTA (", mhc_angle, "\u00B0)"),
    paste0("LTA (", hc_angle, "\u00B0)")
  ))) %>%
  dplyr::select(time, species_name, Treatment, LAI, run_id) %>%
  group_by(time, species_name, Treatment) %>%
  summarise(
    LAI_se = sd(LAI, na.rm = TRUE) / sqrt(n()),
    LAI = mean(LAI, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(species_treatment = paste(species_name, "-", Treatment),
    species_treatment = factor(species_treatment, levels = c(
      paste("Cereal -", levels(Treatment)),
      paste("Legume -", levels(Treatment)),
      paste("Weed -", levels(Treatment)))))

sim_LAI_LMA_A <- bind_rows(
  simulation_data_control_field_A %>% mutate(Treatment = paste0("ICSLA (", ic_lma, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_LMAH_field_A %>% mutate(Treatment = paste0("HSLA (", hc_lma, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_LMAL_field_A %>% mutate(Treatment = paste0("LSLA (", nc_lma, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_LMAMH_field_A %>% mutate(Treatment = paste0("MHSLA (", mhc_lma, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_LMAML_field_A %>% mutate(Treatment = paste0("MLSLA (", mlc_lma, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed")))
) %>%
  mutate(Treatment = factor(Treatment, levels = c(
    paste0("LSLA (", nc_lma, ")"),
    paste0("MLSLA (", mlc_lma, ")"),
    paste0("ICSLA (", ic_lma, ")"),
    paste0("MHSLA (", mhc_lma, ")"),
    paste0("HSLA (", hc_lma, ")")
  ))) %>%
  dplyr::select(time, species_name, Treatment, LAI, run_id) %>%
  group_by(time, species_name, Treatment) %>%
  summarise(
    LAI_se = sd(LAI, na.rm = TRUE) / sqrt(n()),
    LAI = mean(LAI, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(species_treatment = paste(species_name, "-", Treatment),
    species_treatment = factor(species_treatment, levels = c(
      paste("Cereal -", levels(Treatment)),
      paste("Legume -", levels(Treatment)),
      paste("Weed -", levels(Treatment)))))

sim_LAI_SIL_A <- bind_rows(
  simulation_data_control_field_A %>% mutate(Treatment = paste0("ICSIL (", ic_sil, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_SILH_field_A %>% mutate(Treatment = paste0("HSIL (", hc_sil, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_SILL_field_A %>% mutate(Treatment = paste0("LSIL (", nc_sil, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_SILMH_field_A %>% mutate(Treatment = paste0("MHSIL (", mhc_sil, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_SILML_field_A %>% mutate(Treatment = paste0("MLSIL (", mlc_sil, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed")))
) %>%
  mutate(Treatment = factor(Treatment, levels = c(
    paste0("LSIL (", nc_sil, ")"),
    paste0("MLSIL (", mlc_sil, ")"),
    paste0("ICSIL (", ic_sil, ")"),
    paste0("MHSIL (", mhc_sil, ")"),
    paste0("HSIL (", hc_sil, ")")
  ))) %>%
  dplyr::select(time, species_name, Treatment, LAI, run_id) %>%
  group_by(time, species_name, Treatment) %>%
  summarise(
    LAI_se = sd(LAI, na.rm = TRUE) / sqrt(n()),
    LAI = mean(LAI, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(species_treatment = paste(species_name, "-", Treatment),
    species_treatment = factor(species_treatment, levels = c(
      paste("Cereal -", levels(Treatment)),
      paste("Legume -", levels(Treatment)),
      paste("Weed -", levels(Treatment)))))


# --- Apply outlier removal to simulation LAI data to remove model artifact output --- 

sim_LAI_T <- remove_time_series_outliers(sim_LAI_T, "LAI")
sim_LAI_T <- remove_time_series_outliers(sim_LAI_T, "LAI_se")
sim_LAI_TA <- remove_time_series_outliers(sim_LAI_TA, "LAI")
sim_LAI_TA <- remove_time_series_outliers(sim_LAI_TA, "LAI_se")
sim_LAI_LMA <- remove_time_series_outliers(sim_LAI_LMA, "LAI")
sim_LAI_LMA <- remove_time_series_outliers(sim_LAI_LMA, "LAI_se")
sim_LAI_SIL <- remove_time_series_outliers(sim_LAI_SIL, "LAI")
sim_LAI_SIL <- remove_time_series_outliers(sim_LAI_SIL, "LAI_se")
sim_LAI_T_A <- remove_time_series_outliers(sim_LAI_T_A, "LAI")
sim_LAI_T_A <- remove_time_series_outliers(sim_LAI_T_A, "LAI_se")
sim_LAI_TA_A <- remove_time_series_outliers(sim_LAI_TA_A, "LAI")
sim_LAI_TA_A <- remove_time_series_outliers(sim_LAI_TA_A, "LAI_se")
sim_LAI_LMA_A <- remove_time_series_outliers(sim_LAI_LMA_A, "LAI")
sim_LAI_LMA_A <- remove_time_series_outliers(sim_LAI_LMA_A, "LAI_se")
sim_LAI_SIL_A <- remove_time_series_outliers(sim_LAI_SIL_A, "LAI")
sim_LAI_SIL_A <- remove_time_series_outliers(sim_LAI_SIL_A, "LAI_se")


# --- Build color mappings for each trait ---

treatment_levels_T <- levels(sim_LAI_T$Treatment)
color_values_T <- c(
  setNames(shade_palettes$cereal, paste("Cereal -", treatment_levels_T)),
  setNames(shade_palettes$legume, paste("Legume -", treatment_levels_T)),
  setNames(shade_palettes$weed, paste("Weed -", treatment_levels_T))
)

treatment_levels_TA <- levels(sim_LAI_TA$Treatment)
color_values_TA <- c(
  setNames(shade_palettes$cereal, paste("Cereal -", treatment_levels_TA)),
  setNames(shade_palettes$legume, paste("Legume -", treatment_levels_TA)),
  setNames(shade_palettes$weed, paste("Weed -", treatment_levels_TA))
)

treatment_levels_LMA <- levels(sim_LAI_LMA$Treatment)
color_values_LMA <- c(
  setNames(shade_palettes$cereal, paste("Cereal -", treatment_levels_LMA)),
  setNames(shade_palettes$legume, paste("Legume -", treatment_levels_LMA)),
  setNames(shade_palettes$weed, paste("Weed -", treatment_levels_LMA))
)

treatment_levels_SIL <- levels(sim_LAI_SIL$Treatment)
color_values_SIL <- c(
  setNames(shade_palettes$cereal, paste("Cereal -", treatment_levels_SIL)),
  setNames(shade_palettes$legume, paste("Legume -", treatment_levels_SIL)),
  setNames(shade_palettes$weed, paste("Weed -", treatment_levels_SIL))
)


# --- Create LAI plots ---

end_values_LAI_T <- sim_LAI_T %>% filter(time == max(time))
plot_LAI_T <- ggplot(data = sim_LAI_T, aes(x = time, y = LAI, color = species_treatment, fill = species_treatment)) +
  geom_ribbon(aes(ymin = LAI - LAI_se, ymax = LAI + LAI_se), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_text_repel(data = end_values_LAI_T, aes(x = time, y = LAI, label = gsub(" \\(.*\\)", "", Treatment)),
    size = 3, hjust = 0, show.legend = FALSE, direction = "y",
    nudge_x = 5, xlim = c(NA, Inf), segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = color_values_T) +
  scale_fill_manual(name = "Treatment", values = color_values_T, guide = "none") +
  coord_cartesian(clip = "off") +
  labs(y = "LAI", x = "Time (days)") +
  theme_classic(base_size = 20) +
  theme(legend.position = "none", plot.margin = margin(5, 50, 5, 5))

end_values_LAI_T_A <- sim_LAI_T_A %>% filter(time == max(time))
plot_LAI_T_A <- ggplot(data = sim_LAI_T_A, aes(x = time, y = LAI, color = species_treatment, fill = species_treatment)) +
  geom_ribbon(aes(ymin = LAI - LAI_se, ymax = LAI + LAI_se), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_text_repel(data = end_values_LAI_T_A, aes(x = time, y = LAI, label = gsub(" \\(.*\\)", "", Treatment)),
    size = 3, hjust = 0, show.legend = FALSE, direction = "y",
    nudge_x = 5, xlim = c(NA, Inf), segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = color_values_T) +
  scale_fill_manual(name = "Treatment", values = color_values_T, guide = "none") +
  coord_cartesian(clip = "off") +
  labs(y = "LAI", x = "Time (days)") +
  theme_classic(base_size = 20) +
  theme(legend.position = "none", plot.margin = margin(5, 50, 5, 5))

end_values_LAI_TA <- sim_LAI_TA %>% filter(time == max(time))
plot_LAI_TA <- ggplot(data = sim_LAI_TA, aes(x = time, y = LAI, color = species_treatment, fill = species_treatment)) +
  geom_ribbon(aes(ymin = LAI - LAI_se, ymax = LAI + LAI_se), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_text_repel(data = end_values_LAI_TA, aes(x = time, y = LAI, label = gsub(" \\(.*\\)", "", Treatment)),
    size = 3, hjust = 0, show.legend = FALSE, direction = "y",
    nudge_x = 5, xlim = c(NA, Inf), segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = color_values_TA) +
  scale_fill_manual(name = "Treatment", values = color_values_TA, guide = "none") +
  coord_cartesian(clip = "off") +
  labs(y = "LAI", x = "Time (days)") +
  theme_classic(base_size = 20) +
  theme(legend.position = "none", plot.margin = margin(5, 50, 5, 5))

end_values_LAI_TA_A <- sim_LAI_TA_A %>% filter(time == max(time))
plot_LAI_TA_A <- ggplot(data = sim_LAI_TA_A, aes(x = time, y = LAI, color = species_treatment, fill = species_treatment)) +
  geom_ribbon(aes(ymin = LAI - LAI_se, ymax = LAI + LAI_se), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_text_repel(data = end_values_LAI_TA_A, aes(x = time, y = LAI, label = gsub(" \\(.*\\)", "", Treatment)),
    size = 3, hjust = 0, show.legend = FALSE, direction = "y",
    nudge_x = 5, xlim = c(NA, Inf), segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = color_values_TA) +
  scale_fill_manual(name = "Treatment", values = color_values_TA, guide = "none") +
  coord_cartesian(clip = "off") +
  labs(y = "LAI", x = "Time (days)") +
  theme_classic(base_size = 20) +
  theme(legend.position = "none", plot.margin = margin(5, 50, 5, 5))

end_values_LAI_LMA <- sim_LAI_LMA %>% filter(time == max(time))
plot_LAI_LMA <- ggplot(data = sim_LAI_LMA, aes(x = time, y = LAI, color = species_treatment, fill = species_treatment)) +
  geom_ribbon(aes(ymin = LAI - LAI_se, ymax = LAI + LAI_se), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_text_repel(data = end_values_LAI_LMA, aes(x = time, y = LAI, label = gsub(" \\(.*\\)", "", Treatment)),
    size = 3, hjust = 0, show.legend = FALSE, direction = "y",
    nudge_x = 5, xlim = c(NA, Inf), segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = color_values_LMA) +
  scale_fill_manual(name = "Treatment", values = color_values_LMA, guide = "none") +
  coord_cartesian(clip = "off") +
  labs(y = "LAI", x = "Time (days)") +
  theme_classic(base_size = 20) +
  theme(legend.position = "none", plot.margin = margin(5, 50, 5, 5))

end_values_LAI_LMA_A <- sim_LAI_LMA_A %>% filter(time == max(time))
plot_LAI_LMA_A <- ggplot(data = sim_LAI_LMA_A, aes(x = time, y = LAI, color = species_treatment, fill = species_treatment)) +
  geom_ribbon(aes(ymin = LAI - LAI_se, ymax = LAI + LAI_se), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_text_repel(data = end_values_LAI_LMA_A, aes(x = time, y = LAI, label = gsub(" \\(.*\\)", "", Treatment)),
    size = 3, hjust = 0, show.legend = FALSE, direction = "y",
    nudge_x = 5, xlim = c(NA, Inf), segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = color_values_LMA) +
  scale_fill_manual(name = "Treatment", values = color_values_LMA, guide = "none") +
  coord_cartesian(clip = "off") +
  labs(y = "LAI", x = "Time (days)") +
  theme_classic(base_size = 20) +
  theme(legend.position = "none", plot.margin = margin(5, 50, 5, 5))

end_values_LAI_SIL <- sim_LAI_SIL %>% filter(time == max(time))
plot_LAI_SIL <- ggplot(data = sim_LAI_SIL, aes(x = time, y = LAI, color = species_treatment, fill = species_treatment)) +
  geom_ribbon(aes(ymin = LAI - LAI_se, ymax = LAI + LAI_se), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_text_repel(data = end_values_LAI_SIL, aes(x = time, y = LAI, label = gsub(" \\(.*\\)", "", Treatment)),
    size = 3, hjust = 0, show.legend = FALSE, direction = "y",
    nudge_x = 5, xlim = c(NA, Inf), segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = color_values_SIL) +
  scale_fill_manual(name = "Treatment", values = color_values_SIL, guide = "none") +
  coord_cartesian(clip = "off") +
  labs(y = "LAI", x = "Time (days)") +
  theme_classic(base_size = 20) +
  theme(legend.position = "none", plot.margin = margin(5, 50, 5, 5))

end_values_LAI_SIL_A <- sim_LAI_SIL_A %>% filter(time == max(time))
plot_LAI_SIL_A <- ggplot(data = sim_LAI_SIL_A, aes(x = time, y = LAI, color = species_treatment, fill = species_treatment)) +
  geom_ribbon(aes(ymin = LAI - LAI_se, ymax = LAI + LAI_se), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_text_repel(data = end_values_LAI_SIL_A, aes(x = time, y = LAI, label = gsub(" \\(.*\\)", "", Treatment)),
    size = 3, hjust = 0, show.legend = FALSE, direction = "y",
    nudge_x = 5, xlim = c(NA, Inf), segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = color_values_SIL) +
  scale_fill_manual(name = "Treatment", values = color_values_SIL, guide = "none") +
  coord_cartesian(clip = "off") +
  labs(y = "LAI", x = "Time (days)") +
  theme_classic(base_size = 20) +
  theme(legend.position = "none", plot.margin = margin(5, 50, 5, 5))


#########################################
#                                       #
# ABSORBED PAR (PHOTOSYNTHETICALLY     #
# ACTIVE RADIATION) ANALYSIS            #
#                                       #
#########################################

# --- Process absorbed PAR for stage 2 (passive) trait scenarios ---

sim_PAR_T <- bind_rows(
  simulation_data_control_field %>% mutate(Treatment = paste0("ICT (", ic_tillers, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_TH_field %>% mutate(Treatment = paste0("LT (", hc_tillers, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_TL_field %>% mutate(Treatment = paste0("HT (", nc_tillers, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_TMH_field %>% mutate(Treatment = paste0("MLT (", mhc_tillers, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_TML_field %>% mutate(Treatment = paste0("MHT (", mlc_tillers, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed")))
) %>%
  mutate(Treatment = factor(Treatment, levels = c(
    paste0("HT (", nc_tillers, ")"),
    paste0("MHT (", mlc_tillers, ")"),
    paste0("ICT (", ic_tillers, ")"),
    paste0("MLT (", mhc_tillers, ")"),
    paste0("LT (", hc_tillers, ")")
  ))) %>%
  dplyr::select(time, species_name, Treatment, absorbed_PAR, run_id) %>%
  group_by(time, species_name, Treatment) %>%
  summarise(
    absorbed_PAR_se = sd(absorbed_PAR, na.rm = TRUE) / sqrt(n()),
    absorbed_PAR = mean(absorbed_PAR, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(species_treatment = paste(species_name, "-", Treatment),
    species_treatment = factor(species_treatment, levels = c(
      paste("Cereal -", levels(Treatment)),
      paste("Legume -", levels(Treatment)),
      paste("Weed -", levels(Treatment)))))

sim_PAR_TA <- bind_rows(
  simulation_data_control_field %>% mutate(Treatment = paste0("ICTA (", ic_angle, "\u00B0)"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_TAH_field %>% mutate(Treatment = paste0("LTA (", hc_angle, "\u00B0)"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_TAL_field %>% mutate(Treatment = paste0("HTA (", nc_angle, "\u00B0)"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_TAMH_field %>% mutate(Treatment = paste0("MLTA (", mhc_angle, "\u00B0)"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_TAML_field %>% mutate(Treatment = paste0("MHTA (", mlc_angle, "\u00B0)"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed")))
) %>%
  mutate(Treatment = factor(Treatment, levels = c(
    paste0("HTA (", nc_angle, "\u00B0)"),
    paste0("MHTA (", mlc_angle, "\u00B0)"),
    paste0("ICTA (", ic_angle, "\u00B0)"),
    paste0("MLTA (", mhc_angle, "\u00B0)"),
    paste0("LTA (", hc_angle, "\u00B0)")
  ))) %>%
  dplyr::select(time, species_name, Treatment, absorbed_PAR, run_id) %>%
  group_by(time, species_name, Treatment) %>%
  summarise(
    absorbed_PAR_se = sd(absorbed_PAR, na.rm = TRUE) / sqrt(n()),
    absorbed_PAR = mean(absorbed_PAR, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(species_treatment = paste(species_name, "-", Treatment),
    species_treatment = factor(species_treatment, levels = c(
      paste("Cereal -", levels(Treatment)),
      paste("Legume -", levels(Treatment)),
      paste("Weed -", levels(Treatment)))))

sim_PAR_LMA <- bind_rows(
  simulation_data_control_field %>% mutate(Treatment = paste0("ICSLA (", ic_lma, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_LMAH_field %>% mutate(Treatment = paste0("HSLA (", hc_lma, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_LMAL_field %>% mutate(Treatment = paste0("LSLA (", nc_lma, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_LMAMH_field %>% mutate(Treatment = paste0("MHSLA (", mhc_lma, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_LMAML_field %>% mutate(Treatment = paste0("MLSLA (", mlc_lma, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed")))
) %>%
  mutate(Treatment = factor(Treatment, levels = c(
    paste0("LSLA (", nc_lma, ")"),
    paste0("MLSLA (", mlc_lma, ")"),
    paste0("ICSLA (", ic_lma, ")"),
    paste0("MHSLA (", mhc_lma, ")"),
    paste0("HSLA (", hc_lma, ")")
  ))) %>%
  dplyr::select(time, species_name, Treatment, absorbed_PAR, run_id) %>%
  group_by(time, species_name, Treatment) %>%
  summarise(
    absorbed_PAR_se = sd(absorbed_PAR, na.rm = TRUE) / sqrt(n()),
    absorbed_PAR = mean(absorbed_PAR, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(species_treatment = paste(species_name, "-", Treatment),
    species_treatment = factor(species_treatment, levels = c(
      paste("Cereal -", levels(Treatment)),
      paste("Legume -", levels(Treatment)),
      paste("Weed -", levels(Treatment)))))

sim_PAR_SIL <- bind_rows(
  simulation_data_control_field %>% mutate(Treatment = paste0("ICSIL (", ic_sil, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_SILH_field %>% mutate(Treatment = paste0("HSIL (", hc_sil, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_SILL_field %>% mutate(Treatment = paste0("LSIL (", nc_sil, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_SILMH_field %>% mutate(Treatment = paste0("MHSIL (", mhc_sil, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_SILML_field %>% mutate(Treatment = paste0("MLSIL (", mlc_sil, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed")))
) %>%
  mutate(Treatment = factor(Treatment, levels = c(
    paste0("LSIL (", nc_sil, ")"),
    paste0("MLSIL (", mlc_sil, ")"),
    paste0("ICSIL (", ic_sil, ")"),
    paste0("MHSIL (", mhc_sil, ")"),
    paste0("HSIL (", hc_sil, ")")
  ))) %>%
  dplyr::select(time, species_name, Treatment, absorbed_PAR, run_id) %>%
  group_by(time, species_name, Treatment) %>%
  summarise(
    absorbed_PAR_se = sd(absorbed_PAR, na.rm = TRUE) / sqrt(n()),
    absorbed_PAR = mean(absorbed_PAR, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(species_treatment = paste(species_name, "-", Treatment),
    species_treatment = factor(species_treatment, levels = c(
      paste("Cereal -", levels(Treatment)),
      paste("Legume -", levels(Treatment)),
      paste("Weed -", levels(Treatment)))))


# --- Process absorbed PAR for stage 3 (active) trait scenarios ---

sim_PAR_T_A <- bind_rows(
  simulation_data_control_field_A %>% mutate(Treatment = paste0("ICT (", ic_tillers, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_TH_field_A %>% mutate(Treatment = paste0("LT (", hc_tillers, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_TL_field_A %>% mutate(Treatment = paste0("HT (", nc_tillers, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_TMH_field_A %>% mutate(Treatment = paste0("MLT (", mhc_tillers, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_TML_field_A %>% mutate(Treatment = paste0("MHT (", mlc_tillers, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed")))
) %>%
  mutate(Treatment = factor(Treatment, levels = c(
    paste0("HT (", nc_tillers, ")"),
    paste0("MHT (", mlc_tillers, ")"),
    paste0("ICT (", ic_tillers, ")"),
    paste0("MLT (", mhc_tillers, ")"),
    paste0("LT (", hc_tillers, ")")
  ))) %>%
  dplyr::select(time, species_name, Treatment, absorbed_PAR, run_id) %>%
  group_by(time, species_name, Treatment) %>%
  summarise(
    absorbed_PAR_se = sd(absorbed_PAR, na.rm = TRUE) / sqrt(n()),
    absorbed_PAR = mean(absorbed_PAR, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(species_treatment = paste(species_name, "-", Treatment),
    species_treatment = factor(species_treatment, levels = c(
      paste("Cereal -", levels(Treatment)),
      paste("Legume -", levels(Treatment)),
      paste("Weed -", levels(Treatment)))))

sim_PAR_TA_A <- bind_rows(
  simulation_data_control_field_A %>% mutate(Treatment = paste0("ICTA (", ic_angle, "\u00B0)"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_TAH_field_A %>% mutate(Treatment = paste0("LTA (", hc_angle, "\u00B0)"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_TAL_field_A %>% mutate(Treatment = paste0("HTA (", nc_angle, "\u00B0)"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_TAMH_field_A %>% mutate(Treatment = paste0("MLTA (", mhc_angle, "\u00B0)"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_TAML_field_A %>% mutate(Treatment = paste0("MHTA (", mlc_angle, "\u00B0)"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed")))
) %>%
  mutate(Treatment = factor(Treatment, levels = c(
    paste0("HTA (", nc_angle, "\u00B0)"),
    paste0("MHTA (", mlc_angle, "\u00B0)"),
    paste0("ICTA (", ic_angle, "\u00B0)"),
    paste0("MLTA (", mhc_angle, "\u00B0)"),
    paste0("LTA (", hc_angle, "\u00B0)")
  ))) %>%
  dplyr::select(time, species_name, Treatment, absorbed_PAR, run_id) %>%
  group_by(time, species_name, Treatment) %>%
  summarise(
    absorbed_PAR_se = sd(absorbed_PAR, na.rm = TRUE) / sqrt(n()),
    absorbed_PAR = mean(absorbed_PAR, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(species_treatment = paste(species_name, "-", Treatment),
    species_treatment = factor(species_treatment, levels = c(
      paste("Cereal -", levels(Treatment)),
      paste("Legume -", levels(Treatment)),
      paste("Weed -", levels(Treatment)))))

sim_PAR_LMA_A <- bind_rows(
  simulation_data_control_field_A %>% mutate(Treatment = paste0("ICSLA (", ic_lma, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_LMAH_field_A %>% mutate(Treatment = paste0("HSLA (", hc_lma, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_LMAL_field_A %>% mutate(Treatment = paste0("LSLA (", nc_lma, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_LMAMH_field_A %>% mutate(Treatment = paste0("MHSLA (", mhc_lma, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_LMAML_field_A %>% mutate(Treatment = paste0("MLSLA (", mlc_lma, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed")))
) %>%
  mutate(Treatment = factor(Treatment, levels = c(
    paste0("LSLA (", nc_lma, ")"),
    paste0("MLSLA (", mlc_lma, ")"),
    paste0("ICSLA (", ic_lma, ")"),
    paste0("MHSLA (", mhc_lma, ")"),
    paste0("HSLA (", hc_lma, ")")
  ))) %>%
  dplyr::select(time, species_name, Treatment, absorbed_PAR, run_id) %>%
  group_by(time, species_name, Treatment) %>%
  summarise(
    absorbed_PAR_se = sd(absorbed_PAR, na.rm = TRUE) / sqrt(n()),
    absorbed_PAR = mean(absorbed_PAR, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(species_treatment = paste(species_name, "-", Treatment),
    species_treatment = factor(species_treatment, levels = c(
      paste("Cereal -", levels(Treatment)),
      paste("Legume -", levels(Treatment)),
      paste("Weed -", levels(Treatment)))))

sim_PAR_SIL_A <- bind_rows(
  simulation_data_control_field_A %>% mutate(Treatment = paste0("ICSIL (", ic_sil, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_SILH_field_A %>% mutate(Treatment = paste0("HSIL (", hc_sil, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_SILL_field_A %>% mutate(Treatment = paste0("LSIL (", nc_sil, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_SILMH_field_A %>% mutate(Treatment = paste0("MHSIL (", mhc_sil, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_SILML_field_A %>% mutate(Treatment = paste0("MLSIL (", mlc_sil, ")"), species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed")))
) %>%
  mutate(Treatment = factor(Treatment, levels = c(
    paste0("LSIL (", nc_sil, ")"),
    paste0("MLSIL (", mlc_sil, ")"),
    paste0("ICSIL (", ic_sil, ")"),
    paste0("MHSIL (", mhc_sil, ")"),
    paste0("HSIL (", hc_sil, ")")
  ))) %>%
  dplyr::select(time, species_name, Treatment, absorbed_PAR, run_id) %>%
  group_by(time, species_name, Treatment) %>%
  summarise(
    absorbed_PAR_se = sd(absorbed_PAR, na.rm = TRUE) / sqrt(n()),
    absorbed_PAR = mean(absorbed_PAR, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(species_treatment = paste(species_name, "-", Treatment),
    species_treatment = factor(species_treatment, levels = c(
      paste("Cereal -", levels(Treatment)),
      paste("Legume -", levels(Treatment)),
      paste("Weed -", levels(Treatment)))))


# --- Apply outlier removal to absorbed PAR data to remove model artifact output ---

sim_PAR_T <- remove_time_series_outliers(sim_PAR_T, "absorbed_PAR")
sim_PAR_T <- remove_time_series_outliers(sim_PAR_T, "absorbed_PAR_se")
sim_PAR_TA <- remove_time_series_outliers(sim_PAR_TA, "absorbed_PAR")
sim_PAR_TA <- remove_time_series_outliers(sim_PAR_TA, "absorbed_PAR_se")
sim_PAR_LMA <- remove_time_series_outliers(sim_PAR_LMA, "absorbed_PAR")
sim_PAR_LMA <- remove_time_series_outliers(sim_PAR_LMA, "absorbed_PAR_se")
sim_PAR_SIL <- remove_time_series_outliers(sim_PAR_SIL, "absorbed_PAR")
sim_PAR_SIL <- remove_time_series_outliers(sim_PAR_SIL, "absorbed_PAR_se")
sim_PAR_T_A <- remove_time_series_outliers(sim_PAR_T_A, "absorbed_PAR")
sim_PAR_T_A <- remove_time_series_outliers(sim_PAR_T_A, "absorbed_PAR_se")
sim_PAR_TA_A <- remove_time_series_outliers(sim_PAR_TA_A, "absorbed_PAR")
sim_PAR_TA_A <- remove_time_series_outliers(sim_PAR_TA_A, "absorbed_PAR_se")
sim_PAR_LMA_A <- remove_time_series_outliers(sim_PAR_LMA_A, "absorbed_PAR")
sim_PAR_LMA_A <- remove_time_series_outliers(sim_PAR_LMA_A, "absorbed_PAR_se")
sim_PAR_SIL_A <- remove_time_series_outliers(sim_PAR_SIL_A, "absorbed_PAR")
sim_PAR_SIL_A <- remove_time_series_outliers(sim_PAR_SIL_A, "absorbed_PAR_se")


# --- Create absorbed PAR plots ---

end_values_PAR_T <- sim_PAR_T %>% filter(time == max(time))
plot_PAR_T <- ggplot(data = sim_PAR_T, aes(x = time, y = absorbed_PAR, color = species_treatment, fill = species_treatment)) +
  geom_ribbon(aes(ymin = absorbed_PAR - absorbed_PAR_se, ymax = absorbed_PAR + absorbed_PAR_se), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_text_repel(data = end_values_PAR_T, aes(x = time, y = absorbed_PAR, label = gsub(" \\(.*\\)", "", Treatment)),
    size = 3, hjust = 0, show.legend = FALSE, direction = "y",
    nudge_x = 5, xlim = c(NA, Inf), segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = color_values_T) +
  scale_fill_manual(name = "Treatment", values = color_values_T, guide = "none") +
  coord_cartesian(clip = "off") +
  labs(y = bquote("Absorbed PAR (\u03BCmol m"^-2*")"), x = "Time (days)") +
  theme_classic(base_size = 20) +
  theme(legend.position = "none", plot.margin = margin(5, 50, 5, 5))

end_values_PAR_T_A <- sim_PAR_T_A %>% filter(time == max(time))
plot_PAR_T_A <- ggplot(data = sim_PAR_T_A, aes(x = time, y = absorbed_PAR, color = species_treatment, fill = species_treatment)) +
  geom_ribbon(aes(ymin = absorbed_PAR - absorbed_PAR_se, ymax = absorbed_PAR + absorbed_PAR_se), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_text_repel(data = end_values_PAR_T_A, aes(x = time, y = absorbed_PAR, label = gsub(" \\(.*\\)", "", Treatment)),
    size = 3, hjust = 0, show.legend = FALSE, direction = "y",
    nudge_x = 5, xlim = c(NA, Inf), segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = color_values_T) +
  scale_fill_manual(name = "Treatment", values = color_values_T, guide = "none") +
  coord_cartesian(clip = "off") +
  labs(y = bquote("Absorbed PAR (\u03BCmol m"^-2*")"), x = "Time (days)") +
  theme_classic(base_size = 20) +
  theme(legend.position = "none", plot.margin = margin(5, 50, 5, 5))

end_values_PAR_TA <- sim_PAR_TA %>% filter(time == max(time))
plot_PAR_TA <- ggplot(data = sim_PAR_TA, aes(x = time, y = absorbed_PAR, color = species_treatment, fill = species_treatment)) +
  geom_ribbon(aes(ymin = absorbed_PAR - absorbed_PAR_se, ymax = absorbed_PAR + absorbed_PAR_se), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_text_repel(data = end_values_PAR_TA, aes(x = time, y = absorbed_PAR, label = gsub(" \\(.*\\)", "", Treatment)),
    size = 3, hjust = 0, show.legend = FALSE, direction = "y",
    nudge_x = 5, xlim = c(NA, Inf), segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = color_values_TA) +
  scale_fill_manual(name = "Treatment", values = color_values_TA, guide = "none") +
  coord_cartesian(clip = "off") +
  labs(y = bquote("Absorbed PAR (\u03BCmol m"^-2*")"), x = "Time (days)") +
  theme_classic(base_size = 20) +
  theme(legend.position = "none", plot.margin = margin(5, 50, 5, 5))

end_values_PAR_TA_A <- sim_PAR_TA_A %>% filter(time == max(time))
plot_PAR_TA_A <- ggplot(data = sim_PAR_TA_A, aes(x = time, y = absorbed_PAR, color = species_treatment, fill = species_treatment)) +
  geom_ribbon(aes(ymin = absorbed_PAR - absorbed_PAR_se, ymax = absorbed_PAR + absorbed_PAR_se), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_text_repel(data = end_values_PAR_TA_A, aes(x = time, y = absorbed_PAR, label = gsub(" \\(.*\\)", "", Treatment)),
    size = 3, hjust = 0, show.legend = FALSE, direction = "y",
    nudge_x = 5, xlim = c(NA, Inf), segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = color_values_TA) +
  scale_fill_manual(name = "Treatment", values = color_values_TA, guide = "none") +
  coord_cartesian(clip = "off") +
  labs(y = bquote("Absorbed PAR (\u03BCmol m"^-2*")"), x = "Time (days)") +
  theme_classic(base_size = 20) +
  theme(legend.position = "none", plot.margin = margin(5, 50, 5, 5))

end_values_PAR_LMA <- sim_PAR_LMA %>% filter(time == max(time))
plot_PAR_LMA <- ggplot(data = sim_PAR_LMA, aes(x = time, y = absorbed_PAR, color = species_treatment, fill = species_treatment)) +
  geom_ribbon(aes(ymin = absorbed_PAR - absorbed_PAR_se, ymax = absorbed_PAR + absorbed_PAR_se), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_text_repel(data = end_values_PAR_LMA, aes(x = time, y = absorbed_PAR, label = gsub(" \\(.*\\)", "", Treatment)),
    size = 3, hjust = 0, show.legend = FALSE, direction = "y",
    nudge_x = 5, xlim = c(NA, Inf), segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = color_values_LMA) +
  scale_fill_manual(name = "Treatment", values = color_values_LMA, guide = "none") +
  coord_cartesian(clip = "off") +
  labs(y = bquote("Absorbed PAR (\u03BCmol m"^-2*")"), x = "Time (days)") +
  theme_classic(base_size = 20) +
  theme(legend.position = "none", plot.margin = margin(5, 50, 5, 5))

end_values_PAR_LMA_A <- sim_PAR_LMA_A %>% filter(time == max(time))
plot_PAR_LMA_A <- ggplot(data = sim_PAR_LMA_A, aes(x = time, y = absorbed_PAR, color = species_treatment, fill = species_treatment)) +
  geom_ribbon(aes(ymin = absorbed_PAR - absorbed_PAR_se, ymax = absorbed_PAR + absorbed_PAR_se), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_text_repel(data = end_values_PAR_LMA_A, aes(x = time, y = absorbed_PAR, label = gsub(" \\(.*\\)", "", Treatment)),
    size = 3, hjust = 0, show.legend = FALSE, direction = "y",
    nudge_x = 5, xlim = c(NA, Inf), segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = color_values_LMA) +
  scale_fill_manual(name = "Treatment", values = color_values_LMA, guide = "none") +
  coord_cartesian(clip = "off") +
  labs(y = bquote("Absorbed PAR (\u03BCmol m"^-2*")"), x = "Time (days)") +
  theme_classic(base_size = 20) +
  theme(legend.position = "none", plot.margin = margin(5, 50, 5, 5))

end_values_PAR_SIL <- sim_PAR_SIL %>% filter(time == max(time))
plot_PAR_SIL <- ggplot(data = sim_PAR_SIL, aes(x = time, y = absorbed_PAR, color = species_treatment, fill = species_treatment)) +
  geom_ribbon(aes(ymin = absorbed_PAR - absorbed_PAR_se, ymax = absorbed_PAR + absorbed_PAR_se), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_text_repel(data = end_values_PAR_SIL, aes(x = time, y = absorbed_PAR, label = gsub(" \\(.*\\)", "", Treatment)),
    size = 3, hjust = 0, show.legend = FALSE, direction = "y",
    nudge_x = 5, xlim = c(NA, Inf), segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = color_values_SIL) +
  scale_fill_manual(name = "Treatment", values = color_values_SIL, guide = "none") +
  coord_cartesian(clip = "off") +
  labs(y = bquote("Absorbed PAR (\u03BCmol m"^-2*")"), x = "Time (days)") +
  theme_classic(base_size = 20) +
  theme(legend.position = "none", plot.margin = margin(5, 50, 5, 5))

end_values_PAR_SIL_A <- sim_PAR_SIL_A %>% filter(time == max(time))
plot_PAR_SIL_A <- ggplot(data = sim_PAR_SIL_A, aes(x = time, y = absorbed_PAR, color = species_treatment, fill = species_treatment)) +
  geom_ribbon(aes(ymin = absorbed_PAR - absorbed_PAR_se, ymax = absorbed_PAR + absorbed_PAR_se), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_text_repel(data = end_values_PAR_SIL_A, aes(x = time, y = absorbed_PAR, label = gsub(" \\(.*\\)", "", Treatment)),
    size = 3, hjust = 0, show.legend = FALSE, direction = "y",
    nudge_x = 5, xlim = c(NA, Inf), segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = color_values_SIL) +
  scale_fill_manual(name = "Treatment", values = color_values_SIL, guide = "none") +
  coord_cartesian(clip = "off") +
  labs(y = bquote("Absorbed PAR (\u03BCmol m"^-2*")"), x = "Time (days)") +
  theme_classic(base_size = 20) +
  theme(legend.position = "none", plot.margin = margin(5, 50, 5, 5))


# === Combine and Save Plots ===

plot_T_combined <- plot_LAI_T +
  plot_LAI_T_A +
  plot_PAR_T +
  plot_PAR_T_A +
  plot_layout(ncol = 2) +
  plot_annotation(
    tag_levels = "a",
    caption = paste0("HT = High tiller number (", nc_tillers, ");  MHT = Med-high tiller number (", mlc_tillers, ");  ICT = Intercrop tiller number (", ic_tillers, ");  MLT = Med-low tiller number (", mhc_tillers, ");  LT = Low tiller number (", hc_tillers, ")")
  ) &
  theme(plot.caption = element_text(size = 12, hjust = 0.5, margin = margin(t = 10)))

plot_TA_combined <- plot_LAI_TA +
  plot_LAI_TA_A +
  plot_PAR_TA +
  plot_PAR_TA_A +
  plot_layout(ncol = 2) +
  plot_annotation(
    tag_levels = "a",
    caption = paste0("HTA = High tiller angle (", nc_angle, "\u00B0);  MHTA = Med-high tiller angle (", mlc_angle, "\u00B0);  ICTA = Intercrop tiller angle (", ic_angle, "\u00B0);  MLTA = Med-low tiller angle (", mhc_angle, "\u00B0);  LTA = Low tiller angle (", hc_angle, "\u00B0)")
  ) &
  theme(plot.caption = element_text(size = 12, hjust = 0.5, margin = margin(t = 10)))

plot_LMA_combined <- plot_LAI_LMA +
  plot_LAI_LMA_A +
  plot_PAR_LMA +
  plot_PAR_LMA_A +
  plot_layout(ncol = 2) +
  plot_annotation(
    tag_levels = "a",
    caption = paste0("LSLA = Low SLA (", nc_lma, ");  MLSLA = Med-low SLA (", mlc_lma, ");  ICSLA = Intercrop SLA (", ic_lma, ");  MHSLA = Med-high SLA (", mhc_lma, ");  HSLA = High SLA (", hc_lma, ")")
  ) &
  theme(plot.caption = element_text(size = 12, hjust = 0.5, margin = margin(t = 10)))

plot_SIL_combined <- plot_LAI_SIL +
  plot_LAI_SIL_A +
  plot_PAR_SIL +
  plot_PAR_SIL_A +
  plot_layout(ncol = 2) +
  plot_annotation(
    tag_levels = "a",
    caption = paste0("LSIL = Low SIL (", nc_sil, ");  MLSIL = Med-low SIL (", mlc_sil, ");  ICSIL = Intercrop SIL (", ic_sil, ");  MHSIL = Med-high SIL (", mhc_sil, ");  HSIL = High SIL (", hc_sil, ")")
  ) &
  theme(plot.caption = element_text(size = 12, hjust = 0.5, margin = margin(t = 10)))

# --- Save ---

dir.create("figures", showWarnings = FALSE)
dir.create("figures/field_traits", showWarnings = FALSE)

png("figures/field_traits/plot_T_field_traits.png", units = "px", width = 4500, height = 3500, res = 300)
plot_T_combined
dev.off()

png("figures/field_traits/plot_TA_field_traits.png", units = "px", width = 4500, height = 3500, res = 300)
plot_TA_combined
dev.off()

png("figures/field_traits/plot_LMA_field_traits.png", units = "px", width = 4500, height = 3500, res = 300)
plot_LMA_combined
dev.off()

png("figures/field_traits/plot_SIL_field_traits.png", units = "px", width = 4500, height = 3500, res = 300)
plot_SIL_combined
dev.off()
