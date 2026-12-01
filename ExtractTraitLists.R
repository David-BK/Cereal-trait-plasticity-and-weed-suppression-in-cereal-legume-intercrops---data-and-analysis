# ============================================================================
# ExtractTraitLists.R
#
# Extracts cereal trait time series from FSPM simulation outputs across
# different cropping scenarios (sole crop, intercrop, with/without weeds).
# Traits extracted: elongation plasticity coefficient, leaf mass area (LMA),
# branch angle, bottom red:far-red ratio, and assimilation.
# Trait tables are written to tab-delimited text files for downstream use
# as prescribed input trajectories.
# ============================================================================

rm(list = ls())

library(tidyverse)

#setwd(".")


# === Load Simulation Data ===

simulation_data_sole_cereal_weeds_double <- read_delim("data_sim_stage_1/C_W_double/data_plants.txt", delim = "\t", col_names = TRUE)
simulation_data_sole_cereal_weeds <- read_delim("data_sim_stage_1/C_W/data_plants.txt", delim = "\t", col_names = TRUE)
simulation_data_intercrop_weeds <- read_delim("data_sim_stage_1/CL_W/data_plants.txt", delim = "\t", col_names = TRUE)
simulation_data_CSolo <- read_delim("data_sim_stage_1/C_solo/data_plants.txt", delim = "\t", col_names = TRUE)
simulation_data_intercrop_half <- read_delim("data_sim_stage_1/CL_half/data_plants.txt", delim = "\t", col_names = TRUE)


# === Extract Traits Per Scenario ===
# Each block filters for cereal, aggregates traits by time step, and applies
# scenario-specific corrections to LMA and/or branch angle where needed.

# --- Intercrop with weeds ---
extracted_data_intercrop_weeds <- simulation_data_intercrop_weeds %>%
  filter(species_name == "cereal") %>%
  group_by(time) %>%
  summarise(
    elongation_plasticity_coef = mean(elongation_plasticity_coef, na.rm = TRUE),
    leaf_mass_area = mean(leaf_mass_area, na.rm = TRUE),
    branch_angle = mean(branch_angle, na.rm = TRUE),
    bottom_rfr_ratio = mean(bottom_rfr_ratio, na.rm = TRUE),
    assimilated = mean(assimilated, na.rm = TRUE),
    .groups = "drop"
  )

# --- Sole cereal with weeds (double density) ---
extracted_data_sole_cereal_weeds_double <- simulation_data_sole_cereal_weeds_double %>%
  filter(species_name == "cereal") %>%
  group_by(time) %>%
  summarise(
    elongation_plasticity_coef = mean(elongation_plasticity_coef, na.rm = TRUE),
    leaf_mass_area = mean(leaf_mass_area, na.rm = TRUE),
    branch_angle = mean(branch_angle, na.rm = TRUE),
    bottom_rfr_ratio = mean(bottom_rfr_ratio, na.rm = TRUE),
    assimilated = mean(assimilated, na.rm = TRUE),
    .groups = "drop"
  )

# --- Sole cereal with weeds ---
extracted_data_sole_cereal_weeds <- simulation_data_sole_cereal_weeds %>%
  filter(species_name == "cereal") %>%
  group_by(time) %>%
  summarise(
    elongation_plasticity_coef = mean(elongation_plasticity_coef, na.rm = TRUE),
    leaf_mass_area = mean(leaf_mass_area, na.rm = TRUE),
    branch_angle = mean(branch_angle, na.rm = TRUE),
    bottom_rfr_ratio = mean(bottom_rfr_ratio, na.rm = TRUE),
    assimilated = mean(assimilated, na.rm = TRUE),
    .groups = "drop"
  )

# --- Sole cereal (solo) ---
extracted_data_solo_cereal <- simulation_data_CSolo %>%
  filter(species_name == "cereal") %>%
  group_by(time) %>%
  summarise(
    elongation_plasticity_coef = mean(elongation_plasticity_coef, na.rm = TRUE),
    leaf_mass_area = mean(leaf_mass_area, na.rm = TRUE),
    branch_angle = mean(branch_angle, na.rm = TRUE),
    bottom_rfr_ratio = mean(bottom_rfr_ratio, na.rm = TRUE),
    assimilated = mean(assimilated, na.rm = TRUE),
    .groups = "drop"
  )

# --- Intercrop at half density ---
extracted_data_intercrop_half <- simulation_data_intercrop_half %>%
  filter(species_name == "cereal") %>%
  group_by(time) %>%
  summarise(
    elongation_plasticity_coef = mean(elongation_plasticity_coef, na.rm = TRUE),
    leaf_mass_area = mean(leaf_mass_area, na.rm = TRUE),
    branch_angle = mean(branch_angle, na.rm = TRUE),
    bottom_rfr_ratio = mean(bottom_rfr_ratio, na.rm = TRUE),
    assimilated = mean(assimilated, na.rm = TRUE),
    .groups = "drop"
  )


# === Write Trait Tables to Files ===

write.table(extracted_data_intercrop_weeds, "SIL_LMA_BA_BRFR_A_intercrop_weeds.txt",
            row.names = FALSE, col.names = FALSE, sep = "\t")
write.table(extracted_data_sole_cereal_weeds_double, "SIL_LMA_BA_BRFR_A_sole_cereal_weeds_double.txt",
            row.names = FALSE, col.names = FALSE, sep = "\t")
write.table(extracted_data_sole_cereal_weeds, "SIL_LMA_BA_BRFR_A_sole_cereal_weeds.txt",
            row.names = FALSE, col.names = FALSE, sep = "\t")
write.table(extracted_data_solo_cereal, "SIL_LMA_BA_BRFR_A_solo_cereal.txt",
            row.names = FALSE, col.names = FALSE, sep = "\t")
write.table(extracted_data_intercrop_half, "SIL_LMA_BA_BRFR_A_intercrop_half.txt",
            row.names = FALSE, col.names = FALSE, sep = "\t")
