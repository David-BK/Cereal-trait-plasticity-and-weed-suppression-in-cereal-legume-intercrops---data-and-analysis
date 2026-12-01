# =============================================================================
# Validation.R
#
# Model validation script for the cereal trait plasticity study.
# Compares FSPM simulation outputs against 2023 field experiment data for:
#   - Above-ground biomass (sole crops and intercrop)
#   - Grain yield
#   - Tiller number and shoot density
#   - Tiller angle
#   - Plant height (canopy and individual plant)
#   - Specific leaf area (SLA)
#   - Specific internode length (SIL)
#   - Bottom R:FR ratio
#   - Branch angle over time
#
# Data sources:
#   - Simulation output from data_sim_val/ directory
#   - Field experiment data from data_traits_2023.xlsx
# =============================================================================

rm(list = ls())

library(tidyverse)
library(ggplot2)
library(readxl)
library(RColorBrewer)
library(patchwork)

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
                   "Measured T" = colour_vector[1],
                   "Measured 1T:1F" = colour_vector[3],
                   "T" = colour_vector[1],
                   "1T:1F" = colour_vector[3],
                   "1" = colour_vector[1],
                   "2" = colour_vector[2])


# === Temperature and Growing Degree Days ===

sowingDate2023 <- as.Date("2023-03-02")
finalHarvestDate2023 <- as.Date("2023-07-18")

tempData2023 <- read_delim("TempData2023.txt") %>%
  mutate(Time = as.integer(as.Date(Date) - sowingDate2023))

cumulativeTemp2023 <- ((tempData2023$TMin + tempData2023$TMax) / 2)
cumulativeTemp2023[which(cumulativeTemp2023 < 0.0)] <- 0
cumulativeTemp2023 <- cumsum(cumulativeTemp2023)

GDDTriticale2023 <- ((tempData2023$TMin + tempData2023$TMax) / 2) - 2
GDDTriticale2023[which(GDDTriticale2023 < 0)] = 0
GDDFaba2023 <- ((tempData2023$TMin + tempData2023$TMax) / 2) - 1
GDDFaba2023[which(GDDFaba2023 < 0)] = 0
cumulGDDTriticale2023 <- cumsum(GDDTriticale2023)
cumulGDDFaba2023 <- cumsum(GDDFaba2023)

tempData2023 <- tempData2023 %>%
  mutate(CumulTemp = cumulativeTemp2023,
         CumulGDDT = cumulGDDTriticale2023,
         CumulGDDF = cumulGDDFaba2023)


# === Load Simulation Data ===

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

# --- Plant-level data ---
simulation_data_sole_cereal_val <- load_multi_files("data_sim_val/new/C_val", "data_plants")
simulation_data_sole_legume_val <- load_multi_files("data_sim_val/new/L_val", "data_plants")
simulation_data_intercrop_val <- load_multi_files("data_sim_val/new/CL_val", "data_plants")

# --- Field-level data ---
simulation_data_sole_cereal_val_field <- load_multi_files("data_sim_val/new/C_val", "data_field")
simulation_data_sole_legume_val_field <- load_multi_files("data_sim_val/new/L_val", "data_field")
simulation_data_intercrop_val_field <- load_multi_files("data_sim_val/new/CL_val", "data_field")


# =============================================================================
#  VALIDATION
# =============================================================================

# === Biomass ===

simulation_biomass_sole <- bind_rows(
  simulation_data_sole_cereal_val_field %>%
    mutate(species_name = "cereal"),
  simulation_data_sole_legume_val_field %>%
    mutate(species_name = "legume")
) %>%
  dplyr::select(
    time,
    time_tc,
    species_name,
    above_ground_biomass,
    run_id) %>%
  group_by(time, time_tc, species_name) %>%
  summarise(
    biomass_mean = mean(above_ground_biomass, na.rm = TRUE),
    biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

simulation_biomass_int <- simulation_data_intercrop_val_field %>%
  mutate(species_name = ifelse(species == 1, "cereal", "legume")) %>%
  dplyr::select(
    time,
    time_tc,
    species_name,
    above_ground_biomass,
    run_id) %>%
  group_by(time, time_tc, species_name) %>%
  summarise(
    biomass_mean = mean(above_ground_biomass, na.rm = TRUE),
    biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

# --- Experimental biomass data ---

field_biomass_1 <- read_xlsx("data_biomass_2023.xlsx", sheet = "BiomassA1", range = "A1:M41", col_names = TRUE) %>%
  mutate(DAS = as.integer(as.Date(HarvestDate) - sowingDate2023)) %>%
  mutate(Time = tempData2023$CumulTemp[match(DAS, tempData2023$Time)],
         GDDT = tempData2023$CumulGDDT[match(DAS, tempData2023$Time)],
         GDDF = tempData2023$CumulGDDF[match(DAS, tempData2023$Time)]) %>%
  mutate(TriticaleBiomass = ifelse(is.na(TriticaleBiomass) & grepl("T", Treatment), TriticaleBiomassA + TriticaleBiomassM, TriticaleBiomass),
         FabaBiomass = ifelse(is.na(FabaBiomass) & grepl("T", Treatment), FabaBiomassA + FabaBiomassM, FabaBiomass)) %>%
  dplyr::select(Plot, Treatment, Time, GDDT, GDDF, TriticaleBiomass, FabaBiomass) %>%
  filter(Treatment %in% c("T", "F", "1T:1F"))

field_biomass_2 <- read_xlsx("data_biomass_2023.xlsx", sheet = "BiomassA2", range = "A1:M81", col_names = TRUE) %>%
  mutate(DAS = as.integer(as.Date(HarvestDate) - sowingDate2023)) %>%
  mutate(Time = tempData2023$CumulTemp[match(DAS, tempData2023$Time)],
         GDDT = tempData2023$CumulGDDT[match(DAS, tempData2023$Time)],
         GDDF = tempData2023$CumulGDDF[match(DAS, tempData2023$Time)]) %>%
  mutate(TriticaleBiomass = ifelse(is.na(TriticaleBiomass) & grepl("T", Treatment), TriticaleBiomassA + TriticaleBiomassM, TriticaleBiomass),
         FabaBiomass = ifelse(is.na(FabaBiomass) & grepl("T", Treatment), FabaBiomassA + FabaBiomassM, FabaBiomass)) %>%
  dplyr::select(Plot, Treatment, Weeds, Time, GDDT, GDDF, TriticaleBiomass, FabaBiomass) %>%
  filter(Treatment %in% c("T", "F", "1T:1F") & Weeds == "N") %>%
  dplyr::select(-Weeds)

field_biomass_3 <- read_xlsx("data_biomass_2023.xlsx", sheet = "FinalHarvestA", range = "A1:AJ81", col_names = TRUE) %>%
  dplyr::select(Plot, Treatment, Block, Weeds,
                "BiomassTriticaleA",
                "BiomassTriticaleM",
                "BiomassTriticale",
                "BiomassFabaA",
                "BiomassFabaM",
                "BiomassFaba",
                "BiomassSeedsTriticaleA",
                "BiomassSeedsTriticaleM",
                "BiomassSeedsTriticale",
                "BiomassSeedsFabaA",
                "BiomassSeedsFabaM",
                "BiomassSeedsFaba") %>%
  rename("BiomassTA" = "BiomassTriticaleA",
         "BiomassTM" = "BiomassTriticaleM",
         "BiomassT" = "BiomassTriticale",
         "BiomassFA" = "BiomassFabaA",
         "BiomassFM" = "BiomassFabaM",
         "BiomassF" = "BiomassFaba",
         "YieldTA" = "BiomassSeedsTriticaleA",
         "YieldTM" = "BiomassSeedsTriticaleM",
         "YieldT" = "BiomassSeedsTriticale",
         "YieldFA" = "BiomassSeedsFabaA",
         "YieldFM" = "BiomassSeedsFabaM",
         "YieldF" = "BiomassSeedsFaba") %>%
  mutate(BiomassTA = as.numeric(BiomassTA),
         BiomassTM = as.numeric(BiomassTM),
         BiomassT = as.numeric(BiomassT),
         BiomassFA = as.numeric(BiomassFA),
         BiomassFM = as.numeric(BiomassFM),
         BiomassF = as.numeric(BiomassF),
         YieldTA = as.numeric(YieldTA),
         YieldTM = as.numeric(YieldTM),
         YieldT = as.numeric(YieldT),
         YieldFA = as.numeric(YieldFA),
         YieldFM = as.numeric(YieldFM),
         YieldF = as.numeric(YieldF)) %>%
  mutate(YieldT = ifelse(is.na(YieldT) & grepl("T", Treatment), YieldTA + YieldTM, YieldT),
         YieldF = ifelse(is.na(YieldF) & grepl("T", Treatment), YieldFA + YieldFM, YieldF),
         BiomassT = ifelse(is.na(BiomassT) & grepl("T", Treatment), BiomassTA + BiomassTM, BiomassT),
         BiomassF = ifelse(is.na(BiomassF) & grepl("T", Treatment), BiomassFA + BiomassFM, BiomassF)) %>%
  mutate(BiomassT = BiomassT + YieldT,
         BiomassF = BiomassF + YieldF) %>%
  arrange(Plot) %>%
  dplyr::select(Plot, Treatment, Block, Weeds, BiomassT, BiomassF) %>%
  mutate(DAS = as.integer(as.Date(finalHarvestDate2023) - sowingDate2023)) %>%
  mutate(Time = tempData2023$CumulTemp[match(DAS, tempData2023$Time)],
         GDDT = tempData2023$CumulGDDT[match(DAS, tempData2023$Time)],
         GDDF = tempData2023$CumulGDDF[match(DAS, tempData2023$Time)]) %>%
  dplyr::select(Plot, Treatment, Weeds, Time, GDDT, GDDF, BiomassT, BiomassF) %>%
  filter(Treatment %in% c("T", "F", "1T:1F") & Weeds == "N") %>%
  dplyr::select(-Weeds) %>%
  rename(TriticaleBiomass = BiomassT,
         FabaBiomass = BiomassF)

field_biomass <- bind_rows(field_biomass_1, field_biomass_2, field_biomass_3) %>%
  pivot_longer(cols = c(TriticaleBiomass, FabaBiomass), names_to = "species_name", values_to = "biomass") %>%
  mutate(species_name = ifelse(species_name == "TriticaleBiomass", "cereal", "legume"))

# --- Biomass plots ---

plot_biomass_sole <- ggplot() +
  geom_ribbon(data = simulation_biomass_sole, aes(x = time_tc, ymin = biomass_mean - biomass_se, ymax = biomass_mean + biomass_se, fill = species_name), alpha = 0.2, show.legend = FALSE) +
  geom_line(data = simulation_biomass_sole, aes(x = time_tc, y = biomass_mean, color = species_name), linewidth = 1) +
  geom_point(data = filter(field_biomass, Treatment %in% c("T", "F")), aes(x = Time, y = biomass, color = species_name), shape = 1, size = 1.5, stroke = 1.2) +
  scale_color_manual(name = "Crop", values = model_colors) +
  scale_fill_manual(name = "Crop", values = model_colors) +
  labs(
    y = bquote("Above-ground biomass (g m"^-2*")"),
    x = "Cumulative temperature (°C)",
  ) +
  theme_classic(base_size = 25) +
  ylim(c(0, 1500))

plot_biomass_int <- ggplot() +
  geom_ribbon(data = simulation_biomass_int, aes(x = time_tc, ymin = biomass_mean - biomass_se, ymax = biomass_mean + biomass_se, fill = species_name), alpha = 0.2, show.legend = FALSE) +
  geom_line(data = simulation_biomass_int, aes(x = time_tc, y = biomass_mean, color = species_name), linewidth = 1) +
  geom_point(data = filter(field_biomass, Treatment %in% c("1T:1F")), aes(x = Time, y = biomass, color = species_name), shape = 1, size = 1.5, stroke = 1.2) +
  scale_color_manual(name = "Crop", values = model_colors) +
  scale_fill_manual(name = "Crop", values = model_colors) +
  labs(
    y = bquote("Above-ground biomass (g m"^-2*")"),
    x = "Cumulative temperature (°C)",
  ) +
  theme_classic(base_size = 25) +
  ylim(c(0, 1500))

plot_biomass <- plot_biomass_sole + plot_biomass_int +
  plot_layout(ncol = 2, guides = "collect", axis_titles = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(legend.position = "bottom")

# --- Table S.5: nRMSE and PBIAS for biomass validation ---
# The model was parameterised on sole-crop data, so the 1T:1F intercrop is
# the independent validation set (see Methods 2.4). Each field observation
# is paired with the simulated value at the nearest cumulative temperature
# (time_tc), separately per crop and per harvest timepoint.
# nRMSE = 100 * sqrt(mean((sim - obs)^2)) / mean(obs)
# PBIAS = 100 * sum(sim - obs) / sum(obs)

match_nearest_biomass <- function(time_obs, species, sim_df) {
  mapply(function(t, sp) {
    sim_sub <- sim_df[sim_df$species_name == sp, ]
    sim_sub$biomass_mean[which.min(abs(sim_sub$time_tc - t))]
  }, time_obs, species)
}

validation_data_int <- bind_rows(
  field_biomass_1 %>% mutate(Harvest = "First harvest"),
  field_biomass_2 %>% mutate(Harvest = "Second harvest"),
  field_biomass_3 %>% mutate(Harvest = "Third harvest")
) %>%
  filter(Treatment == "1T:1F") %>%
  pivot_longer(cols = c(TriticaleBiomass, FabaBiomass), names_to = "species_name", values_to = "biomass_obs") %>%
  mutate(species_name = ifelse(species_name == "TriticaleBiomass", "cereal", "legume")) %>%
  filter(!is.na(biomass_obs)) %>%
  mutate(biomass_sim = match_nearest_biomass(Time, species_name, simulation_biomass_int))

table_S5 <- validation_data_int %>%
  group_by(species_name, Harvest) %>%
  summarise(
    Mean_observed = mean(biomass_obs, na.rm = TRUE),
    Mean_simulated = mean(biomass_sim, na.rm = TRUE),
    nRMSE = 100 * sqrt(mean((biomass_sim - biomass_obs)^2, na.rm = TRUE)) / mean(biomass_obs, na.rm = TRUE),
    PBIAS = 100 * sum(biomass_sim - biomass_obs, na.rm = TRUE) / sum(biomass_obs, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    Crop = ifelse(species_name == "cereal", "Cereal", "Legume"),
    Timepoint = factor(Harvest, levels = c("First harvest", "Second harvest", "Third harvest"))
  ) %>%
  arrange(Crop, Timepoint) %>%
  dplyr::select(Crop, Timepoint, Mean_observed, Mean_simulated, nRMSE, PBIAS)

table_S5

# === Tillering ===

simulation_tillers_sole <- simulation_data_sole_cereal_val_field %>%
  mutate(species_name = "cereal") %>%
  dplyr::select(
    time,
    time_tc,
    species_name,
    nbranches,
    run_id)

simulation_tillers_int <- simulation_data_intercrop_val_field %>%
  filter(species == 1) %>%
  mutate(species_name = "cereal") %>%
  dplyr::select(
    time,
    time_tc,
    species_name,
    nbranches,
    run_id)

simulation_tillers <- bind_rows(
  simulation_tillers_sole %>%
    mutate(Treatment = "Simulated T"),
  simulation_tillers_int %>%
    mutate(Treatment = "Simulated 1T:1F")
) %>%
  group_by(time, time_tc, species_name, Treatment) %>%
  summarise(
    nbranches_mean = mean(nbranches, na.rm = TRUE),
    nbranches_se = sd(nbranches, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

# --- Shoot density ---

simulation_shoots_sole <- simulation_data_sole_cereal_val %>%
  dplyr::select(
    time,
    time_tc,
    species_name,
    plant_area,
    nbranches,
    run_id) %>%
  mutate(nshoots = (nbranches + 1) / plant_area)

simulation_shoots_int <- simulation_data_intercrop_val %>%
  filter(species == 1) %>%
  dplyr::select(
    time,
    time_tc,
    species_name,
    plant_area,
    nbranches,
    run_id) %>%
  mutate(nshoots = (nbranches + 1) / plant_area)

simulation_shoots <- bind_rows(
  simulation_shoots_sole %>%
    mutate(Treatment = "Simulated T") %>%
    mutate(nshoots = (nbranches + 1) / plant_area),
  simulation_shoots_int %>%
    mutate(Treatment = "Simulated 1T:1F")
) %>%
  group_by(time_tc, species_name, Treatment) %>%
  summarise(
    nshoots_mean = mean(nshoots, na.rm = TRUE),
    nshoots_se = sd(nshoots, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

# --- Experimental tillering data ---

data_tillering_2023 <- read_xlsx("data_traits_2023.xlsx", sheet = "TilleringA", range = "A1:H1046", col_names = TRUE) %>%
  mutate(DAS = as.integer(as.Date(Date) - sowingDate2023)) %>%
  mutate(Time = tempData2023$CumulTemp[match(DAS, tempData2023$Time)]) %>%
  dplyr::select(Plot, Block, Treatment, Weeds, Time, Nshoots) %>%
  mutate(NShoots = Nshoots * (10 / 3) * 8) %>%
  filter(Treatment %in% c("T", "F", "1T:1F") & Weeds == "N")
# Shoots per m2 of cereal row (shoots per 30 cm x (10/3) x 8 rows), the same
# basis as the simulated (nbranches + 1) / plant_area

data_tillering_2023_shoots_plot <- data_tillering_2023 %>%
  mutate(Treatment = case_when(
    Treatment == "1T:1F" ~ "Measured 1T:1F",
    Treatment == "T" ~ "Measured T"
  ))

# --- Shoots and tillers plots ---

plot_shoots <- ggplot() +
  geom_ribbon(data = simulation_shoots,
              aes(x = time_tc, ymin = nshoots_mean - nshoots_se, ymax = nshoots_mean + nshoots_se, fill = Treatment),
              alpha = 0.2, show.legend = FALSE) +
  geom_line(data = simulation_shoots,
            aes(x = time_tc, y = nshoots_mean, colour = Treatment), linewidth = 1) +
  geom_boxplot(data = data_tillering_2023_shoots_plot,
               aes(x = Time, y = NShoots, colour = Treatment, group = interaction(Time, Treatment)),
               fill = NA, position = position_dodge(width = 50), width = 40, outlier.shape = NA) +
  scale_color_manual(name = "Crop", values = model_colors) +
  scale_fill_manual(name = "Crop", values = model_colors) +
  theme_classic(base_size = 25) +
  labs(
    y = bquote("Shoot density (shoots m"^-2*")"),
    x = "Cumulative temperature (°C)"
  ) +
  xlim(c(0, 1400))

# Fig. S.7: shoots m-2 with the simulated tillers per plant on a second axis
# (shoots m-2 = (tillers + 1) / plant_area of the simulated sole cereal)
shoots_per_tiller_axis <- 1 / mean(simulation_data_sole_cereal_val$plant_area, na.rm = TRUE)   # plants per m2 in the model
plot_shoots_tillers <- plot_shoots +
  scale_y_continuous(sec.axis = sec_axis(~ . / shoots_per_tiller_axis - 1, name = "Number of tillers"))

plot_tillers <- ggplot() +
  geom_ribbon(data = simulation_tillers,
              aes(x = time_tc, ymin = nbranches_mean - nbranches_se, ymax = nbranches_mean + nbranches_se, fill = Treatment),
              alpha = 0.2, show.legend = FALSE) +
  geom_line(data = simulation_tillers, aes(x = time_tc, y = nbranches_mean, colour = Treatment), linewidth = 1) +
  scale_color_manual(name = "Crop", values = model_colors) +
  scale_fill_manual(name = "Crop", values = model_colors) +
  theme_classic(base_size = 25) +
  labs(
    y = "Number of tillers",
    x = "Cumulative temperature (°C)"
  )


# === Tiller Angle ===

# Note: reuses variable names simulation_tillers_sole and simulation_tillers_int
simulation_tillers_sole <- simulation_data_sole_cereal_val_field %>%
  mutate(species_name = "cereal") %>%
  dplyr::select(
    time,
    time_tc,
    species_name,
    branch_angle,
    run_id)

simulation_tillers_int <- simulation_data_intercrop_val_field %>%
  filter(species == 1) %>%
  mutate(species_name = "cereal") %>%
  dplyr::select(
    time,
    time_tc,
    species_name,
    branch_angle,
    run_id)

simulation_branch_angle_plant_sole <- simulation_data_sole_cereal_val %>%
  dplyr::select(
    time,
    time_tc,
    species_name,
    plant_area,
    mean_branch_angle,
    run_id) %>%
  rename(branch_angle = mean_branch_angle)

simulation_branch_angle_plant_int <- simulation_data_intercrop_val %>%
  filter(species == 1) %>%
  dplyr::select(
    time,
    time_tc,
    species_name,
    plant_area,
    mean_branch_angle,
    run_id) %>%
  rename(branch_angle = mean_branch_angle)

simulation_branch_angle <- bind_rows(
  simulation_tillers_sole %>%
    mutate(Treatment = "Simulated T"),
  simulation_tillers_int %>%
    mutate(Treatment = "Simulated 1T:1F")
) %>%
  group_by(time_tc, Treatment) %>%
  summarise(
    branch_angle_mean = mean(branch_angle, na.rm = TRUE),
    branch_angle_se = sd(branch_angle, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  ) %>%
  mutate(Treatment = factor(Treatment, levels = c("Simulated T", "Simulated 1T:1F")))

# --- Experimental tiller angle data ---

data_tillering_2023 <- read_xlsx("data_traits_2023.xlsx", sheet = "TillerAngleA", range = "A1:G421", col_names = TRUE) %>%
  filter(Weeds == "N") %>%
  dplyr::select(Plot, Treatment, RowType, Block, Angle) %>%
  rename(TillerAngle = Angle) %>%
  mutate(Treatment = case_when(
    Treatment == "3T:1F" & RowType == "Middle" ~ "3T:1F-Middle",
    Treatment == "3T:1F" & RowType == "Adjacent" ~ "3T:1F-Edge",
    TRUE ~ Treatment
  )) %>%
  mutate(
    TillerAngle = as.numeric(TillerAngle),
    Treatment = factor(Treatment, levels = c("T", "T+", "F", "F+", "1T:1F", "1T:1F-M", "1T:3F", "3T:1F-Middle", "3T:1F-Edge"))
  ) %>%
  dplyr::select(Treatment, Block, TillerAngle) %>%
  filter(!is.na(TillerAngle)) %>%
  mutate(CropType = ifelse(Treatment %in% c("T", "T+"), "Sole cereal", "Intercrop")) %>%
  filter(Treatment %in% c("T", "1T:1F"))

data_tillering_2023_mean <- data_tillering_2023 %>%
  group_by(Treatment) %>%
  summarise(
    TillerAngleMean = mean(TillerAngle, na.rm = TRUE),
    TillerAngleSE = sd(TillerAngle, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  ) %>%
  mutate(CropType = ifelse(Treatment %in% c("T", "T+"), "Sole cereal", "Intercrop")) %>%
  mutate(Treatment = factor(Treatment, levels = c("T", "1T:1F")))

# --- Tiller angle plot ---

plot_tiller_angle <- ggplot() +
  geom_bar(data = filter(simulation_branch_angle, time_tc == unique(simulation_branch_angle$time_tc)[84]), aes(x = Treatment, y = branch_angle_mean, fill = Treatment), stat = "identity", position = position_dodge(0.9)) +
  geom_errorbar(data = filter(simulation_branch_angle, time_tc == unique(simulation_branch_angle$time_tc)[84]), aes(x = Treatment, ymin = branch_angle_mean - branch_angle_se, ymax = branch_angle_mean + branch_angle_se), width = 0.2, position = position_dodge(0.9)) +
  geom_bar(data = data_tillering_2023_mean, aes(x = Treatment, y = TillerAngleMean, fill = Treatment), stat = "identity", position = position_dodge(0.9)) +
  geom_errorbar(data = data_tillering_2023_mean, aes(x = Treatment, ymin = TillerAngleMean - TillerAngleSE, ymax = TillerAngleMean + TillerAngleSE), width = 0.2, position = position_dodge(0.9)) +
  scale_fill_manual(name = "Crop", values = model_colors) +
  theme_classic(base_size = 25) +
  labs(
    y = "Tiller angle (deg)",
    x = ""
  )


# === Plant Height ===

# --- Simulation height data (field-level, max canopy height) ---

simulation_field_height_cereal <- simulation_data_sole_cereal_val_field %>%
  filter(species == 1) %>%
  dplyr::select(time, time_tc, canopy_height, run_id) %>%
  mutate(species_name = "cereal") %>%
  rename(height = canopy_height) %>%
  group_by(time, time_tc, species_name) %>%
  summarise(
    height_mean = mean(height, na.rm = TRUE),
    height_se = sd(height, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

simulation_field_height_legume <- simulation_data_sole_legume_val_field %>%
  filter(species == 1) %>%
  dplyr::select(time, time_tc, canopy_height, run_id) %>%
  mutate(species_name = "legume") %>%
  rename(height = canopy_height) %>%
  group_by(time, time_tc, species_name) %>%
  summarise(
    height_mean = mean(height, na.rm = TRUE),
    height_se = sd(height, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

# --- Simulation height data (field-level, mean canopy height) ---

simulation_height_cereal <- simulation_data_sole_cereal_val_field %>%
  filter(species == 1) %>%
  dplyr::select(time, time_tc, canopy_height, run_id) %>%
  mutate(species_name = "cereal") %>%
  rename(height = canopy_height) %>%
  group_by(time_tc, species_name) %>%
  summarise(
    mean_height = mean(height, na.rm = TRUE),
    se_height = sd(height, na.rm = TRUE) / sqrt(n()),
    max_height = max(height, na.rm = TRUE),
    .groups = "drop"
  )

simulation_height_legume <- simulation_data_sole_legume_val_field %>%
  filter(species == 1) %>%
  dplyr::select(time, time_tc, canopy_height, run_id) %>%
  mutate(species_name = "legume") %>%
  rename(height = canopy_height) %>%
  group_by(time_tc, species_name) %>%
  summarise(
    mean_height = mean(height, na.rm = TRUE),
    se_height = sd(height, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

# --- Experimental height data ---

data_height_2023 <- read_xlsx("data_traits_2023.xlsx", sheet = "PlantHeightA", range = "A1:O961", col_names = TRUE) %>%
  mutate(DAS = as.integer(as.Date(Date) - sowingDate2023)) %>%
  mutate(Time = tempData2023$CumulTemp[match(DAS, tempData2023$Time)]) %>%
  filter(Treatment %in% c("T", "F", "1T:1F")) %>%
  mutate(
    Height1 = as.numeric(Height1),
    Height2 = as.numeric(Height2),
    Height3 = as.numeric(Height3),
    Height4 = as.numeric(Height4),
    Height5 = as.numeric(Height5),
    HeightMiddle1 = as.numeric(HeightMiddle1),
    HeightMiddle2 = as.numeric(HeightMiddle2),
    HeightMiddle3 = as.numeric(HeightMiddle3),
    HeightMiddle4 = as.numeric(HeightMiddle4),
    HeightMiddle5 = as.numeric(HeightMiddle5)
  ) %>%
  mutate(Height1 = case_when(
    is.na(HeightMiddle1) ~ Height1,
    TRUE ~ rowMeans(cbind(Height1, HeightMiddle1), na.rm = TRUE)
  )) %>%
  group_by(Treatment, Time) %>%
  summarise(
    Height = mean(c(Height1, Height2, Height3, Height4, Height5), na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(Height = Height / 100)

# --- Height plots ---

plot_plant_height_cereal_max <- ggplot() +
  geom_ribbon(data = simulation_field_height_cereal, aes(x = time_tc, ymin = height_mean - height_se, ymax = height_mean + height_se), fill = colour_vector[1], alpha = 0.2, show.legend = FALSE) +
  geom_line(data = simulation_field_height_cereal, aes(x = time_tc, y = height_mean, color = species_name), linewidth = 1) +
  scale_color_manual(name = "Crop", values = model_colors) +
  theme_classic(base_size = 25) +
  xlim(c(0, 1500)) +
  labs(
    y = bquote("Plant height (m)"),
    x = "Cumulative temperature (°C)"
  )

plot_plant_height_cereal_mean <- ggplot() +
  geom_line(data = simulation_height_cereal, aes(x = time_tc, y = mean_height, color = species_name), linewidth = 1) +
  geom_ribbon(data = simulation_height_cereal, aes(x = time_tc, ymin = mean_height - se_height, ymax = mean_height + se_height), fill = colour_vector[1], alpha = 0.2, show.legend = FALSE) +
  geom_point(data = filter(data_height_2023, Treatment == "T"), aes(x = Time, y = Height), color = colour_vector[1], shape = 1, size = 1.5, stroke = 1.2) +
  scale_color_manual(name = "Crop", values = model_colors) +
  theme_classic(base_size = 25) +
  xlim(c(0, 1500)) +
  labs(
    y = bquote("Plant height (m)"),
    x = "Cumulative temperature (°C)"
  )

plot_plant_height_legume_max <- ggplot() +
  geom_ribbon(data = simulation_field_height_legume, aes(x = time_tc, ymin = height_mean - height_se, ymax = height_mean + height_se), fill = colour_vector[2], alpha = 0.2, show.legend = FALSE) +
  geom_line(data = simulation_field_height_legume, aes(x = time_tc, y = height_mean, color = species_name), linewidth = 1) +
  geom_point(data = filter(data_height_2023, Treatment == "F"), aes(x = Time, y = Height), color = colour_vector[2], shape = 1, size = 1.5, stroke = 1.2) +
  scale_color_manual(name = "Crop", values = model_colors) +
  theme_classic(base_size = 25) +
  xlim(c(0, 1500)) +
  labs(
    y = bquote("Plant height (m)"),
    x = "Cumulative temperature (°C)"
  )

plot_plant_height_legume_mean <- ggplot() +
  geom_line(data = simulation_height_legume, aes(x = time_tc, y = mean_height, color = species_name), linewidth = 1) +
  geom_ribbon(data = simulation_height_legume, aes(x = time_tc, ymin = mean_height - se_height, ymax = mean_height + se_height), fill = colour_vector[2], alpha = 0.2, show.legend = FALSE) +
  geom_point(data = filter(data_height_2023, Treatment == "F"), aes(x = Time, y = Height), color = colour_vector[2], shape = 1, size = 1.5, stroke = 1.2) +
  scale_color_manual(name = "Crop", values = model_colors) +
  theme_classic(base_size = 25) +
  xlim(c(0, 1500)) +
  labs(
    y = bquote("Plant height (m)"),
    x = "Cumulative temperature (°C)"
  )

plot_plant_height <-
  plot_plant_height_cereal_max + ylim(c(0, 2.0)) +
  plot_plant_height_cereal_mean + ylim(c(0, 2.0)) +
  plot_plant_height_legume_max + ylim(c(0, 2.0)) +
  plot_plant_height_legume_mean + ylim(c(0, 2.0)) +
  plot_layout(ncol = 2, guides = "collect", axis_titles = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(legend.position = "bottom")


# === Plant Height Histogram ===

height_data_combined <- bind_rows(
  simulation_data_sole_cereal_val %>%
    filter(time == 120, species_name == "cereal") %>%
    dplyr::select(stem_height, species_name) %>%
    rename(height = stem_height) %>%
    mutate(cropping_system = "Sole crop", species_name = "cereal"),

  simulation_data_sole_legume_val %>%
    filter(time == 120, species_name == "legume") %>%
    dplyr::select(stem_height, species_name) %>%
    rename(height = stem_height) %>%
    mutate(cropping_system = "Sole crop", species_name = "legume"),

  simulation_data_intercrop_val %>%
    filter(time == 120, species_name == "cereal") %>%
    dplyr::select(stem_height, species_name) %>%
    rename(height = stem_height) %>%
    mutate(cropping_system = "Intercrop", species_name = "cereal"),

  simulation_data_intercrop_val %>%
    filter(time == 120, species_name == "legume") %>%
    dplyr::select(stem_height, species_name) %>%
    rename(height = stem_height) %>%
    mutate(cropping_system = "Intercrop", species_name = "legume")
)

plot_height_histogram <- ggplot(height_data_combined, aes(x = height, fill = interaction(species_name, cropping_system))) +
  geom_histogram(bins = 30, alpha = 0.7, position = "identity") +
  scale_fill_manual(
    name = "Treatment",
    values = c(
      "cereal.Sole crop" = colour_vector[1],
      "cereal.Intercrop" = "#8b3800",
      "legume.Sole crop" = colour_vector[2],
      "legume.Intercrop" = "#004280"
    ),
    labels = c(
      "cereal.Sole crop" = "Cereal (Sole)",
      "cereal.Intercrop" = "Cereal (Intercrop)",
      "legume.Sole crop" = "Legume (Sole)",
      "legume.Intercrop" = "Legume (Intercrop)"
    )
  ) +
  labs(
    x = "Plant height (m)",
    y = "Frequency"
  ) +
  theme_classic(base_size = 25) +
  theme(legend.position = "bottom")


# =============================================================================
#  SLA AND SIL VALIDATION
# =============================================================================

# === Specific Leaf Area (SLA) ===

# Load experimental LMA data (LMA = Leaf Mass Area, SLA = 1/LMA)
data_LMA_2023 <- read_xlsx("data_traits_2023.xlsx", sheet = "LeafMassArea", range = "A1:K1682", col_names = TRUE) %>%
  mutate(Treatment = case_when(
    Treatment == "3T:1F" & `Row Type` == "Middle" ~ "3T:1F-Middle",
    Treatment == "3T:1F" & `Row Type` == "Adjacent" ~ "3T:1F-Edge",
    Treatment == "1T:3F" & `Row Type` == "Middle" ~ "1T:3F-Middle",
    Treatment == "1T:3F" & `Row Type` == "Adjacent" ~ "1T:3F-Edge",
    TRUE ~ Treatment
  )) %>%
  filter(Treatment %in% c("T", "T+", "1T:1F")) %>%
  mutate(Time = tempData2023$CumulTemp[match(DAS, tempData2023$Time)]) %>%
  mutate(
    Biomass = as.numeric(Biomass),
    LeafArea = as.numeric(LeafArea)
  ) %>%
  mutate(
    LMA = (Biomass * 1000) / LeafArea, # mg/cm2
    SLA = 1 / LMA # cm2/mg
  ) %>%
  filter(!is.na(SLA) & SLA > 0) %>%
  filter(DAS != 41) %>%   # 41 DAS left out: SLA about 8x higher than at all other dates
  mutate(CropType = ifelse(Treatment %in% c("T", "T+"), "Sole cereal", "Intercrop")) %>%
  mutate(DAS = as.numeric(DAS))

data_SLA_2023_mean <- data_LMA_2023 %>%
  group_by(Treatment, Time) %>%
  summarise(
    SLAMean = mean(SLA, na.rm = TRUE),
    SLASE = sd(SLA, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

# --- Simulation SLA: Sole cereal ---
simulation_SLA_cereal <- simulation_data_sole_cereal_val %>%
  filter(species_name == "cereal") %>%
  dplyr::select(time, time_tc, species_name, mean_LMA, run_id) %>%
  filter(mean_LMA > 0.001) %>%
  mutate(SLA = 1 / mean_LMA) %>% # SLA = 1/LMA (cm2/mg)
  group_by(time_tc, species_name) %>%
  summarise(
    mean_SLA = mean(SLA, na.rm = TRUE),
    se_SLA = sd(SLA, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

# --- Simulation SLA: Intercrop cereal ---
simulation_SLA_cereal_intercrop <- simulation_data_intercrop_val %>%
  filter(species_name == "cereal") %>%
  dplyr::select(time, time_tc, species_name, mean_LMA, run_id) %>%
  filter(mean_LMA > 0.001) %>%
  mutate(SLA = 1 / mean_LMA) %>% # SLA = 1/LMA (cm2/mg)
  group_by(time_tc, species_name) %>%
  summarise(
    mean_SLA = mean(SLA, na.rm = TRUE),
    se_SLA = sd(SLA, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

# --- SLA validation plot ---

plot_SLA_validation <- ggplot() +
  geom_ribbon(data = simulation_SLA_cereal,
              aes(x = time_tc, ymin = mean_SLA - se_SLA, ymax = mean_SLA + se_SLA),
              fill = colour_vector[1], alpha = 0.2, show.legend = FALSE) +
  geom_line(data = simulation_SLA_cereal,
            aes(x = time_tc, y = mean_SLA, color = "Simulated T"),
            linewidth = 1) +
  geom_ribbon(data = simulation_SLA_cereal_intercrop,
              aes(x = time_tc, ymin = mean_SLA - se_SLA, ymax = mean_SLA + se_SLA),
              fill = colour_vector[3], alpha = 0.2, show.legend = FALSE) +
  geom_line(data = simulation_SLA_cereal_intercrop,
            aes(x = time_tc, y = mean_SLA, color = "Simulated 1T:1F"),
            linewidth = 1) +
  geom_point(data = filter(data_SLA_2023_mean, Treatment == "T"),
             aes(x = Time, y = SLAMean, color = "T"),
             shape = 1, size = 2.5, stroke = 1.2) +
  geom_errorbar(data = filter(data_SLA_2023_mean, Treatment == "T"),
                aes(x = Time, ymin = SLAMean - SLASE, ymax = SLAMean + SLASE),
                color = colour_vector[1], width = 20) +
  geom_point(data = filter(data_SLA_2023_mean, Treatment == "1T:1F"),
             aes(x = Time, y = SLAMean, color = "1T:1F"),
             shape = 1, size = 2.5, stroke = 1.2) +
  geom_errorbar(data = filter(data_SLA_2023_mean, Treatment == "1T:1F"),
                aes(x = Time, ymin = SLAMean - SLASE, ymax = SLAMean + SLASE),
                color = colour_vector[3], width = 20) +
  scale_color_manual(name = "Treatment", values = model_colors) +
  theme_classic(base_size = 25) +
  xlim(c(0, 1500)) +
  labs(
    y = bquote("Specific leaf area"~(cm^2~mg^-1)),
    x = "Cumulative temperature (°C)"
  ) +
  theme(legend.position = "bottom")


# === Specific Internode Length (SIL) ===

# Note: The SpecificInternodeLength sheet already exists in data_traits_2023.xlsx.
# create_SIL_sheet.R reproduces how it was derived, by combining the
# InternodeBiomass and InternodeDimensions sheets (see that script for details),
# and writes an independent SIL_2023_derived.csv for cross-checking.

# --- Experimental SIL data ---
data_SIL_2023 <- read_xlsx("data_traits_2023.xlsx", sheet = "SpecificInternodeLength", col_names = TRUE) %>%
  filter(Crop == 1) %>% # Cereal only
  filter(Treatment %in% c("T", "T+", "1T:1F")) %>%
  mutate(CropType = ifelse(Treatment %in% c("T", "T+"), "Sole cereal", "Intercrop"))

data_SIL_2023_mean <- data_SIL_2023 %>%
  group_by(Treatment, Time) %>%
  summarise(
    SILMean = mean(SpecificInternodeLength, na.rm = TRUE),
    SILSE = sd(SpecificInternodeLength, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

# --- Simulation SIL: Sole cereal ---
# mean_SIL is already in mm/mg, matching the model's specific_internode_length
# parameter units (Table S.2) and the field-measured SIL units, so no
# additional unit conversion is applied here.
simulation_SIL_cereal <- simulation_data_sole_cereal_val %>%
  filter(species_name == "cereal") %>%
  dplyr::select(time, time_tc, species_name, mean_SIL, run_id) %>%
  group_by(time_tc, species_name) %>%
  summarise(
    mean_SIL = mean(mean_SIL, na.rm = TRUE),
    se_SIL = sd(mean_SIL, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

# --- Simulation SIL: Intercrop cereal ---
simulation_SIL_cereal_intercrop <- simulation_data_intercrop_val %>%
  filter(species_name == "cereal") %>%
  dplyr::select(time, time_tc, species_name, mean_SIL, run_id) %>%
  group_by(time_tc, species_name) %>%
  summarise(
    mean_SIL = mean(mean_SIL, na.rm = TRUE),
    se_SIL = sd(mean_SIL, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

# --- SIL validation plot ---

plot_SIL_validation <- ggplot() +
  geom_ribbon(data = simulation_SIL_cereal,
              aes(x = time_tc, ymin = mean_SIL - se_SIL, ymax = mean_SIL + se_SIL),
              fill = colour_vector[1], alpha = 0.2, show.legend = FALSE) +
  geom_line(data = simulation_SIL_cereal,
            aes(x = time_tc, y = mean_SIL, color = "Simulated T"),
            linewidth = 1) +
  geom_ribbon(data = simulation_SIL_cereal_intercrop,
              aes(x = time_tc, ymin = mean_SIL - se_SIL, ymax = mean_SIL + se_SIL),
              fill = colour_vector[3], alpha = 0.2, show.legend = FALSE) +
  geom_line(data = simulation_SIL_cereal_intercrop,
            aes(x = time_tc, y = mean_SIL, color = "Simulated 1T:1F"),
            linewidth = 1) +
  geom_point(data = filter(data_SIL_2023_mean, Treatment == "T"),
             aes(x = Time, y = SILMean, color = "T"),
             shape = 1, size = 2.5, stroke = 1.2) +
  geom_errorbar(data = filter(data_SIL_2023_mean, Treatment == "T"),
                aes(x = Time, ymin = SILMean - SILSE, ymax = SILMean + SILSE),
                color = colour_vector[1], width = 20) +
  geom_point(data = filter(data_SIL_2023_mean, Treatment == "1T:1F"),
             aes(x = Time, y = SILMean, color = "1T:1F"),
             shape = 1, size = 2.5, stroke = 1.2) +
  geom_errorbar(data = filter(data_SIL_2023_mean, Treatment == "1T:1F"),
                aes(x = Time, ymin = SILMean - SILSE, ymax = SILMean + SILSE),
                color = colour_vector[3], width = 20) +
  scale_color_manual(name = "Treatment", values = model_colors) +
  theme_classic(base_size = 25) +
  xlim(c(0, 1500)) +
  labs(
    y = bquote("Specific internode length"~(mm~mg^-1)),
    x = "Cumulative temperature (°C)"
  ) +
  theme(legend.position = "bottom")


# =============================================================================
#  OUTPUT FIGURES
# =============================================================================

dir.create("figures", showWarnings = FALSE)
dir.create("figures/model_val", showWarnings = FALSE)

png("figures/model_val/plot_biomass.png", units = "px", width = 4200, height = 2600, res = 300)
plot_biomass
dev.off()

write_csv(table_S5, "figures/model_val/table_S5_validation_metrics.csv")

png("figures/model_val/plot_height.png", units = "px", width = 4200, height = 3600, res = 300)
plot_plant_height
dev.off()

png("figures/model_val/plot_shoots.png", units = "px", width = 5500, height = 2800, res = 300)
plot_shoots
dev.off()

png("figures/model_val/plot_shoots_tillers.png", units = "px", width = 5500, height = 2800, res = 300)   # Fig. S.7
print(plot_shoots_tillers)
dev.off()

png("figures/model_val/plot_tillers.png", units = "px", width = 4000, height = 2800, res = 300)
plot_tillers
dev.off()

png("figures/model_val/plot_tiller_angle.png", units = "px", width = 4000, height = 2800, res = 300)
plot_tiller_angle
dev.off()

png("figures/model_val/plot_height_histogram.png", units = "px", width = 4000, height = 2800, res = 300)
plot_height_histogram
dev.off()

png("figures/model_val/plot_SLA_validation.png", units = "px", width = 4000, height = 2800, res = 300)
plot_SLA_validation
dev.off()

png("figures/model_val/plot_SIL_validation.png", units = "px", width = 4000, height = 2800, res = 300)
plot_SIL_validation
dev.off()


# === Bottom R:FR Ratio Over Time ===

bottom_rfr_data <- bind_rows(
  simulation_data_sole_cereal_val %>%
    dplyr::select(time, time_tc, bottom_rfr_ratio, run_id) %>%
    mutate(Treatment = "Sole cereal"),
  simulation_data_sole_legume_val %>%
    dplyr::select(time, time_tc, bottom_rfr_ratio, run_id) %>%
    mutate(Treatment = "Sole legume"),
  simulation_data_intercrop_val %>%
    dplyr::select(time, time_tc, bottom_rfr_ratio, run_id) %>%
    mutate(Treatment = "Intercrop")
) %>%
  group_by(time_tc, Treatment) %>%
  summarise(
    bottom_rfr_mean = mean(bottom_rfr_ratio, na.rm = TRUE),
    bottom_rfr_se = sd(bottom_rfr_ratio, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  ) %>%
  mutate(Treatment = factor(Treatment, levels = c("Sole cereal", "Sole legume", "Intercrop")))

treatment_colors <- c(
  "Sole cereal" = colour_vector[1],
  "Sole legume" = colour_vector[2],
  "Intercrop" = colour_vector[3]
)

plot_bottom_rfr <- ggplot(bottom_rfr_data, aes(x = time_tc, y = bottom_rfr_mean, color = Treatment, fill = Treatment)) +
  geom_ribbon(aes(ymin = bottom_rfr_mean - bottom_rfr_se, ymax = bottom_rfr_mean + bottom_rfr_se),
              alpha = 0.2, colour = NA) +
  geom_line(linewidth = 1) +
  scale_color_manual(name = "Treatment", values = treatment_colors) +
  scale_fill_manual(name = "Treatment", values = treatment_colors) +
  theme_classic(base_size = 25) +
  labs(
    y = "Bottom R:FR ratio",
    x = "Cumulative temperature (°C)"
  ) +
  theme(legend.position = "bottom")

png("figures/model_val/plot_bottom_rfr.png", units = "px", width = 4000, height = 2800, res = 300)
plot_bottom_rfr
dev.off()


# === Branch Angle Over Time ===

branch_angle_data <- bind_rows(
  simulation_data_sole_cereal_val %>%
    dplyr::select(time, time_tc, branch_angle, run_id) %>%
    mutate(Treatment = "Sole cereal"),
  simulation_data_sole_legume_val %>%
    dplyr::select(time, time_tc, branch_angle, run_id) %>%
    mutate(Treatment = "Sole legume"),
  simulation_data_intercrop_val %>%
    dplyr::select(time, time_tc, branch_angle, run_id) %>%
    mutate(Treatment = "Intercrop")
) %>%
  group_by(time_tc, Treatment) %>%
  summarise(
    branch_angle_mean = mean(branch_angle, na.rm = TRUE),
    branch_angle_se = sd(branch_angle, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  ) %>%
  mutate(Treatment = factor(Treatment, levels = c("Sole cereal", "Sole legume", "Intercrop")))

plot_branch_angle_time <- ggplot(branch_angle_data, aes(x = time_tc, y = branch_angle_mean, color = Treatment, fill = Treatment)) +
  geom_ribbon(aes(ymin = branch_angle_mean - branch_angle_se, ymax = branch_angle_mean + branch_angle_se),
              alpha = 0.2, colour = NA) +
  geom_line(linewidth = 1) +
  scale_color_manual(name = "Treatment", values = treatment_colors) +
  scale_fill_manual(name = "Treatment", values = treatment_colors) +
  theme_classic(base_size = 25) +
  labs(
    y = "Branch angle (deg)",
    x = "Cumulative temperature (°C)"
  ) +
  theme(legend.position = "bottom")

png("figures/model_val/plot_branch_angle_time.png", units = "px", width = 4000, height = 2800, res = 300)
plot_branch_angle_time
dev.off()


# === Mean Branch Angle Over Time ===

mean_branch_angle_data <- bind_rows(
  simulation_data_sole_cereal_val %>%
    dplyr::select(time, time_tc, mean_branch_angle, run_id) %>%
    mutate(Treatment = "Sole cereal"),
  simulation_data_sole_legume_val %>%
    dplyr::select(time, time_tc, mean_branch_angle, run_id) %>%
    mutate(Treatment = "Sole legume"),
  simulation_data_intercrop_val %>%
    dplyr::select(time, time_tc, mean_branch_angle, run_id) %>%
    mutate(Treatment = "Intercrop")
) %>%
  group_by(time_tc, Treatment) %>%
  summarise(
    mean_branch_angle_mean = mean(mean_branch_angle, na.rm = TRUE),
    mean_branch_angle_se = sd(mean_branch_angle, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  ) %>%
  mutate(Treatment = factor(Treatment, levels = c("Sole cereal", "Sole legume", "Intercrop")))

plot_mean_branch_angle_time <- ggplot(mean_branch_angle_data, aes(x = time_tc, y = mean_branch_angle_mean, color = Treatment, fill = Treatment)) +
  geom_ribbon(aes(ymin = mean_branch_angle_mean - mean_branch_angle_se, ymax = mean_branch_angle_mean + mean_branch_angle_se),
              alpha = 0.2, colour = NA) +
  geom_line(linewidth = 1) +
  scale_color_manual(name = "Treatment", values = treatment_colors) +
  scale_fill_manual(name = "Treatment", values = treatment_colors) +
  theme_classic(base_size = 25) +
  labs(
    y = "Mean branch angle (deg)",
    x = "Cumulative temperature (°C)"
  ) +
  theme(legend.position = "bottom")

png("figures/model_val/plot_mean_branch_angle_time.png", units = "px", width = 4000, height = 2800, res = 300)
plot_mean_branch_angle_time
dev.off()
