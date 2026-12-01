# =============================================================================
# TraitQuantification.R
#
# Quantification of cereal trait plasticity effects on crop and weed performance
# in intercropping systems. Compares biomass, yield, and weed suppression across
# trait levels (tillers, tiller angle, SLA, SIL) for passive and active
# assimilation scenarios, and decomposes spatial vs plasticity effects.
# =============================================================================

rm(list = ls())

library(tidyverse)
library(ggplot2)
library(readxl)
library(RColorBrewer)
library(patchwork)
library(cowplot)
library(ggrepel)
library(colorspace)
library(zoo)

# Set working directory
setwd(".")

# Color scheme
colour_vector <- c(
  "#E69F00", # orange
  "#56B4E9", # sky blue
  "#009E73", # bluish green
  "#CC79A7", # reddish purple
  "#D55E00", # vermillion
  "#0072B2", # blue
  "#666666",  # dark grey 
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
                 "Weed" = colour_vector[4])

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

# Species colour legend (used in combined bar plot figures)
species_legend_colors <- c("Cereal" = shade_palettes$cereal["Control"],
                           "Legume" = shade_palettes$legume["Control"],
                           "Weed"   = shade_palettes$weed["Control"])
species_legend_plot <- ggplot(data.frame(Species = factor(names(species_legend_colors), levels = names(species_legend_colors)),
                                         y = 1),
                              aes(x = Species, y = y, fill = Species)) +
  geom_col() +
  scale_fill_manual(name = "Species", values = species_legend_colors) +
  theme_void() +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 12),
        legend.title = element_text(size = 12))
species_legend_grob <- cowplot::get_legend(species_legend_plot)

# Get temperature time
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
GDDFaba2023[which(GDDTriticale2023 < 0)] = 0
cumulGDDTriticale2023 <- cumsum(GDDTriticale2023)
cumulGDDFaba2023 <- cumsum(GDDFaba2023)

tempData2023 <- tempData2023 %>%
  mutate(CumulTemp = cumulativeTemp2023,
         CumulGDDT = cumulGDDTriticale2023,
         CumulGDDF = cumulGDDFaba2023)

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

simulation_data_control <- load_multi_files("data_sim_stage_2/IC_control", "data_plants")
simulation_data_control_field <- load_multi_files("data_sim_stage_2/IC_control", "data_field")

simulation_data_TH <- load_multi_files("data_sim_stage_2/TH", "data_plants")
simulation_data_TL <- load_multi_files("data_sim_stage_2/TL", "data_plants")
simulation_data_TAH <- load_multi_files("data_sim_stage_2/TAH", "data_plants")
simulation_data_TAL <- load_multi_files("data_sim_stage_2/TAL", "data_plants")
simulation_data_LMAH <- load_multi_files("data_sim_stage_2/LMAH", "data_plants")
simulation_data_LMAL <- load_multi_files("data_sim_stage_2/LMAL", "data_plants")
simulation_data_SILH <- load_multi_files("data_sim_stage_2/SILH", "data_plants")
simulation_data_SILL <- load_multi_files("data_sim_stage_2/SILL", "data_plants")

simulation_data_TH_field <- load_multi_files("data_sim_stage_2/TH", "data_field")
simulation_data_TL_field <- load_multi_files("data_sim_stage_2/TL", "data_field")
simulation_data_TAH_field <- load_multi_files("data_sim_stage_2/TAH", "data_field")
simulation_data_TAL_field <- load_multi_files("data_sim_stage_2/TAL", "data_field")
simulation_data_LMAH_field <- load_multi_files("data_sim_stage_2/LMAH", "data_field")
simulation_data_LMAL_field <- load_multi_files("data_sim_stage_2/LMAL", "data_field")
simulation_data_SILH_field <- load_multi_files("data_sim_stage_2/SILH", "data_field")
simulation_data_SILL_field <- load_multi_files("data_sim_stage_2/SILL", "data_field")

simulation_data_TMH <- load_multi_files("data_sim_stage_2/TMH", "data_plants")
simulation_data_TML <- load_multi_files("data_sim_stage_2/TML", "data_plants")
simulation_data_TAMH <- load_multi_files("data_sim_stage_2/TAMH", "data_plants")
simulation_data_TAML <- load_multi_files("data_sim_stage_2/TAML", "data_plants")
simulation_data_LMAMH <- load_multi_files("data_sim_stage_2/LMAMH", "data_plants")
simulation_data_LMAML <- load_multi_files("data_sim_stage_2/LMAML", "data_plants")
simulation_data_SILMH <- load_multi_files("data_sim_stage_2/SILMH", "data_plants")
simulation_data_SILML <- load_multi_files("data_sim_stage_2/SILML", "data_plants")

simulation_data_TMH_field <- load_multi_files("data_sim_stage_2/TMH", "data_field")
simulation_data_TML_field <- load_multi_files("data_sim_stage_2/TML", "data_field")
simulation_data_TAMH_field <- load_multi_files("data_sim_stage_2/TAMH", "data_field")
simulation_data_TAML_field <- load_multi_files("data_sim_stage_2/TAML", "data_field")
simulation_data_LMAMH_field <- load_multi_files("data_sim_stage_2/LMAMH", "data_field")
simulation_data_LMAML_field <- load_multi_files("data_sim_stage_2/LMAML", "data_field")
simulation_data_SILMH_field <- load_multi_files("data_sim_stage_2/SILMH", "data_field")
simulation_data_SILML_field <- load_multi_files("data_sim_stage_2/SILML", "data_field")

# Load stage_3 data for active analysis
simulation_data_control_A <- load_multi_files("data_sim_stage_3/IC_control_A", "data_plants")
simulation_data_control_field_A <- load_multi_files("data_sim_stage_3/IC_control_A", "data_field")

# Load C_control data (cereal sole crop with weeds)
simulation_data_C_control <- load_multi_files("data_sim_stage_2/C_control", "data_plants")
simulation_data_C_control_field <- load_multi_files("data_sim_stage_2/C_control", "data_field")

simulation_data_C_control_A <- load_multi_files("data_sim_stage_3/C_control_A", "data_plants")
simulation_data_C_control_field_A <- load_multi_files("data_sim_stage_3/C_control_A", "data_field")

# Load mixed control scenarios for spatial vs plasticity analysis
# C_control(C): Sole crop layout + Intercrop phenotype
simulation_data_C_control_C_field <- load_multi_files("data_sim_stage_2/C_control(C)", "data_field")
simulation_data_C_control_C_field_A <- load_multi_files("data_sim_stage_3/C_control(C)_A", "data_field")

# IC_control(C): Intercrop layout + Sole crop phenotype
simulation_data_IC_control_C_field <- load_multi_files("data_sim_stage_2/IC_control(C)", "data_field")
simulation_data_IC_control_C_field_A <- load_multi_files("data_sim_stage_3/IC_control(C)_A", "data_field")

simulation_data_TH_A <- load_multi_files("data_sim_stage_3/TH_A", "data_plants")
simulation_data_TL_A <- load_multi_files("data_sim_stage_3/TL_A", "data_plants")
simulation_data_TAH_A <- load_multi_files("data_sim_stage_3/TAH_A", "data_plants")
simulation_data_TAL_A <- load_multi_files("data_sim_stage_3/TAL_A", "data_plants")
simulation_data_LMAH_A <- load_multi_files("data_sim_stage_3/LMAH_A", "data_plants")
simulation_data_LMAL_A <- load_multi_files("data_sim_stage_3/LMAL_A", "data_plants")
simulation_data_SILH_A <- load_multi_files("data_sim_stage_3/SILH_A", "data_plants")
simulation_data_SILL_A <- load_multi_files("data_sim_stage_3/SILL_A", "data_plants")

simulation_data_TH_field_A <- load_multi_files("data_sim_stage_3/TH_A", "data_field")
simulation_data_TL_field_A <- load_multi_files("data_sim_stage_3/TL_A", "data_field")
simulation_data_TAH_field_A <- load_multi_files("data_sim_stage_3/TAH_A", "data_field")
simulation_data_TAL_field_A <- load_multi_files("data_sim_stage_3/TAL_A", "data_field")
simulation_data_LMAH_field_A <- load_multi_files("data_sim_stage_3/LMAH_A", "data_field")
simulation_data_LMAL_field_A <- load_multi_files("data_sim_stage_3/LMAL_A", "data_field")
simulation_data_SILH_field_A <- load_multi_files("data_sim_stage_3/SILH_A", "data_field")
simulation_data_SILL_field_A <- load_multi_files("data_sim_stage_3/SILL_A", "data_field")

simulation_data_TMH_A <- load_multi_files("data_sim_stage_3/TMH_A", "data_plants")
simulation_data_TML_A <- load_multi_files("data_sim_stage_3/TML_A", "data_plants")
simulation_data_TAMH_A <- load_multi_files("data_sim_stage_3/TAMH_A", "data_plants")
simulation_data_TAML_A <- load_multi_files("data_sim_stage_3/TAML_A", "data_plants")
simulation_data_LMAMH_A <- load_multi_files("data_sim_stage_3/LMAMH_A", "data_plants")
simulation_data_LMAML_A <- load_multi_files("data_sim_stage_3/LMAML_A", "data_plants")
simulation_data_SILMH_A <- load_multi_files("data_sim_stage_3/SILMH_A", "data_plants")
simulation_data_SILML_A <- load_multi_files("data_sim_stage_3/SILML_A", "data_plants")

simulation_data_TMH_field_A <- load_multi_files("data_sim_stage_3/TMH_A", "data_field")
simulation_data_TML_field_A <- load_multi_files("data_sim_stage_3/TML_A", "data_field")
simulation_data_TAMH_field_A <- load_multi_files("data_sim_stage_3/TAMH_A", "data_field")
simulation_data_TAML_field_A <- load_multi_files("data_sim_stage_3/TAML_A", "data_field")
simulation_data_LMAMH_field_A <- load_multi_files("data_sim_stage_3/LMAMH_A", "data_field")
simulation_data_LMAML_field_A <- load_multi_files("data_sim_stage_3/LMAML_A", "data_field")
simulation_data_SILMH_field_A <- load_multi_files("data_sim_stage_3/SILMH_A", "data_field")
simulation_data_SILML_field_A <- load_multi_files("data_sim_stage_3/SILML_A", "data_field")

##############
#            #
# VALIDATION #
#            #
##############

#
# Biomass
#

simulation_biomass_tillers <- bind_rows(
  simulation_data_TH_field %>% 
    mutate(
        species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed")),
        Treatment = "High competition phenotype"
    ),
  simulation_data_TL_field %>% 
    mutate(
        species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed")),
        Treatment = "Low competition phenotype"
    ),
  simulation_data_control_field %>% 
    mutate(
        species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed")),
        Treatment = "Intercrop phenotype"
    )
) %>%
  dplyr::select(
    time,
    species_name,
    Treatment,
    above_ground_biomass)

(
plot_biomass_tillering <- ggplot() +
  geom_line(data = simulation_biomass_tillers, aes(x = time, y = above_ground_biomass, color = species_name), linewidth = 1) +
  scale_color_manual(name = "Crop", values = model_colors) +
  facet_wrap(~ Treatment) +
  labs(
    y = bquote("Above-ground biomass (g m"^-2*")"),
    x = "Time (days)",
  ) +
  theme_classic(base_size = 15)
)

# Tillering
simulation_tillers_tillers <- bind_rows(
  simulation_data_TH_field %>% 
    mutate(
        species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed")),
        Treatment = "Low tillering"
    ),
  simulation_data_TL_field %>% 
    mutate(
        species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed")),
        Treatment = "High tillering"
    ),
  simulation_data_control_field %>% 
    mutate(
        species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed")),
        Treatment = "Intercrop phenotype"
    )
) %>%
  dplyr::select(
    time,
    species_name,
    Treatment,
    nbranches)

(
plot_tillers_tillering <- ggplot() +
  geom_line(data = simulation_tillers_tillers, aes(x = time, y = nbranches, color = species_name), linewidth = 1) +
  scale_color_manual(name = "Crop", values = model_colors) +
  facet_wrap(~ Treatment) +
  labs(
    y = bquote("Above-ground biomass (g m"^-2*")"),
    x = "Time (days)",
  ) +
  theme_classic(base_size = 15)
)


simulation_tillers_tillers <- bind_rows(
  simulation_data_TH_field %>% 
    mutate(
        species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed")),
        Treatment = "Low tillering"
    ),
  simulation_data_TL_field %>% 
    mutate(
        species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed")),
        Treatment = "High tillering"
    )
) %>%
  dplyr::select(
    time,
    species_name,
    Treatment,
    nbranches)

(
plot_tillers_tillering <- ggplot() +
  geom_line(data = simulation_tillers_tillers, aes(x = time, y = nbranches, color = species_name), linewidth = 1) +
  scale_color_manual(name = "Crop", values = model_colors) +
  facet_wrap(~ Treatment) +
  labs(
    y = bquote("Above-ground biomass (g m"^-2*")"),
    x = "Time (days)",
  ) +
  theme_classic(base_size = 15)
)

filter(simulation_data_TH_field, time == 90)$nbranches
filter(simulation_data_TL_field, time == 90)$nbranches

filter(simulation_data_control_field, time == 100 & species == 1)$above_ground_biomass
mean(filter(simulation_data_control_field, time == 100 & species == 1)$above_ground_biomass)
sd(filter(simulation_data_control_field, time == 100 & species == 1)$above_ground_biomass)

#### Tillers ####
sim_control_field <- simulation_data_control_field %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    run_id
  ) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  )

sim_TH_field <- simulation_data_TH_field %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    run_id
  ) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  )


sim_TL_field <- simulation_data_TL_field %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    run_id
  ) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  )

sim_TMH_field <- simulation_data_TMH_field %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    run_id
  ) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  )

sim_TML_field <- simulation_data_TML_field %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    run_id
  ) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  )

# Extract tiller values automatically (cereal only)
ic_tillers <- simulation_data_control %>%
  filter(time == max(time), species == 1) %>%
  pull(nbranches) %>%
  mean() %>%
  round(2) %>%
  sprintf("%.2f", .)

hc_tillers <- simulation_data_TH %>%
  filter(time == max(time), species == 1) %>%
  pull(nbranches) %>%
  mean() %>%
  round(2) %>%
  sprintf("%.2f", .)

nc_tillers <- simulation_data_TL %>%
  filter(time == max(time), species == 1) %>%
  pull(nbranches) %>%
  mean() %>%
  round(2) %>%
  sprintf("%.2f", .)

mhc_tillers <- simulation_data_TMH %>%
  filter(time == max(time), species == 1) %>%
  pull(nbranches) %>%
  mean() %>%
  round(2) %>%
  sprintf("%.2f", .)

mlc_tillers <- simulation_data_TML %>%
  filter(time == max(time), species == 1) %>%
  pull(nbranches) %>%
  mean() %>%
  round(2) %>%
  sprintf("%.2f", .)

sim_T_field <- bind_rows(
  mutate(sim_control_field, Treatment = paste0("ICT (", ic_tillers, ")")),
  mutate(sim_TH_field, Treatment = paste0("LT (", hc_tillers, ")")),  # TH = high competition = LOW tiller number
  mutate(sim_TL_field, Treatment = paste0("HT (", nc_tillers, ")")),  # TL = low competition = HIGH tiller number
  mutate(sim_TMH_field, Treatment = paste0("MLT (", mhc_tillers, ")")),  # TMH = medium-high competition = MED-LOW tiller number
  mutate(sim_TML_field, Treatment = paste0("MHT (", mlc_tillers, ")"))  # TML = medium-low competition = MED-HIGH tiller number
) %>%
mutate(Treatment = factor(Treatment, levels = c(
  paste0("HT (", nc_tillers, ")"),
  paste0("MHT (", mlc_tillers, ")"),
  paste0("ICT (", ic_tillers, ")"),
  paste0("MLT (", mhc_tillers, ")"),
  paste0("LT (", hc_tillers, ")")
)))

# Get end values for weed annotations
end_values_weeds_T <- sim_T_field %>%
  filter(species_name == "Weed", time == max(time)) %>%
  mutate(label = format(round(above_ground_biomass, 1), nsmall = 1),
         weed_treatment = paste("Weed -", Treatment))

# Build weed color mapping for T treatments
weed_colors_T <- setNames(shade_palettes$weed, levels(sim_T_field$Treatment))

(
plot_weeds_T <- ggplot(data = filter(sim_T_field, species_name == "Weed"), aes(x = time, y = above_ground_biomass, color = Treatment, fill = Treatment)) +
  geom_line(linewidth = 1.0, show.legend = TRUE) +
  geom_ribbon(aes(ymin = above_ground_biomass - above_ground_biomass_se, ymax = above_ground_biomass + above_ground_biomass_se), alpha = 0.2, color = NA) +
  geom_text_repel(data = end_values_weeds_T, aes(x = time, y = above_ground_biomass, label = gsub(" \\(.*\\)", "", Treatment)),
            size = 3, hjust = 0, show.legend = FALSE, direction = "y", nudge_x = 5, xlim = c(NA, Inf),
            segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = weed_colors_T) +
  scale_fill_manual(name = "Treatment", values = weed_colors_T) +
  coord_cartesian(ylim = c(0, 50), clip = "off") +
  theme_classic(base_size = 15) +
  theme(plot.margin = margin(5, 50, 5, 5)) +
  labs(
    y = bquote("Weed biomass (g m"^-2*")"),
    x = "Time (days)"
  )
)

# Above-ground biomass plot
# Prepare data with combined species-treatment variable
sim_T_field_biomass <- sim_T_field %>%
  filter(species_name %in% c("Cereal", "Legume")) %>%
  mutate(species_treatment = paste(species_name, "-", Treatment),
         species_treatment = factor(species_treatment,
                                   levels = c(paste("Cereal", "-", levels(Treatment)),
                                            paste("Legume", "-", levels(Treatment)))))

# Get treatment levels for ordering
treatment_levels <- levels(sim_T_field$Treatment)

# Create color mappings using shade palettes
n_treatments <- length(treatment_levels)
species_treatment_levels <- levels(sim_T_field_biomass$species_treatment)
color_values <- c(
  setNames(shade_palettes$cereal, paste("Cereal", "-", treatment_levels)),
  setNames(shade_palettes$legume, paste("Legume", "-", treatment_levels))
)

# Get end values for annotations
end_values_biomass_T <- sim_T_field_biomass %>%
  filter(time == max(time)) %>%
  mutate(label = format(round(above_ground_biomass, 1), nsmall = 1))

(
plot_biomass_T <- ggplot(data = sim_T_field_biomass,
                         aes(x = time, y = above_ground_biomass,
                             color = species_treatment,
                             fill = species_treatment)) +
  geom_ribbon(aes(ymin = above_ground_biomass - above_ground_biomass_se, ymax = above_ground_biomass + above_ground_biomass_se), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_text_repel(data = end_values_biomass_T, aes(x = time, y = above_ground_biomass, label = gsub(" \\(.*\\)", "", Treatment)),
            size = 3, hjust = 0, show.legend = FALSE, direction = "y", nudge_x = 5, xlim = c(NA, Inf),
            segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = color_values) +
  scale_fill_manual(name = "Treatment", values = color_values) +
  coord_cartesian(ylim = c(0, 750), clip = "off") +
  theme_classic(base_size = 15) +
  theme(legend.key.width = unit(1.5, "cm"), plot.margin = margin(5, 50, 5, 5)) +
  labs(
    y = bquote("Above-ground biomass (g m"^-2*")"),
    x = "Time (days)"
  )
)

# Yield (grain biomass) time series line plot
sim_T_field_yield <- sim_T_field %>%
  filter(species_name %in% c("Cereal", "Legume")) %>%
  mutate(species_treatment = paste(species_name, "-", Treatment),
         species_treatment = factor(species_treatment,
                                   levels = c(paste("Cereal", "-", levels(Treatment)),
                                            paste("Legume", "-", levels(Treatment)))))

end_values_yield_T <- sim_T_field_yield %>%
  filter(time == max(time)) %>%
  mutate(label = format(round(fruit_biomass, 1), nsmall = 1))

(
plot_yield_T <- ggplot(data = sim_T_field_yield,
                       aes(x = time, y = fruit_biomass,
                           color = species_treatment,
                           fill = species_treatment)) +
  geom_ribbon(aes(ymin = fruit_biomass - fruit_biomass_se, ymax = fruit_biomass + fruit_biomass_se), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_text_repel(data = end_values_yield_T, aes(x = time, y = fruit_biomass, label = gsub(" \\(.*\\)", "", Treatment)),
            size = 3, hjust = 0, show.legend = FALSE, direction = "y", nudge_x = 5, xlim = c(NA, Inf),
            segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = color_values) +
  scale_fill_manual(name = "Treatment", values = color_values) +
  coord_cartesian(ylim = c(0, 450), clip = "off") +
  theme_classic(base_size = 15) +
  theme(legend.key.width = unit(1.5, "cm"), plot.margin = margin(5, 50, 5, 5)) +
  labs(
    y = bquote("Grain biomass (g m"^-2*")"),
    x = "Time (days)"
  )
)

#### Tillers (Stage 3 Active) ####
sim_control_field_A <- simulation_data_control_field_A %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    run_id
  ) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  )

sim_TH_field_A <- simulation_data_TH_field_A %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    run_id
  ) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  )

sim_TL_field_A <- simulation_data_TL_field_A %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    run_id
  ) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  )

sim_TMH_field_A <- simulation_data_TMH_field_A %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    run_id
  ) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  )

sim_TML_field_A <- simulation_data_TML_field_A %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    run_id
  ) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  )

sim_T_field_A <- bind_rows(
  mutate(sim_control_field_A, Treatment = paste0("ICT (", ic_tillers, ")")),
  mutate(sim_TH_field_A, Treatment = paste0("LT (", hc_tillers, ")")),  # TH = high competition = LOW tiller number
  mutate(sim_TL_field_A, Treatment = paste0("HT (", nc_tillers, ")")),  # TL = low competition = HIGH tiller number
  mutate(sim_TMH_field_A, Treatment = paste0("MLT (", mhc_tillers, ")")),  # TMH = medium-high competition
  mutate(sim_TML_field_A, Treatment = paste0("MHT (", mlc_tillers, ")"))  # TML = medium-low competition
) %>%
mutate(Treatment = factor(Treatment, levels = c(
  paste0("HT (", nc_tillers, ")"),
  paste0("MHT (", mlc_tillers, ")"),
  paste0("ICT (", ic_tillers, ")"),
  paste0("MLT (", mhc_tillers, ")"),
  paste0("LT (", hc_tillers, ")")
)))

# Get end values for weed annotations (Stage 3 Active)
end_values_weeds_T_A <- sim_T_field_A %>%
  filter(species_name == "Weed", time == max(time)) %>%
  mutate(label = format(round(above_ground_biomass, 1), nsmall = 1),
         weed_treatment = paste("Weed -", Treatment))

# Build weed color mapping for T_A treatments
weed_colors_T_A <- setNames(shade_palettes$weed, levels(sim_T_field_A$Treatment))

(
plot_weeds_T_A <- ggplot(data = filter(sim_T_field_A, species_name == "Weed"), aes(x = time, y = above_ground_biomass, color = Treatment, fill = Treatment)) +
  geom_line(linewidth = 1.0, show.legend = TRUE) +
  geom_ribbon(aes(ymin = above_ground_biomass - above_ground_biomass_se, ymax = above_ground_biomass + above_ground_biomass_se), alpha = 0.2, color = NA) +
  geom_text_repel(data = end_values_weeds_T_A, aes(x = time, y = above_ground_biomass, label = gsub(" \\(.*\\)", "", Treatment)),
            size = 3, hjust = 0, show.legend = FALSE, direction = "y", nudge_x = 5, xlim = c(NA, Inf),
            segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = weed_colors_T_A) +
  scale_fill_manual(name = "Treatment", values = weed_colors_T_A) +
  coord_cartesian(ylim = c(0, 50), clip = "off") +
  theme_classic(base_size = 15) +
  theme(plot.margin = margin(5, 50, 5, 5)) +
  labs(
    y = bquote("Weed biomass (g m"^-2*")"),
    x = "Time (days)"
  )
)

# Above-ground biomass plot (Stage 3 Active)
# Prepare data with combined species-treatment variable  
sim_T_field_A_biomass <- sim_T_field_A %>%
  filter(species_name == "Legume") %>%
  mutate(species_treatment = paste(species_name, "-", Treatment),
         species_treatment = factor(species_treatment,
                                   levels = paste("Legume", "-", levels(Treatment))))

# Get end values for annotations
end_values_biomass_T_A <- sim_T_field_A_biomass %>%
  filter(time == max(time)) %>%
  mutate(label = format(round(above_ground_biomass, 1), nsmall = 1))

# Create color mappings (only Legume) using shade palette
species_treatment_levels_A <- levels(sim_T_field_A_biomass$species_treatment)
color_values_A <- setNames(shade_palettes$legume, species_treatment_levels_A)

(
plot_biomass_T_A <- ggplot(data = sim_T_field_A_biomass,
                           aes(x = time, y = above_ground_biomass,
                               color = species_treatment,
                               fill = species_treatment)) +
  geom_ribbon(aes(ymin = above_ground_biomass - above_ground_biomass_se, ymax = above_ground_biomass + above_ground_biomass_se), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_text_repel(data = end_values_biomass_T_A, aes(x = time, y = above_ground_biomass, label = gsub(" \\(.*\\)", "", Treatment)),
            size = 3, hjust = 0, show.legend = FALSE, direction = "y", nudge_x = 5, xlim = c(NA, Inf),
            segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = color_values_A, guide = "none") +
  scale_fill_manual(name = "Treatment", values = color_values_A, guide = "none") +
  coord_cartesian(ylim = c(0, 750), clip = "off") +
  theme_classic(base_size = 15) +
  theme(legend.key.width = unit(1.5, "cm"), plot.margin = margin(5, 50, 5, 5)) +
  labs(
    y = bquote("Above-ground biomass (g m"^-2*")"),
    x = "Time (days)"
  )
)

# Yield (grain biomass) time series line plot (Stage 3 Active)
sim_T_field_A_yield <- sim_T_field_A %>%
  filter(species_name == "Legume") %>%
  mutate(species_treatment = paste(species_name, "-", Treatment),
         species_treatment = factor(species_treatment,
                                   levels = paste("Legume", "-", levels(Treatment))))

end_values_yield_T_A <- sim_T_field_A_yield %>%
  filter(time == max(time)) %>%
  mutate(label = format(round(fruit_biomass, 1), nsmall = 1))

(
plot_yield_T_A <- ggplot(data = sim_T_field_A_yield,
                         aes(x = time, y = fruit_biomass,
                             color = species_treatment,
                             fill = species_treatment)) +
  geom_ribbon(aes(ymin = fruit_biomass - fruit_biomass_se, ymax = fruit_biomass + fruit_biomass_se), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_text_repel(data = end_values_yield_T_A, aes(x = time, y = fruit_biomass, label = gsub(" \\(.*\\)", "", Treatment)),
            size = 3, hjust = 0, show.legend = FALSE, direction = "y", nudge_x = 5, xlim = c(NA, Inf),
            segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = color_values_A, guide = "none") +
  scale_fill_manual(name = "Treatment", values = color_values_A, guide = "none") +
  coord_cartesian(ylim = c(0, 450), clip = "off") +
  theme_classic(base_size = 15) +
  theme(legend.key.width = unit(1.5, "cm"), plot.margin = margin(5, 50, 5, 5)) +
  labs(
    y = bquote("Grain biomass (g m"^-2*")"),
    x = "Time (days)"
  )
)

(
  plot_T <-
    plot_weeds_T + theme(legend.position = "none") +
    plot_weeds_T_A + theme(legend.position = "none") +
    plot_biomass_T + theme(legend.position = "none") +
    plot_biomass_T_A + theme(legend.position = "none") +
    plot_yield_T + theme(legend.position = "none") +
    plot_yield_T_A + theme(legend.position = "none") +
    plot_layout(ncol = 2, nrow = 3) +
    plot_annotation(
      tag_levels = "a",
      caption = paste0("HT = High tiller number (", nc_tillers, ");  MHT = Med-high tiller number (", mlc_tillers, ");  ICT = Intercrop tiller number (", ic_tillers, ");  MLT = Med-low tiller number (", mhc_tillers, ");  LT = Low tiller number (", hc_tillers, ")")
    ) &
    theme(plot.caption = element_text(size = 10, hjust = 0.5, margin = margin(t = 10)))
)

# End-value weed biomass bar plots
(
plot_weed_bar_T <- ggplot(data = end_values_weeds_T, aes(x = Treatment, y = above_ground_biomass, fill = weed_treatment)) +
  geom_col(width = 0.7) +
  geom_errorbar(aes(ymin = above_ground_biomass - above_ground_biomass_se, ymax = above_ground_biomass + above_ground_biomass_se), width = 0.2) +
  scale_fill_manual(name = "Treatment", values = setNames(weed_colors_T, paste("Weed -", names(weed_colors_T)))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  theme_classic(base_size = 15) +
  labs(y = bquote("Final weed biomass (g m"^-2*")"), x = "Treatment") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
)

(
plot_weed_bar_T_A <- ggplot(data = end_values_weeds_T_A, aes(x = Treatment, y = above_ground_biomass, fill = weed_treatment)) +
  geom_col(width = 0.7) +
  geom_errorbar(aes(ymin = above_ground_biomass - above_ground_biomass_se, ymax = above_ground_biomass + above_ground_biomass_se), width = 0.2) +
  scale_fill_manual(name = "Treatment", values = setNames(weed_colors_T_A, paste("Weed -", names(weed_colors_T_A)))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  theme_classic(base_size = 15) +
  labs(y = bquote("Final weed biomass (g m"^-2*")"), x = "Treatment") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
)

# End-value above-ground biomass bar plots
(
plot_agb_bar_T <- ggplot(data = end_values_biomass_T, aes(x = Treatment, y = above_ground_biomass, fill = species_treatment)) +
  geom_col(width = 0.7, position = position_dodge2(width = 0.7, preserve = "single", padding = 0)) +
  geom_errorbar(aes(ymin = above_ground_biomass - above_ground_biomass_se, ymax = above_ground_biomass + above_ground_biomass_se), width = 0.2, position = position_dodge2(width = 0.7, preserve = "single", padding = 0)) +
  scale_fill_manual(name = "Treatment", values = color_values) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  facet_wrap(~ species_name, scales = "free_x") +
  theme_classic(base_size = 15) +
  labs(y = bquote("Final above-ground biomass (g m"^-2*")"), x = "Treatment") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), strip.text = element_blank())
)

(
plot_agb_bar_T_A <- ggplot(data = end_values_biomass_T_A, aes(x = Treatment, y = above_ground_biomass, fill = Treatment)) +
  geom_col(width = 0.7) +
  geom_errorbar(aes(ymin = above_ground_biomass - above_ground_biomass_se, ymax = above_ground_biomass + above_ground_biomass_se), width = 0.2) +
  scale_fill_manual(name = "Treatment", values = setNames(shade_palettes$legume, levels(end_values_biomass_T_A$Treatment))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  theme_classic(base_size = 15) +
  labs(y = bquote("Final above-ground biomass (g m"^-2*")"), x = "Treatment") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
)

# Combined bar plot figure
(
  plot_T_bars_grid <-
    plot_weed_bar_T + theme(axis.title.x = element_blank()) + 
    plot_weed_bar_T_A + theme(axis.title.x = element_blank()) + 
    plot_agb_bar_T + theme(axis.title.x = element_blank()) + 
    plot_agb_bar_T_A + theme(axis.title.x = element_blank()) + 
    plot_layout(ncol = 2, nrow = 2) +
    plot_annotation(
      tag_levels = "a",
      caption = paste0("HT = High tiller number (", nc_tillers, ");  MHT = Med-high tiller number (", mlc_tillers, ");  ICT = Intercrop tiller number (", ic_tillers, ");  MLT = Med-low tiller number (", mhc_tillers, ");  LT = Low tiller number (", hc_tillers, ")"),
      theme = theme(plot.caption = element_text(size = 12, hjust = 0.5, margin = margin(t = 10)))
    )
)
(
  plot_T_bars <- cowplot::plot_grid(
    plot_T_bars_grid, species_legend_grob,
    ncol = 1, rel_heights = c(1, 0.05)
  )
)

#### Plant Height (SIL) ####
simulation_height_height <- bind_rows(
  simulation_data_SILH %>% 
    mutate(
        Treatment = "High SIL"
    ),
  simulation_data_SILL %>% 
    mutate(
        Treatment = "Low SIL"
    )
) %>%
  dplyr::select(
    time,
    species_name,
    Treatment,
    height) %>% 
  group_by(time, species_name, Treatment) %>% 
  summarise(height = mean(height, na.rm = TRUE), .groups = "drop")

(
plot_height_height <- ggplot() +
  geom_line(data = simulation_height_height, aes(x = time, y = height, color = species_name), linewidth = 1) +
  scale_color_manual(name = "Crop", values = model_colors) +
  facet_wrap(~ Treatment) +
  labs(
    y = bquote("Above-ground biomass (g m"^-2*")"),
    x = "Time (days)",
  ) +
  theme_classic(base_size = 15)
)

sim_control_field_height <- simulation_data_control_field %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    run_id
  ) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  )

sim_SILH_field <- simulation_data_SILH_field %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    run_id
  ) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  )

sim_SILL_field <- simulation_data_SILL_field %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    run_id
  ) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  )

sim_SILMH_field <- simulation_data_SILMH_field %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    run_id
  ) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  )

sim_SILML_field <- simulation_data_SILML_field %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    run_id
  ) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  )

# SIL values (mean_SIL is already in mm/mg, matching Table S.2 units, so no
# additional unit conversion is applied)
ic_sil <- simulation_data_control %>%
  filter(time == max(time), species == 1) %>%
  pull(mean_SIL) %>%
  mean() %>%
  round(3) %>%
  sprintf("%.3f", .)

hc_sil <- simulation_data_SILH %>%
  filter(time == max(time), species == 1) %>%
  pull(mean_SIL) %>%
  mean() %>%
  round(3) %>%
  sprintf("%.3f", .)

nc_sil <- simulation_data_SILL %>%
  filter(time == max(time), species == 1) %>%
  pull(mean_SIL) %>%
  mean() %>%
  round(3) %>%
  sprintf("%.3f", .)

mhc_sil <- simulation_data_SILMH %>%
  filter(time == max(time), species == 1) %>%
  pull(mean_SIL) %>%
  mean() %>%
  round(3) %>%
  sprintf("%.3f", .)

mlc_sil <- simulation_data_SILML %>%
  filter(time == max(time), species == 1) %>%
  pull(mean_SIL) %>%
  mean() %>%
  round(3) %>%
  sprintf("%.3f", .)

sim_SIL_field <- bind_rows(
  mutate(sim_control_field_height, Treatment = paste0("ICSIL (", ic_sil, ")")),
  mutate(sim_SILH_field, Treatment = paste0("HSIL (", hc_sil, ")")),
  mutate(sim_SILL_field, Treatment = paste0("LSIL (", nc_sil, ")")),
  mutate(sim_SILMH_field, Treatment = paste0("MHSIL (", mhc_sil, ")")),
  mutate(sim_SILML_field, Treatment = paste0("MLSIL (", mlc_sil, ")"))
) %>%
mutate(Treatment = factor(Treatment, levels = c(
  paste0("LSIL (", nc_sil, ")"),
  paste0("MLSIL (", mlc_sil, ")"),
  paste0("ICSIL (", ic_sil, ")"),
  paste0("MHSIL (", mhc_sil, ")"),
  paste0("HSIL (", hc_sil, ")")
)))

# Get end values for weed annotations
end_values_weeds_SIL <- sim_SIL_field %>%
  filter(species_name == "Weed", time == max(time)) %>%
  mutate(label = format(round(above_ground_biomass, 1), nsmall = 1),
         weed_treatment = paste("Weed -", Treatment))

weed_colors_SIL <- setNames(shade_palettes$weed, levels(sim_SIL_field$Treatment))

(
plot_weeds_SIL <- ggplot(data = filter(sim_SIL_field, species_name == "Weed"), aes(x = time, y = above_ground_biomass, color = Treatment, fill = Treatment)) +
  geom_line(linewidth = 1.0, show.legend = TRUE) +
  geom_ribbon(aes(ymin = above_ground_biomass - above_ground_biomass_se, ymax = above_ground_biomass + above_ground_biomass_se), alpha = 0.2, color = NA) +
  geom_text_repel(data = end_values_weeds_SIL, aes(x = time, y = above_ground_biomass, label = gsub(" \\(.*\\)", "", Treatment)),
            size = 3, hjust = 0, show.legend = FALSE, direction = "y", nudge_x = 5, xlim = c(NA, Inf),
            segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = weed_colors_SIL) +
  scale_fill_manual(name = "Treatment", values = weed_colors_SIL) +
  coord_cartesian(ylim = c(0, 50), clip = "off") +
  theme_classic(base_size = 15) +
  theme(plot.margin = margin(5, 50, 5, 5)) +
  labs(
    y = bquote("Weed biomass (g m"^-2*")"),
    x = "Time (days)"
  )
)

# Above-ground biomass plot
# Prepare data with combined species-treatment variable
sim_SIL_field_biomass <- sim_SIL_field %>%
  filter(species_name %in% c("Cereal", "Legume")) %>%
  mutate(species_treatment = paste(species_name, "-", Treatment),
         species_treatment = factor(species_treatment,
                                   levels = c(paste("Cereal", "-", levels(Treatment)),
                                            paste("Legume", "-", levels(Treatment)))))

# Get end values for annotations
end_values_biomass_SIL <- sim_SIL_field_biomass %>%
  filter(time == max(time)) %>%
  mutate(label = format(round(above_ground_biomass, 1), nsmall = 1))

# Create color mappings using shade palettes
species_treatment_levels_SIL <- levels(sim_SIL_field_biomass$species_treatment)
color_values_SIL <- c(
  setNames(shade_palettes$cereal, paste("Cereal", "-", levels(sim_SIL_field$Treatment))),
  setNames(shade_palettes$legume, paste("Legume", "-", levels(sim_SIL_field$Treatment)))
)

(
plot_biomass_SIL <- ggplot(data = sim_SIL_field_biomass,
                           aes(x = time, y = above_ground_biomass,
                               color = species_treatment,
                               fill = species_treatment)) +
  geom_ribbon(aes(ymin = above_ground_biomass - above_ground_biomass_se, ymax = above_ground_biomass + above_ground_biomass_se), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_text_repel(data = end_values_biomass_SIL, aes(x = time, y = above_ground_biomass, label = gsub(" \\(.*\\)", "", Treatment)),
            size = 3, hjust = 0, show.legend = FALSE, direction = "y", nudge_x = 5, xlim = c(NA, Inf),
            segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = color_values_SIL) +
  scale_fill_manual(name = "Treatment", values = color_values_SIL) +
  coord_cartesian(ylim = c(0, 750), clip = "off") +
  theme_classic(base_size = 15) +
  theme(legend.key.width = unit(1.5, "cm"), plot.margin = margin(5, 50, 5, 5)) +
  labs(
    y = bquote("Above-ground biomass (g m"^-2*")"),
    x = "Time (days)"
  )
)

# Yield (grain biomass) time series line plot
sim_SIL_field_yield <- sim_SIL_field %>%
  filter(species_name %in% c("Cereal", "Legume")) %>%
  mutate(species_treatment = paste(species_name, "-", Treatment),
         species_treatment = factor(species_treatment,
                                   levels = c(paste("Cereal", "-", levels(Treatment)),
                                            paste("Legume", "-", levels(Treatment)))))

end_values_yield_SIL <- sim_SIL_field_yield %>%
  filter(time == max(time)) %>%
  mutate(label = format(round(fruit_biomass, 1), nsmall = 1))

(
plot_yield_SIL <- ggplot(data = sim_SIL_field_yield,
                         aes(x = time, y = fruit_biomass,
                             color = species_treatment,
                             fill = species_treatment)) +
  geom_ribbon(aes(ymin = fruit_biomass - fruit_biomass_se, ymax = fruit_biomass + fruit_biomass_se), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_text_repel(data = end_values_yield_SIL, aes(x = time, y = fruit_biomass, label = gsub(" \\(.*\\)", "", Treatment)),
            size = 3, hjust = 0, show.legend = FALSE, direction = "y", nudge_x = 5, xlim = c(NA, Inf),
            segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = color_values_SIL) +
  scale_fill_manual(name = "Treatment", values = color_values_SIL) +
  coord_cartesian(ylim = c(0, 450), clip = "off") +
  theme_classic(base_size = 15) +
  theme(legend.key.width = unit(1.5, "cm"), plot.margin = margin(5, 50, 5, 5)) +
  labs(
    y = bquote("Grain biomass (g m"^-2*")"),
    x = "Time (days)"
  )
)

#### SIL (Stage 3 Active) ####
sim_control_field_height_A <- simulation_data_control_field_A %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    run_id
  ) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  )

sim_SILH_field_A <- simulation_data_SILH_field_A %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    run_id
  ) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  )

sim_SILL_field_A <- simulation_data_SILL_field_A %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    run_id
  ) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  )

sim_SILMH_field_A <- simulation_data_SILMH_field_A %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    run_id
  ) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  )

sim_SILML_field_A <- simulation_data_SILML_field_A %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    run_id
  ) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  )

sim_SIL_field_A <- bind_rows(
  mutate(sim_control_field_height_A, Treatment = paste0("ICSIL (", ic_sil, ")")),
  mutate(sim_SILH_field_A, Treatment = paste0("HSIL (", hc_sil, ")")),
  mutate(sim_SILL_field_A, Treatment = paste0("LSIL (", nc_sil, ")")),
  mutate(sim_SILMH_field_A, Treatment = paste0("MHSIL (", mhc_sil, ")")),
  mutate(sim_SILML_field_A, Treatment = paste0("MLSIL (", mlc_sil, ")"))
) %>%
mutate(Treatment = factor(Treatment, levels = c(
  paste0("LSIL (", nc_sil, ")"),
  paste0("MLSIL (", mlc_sil, ")"),
  paste0("ICSIL (", ic_sil, ")"),
  paste0("MHSIL (", mhc_sil, ")"),
  paste0("HSIL (", hc_sil, ")")
)))

# Get end values for weed annotations (Stage 3 Active)
end_values_weeds_SIL_A <- sim_SIL_field_A %>%
  filter(species_name == "Weed", time == max(time)) %>%
  mutate(label = format(round(above_ground_biomass, 1), nsmall = 1),
         weed_treatment = paste("Weed -", Treatment))

weed_colors_SIL_A <- setNames(shade_palettes$weed, levels(sim_SIL_field_A$Treatment))

(
plot_weeds_SIL_A <- ggplot(data = filter(sim_SIL_field_A, species_name == "Weed"), aes(x = time, y = above_ground_biomass, color = Treatment, fill = Treatment)) +
  geom_line(linewidth = 1.0, show.legend = TRUE) +
  geom_ribbon(aes(ymin = above_ground_biomass - above_ground_biomass_se, ymax = above_ground_biomass + above_ground_biomass_se), alpha = 0.2, color = NA) +
  geom_text_repel(data = end_values_weeds_SIL_A, aes(x = time, y = above_ground_biomass, label = gsub(" \\(.*\\)", "", Treatment)),
            size = 3, hjust = 0, show.legend = FALSE, direction = "y", nudge_x = 5, xlim = c(NA, Inf),
            segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = weed_colors_SIL_A) +
  scale_fill_manual(name = "Treatment", values = weed_colors_SIL_A) +
  coord_cartesian(ylim = c(0, 50), clip = "off") +
  theme_classic(base_size = 15) +
  theme(plot.margin = margin(5, 50, 5, 5)) +
  labs(
    y = bquote("Weed biomass (g m"^-2*")"),
    x = "Time (days)"
  )
)

# Above-ground biomass plot (Stage 3 Active)
# Prepare data with combined species-treatment variable
sim_SIL_field_A_biomass <- sim_SIL_field_A %>%
  filter(species_name == "Legume") %>%
  mutate(species_treatment = paste(species_name, "-", Treatment),
         species_treatment = factor(species_treatment,
                                   levels = paste("Legume", "-", levels(Treatment))))

# Get end values for annotations
end_values_biomass_SIL_A <- sim_SIL_field_A_biomass %>%
  filter(time == max(time)) %>%
  mutate(label = format(round(above_ground_biomass, 1), nsmall = 1))

# Create color mappings (only Legume) using shade palette
species_treatment_levels_SIL_A <- levels(sim_SIL_field_A_biomass$species_treatment)
color_values_SIL_A <- setNames(shade_palettes$legume, species_treatment_levels_SIL_A)

(
plot_biomass_SIL_A <- ggplot(data = sim_SIL_field_A_biomass,
                             aes(x = time, y = above_ground_biomass,
                                 color = species_treatment,
                                 fill = species_treatment)) +
  geom_ribbon(aes(ymin = above_ground_biomass - above_ground_biomass_se, ymax = above_ground_biomass + above_ground_biomass_se), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_text_repel(data = end_values_biomass_SIL_A, aes(x = time, y = above_ground_biomass, label = gsub(" \\(.*\\)", "", Treatment)),
            size = 3, hjust = 0, show.legend = FALSE, direction = "y", nudge_x = 5, xlim = c(NA, Inf),
            segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = color_values_SIL_A, guide = "none") +
  scale_fill_manual(name = "Treatment", values = color_values_SIL_A, guide = "none") +
  coord_cartesian(ylim = c(0, 750), clip = "off") +
  theme_classic(base_size = 15) +
  theme(legend.key.width = unit(1.5, "cm"), plot.margin = margin(5, 50, 5, 5)) +
  labs(
    y = bquote("Above-ground biomass (g m"^-2*")"),
    x = "Time (days)"
  )
)

# Yield (grain biomass) time series line plot (Stage 3 Active)
sim_SIL_field_A_yield <- sim_SIL_field_A %>%
  filter(species_name == "Legume") %>%
  mutate(species_treatment = paste(species_name, "-", Treatment),
         species_treatment = factor(species_treatment,
                                   levels = paste("Legume", "-", levels(Treatment))))

end_values_yield_SIL_A <- sim_SIL_field_A_yield %>%
  filter(time == max(time)) %>%
  mutate(label = format(round(fruit_biomass, 1), nsmall = 1))

(
plot_yield_SIL_A <- ggplot(data = sim_SIL_field_A_yield,
                           aes(x = time, y = fruit_biomass,
                               color = species_treatment,
                               fill = species_treatment)) +
  geom_ribbon(aes(ymin = fruit_biomass - fruit_biomass_se, ymax = fruit_biomass + fruit_biomass_se), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_text_repel(data = end_values_yield_SIL_A, aes(x = time, y = fruit_biomass, label = gsub(" \\(.*\\)", "", Treatment)),
            size = 3, hjust = 0, show.legend = FALSE, direction = "y", nudge_x = 5, xlim = c(NA, Inf),
            segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = color_values_SIL_A, guide = "none") +
  scale_fill_manual(name = "Treatment", values = color_values_SIL_A, guide = "none") +
  coord_cartesian(ylim = c(0, 450), clip = "off") +
  theme_classic(base_size = 15) +
  theme(legend.key.width = unit(1.5, "cm"), plot.margin = margin(5, 50, 5, 5)) +
  labs(
    y = bquote("Grain biomass (g m"^-2*")"),
    x = "Time (days)"
  )
)

(
  plot_SIL <-
    plot_weeds_SIL + theme(legend.position = "none") +
    plot_weeds_SIL_A + theme(legend.position = "none") +
    plot_biomass_SIL + theme(legend.position = "none") +
    plot_biomass_SIL_A + theme(legend.position = "none") +
    plot_yield_SIL + theme(legend.position = "none") +
    plot_yield_SIL_A + theme(legend.position = "none") +
    plot_layout(ncol = 2, nrow = 3) +
    plot_annotation(
      tag_levels = "a",
      caption = paste0("LSIL = Low SIL (", nc_sil, ");  MLSIL = Med-low SIL (", mlc_sil, ");  ICSIL = Intercrop SIL (", ic_sil, ");  MHSIL = Med-high SIL (", mhc_sil, ");  HSIL = High SIL (", hc_sil, ")")
    ) &
    theme(plot.caption = element_text(size = 10, hjust = 0.5, margin = margin(t = 10)))
)

# End-value weed biomass bar plots
(
plot_weed_bar_SIL <- ggplot(data = end_values_weeds_SIL, aes(x = Treatment, y = above_ground_biomass, fill = weed_treatment)) +
  geom_col(width = 0.7) +
  geom_errorbar(aes(ymin = above_ground_biomass - above_ground_biomass_se, ymax = above_ground_biomass + above_ground_biomass_se), width = 0.2) +
  scale_fill_manual(name = "Treatment", values = setNames(weed_colors_SIL, paste("Weed -", names(weed_colors_SIL)))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  theme_classic(base_size = 15) +
  labs(y = bquote("Final weed biomass (g m"^-2*")"), x = "Treatment") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
)

(
plot_weed_bar_SIL_A <- ggplot(data = end_values_weeds_SIL_A, aes(x = Treatment, y = above_ground_biomass, fill = weed_treatment)) +
  geom_col(width = 0.7) +
  geom_errorbar(aes(ymin = above_ground_biomass - above_ground_biomass_se, ymax = above_ground_biomass + above_ground_biomass_se), width = 0.2) +
  scale_fill_manual(name = "Treatment", values = setNames(weed_colors_SIL_A, paste("Weed -", names(weed_colors_SIL_A)))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  theme_classic(base_size = 15) +
  labs(y = bquote("Final weed biomass (g m"^-2*")"), x = "Treatment") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
)

# End-value above-ground biomass bar plots
(
plot_agb_bar_SIL <- ggplot(data = end_values_biomass_SIL, aes(x = Treatment, y = above_ground_biomass, fill = species_treatment)) +
  geom_col(width = 0.7, position = position_dodge2(width = 0.7, preserve = "single", padding = 0)) +
  geom_errorbar(aes(ymin = above_ground_biomass - above_ground_biomass_se, ymax = above_ground_biomass + above_ground_biomass_se), width = 0.2, position = position_dodge2(width = 0.7, preserve = "single", padding = 0)) +
  scale_fill_manual(name = "Treatment", values = color_values_SIL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  facet_wrap(~ species_name, scales = "free_x") +
  theme_classic(base_size = 15) +
  labs(y = bquote("Final above-ground biomass (g m"^-2*")"), x = "Treatment") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), strip.text = element_blank())
)

(
plot_agb_bar_SIL_A <- ggplot(data = end_values_biomass_SIL_A, aes(x = Treatment, y = above_ground_biomass, fill = Treatment)) +
  geom_col(width = 0.7) +
  geom_errorbar(aes(ymin = above_ground_biomass - above_ground_biomass_se, ymax = above_ground_biomass + above_ground_biomass_se), width = 0.2) +
  scale_fill_manual(name = "Treatment", values = setNames(shade_palettes$legume, levels(end_values_biomass_SIL_A$Treatment))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  theme_classic(base_size = 15) +
  labs(y = bquote("Final above-ground biomass (g m"^-2*")"), x = "Treatment") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
)

# Combined bar plot figure
(
  plot_SIL_bars_grid <-
    plot_weed_bar_SIL +  theme(axis.title.x = element_blank()) + 
    plot_weed_bar_SIL_A +  theme(axis.title.x = element_blank()) + 
    plot_agb_bar_SIL +  theme(axis.title.x = element_blank()) + 
    plot_agb_bar_SIL_A +  theme(axis.title.x = element_blank()) + 
    plot_layout(ncol = 2, nrow = 2) +
    plot_annotation(
      tag_levels = "a",
      caption = paste0("LSIL = Low SIL (", nc_sil, ");  MLSIL = Med-low SIL (", mlc_sil, ");  ICSIL = Intercrop SIL (", ic_sil, ");  MHSIL = Med-high SIL (", mhc_sil, ");  HSIL = High SIL (", hc_sil, ")"),
      theme = theme(plot.caption = element_text(size = 12, hjust = 0.5, margin = margin(t = 10)))
    )
)
(
  plot_SIL_bars <- cowplot::plot_grid(
    plot_SIL_bars_grid, species_legend_grob,
    ncol = 1, rel_heights = c(1, 0.05)
  )
)

#### Specific Leaf Area (SLA) ####
sim_control_field_sla <- simulation_data_control_field %>%
  dplyr::select(
    time,
    species,
    leaf_area,
    leaf_biomass,
    fruit_biomass,
    above_ground_biomass,
    run_id
  ) %>%
  mutate(sla = leaf_area / leaf_biomass) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    leaf_area = mean(leaf_area, na.rm = TRUE),
    leaf_area_se = sd(leaf_area, na.rm = TRUE) / sqrt(n()),
    leaf_biomass = mean(leaf_biomass, na.rm = TRUE),
    leaf_biomass_se = sd(leaf_biomass, na.rm = TRUE) / sqrt(n()),
    sla = mean(sla, na.rm = TRUE),
    sla_se = sd(sla, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

sim_LMAH_field <- simulation_data_LMAH_field %>%
  dplyr::select(
    time,
    species,
    leaf_area,
    leaf_biomass,
    fruit_biomass,
    above_ground_biomass,
    run_id
  ) %>%
  mutate(sla = leaf_area / leaf_biomass) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    leaf_area = mean(leaf_area, na.rm = TRUE),
    leaf_area_se = sd(leaf_area, na.rm = TRUE) / sqrt(n()),
    leaf_biomass = mean(leaf_biomass, na.rm = TRUE),
    leaf_biomass_se = sd(leaf_biomass, na.rm = TRUE) / sqrt(n()),
    sla = mean(sla, na.rm = TRUE),
    sla_se = sd(sla, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

sim_LMAL_field <- simulation_data_LMAL_field %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    leaf_area,
    leaf_biomass,
    run_id
  ) %>%
  mutate(sla = leaf_area / leaf_biomass) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    leaf_area = mean(leaf_area, na.rm = TRUE),
    leaf_area_se = sd(leaf_area, na.rm = TRUE) / sqrt(n()),
    leaf_biomass = mean(leaf_biomass, na.rm = TRUE),
    leaf_biomass_se = sd(leaf_biomass, na.rm = TRUE) / sqrt(n()),
    sla = mean(sla, na.rm = TRUE),
    sla_se = sd(sla, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

sim_LMAMH_field <- simulation_data_LMAMH_field %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    leaf_area,
    leaf_biomass,
    run_id
  ) %>%
  mutate(sla = leaf_area / leaf_biomass) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    leaf_area = mean(leaf_area, na.rm = TRUE),
    leaf_area_se = sd(leaf_area, na.rm = TRUE) / sqrt(n()),
    leaf_biomass = mean(leaf_biomass, na.rm = TRUE),
    leaf_biomass_se = sd(leaf_biomass, na.rm = TRUE) / sqrt(n()),
    sla = mean(sla, na.rm = TRUE),
    sla_se = sd(sla, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

sim_LMAML_field <- simulation_data_LMAML_field %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    leaf_area,
    leaf_biomass,
    run_id
  ) %>%
  mutate(sla = leaf_area / leaf_biomass) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    leaf_area = mean(leaf_area, na.rm = TRUE),
    leaf_area_se = sd(leaf_area, na.rm = TRUE) / sqrt(n()),
    leaf_biomass = mean(leaf_biomass, na.rm = TRUE),
    leaf_biomass_se = sd(leaf_biomass, na.rm = TRUE) / sqrt(n()),
    sla = mean(sla, na.rm = TRUE),
    sla_se = sd(sla, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

ic_lma <- simulation_data_control %>%
  filter(time == max(time), species == 1) %>%
  pull(mean_LMA) %>%
  mean() %>%
  (function(x) 1 / x)() %>%
  round(3) %>%
  sprintf("%.3f", .)

hc_lma <- simulation_data_LMAH %>%
  filter(time == max(time), species == 1) %>%
  pull(mean_LMA) %>%
  mean() %>%
  (function(x) 1 / x)() %>%
  round(3) %>%
  sprintf("%.3f", .)

nc_lma <- simulation_data_LMAL %>%
  filter(time == max(time), species == 1) %>%
  pull(mean_LMA) %>%
  mean() %>%
  (function(x) 1 / x)() %>%
  round(3) %>%
  sprintf("%.3f", .)

mhc_lma <- simulation_data_LMAMH %>%
  filter(time == max(time), species == 1) %>%
  pull(mean_LMA) %>%
  mean() %>%
  (function(x) 1 / x)() %>%
  round(3) %>%
  sprintf("%.3f", .)

mlc_lma <- simulation_data_LMAML %>%
  filter(time == max(time), species == 1) %>%
  pull(mean_LMA) %>%
  mean() %>%
  (function(x) 1 / x)() %>%
  round(3) %>%
  sprintf("%.3f", .)

sim_LMA_field <- bind_rows(
  mutate(sim_control_field_sla, Treatment = paste0("ICSLA (", ic_lma, ")")),
  mutate(sim_LMAH_field, Treatment = paste0("HSLA (", hc_lma, ")")),
  mutate(sim_LMAL_field, Treatment = paste0("LSLA (", nc_lma, ")")),
  mutate(sim_LMAMH_field, Treatment = paste0("MHSLA (", mhc_lma, ")")),
  mutate(sim_LMAML_field, Treatment = paste0("MLSLA (", mlc_lma, ")"))
) %>%
mutate(Treatment = factor(Treatment, levels = c(
  paste0("LSLA (", nc_lma, ")"),
  paste0("MLSLA (", mlc_lma, ")"),
  paste0("ICSLA (", ic_lma, ")"),
  paste0("MHSLA (", mhc_lma, ")"),
  paste0("HSLA (", hc_lma, ")")
)))

# Get end values for weed annotations
end_values_weeds_LMA <- sim_LMA_field %>%
  filter(species_name == "Weed", time == max(time)) %>%
  mutate(label = format(round(above_ground_biomass, 1), nsmall = 1),
         weed_treatment = paste("Weed -", Treatment))

weed_colors_LMA <- setNames(shade_palettes$weed, levels(sim_LMA_field$Treatment))

(
plot_weeds_LMA <- ggplot(data = filter(sim_LMA_field, species_name == "Weed"), aes(x = time, y = above_ground_biomass, color = Treatment, fill = Treatment)) +
  geom_line(linewidth = 1.0, show.legend = TRUE) +
  geom_ribbon(aes(ymin = above_ground_biomass - above_ground_biomass_se, ymax = above_ground_biomass + above_ground_biomass_se), alpha = 0.2, color = NA) +
  geom_text_repel(data = end_values_weeds_LMA, aes(x = time, y = above_ground_biomass, label = gsub(" \\(.*\\)", "", Treatment)),
            size = 3, hjust = 0, show.legend = FALSE, direction = "y", nudge_x = 5, xlim = c(NA, Inf),
            segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = weed_colors_LMA) +
  scale_fill_manual(name = "Treatment", values = weed_colors_LMA) +
  coord_cartesian(ylim = c(0, 50), clip = "off") +
  theme_classic(base_size = 15) +
  theme(plot.margin = margin(5, 50, 5, 5)) +
  labs(
    y = bquote("Weed biomass (g m"^-2*")"),
    x = "Time (days)"
  )
)

# Above-ground biomass plot
# Prepare data with combined species-treatment variable
sim_LMA_field_biomass <- sim_LMA_field %>%
  filter(species_name %in% c("Cereal", "Legume")) %>%
  mutate(species_treatment = paste(species_name, "-", Treatment),
         species_treatment = factor(species_treatment,
                                   levels = c(paste("Cereal", "-", levels(Treatment)),
                                            paste("Legume", "-", levels(Treatment)))))

# Get end values for annotations
end_values_biomass_LMA <- sim_LMA_field_biomass %>%
  filter(time == max(time)) %>%
  mutate(label = format(round(above_ground_biomass, 1), nsmall = 1))

# Create color mappings using shade palettes
species_treatment_levels_LMA <- levels(sim_LMA_field_biomass$species_treatment)
color_values_LMA <- c(
  setNames(shade_palettes$cereal, paste("Cereal", "-", levels(sim_LMA_field$Treatment))),
  setNames(shade_palettes$legume, paste("Legume", "-", levels(sim_LMA_field$Treatment)))
)

(
plot_biomass_LMA <- ggplot(data = sim_LMA_field_biomass,
                           aes(x = time, y = above_ground_biomass,
                               color = species_treatment,
                               fill = species_treatment)) +
  geom_ribbon(aes(ymin = above_ground_biomass - above_ground_biomass_se, ymax = above_ground_biomass + above_ground_biomass_se), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_text_repel(data = end_values_biomass_LMA, aes(x = time, y = above_ground_biomass, label = gsub(" \\(.*\\)", "", Treatment)),
            size = 3, hjust = 0, show.legend = FALSE, direction = "y", nudge_x = 5, xlim = c(NA, Inf),
            segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = color_values_LMA) +
  scale_fill_manual(name = "Treatment", values = color_values_LMA) +
  coord_cartesian(clip = "off") +
  theme_classic(base_size = 15) +
  theme(legend.key.width = unit(1.5, "cm"), plot.margin = margin(5, 50, 5, 5)) +
  labs(
    y = bquote("Above-ground biomass (g m"^-2*")"),
    x = "Time (days)"
  )
)

# Yield (grain biomass) time series line plot
sim_LMA_field_yield <- sim_LMA_field %>%
  filter(species_name %in% c("Cereal", "Legume")) %>%
  mutate(species_treatment = paste(species_name, "-", Treatment),
         species_treatment = factor(species_treatment,
                                   levels = c(paste("Cereal", "-", levels(Treatment)),
                                            paste("Legume", "-", levels(Treatment)))))

end_values_yield_LMA <- sim_LMA_field_yield %>%
  filter(time == max(time)) %>%
  mutate(label = format(round(fruit_biomass, 1), nsmall = 1))

(
plot_yield_LMA <- ggplot(data = sim_LMA_field_yield,
                         aes(x = time, y = fruit_biomass,
                             color = species_treatment,
                             fill = species_treatment)) +
  geom_ribbon(aes(ymin = fruit_biomass - fruit_biomass_se, ymax = fruit_biomass + fruit_biomass_se), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_text_repel(data = end_values_yield_LMA, aes(x = time, y = fruit_biomass, label = gsub(" \\(.*\\)", "", Treatment)),
            size = 3, hjust = 0, show.legend = FALSE, direction = "y", nudge_x = 5, xlim = c(NA, Inf),
            segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = color_values_LMA) +
  scale_fill_manual(name = "Treatment", values = color_values_LMA) +
  coord_cartesian(ylim = c(0, 450), clip = "off") +
  theme_classic(base_size = 15) +
  theme(legend.key.width = unit(1.5, "cm"), plot.margin = margin(5, 50, 5, 5)) +
  labs(
    y = bquote("Grain biomass (g m"^-2*")"),
    x = "Time (days)"
  )
)

#### SLA (Stage 3 Active) ####
sim_control_field_sla_A <- simulation_data_control_field_A %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    run_id
  ) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  )

sim_LMAH_field_A <- simulation_data_LMAH_field_A %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    run_id
  ) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  )

sim_LMAL_field_A <- simulation_data_LMAL_field_A %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    run_id
  ) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  )

sim_LMAMH_field_A <- simulation_data_LMAMH_field_A %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    run_id
  ) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  )

sim_LMAML_field_A <- simulation_data_LMAML_field_A %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    run_id
  ) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  )

sim_LMA_field_A <- bind_rows(
  mutate(sim_control_field_sla_A, Treatment = paste0("ICSLA (", ic_lma, ")")),
  mutate(sim_LMAH_field_A, Treatment = paste0("HSLA (", hc_lma, ")")),
  mutate(sim_LMAL_field_A, Treatment = paste0("LSLA (", nc_lma, ")")),
  mutate(sim_LMAMH_field_A, Treatment = paste0("MHSLA (", mhc_lma, ")")),
  mutate(sim_LMAML_field_A, Treatment = paste0("MLSLA (", mlc_lma, ")"))
) %>%
mutate(Treatment = factor(Treatment, levels = c(
  paste0("LSLA (", nc_lma, ")"),
  paste0("MLSLA (", mlc_lma, ")"),
  paste0("ICSLA (", ic_lma, ")"),
  paste0("MHSLA (", mhc_lma, ")"),
  paste0("HSLA (", hc_lma, ")")
)))

# Get end values for weed annotations (Stage 3 Active)
end_values_weeds_LMA_A <- sim_LMA_field_A %>%
  filter(species_name == "Weed", time == max(time)) %>%
  mutate(label = format(round(above_ground_biomass, 1), nsmall = 1),
         weed_treatment = paste("Weed -", Treatment))

weed_colors_LMA_A <- setNames(shade_palettes$weed, levels(sim_LMA_field_A$Treatment))

(
plot_weeds_LMA_A <- ggplot(data = filter(sim_LMA_field_A, species_name == "Weed"), aes(x = time, y = above_ground_biomass, color = Treatment, fill = Treatment)) +
  geom_line(linewidth = 1.0, show.legend = TRUE) +
  geom_ribbon(aes(ymin = above_ground_biomass - above_ground_biomass_se, ymax = above_ground_biomass + above_ground_biomass_se), alpha = 0.2, color = NA) +
  geom_text_repel(data = end_values_weeds_LMA_A, aes(x = time, y = above_ground_biomass, label = gsub(" \\(.*\\)", "", Treatment)),
            size = 3, hjust = 0, show.legend = FALSE, direction = "y", nudge_x = 5, xlim = c(NA, Inf),
            segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = weed_colors_LMA_A) +
  scale_fill_manual(name = "Treatment", values = weed_colors_LMA_A) +
  coord_cartesian(ylim = c(0, 50), clip = "off") +
  theme_classic(base_size = 15) +
  theme(plot.margin = margin(5, 50, 5, 5)) +
  labs(
    y = bquote("Weed biomass (g m"^-2*")"),
    x = "Time (days)"
  )
)

# Above-ground biomass plot (Stage 3 Active)
# Prepare data with combined species-treatment variable
sim_LMA_field_A_biomass <- sim_LMA_field_A %>%
  filter(species_name == "Legume") %>%
  mutate(species_treatment = paste(species_name, "-", Treatment),
         species_treatment = factor(species_treatment,
                                   levels = paste("Legume", "-", levels(Treatment))))

# Get end values for annotations
end_values_biomass_LMA_A <- sim_LMA_field_A_biomass %>%
  filter(time == max(time)) %>%
  mutate(label = format(round(above_ground_biomass, 1), nsmall = 1))

# Create color mappings (only Legume) using shade palette
species_treatment_levels_LMA_A <- levels(sim_LMA_field_A_biomass$species_treatment)
color_values_LMA_A <- setNames(shade_palettes$legume, species_treatment_levels_LMA_A)

(
plot_biomass_LMA_A <- ggplot(data = sim_LMA_field_A_biomass,
                             aes(x = time, y = above_ground_biomass,
                                 color = species_treatment,
                                 fill = species_treatment)) +
  geom_ribbon(aes(ymin = above_ground_biomass - above_ground_biomass_se, ymax = above_ground_biomass + above_ground_biomass_se), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_text_repel(data = end_values_biomass_LMA_A, aes(x = time, y = above_ground_biomass, label = gsub(" \\(.*\\)", "", Treatment)),
            size = 3, hjust = 0, show.legend = FALSE, direction = "y", nudge_x = 5, xlim = c(NA, Inf),
            segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = color_values_LMA_A, guide = "none") +
  scale_fill_manual(name = "Treatment", values = color_values_LMA_A, guide = "none") +
  coord_cartesian(clip = "off") +
  theme_classic(base_size = 15) +
  theme(legend.key.width = unit(1.5, "cm"), plot.margin = margin(5, 50, 5, 5)) +
  labs(
    y = bquote("Above-ground biomass (g m"^-2*")"),
    x = "Time (days)"
  )
)

# Yield (grain biomass) time series line plot (Stage 3 Active)
sim_LMA_field_A_yield <- sim_LMA_field_A %>%
  filter(species_name == "Legume") %>%
  mutate(species_treatment = paste(species_name, "-", Treatment),
         species_treatment = factor(species_treatment,
                                   levels = paste("Legume", "-", levels(Treatment))))

end_values_yield_LMA_A <- sim_LMA_field_A_yield %>%
  filter(time == max(time)) %>%
  mutate(label = format(round(fruit_biomass, 1), nsmall = 1))

(
plot_yield_LMA_A <- ggplot(data = sim_LMA_field_A_yield,
                           aes(x = time, y = fruit_biomass,
                               color = species_treatment,
                               fill = species_treatment)) +
  geom_ribbon(aes(ymin = fruit_biomass - fruit_biomass_se, ymax = fruit_biomass + fruit_biomass_se), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_text_repel(data = end_values_yield_LMA_A, aes(x = time, y = fruit_biomass, label = gsub(" \\(.*\\)", "", Treatment)),
            size = 3, hjust = 0, show.legend = FALSE, direction = "y", nudge_x = 5, xlim = c(NA, Inf),
            segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = color_values_LMA_A, guide = "none") +
  scale_fill_manual(name = "Treatment", values = color_values_LMA_A, guide = "none") +
  coord_cartesian(ylim = c(0, 450), clip = "off") +
  theme_classic(base_size = 15) +
  theme(legend.key.width = unit(1.5, "cm"), plot.margin = margin(5, 50, 5, 5)) +
  labs(
    y = bquote("Grain biomass (g m"^-2*")"),
    x = "Time (days)"
  )
)

(
  plot_LMA <-
    plot_weeds_LMA + theme(legend.position = "none") +
    plot_weeds_LMA_A + theme(legend.position = "none") +
    plot_biomass_LMA + theme(legend.position = "none") +
    plot_biomass_LMA_A + theme(legend.position = "none") +
    plot_yield_LMA + theme(legend.position = "none") +
    plot_yield_LMA_A + theme(legend.position = "none") +
    plot_layout(ncol = 2, nrow = 3) +
    plot_annotation(
      tag_levels = "a",
      caption = paste0("LSLA = Low SLA (", nc_lma, ");  MLSLA = Med-low SLA (", mlc_lma, ");  ICSLA = Intercrop SLA (", ic_lma, ");  MHSLA = Med-high SLA (", mhc_lma, ");  HSLA = High SLA (", hc_lma, ")")
    ) &
    theme(plot.caption = element_text(size = 10, hjust = 0.5, margin = margin(t = 10)))
)

# End-value weed biomass bar plots
(
plot_weed_bar_LMA <- ggplot(data = end_values_weeds_LMA, aes(x = Treatment, y = above_ground_biomass, fill = weed_treatment)) +
  geom_col(width = 0.7) +
  geom_errorbar(aes(ymin = above_ground_biomass - above_ground_biomass_se, ymax = above_ground_biomass + above_ground_biomass_se), width = 0.2) +
  scale_fill_manual(name = "Treatment", values = setNames(weed_colors_LMA, paste("Weed -", names(weed_colors_LMA)))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  theme_classic(base_size = 15) +
  labs(y = bquote("Final weed biomass (g m"^-2*")"), x = "Treatment") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
)

(
plot_weed_bar_LMA_A <- ggplot(data = end_values_weeds_LMA_A, aes(x = Treatment, y = above_ground_biomass, fill = weed_treatment)) +
  geom_col(width = 0.7) +
  geom_errorbar(aes(ymin = above_ground_biomass - above_ground_biomass_se, ymax = above_ground_biomass + above_ground_biomass_se), width = 0.2) +
  scale_fill_manual(name = "Treatment", values = setNames(weed_colors_LMA_A, paste("Weed -", names(weed_colors_LMA_A)))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  theme_classic(base_size = 15) +
  labs(y = bquote("Final weed biomass (g m"^-2*")"), x = "Treatment") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
)

# End-value above-ground biomass bar plots
(
plot_agb_bar_LMA <- ggplot(data = end_values_biomass_LMA, aes(x = Treatment, y = above_ground_biomass, fill = species_treatment)) +
  geom_col(width = 0.7, position = position_dodge2(width = 0.7, preserve = "single", padding = 0)) +
  geom_errorbar(aes(ymin = above_ground_biomass - above_ground_biomass_se, ymax = above_ground_biomass + above_ground_biomass_se), width = 0.2, position = position_dodge2(width = 0.7, preserve = "single", padding = 0)) +
  scale_fill_manual(name = "Treatment", values = color_values_LMA) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  facet_wrap(~ species_name, scales = "free_x") +
  theme_classic(base_size = 15) +
  labs(y = bquote("Final above-ground biomass (g m"^-2*")"), x = "Treatment") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), strip.text = element_blank())
)

(
plot_agb_bar_LMA_A <- ggplot(data = end_values_biomass_LMA_A, aes(x = Treatment, y = above_ground_biomass, fill = Treatment)) +
  geom_col(width = 0.7) +
  geom_errorbar(aes(ymin = above_ground_biomass - above_ground_biomass_se, ymax = above_ground_biomass + above_ground_biomass_se), width = 0.2) +
  scale_fill_manual(name = "Treatment", values = setNames(shade_palettes$legume, levels(end_values_biomass_LMA_A$Treatment))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  theme_classic(base_size = 15) +
  labs(y = bquote("Final above-ground biomass (g m"^-2*")"), x = "Treatment") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
)

# Combined bar plot figure
(
  plot_LMA_bars_grid <-
    plot_weed_bar_LMA +  theme(axis.title.x = element_blank()) + 
    plot_weed_bar_LMA_A +  theme(axis.title.x = element_blank()) + 
    plot_agb_bar_LMA +  theme(axis.title.x = element_blank()) + 
    plot_agb_bar_LMA_A +  theme(axis.title.x = element_blank()) + 
    plot_layout(ncol = 2, nrow = 2) +
    plot_annotation(
      tag_levels = "a",
      caption = paste0("LSLA = Low SLA (", nc_lma, ");  MLSLA = Med-low SLA (", mlc_lma, ");  ICSLA = Intercrop SLA (", ic_lma, ");  MHSLA = Med-high SLA (", mhc_lma, ");  HSLA = High SLA (", hc_lma, ")"),
      theme = theme(plot.caption = element_text(size = 12, hjust = 0.5, margin = margin(t = 10)))
    )
)
(
  plot_LMA_bars <- cowplot::plot_grid(
    plot_LMA_bars_grid, species_legend_grob,
    ncol = 1, rel_heights = c(1, 0.05)
  )
)

#### Branch Angle (TA) ####
sim_control_field_angle <- simulation_data_control_field %>%
  dplyr::select(
    time,
    species,
    branch_angle,
    above_ground_biomass,
    fruit_biomass,
    run_id
  ) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    branch_angle = mean(branch_angle, na.rm = TRUE),
    branch_angle_se = sd(branch_angle, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

sim_TAH_field <- simulation_data_TAH_field %>%
  dplyr::select(
    time,
    species,
    branch_angle,
    above_ground_biomass,
    fruit_biomass,
    run_id
  ) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    branch_angle = mean(branch_angle, na.rm = TRUE),
    branch_angle_se = sd(branch_angle, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

sim_TAL_field <- simulation_data_TAL_field %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    branch_angle,
    run_id
  ) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    branch_angle = mean(branch_angle, na.rm = TRUE),
    branch_angle_se = sd(branch_angle, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

sim_TAMH_field <- simulation_data_TAMH_field %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    branch_angle,
    run_id
  ) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    branch_angle = mean(branch_angle, na.rm = TRUE),
    branch_angle_se = sd(branch_angle, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

sim_TAML_field <- simulation_data_TAML_field %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    branch_angle,
    run_id
  ) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    branch_angle = mean(branch_angle, na.rm = TRUE),
    branch_angle_se = sd(branch_angle, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

ic_angle <- simulation_data_control %>%
  filter(time == max(time), species == 1) %>%
  pull(mean_branch_angle) %>%
  mean() %>%
  round(2) %>%
  sprintf("%.2f", .)

hc_angle <- simulation_data_TAH %>%
  filter(time == max(time), species == 1) %>%
  pull(mean_branch_angle) %>%
  mean() %>%
  round(2) %>%
  sprintf("%.2f", .)

nc_angle <- simulation_data_TAL %>%
  filter(time == max(time), species == 1) %>%
  pull(mean_branch_angle) %>%
  mean() %>%
  round(2) %>%
  sprintf("%.2f", .)

mhc_angle <- simulation_data_TAMH %>%
  filter(time == max(time), species == 1) %>%
  pull(mean_branch_angle) %>%
  mean() %>%
  round(2) %>%
  sprintf("%.2f", .)

mlc_angle <- simulation_data_TAML %>%
  filter(time == max(time), species == 1) %>%
  pull(mean_branch_angle) %>%
  mean() %>%
  round(2) %>%
  sprintf("%.2f", .)

sim_TA_field <- bind_rows(
  mutate(sim_control_field_angle, Treatment = paste0("ICTA (", ic_angle, "\u00B0)")),
  mutate(sim_TAH_field, Treatment = paste0("LTA (", hc_angle, "\u00B0)")),  # TAH = high competition = NARROW angle
  mutate(sim_TAL_field, Treatment = paste0("HTA (", nc_angle, "\u00B0)")),  # TAL = low competition = WIDE angle
  mutate(sim_TAMH_field, Treatment = paste0("MLTA (", mhc_angle, "\u00B0)")),  # TAMH = medium-high competition
  mutate(sim_TAML_field, Treatment = paste0("MHTA (", mlc_angle, "\u00B0)"))  # TAML = medium-low competition
) %>%
mutate(Treatment = factor(Treatment, levels = c(
  paste0("HTA (", nc_angle, "\u00B0)"),
  paste0("MHTA (", mlc_angle, "\u00B0)"),
  paste0("ICTA (", ic_angle, "\u00B0)"),
  paste0("MLTA (", mhc_angle, "\u00B0)"),
  paste0("LTA (", hc_angle, "\u00B0)")
)))

# Get end values for weed annotations
end_values_weeds_TA <- sim_TA_field %>%
  filter(species_name == "Weed", time == max(time)) %>%
  mutate(label = format(round(above_ground_biomass, 1), nsmall = 1),
         weed_treatment = paste("Weed -", Treatment))

weed_colors_TA <- setNames(shade_palettes$weed, levels(sim_TA_field$Treatment))

(
plot_weeds_TA <- ggplot(data = filter(sim_TA_field, species_name == "Weed"), aes(x = time, y = above_ground_biomass, color = Treatment, fill = Treatment)) +
  geom_line(linewidth = 1.0, show.legend = TRUE) +
  geom_ribbon(aes(ymin = above_ground_biomass - above_ground_biomass_se, ymax = above_ground_biomass + above_ground_biomass_se), alpha = 0.2, color = NA) +
  geom_text_repel(data = end_values_weeds_TA, aes(x = time, y = above_ground_biomass, label = gsub(" \\(.*\\)", "", Treatment)),
            size = 3, hjust = 0, show.legend = FALSE, direction = "y", nudge_x = 5, xlim = c(NA, Inf),
            segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = weed_colors_TA) +
  scale_fill_manual(name = "Treatment", values = weed_colors_TA) +
  theme_classic(base_size = 15) +
  coord_cartesian(ylim = c(0, 50), clip = "off") +
  theme(plot.margin = margin(5, 50, 5, 5)) +
  labs(
    y = bquote("Weed biomass (g m"^-2*")"),
    x = "Time (days)"
  )
)

# Above-ground biomass plot
# Prepare data with combined species-treatment variable
sim_TA_field_biomass <- sim_TA_field %>%
  filter(species_name %in% c("Cereal", "Legume")) %>%
  mutate(species_treatment = paste(species_name, "-", Treatment),
         species_treatment = factor(species_treatment,
                                   levels = c(paste("Cereal", "-", levels(Treatment)),
                                            paste("Legume", "-", levels(Treatment)))))

# Get end values for annotations
end_values_biomass_TA <- sim_TA_field_biomass %>%
  filter(time == max(time)) %>%
  mutate(label = format(round(above_ground_biomass, 1), nsmall = 1))

# Create color mappings using shade palettes
species_treatment_levels_TA <- levels(sim_TA_field_biomass$species_treatment)
color_values_TA <- c(
  setNames(shade_palettes$cereal, paste("Cereal", "-", levels(sim_TA_field$Treatment))),
  setNames(shade_palettes$legume, paste("Legume", "-", levels(sim_TA_field$Treatment)))
)

(
plot_biomass_TA <- ggplot(data = sim_TA_field_biomass,
                          aes(x = time, y = above_ground_biomass,
                              color = species_treatment,
                              fill = species_treatment)) +
  geom_ribbon(aes(ymin = above_ground_biomass - above_ground_biomass_se, ymax = above_ground_biomass + above_ground_biomass_se), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_text_repel(data = end_values_biomass_TA, aes(x = time, y = above_ground_biomass, label = gsub(" \\(.*\\)", "", Treatment)),
            size = 3, hjust = 0, show.legend = FALSE, direction = "y", nudge_x = 5, xlim = c(NA, Inf),
            segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = color_values_TA) +
  scale_fill_manual(name = "Treatment", values = color_values_TA) +
  coord_cartesian(clip = "off") +
  theme_classic(base_size = 15) +
  theme(legend.key.width = unit(1.5, "cm"), plot.margin = margin(5, 50, 5, 5)) +
  labs(
    y = bquote("Above-ground biomass (g m"^-2*")"),
    x = "Time (days)"
  )
)

# Yield (grain biomass) time series line plot
sim_TA_field_yield <- sim_TA_field %>%
  filter(species_name %in% c("Cereal", "Legume")) %>%
  mutate(species_treatment = paste(species_name, "-", Treatment),
         species_treatment = factor(species_treatment,
                                   levels = c(paste("Cereal", "-", levels(Treatment)),
                                            paste("Legume", "-", levels(Treatment)))))

end_values_yield_TA <- sim_TA_field_yield %>%
  filter(time == max(time)) %>%
  mutate(label = format(round(fruit_biomass, 1), nsmall = 1))

(
plot_yield_TA <- ggplot(data = sim_TA_field_yield,
                        aes(x = time, y = fruit_biomass,
                            color = species_treatment,
                            fill = species_treatment)) +
  geom_ribbon(aes(ymin = fruit_biomass - fruit_biomass_se, ymax = fruit_biomass + fruit_biomass_se), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_text_repel(data = end_values_yield_TA, aes(x = time, y = fruit_biomass, label = gsub(" \\(.*\\)", "", Treatment)),
            size = 3, hjust = 0, show.legend = FALSE, direction = "y", nudge_x = 5, xlim = c(NA, Inf),
            segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = color_values_TA) +
  scale_fill_manual(name = "Treatment", values = color_values_TA) +
  coord_cartesian(ylim = c(0, 450), clip = "off") +
  theme_classic(base_size = 15) +
  theme(legend.key.width = unit(1.5, "cm"), plot.margin = margin(5, 50, 5, 5)) +
  labs(
    y = bquote("Grain biomass (g m"^-2*")"),
    x = "Time (days)"
  )
)

#### TA (Stage 3 Active) ####
sim_control_field_angle_A <- simulation_data_control_field_A %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    run_id
  ) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  )

sim_TAH_field_A <- simulation_data_TAH_field_A %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    run_id
  ) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  )

sim_TAL_field_A <- simulation_data_TAL_field_A %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    run_id
  ) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  )

sim_TAMH_field_A <- simulation_data_TAMH_field_A %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    run_id
  ) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  )

sim_TAML_field_A <- simulation_data_TAML_field_A %>%
  dplyr::select(
    time,
    species,
    above_ground_biomass,
    fruit_biomass,
    run_id
  ) %>%
  mutate(species_name =
    case_when(
      species == 1 ~ "Cereal",
      species == 2 ~ "Legume",
      TRUE ~ "Weed"
    )
  ) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),

    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  )

sim_TA_field_A <- bind_rows(
  mutate(sim_control_field_angle_A, Treatment = paste0("ICTA (", ic_angle, "\u00B0)")),
  mutate(sim_TAH_field_A, Treatment = paste0("LTA (", hc_angle, "\u00B0)")),  # TAH = high competition = NARROW angle
  mutate(sim_TAL_field_A, Treatment = paste0("HTA (", nc_angle, "\u00B0)")),  # TAL = low competition = WIDE angle
  mutate(sim_TAMH_field_A, Treatment = paste0("MLTA (", mhc_angle, "\u00B0)")),  # TAMH = medium-high competition
  mutate(sim_TAML_field_A, Treatment = paste0("MHTA (", mlc_angle, "\u00B0)"))  # TAML = medium-low competition
) %>%
mutate(Treatment = factor(Treatment, levels = c(
  paste0("HTA (", nc_angle, "\u00B0)"),
  paste0("MHTA (", mlc_angle, "\u00B0)"),
  paste0("ICTA (", ic_angle, "\u00B0)"),
  paste0("MLTA (", mhc_angle, "\u00B0)"),
  paste0("LTA (", hc_angle, "\u00B0)")
)))

# Get end values for weed annotations (Stage 3 Active)
end_values_weeds_TA_A <- sim_TA_field_A %>%
  filter(species_name == "Weed", time == max(time)) %>%
  mutate(label = format(round(above_ground_biomass, 1), nsmall = 1),
         weed_treatment = paste("Weed -", Treatment))

weed_colors_TA_A <- setNames(shade_palettes$weed, levels(sim_TA_field_A$Treatment))

(
plot_weeds_TA_A <- ggplot(data = filter(sim_TA_field_A, species_name == "Weed"), aes(x = time, y = above_ground_biomass, color = Treatment, fill = Treatment)) +
  geom_line(linewidth = 1.0, show.legend = TRUE) +
  geom_ribbon(aes(ymin = above_ground_biomass - above_ground_biomass_se, ymax = above_ground_biomass + above_ground_biomass_se), alpha = 0.2, color = NA) +
  geom_text_repel(data = end_values_weeds_TA_A, aes(x = time, y = above_ground_biomass, label = gsub(" \\(.*\\)", "", Treatment)),
            size = 3, hjust = 0, show.legend = FALSE, direction = "y", nudge_x = 5, xlim = c(NA, Inf),
            segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = weed_colors_TA_A) +
  scale_fill_manual(name = "Treatment", values = weed_colors_TA_A) +
  theme_classic(base_size = 15) +
  coord_cartesian(ylim = c(0, 50), clip = "off") +
  theme(plot.margin = margin(5, 50, 5, 5)) +
  labs(
    y = bquote("Weed biomass (g m"^-2*")"),
    x = "Time (days)"
  )
)

# Above-ground biomass plot (Stage 3 Active)
# Prepare data with combined species-treatment variable
sim_TA_field_A_biomass <- sim_TA_field_A %>%
  filter(species_name == "Legume") %>%
  mutate(species_treatment = paste(species_name, "-", Treatment),
         species_treatment = factor(species_treatment,
                                   levels = paste("Legume", "-", levels(Treatment))))

# Get end values for annotations
end_values_biomass_TA_A <- sim_TA_field_A_biomass %>%
  filter(time == max(time)) %>%
  mutate(label = format(round(above_ground_biomass, 1), nsmall = 1))

# Create color mappings (only Legume) using shade palette
species_treatment_levels_TA_A <- levels(sim_TA_field_A_biomass$species_treatment)
color_values_TA_A <- setNames(shade_palettes$legume, species_treatment_levels_TA_A)

(
plot_biomass_TA_A <- ggplot(data = sim_TA_field_A_biomass,
                            aes(x = time, y = above_ground_biomass,
                                color = species_treatment,
                                fill = species_treatment)) +
  geom_ribbon(aes(ymin = above_ground_biomass - above_ground_biomass_se, ymax = above_ground_biomass + above_ground_biomass_se), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_text_repel(data = end_values_biomass_TA_A, aes(x = time, y = above_ground_biomass, label = gsub(" \\(.*\\)", "", Treatment)),
            size = 3, hjust = 0, show.legend = FALSE, direction = "y", nudge_x = 5, xlim = c(NA, Inf),
            segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = color_values_TA_A, guide = "none") +
  scale_fill_manual(name = "Treatment", values = color_values_TA_A, guide = "none") +
  coord_cartesian(clip = "off") +
  theme_classic(base_size = 15) +
  theme(legend.key.width = unit(1.5, "cm"), plot.margin = margin(5, 50, 5, 5)) +
  labs(
    y = bquote("Above-ground biomass (g m"^-2*")"),
    x = "Time (days)"
  )
)

# Yield (grain biomass) time series line plot (Stage 3 Active)
sim_TA_field_A_yield <- sim_TA_field_A %>%
  filter(species_name == "Legume") %>%
  mutate(species_treatment = paste(species_name, "-", Treatment),
         species_treatment = factor(species_treatment,
                                   levels = paste("Legume", "-", levels(Treatment))))

end_values_yield_TA_A <- sim_TA_field_A_yield %>%
  filter(time == max(time)) %>%
  mutate(label = format(round(fruit_biomass, 1), nsmall = 1))

(
plot_yield_TA_A <- ggplot(data = sim_TA_field_A_yield,
                          aes(x = time, y = fruit_biomass,
                              color = species_treatment,
                              fill = species_treatment)) +
  geom_ribbon(aes(ymin = fruit_biomass - fruit_biomass_se, ymax = fruit_biomass + fruit_biomass_se), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_text_repel(data = end_values_yield_TA_A, aes(x = time, y = fruit_biomass, label = gsub(" \\(.*\\)", "", Treatment)),
            size = 3, hjust = 0, show.legend = FALSE, direction = "y", nudge_x = 5, xlim = c(NA, Inf),
            segment.size = 0.3, min.segment.length = 0, point.size = 0, box.padding = 0.2) +
  scale_color_manual(name = "Treatment", values = color_values_TA_A, guide = "none") +
  scale_fill_manual(name = "Treatment", values = color_values_TA_A, guide = "none") +
  coord_cartesian(ylim = c(0, 450), clip = "off") +
  theme_classic(base_size = 15) +
  theme(legend.key.width = unit(1.5, "cm"), plot.margin = margin(5, 50, 5, 5)) +
  labs(
    y = bquote("Grain biomass (g m"^-2*")"),
    x = "Time (days)"
  )
)

(
  plot_TA <-
    plot_weeds_TA + theme(legend.position = "none") +
    plot_weeds_TA_A + theme(legend.position = "none") +
    plot_biomass_TA + theme(legend.position = "none") +
    plot_biomass_TA_A + theme(legend.position = "none") +
    plot_yield_TA + theme(legend.position = "none") +
    plot_yield_TA_A + theme(legend.position = "none") +
    plot_layout(ncol = 2, nrow = 3) +
    plot_annotation(
      tag_levels = "a",
      caption = paste0("HTA = High tiller angle (", nc_angle, "\u00B0);  MHTA = Med-high tiller angle (", mlc_angle, "\u00B0);  ICTA = Intercrop tiller angle (", ic_angle, "\u00B0);  MLTA = Med-low tiller angle (", mhc_angle, "\u00B0);  LTA = Low tiller angle (", hc_angle, "\u00B0)")
    ) &
    theme(plot.caption = element_text(size = 10, hjust = 0.5, margin = margin(t = 10)))
)

# End-value weed biomass bar plots
(
plot_weed_bar_TA <- ggplot(data = end_values_weeds_TA, aes(x = Treatment, y = above_ground_biomass, fill = weed_treatment)) +
  geom_col(width = 0.7) +
  geom_errorbar(aes(ymin = above_ground_biomass - above_ground_biomass_se, ymax = above_ground_biomass + above_ground_biomass_se), width = 0.2) +
  scale_fill_manual(name = "Treatment", values = setNames(weed_colors_TA, paste("Weed -", names(weed_colors_TA)))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  theme_classic(base_size = 15) +
  labs(y = bquote("Final weed biomass (g m"^-2*")"), x = "Treatment") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
)

(
plot_weed_bar_TA_A <- ggplot(data = end_values_weeds_TA_A, aes(x = Treatment, y = above_ground_biomass, fill = weed_treatment)) +
  geom_col(width = 0.7) +
  geom_errorbar(aes(ymin = above_ground_biomass - above_ground_biomass_se, ymax = above_ground_biomass + above_ground_biomass_se), width = 0.2) +
  scale_fill_manual(name = "Treatment", values = setNames(weed_colors_TA_A, paste("Weed -", names(weed_colors_TA_A)))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  theme_classic(base_size = 15) +
  labs(y = bquote("Final weed biomass (g m"^-2*")"), x = "Treatment") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
)

# End-value above-ground biomass bar plots
(
plot_agb_bar_TA <- ggplot(data = end_values_biomass_TA, aes(x = Treatment, y = above_ground_biomass, fill = species_treatment)) +
  geom_col(width = 0.7, position = position_dodge2(width = 0.7, preserve = "single", padding = 0)) +
  geom_errorbar(aes(ymin = above_ground_biomass - above_ground_biomass_se, ymax = above_ground_biomass + above_ground_biomass_se), width = 0.2, position = position_dodge2(width = 0.7, preserve = "single", padding = 0)) +
  scale_fill_manual(name = "Treatment", values = color_values_TA) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  facet_wrap(~ species_name, scales = "free_x") +
  theme_classic(base_size = 15) +
  labs(y = bquote("Final above-ground biomass (g m"^-2*")"), x = "Treatment") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), strip.text = element_blank())
)

(
plot_agb_bar_TA_A <- ggplot(data = end_values_biomass_TA_A, aes(x = Treatment, y = above_ground_biomass, fill = Treatment)) +
  geom_col(width = 0.7) +
  geom_errorbar(aes(ymin = above_ground_biomass - above_ground_biomass_se, ymax = above_ground_biomass + above_ground_biomass_se), width = 0.2) +
  scale_fill_manual(name = "Treatment", values = setNames(shade_palettes$legume, levels(end_values_biomass_TA_A$Treatment))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  theme_classic(base_size = 15) +
  labs(y = bquote("Final above-ground biomass (g m"^-2*")"), x = "Treatment") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
)

# Combined bar plot figure
(
  plot_TA_bars_grid <-
    plot_weed_bar_TA +  theme(axis.title.x = element_blank()) + 
    plot_weed_bar_TA_A +  theme(axis.title.x = element_blank()) + 
    plot_agb_bar_TA +  theme(axis.title.x = element_blank()) + 
    plot_agb_bar_TA_A +  theme(axis.title.x = element_blank()) + 
    plot_layout(ncol = 2, nrow = 2) +
    plot_annotation(
      tag_levels = "a",
      caption = paste0("HTA = High tiller angle (", nc_angle, "\u00B0);  MHTA = Med-high tiller angle (", mlc_angle, "\u00B0);  ICTA = Intercrop tiller angle (", ic_angle, "\u00B0);  MLTA = Med-low tiller angle (", mhc_angle, "\u00B0);  LTA = Low tiller angle (", hc_angle, "\u00B0)"),
      theme = theme(plot.caption = element_text(size = 12, hjust = 0.5, margin = margin(t = 10)))
    )
)
(
  plot_TA_bars <- cowplot::plot_grid(
    plot_TA_bars_grid, species_legend_grob,
    ncol = 1, rel_heights = c(1, 0.05)
  )
)


##############################################################################
#                                                                            #
# SPATIAL vs PLASTICITY DECOMPOSITION ANALYSIS                               #
#                                                                            #
##############################################################################

#### Dynamic assimilation (active + passive plasticity) - stage_2 ####

# Scenario 1: C_control (sole crop layout + sole crop phenotype)
sim_C_C_field <- simulation_data_C_control_field %>%
  dplyr::select(time, species, above_ground_biomass, fruit_biomass, run_id) %>%
  mutate(species_name = case_when(
    species == 1 ~ "Cereal",
    species == 2 ~ "Weed",
    TRUE ~ "Weed"
  )) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),
    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
    fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(Scenario = "C+C")

# Scenario 2: C_control(C) (sole crop layout + intercrop phenotype)
sim_C_IC_field <- simulation_data_C_control_C_field %>%
  dplyr::select(time, species, above_ground_biomass, fruit_biomass, run_id) %>%
  mutate(species_name = case_when(
    species == 1 ~ "Cereal",
    species == 2 ~ "Weed",
    TRUE ~ "Weed"
  )) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),
    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
    fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(Scenario = "C+IC")

# Scenario 3: IC_control(C) (intercrop layout + sole crop phenotype)
sim_IC_C_field <- simulation_data_IC_control_C_field %>%
  dplyr::select(time, species, above_ground_biomass, fruit_biomass, run_id) %>%
  mutate(species_name = case_when(
    species == 1 ~ "Cereal",
    species == 2 ~ "Legume",
    TRUE ~ "Weed"
  )) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),
    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
    fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(Scenario = "IC+C")

# Scenario 4: IC_control (intercrop layout + intercrop phenotype)
sim_IC_IC_field <- simulation_data_control_field %>%
  dplyr::select(time, species, above_ground_biomass, fruit_biomass, run_id) %>%
  mutate(species_name = case_when(
    species == 1 ~ "Cereal",
    species == 2 ~ "Legume",
    TRUE ~ "Weed"
  )) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),
    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
    fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(Scenario = "IC+IC")

# Combine all passive scenarios
sim_all_scenarios <- bind_rows(sim_C_C_field, sim_C_IC_field, sim_IC_C_field, sim_IC_IC_field) %>%
  mutate(Scenario = factor(Scenario, levels = c("C+C", "C+IC", "IC+C", "IC+IC")))

# Define colors and linetypes for the four scenarios
scenario_colors <- c("C+C" = "#8B0000", "C+IC" = "#CD5C5C",
                     "IC+C" = "#F08080", "IC+IC" = "#FFA07A")
scenario_linetypes <- c("C+C" = "solid", "C+IC" = "dashed",
                        "IC+C" = "dotted", "IC+IC" = "dotdash")

# Weed biomass plot (passive)
end_values_weeds_passive <- sim_all_scenarios %>%
  filter(species_name == "Weed", time == max(time)) %>%
  mutate(label = format(round(above_ground_biomass, 1), nsmall = 1))

(
plot_weeds_passive <- ggplot(data = filter(sim_all_scenarios, species_name == "Weed"),
                              aes(x = time, y = above_ground_biomass, color = Scenario, linetype = Scenario)) +
  geom_ribbon(aes(ymin = above_ground_biomass - above_ground_biomass_se,
                  ymax = above_ground_biomass + above_ground_biomass_se, fill = Scenario),
              alpha = 0.15, color = NA) +
  geom_line(linewidth = 1.0) +
  scale_color_manual(name = "Scenario", values = scenario_colors,
                     labels = c("C+C" = "Sole layout + Sole phenotype",
                               "C+IC" = "Sole layout + Intercrop phenotype",
                               "IC+C" = "Intercrop layout + Sole phenotype",
                               "IC+IC" = "Intercrop layout + Intercrop phenotype")) +
  scale_fill_manual(name = "Scenario", values = scenario_colors,
                    labels = c("C+C" = "Sole layout + Sole phenotype",
                              "C+IC" = "Sole layout + Intercrop phenotype",
                              "IC+C" = "Intercrop layout + Sole phenotype",
                              "IC+IC" = "Intercrop layout + Intercrop phenotype")) +
  scale_linetype_manual(name = "Scenario", values = scenario_linetypes,
                        labels = c("C+C" = "Sole layout + Sole phenotype",
                                  "C+IC" = "Sole layout + Intercrop phenotype",
                                  "IC+C" = "Intercrop layout + Sole phenotype",
                                  "IC+IC" = "Intercrop layout + Intercrop phenotype")) +
  theme_classic(base_size = 15) +
  labs(
    y = bquote("Weed biomass (g m"^-2*")"),
    x = "Time (days)"
  ) +
  theme(legend.key.width = unit(1.5, "cm"))
)

# Cereal above-ground biomass plot (passive)
end_values_cereal_passive <- sim_all_scenarios %>%
  filter(species_name == "Cereal", time == max(time)) %>%
  mutate(label = format(round(above_ground_biomass, 1), nsmall = 1))

(
plot_cereal_passive <- ggplot(data = filter(sim_all_scenarios, species_name == "Cereal"),
                               aes(x = time, y = above_ground_biomass, color = Scenario, linetype = Scenario)) +
  geom_ribbon(aes(ymin = above_ground_biomass - above_ground_biomass_se,
                  ymax = above_ground_biomass + above_ground_biomass_se, fill = Scenario),
              alpha = 0.15, color = NA) +
  geom_line(linewidth = 1.0) +
  scale_color_manual(name = "Scenario", values = scenario_colors,
                     labels = c("C+C" = "Sole layout + Sole phenotype",
                               "C+IC" = "Sole layout + Intercrop phenotype",
                               "IC+C" = "Intercrop layout + Sole phenotype",
                               "IC+IC" = "Intercrop layout + Intercrop phenotype")) +
  scale_fill_manual(name = "Scenario", values = scenario_colors,
                    labels = c("C+C" = "Sole layout + Sole phenotype",
                              "C+IC" = "Sole layout + Intercrop phenotype",
                              "IC+C" = "Intercrop layout + Sole phenotype",
                              "IC+IC" = "Intercrop layout + Intercrop phenotype")) +
  scale_linetype_manual(name = "Scenario", values = scenario_linetypes,
                        labels = c("C+C" = "Sole layout + Sole phenotype",
                                  "C+IC" = "Sole layout + Intercrop phenotype",
                                  "IC+C" = "Intercrop layout + Sole phenotype",
                                  "IC+IC" = "Intercrop layout + Intercrop phenotype")) +
  theme_classic(base_size = 15) +
  labs(
    y = bquote("Cereal above-ground biomass (g m"^-2*")"),
    x = "Time (days)"
  ) +
  theme(legend.key.width = unit(1.5, "cm"))
)

# Cereal yield plot (passive)
final_yield_cereal_passive <- sim_all_scenarios %>%
  filter(species_name == "Cereal", time == max(time)) %>%
  mutate(label = format(round(fruit_biomass, 1), nsmall = 1))

(
plot_yield_cereal_passive <- ggplot(data = final_yield_cereal_passive,
                                     aes(x = Scenario, y = fruit_biomass, fill = Scenario)) +
  geom_col(width = 0.7) +
  geom_errorbar(aes(ymin = fruit_biomass - fruit_biomass_se,
                    ymax = fruit_biomass + fruit_biomass_se),
                width = 0.2) +
  scale_fill_manual(name = "Scenario", values = scenario_colors,
                    labels = c("C+C" = "Sole layout + Sole phenotype",
                              "C+IC" = "Sole layout + Intercrop phenotype",
                              "IC+C" = "Intercrop layout + Sole phenotype",
                              "IC+IC" = "Intercrop layout + Intercrop phenotype")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  scale_x_discrete(labels = c("C+C" = "Sole+\nSole", "C+IC" = "Sole+\nIntercrop",
                              "IC+C" = "Intercrop+\nSole", "IC+IC" = "Intercrop+\nIntercrop")) +
  theme_classic(base_size = 15) +
  labs(
    y = bquote("Cereal grain biomass (g m"^-2*")"),
    x = "Scenario"
  ) +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5))
)

#### Stage 3 ####

# Scenario 1: C_control_A (sole crop layout + sole crop phenotype)
sim_C_C_field_A <- simulation_data_C_control_field_A %>%
  dplyr::select(time, species, above_ground_biomass, fruit_biomass, run_id) %>%
  mutate(species_name = case_when(
    species == 1 ~ "Cereal",
    species == 2 ~ "Weed",
    TRUE ~ "Weed"
  )) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),
    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
    fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(Scenario = "C+C")

# Scenario 2: C_control(C)_A (sole crop layout + intercrop phenotype)
sim_C_IC_field_A <- simulation_data_C_control_C_field_A %>%
  dplyr::select(time, species, above_ground_biomass, fruit_biomass, run_id) %>%
  mutate(species_name = case_when(
    species == 1 ~ "Cereal",
    species == 2 ~ "Weed",
    TRUE ~ "Weed"
  )) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),
    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
    fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(Scenario = "C+IC")

# Scenario 3: IC_control(C)_A (intercrop layout + sole crop phenotype)
sim_IC_C_field_A <- simulation_data_IC_control_C_field_A %>%
  dplyr::select(time, species, above_ground_biomass, fruit_biomass, run_id) %>%
  mutate(species_name = case_when(
    species == 1 ~ "Cereal",
    species == 2 ~ "Legume",
    TRUE ~ "Weed"
  )) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),
    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
    fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(Scenario = "IC+C")

# Scenario 4: IC_control_A (intercrop layout + intercrop phenotype)
sim_IC_IC_field_A <- simulation_data_control_field_A %>%
  dplyr::select(time, species, above_ground_biomass, fruit_biomass, run_id) %>%
  mutate(species_name = case_when(
    species == 1 ~ "Cereal",
    species == 2 ~ "Legume",
    TRUE ~ "Weed"
  )) %>%
  group_by(time, species, species_name) %>%
  summarise(
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    above_ground_biomass = mean(above_ground_biomass, na.rm = TRUE),
    fruit_biomass_se = sd(fruit_biomass, na.rm = TRUE) / sqrt(n()),
    fruit_biomass = mean(fruit_biomass, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(Scenario = "IC+IC")

# Combine all active scenarios
sim_all_scenarios_A <- bind_rows(sim_C_C_field_A, sim_C_IC_field_A, sim_IC_C_field_A, sim_IC_IC_field_A) %>%
  mutate(Scenario = factor(Scenario, levels = c("C+C", "C+IC", "IC+C", "IC+IC")))

# --- Table S.6: symmetric two-way decomposition of spatial vs plasticity effects ---
# Computed under fixed assimilation only (stage 3 / "_A" scenarios), per
# Methods: a = sole layout + sole phenotype (C+C), b = sole layout +
# intercrop phenotype (C+IC), c = intercrop layout + sole phenotype (IC+C),
# d = intercrop layout + intercrop phenotype (IC+IC).
# Total (d - a) = spatial + plasticity by construction.
# spatial = 0.5*[(c-a)+(d-b)]; plasticity = 0.5*[(b-a)+(d-c)];
# interaction = (a+d)-(b+c). SE via error propagation across the three
# replicate simulations per scenario (independent scenarios, so variances add).
decompose_spatial_plasticity <- function(data, response_col, response_se_col, response_name) {
  final_values <- data %>% filter(time == max(time))
  get_val <- function(scenario, col) final_values[[col]][final_values$Scenario == scenario]

  a <- get_val("C+C", response_col)
  b <- get_val("C+IC", response_col)
  c_ <- get_val("IC+C", response_col)
  d <- get_val("IC+IC", response_col)

  se_a <- get_val("C+C", response_se_col)
  se_b <- get_val("C+IC", response_se_col)
  se_c <- get_val("IC+C", response_se_col)
  se_d <- get_val("IC+IC", response_se_col)

  se_pool <- sqrt(se_a^2 + se_b^2 + se_c^2 + se_d^2)

  data.frame(
    Response = response_name,
    Total = d - a,
    Total_SE = sqrt(se_a^2 + se_d^2),
    Spatial = 0.5 * ((c_ - a) + (d - b)),
    Spatial_SE = 0.5 * se_pool,
    Plasticity = 0.5 * ((b - a) + (d - c_)),
    Plasticity_SE = 0.5 * se_pool,
    Interaction = (a + d) - (b + c_),
    Interaction_SE = se_pool
  )
}

table_S6 <- bind_rows(
  decompose_spatial_plasticity(
    filter(sim_all_scenarios_A, species_name == "Cereal"),
    "above_ground_biomass", "above_ground_biomass_se",
    "Cereal above-ground biomass (g m-2)"
  ),
  decompose_spatial_plasticity(
    filter(sim_all_scenarios_A, species_name == "Weed"),
    "above_ground_biomass", "above_ground_biomass_se",
    "Weed biomass (g m-2)"
  )
)

table_S6

# Weed biomass plot (active)
end_values_weeds_active <- sim_all_scenarios_A %>%
  filter(species_name == "Weed", time == max(time)) %>%
  mutate(label = format(round(above_ground_biomass, 1), nsmall = 1))

(
plot_weeds_active <- ggplot(data = filter(sim_all_scenarios_A, species_name == "Weed"),
                             aes(x = time, y = above_ground_biomass, linetype = Scenario)) +
  geom_ribbon(aes(ymin = above_ground_biomass - above_ground_biomass_se,
                  ymax = above_ground_biomass + above_ground_biomass_se),
              alpha = 0.15, color = NA) +
  geom_line(linewidth = 1.0) +
  scale_linetype_manual(name = "Scenario", values = scenario_linetypes,
                        labels = c("C+C" = "Sole layout + Sole phenotype",
                                  "C+IC" = "Sole layout + Intercrop phenotype",
                                  "IC+C" = "Intercrop layout + Sole phenotype",
                                  "IC+IC" = "Intercrop layout + Intercrop phenotype")) +
  theme_classic(base_size = 15) +
  labs(
    y = bquote("Weed biomass (g m"^-2*")"),
    x = "Time (days)"
  ) +
  theme(legend.key.width = unit(1.5, "cm"))
)

# Cereal above-ground biomass plot (active)
end_values_cereal_active <- sim_all_scenarios_A %>%
  filter(species_name == "Cereal", time == max(time)) %>%
  mutate(label = format(round(above_ground_biomass, 1), nsmall = 1))

(
plot_cereal_active <- ggplot(data = filter(sim_all_scenarios_A, species_name == "Cereal"),
                              aes(x = time, y = above_ground_biomass, linetype = Scenario)) +
  geom_ribbon(aes(ymin = above_ground_biomass - above_ground_biomass_se,
                  ymax = above_ground_biomass + above_ground_biomass_se),
              alpha = 0.15, color = NA) +
  geom_line(linewidth = 1.0) +
  scale_linetype_manual(name = "Scenario", values = scenario_linetypes,
                        labels = c("C+C" = "Sole layout + Sole phenotype",
                                  "C+IC" = "Sole layout + Intercrop phenotype",
                                  "IC+C" = "Intercrop layout + Sole phenotype",
                                  "IC+IC" = "Intercrop layout + Intercrop phenotype")) +
  theme_classic(base_size = 15) +
  labs(
    y = bquote("Cereal above-ground biomass (g m"^-2*")"),
    x = "Time (days)"
  ) +
  theme(legend.key.width = unit(1.5, "cm"))
)

# Cereal yield plot (active)
final_yield_cereal_active <- sim_all_scenarios_A %>%
  filter(species_name == "Cereal", time == max(time)) %>%
  mutate(label = format(round(fruit_biomass, 1), nsmall = 1))

(
plot_yield_cereal_active <- ggplot(data = final_yield_cereal_active,
                                    aes(x = Scenario, y = fruit_biomass)) +
  geom_col(width = 0.7) +
  geom_errorbar(aes(ymin = fruit_biomass - fruit_biomass_se,
                    ymax = fruit_biomass + fruit_biomass_se),
                width = 0.2) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  scale_x_discrete(labels = c("C+C" = "Sole+\nSole", "C+IC" = "Sole+\nIntercrop",
                              "IC+C" = "Intercrop+\nSole", "IC+IC" = "Intercrop+\nIntercrop")) +
  theme_classic(base_size = 15) +
  labs(
    y = bquote("Cereal grain biomass (g m"^-2*")"),
    x = "Scenario"
  ) +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5))
)

# Combine all plots into final figure (3 rows x 2 columns)
# Row 1: Weed biomass (passive vs active)
# Row 2: Cereal biomass (passive vs active)
# Row 3: Cereal yield (passive vs active)
(
  plot_spatial_plasticity <-
    plot_weeds_active + 
    plot_cereal_active + theme(legend.position = "none") +
    plot_yield_cereal_active + 
    plot_layout(ncol = 1, nrow = 3, guides = "collect") +
    plot_annotation(tag_levels = "a")
)


#########################################
#                                       #
# LAI AND ABSORBED PAR FOR SPATIAL      #
# PLASTICITY SCENARIOS                  #
#                                       #
#########################################

# Process LAI data for spatial plasticity scenarios (similar to SimFieldTraitAnalyses.R)
sim_spatial_LAI <- bind_rows(
  simulation_data_C_control_field_A %>% mutate(Scenario = "C+C", species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Weed", "Weed"))),
  simulation_data_C_control_C_field_A %>% mutate(Scenario = "C+IC", species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Weed", "Weed"))),
  simulation_data_IC_control_C_field_A %>% mutate(Scenario = "IC+C", species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_control_field_A %>% mutate(Scenario = "IC+IC", species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed")))
) %>%
  mutate(Scenario = factor(Scenario, levels = c("C+C", "C+IC", "IC+C", "IC+IC"))) %>%
  dplyr::select(time, species_name, Scenario, LAI, run_id) %>%
  group_by(time, species_name, Scenario) %>%
  summarise(
    LAI_se = sd(LAI, na.rm = TRUE) / sqrt(n()),
    LAI = mean(LAI, na.rm = TRUE),
    .groups = "drop"
  )

# Apply outlier removal to LAI data
sim_spatial_LAI <- remove_time_series_outliers(sim_spatial_LAI, "LAI", group_cols = c("species_name", "Scenario"))
sim_spatial_LAI <- remove_time_series_outliers(sim_spatial_LAI, "LAI_se", group_cols = c("species_name", "Scenario"))

# Create LAI plot for spatial plasticity
# Prepare data with combined species-scenario variable
sim_spatial_LAI_plot <- sim_spatial_LAI %>%
  filter(species_name != "Legume") %>%  # Remove Legume lines
  mutate(
    scenario_label = case_when(
      Scenario == "C+C" ~ "Sole+Sole",
      Scenario == "C+IC" ~ "Sole+Intercrop",
      Scenario == "IC+C" ~ "Intercrop+Sole",
      Scenario == "IC+IC" ~ "Intercrop+Intercrop",
      TRUE ~ as.character(Scenario)
    ),
    species_scenario = paste(species_name, "-", scenario_label),
    species_scenario = factor(species_scenario, levels = c(
      "Cereal - Sole+Sole",
      "Cereal - Intercrop+Intercrop",
      "Cereal - Sole+Intercrop",
      "Cereal - Intercrop+Sole",
      "Weed - Sole+Sole",
      "Weed - Intercrop+Intercrop",
      "Weed - Sole+Intercrop",
      "Weed - Intercrop+Sole"
    ))
  )

# Get unique combinations and create color/linetype mappings
unique_combos <- unique(sim_spatial_LAI_plot$species_scenario)
species_list <- unique(sim_spatial_LAI_plot$species_name)
scenario_list <- c("Sole+Sole", "Sole+Intercrop", "Intercrop+Sole", "Intercrop+Intercrop")
linetype_values_spatial <- c("solid", "dashed", "dotted", "dotdash")

# Create named vectors for colors and linetypes
color_mapping <- setNames(
  rep(model_colors[species_list], times = length(scenario_list)),
  as.vector(outer(species_list, scenario_list, paste, sep = " - "))
)
linetype_mapping <- setNames(
  rep(linetype_values_spatial, each = length(species_list)),
  as.vector(outer(species_list, scenario_list, paste, sep = " - "))
)

# Filter to only existing combinations
color_values_spatial <- color_mapping[levels(sim_spatial_LAI_plot$species_scenario)]
linetype_values_spatial_final <- linetype_mapping[levels(sim_spatial_LAI_plot$species_scenario)]

plot_spatial_LAI <- ggplot(data = sim_spatial_LAI_plot,
                           aes(x = time, y = LAI,
                               color = species_scenario,
                               fill = species_scenario,
                               linetype = species_scenario)) +
  geom_ribbon(aes(ymin = LAI - LAI_se, ymax = LAI + LAI_se),
              alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.0) +
  scale_color_manual(name = "Scenario: Species - System+Phenotype", values = color_values_spatial) +
  scale_fill_manual(name = "Scenario: Species - System+Phenotype", values = color_values_spatial) +
  scale_linetype_manual(name = "Scenario: Species - System+Phenotype", values = linetype_values_spatial_final) +
  labs(
    y = "LAI",
    x = "Time (days)"
  ) +
  theme_classic(base_size = 20) +
  theme(legend.key.width = unit(1.5, "cm"))

# Process absorbed_PAR data for spatial plasticity scenarios
sim_spatial_PAR <- bind_rows(
  simulation_data_C_control_field_A %>% mutate(Scenario = "C+C", species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Weed", "Weed"))),
  simulation_data_C_control_C_field_A %>% mutate(Scenario = "C+IC", species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Weed", "Weed"))),
  simulation_data_IC_control_C_field_A %>% mutate(Scenario = "IC+C", species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed"))),
  simulation_data_control_field_A %>% mutate(Scenario = "IC+IC", species_name = ifelse(species == 1, "Cereal", ifelse(species == 2, "Legume", "Weed")))
) %>%
  mutate(Scenario = factor(Scenario, levels = c("C+C", "C+IC", "IC+C", "IC+IC"))) %>%
  dplyr::select(time, species_name, Scenario, absorbed_PAR, run_id) %>%
  group_by(time, species_name, Scenario) %>%
  summarise(
    absorbed_PAR_se = sd(absorbed_PAR, na.rm = TRUE) / sqrt(n()),
    absorbed_PAR = mean(absorbed_PAR, na.rm = TRUE),
    .groups = "drop"
  )

# Apply outlier removal to absorbed_PAR data
sim_spatial_PAR <- remove_time_series_outliers(sim_spatial_PAR, "absorbed_PAR", group_cols = c("species_name", "Scenario"))
sim_spatial_PAR <- remove_time_series_outliers(sim_spatial_PAR, "absorbed_PAR_se", group_cols = c("species_name", "Scenario"))

# Create absorbed_PAR plot for spatial plasticity
# Prepare data with combined species-scenario variable
sim_spatial_PAR_plot <- sim_spatial_PAR %>%
  filter(species_name != "Legume") %>%  # Remove Legume lines
  mutate(
    scenario_label = case_when(
      Scenario == "C+C" ~ "Sole+Sole",
      Scenario == "C+IC" ~ "Sole+Intercrop",
      Scenario == "IC+C" ~ "Intercrop+Sole",
      Scenario == "IC+IC" ~ "Intercrop+Intercrop",
      TRUE ~ as.character(Scenario)
    ),
    species_scenario = paste(species_name, "-", scenario_label),
    species_scenario = factor(species_scenario, levels = c(
      "Cereal - Sole+Sole",
      "Cereal - Intercrop+Intercrop",
      "Cereal - Sole+Intercrop",
      "Cereal - Intercrop+Sole",
      "Weed - Sole+Sole",
      "Weed - Intercrop+Intercrop",
      "Weed - Sole+Intercrop",
      "Weed - Intercrop+Sole"
    ))
  )

# Use the same color and linetype mappings as LAI plot (already defined above)
color_values_spatial_PAR <- color_mapping[levels(sim_spatial_PAR_plot$species_scenario)]
linetype_values_spatial_PAR <- linetype_mapping[levels(sim_spatial_PAR_plot$species_scenario)]

plot_spatial_PAR <- ggplot(data = sim_spatial_PAR_plot,
                           aes(x = time, y = absorbed_PAR,
                               color = species_scenario,
                               fill = species_scenario,
                               linetype = species_scenario)) +
  geom_ribbon(aes(ymin = absorbed_PAR - absorbed_PAR_se, ymax = absorbed_PAR + absorbed_PAR_se),
              alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.0) +
  scale_color_manual(name = "Scenario: Species - System+Phenotype", values = color_values_spatial_PAR) +
  scale_fill_manual(name = "Scenario: Species - System+Phenotype", values = color_values_spatial_PAR) +
  scale_linetype_manual(name = "Scenario: Species - System+Phenotype", values = linetype_values_spatial_PAR) +
  labs(
    y = bquote("Absorbed PAR (μmol m"^-2*")"),
    x = "Time (days)"
  ) +
  theme_classic(base_size = 20) +
  theme(legend.key.width = unit(1.5, "cm"))


# Output figures
dir.create("figures", showWarnings = FALSE)
dir.create("figures/model_traits", showWarnings = FALSE)

write_csv(table_S6, "figures/model_traits/table_S6_spatial_plasticity_decomposition.csv")

# Final values of the four scenarios (fixed assimilation; section 3.4, Table S.6)
write_csv(sim_all_scenarios_A %>% filter(time == max(time)) %>%
            dplyr::select(Scenario, species_name, above_ground_biomass, above_ground_biomass_se, fruit_biomass),
          "figures/model_traits/stage4_final_values.csv")

# Fig. 7 (a: weeds, b: cereal biomass)
plot_figure_7 <- plot_weeds_active + plot_cereal_active + theme(legend.position = "none") +
  plot_layout(ncol = 1, nrow = 2, guides = "collect") +
  plot_annotation(tag_levels = "a")
png("figures/model_traits/figure_7.png", units = "px", width = 4000, height = 5000, res = 300)
print(plot_figure_7)
dev.off()

png("figures/model_traits/plot_quant_tillers3.png", units = "px", width = 3500, height = 3500, res = 300)
plot_T
dev.off()

png("figures/model_traits/plot_quant_tillers3_bars.png", units = "px", width = 4500, height = 3500, res = 300)
plot_T_bars
dev.off()

png("figures/model_traits/plot_quant_height3.png", units = "px", width = 3500, height = 3500, res = 300)
plot_SIL
dev.off()

png("figures/model_traits/plot_quant_height3_bars.png", units = "px", width = 4500, height = 3500, res = 300)
plot_SIL_bars
dev.off()

png("figures/model_traits/plot_quant_leaf3.png", units = "px", width = 3500, height = 3500, res = 300)
plot_LMA
dev.off()

png("figures/model_traits/plot_quant_leaf3_bars.png", units = "px", width = 4500, height = 3500, res = 300)
plot_LMA_bars
dev.off()

png("figures/model_traits/plot_quant_angle3.png", units = "px", width = 3500, height = 3500, res = 300)
plot_TA
dev.off()

png("figures/model_traits/plot_quant_angle3_bars.png", units = "px", width = 4500, height = 3500, res = 300)
plot_TA_bars
dev.off()

png("figures/model_traits/plot_spatial_plasticity_decomposition.png",
    units = "px", width = 3000, height = 5000, res = 300)
plot_spatial_plasticity
dev.off()

png("figures/model_traits/plot_spatial_LAI2.png", units = "px", width = 4500, height = 3500, res = 300)
plot_spatial_LAI
dev.off()

png("figures/model_traits/plot_spatial_PAR2.png", units = "px", width = 4500, height = 3500, res = 300)
plot_spatial_PAR
dev.off()


##############################################################################
#                                                                            #
# SUMMARY TABLE OF FINAL VALUES FOR ALL TRAITS                               #
#                                                                            #
##############################################################################

# Helper function to extract values from data frames by treatment pattern
extract_trait_values <- function(weed_df, biomass_df, yield_df, trait_name, assimilation,
                                  ic_pattern, hc_pattern, nc_pattern, fixed_assimilation = FALSE) {

  # Extract weed biomass by treatment
  weed_ic <- weed_df %>% filter(grepl(ic_pattern, Treatment)) %>% pull(above_ground_biomass) %>% round(1)
  weed_hc <- weed_df %>% filter(grepl(hc_pattern, Treatment)) %>% pull(above_ground_biomass) %>% round(1)
  weed_nc <- weed_df %>% filter(grepl(nc_pattern, Treatment)) %>% pull(above_ground_biomass) %>% round(1)

  if (fixed_assimilation) {
    # For Fixed assimilation, set cereal values to NA
    cereal_biomass_ic <- NA
    cereal_biomass_hc <- NA
    cereal_biomass_nc <- NA
    cereal_yield_ic <- NA
    cereal_yield_hc <- NA
    cereal_yield_nc <- NA

    # Extract legume biomass
    legume_biomass_ic <- biomass_df %>% filter(grepl(ic_pattern, Treatment), species_name == "Legume") %>% pull(above_ground_biomass) %>% round(1)
    legume_biomass_hc <- biomass_df %>% filter(grepl(hc_pattern, Treatment), species_name == "Legume") %>% pull(above_ground_biomass) %>% round(1)
    legume_biomass_nc <- biomass_df %>% filter(grepl(nc_pattern, Treatment), species_name == "Legume") %>% pull(above_ground_biomass) %>% round(1)

    # Extract legume yield
    legume_yield_ic <- yield_df %>% filter(grepl(ic_pattern, Treatment), species_name == "Legume") %>% pull(fruit_biomass) %>% round(1)
    legume_yield_hc <- yield_df %>% filter(grepl(hc_pattern, Treatment), species_name == "Legume") %>% pull(fruit_biomass) %>% round(1)
    legume_yield_nc <- yield_df %>% filter(grepl(nc_pattern, Treatment), species_name == "Legume") %>% pull(fruit_biomass) %>% round(1)
  } else {
    # For Dynamic assimilation, extract cereal values and legume values
    cereal_biomass_ic <- biomass_df %>% filter(grepl(ic_pattern, Treatment), species_name == "Cereal") %>% pull(above_ground_biomass) %>% round(1)
    cereal_biomass_hc <- biomass_df %>% filter(grepl(hc_pattern, Treatment), species_name == "Cereal") %>% pull(above_ground_biomass) %>% round(1)
    cereal_biomass_nc <- biomass_df %>% filter(grepl(nc_pattern, Treatment), species_name == "Cereal") %>% pull(above_ground_biomass) %>% round(1)

    cereal_yield_ic <- yield_df %>% filter(grepl(ic_pattern, Treatment), species_name == "Cereal") %>% pull(fruit_biomass) %>% round(1)
    cereal_yield_hc <- yield_df %>% filter(grepl(hc_pattern, Treatment), species_name == "Cereal") %>% pull(fruit_biomass) %>% round(1)
    cereal_yield_nc <- yield_df %>% filter(grepl(nc_pattern, Treatment), species_name == "Cereal") %>% pull(fruit_biomass) %>% round(1)

    legume_biomass_ic <- biomass_df %>% filter(grepl(ic_pattern, Treatment), species_name == "Legume") %>% pull(above_ground_biomass) %>% round(1)
    legume_biomass_hc <- biomass_df %>% filter(grepl(hc_pattern, Treatment), species_name == "Legume") %>% pull(above_ground_biomass) %>% round(1)
    legume_biomass_nc <- biomass_df %>% filter(grepl(nc_pattern, Treatment), species_name == "Legume") %>% pull(above_ground_biomass) %>% round(1)

    legume_yield_ic <- yield_df %>% filter(grepl(ic_pattern, Treatment), species_name == "Legume") %>% pull(fruit_biomass) %>% round(1)
    legume_yield_hc <- yield_df %>% filter(grepl(hc_pattern, Treatment), species_name == "Legume") %>% pull(fruit_biomass) %>% round(1)
    legume_yield_nc <- yield_df %>% filter(grepl(nc_pattern, Treatment), species_name == "Legume") %>% pull(fruit_biomass) %>% round(1)
  }

  # Handle empty results
  if (length(weed_ic) == 0) weed_ic <- NA
  if (length(weed_hc) == 0) weed_hc <- NA
  if (length(weed_nc) == 0) weed_nc <- NA
  if (length(cereal_biomass_ic) == 0) cereal_biomass_ic <- NA
  if (length(cereal_biomass_hc) == 0) cereal_biomass_hc <- NA
  if (length(cereal_biomass_nc) == 0) cereal_biomass_nc <- NA
  if (length(cereal_yield_ic) == 0) cereal_yield_ic <- NA
  if (length(cereal_yield_hc) == 0) cereal_yield_hc <- NA
  if (length(cereal_yield_nc) == 0) cereal_yield_nc <- NA
  if (length(legume_biomass_ic) == 0) legume_biomass_ic <- NA
  if (length(legume_biomass_hc) == 0) legume_biomass_hc <- NA
  if (length(legume_biomass_nc) == 0) legume_biomass_nc <- NA
  if (length(legume_yield_ic) == 0) legume_yield_ic <- NA
  if (length(legume_yield_hc) == 0) legume_yield_hc <- NA
  if (length(legume_yield_nc) == 0) legume_yield_nc <- NA

  # Create data frame rows (order: NC, IC, HC)
  data.frame(
    Trait = rep(trait_name, 3),
    Phenotype = c("NC", "IC", "HC"),
    Assimilation = rep(assimilation, 3),
    Weed_biomass = c(weed_nc, weed_ic, weed_hc),
    Cereal_biomass = c(cereal_biomass_nc, cereal_biomass_ic, cereal_biomass_hc),
    Cereal_yield = c(cereal_yield_nc, cereal_yield_ic, cereal_yield_hc),
    Legume_biomass = c(legume_biomass_nc, legume_biomass_ic, legume_biomass_hc),
    Legume_yield = c(legume_yield_nc, legume_yield_ic, legume_yield_hc)
  )
}

# Create summary table for Tiller number
# Dynamic assimilation (stage_2, no _A suffix)
tiller_dynamic <- extract_trait_values(
  weed_df = end_values_weeds_T,
  biomass_df = end_values_biomass_T,
  yield_df = final_yield_T,
  trait_name = "Tiller number",
  assimilation = "Dynamic",
  ic_pattern = "^ICT ",
  hc_pattern = "^LT ",
  nc_pattern = "^HT ",
  fixed_assimilation = FALSE
)

# Fixed assimilation (stage_3, _A suffix)
tiller_fixed <- extract_trait_values(
  weed_df = end_values_weeds_T_A,
  biomass_df = sim_T_field_A %>% filter(time == max(time)),
  yield_df = sim_T_field_A %>% filter(time == max(time)),
  trait_name = "Tiller number",
  assimilation = "Fixed",
  ic_pattern = "^ICT ",
  hc_pattern = "^LT ",
  nc_pattern = "^HT ",
  fixed_assimilation = TRUE
)

# Create summary table for Tiller angle
# Dynamic assimilation (no _A suffix)
angle_dynamic <- extract_trait_values(
  weed_df = end_values_weeds_TA,
  biomass_df = end_values_biomass_TA,
  yield_df = final_yield_TA,
  trait_name = "Tiller angle",
  assimilation = "Dynamic",
  ic_pattern = "^ICTA ",
  hc_pattern = "^LTA ",
  nc_pattern = "^HTA ",
  fixed_assimilation = FALSE
)

# Fixed assimilation (_A suffix)
angle_fixed <- extract_trait_values(
  weed_df = end_values_weeds_TA_A,
  biomass_df = sim_TA_field_A %>% filter(time == max(time)),
  yield_df = sim_TA_field_A %>% filter(time == max(time)),
  trait_name = "Tiller angle",
  assimilation = "Fixed",
  ic_pattern = "^ICTA ",
  hc_pattern = "^LTA ",
  nc_pattern = "^HTA ",
  fixed_assimilation = TRUE
)

# Create summary table for Specific leaf area
# Dynamic assimilation (no _A suffix)
sla_dynamic <- extract_trait_values(
  weed_df = end_values_weeds_LMA,
  biomass_df = end_values_biomass_LMA,
  yield_df = final_yield_LMA,
  trait_name = "Specific leaf area",
  assimilation = "Dynamic",
  ic_pattern = "^ICSLA ",
  hc_pattern = "^HSLA ",
  nc_pattern = "^LSLA ",
  fixed_assimilation = FALSE
)

# Fixed assimilation (_A suffix)
sla_fixed <- extract_trait_values(
  weed_df = end_values_weeds_LMA_A,
  biomass_df = sim_LMA_field_A %>% filter(time == max(time)),
  yield_df = sim_LMA_field_A %>% filter(time == max(time)),
  trait_name = "Specific leaf area",
  assimilation = "Fixed",
  ic_pattern = "^ICSLA ",
  hc_pattern = "^HSLA ",
  nc_pattern = "^LSLA ",
  fixed_assimilation = TRUE
)

# Create summary table for Specific internode length
# Dynamic assimilation (no _A suffix)
sil_dynamic <- extract_trait_values(
  weed_df = end_values_weeds_SIL,
  biomass_df = end_values_biomass_SIL,
  yield_df = final_yield_SIL,
  trait_name = "Specific internode length",
  assimilation = "Dynamic",
  ic_pattern = "^ICSIL ",
  hc_pattern = "^HSIL ",
  nc_pattern = "^LSIL ",
  fixed_assimilation = FALSE
)

# Fixed assimilation (_A suffix)
sil_fixed <- extract_trait_values(
  weed_df = end_values_weeds_SIL_A,
  biomass_df = sim_SIL_field_A %>% filter(time == max(time)),
  yield_df = sim_SIL_field_A %>% filter(time == max(time)),
  trait_name = "Specific internode length",
  assimilation = "Fixed",
  ic_pattern = "^ICSIL ",
  hc_pattern = "^HSIL ",
  nc_pattern = "^LSIL ",
  fixed_assimilation = TRUE
)

# Helper function to interleave Dynamic and Fixed rows for a trait
interleave_assimilation <- function(dynamic_df, fixed_df) {
  # Interleave rows: for each phenotype, Dynamic first then Fixed
  n_rows <- nrow(dynamic_df)
  result <- data.frame()
  for (i in 1:n_rows) {
    result <- bind_rows(result, dynamic_df[i, ], fixed_df[i, ])
  }
  return(result)
}

# Combine all tables with interleaved Dynamic/Fixed order
final_values_table <- bind_rows(
  interleave_assimilation(tiller_dynamic, tiller_fixed),
  interleave_assimilation(angle_dynamic, angle_fixed),
  interleave_assimilation(sla_dynamic, sla_fixed),
  interleave_assimilation(sil_dynamic, sil_fixed)
)

# Write to CSV
write.csv(final_values_table, "final_trait_values.csv", row.names = FALSE, quote = FALSE)

# Print summary
print("Final values table written to: final_trait_values.csv")
print(final_values_table)
