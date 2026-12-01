# =============================================================================
# TraitAnalyses.R
#
# Analyses of simulated cereal trait plasticity across cropping systems.
# Loads FSPM simulation output for sole crops, intercrops, and weedy scenarios,
# then generates validation plots (biomass, yield, LAI, weed biomass) and
# trait response plots (tiller number, tiller angle, SLA, SIL) for cereal
# under different competition environments.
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
                   "1" = colour_vector[1],
                   "2" = colour_vector[2],
                   "weed" = colour_vector[4],
                   "Weed" = colour_vector[4])


# === Temperature Data ===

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


# === Load Simulation Data ===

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

# --- Load data_plants files ---
simulation_data_sole_cereal <- load_multi_files("data_sim_stage_1/C", "data_plants")
simulation_data_sole_legume <- load_multi_files("data_sim_stage_1/L", "data_plants")
simulation_data_intercrop <- load_multi_files("data_sim_stage_1/CL", "data_plants")
simulation_data_CSolo <- load_multi_files("data_sim_stage_1/C_solo", "data_plants")
simulation_data_weedy_cereal_double <- load_multi_files("data_sim_stage_1/C_W_double", "data_plants")
simulation_data_weedy_cereal <- load_multi_files("data_sim_stage_1/C_W", "data_plants")
simulation_data_weedy_legume <- load_multi_files("data_sim_stage_1/L_W", "data_plants")
simulation_data_weedy_intercrop <- load_multi_files("data_sim_stage_1/CL_W", "data_plants")
simulation_data_intercrop_half <- load_multi_files("data_sim_stage_1/CL_half", "data_plants")

# --- Load data_field files ---
simulation_data_sole_cereal_field <- load_multi_files("data_sim_stage_1/C", "data_field")
simulation_data_sole_legume_field <- load_multi_files("data_sim_stage_1/L", "data_field")
simulation_data_intercrop_field <- load_multi_files("data_sim_stage_1/CL", "data_field")
simulation_data_CSolo_field <- load_multi_files("data_sim_stage_1/C_solo", "data_field")
simulation_data_weedy_cereal_field <- load_multi_files("data_sim_stage_1/C_W", "data_field")
simulation_data_weedy_legume_field <- load_multi_files("data_sim_stage_1/L_W", "data_field")
simulation_data_weedy_intercrop_field <- load_multi_files("data_sim_stage_1/CL_W", "data_field")
simulation_data_weedy_cereal_double_field <- load_multi_files("data_sim_stage_1/C_W_double", "data_field")
simulation_data_intercrop_half_field <- load_multi_files("data_sim_stage_1/CL_half", "data_field")


# =============================================================================
# Model Validation
# =============================================================================

# ----------------------------------------------------------------------------
# 1. Above-ground Biomass Validation
# ----------------------------------------------------------------------------

# Prepare sole crop biomass data with standard errors
simulation_biomass_sole <- bind_rows(
  simulation_data_sole_cereal_field %>% mutate(species_name = "cereal"),
  simulation_data_sole_legume_field %>% mutate(species_name = "legume")
) %>%
  dplyr::select(time, time_tc, species_name, above_ground_biomass, run_id) %>%
  group_by(time, time_tc, species_name) %>%
  summarise(
    mean_biomass = mean(above_ground_biomass, na.rm = TRUE),
    se_biomass = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

# Prepare intercrop biomass data with standard errors
simulation_biomass_int <- simulation_data_intercrop_field %>%
  mutate(species_name = ifelse(species == 1, "cereal", "legume")) %>%
  dplyr::select(time, time_tc, species_name, above_ground_biomass, run_id) %>%
  group_by(time, time_tc, species_name) %>%
  summarise(
    mean_biomass = mean(above_ground_biomass, na.rm = TRUE),
    se_biomass = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

# Plot sole crop biomass
plot_biomass_sole <- ggplot() +
  geom_line(
    data = simulation_biomass_sole,
    aes(x = time_tc, y = mean_biomass, color = species_name),
    linewidth = 1
  ) +
  geom_ribbon(
    data = simulation_biomass_sole,
    aes(x = time_tc, ymin = mean_biomass - se_biomass, ymax = mean_biomass + se_biomass, fill = species_name),
    alpha = 0.2
  ) +
  scale_color_manual(name = "Crop", values = model_colors) +
  scale_fill_manual(name = "Crop", values = model_colors) +
  labs(
    y = bquote("Above-ground biomass (g m"^-2*")"),
    x = "Cumulative temperature (°C)"
  ) +
  theme_classic(base_size = 25) +
  ylim(c(0, 1200))

# Plot intercrop biomass
plot_biomass_int <- ggplot() +
  geom_line(
    data = simulation_biomass_int,
    aes(x = time_tc, y = mean_biomass, color = species_name),
    linewidth = 1
  ) +
  geom_ribbon(
    data = simulation_biomass_int,
    aes(x = time_tc, ymin = mean_biomass - se_biomass, ymax = mean_biomass + se_biomass, fill = species_name),
    alpha = 0.2
  ) +
  scale_color_manual(name = "Crop", values = model_colors) +
  scale_fill_manual(name = "Crop", values = model_colors) +
  labs(
    y = bquote("Above-ground biomass (g m"^-2*")"),
    x = "Cumulative temperature (°C)"
  ) +
  theme_classic(base_size = 25) +
  ylim(c(0, 1200))

# Combine biomass plots
plot_biomass <- plot_biomass_sole + plot_biomass_int +
  plot_layout(ncol = 2, guides = "collect", axis_titles = "collect") +
  plot_annotation(tag_levels = "a")


# ----------------------------------------------------------------------------
# 2. Yield Validation
# ----------------------------------------------------------------------------

# Prepare yield data at harvest (time = 120) with standard errors
simulation_yield <- bind_rows(
  simulation_data_sole_cereal_field %>%
    mutate(Treatment = "Simulated T", species_name = "cereal"),
  simulation_data_sole_legume_field %>%
    mutate(Treatment = "Simulated F", species_name = "legume"),
  simulation_data_intercrop_field %>%
    mutate(Treatment = "Simulated 1T:1F", species_name = ifelse(species == 1, "cereal", "legume"))
) %>%
  filter(time == 120) %>%
  dplyr::select(Treatment, species_name, yield, run_id)

# Calculate mean and SE for yield
yield_combined <- simulation_yield %>%
  group_by(Treatment, species_name) %>%
  summarise(
    yield_mean = mean(yield, na.rm = TRUE),
    yield_se = sd(yield, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  ) %>%
  mutate(Treatment = factor(Treatment, levels = c("Simulated T", "Simulated F", "Simulated 1T:1F")))

# Plot yield with error bars
plot_yield <- ggplot(
  data = yield_combined,
  aes(x = Treatment, y = yield_mean, fill = species_name)
) +
  geom_bar(stat = "identity", position = position_dodge(), width = 0.5) +
  geom_errorbar(
    aes(ymin = yield_mean - yield_se, ymax = yield_mean + yield_se),
    width = 0.2,
    position = position_dodge(0.5)
  ) +
  scale_fill_manual(name = "Crop", values = model_colors, labels = c("Cereal", "Legume")) +
  labs(
    y = bquote("Grain biomass (g m"^-2*")"),
    x = ""
  ) +
  theme_classic(base_size = 25) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  ylim(c(0, 700))


# ----------------------------------------------------------------------------
# 3. Leaf Area Index (LAI) Validation
# ----------------------------------------------------------------------------

# Prepare sole crop LAI data with standard errors
simulation_LAI_sole <- bind_rows(
  simulation_data_sole_cereal_field %>% mutate(species_name = "cereal"),
  simulation_data_sole_legume_field %>% mutate(species_name = "legume")
) %>%
  dplyr::select(time, time_tc, species_name, LAI, run_id) %>%
  group_by(time, time_tc, species_name) %>%
  summarise(
    mean_LAI = mean(LAI, na.rm = TRUE),
    se_LAI = sd(LAI, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

# Prepare intercrop LAI data (per species) with standard errors
simulation_LAI_int <- simulation_data_intercrop_field %>%
  mutate(species_name = ifelse(species == 1, "cereal", "legume")) %>%
  dplyr::select(time, time_tc, species_name, LAI, run_id) %>%
  group_by(time, time_tc, species_name) %>%
  summarise(
    mean_LAI = mean(LAI, na.rm = TRUE),
    se_LAI = sd(LAI, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

# Calculate total LAI for intercrop (summed across species)
simulation_LAI_int_total <- simulation_data_intercrop_field %>%
  dplyr::select(time, time_tc, LAI, run_id) %>%
  group_by(time, time_tc, run_id) %>%
  summarise(LAI = sum(LAI), .groups = "drop") %>%
  group_by(time, time_tc) %>%
  summarise(
    mean_LAI = mean(LAI, na.rm = TRUE),
    se_LAI = sd(LAI, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  ) %>%
  mutate(species_name = "total")

# Use individual species LAI (not total) for intercrop plot
simulation_LAI_int_all <- simulation_LAI_int

# Plot sole crop LAI
plot_LAI_sole <- ggplot() +
  geom_line(
    data = simulation_LAI_sole,
    aes(x = time_tc, y = mean_LAI, color = species_name),
    linewidth = 1
  ) +
  geom_ribbon(
    data = simulation_LAI_sole,
    aes(x = time_tc, ymin = mean_LAI - se_LAI, ymax = mean_LAI + se_LAI, fill = species_name),
    alpha = 0.2
  ) +
  scale_color_manual(name = "Crop", values = model_colors) +
  scale_fill_manual(name = "Crop", values = model_colors) +
  labs(
    y = bquote("LAI"),
    x = "Cumulative temperature (°C)"
  ) +
  theme_classic(base_size = 25) +
  ylim(c(0, 10.0))

# Plot intercrop LAI
plot_LAI_int <- ggplot() +
  geom_line(
    data = simulation_LAI_int_all,
    aes(x = time_tc, y = mean_LAI, color = species_name),
    linewidth = 1
  ) +
  geom_ribbon(
    data = simulation_LAI_int_all,
    aes(x = time_tc, ymin = mean_LAI - se_LAI, ymax = mean_LAI + se_LAI, fill = species_name),
    alpha = 0.2
  ) +
  scale_color_manual(name = "Crop", values = c(model_colors, total = "black")) +
  scale_fill_manual(name = "Crop", values = c(model_colors, total = "black")) +
  labs(
    y = bquote("LAI"),
    x = "Cumulative temperature (°C)"
  ) +
  theme_classic(base_size = 25) +
  ylim(c(0, 10.0))

# Combine LAI plots
plot_LAI <- plot_LAI_sole + plot_LAI_int +
  plot_layout(ncol = 2, guides = "collect", axis_titles = "collect") +
  plot_annotation(tag_levels = "a")


# ----------------------------------------------------------------------------
# 4. Weed Biomass Validation
# ----------------------------------------------------------------------------

# Prepare weed biomass data with standard errors
simulation_weed <- bind_rows(
  simulation_data_weedy_cereal_field %>%
    mutate(
      species_name = ifelse(species == 1, "cereal", "weed"),
      Treatment = "T"
    ),
  simulation_data_weedy_legume_field %>%
    mutate(
      species_name = ifelse(species == 1, "legume", "weed"),
      Treatment = "F"
    ),
  simulation_data_weedy_intercrop_field %>%
    mutate(
      species_name = ifelse(species == 1, "cereal", ifelse(species == 2, "legume", "weed")),
      Treatment = "1T:1F"
    )
) %>%
  dplyr::select(time, time_tc, species_name, Treatment, above_ground_biomass)

# Calculate mean and SE for weed biomass
simulation_weed_mean <- simulation_weed %>%
  group_by(time_tc, species_name, Treatment) %>%
  summarise(
    above_ground_biomass_mean = mean(above_ground_biomass, na.rm = TRUE),
    above_ground_biomass_se = sd(above_ground_biomass, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

# Plot weed biomass over time (faceted by treatment)
plot_weeds_timeseries <- ggplot() +
  geom_line(
    data = simulation_weed_mean,
    aes(x = time_tc, y = above_ground_biomass_mean, color = species_name),
    linewidth = 1
  ) +
  geom_ribbon(
    data = simulation_weed_mean,
    aes(x = time_tc, ymin = above_ground_biomass_mean - above_ground_biomass_se,
        ymax = above_ground_biomass_mean + above_ground_biomass_se, fill = species_name),
    alpha = 0.2
  ) +
  facet_wrap(~ Treatment) +
  scale_color_manual(name = "Crop", values = model_colors) +
  scale_fill_manual(name = "Crop", values = model_colors) +
  labs(
    y = bquote("Above-ground biomass (g m"^-2*")"),
    x = "Cumulative temperature (°C)"
  ) +
  theme_classic(base_size = 25)

# Plot final weed biomass by treatment (bar plot)
plot_weeds <- ggplot(
  data = filter(simulation_weed_mean, species_name == "weed", time_tc == unique(time_tc)[120]),
  aes(x = Treatment, y = above_ground_biomass_mean)
) +
  geom_bar(stat = "identity", position = position_dodge(0.9)) +
  geom_errorbar(
    aes(ymin = above_ground_biomass_mean - above_ground_biomass_se,
        ymax = above_ground_biomass_mean + above_ground_biomass_se),
    position = position_dodge(0.9),
    width = 0.2
  ) +
  labs(
    y = bquote("Above-ground weed biomass (g m"^-2*")"),
    x = ""
  ) +
  theme_classic(base_size = 25)


# ----------------------------------------------------------------------------
# 5. Reserve Pool Validation (Legume)
# ----------------------------------------------------------------------------

# Prepare reserve pool data for legume across treatments
data_legume_reserve <- bind_rows(
  simulation_data_sole_legume %>%
    mutate(Treatment = "Sole legume"),
  simulation_data_weedy_legume %>%
    mutate(Treatment = "Weedy legume"),
  simulation_data_weedy_intercrop %>%
    mutate(Treatment = "Weedy intercrop")
) %>%
  filter(species_name == "legume") %>%
  dplyr::select(time, species_name, reserve_pool, Treatment) %>%
  group_by(time, Treatment) %>%
  summarise(
    mean_reserve = mean(reserve_pool, na.rm = TRUE),
    se_reserve = sd(reserve_pool, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

# Individual plots for each treatment
plot_legume_reserve <- ggplot(
  data = filter(data_legume_reserve, Treatment == "Sole legume"),
  aes(x = time, y = mean_reserve)
) +
  geom_line(linewidth = 1.0) +
  geom_ribbon(
    aes(ymin = mean_reserve - se_reserve, ymax = mean_reserve + se_reserve),
    alpha = 0.2
  ) +
  theme_classic(base_size = 25) +
  labs(x = "Time (days)", y = "Reserve pool")

plot_weedy_legume_reserve <- ggplot(
  data = filter(data_legume_reserve, Treatment == "Weedy legume"),
  aes(x = time, y = mean_reserve)
) +
  geom_line(linewidth = 1.0) +
  geom_ribbon(
    aes(ymin = mean_reserve - se_reserve, ymax = mean_reserve + se_reserve),
    alpha = 0.2
  ) +
  theme_classic(base_size = 25) +
  labs(x = "Time (days)", y = "Reserve pool")

plot_weedy_legume_ic_reserve <- ggplot(
  data = filter(data_legume_reserve, Treatment == "Weedy intercrop"),
  aes(x = time, y = mean_reserve)
) +
  geom_line(linewidth = 1.0) +
  geom_ribbon(
    aes(ymin = mean_reserve - se_reserve, ymax = mean_reserve + se_reserve),
    alpha = 0.2
  ) +
  theme_classic(base_size = 25) +
  labs(x = "Time (days)", y = "Reserve pool")

# Combined plot with all treatments
plot_legume_reserve_combined <- ggplot(
  data = data_legume_reserve,
  aes(x = time, y = mean_reserve, color = Treatment, fill = Treatment)
) +
  geom_line(linewidth = 1.0) +
  geom_ribbon(
    aes(ymin = mean_reserve - se_reserve, ymax = mean_reserve + se_reserve),
    alpha = 0.2
  ) +
  scale_color_brewer(palette = "Set1") +
  scale_fill_brewer(palette = "Set1") +
  theme_classic(base_size = 25) +
  labs(x = "Time (days)", y = "Reserve pool", color = "Treatment", fill = "Treatment")


# ----------------------------------------------------------------------------
# 6. Reserve Pool Validation (Cereal)
# ----------------------------------------------------------------------------

# Prepare reserve pool data for cereal across treatments
data_cereal_reserve <- bind_rows(
  simulation_data_sole_cereal %>%
    mutate(Treatment = "Sole cereal"),
  simulation_data_weedy_cereal %>%
    mutate(Treatment = "Weedy cereal"),
  simulation_data_weedy_intercrop %>%
    mutate(Treatment = "Weedy intercrop")
) %>%
  filter(species_name == "cereal") %>%
  dplyr::select(time, species_name, reserve_pool, Treatment) %>%
  group_by(time, Treatment) %>%
  summarise(
    mean_reserve = mean(reserve_pool, na.rm = TRUE),
    se_reserve = sd(reserve_pool, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

# Individual plots for each treatment
plot_cereal_reserve <- ggplot(
  data = filter(data_cereal_reserve, Treatment == "Sole cereal"),
  aes(x = time, y = mean_reserve)
) +
  geom_line(linewidth = 1.0) +
  geom_ribbon(
    aes(ymin = mean_reserve - se_reserve, ymax = mean_reserve + se_reserve),
    alpha = 0.2
  ) +
  theme_classic(base_size = 25) +
  labs(x = "Time (days)", y = "Reserve pool")

plot_weedy_cereal_reserve <- ggplot(
  data = filter(data_cereal_reserve, Treatment == "Weedy cereal"),
  aes(x = time, y = mean_reserve)
) +
  geom_line(linewidth = 1.0) +
  geom_ribbon(
    aes(ymin = mean_reserve - se_reserve, ymax = mean_reserve + se_reserve),
    alpha = 0.2
  ) +
  theme_classic(base_size = 25) +
  labs(x = "Time (days)", y = "Reserve pool")

plot_weedy_cereal_ic_reserve <- ggplot(
  data = filter(data_cereal_reserve, Treatment == "Weedy intercrop"),
  aes(x = time, y = mean_reserve)
) +
  geom_line(linewidth = 1.0) +
  geom_ribbon(
    aes(ymin = mean_reserve - se_reserve, ymax = mean_reserve + se_reserve),
    alpha = 0.2
  ) +
  theme_classic(base_size = 25) +
  labs(x = "Time (days)", y = "Reserve pool")

# Combined plot with all treatments
plot_cereal_reserve_combined <- ggplot(
  data = data_cereal_reserve,
  aes(x = time, y = mean_reserve, color = Treatment, fill = Treatment)
) +
  geom_line(linewidth = 1.0) +
  geom_ribbon(
    aes(ymin = mean_reserve - se_reserve, ymax = mean_reserve + se_reserve),
    alpha = 0.2
  ) +
  scale_color_brewer(palette = "Set1") +
  scale_fill_brewer(palette = "Set1") +
  theme_classic(base_size = 25) +
  labs(x = "Time (days)", y = "Reserve pool", color = "Treatment", fill = "Treatment")

# --- Raw data for distribution diagnostics ---
data_cereal_reserve_raw <- bind_rows(
  simulation_data_sole_cereal %>%
    mutate(Treatment = "Sole cereal"),
  simulation_data_weedy_cereal %>%
    mutate(Treatment = "Weedy cereal"),
  simulation_data_weedy_intercrop %>%
    mutate(Treatment = "Weedy intercrop")
) %>%
  filter(run_id == "") %>%
  filter(species_name == "cereal") %>%
  dplyr::select(time, species_name, reserve_pool, Treatment, plant_number)

# Individual trajectories plot to diagnose distribution
plot_cereal_reserve_trajectories <- ggplot(
  data = data_cereal_reserve_raw %>% arrange(plant_number, time),
  aes(x = time, y = reserve_pool, group = plant_number)
) +
  geom_line(alpha = 0.1) +
  facet_wrap(~Treatment) +
  theme_classic(base_size = 25) +
  labs(x = "Time (days)", y = "Reserve pool")

# Violin plots at 20-day intervals to show distribution
violin_intervals <- seq(20, max(data_cereal_reserve_raw$time, na.rm = TRUE), by = 20)

plot_cereal_reserve_violins <- ggplot(
  data = data_cereal_reserve_raw %>% filter(time %in% violin_intervals),
  aes(x = factor(time), y = reserve_pool)
) +
  geom_violin(draw_quantiles = c(0.25, 0.5, 0.75), fill = "grey80", alpha = 0.7) +
  geom_jitter(alpha = 0.1, width = 0.1, size = 0.5) +
  facet_wrap(~Treatment) +
  theme_classic(base_size = 25) +
  labs(x = "Time (days)", y = "Reserve pool")

# Histograms at different timepoints
histogram_intervals <- seq(20, max(data_cereal_reserve_raw$time, na.rm = TRUE), by = 20)

plot_cereal_reserve_histograms <- ggplot(
  data = data_cereal_reserve_raw %>% filter(time %in% histogram_intervals),
  aes(x = reserve_pool)
) +
  geom_histogram(bins = 30, fill = "steelblue", color = "white", alpha = 0.7) +
  facet_grid(Treatment ~ time) +
  theme_classic(base_size = 12) +
  labs(x = "Reserve pool", y = "Count")


# =============================================================================
# Trait Plasticity Analyses
# =============================================================================

# ----------------------------------------------------------------------------
# 7. Tiller Number
# ----------------------------------------------------------------------------

# --- C_solo (sole cereal without competition) ---
tiller_data_C_solo <- simulation_data_CSolo %>%
  dplyr::select(
    time, time_tc, age_dd, species_name,
    nbranches, bottom_rfr_ratio,
    stem_biomass, leaf_biomass, fruit_biomass, flower_biomass,
    run_id
  ) %>%
  mutate(above_ground_biomass = stem_biomass + leaf_biomass + fruit_biomass + flower_biomass) %>%
  group_by(time, time_tc) %>%
  summarise(
    mean_branches = mean(nbranches, na.rm = TRUE),
    se_branches = sd(nbranches, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

final_tillers_CSolo <- tiller_data_C_solo %>%
  filter(time == max(time)) %>%
  pull(mean_branches) %>%
  round(2) %>%
  sprintf("%.2f", .)

plot_tillers_CSolo <- ggplot() +
  geom_line(data = tiller_data_C_solo, aes(x = time, y = mean_branches), linewidth = 1.0) +
  geom_ribbon(data = tiller_data_C_solo, aes(x = time, ymin = mean_branches - se_branches, ymax = mean_branches + se_branches), alpha = 0.2) +
  annotate("segment", x = 105, xend = 100, y = 12.5, yend = as.numeric(final_tillers_CSolo), linewidth = 1.0,
           arrow = arrow(length = unit(0.3, "cm")), color = "black") +
  annotate("text", x = 105, y = 11.5, hjust = 0.5, label = final_tillers_CSolo, color = "black", size = 6) +
  theme_classic(base_size = 25) +
  labs(x = "Time (days)", y = "N tillers") +
  ylim(c(0, 15.5))

# --- C_W (cereal with weed) ---
tiller_data_C_W <- simulation_data_weedy_cereal %>%
  dplyr::select(
    time, time_tc, age_dd, species_name,
    nbranches, stem_biomass, leaf_biomass, fruit_biomass, flower_biomass
  ) %>%
  mutate(above_ground_biomass = stem_biomass + leaf_biomass + fruit_biomass + flower_biomass) %>%
  group_by(time, species_name) %>%
  summarise(
    mean_branches = mean(nbranches, na.rm = TRUE),
    se_branches = sd(nbranches, na.rm = TRUE) / sqrt(n()),
    mean_biomass = mean(above_ground_biomass, na.rm = TRUE),
    .groups = "drop"
  )

final_tillers_CW <- tiller_data_C_W %>%
  filter(species_name == "cereal", time == max(time)) %>%
  pull(mean_branches) %>%
  round(2) %>%
  sprintf("%.2f", .)

plot_tillers_CW <- ggplot() +
  geom_line(data = filter(tiller_data_C_W, species_name == "cereal"), aes(x = time, y = mean_branches), linewidth = 1.0) +
  geom_ribbon(data = filter(tiller_data_C_W, species_name == "cereal"), aes(x = time, ymin = mean_branches - se_branches, ymax = mean_branches + se_branches), alpha = 0.2) +
  theme_classic(base_size = 25) +
  labs(x = "Time (days)", y = "N tillers") +
  annotate("segment", x = 115, xend = 119, y = 3.8, yend = as.numeric(final_tillers_CW), linewidth = 1.0,
           arrow = arrow(length = unit(0.3, "cm")), color = "black") +
  annotate("text", x = 115, y = 5.0, hjust = 0.5, label = final_tillers_CW, color = "black", size = 6) +
  ylim(c(0, 15.5))

# --- CL_W (cereal-legume intercrop with weed) ---
tiller_data_CL_W <- simulation_data_weedy_intercrop %>%
  dplyr::select(
    time, time_tc, age_dd, species_name,
    nbranches, stem_biomass, leaf_biomass, fruit_biomass, flower_biomass
  ) %>%
  mutate(above_ground_biomass = stem_biomass + leaf_biomass + fruit_biomass + flower_biomass) %>%
  group_by(time, species_name) %>%
  summarise(
    mean_branches = mean(nbranches, na.rm = TRUE),
    se_branches = sd(nbranches, na.rm = TRUE) / sqrt(n()),
    mean_biomass = mean(above_ground_biomass, na.rm = TRUE),
    .groups = "drop"
  )

final_tillers_CLW <- tiller_data_CL_W %>%
  filter(species_name == "cereal", time == max(time)) %>%
  pull(mean_branches) %>%
  round(2) %>%
  sprintf("%.2f", .)

plot_tillers_CLW <- ggplot() +
  geom_line(data = filter(tiller_data_CL_W, species_name == "cereal"), aes(x = time, y = mean_branches), linewidth = 1.0) +
  geom_ribbon(data = filter(tiller_data_CL_W, species_name == "cereal"), aes(x = time, ymin = mean_branches - se_branches, ymax = mean_branches + se_branches), alpha = 0.2) +
  theme_classic(base_size = 25) +
  labs(x = "Time (days)", y = "N tillers") +
  annotate("segment", x = 115, xend = 119, y = 4.2, yend = as.numeric(final_tillers_CLW), linewidth = 1.0,
           arrow = arrow(length = unit(0.3, "cm")), color = "black") +
  annotate("text", x = 115, y = 5.3, hjust = 0.5, label = final_tillers_CLW, color = "black", size = 6) +
  ylim(c(0, 15.5))

# --- C_W_double (cereal with double weed density) ---
tiller_data_C_W_double <- simulation_data_weedy_cereal_double %>%
  dplyr::select(
    time, time_tc, age_dd, species_name,
    nbranches, stem_biomass, leaf_biomass, fruit_biomass, flower_biomass
  ) %>%
  mutate(above_ground_biomass = stem_biomass + leaf_biomass + fruit_biomass + flower_biomass) %>%
  group_by(time, species_name) %>%
  summarise(
    mean_branches = mean(nbranches, na.rm = TRUE),
    se_branches = sd(nbranches, na.rm = TRUE) / sqrt(n()),
    mean_biomass = mean(above_ground_biomass, na.rm = TRUE),
    .groups = "drop"
  )

final_tillers_CW_double <- tiller_data_C_W_double %>%
  filter(species_name == "cereal", time == max(time)) %>%
  pull(mean_branches) %>%
  round(2) %>%
  sprintf("%.2f", .)

plot_tillers_CW_double <- ggplot() +
  geom_line(data = filter(tiller_data_C_W_double, species_name == "cereal"), aes(x = time, y = mean_branches), linewidth = 1.0) +
  geom_ribbon(data = filter(tiller_data_C_W_double, species_name == "cereal"), aes(x = time, ymin = mean_branches - se_branches, ymax = mean_branches + se_branches), alpha = 0.2) +
  theme_classic(base_size = 25) +
  labs(x = "Time (days)", y = "N tillers") +
  annotate("segment", x = 115, xend = 119, y = 3.8, yend = as.numeric(final_tillers_CW_double), linewidth = 1.0,
           arrow = arrow(length = unit(0.3, "cm")), color = "black") +
  annotate("text", x = 115, y = 4.9, hjust = 0.5, label = final_tillers_CW_double, color = "black", size = 6) +
  ylim(c(0, 15.5))

# --- Combined tiller plot ---
plot_tillers <-
  plot_tillers_CSolo + theme(axis.title.x = element_blank()) +
  plot_tillers_CW_double + theme(axis.title.x = element_blank(), axis.title.y = element_blank()) +
  plot_tillers_CW +
  plot_tillers_CLW + theme(axis.title.y = element_blank()) +
  plot_layout(ncol = 2) +
  plot_annotation(tag_levels = "a")

# Biomass for weedy intercrop cereal
plot_biomass_CLW <- ggplot() +
  geom_line(data = filter(tiller_data_CL_W, species_name == "cereal"), aes(x = time, y = mean_biomass), linewidth = 1.0) +
  theme_classic(base_size = 25) +
  labs(x = "Time (days)", y = "Biomass")


# ----------------------------------------------------------------------------
# 8. Tiller Angle
# ----------------------------------------------------------------------------

# --- C_solo ---
tiller_angle_data_C_solo <- simulation_data_CSolo %>%
  dplyr::select(time, time_tc, age_dd, species_name, mean_branch_angle, run_id) %>%
  group_by(time) %>%
  summarise(
    mean_angle = mean(mean_branch_angle, na.rm = TRUE),
    se_angle = sd(mean_branch_angle, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

final_angle_CSolo <- tiller_angle_data_C_solo %>%
  filter(time == max(time)) %>%
  pull(mean_angle) %>%
  round(2) %>%
  sprintf("%.2f", .)

plot_tiller_angles_CSolo <- ggplot() +
  geom_line(data = tiller_angle_data_C_solo, aes(x = time, y = mean_angle), linewidth = 1.0) +
  geom_ribbon(data = tiller_angle_data_C_solo, aes(x = time, ymin = mean_angle - se_angle, ymax = mean_angle + se_angle), alpha = 0.2) +
  annotate("segment", x = 110, xend = 115, y = 56.5, yend = as.numeric(final_angle_CSolo), linewidth = 1.0,
           arrow = arrow(length = unit(0.3, "cm")), color = "black") +
  annotate("text", x = 110, y = 64.5, hjust = 0.5, label = final_angle_CSolo, color = "black", size = 6) +
  theme_classic(base_size = 25) +
  labs(x = "Time (days)", y = "Tiller angle (\u00B0)") +
  ylim(c(-5.0, 90))

# --- C_W ---
tiller_angle_data_C_W <- simulation_data_weedy_cereal %>%
  dplyr::select(time, time_tc, age_dd, species_name, mean_branch_angle) %>%
  group_by(time, species_name) %>%
  summarise(
    m_mean_branches = mean(mean_branch_angle, na.rm = TRUE),
    se_mean_branches = sd(mean_branch_angle, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

final_angle_CW <- tiller_angle_data_C_W %>%
  filter(species_name == "cereal", time == max(time)) %>%
  pull(m_mean_branches) %>%
  round(2) %>%
  sprintf("%.2f", .)

plot_tiller_angles_CW <- ggplot() +
  geom_line(data = filter(tiller_angle_data_C_W, species_name == "cereal"), aes(x = time, y = m_mean_branches), linewidth = 1.0) +
  geom_ribbon(data = filter(tiller_angle_data_C_W, species_name == "cereal"), aes(x = time, ymin = m_mean_branches - se_mean_branches, ymax = m_mean_branches + se_mean_branches), alpha = 0.2) +
  theme_classic(base_size = 25) +
  labs(x = "Time (days)", y = "Tiller angle (\u00B0)") +
  annotate("segment", x = 115, xend = 119, y = 28.0, yend = as.numeric(final_angle_CW), linewidth = 1.0,
           arrow = arrow(length = unit(0.3, "cm")), color = "black") +
  annotate("text", x = 115, y = 36.5, hjust = 0.5, label = final_angle_CW, color = "black", size = 6) +
  ylim(c(-5.0, 90.0))

# --- CL_W ---
tiller_angle_data_CL_W <- simulation_data_weedy_intercrop %>%
  dplyr::select(time, time_tc, age_dd, species_name, mean_branch_angle) %>%
  group_by(time, species_name) %>%
  summarise(
    m_mean_branches = mean(mean_branch_angle, na.rm = TRUE),
    se_mean_branches = sd(mean_branch_angle, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

final_angle_CLW <- tiller_angle_data_CL_W %>%
  filter(species_name == "cereal", time == max(time)) %>%
  pull(m_mean_branches) %>%
  round(2) %>%
  sprintf("%.2f", .)

plot_tiller_angles_CLW <- ggplot() +
  geom_line(data = filter(tiller_angle_data_CL_W, species_name == "cereal"), aes(x = time, y = m_mean_branches), linewidth = 1.0) +
  geom_ribbon(data = filter(tiller_angle_data_CL_W, species_name == "cereal"), aes(x = time, ymin = m_mean_branches - se_mean_branches, ymax = m_mean_branches + se_mean_branches), alpha = 0.2) +
  theme_classic(base_size = 25) +
  labs(x = "Time (days)", y = "Tiller angle (\u00B0)") +
  annotate("segment", x = 115, xend = 119, y = 30.0, yend = as.numeric(final_angle_CLW), linewidth = 1.0,
           arrow = arrow(length = unit(0.3, "cm")), color = "black") +
  annotate("text", x = 115, y = 38.5, hjust = 0.5, label = final_angle_CLW, color = "black", size = 6) +
  ylim(c(-5.0, 90.0))

# --- C_W_double ---
tiller_angle_data_C_W_double <- simulation_data_weedy_cereal_double %>%
  dplyr::select(time, time_tc, age_dd, species_name, mean_branch_angle) %>%
  group_by(time, species_name) %>%
  summarise(
    m_mean_branches = mean(mean_branch_angle, na.rm = TRUE),
    se_mean_branches = sd(mean_branch_angle, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

final_angle_CW_double <- tiller_angle_data_C_W_double %>%
  filter(species_name == "cereal", time == max(time)) %>%
  pull(m_mean_branches) %>%
  round(2) %>%
  sprintf("%.2f", .)

plot_tiller_angles_CW_double <- ggplot() +
  geom_line(data = filter(tiller_angle_data_C_W_double, species_name == "cereal"), aes(x = time, y = m_mean_branches), linewidth = 1.0) +
  geom_ribbon(data = filter(tiller_angle_data_C_W_double, species_name == "cereal"), aes(x = time, ymin = m_mean_branches - se_mean_branches, ymax = m_mean_branches + se_mean_branches), alpha = 0.2) +
  theme_classic(base_size = 25) +
  labs(x = "Time (days)", y = "Tiller angle (\u00B0)") +
  annotate("segment", x = 115, xend = 119, y = 35.0, yend = as.numeric(final_angle_CW_double), linewidth = 1.0,
           arrow = arrow(length = unit(0.3, "cm")), color = "black") +
  annotate("text", x = 115, y = 43.5, hjust = 0.5, label = final_angle_CW_double, color = "black", size = 6) +
  ylim(c(-5.0, 90.0))

# --- Combined tiller angle plot ---
plot_tiller_angles <-
  plot_tiller_angles_CSolo + theme(axis.title.x = element_blank()) +
  plot_tiller_angles_CW_double + theme(axis.title.x = element_blank(), axis.title.y = element_blank()) +
  plot_tiller_angles_CW +
  plot_tiller_angles_CLW + theme(axis.title.y = element_blank()) +
  plot_layout(ncol = 2) +
  plot_annotation(tag_levels = "a")


# ----------------------------------------------------------------------------
# 9. Specific Leaf Area (SLA)
# ----------------------------------------------------------------------------

# --- C_solo ---
sla_data_C_solo <- simulation_data_CSolo %>%
  dplyr::select(time, time_tc, age_dd, species_name, mean_LMA, run_id) %>%
  mutate(SLA = 1 / mean_LMA) %>%
  group_by(time) %>%
  summarise(
    mean_SLA = mean(SLA, na.rm = TRUE),
    se_SLA = sd(SLA, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

final_sla_CSolo <- sla_data_C_solo %>%
  filter(time == max(time)) %>%
  pull(mean_SLA) %>%
  round(6) %>%
  sprintf("%.6f", .)

arrow_y_CSolo <- as.numeric(final_sla_CSolo) - 0.030
text_y_CSolo <- arrow_y_CSolo - 0.035

plot_sla_CSolo <- ggplot() +
  geom_line(data = sla_data_C_solo, aes(x = time, y = mean_SLA), linewidth = 1.0) +
  geom_ribbon(data = sla_data_C_solo, aes(x = time, ymin = mean_SLA - se_SLA, ymax = mean_SLA + se_SLA), alpha = 0.2) +
  annotate("segment", x = 112, xend = 117, y = arrow_y_CSolo, yend = as.numeric(final_sla_CSolo), linewidth = 1.0,
           arrow = arrow(length = unit(0.3, "cm")), color = "black") +
  ylim(c(0.0, 0.30)) +
  annotate("text", x = 112, y = text_y_CSolo, hjust = 0.5, label = round(as.numeric(final_sla_CSolo), 3), color = "black", size = 6) +
  theme_classic(base_size = 25) +
  labs(x = "Time (days)", y = bquote("SLA (cm"^2*" mg"^-1*")"))

# --- C_W ---
sla_data_C_W <- simulation_data_weedy_cereal %>%
  dplyr::select(time, time_tc, age_dd, species_name, mean_LMA) %>%
  filter(mean_LMA > 0.001) %>%
  mutate(SLA = 1 / mean_LMA) %>%
  group_by(time, species_name) %>%
  summarise(
    mean_sla = mean(SLA, na.rm = TRUE),
    se_sla = sd(SLA, na.rm = TRUE) / sqrt(n()),
    mean_LMA = mean(mean_LMA, na.rm = TRUE),
    .groups = "drop"
  )

final_sla_CW <- sla_data_C_W %>%
  filter(species_name == "cereal", time == max(time)) %>%
  pull(mean_sla) %>%
  round(6) %>%
  sprintf("%.6f", .)

arrow_y_CW <- as.numeric(final_sla_CW) - 0.030
text_y_CW <- arrow_y_CW - 0.035

plot_sla_CW <- ggplot() +
  geom_line(data = filter(sla_data_C_W, species_name == "cereal"), aes(x = time, y = mean_sla), linewidth = 1.0) +
  geom_ribbon(data = filter(sla_data_C_W, species_name == "cereal"), aes(x = time, ymin = mean_sla - se_sla, ymax = mean_sla + se_sla), alpha = 0.2) +
  theme_classic(base_size = 25) +
  ylim(c(0.0, 0.30)) +
  labs(x = "Time (days)", y = bquote("SLA (cm"^2*" mg"^-1*")")) +
  annotate("segment", x = 115, xend = 119, y = arrow_y_CW, yend = as.numeric(final_sla_CW), linewidth = 1.0,
           arrow = arrow(length = unit(0.3, "cm")), color = "black") +
  annotate("text", x = 115, y = text_y_CW, hjust = 0.5, label = round(as.numeric(final_sla_CW), 3), color = "black", size = 6)

# --- CL_W ---
sla_data_CL_W <- simulation_data_weedy_intercrop %>%
  dplyr::select(time, time_tc, age_dd, species_name, mean_LMA) %>%
  filter(mean_LMA > 0.001) %>%
  mutate(SLA = 1 / mean_LMA) %>%
  group_by(time, species_name) %>%
  summarise(
    mean_sla = mean(SLA, na.rm = TRUE),
    se_sla = sd(SLA, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

final_sla_CLW <- sla_data_CL_W %>%
  filter(species_name == "cereal", time == max(time)) %>%
  pull(mean_sla) %>%
  round(6) %>%
  sprintf("%.6f", .)

arrow_y_CLW <- as.numeric(final_sla_CLW) - 0.030
text_y_CLW <- arrow_y_CLW - 0.035

plot_sla_CLW <- ggplot() +
  geom_line(data = filter(sla_data_CL_W, species_name == "cereal"), aes(x = time, y = mean_sla), linewidth = 1.0) +
  geom_ribbon(data = filter(sla_data_CL_W, species_name == "cereal"), aes(x = time, ymin = mean_sla - se_sla, ymax = mean_sla + se_sla), alpha = 0.2) +
  theme_classic(base_size = 25) +
  ylim(c(0.0, 0.30)) +
  labs(x = "Time (days)", y = bquote("SLA (cm"^2*" mg"^-1*")")) +
  annotate("segment", x = 115, xend = 119, y = arrow_y_CLW, yend = as.numeric(final_sla_CLW), linewidth = 1.0,
           arrow = arrow(length = unit(0.3, "cm")), color = "black") +
  annotate("text", x = 115, y = text_y_CLW, hjust = 0.5, label = round(as.numeric(final_sla_CLW), 3), color = "black", size = 6)

# --- C_W_double ---
sla_data_C_W_double <- simulation_data_weedy_cereal_double %>%
  dplyr::select(time, time_tc, age_dd, species_name, mean_LMA) %>%
  filter(mean_LMA > 0.001) %>%
  mutate(SLA = 1 / mean_LMA) %>%
  group_by(time, species_name) %>%
  summarise(
    mean_sla = mean(SLA, na.rm = TRUE),
    se_sla = sd(SLA, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

final_sla_CW_double <- sla_data_C_W_double %>%
  filter(species_name == "cereal", time == max(time)) %>%
  pull(mean_sla) %>%
  round(6) %>%
  sprintf("%.6f", .)

arrow_y_CW_double <- as.numeric(final_sla_CW_double) - 0.030
text_y_CW_double <- arrow_y_CW_double - 0.035

plot_sla_CW_double <- ggplot() +
  geom_line(data = filter(sla_data_C_W_double, species_name == "cereal"), aes(x = time, y = mean_sla), linewidth = 1.0) +
  geom_ribbon(data = filter(sla_data_C_W_double, species_name == "cereal"), aes(x = time, ymin = mean_sla - se_sla, ymax = mean_sla + se_sla), alpha = 0.2) +
  theme_classic(base_size = 25) +
  ylim(c(0.0, 0.30)) +
  labs(x = "Time (days)", y = bquote("SLA (cm"^2*" mg"^-1*")")) +
  annotate("segment", x = 115, xend = 119, y = arrow_y_CW_double, yend = as.numeric(final_sla_CW_double), linewidth = 1.0,
           arrow = arrow(length = unit(0.3, "cm")), color = "black") +
  annotate("text", x = 115, y = text_y_CW_double, hjust = 0.5, label = round(as.numeric(final_sla_CW_double), 3), color = "black", size = 6)

# --- Combined SLA plot ---
plot_sla <-
  plot_sla_CSolo + ylim(c(0.0, 0.35)) + xlim(c(0, 125)) + theme(axis.title.x = element_blank()) +
  plot_sla_CW_double + ylim(c(0.0, 0.35)) + xlim(c(0, 125)) + theme(axis.title.x = element_blank(), axis.title.y = element_blank()) +
  plot_sla_CW + ylim(c(0.0, 0.35)) + xlim(c(0, 125)) +
  plot_sla_CLW + ylim(c(0.0, 0.35)) + xlim(c(0, 125)) + theme(axis.title.y = element_blank()) +
  plot_layout(ncol = 2) +
  plot_annotation(tag_levels = "a")


# ----------------------------------------------------------------------------
# 10. Specific Internode Length (SIL)
# ----------------------------------------------------------------------------

# --- C_solo ---
# mean_SIL is already in mm/mg, matching the model's specific_internode_length
# parameter units (Table S.2), so no additional unit conversion is applied.
sil_data_C_solo <- simulation_data_CSolo %>%
  dplyr::select(time, time_tc, age_dd, species_name, mean_SIL, run_id) %>%
  group_by(time) %>%
  summarise(
    mean_sil = mean(mean_SIL, na.rm = TRUE),
    se_sil = sd(mean_SIL, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

final_sil_CSolo <- sil_data_C_solo %>%
  filter(time == max(time)) %>%
  pull(mean_sil) %>%
  round(3) %>%
  sprintf("%.3f", .)

plot_sil_CSolo <- ggplot() +
  geom_line(data = sil_data_C_solo, aes(x = time, y = mean_sil), linewidth = 1.0) +
  geom_ribbon(data = sil_data_C_solo, aes(x = time, ymin = mean_sil - se_sil, ymax = mean_sil + se_sil), alpha = 0.2) +
  annotate("segment", x = 115, xend = 117, y = 0.1*3.0, yend = as.numeric(final_sil_CSolo), linewidth = 1.0,
           arrow = arrow(length = unit(0.3, "cm")), color = "black") +
  annotate("text", x = 115, y = 0.115*2.8, hjust = 0.5, label = as.character(as.numeric(final_sil_CSolo)), color = "black", size = 6) +
  theme_classic(base_size = 25) +
  labs(x = "Time (days)", y = bquote("SIL (mm mg"^-1*")")) +
  ylim(c(0.00, 0.5))

# --- C_W ---
sil_data_C_W <- simulation_data_weedy_cereal %>%
  dplyr::select(time, time_tc, age_dd, species_name, mean_SIL) %>%
  group_by(time, species_name) %>%
  summarise(
    mean_sil = mean(mean_SIL, na.rm = TRUE),
    se_sil = sd(mean_SIL, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

final_sil_CW <- sil_data_C_W %>%
  filter(species_name == "cereal", time == max(time)) %>%
  pull(mean_sil) %>%
  round(3) %>%
  sprintf("%.3f", .)

plot_sil_CW <- ggplot() +
  geom_line(data = filter(sil_data_C_W, species_name == "cereal"), aes(x = time, y = mean_sil), linewidth = 1.0) +
  geom_ribbon(data = filter(sil_data_C_W, species_name == "cereal"), aes(x = time, ymin = mean_sil - se_sil, ymax = mean_sil + se_sil), alpha = 0.2) +
  theme_classic(base_size = 25) +
  labs(x = "Time (days)", y = bquote("SIL (mm mg"^-1*")")) +
  annotate("segment", x = 115, xend = 119, y = 0.1*3.4, yend = as.numeric(final_sil_CW), linewidth = 1.0,
           arrow = arrow(length = unit(0.3, "cm")), color = "black") +
  annotate("text", x = 115, y = 0.09*3.4, hjust = 0.5, label = as.character(as.numeric(final_sil_CW)), color = "black", size = 6) +
  ylim(c(0.00, 0.5))

# --- CL_W ---
sil_data_CL_W <- simulation_data_weedy_intercrop %>%
  dplyr::select(time, time_tc, age_dd, species_name, mean_SIL) %>%
  group_by(time, species_name) %>%
  summarise(
    mean_sil = mean(mean_SIL, na.rm = TRUE),
    se_sil = sd(mean_SIL, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

final_sil_CLW <- sil_data_CL_W %>%
  filter(species_name == "cereal", time == max(time)) %>%
  pull(mean_sil) %>%
  round(3) %>%
  sprintf("%.3f", .)

plot_sil_CLW <- ggplot() +
  geom_line(data = filter(sil_data_CL_W, species_name == "cereal"), aes(x = time, y = mean_sil), linewidth = 1.0) +
  geom_ribbon(data = filter(sil_data_CL_W, species_name == "cereal"), aes(x = time, ymin = mean_sil - se_sil, ymax = mean_sil + se_sil), alpha = 0.2) +
  theme_classic(base_size = 25) +
  labs(x = "Time (days)", y = bquote("SIL (mm mg"^-1*")")) +
  annotate("segment", x = 115, xend = 119, y = 0.1*3.4, yend = as.numeric(final_sil_CLW), linewidth = 1.0,
           arrow = arrow(length = unit(0.3, "cm")), color = "black") +
  annotate("text", x = 115, y = 0.09*3.4, hjust = 0.5, label = as.character(as.numeric(final_sil_CLW)), color = "black", size = 6) +
  ylim(c(0.00, 0.5))

# --- C_W_double ---
sil_data_C_W_double <- simulation_data_weedy_cereal_double %>%
  dplyr::select(time, time_tc, age_dd, species_name, mean_SIL) %>%
  group_by(time, species_name) %>%
  summarise(
    mean_sil = mean(mean_SIL, na.rm = TRUE),
    se_sil = sd(mean_SIL, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

final_sil_CW_double <- sil_data_C_W_double %>%
  filter(species_name == "cereal", time == max(time)) %>%
  pull(mean_sil) %>%
  round(3) %>%
  sprintf("%.3f", .)

plot_sil_CW_double <- ggplot() +
  geom_line(data = filter(sil_data_C_W_double, species_name == "cereal"), aes(x = time, y = mean_sil), linewidth = 1.0) +
  geom_ribbon(data = filter(sil_data_C_W_double, species_name == "cereal"), aes(x = time, ymin = mean_sil - se_sil, ymax = mean_sil + se_sil), alpha = 0.2) +
  theme_classic(base_size = 25) +
  labs(x = "Time (days)", y = bquote("SIL (mm mg"^-1*")")) +
  annotate("segment", x = 115, xend = 119, y = 0.1*3.4, yend = as.numeric(final_sil_CW_double), linewidth = 1.0,
           arrow = arrow(length = unit(0.3, "cm")), color = "black") +
  annotate("text", x = 115, y = 0.09*3.4, hjust = 0.5, label = as.character(as.numeric(final_sil_CW_double)), color = "black", size = 6) +
  ylim(c(0.00, 0.5))

# --- Combined SIL plot ---
plot_sil <-
  plot_sil_CSolo + theme(axis.title.x = element_blank()) +
  plot_sil_CW_double + theme(axis.title.x = element_blank(), axis.title.y = element_blank()) +
  plot_sil_CW +
  plot_sil_CLW + theme(axis.title.y = element_blank()) +
  plot_layout(ncol = 2) +
  plot_annotation(tag_levels = "a")


# ----------------------------------------------------------------------------
# 11. Combined Trait Panel (all 4 traits x 3 scenarios)
# ----------------------------------------------------------------------------

plot_traits_combined <-
  plot_tillers_CSolo + theme(axis.text.x = element_blank()) +
  plot_tillers_CW_double + theme(axis.text.x = element_blank()) +
  plot_tillers_CLW + theme(axis.text.x = element_blank()) +
  plot_tiller_angles_CSolo + theme(axis.text.x = element_blank()) +
  plot_tiller_angles_CW_double + theme(axis.text.x = element_blank()) +
  plot_tiller_angles_CLW + theme(axis.text.x = element_blank()) +
  plot_sla_CSolo + theme(axis.text.x = element_blank()) +
  plot_sla_CW_double + theme(axis.text.x = element_blank()) +
  plot_sla_CLW + theme(axis.text.x = element_blank()) +
  plot_sil_CSolo +
  plot_sil_CW_double +
  plot_sil_CLW +
  plot_layout(ncol = 3, axis_titles = "collect") +
  plot_annotation(tag_levels = "a")


# =============================================================================
# Save Figures
# =============================================================================

dir.create("figures", showWarnings = FALSE)
dir.create("figures/model_val2", showWarnings = FALSE)
dir.create("figures/model_traits_plastic", showWarnings = FALSE)

png("figures/model_val2/plot_biomass.png", units = "px", width = 4200, height = 2600, res = 300)
plot_biomass
dev.off()

png("figures/model_val2/plot_yield.png", units = "px", width = 4000, height = 2800, res = 300)
plot_yield
dev.off()

png("figures/model_val2/plot_LAI.png", units = "px", width = 4000, height = 2800, res = 300)
plot_LAI
dev.off()

png("figures/model_traits_plastic/plot_tillers.png", units = "px", width = 4400, height = 2800, res = 300)
plot_tillers
dev.off()

png("figures/model_traits_plastic/plot_tiller_angles.png", units = "px", width = 4400, height = 2800, res = 300)
plot_tiller_angles
dev.off()

png("figures/model_traits_plastic/plot_sla.png", units = "px", width = 4400, height = 2800, res = 300)
plot_sla
dev.off()

png("figures/model_traits_plastic/plot_sil.png", units = "px", width = 4400, height = 2800, res = 300)
plot_sil
dev.off()

png("figures/model_traits_plastic/plot_traits_combined.png", units = "px", width = 4400, height = 5600, res = 300)
plot_traits_combined
dev.off()


# =============================================================================
# Intercrop Half (CL_half) Trait Analyses
# =============================================================================

# --- Tiller number ---
tiller_data_CL_half <- simulation_data_intercrop_half %>%
  dplyr::select(
    time, time_tc, age_dd, species_name,
    nbranches, stem_biomass, leaf_biomass, fruit_biomass, flower_biomass
  ) %>%
  mutate(above_ground_biomass = stem_biomass + leaf_biomass + fruit_biomass + flower_biomass) %>%
  group_by(time, species_name) %>%
  summarise(
    mean_branches = mean(nbranches, na.rm = TRUE),
    se_branches = sd(nbranches, na.rm = TRUE) / sqrt(n()),
    mean_biomass = mean(above_ground_biomass, na.rm = TRUE),
    .groups = "drop"
  )

final_tillers_CL_half <- tiller_data_CL_half %>%
  filter(species_name == "cereal", time == max(time)) %>%
  pull(mean_branches) %>%
  round(2) %>%
  sprintf("%.2f", .)

plot_tillers_CL_half <- ggplot() +
  geom_line(data = filter(tiller_data_CL_half, species_name == "cereal"), aes(x = time, y = mean_branches), linewidth = 1.0) +
  geom_ribbon(data = filter(tiller_data_CL_half, species_name == "cereal"), aes(x = time, ymin = mean_branches - se_branches, ymax = mean_branches + se_branches), alpha = 0.2) +
  theme_classic(base_size = 25) +
  labs(x = "Time (days)", y = "N tillers") +
  annotate("segment", x = 115, xend = 119, y = as.numeric(final_tillers_CL_half) + 1.2, yend = as.numeric(final_tillers_CL_half), linewidth = 1.0,
           arrow = arrow(length = unit(0.3, "cm")), color = "black") +
  annotate("text", x = 115, y = as.numeric(final_tillers_CL_half) + 2.2, hjust = 0.5, label = final_tillers_CL_half, color = "black", size = 6) +
  ylim(c(0, 15.5))

# --- Tiller angle ---
tiller_angle_data_CL_half <- simulation_data_intercrop_half %>%
  dplyr::select(time, time_tc, age_dd, species_name, mean_branch_angle) %>%
  group_by(time, species_name) %>%
  summarise(
    m_mean_branches = mean(mean_branch_angle, na.rm = TRUE),
    se_mean_branches = sd(mean_branch_angle, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

final_angle_CL_half <- tiller_angle_data_CL_half %>%
  filter(species_name == "cereal", time == max(time)) %>%
  pull(m_mean_branches) %>%
  round(2) %>%
  sprintf("%.2f", .)

plot_tiller_angles_CL_half <- ggplot() +
  geom_line(data = filter(tiller_angle_data_CL_half, species_name == "cereal"), aes(x = time, y = m_mean_branches), linewidth = 1.0) +
  geom_ribbon(data = filter(tiller_angle_data_CL_half, species_name == "cereal"), aes(x = time, ymin = m_mean_branches - se_mean_branches, ymax = m_mean_branches + se_mean_branches), alpha = 0.2) +
  theme_classic(base_size = 25) +
  labs(x = "Time (days)", y = "Tiller angle (\u00B0)") +
  annotate("segment", x = 115, xend = 119, y = as.numeric(final_angle_CL_half) + 8.0, yend = as.numeric(final_angle_CL_half), linewidth = 1.0,
           arrow = arrow(length = unit(0.3, "cm")), color = "black") +
  annotate("text", x = 115, y = as.numeric(final_angle_CL_half) + 16.0, hjust = 0.5, label = final_angle_CL_half, color = "black", size = 6) +
  ylim(c(-5.0, 90.0))

# --- SLA ---
sla_data_CL_half <- simulation_data_intercrop_half %>%
  dplyr::select(time, time_tc, age_dd, species_name, mean_LMA) %>%
  filter(mean_LMA > 0.001) %>%
  mutate(SLA = 1 / mean_LMA) %>%
  group_by(time, species_name) %>%
  summarise(
    mean_sla = mean(SLA, na.rm = TRUE),
    se_sla = sd(SLA, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

final_sla_CL_half <- sla_data_CL_half %>%
  filter(species_name == "cereal", time == max(time)) %>%
  pull(mean_sla) %>%
  round(6) %>%
  sprintf("%.6f", .)

arrow_y_CL_half <- as.numeric(final_sla_CL_half) - 0.030
text_y_CL_half <- arrow_y_CL_half - 0.035

plot_sla_CL_half <- ggplot() +
  geom_line(data = filter(sla_data_CL_half, species_name == "cereal"), aes(x = time, y = mean_sla), linewidth = 1.0) +
  geom_ribbon(data = filter(sla_data_CL_half, species_name == "cereal"), aes(x = time, ymin = mean_sla - se_sla, ymax = mean_sla + se_sla), alpha = 0.2) +
  theme_classic(base_size = 25) +
  ylim(c(0.0, 0.30)) +
  labs(x = "Time (days)", y = bquote("SLA (cm"^2*" mg"^-1*")")) +
  annotate("segment", x = 115, xend = 119, y = arrow_y_CL_half, yend = as.numeric(final_sla_CL_half), linewidth = 1.0,
           arrow = arrow(length = unit(0.3, "cm")), color = "black") +
  annotate("text", x = 115, y = text_y_CL_half, hjust = 0.5, label = round(as.numeric(final_sla_CL_half), 3), color = "black", size = 6)

# --- SIL ---
sil_data_CL_half <- simulation_data_intercrop_half %>%
  dplyr::select(time, time_tc, age_dd, species_name, mean_SIL) %>%
  group_by(time, species_name) %>%
  summarise(
    mean_sil = mean(mean_SIL, na.rm = TRUE),
    se_sil = sd(mean_SIL, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

final_sil_CL_half <- sil_data_CL_half %>%
  filter(species_name == "cereal", time == max(time)) %>%
  pull(mean_sil) %>%
  round(3) %>%
  sprintf("%.3f", .)

plot_sil_CL_half <- ggplot() +
  geom_line(data = filter(sil_data_CL_half, species_name == "cereal"), aes(x = time, y = mean_sil), linewidth = 1.0) +
  geom_ribbon(data = filter(sil_data_CL_half, species_name == "cereal"), aes(x = time, ymin = mean_sil - se_sil, ymax = mean_sil + se_sil), alpha = 0.2) +
  theme_classic(base_size = 25) +
  labs(x = "Time (days)", y = bquote("SIL (mm mg"^-1*")")) +
  annotate("segment", x = 115, xend = 119, y = 0.1*3.4, yend = as.numeric(final_sil_CL_half), linewidth = 1.0,
           arrow = arrow(length = unit(0.3, "cm")), color = "black") +
  annotate("text", x = 115, y = 0.09*3.4, hjust = 0.5, label = as.character(as.numeric(final_sil_CL_half)), color = "black", size = 6) +
  ylim(c(0.00, 0.5))

# --- Combined plot: C_W and intercrop_half ---
plot_traits_combined_CW_CLhalf <-
  plot_tillers_CW + theme(axis.text.x = element_blank()) +
  plot_tillers_CL_half + theme(axis.text.x = element_blank()) +
  plot_tiller_angles_CW + theme(axis.text.x = element_blank()) +
  plot_tiller_angles_CL_half + theme(axis.text.x = element_blank()) +
  plot_sla_CW + ylim(c(0.0, 0.35)) + xlim(c(0, 125)) + theme(axis.text.x = element_blank()) +
  plot_sla_CL_half + ylim(c(0.0, 0.35)) + xlim(c(0, 125)) + theme(axis.text.x = element_blank()) +
  plot_sil_CW +
  plot_sil_CL_half +
  plot_layout(ncol = 2, axis_titles = "collect") +
  plot_annotation(tag_levels = "a")

png("figures/model_traits_plastic/plot_traits_combined_CW_CLhalf.png", units = "px", width = 5900, height = 11200, res = 600)
plot_traits_combined_CW_CLhalf
dev.off()
