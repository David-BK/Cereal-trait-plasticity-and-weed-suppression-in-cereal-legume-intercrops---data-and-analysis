# =============================================================================
# FieldAnalysis.R
#
# Statistical analyses of field experiment data for cereal trait plasticity
# in cereal-legume intercropping systems. Loads experimental data from 2022,
# 2023, and 2024 field trials, performs mixed-effects modelling with compact
# letter displays, and generates publication-ready bar plots for:
#   - Tiller number (all years combined)
#   - Tiller angle (all years combined)
#   - Specific leaf area (2023, separate leaf ranks)
#   - Specific internode length (2023, separate internode ranks 1-3)
# =============================================================================

rm(list = ls())

library(tidyverse)
library(ggplot2)
library(readxl)
library(RColorBrewer)
library(lme4)
library(car)
library(emmeans)
library(purrr)
library(multcomp)
library(Hmisc)
library(patchwork)
library(lmerTest)

# Set working directory
setwd(".")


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
                 "Intercrop" = colour_vector[3],
                 "Sole cereal" = colour_vector[1],
                 "Sole crop" = colour_vector[1],
                 "Intercrop with pea" = colour_vector[3],
                 "Intercrop with lupine" = colour_vector[4],
                 "Intercrop with faba" = colour_vector[5],
                 "T" = colour_vector[1],
                 "F" = colour_vector[2],
                 "1T:1F" = colour_vector[3],
                 "1T:3F" = colour_vector[4],
                 "3T:1F" = colour_vector[5],
                 "1T:1F-M" = colour_vector[6],
                 "T+" = colour_vector[7],
                 "F+" = colour_vector[8],
                 "3T:1F-Middle" = colour_vector[5],
                 "3T:1F-Edge" = "grey",
                 "1T:3F-Middle" = colour_vector[4],
                 "1T:3F-Edge" = "#bebebe73",
                 "1T:1F-375" = "blue3",
                 "1T:1F-M-375" = "green3",
                 "T-375" = "#cc5a5a",
                 "F-375" = "cyan")


# === Helper Functions ===

calc_variable_cld <- function(data, response_var) {
  response_var <- rlang::ensym(response_var)  # Capture the variable as a symbol

  # Fit initial model
  mod <- lmer(as.formula(paste0(rlang::as_string(response_var), " ~ Treatment + (1|Block)")), data = data)

  # Check assumptions
  residuals_mod <- residuals(mod)
  non_normal <- shapiro.test(residuals_mod)$p.value < 0.05
  unequal_variance <- leveneTest(as.formula(paste0(rlang::as_string(response_var), " ~ Treatment")), data = data)$`Pr(>F)`[1] < 0.05

  new_data <- data

  # Box-Cox transformation if needed
  if(non_normal | unequal_variance){
    y <- data[[rlang::as_string(response_var)]]
    bc <- boxcox(y ~ data$Treatment, lambda = seq(-5, 5, 1/10))
    lambda <- bc$x[which.max(bc$y)]

    if(lambda > -0.3 & lambda < 0.3){
      new_data[[rlang::as_string(response_var)]] <- log(y)
    } else {
      new_data[[rlang::as_string(response_var)]] <- y^lambda
    }

    mod <- lmer(as.formula(paste0(rlang::as_string(response_var), " ~ Treatment + (1|Block)")), data = new_data)

    residuals_mod <- residuals(mod)
    non_normal <- shapiro.test(residuals_mod)$p.value < 0.05
    unequal_variance <- leveneTest(as.formula(paste0(rlang::as_string(response_var), " ~ Treatment")), data = new_data)$`Pr(>F)`[1] < 0.05

    if(non_normal | unequal_variance){
      cat("Cannot guarantee normal distribution and/or equal variances. Please manually check for these assumptions.\n")
    }
  }

  anova_result <- anova(mod)
  p_value <- anova_result$`Pr(>F)`[1]

  cat("p-value =", p_value, "\n")
  # emmeans + compact letter display
  ph <- emmeans(mod, list(pairwise ~ Treatment), adjust = "tukey")
  cld_result <- cld(ph$emmeans, Letters = letters, decreasing = FALSE)

  return(tibble(
    Treatment = cld_result$Treatment,
    Letters = cld_result$.group
  ))
}


# === Constants and Sowing Dates ===

sowing_date_2022 <- as.Date("2022-04-19")
sowing_date_2023 <- as.Date("2023-03-02")
sowing_date_2024 <- as.Date("2024-04-12")


# === Temperature Data ===

temp_data_2022 <- read_delim("TempData2022.txt") %>%
  mutate(Time = as.integer(as.Date(Date) - sowing_date_2022))

cumulative_temp_2022 <- ((temp_data_2022$TMin + temp_data_2022$TMax) / 2)
cumulative_temp_2022[which(cumulative_temp_2022 < 0.0)] <- 0
cumulative_temp_2022 <- cumsum(cumulative_temp_2022)

temp_data_2022 <- temp_data_2022 %>%
  mutate(CumulTemp = cumulative_temp_2022)

temp_data_2023 <- read_delim("TempData2023.txt") %>%
  mutate(Time = as.integer(as.Date(Date) - sowing_date_2023))

cumulative_temp_2023 <- ((temp_data_2023$TMin + temp_data_2023$TMax) / 2)
cumulative_temp_2023[which(cumulative_temp_2023 < 0.0)] <- 0
cumulative_temp_2023 <- cumsum(cumulative_temp_2023)

temp_data_2023 <- temp_data_2023 %>%
  mutate(CumulTemp = cumulative_temp_2023)

temp_data_2024 <- read_delim("TempData2024.txt") %>%
  mutate(Time = as.integer(as.Date(Date) - sowing_date_2024))

cumulative_temp_2024 <- ((temp_data_2024$TMin + temp_data_2024$TMax) / 2)
cumulative_temp_2024[which(cumulative_temp_2024 < 0.0)] <- 0
cumulative_temp_2024 <- cumsum(cumulative_temp_2024)

temp_data_2024 <- temp_data_2024 %>%
  mutate(CumulTemp = cumulative_temp_2024)


# === Seeding Rates and Emergence (2022) ===

seeding_rate_2022 <- c(
  "Barley" = 288,
  "Rye" = 424,
  "Triticale" = 296,
  "Wheat" = 320,
  "Pea" = 80,
  "Lupine" = 55,
  "Faba" = 24
)

data_emergence_2022 <- read_xlsx("data_traits_2022.xlsx", sheet = "Emergence", range = "A1:Q837", col_names = TRUE) %>%
  mutate(DAS = as.integer(as.Date(Date) - sowing_date_2022)) %>%
  filter(DAS == 17) %>%
  dplyr::select(Treatment, Block, DAS, NSeedlingsCereal1, NSeedlingsCereal2) %>%
  mutate(Treatment = gsub("SC ", "", gsub(" \\+ ", "-", Treatment))) %>%
  mutate(
    Treatment2 = sapply(strsplit(as.character(Treatment), "-"), `[`, 1),
    ProportionEmerged = case_when(
      grepl("-", Treatment) ~ 2 * ((NSeedlingsCereal1 + NSeedlingsCereal2) / 2) / (seeding_rate_2022[Treatment2] / 4),
      TRUE ~ ((NSeedlingsCereal1 + NSeedlingsCereal2) / 2) / (seeding_rate_2022[Treatment] / 4)
    )
  ) %>%
  filter(!Treatment %in% c("Faba", "Lupine", "Pea"))

data_emergence_2022_mean <- data_emergence_2022 %>%
  group_by(Treatment) %>%
  summarise(
    ProportionEmergedMean = mean(ProportionEmerged, na.rm = TRUE),
    ProportionEmergedSE = sd(ProportionEmerged, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )


# === Seeding rates, emergence and tiller conversion (2023, 2024) ===

# 2023 seed densities (seeds m-2; Supplementary Table S.1, thousand-seed weight 47.1 g)
seeding_rate_2023 <- 340        # 160 kg ha-1, standard density (T and all intercrops)
seeding_rate_2023_high <- 510   # 240 kg ha-1, T+ (1.5 x standard)
emergence_2023 <- 0.91

seeding_rate_2024 <- 373
emergence_2024 <- 0.89

# Shoots counted on 30 cm of cereal row -> tillers per plant.
#   rows per m2       = 100 / row distance (cm)
#   plants per 30 cm  = seeds m-2 x emergence / rows per m2 x 0.30
#                       x 0.5 in within-row mixed rows (1T:1F-M, 1T:1F-M-375:
#                       cereal and faba bean alternate within the row)
#   tillers per plant = shoots per 30 cm / plants per 30 cm - 1
tillers_per_plant <- function(n30, seeds_m2, emergence, row_distance_cm = 12.5, mixed_row = FALSE) {
  rows_per_m2 <- 100 / row_distance_cm
  plants_per_30cm <- seeds_m2 * emergence / rows_per_m2 * 0.30 * ifelse(mixed_row, 0.5, 1.0)
  n30 / plants_per_30cm - 1
}


# === Treatment Name Mapping ===

treatment_name_map <- c(
  "Barley" = "B", "Rye" = "R", "Triticale" = "T", "Wheat" = "W",
  "Pea" = "P", "Lupine" = "L", "Faba" = "F",
  "Barley-Pea" = "1B:1P", "Barley-Lupine" = "1B:1L", "Barley-Faba" = "1B:1F",
  "Rye-Pea" = "1R:1P", "Rye-Lupine" = "1R:1L", "Rye-Faba" = "1R:1F",
  "Triticale-Pea" = "1T:1P", "Triticale-Lupine" = "1T:1L", "Triticale-Faba" = "1T:1F",
  "Wheat-Pea" = "1W:1P", "Wheat-Lupine" = "1W:1L", "Wheat-Faba" = "1W:1F"
)

treatment_levels_2022 <- c(
  "B", "1B:1P", "1B:1L", "1B:1F",
  "R", "1R:1P", "1R:1L", "1R:1F",
  "T", "1T:1P", "1T:1L", "1T:1F",
  "W", "1W:1P", "1W:1L", "1W:1F"
)

rename_treatments_2022 <- function(df) {
  df %>% mutate(Treatment = case_match(
    as.character(Treatment),
    "Barley" ~ "B", "Rye" ~ "R", "Triticale" ~ "T", "Wheat" ~ "W",
    "Pea" ~ "P", "Lupine" ~ "L", "Faba" ~ "F",
    "Barley-Pea" ~ "1B:1P", "Barley-Lupine" ~ "1B:1L", "Barley-Faba" ~ "1B:1F",
    "Rye-Pea" ~ "1R:1P", "Rye-Lupine" ~ "1R:1L", "Rye-Faba" ~ "1R:1F",
    "Triticale-Pea" ~ "1T:1P", "Triticale-Lupine" ~ "1T:1L", "Triticale-Faba" ~ "1T:1F",
    "Wheat-Pea" ~ "1W:1P", "Wheat-Lupine" ~ "1W:1L", "Wheat-Faba" ~ "1W:1F",
    .default = as.character(Treatment)
  ))
}


# =============================================================================
# Tiller Number
# =============================================================================

# --- 2022 ---

data_tillers_2022 <- read_xlsx("data_traits_2022.xlsx", sheet = "Branching", range = "A1:H229", col_names = TRUE) %>%
  mutate(DAS = as.integer(as.Date(Date) - sowing_date_2022)) %>%
  dplyr::select(Plot, Treatment, Block, DAS, NTillersCereal1, NTillersCereal2) %>%
  pivot_longer(cols = starts_with("NTillers"),
               names_to = "Cereal",
               values_to = "Nstems") %>%
  mutate(
    Treatment = gsub("SC ", "", gsub(" \\+ ", "-", Treatment)),
    Time = temp_data_2022$CumulTemp[match(DAS, temp_data_2022$Time)],
    CerealSpecies = sapply(strsplit(as.character(Treatment), "-"), `[`, 1)
  ) %>%
  mutate(
    Nstems = as.numeric(Nstems),
    Treatment = factor(Treatment, levels = c("Barley", "Rye", "Triticale", "Wheat", "Faba", "Lupine", "Pea", "Barley-Faba", "Barley-Lupine", "Barley-Pea", "Rye-Faba", "Rye-Lupine", "Rye-Pea", "Triticale-Faba", "Triticale-Lupine", "Triticale-Pea", "Wheat-Faba", "Wheat-Lupine", "Wheat-Pea"))
    ) %>%
  dplyr::select(Treatment, Time, Block, CerealSpecies, Nstems) %>%
  left_join(data_emergence_2022_mean, by = "Treatment") %>%
  mutate(
    ProportionEmergedMean = pmin(ProportionEmergedMean, 1.0),
    NTillers = Nstems * (10/3) * 8 / (seeding_rate_2022[CerealSpecies] * ProportionEmergedMean) - 1
  ) %>%
 filter(Time == 555.15) %>%
  mutate(Cereal = str_extract(Treatment, "^[^-]+")) %>%
  filter(!is.na(NTillers)) %>%
  mutate(CropType = ifelse(grepl("-", Treatment), "Intercrop", "Sole cereal"))

data_tillers_2022_split <- split(data_tillers_2022, data_tillers_2022$Cereal)

data_tillers_2022_results <- map2_dfr(
  data_tillers_2022_split,
  names(data_tillers_2022_split),
  ~ mutate(calc_variable_cld(.x, "NTillers"), Cereal = .y)
) %>%
  mutate(Letters = gsub(" ", "", Letters)) %>%
  rename_treatments_2022()

data_tillers_2022_mean <- data_tillers_2022 %>%
  group_by(Treatment, CropType, Cereal) %>%
  summarise(
    NTillersMean = mean(NTillers, na.rm = TRUE),
    NTillersSE = sd(NTillers, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  ) %>%
  rename_treatments_2022() %>%
  mutate(Treatment = factor(Treatment, levels = treatment_levels_2022))

label_positions <- data_tillers_2022_mean %>%
  group_by(Cereal, Treatment) %>%
  summarise(y = NTillersMean + NTillersSE + 0.2, .groups = "drop") %>%
  left_join(data_tillers_2022_results, by = c("Cereal", "Treatment")) %>%
  mutate(Treatment = factor(Treatment, levels = treatment_levels_2022))

plot_tillers_2022 <- ggplot(data = data_tillers_2022_mean, aes(x = Treatment, y = NTillersMean, fill = CropType)) +
  geom_bar(stat = "identity", position = position_dodge(0.9)) +
  geom_errorbar(aes(ymin = NTillersMean - NTillersSE, ymax = NTillersMean + NTillersSE),
                width = 0.2, position = position_dodge(0.9)) +
  theme_classic(base_size = 25) +
  scale_fill_manual(values = model_colors, name = "Crop type") +
  ylim(c(0, 5.0)) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  geom_text(data = label_positions,
    inherit.aes = FALSE,
    aes(x = Treatment, y = y + 0.1, label = Letters),
    size = 6, vjust = 0) +
  labs(y = "Number of tillers", x = "") +
  geom_segment(
    data = data.frame(x = seq(4.5, 12.5, 4)),
    aes(x = x, xend = x, y = -Inf, yend = Inf),
    inherit.aes = FALSE, linetype = "dashed"
  )


# --- 2023 Spatial Pattern ---

data_tillers_2023SP <- read_xlsx("data_traits_2023.xlsx", sheet = "TilleringA", range = "A1:H1046", col_names = TRUE) %>%
  mutate(DAS = as.integer(as.Date(Date) - sowing_date_2023)) %>%
  filter(Weeds == "N") %>%
  mutate(Treatment = case_when(
    Treatment == "3T:1F" & RowType == "Middle" ~ "3T:1F-Middle",
    Treatment == "3T:1F" & RowType == "Adjacent" ~ "3T:1F-Edge",
    TRUE ~ Treatment
  )) %>%
  dplyr::select(Plot, Treatment, Block, DAS, Nshoots) %>%
  rename(Nstems = Nshoots) %>%
  mutate(Time = temp_data_2023$CumulTemp[match(DAS, temp_data_2023$Time)]) %>%
  mutate(
    Nstems = as.numeric(Nstems),
    Treatment = factor(Treatment, levels = c("T+", "T", "F+", "F", "1T:1F", "1T:1F-M", "1T:3F", "3T:1F-Middle", "3T:1F-Edge"))
    ) %>%
  dplyr::select(Treatment, Time, Block, Nstems) %>%
  mutate(NTillers = tillers_per_plant(
    Nstems,
    seeds_m2 = ifelse(Treatment == "T+", seeding_rate_2023_high, seeding_rate_2023),
    emergence = emergence_2023,
    row_distance_cm = 12.5,
    mixed_row = Treatment == "1T:1F-M")) %>%
 filter(Time == 884.95) %>%
  filter(!is.na(NTillers)) %>%
  mutate(CropType = ifelse(Treatment %in% c("T", "T+"), "Sole cereal", "Intercrop"))

# Statistics on shoots per plant (tillers + 1): single samples can have 0 or
# fewer tillers, and the Box-Cox transformation in calc_variable_cld needs
# positive values.
data_tillers_2023SP_results <- calc_variable_cld(data_tillers_2023SP %>% mutate(NShoots = NTillers + 1), "NShoots") %>%
  mutate(Letters = gsub(" ", "", Letters))

data_tillers_2023SP_mean <- data_tillers_2023SP %>%
  group_by(Treatment, CropType) %>%
  summarise(
    NTillersMean = mean(NTillers, na.rm = TRUE),
    NTillersSE = sd(NTillers, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  ) %>%
  mutate(Treatment = factor(Treatment, levels = c("T+", "T", "3T:1F-Middle", "3T:1F-Edge", "F+", "F", "1T:1F", "1T:1F-M", "1T:3F")))

label_positions <- data_tillers_2023SP_mean %>%
  group_by(Treatment) %>%
  summarise(y = NTillersMean + NTillersSE + 0.2, .groups = "drop") %>%
  left_join(data_tillers_2023SP_results, by = c("Treatment"))

plot_tillers_2023SP <- ggplot(data = data_tillers_2023SP_mean, aes(x = Treatment, y = NTillersMean, fill = CropType)) +
  geom_bar(stat = "identity", position = position_dodge(0.9)) +
  geom_errorbar(aes(ymin = NTillersMean - NTillersSE, ymax = NTillersMean + NTillersSE),
                width = 0.2, position = position_dodge(0.9)) +
  theme_classic(base_size = 25) +
  scale_fill_manual(values = model_colors, name = "Crop type") +
  ylim(c(0, 5.0)) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  geom_text(data = label_positions,
    inherit.aes = FALSE,
    aes(x = Treatment, y = y + 0.1, label = Letters),
    size = 6, vjust = 0) +
  labs(y = "Number of tillers", x = "")


# --- 2023 Row Distance ---

data_tillers_2023RD <- read_xlsx("data_traits_2023.xlsx", sheet = "TilleringB", range = "A1:H309", col_names = TRUE) %>%
  mutate(DAS = as.integer(as.Date(Date) - sowing_date_2023)) %>%
  dplyr::select(Plot, Treatment, Block, DAS, NShoots1, NShoots2, NShoots3) %>%
  pivot_longer(cols = starts_with("NShoots"),
               names_to = "Cereal",
               values_to = "Nstems") %>%
  mutate(Time = temp_data_2023$CumulTemp[match(DAS, temp_data_2023$Time)]) %>%
  filter(!Treatment %in% c("T-25", "F-25", "1T:1F-25")) %>%
  mutate(
    Nstems = as.numeric(Nstems),
    Treatment = factor(Treatment, levels = c("T",  "F", "1T:1F", "1T:1F-M", "T-375", "F-375", "1T:1F-375", "1T:1F-M-375"))
    ) %>%
  dplyr::select(Treatment, Time, Block, Nstems) %>%
  mutate(NTillers = tillers_per_plant(
    Nstems,
    seeds_m2 = seeding_rate_2023,
    emergence = emergence_2023,
    row_distance_cm = ifelse(grepl("375", as.character(Treatment)), 37.5, 12.5),
    mixed_row = Treatment %in% c("1T:1F-M", "1T:1F-M-375"))) %>%
 filter(Time == 780.25) %>%
  filter(!is.na(NTillers)) %>%
  mutate(CropType = ifelse(Treatment %in% c("T", "T-375"), "Sole cereal", "Intercrop")) %>%
  mutate(RowTreatment = ifelse(grepl("375", Treatment), "37.5 cm RD", "12.5 cm RD"))

data_tillers_2023RD_results <- calc_variable_cld(data_tillers_2023RD %>% mutate(NShoots = NTillers + 1), "NShoots") %>%
  mutate(Letters = gsub(" ", "", Letters))

data_tillers_2023RD_mean <- data_tillers_2023RD %>%
  group_by(Treatment, CropType) %>%
  summarise(
    NTillersMean = mean(NTillers, na.rm = TRUE),
    NTillersSE = sd(NTillers, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

label_positions <- data_tillers_2023RD_mean %>%
  group_by(Treatment) %>%
  summarise(y = NTillersMean + NTillersSE + 0.2, .groups = "drop") %>%
  left_join(data_tillers_2023RD_results, by = c("Treatment"))

plot_tillers_2023RD <- ggplot(data = data_tillers_2023RD_mean, aes(x = Treatment, y = NTillersMean, fill = CropType)) +
  geom_bar(stat = "identity", position = position_dodge(0.9)) +
  geom_errorbar(aes(ymin = NTillersMean - NTillersSE, ymax = NTillersMean + NTillersSE),
                width = 0.2, position = position_dodge(0.9)) +
  theme_classic(base_size = 25) +
  scale_fill_manual(values = model_colors, name = "Crop type") +
  ylim(c(0, 5.0)) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  geom_text(data = label_positions,
    inherit.aes = FALSE,
    aes(x = Treatment, y = y + 0.1, label = Letters),
    size = 6, vjust = 0) +
  labs(y = "Number of tillers", x = "")


# --- 2024 ---

data_tillers_2024 <- read_xlsx("data_traits_2024.xlsx", sheet = "Branching", range = "A1:G91", col_names = TRUE) %>%
  mutate(DAS = as.integer(as.Date(Date) - sowing_date_2024)) %>%
  dplyr::select(Plot, Treatment, Block, DAS, NTillersCereal1, NTillersCereal2, NTillersCereal3) %>%
  pivot_longer(cols = starts_with("NTillersCereal"),
               names_to = "Cereal",
               values_to = "Nstems") %>%
  mutate(Time = temp_data_2024$CumulTemp[match(DAS, temp_data_2024$Time)]) %>%
  mutate(
    Nstems = as.numeric(Nstems),
    Treatment = factor(Treatment, levels = c("T", "T+", "F", "F+", "1T:1F", "1T:1F-M", "1T:3F", "3T:1F"))
    ) %>%
  dplyr::select(Treatment, Time, Block, Nstems) %>%
  mutate(NTillers = tillers_per_plant(
    Nstems,
    seeds_m2 = seeding_rate_2024,
    emergence = emergence_2024,
    row_distance_cm = 12.5)) %>%
 filter(Time == 827.45) %>%
  filter(!is.na(NTillers)) %>%
  mutate(CropType = ifelse(Treatment %in% c("T"), "Sole cereal", "Intercrop"))

data_tillers_2024_results <- calc_variable_cld(data_tillers_2024 %>% mutate(NShoots = NTillers + 1), "NShoots") %>%
  mutate(Letters = gsub(" ", "", Letters))

data_tillers_2024_mean <- data_tillers_2024 %>%
  group_by(Treatment, CropType) %>%
  summarise(
    NTillersMean = mean(NTillers, na.rm = TRUE),
    NTillersSE = sd(NTillers, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

label_positions <- data_tillers_2024_mean %>%
  group_by(Treatment) %>%
  summarise(y = NTillersMean + NTillersSE + 0.2, .groups = "drop") %>%
  left_join(data_tillers_2024_results, by = c("Treatment"))

plot_tillers_2024 <- ggplot(data = data_tillers_2024_mean, aes(x = Treatment, y = NTillersMean, fill = CropType)) +
  geom_bar(stat = "identity", position = position_dodge(0.9)) +
  geom_errorbar(aes(ymin = NTillersMean - NTillersSE, ymax = NTillersMean + NTillersSE),
                width = 0.2, position = position_dodge(0.9)) +
  theme_classic(base_size = 25) +
  scale_fill_manual(values = model_colors, name = "Crop type") +
  ylim(c(0, 5.0)) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  geom_text(data = label_positions,
    inherit.aes = FALSE,
    aes(x = Treatment, y = y + 0.1, label = Letters),
    size = 6, vjust = 0) +
  labs(y = "Number of tillers", x = "")


# --- Combined Tiller Number Plot ---

plot_tillers <-
  plot_tillers_2022 +
  plot_tillers_2023SP + theme(axis.title.y = element_blank()) +
  plot_tillers_2023RD +
  plot_tillers_2024 + theme(axis.title.y = element_blank()) +
  plot_layout(ncol = 2, guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(legend.position = "bottom")


# =============================================================================
# Tiller Angle
# =============================================================================

# --- 2022 ---

data_tiller_angle_2022 <- read_xlsx("data_traits_2022.xlsx", sheet = "TillerAngle", range = "A1:M65", col_names = TRUE) %>%
  mutate(DAS = as.integer(as.Date(Date) - sowing_date_2022)) %>%
  dplyr::select(Plot, Treatment, Block, DAS, TillerAngle1, TillerAngle2, TillerAngle3, TillerAngle4, TillerAngle5, TillerAngle6, TillerAngle7, TillerAngle8) %>%
  pivot_longer(cols = starts_with("TillerAngle"),
               names_to = "Measurement",
               values_to = "TillerAngle") %>%
  mutate(
    Treatment = gsub("SC ", "", gsub("_", "-", Treatment)),
    Time = temp_data_2022$CumulTemp[match(DAS, temp_data_2022$Time)]) %>%
  filter(!Treatment %in% c("Faba", "Lupine", "Pea")) %>%
  mutate(
    TillerAngle = as.numeric(TillerAngle),
    Treatment = factor(Treatment, levels = c("Barley", "Rye", "Triticale", "Wheat", "Barley-Faba", "Barley-Lupine", "Barley-Pea", "Rye-Faba", "Rye-Lupine", "Rye-Pea", "Triticale-Faba", "Triticale-Lupine", "Triticale-Pea", "Wheat-Faba", "Wheat-Lupine", "Wheat-Pea"))
    ) %>%
  dplyr::select(Treatment, Time, Block, TillerAngle) %>%
  mutate(Cereal = str_extract(Treatment, "^[^-]+")) %>%
  filter(!is.na(TillerAngle)) %>%
  mutate(CropType = ifelse(grepl("-", Treatment), "Intercrop", "Sole cereal"))

data_tiller_angle_2022_split <- split(data_tiller_angle_2022, data_tiller_angle_2022$Cereal)

data_tiller_angle_2022_results <- map2_dfr(
  data_tiller_angle_2022_split,
  names(data_tiller_angle_2022_split),
  ~ mutate(calc_variable_cld(.x, "TillerAngle"), Cereal = .y)
) %>%
  mutate(Letters = gsub(" ", "", Letters)) %>%
  rename_treatments_2022()

data_tiller_angle_2022_mean <- data_tiller_angle_2022 %>%
  group_by(Treatment, CropType, Cereal) %>%
  summarise(
    TillerAngleMean = mean(TillerAngle, na.rm = TRUE),
    TillerAngleSE = sd(TillerAngle, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  ) %>%
  rename_treatments_2022() %>%
  mutate(Treatment = factor(Treatment, levels = treatment_levels_2022))

label_positions <- data_tiller_angle_2022_mean %>%
  group_by(Cereal, Treatment) %>%
  summarise(y = TillerAngleMean + TillerAngleSE + 2, .groups = "drop") %>%
  left_join(data_tiller_angle_2022_results, by = c("Cereal", "Treatment"))

plot_tiller_angle_2022 <- ggplot(data = data_tiller_angle_2022_mean, aes(x = Treatment, y = TillerAngleMean, fill = CropType)) +
  geom_bar(stat = "identity", position = position_dodge(0.9)) +
  geom_errorbar(aes(ymin = TillerAngleMean - TillerAngleSE, ymax = TillerAngleMean + TillerAngleSE),
                width = 0.2, position = position_dodge(0.9)) +
  theme_classic(base_size = 25) +
  scale_fill_manual(values = model_colors, name = "Crop type") +
  ylim(c(0, 30)) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  geom_text(data = label_positions,
    inherit.aes = FALSE,
    aes(x = Treatment, y = y + 0.1, label = Letters),
    size = 6, vjust = 0) +
  labs(y = "Tiller angle (°)", x = "") +
  geom_segment(
    data = data.frame(x = seq(4.5, 12.5, 4)),
    aes(x = x, xend = x, y = -Inf, yend = Inf),
    inherit.aes = FALSE, linetype = "dashed"
  )


# --- 2023 Spatial Pattern ---

data_tiller_angle_2023SP <- read_xlsx("data_traits_2023.xlsx", sheet = "TillerAngleA", range = "A1:G421", col_names = TRUE) %>%
  dplyr::select(Plot, Treatment, RowType, Block, Angle) %>%
  rename(TillerAngle = Angle) %>%
  mutate(Treatment = case_when(
    Treatment == "3T:1F" & RowType == "Middle" ~ "3T:1F-Middle",
    Treatment == "3T:1F" & RowType == "Adjacent" ~ "3T:1F-Edge",
    TRUE ~ Treatment
  )) %>%
  mutate(
    TillerAngle = as.numeric(TillerAngle),
    Treatment = factor(Treatment, levels = c("T", "T+", "F", "F+", "3T:1F-Middle", "3T:1F-Edge", "1T:1F", "1T:1F-M", "1T:3F"))
    ) %>%
  dplyr::select(Treatment, Block, TillerAngle) %>%
  filter(!is.na(TillerAngle)) %>%
  mutate(CropType = ifelse(Treatment %in% c("T", "T+"), "Sole cereal", "Intercrop"))

data_tiller_angle_2023SP_results <- calc_variable_cld(data_tiller_angle_2023SP, "TillerAngle") %>%
  mutate(Letters = gsub(" ", "", Letters))

data_tiller_angle_2023SP_mean <- data_tiller_angle_2023SP %>%
  group_by(Treatment, CropType) %>%
  summarise(
    TillerAngleMean = mean(TillerAngle, na.rm = TRUE),
    TillerAngleSE = sd(TillerAngle, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

label_positions <- data_tiller_angle_2023SP_mean %>%
  group_by(Treatment) %>%
  summarise(y = TillerAngleMean + TillerAngleSE + 2, .groups = "drop") %>%
  left_join(data_tiller_angle_2023SP_results, by = c("Treatment"))

plot_tiller_angle_2023SP <- ggplot(data = data_tiller_angle_2023SP_mean, aes(x = Treatment, y = TillerAngleMean, fill = CropType)) +
  geom_bar(stat = "identity", position = position_dodge(0.9)) +
  geom_errorbar(aes(ymin = TillerAngleMean - TillerAngleSE, ymax = TillerAngleMean + TillerAngleSE),
                width = 0.2, position = position_dodge(0.9)) +
  theme_classic(base_size = 25) +
  scale_fill_manual(values = model_colors, name = "Crop type") +
  ylim(c(0, 30)) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  geom_text(data = label_positions,
    inherit.aes = FALSE,
    aes(x = Treatment, y = y + 0.1, label = Letters),
    size = 6, vjust = 0) +
  labs(y = "Tiller angle (°)", x = "")


# --- 2023 Row Distance ---

data_tiller_angle_2023RD <- read_xlsx("data_traits_2023.xlsx", sheet = "TillerAngleB", range = "A1:I45", col_names = TRUE) %>%
  dplyr::select(Plot, Treatment, Block, Angle1, Angle2, Angle3, Angle4) %>%
  pivot_longer(cols = starts_with("Angle"),
               names_to = "Measurement",
               values_to = "TillerAngle") %>%
  filter(!Treatment %in% c("T-25", "F-25", "1T:1F-25")) %>%
  mutate(
    TillerAngle = as.numeric(TillerAngle),
    Treatment = factor(Treatment, levels = c("T",  "F", "1T:1F", "1T:1F-M", "T-375", "F-375", "1T:1F-375", "1T:1F-M-375"))
    ) %>%
  dplyr::select(Treatment, Block, TillerAngle) %>%
  filter(!is.na(TillerAngle)) %>%
  mutate(CropType = ifelse(Treatment %in% c("T", "T-375"), "Sole cereal", "Intercrop")) %>%
  mutate(RowTreatment = ifelse(grepl("375", Treatment), "37.5 cm RD", "12.5 cm RD")) %>%
  # TillerAngleB values are angles to the horizontal; 90 - value is the angle to the vertical
  mutate(TillerAngle = 90 - TillerAngle)

data_tiller_angle_2023RD_results <- calc_variable_cld(data_tiller_angle_2023RD, "TillerAngle") %>%
  mutate(Letters = gsub(" ", "", Letters))

data_tiller_angle_2023RD_mean <- data_tiller_angle_2023RD %>%
  group_by(Treatment, CropType) %>%
  summarise(
    TillerAngleMean = mean(TillerAngle, na.rm = TRUE),
    TillerAngleSE = sd(TillerAngle, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  ) %>%
  mutate(Treatment = factor(Treatment, levels = c("T",  "F", "1T:1F", "1T:1F-M", "T-375", "F-375", "1T:1F-375", "1T:1F-M-375")))

label_positions <- data_tiller_angle_2023RD_mean %>%
  group_by(Treatment) %>%
  summarise(y = TillerAngleMean + TillerAngleSE + 2, .groups = "drop") %>%
  left_join(data_tiller_angle_2023RD_results, by = c("Treatment"))

plot_tiller_angle_2023RD <- ggplot(data = data_tiller_angle_2023RD_mean, aes(x = Treatment, y = TillerAngleMean, fill = CropType)) +
  geom_bar(stat = "identity", position = position_dodge(0.9)) +
  geom_errorbar(aes(ymin = TillerAngleMean - TillerAngleSE, ymax = TillerAngleMean + TillerAngleSE),
                width = 0.2, position = position_dodge(0.9)) +
  theme_classic(base_size = 25) +
  scale_fill_manual(values = model_colors, name = "Crop type") +
  ylim(c(0, 30)) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  geom_text(data = label_positions,
    inherit.aes = FALSE,
    aes(x = Treatment, y = y + 0.1, label = Letters),
    size = 6, vjust = 0) +
  labs(y = "Tiller angle (°)", x = "")


# --- Combined Tiller Angle Plot ---

plot_tiller_angle <-
  plot_tiller_angle_2022 +
  plot_tiller_angle_2023SP + theme(axis.title.y = element_blank()) +
  plot_tiller_angle_2023RD +
  plot_layout(ncol = 2, guides = "collect") +
  plot_annotation(tag_levels = "a")


# =============================================================================
# Specific Leaf Area (2023 Only)
# =============================================================================

# --- 2023 Spatial Pattern (Combined Ranks) ---

data_leaves_2023SP <- read_xlsx("data_traits_2023.xlsx", sheet = "LeafMassArea", range = "A1:J1682", col_names = TRUE) %>%
  rename(Block = Replicate) %>%
  filter(Crop == "Triticale") %>%
  dplyr::select(Treatment, Block, DAS, LeafArea, Biomass, `Row Type`) %>%
  mutate(
    Treatment = ifelse(`Row Type` == "T5", "3T:1F-Edge", ifelse(`Row Type` == "T6", "3T:1F-Middle", Treatment)),
    Time = temp_data_2023$CumulTemp[match(DAS, temp_data_2023$Time)]
  ) %>%
  dplyr::select(-`Row Type`) %>%
  filter(!Treatment %in% c("F", "F+", "3T:1F")) %>%
  mutate(
    LeafArea = as.numeric(LeafArea),
    Biomass = as.numeric(Biomass) * 1000 # convert to mg
  ) %>%
  mutate(SLA = LeafArea / Biomass) %>%
  mutate(SLA = ifelse(SLA > 0.5 | SLA < 0.05, NA, SLA)) %>%
  na.omit() %>%
  mutate(
    CropType = ifelse(Treatment %in% c("T", "T+"), "Sole cereal", "Intercrop")
  )

# --- Statistical Test ---

mod_sla <- lmer(SLA ~ Treatment + (1 | Block), data = filter(data_leaves_2023SP, Time == 801.65))
shapiro.test(residuals(mod_sla))
leveneTest(SLA ~ Treatment, data = filter(data_leaves_2023SP, Time == 801.65))

mod_sla_anova <- Anova(mod_sla)
mod_sla_anova
mod_sla_pvalue <- mod_sla_anova$`Pr(>Chisq)`[1]

# --- SLA Bar Plot ---

data_leaves_2023SP_mean <- data_leaves_2023SP %>%
  group_by(Treatment, Time, CropType) %>%
  summarise(
    SLAMean = mean(SLA, na.rm = TRUE),
    SLASE = sd(SLA, na.rm = TRUE) / sqrt(n()),
    BiomassMean = mean(Biomass, na.rm = TRUE),
    BiomassSE = sd(Biomass, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  ) %>%
  mutate(Treatment = factor(Treatment, levels = c("T+", "T", "3T:1F-Middle", "3T:1F-Edge", "1T:1F", "1T:1F-M", "1T:3F")))

plot_sla_bar_2023SP <- ggplot(data = filter(data_leaves_2023SP_mean, Time == 801.65), aes(x = Treatment, y = SLAMean, fill = CropType)) +
  geom_bar(stat = "identity", position = position_dodge(0.9)) +
  geom_errorbar(aes(ymin = SLAMean - SLASE, ymax = SLAMean + SLASE), width = 0.2, position = position_dodge(0.9)) +
  theme_classic(base_size = 25) +
  labs(y = bquote("Specific leaf area"~(cm^2~mg^-1)), x = "") +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1),
    legend.position = "bottom"
  ) +
  scale_fill_manual(values = model_colors) +
  annotate("text", x = 4, y = 0.27, label = paste0("P = ", sprintf("%.3f", mod_sla_pvalue)), size = 8) +
  ylim(c(0, 0.3))


# =============================================================================
# Specific Internode Length (2023 Only)
# =============================================================================

# --- 2023 Spatial Pattern (Separate Internode Ranks 1-3) ---

data_internode_biomass_2023SP <- read_xlsx("data_traits_2023.xlsx", sheet = "InternodeBiomass", range = "A1:G875", col_names = TRUE) %>%
  dplyr::select(Treatment, Block, Crop, InternodeNo, Time, Biomass) %>%
  filter(Crop == 1) %>%
  dplyr::select(-Crop) %>%
  mutate(
    Treatment = ifelse(Treatment == "3T:1F-A", "3T:1F-Edge", ifelse(Treatment == "3T:1F-M", "3T:1F-Middle", Treatment))
  ) %>%
  filter(!Treatment %in% c("F", "F+", "3T:1F")) %>%
  mutate(Time = case_when(
    Time == 242.85 ~ 308.10,
    Time == 315.85 ~ 363.35,
    Time == 374.30 ~ 436.00,
    Time == 452.95 ~ 501.25,
    TRUE ~ Time)) %>%
  mutate(
    Biomass = as.numeric(Biomass) / 3 * 1000,
    InternodeNo = as.numeric(InternodeNo)
  ) %>%
  na.omit() %>%
  mutate(
    CropType = ifelse(Treatment %in% c("T", "T+"), "Sole cereal", "Intercrop")
  )

data_internode_dimensions_2023SP <- read_xlsx("data_traits_2023.xlsx", sheet = "InternodeDimensions", range = "A1:M2327", col_names = TRUE) %>%
  mutate(DAS = as.integer(as.Date(Date) - sowing_date_2023)) %>%
  dplyr::select(Treatment, Block, Reference, Crop, InternodeNo, DAS, Length, Diameter) %>%
  filter(Crop == 1) %>%
  mutate(
    Time = temp_data_2023$CumulTemp[match(DAS, temp_data_2023$Time)],
    Treatment = ifelse(Reference == "T5", "3T:1F-Edge", ifelse(Reference == "T6", "3T:1F-Middle", Treatment))
  ) %>%
  dplyr::select(-Crop, -Reference) %>%
  filter(!Treatment %in% c("F", "F+", "3T:1F")) %>%
  mutate(
    Length = as.numeric(Length),
    Diameter = as.numeric(Diameter),
    InternodeNo = as.numeric(InternodeNo)
  ) %>%
  na.omit() %>%
  mutate(
    CropType = ifelse(Treatment %in% c("T", "T+"), "Sole cereal", "Intercrop")
  )

data_internode_2023SP <- data_internode_biomass_2023SP %>%
  left_join(data_internode_dimensions_2023SP, by = c("Treatment", "Block", "CropType", "InternodeNo", "Time")) %>%
  mutate(SIL = Length / Biomass) %>%
  na.omit()

# --- Statistical Analysis per Internode ---

analyze_sil <- function(df) {
  internode <- unique(df$InternodeNo)

  bc <- boxcox(SIL ~ Treatment, data = df, lambda = seq(-5, 5, 0.1))
  lambda <- bc$x[which.max(bc$y)]
  df <- df %>% mutate(TSIL = SIL^lambda)

  mod <- lmer(TSIL ~ Treatment + (1 | Block), data = df)
  emms <- emmeans(mod, list(pairwise ~ Treatment), adjust = "tukey")
  cld_df <- cld(emms, Letters = letters) %>%
    as.data.frame() %>%
    mutate(InternodeNo = internode, Letters = gsub(" ", "", .group))

  return(cld_df)
}

cld_by_internode <- filter(data_internode_2023SP, Time == 801.65) %>%
  group_split(InternodeNo) %>%
  map_dfr(analyze_sil)

label_positions <- filter(data_internode_2023SP, Time == 801.65) %>%
  group_by(Treatment, InternodeNo) %>%
  summarise(y = max(SIL, na.rm = TRUE) + 0.05, .groups = "drop") %>%
  left_join(cld_by_internode, by = c("Treatment", "InternodeNo"))

data_internode_2023SP <- data_internode_2023SP %>%
  mutate(Treatment = factor(Treatment, levels = c("T", "T+", "1T:1F", "1T:1F-M", "1T:3F", "3T:1F-Middle", "3T:1F-Edge")))

# --- SIL Bar Plot with Separate Internode Ranks ---

data_internode_summary <- filter(data_internode_2023SP, Time == 801.65) %>%
  group_by(Treatment, CropType, InternodeNo) %>%
  summarise(
    mean_SIL = mean(SIL, na.rm = TRUE),
    se_SIL = sd(SIL, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

label_positions_updated <- label_positions %>%
  left_join(data_internode_summary, by = c("Treatment", "InternodeNo")) %>%
  mutate(y = mean_SIL + se_SIL + 0.05)

plot_sil_internode_no <- ggplot(data_internode_summary) +
  geom_bar(aes(x = Treatment, y = mean_SIL, fill = CropType), stat = "identity", position = position_dodge()) +
  geom_errorbar(aes(x = Treatment, ymin = mean_SIL - se_SIL, ymax = mean_SIL + se_SIL, group = CropType),
                position = position_dodge(width = 0.9), width = 0.25) +
  geom_text(data = label_positions_updated,
            aes(x = Treatment, y = y, label = Letters),
            size = 6, vjust = 0) +
  facet_wrap(~ InternodeNo, nrow = 1) +
  theme_classic(base_size = 25) +
  labs(y = bquote("Specific internode length"~(mm~mg^-1)), x = "") +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
    legend.position = "bottom"
  ) +
  scale_fill_manual(values = model_colors) +
  ylim(0, 1.0)


# =============================================================================
# Save Figures
# =============================================================================

dir.create("figures", showWarnings = FALSE)
dir.create("figures/cereal", showWarnings = FALSE)

png("figures/cereal/plot_cereal_tillers.png", units = "px", width = 4200, height = 3500, res = 300)
print(plot_tillers)
dev.off()

png("figures/cereal/plot_cereal_tiller_angle.png", units = "px", width = 4200, height = 3500, res = 300)
print(plot_tiller_angle)
dev.off()

png("figures/cereal/plot_cereal_sla_2023SP.png", units = "px", width = 4200, height = 3500, res = 300)
print(plot_sla_bar_2023SP)
dev.off()

png("figures/cereal/plot_cereal_sil_internode_no_2023SP.png", units = "px", width = 4200, height = 3500, res = 300)
print(plot_sil_internode_no)
dev.off()

# Tiller means, standard errors and letters per treatment (Fig. 2)
tiller_means <- bind_rows(
  data_tillers_2022_mean %>% mutate(Experiment = "2022") %>%
    left_join(data_tillers_2022_results, by = c("Cereal", "Treatment")),
  data_tillers_2023SP_mean %>% mutate(Experiment = "2023-SP") %>%
    left_join(data_tillers_2023SP_results, by = "Treatment"),
  data_tillers_2023RD_mean %>% mutate(Experiment = "2023-RD") %>%
    left_join(data_tillers_2023RD_results, by = "Treatment"),
  data_tillers_2024_mean %>% mutate(Experiment = "2024") %>%
    left_join(data_tillers_2024_results, by = "Treatment")
) %>%
  mutate(Treatment = as.character(Treatment)) %>%
  dplyr::select(Experiment, Cereal, Treatment, CropType, NTillersMean, NTillersSE, Letters)
write_csv(tiller_means, "figures/tiller_means.csv")
print(as.data.frame(tiller_means), digits = 3)
