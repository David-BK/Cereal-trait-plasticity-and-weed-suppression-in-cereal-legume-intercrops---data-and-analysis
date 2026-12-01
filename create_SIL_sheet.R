# ============================================================================
# create_SIL_sheet.R
#
# Derives specific internode length (SIL) data for both triticale (Crop == 1)
# and faba bean (Crop == 2) from the InternodeBiomass and InternodeDimensions
# sheets in data_traits_2023.xlsx, reproducing the derivation already used for
# model calibration in Calibrations.R (corrected Time remapping for
# InternodeBiomass, mm -> cm conversion for InternodeDimensions Length,
# SIL = Length / (Biomass * 1000)).
#
# The SpecificInternodeLength sheet already exists in data_traits_2023.xlsx
# and is read directly by Validation.R; this script exists to document/
# reproduce how that sheet was derived, and writes its own independent
# SIL_2023_derived.csv (rather than writing back into the xlsx workbook) so
# it can be cross-checked against the existing sheet.
# ============================================================================

rm(list = ls())

library(tidyverse)
library(readxl)

setwd(".")

sowingDate2023 <- as.Date("2023-03-02")

tempData2023 <- read_delim("TempData2023.txt") %>%
  mutate(Time = as.integer(as.Date(Date) - sowingDate2023))

cumulativeTemp2023 <- ((tempData2023$TMin + tempData2023$TMax) / 2)
cumulativeTemp2023[which(cumulativeTemp2023 < 0.0)] <- 0
cumulativeTemp2023 <- cumsum(cumulativeTemp2023)

tempData2023 <- tempData2023 %>%
  mutate(CumulTemp = cumulativeTemp2023)


# === Internode biomass (corrected time mapping, per-plant average) ===
# The raw InternodeBiomass sheet pools biomass over 3 destructively-sampled
# plants per plot/timepoint (see manuscript Methods 2.2), hence /3 below.
# A handful of timepoints were recorded under a slightly offset Time value
# in the raw sheet; this remapping aligns them with the correct sampling
# dates (matches Calibrations.R).

dataInternodeBiomass2023 <- read_xlsx("data_traits_2023.xlsx", sheet = "InternodeBiomass", range = "A1:G875", col_names = TRUE) %>%
  mutate(
    Time = case_when(
      Time == 242.85 ~ 308.10,
      Time == 315.85 ~ 363.35,
      Time == 374.30 ~ 436.00,
      Time == 452.95 ~ 501.25,
      TRUE ~ Time
    ),
    Biomass = as.numeric(Biomass) / 3
  ) %>%
  group_by(Plot, Treatment, Block, Crop, Time, InternodeNo) %>%
  summarise(Biomass = mean(Biomass, na.rm = TRUE), .groups = "drop") %>%
  mutate(InternodeNo = as.factor(InternodeNo))


# === Internode dimensions ===

dataInternodeLength2023 <- read_xlsx("data_traits_2023.xlsx", sheet = "InternodeDimensions", range = "A1:M2327", col_names = TRUE) %>%
  dplyr::select(Plot, Treatment, Block, Crop, DAS, InternodeNo, Length) %>%
  mutate(Time = tempData2023$CumulTemp[match(DAS, tempData2023$Time)]) %>%
  mutate(Length = Length / 10) %>%
  group_by(Plot, Treatment, Block, Crop, Time, InternodeNo) %>%
  summarise(Length = mean(Length, na.rm = TRUE), .groups = "drop") %>%
  mutate(InternodeNo = as.factor(InternodeNo))


# === Combine and compute SIL (both crops) ===

data_SIL_2023 <- full_join(
  dataInternodeBiomass2023,
  dataInternodeLength2023,
  by = c("Plot", "Treatment", "Block", "Crop", "Time", "InternodeNo")
) %>%
  na.omit() %>%
  mutate(
    SpecificInternodeLength = Length / (Biomass * 1000),
    InternodeNo = as.integer(as.character(InternodeNo))
  ) %>%
  dplyr::select(Plot, Treatment, Block, Crop, Time, InternodeNo, Biomass, Length, SpecificInternodeLength) %>%
  arrange(Crop, Plot, Time, InternodeNo)

write_csv(data_SIL_2023, "SIL_2023_derived.csv")
