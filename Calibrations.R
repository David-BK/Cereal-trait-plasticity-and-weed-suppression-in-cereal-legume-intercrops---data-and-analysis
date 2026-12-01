# ============================================================================
# Calibrations.R
#
# Calibration of model parameters for the cereal-legume intercropping FSPM.
# Derives species-specific parameters from 2022 and 2023 experimental data,
# including phyllochron, emergence timing, internode growth, specific internode
# length (SIL), leaf mass per area (LMA), branching, leaf geometry, fruit
# biomass, flowering time, and growth durations for triticale and faba bean.
# ============================================================================

rm(list = ls())

library(tidyverse)
library(ggplot2)
library(readxl)
library(lme4)
library(car)

# Set working directory
#setwd(".")

# === Constants and Sowing Dates ===

sowingDate2022 <- as.Date("2022-04-19")
sowingDate2023 <- as.Date("2023-03-02")
sowingDate2024 <- as.Date("2024-04-12")

baseTemperatureTriticale <- 2.0
baseTemperatureFaba <- 1.0


# === Temperature Data and Growing Degree Days ===

# --- 2023 temperature data ---
tempData2023 <- read_delim("TempData2023.txt") %>%
  mutate(Time = as.integer(as.Date(Date) - sowingDate2023))

cumulativeTemp2023 <- ((tempData2023$TMin + tempData2023$TMax) / 2)
cumulativeTemp2023[which(cumulativeTemp2023 < 0.0)] <- 0
cumulativeTemp2023 <- cumsum(cumulativeTemp2023)

GDDTriticale2023 <- ((tempData2023$TMin + tempData2023$TMax) / 2) - baseTemperatureTriticale
GDDTriticale2023[which(GDDTriticale2023 < 0)] = 0
GDDFaba2023 <- ((tempData2023$TMin + tempData2023$TMax) / 2) - baseTemperatureFaba
GDDFaba2023[which(GDDFaba2023 < 0)] = 0
cumulGDDTriticale2023 <- cumsum(GDDTriticale2023)
cumulGDDFaba2023 <- cumsum(GDDFaba2023)

tempData2023 <- tempData2023 %>%
  mutate(CumulTemp = cumulativeTemp2023,
         CumulGDDT = cumulGDDTriticale2023,
         CumulGDDF = cumulGDDFaba2023)

# --- 2022 temperature data ---
tempData2022 <- read_delim("TempData2022.txt") %>%
  mutate(Time = as.integer(as.Date(Date) - sowingDate2022))

cumulativeTemp2022 <- ((tempData2022$TMin + tempData2022$TMax) / 2)
cumulativeTemp2022[which(cumulativeTemp2022 < 0.0)] <- 0
cumulativeTemp2022 <- cumsum(cumulativeTemp2022)

tempData2022 <- tempData2022 %>%
  mutate(CumulTemp = cumulativeTemp2022)

# 2022 degree days with the species' base temperatures (for the germination delay)
tempData2022 <- tempData2022 %>%
  mutate(CumulGDDT = cumsum(pmax((TMin + TMax) / 2 - baseTemperatureTriticale, 0)),
         CumulGDDF = cumsum(pmax((TMin + TMax) / 2 - baseTemperatureFaba, 0)))


# === Phyllochron Estimation ===

dataNLeaves2023 <- read_xlsx("data_traits_2023.xlsx", sheet = "NLeaves", range = "A1:F491", col_names = TRUE) %>%
  mutate(DAS = as.Date(Date) - as.Date(sowingDate2023)) %>%
  mutate(Block = as.numeric(Block),
         NLeaves = as.numeric(Nleaves)) %>%
  mutate(Time = tempData2023$CumulTemp[match(DAS, tempData2023$Time)],
         GDDT = tempData2023$CumulGDDT[match(DAS, tempData2023$Time)],
         GDDF = tempData2023$CumulGDDF[match(DAS, tempData2023$Time)]) %>%
  dplyr::select(Treatment, Crop, Time, GDDT, GDDF, NLeaves)

# --- Triticale phyllochron ---
# Remove last timepoint (leaves senescing) and first timepoints (no appearance delay)
dataNLeaves2023T <- dataNLeaves2023 %>%
  filter(Crop == "Triticale" & Time < 800 & GDDT > unique(dataNLeaves2023$GDDT)[5]) %>%
  dplyr::select(-GDDF)

dataNLeaves2023TAgg <- as_tibble(aggregate(NLeaves ~ Treatment + GDDT, data = dataNLeaves2023T, FUN = function(x)mean(x, na.rm = TRUE)))

ggplot(data = dataNLeaves2023TAgg, aes(x = GDDT, y = NLeaves, col = Treatment)) +
  geom_point() +
  geom_line()

model <- lm(GDDT ~ NLeaves, data = dataNLeaves2023TAgg)
cerealPhyllochron <- summary(model)$coefficients[2,1]

# --- Faba bean phyllochron ---
dataNLeaves2023F <- dataNLeaves2023 %>%
  filter(Crop == "Faba Bean") %>%
  dplyr::select(-GDDT)

dataNLeaves2023FAgg <- as_tibble(aggregate(NLeaves ~ Treatment + GDDF, data = dataNLeaves2023F, FUN = function(x)mean(x, na.rm = TRUE)))

ggplot(data = dataNLeaves2023FAgg, aes(x = GDDF, y = NLeaves, col = Treatment)) +
  geom_point() +
  geom_line()

model <- lm(GDDF ~ NLeaves, data = dataNLeaves2023FAgg)
fabaPhyllochron <- summary(model)$coefficients[2,1]


# === Emergence ===

dataEmergence2022 <- read_xlsx("data_traits_2022.xlsx", sheet = "Emergence", range = "A1:R837", col_names = TRUE) %>%
  mutate(DAS = as.Date(Date) - as.Date(sowingDate2022)) %>%
  mutate(Time = tempData2022$CumulTemp[match(DAS, tempData2022$Time)],
         GDDT = tempData2022$CumulGDDT[match(DAS, tempData2022$Time)],
         GDDF = tempData2022$CumulGDDF[match(DAS, tempData2022$Time)]) %>%
  dplyr::select(Treatment, Time, GDDT, GDDF, AverageCereal, AverageLegume, ProportionCereal, ProportionLegume) %>%
  arrange(Time)

emergenceStartCereal <- filter(dataEmergence2022, ProportionCereal > 0 & grepl("Triticale", Treatment))$GDDT[1]
emergenceEndCereal <- filter(dataEmergence2022, ProportionCereal > 0.95 & grepl("Triticale", Treatment))$GDDT[1]

emergenceStartLegume <- filter(dataEmergence2022, ProportionLegume > 0 & grepl("Faba", Treatment))$GDDF[1]
emergenceEndLegume <- filter(dataEmergence2022, ProportionLegume > 0.95 & grepl("Faba", Treatment))$GDDF[1]

emergenceDelayCereal <- emergenceEndCereal - emergenceStartCereal
emergenceDelayLegume <- emergenceEndLegume - emergenceStartLegume


# === Internode Growth ===

# --- Internode biomass ---
dataInternodeBiomass2023 <- read_xlsx("data_traits_2023.xlsx", sheet = "InternodeBiomass", range = "A1:G875", col_names = TRUE) %>%
  dplyr::select(Plot, Treatment, Crop, Time, InternodeNo, Biomass) %>% 
  mutate(Biomass = as.numeric(Biomass))

dataInternodesBiomass2023Agg <- aggregate(Biomass ~ Time + InternodeNo + Crop, data = dataInternodeBiomass2023, FUN = function(x)mean(x, na.rm = TRUE))

ggplot(data = filter(dataInternodesBiomass2023Agg, Crop == 1), aes(x = Time, y = Biomass, col = InternodeNo)) +
  geom_line() +
  geom_point()

ggplot(data = filter(dataInternodesBiomass2023Agg, Crop == 2), aes(x = Time, y = Biomass, col = InternodeNo)) +
  geom_line() +
  geom_point()

# --- Internode dimensions ---
dataInternodeDimensions2023 <- read_xlsx("data_traits_2023.xlsx", sheet = "InternodeDimensions", range = "A1:M2327", col_names = TRUE) %>%
  mutate(Time = tempData2023$CumulTemp[match(DAS, tempData2023$Time)]) %>%
  dplyr::select(Plot, Treatment, Crop, Time, Plant, InternodeNo, Length, Diameter) %>%
  mutate(Length = as.numeric(Length),
         Diameter = as.numeric(Diameter),
         InternodeNo = as.character(InternodeNo),
         Crop = factor(Crop, levels = c(1, 2)))

dataInternodeDimensions2023Agg <- as_tibble(aggregate(Length ~ Time + InternodeNo + Crop, data = dataInternodeDimensions2023, FUN = function(x)mean(x, na.rm = TRUE)))

ggplot(data = filter(dataInternodeDimensions2023Agg, Crop == 1), aes(x = Time, y = Length, col = InternodeNo)) +
  geom_line() +
  geom_point()

ggplot(data = filter(dataInternodeDimensions2023Agg, Crop == 2), aes(x = Time, y = Length, col = InternodeNo)) +
  geom_line() +
  geom_point()

# --- Faba bean internode growth duration (logistic fit) ---
dataIntLegume3 <- filter(dataInternodeDimensions2023Agg, Crop == 2 & InternodeNo == 3)

logisticNormal <- function(par, x, z){
  mu <- par["d"] * (exp(par["r"]*(x - par["h"])))/(1 + exp(par["r"]*(x - par["h"])))
  nll <- -sum(dnorm(z, mean = mu, sd = par["sd"], log = TRUE))
  return(nll)
}
startPars <- c("r" = 0.02, "h" = 550, "d" = 100, "sd" = 1.0)
Opt <- optim(par = startPars, fn = logisticNormal, x = dataIntLegume3$Time, z = dataIntLegume3$Length,
             method = "Nelder-Mead",
             control = list(maxit = 1000))

ggplot() +
  geom_point(data = dataIntLegume3, aes(x = Time, y = Length)) +
  geom_function(fun = function(x)Opt$par["d"] * (exp(Opt$par["r"]*(x - Opt$par["h"])))/(1 + exp(Opt$par["r"]*(x - Opt$par["h"]))), col = "red") +
  geom_function(fun = function(x)startPars["d"] * (exp(startPars["r"]*(x - startPars["h"])))/(1 + exp(startPars["r"]*(x - startPars["h"]))))

x <- seq(0, max(dataIntLegume3$Time), length = 1000)
y <- Opt$par["d"] * (exp(Opt$par["r"]*(x - Opt$par["h"])))/(1 + exp(Opt$par["r"]*(x - Opt$par["h"])))

xStart <- max(x[which(y < 0.02 * max(y))]) # x value below which y is below 2% of max
xEnd <- min(x[which(y > 0.98 * max(y))]) # x value above which y is above 98% of max

# Faba bean internode growth duration
fabaIntGrowthDurationTC <- xEnd - xStart
idxStart <- which.min(abs(tempData2023$CumulTemp - xStart))
idxEnd <- which.min(abs(tempData2023$CumulTemp - xEnd))
fabaIntGrowthDuration <- tempData2023$CumulGDDF[idxEnd] - tempData2023$CumulGDDF[idxStart]


# === Branching ===

dataLegumeBranching2023 <- read_xlsx("data_traits_2023.xlsx", sheet = "Branching", range = "A1:H901", col_names = TRUE) %>%
  mutate(DAS = as.integer(as.Date(Date) - sowingDate2023)) %>%
  mutate(Time = tempData2023$CumulTemp[match(DAS, tempData2023$Time)]) %>%
  dplyr::select(Plot, Block, Treatment, Weeds, Time, Nnodes) %>%
  rename(NBranches = Nnodes)

dataLegumeBranching2023Agg <- aggregate(NBranches ~ Time + Treatment + Weeds, data = dataLegumeBranching2023, FUN = function(x)mean(x, na.rm = TRUE))

ggplot() +
  geom_point(data = dataLegumeBranching2023Agg, aes(x = Time, y = NBranches, col = Treatment, shape = Weeds)) +
  geom_line(data = dataLegumeBranching2023Agg, aes(x = Time, y = NBranches, col = Treatment, linetype = Weeds))

fabaDensity <- 24
fabaHighDensity <- 36
triticaleDensity <- 340

nbranches <- filter(dataLegumeBranching2023, Time == max(Time) & Weeds == "N") %>%
  mutate(FabaDensity = ifelse(Treatment == "1T:1F" | Treatment == "TF-M", 0.5 * fabaDensity, ifelse(Treatment == "3T:1F", 0.75 * fabaDensity, ifelse(Treatment == "1T:3F", 0.25 * fabaDensity, ifelse(Treatment == "F", fabaDensity, ifelse(Treatment == "F+", fabaHighDensity, NA))))),
         TriticaleDensity = ifelse(Treatment == "1T:1F" | Treatment == "TF-M", 0.5 * triticaleDensity, ifelse(Treatment == "3T:1F", 0.25 * triticaleDensity, ifelse(Treatment == "1T:3F", 0.75 * triticaleDensity, 0))))

Anova(lm(NBranches ~ FabaDensity * TriticaleDensity, data = nbranches), type = "III")

# Faba branching modeled with Poisson noise; density effect is small (R-squared 0.08)
nLegume <- 24
nCereal <- 340
lambda <- exp(1.162 - 0.02303 * nLegume - 0.0007274 * nCereal - 0.0002931 * (nLegume * nCereal))
legumeBranchingFunction <- rpois(100000, lambda = lambda)
fabaBranchChance <- sum(legumeBranchingFunction/100000)


# === Specific Internode Length (SIL) ===

# --- Load internode biomass data (corrected time mapping) ---
dataInternodeBiomass2023Raw <- read_xlsx("data_traits_2023.xlsx", sheet = "InternodeBiomass", range = "A1:G875", col_names = TRUE)

dataInternodeBiomass2023 <- dataInternodeBiomass2023Raw %>%
  mutate(Time = case_when(
    Time == 242.85 ~ 308.10,
    Time == 315.85 ~ 363.35,
    Time == 374.30 ~ 436.00,
    Time == 452.95 ~ 501.25,
    TRUE ~ Time
  ), Biomass = as.numeric(Biomass) / 3)

# --- Potential internode biomass ---
# Biomass is per internode in g (pooled value / 3, above); result in mg
potentialTriticaleInternodeBiomass <- max(filter(dataInternodeBiomass2023, Crop == 1 & InternodeNo != "R")$Biomass, na.rm = TRUE) * 1.1 * 1000 # 653 mg
potentialFabaInternodeBiomass <- max(filter(dataInternodeBiomass2023, Crop == 2 & InternodeNo != "R")$Biomass, na.rm = TRUE) * 1.1 * 1000 # 1335 mg

dataInternodeBiomass2023Agg <- aggregate(Biomass ~ Time + InternodeNo + Crop, data = dataInternodeBiomass2023, FUN = function(x)mean(x, na.rm = TRUE))

ggplot(data = filter(dataInternodeBiomass2023Agg, Crop == 1), aes(x = Time, y = Biomass, col = InternodeNo)) +
  geom_line() +
  geom_point()

dataInternodeLength2023 <- read_xlsx("data_traits_2023.xlsx", sheet = "InternodeDimensions", range = "A1:M2327", col_names = TRUE) %>%
  dplyr::select(Plot, Treatment, Block, Crop, DAS, InternodeNo, Length) %>%
  mutate(Time = tempData2023$CumulTemp[match(DAS, tempData2023$Time)]) %>%
  mutate(Length = Length / 10)

# --- Triticale SIL ---
dataInternodeBiomass2023Triticale <- dataInternodeBiomass2023 %>%
  filter(Crop == 1) %>%
  group_by(Plot, Treatment, Block, Crop, Time, InternodeNo) %>%
  summarise(Biomass = mean(Biomass, na.rm = TRUE),
            .groups = "drop") %>%
  mutate(InternodeNo = as.factor(InternodeNo))

dataInternodeLength2023Triticale <- dataInternodeLength2023 %>%
  filter(Crop == 1) %>%
  group_by(Plot, Treatment, Block, Crop, Time, InternodeNo) %>%
  summarise(Length = mean(Length, na.rm = TRUE),
            .groups = "drop") %>%
  mutate(InternodeNo = as.factor(InternodeNo))

dataInternodeLengthBiomass2023Triticale <- full_join(dataInternodeBiomass2023Triticale,
                                                     dataInternodeLength2023Triticale,
                                                     by = c("Plot", "Treatment", "Block", "Crop", "Time", "InternodeNo")) %>%
  na.omit() %>%
  mutate(SpecificInternodeLength = Length / (Biomass * 1000))

dataSIL2023Triticale <- dataInternodeLengthBiomass2023Triticale %>%
  group_by(Treatment, Time) %>%
  summarise(SIL = mean(SpecificInternodeLength),
            SILSD = sd(SpecificInternodeLength),
            .groups = "drop")

ggplot(data = dataSIL2023Triticale, aes(x = Time, y = SIL, col = Treatment)) +
  geom_line() +
  geom_point() +
  geom_ribbon(aes(ymin = SIL - SILSD, ymax = SIL + SILSD, fill = Treatment), alpha = 0.2)

summary(lm(SpecificInternodeLength ~ Treatment, data = filter(dataInternodeLengthBiomass2023Triticale, Time == unique(dataInternodeLengthBiomass2023Triticale$Time)[1])))
Anova(lm(SpecificInternodeLength ~ Treatment, data = filter(dataInternodeLengthBiomass2023Triticale, Time == unique(dataInternodeLengthBiomass2023Triticale$Time)[3])))

dataSIL2023TriticaleAvg <- dataSIL2023Triticale %>%
  group_by(Time) %>%
  summarise(mSIL = mean(SIL),
            mSILSD = sd(SIL),
            .group = "drop")

ggplot(data = dataSIL2023TriticaleAvg, aes(x = Time, y = mSIL)) +
  geom_line() +
  geom_point() +
  geom_ribbon(aes(ymin = mSIL - mSILSD, ymax = mSIL + mSILSD), alpha = 0.2)

# --- Triticale SIL vs RFR ---
dataRFR2023 <- read_xlsx("data_traits_2023.xlsx", sheet = "RFR", range = "A1:J1281", col_names = TRUE) %>%
  dplyr::select(Plot, Treatment, Block, Date, Sample, Average) %>%
  mutate(DAS = as.integer(as.Date(Date) - sowingDate2023)) %>%
  mutate(Time = tempData2023$CumulTemp[match(DAS, tempData2023$Time)]) %>%
  mutate(Crop = case_when(Sample %in% c("F", "Fa", "Fm") ~ "F",
                          Sample %in% c("T", "Ta", "Tm") ~ "T",
                          TRUE ~ NA)) %>%
  group_by(Treatment, Crop, Time)

dataRFR2023Avg <- dataRFR2023 %>%
  summarise(RFR = mean(Average, na.rm = TRUE),
            .groups = "drop")

dataRFR2023AvgTriticale <- dataRFR2023Avg %>%
  filter(Crop == "T") %>%
  dplyr::select(-Crop)

dataSIL2023TriticaleRFR <- dataSIL2023Triticale %>%
  mutate(RFR = approx(x = dataRFR2023AvgTriticale$Time, y = dataRFR2023AvgTriticale$RFR, xout = dataSIL2023Triticale$Time)$y)

summary(lm(SIL ~ RFR, data = dataSIL2023TriticaleRFR))

# --- Faba bean SIL ---
dataInternodeBiomass2023Faba <- dataInternodeBiomass2023 %>%
  filter(Crop == 2) %>%
  mutate(Biomass = as.numeric(Biomass)) %>%
  group_by(Plot, Treatment, Block, Crop, Time, InternodeNo) %>%
  summarise(Biomass = mean(Biomass, na.rm = TRUE),
            .groups = "drop") %>%
  mutate(InternodeNo = as.factor(InternodeNo))

dataInternodeLength2023Faba <- dataInternodeLength2023 %>%
  filter(Crop == 2) %>%
  group_by(Plot, Treatment, Block, Crop, Time, InternodeNo) %>%
  summarise(Length = mean(Length, na.rm = TRUE),
            .groups = "drop") %>%
  mutate(InternodeNo = as.factor(InternodeNo))

dataInternodeLengthBiomass2023Faba <- full_join(dataInternodeBiomass2023Faba,
                                                dataInternodeLength2023Faba,
                                                by = c("Plot", "Treatment", "Block", "Crop", "Time", "InternodeNo")) %>%
  na.omit() %>%
  mutate(SpecificInternodeLength = Length / (Biomass * 1000))

dataSIL2023Faba <- dataInternodeLengthBiomass2023Faba %>%
  group_by(Treatment, Time) %>%
  summarise(SIL = mean(SpecificInternodeLength),
            SILSD = sd(SpecificInternodeLength),
            .groups = "drop") %>%
  filter(Time != 363.35) # Huge outlier, not representative

ggplot(data = dataSIL2023Faba, aes(x = Time, y = SIL, col = Treatment)) +
  geom_line() +
  geom_point() +
  geom_ribbon(aes(ymin = SIL - SILSD, ymax = SIL + SILSD, fill = Treatment), alpha = 0.2)

summary(lm(SpecificInternodeLength ~ Treatment, data = filter(dataInternodeLengthBiomass2023Faba, Time == unique(dataInternodeLengthBiomass2023Faba$Time)[1])))
Anova(lm(SpecificInternodeLength ~ Treatment, data = filter(dataInternodeLengthBiomass2023Faba, Time == unique(dataInternodeLengthBiomass2023Faba$Time)[3])))

dataSIL2023FabaAvg <- dataSIL2023Faba %>%
  group_by(Time) %>%
  summarise(mSIL = mean(SIL),
            mSILSD = sd(SIL),
            .group = "drop")

ggplot(data = dataSIL2023FabaAvg, aes(x = Time, y = mSIL)) +
  geom_line() +
  geom_point() +
  geom_ribbon(aes(ymin = mSIL - mSILSD, ymax = mSIL + mSILSD), alpha = 0.2)

# --- Faba bean SIL vs RFR ---
dataRFR2023 <- read_xlsx("data_traits_2023.xlsx", sheet = "RFR", range = "A1:J1281", col_names = TRUE) %>%
  dplyr::select(Plot, Treatment, Block, Date, Sample, Average) %>%
  mutate(DAS = as.integer(as.Date(Date) - sowingDate2023)) %>%
  mutate(Time = tempData2023$CumulTemp[match(DAS, tempData2023$Time)]) %>%
  mutate(Crop = case_when(Sample %in% c("F", "Fa", "Fm") ~ "F",
                          Sample %in% c("T", "Ta", "Tm") ~ "T",
                          TRUE ~ NA)) %>%
  group_by(Treatment, Crop, Time)

dataRFR2023Avg <- dataRFR2023 %>%
  summarise(RFR = mean(Average, na.rm = TRUE),
            .groups = "drop")

dataRFR2023AvgFaba <- dataRFR2023Avg %>%
  filter(Crop == "F") %>%
  dplyr::select(-Crop)

dataSIL2023FabaRFR <- dataSIL2023Faba %>%
  mutate(RFR = approx(x = dataRFR2023AvgFaba$Time, y = dataRFR2023AvgFaba$RFR, xout = dataSIL2023Faba$Time)$y)

summary(lm(SIL ~ RFR, data = dataSIL2023FabaRFR))

# --- SIL confidence intervals ---
SILMeanTriticale <- mean(dataSIL2023Triticale$SIL) # 0.395
SILSDTriticale <- mean(dataSIL2023Triticale$SILSD) # 0.149
SILNTriticale <- nrow(dataSIL2023Triticale) # 12
SILSETriticale <- SILSDTriticale / sqrt(SILNTriticale)
SILTTriticale <- qt(0.975, df = SILNTriticale - 1)
SILLower95Triticale <- SILMeanTriticale - SILTTriticale * SILSETriticale # 0.300
SILUpper95Triticale <- SILMeanTriticale + SILTTriticale * SILSETriticale # 0.490
# Triticale SIL is 0.395 (95% CI: 0.300 - 0.490)

SILMeanFaba <- mean(dataSIL2023Faba$SIL) # 0.172
SILSDFaba <- mean(dataSIL2023Faba$SILSD) # 0.0495
SILNFaba <- nrow(dataSIL2023Faba) # 25
SILSEFaba <- SILSDFaba / sqrt(SILNFaba)
SILTFaba <- qt(0.975, df = SILNFaba - 1)
SILLower95Faba <- SILMeanFaba - SILTFaba * SILSEFaba # 0.152
SILUpper95Faba <- SILMeanFaba + SILTFaba * SILSEFaba # 0.193
# Faba SIL is 0.172 (95% CI: 0.152 - 0.193)

# --- Internode width ---
triticaleInternodeWidth <- max(filter(dataInternodeDimensions2023, Crop == 1)$Diameter) * 1.1 # 6.501 mm
fabaInternodeWidth <- max(filter(dataInternodeDimensions2023, Crop == 2)$Diameter) * 1.1 # 20.669 mm


# === Leaf Data and LMA ===

# --- Leaf growth duration via logistic fits ---
dataLeaves2023A_2 <- read_xlsx("data_traits_2023.xlsx", sheet = "LeafMassArea", range = "A1:K1682", col_names = TRUE) %>%
  mutate(across(matches("^(R|W|S)\\d+$"), as.numeric)) %>%
  mutate(Time = tempData2023$CumulTemp[match(DAS, tempData2023$Time)]) %>%
  mutate(Biomass = as.numeric(Biomass)) %>%
  na.omit()

# Triticale leaf growth duration
ggplot(data = filter(dataLeaves2023A_2, Crop == "Triticale" & Rank == 3 & Treatment == "T"), aes(x = Time, y = Biomass, col = Treatment, shape = Rank)) +
  geom_point()

startPars <- c("r" = 0.02, "h" = 450, "d" = 0.11, "sd" = 0.05)
Opt <- optim(par = startPars, fn = logisticNormal, x = filter(dataLeaves2023A_2, Crop == "Triticale" & Rank == 3 & Treatment == "T")$Time, z = as.numeric(filter(dataLeaves2023A_2, Crop == "Triticale" & Rank == 3 & Treatment == "T")$Biomass),
             method = "Nelder-Mead",
             control = list(maxit = 1000))

ggplot() +
  geom_point(data = filter(dataLeaves2023A_2, Crop == "Triticale" & Rank == 3 & Treatment == "T"), aes(x = Time, y = Biomass)) +
  geom_function(fun = function(x)Opt$par["d"] * (exp(Opt$par["r"]*(x - Opt$par["h"])))/(1 + exp(Opt$par["r"]*(x - Opt$par["h"]))), col = "red") +
  geom_function(fun = function(x)startPars["d"] * (exp(startPars["r"]*(x - startPars["h"])))/(1 + exp(startPars["r"]*(x - startPars["h"]))))

x <- seq(0, max(filter(dataLeaves2023A_2, Crop == "Triticale" & Rank == 3 & Treatment == "T")$Time), length = 1000)
y <- Opt$par["d"] * (exp(Opt$par["r"]*(x - Opt$par["h"])))/(1 + exp(Opt$par["r"]*(x - Opt$par["h"])))

xStart <- max(x[which(y < 0.05 * max(y))]) # x below which y < 5% of max
xEnd <- min(x[which(y > 0.95 * max(y))]) # x above which y > 95% of max

leafGrowthDurationTriticaleTC <- xEnd - xStart
idxStart <- which.min(abs(tempData2023$CumulTemp - xStart))
idxEnd <- which.min(abs(tempData2023$CumulTemp - xEnd))
leafGrowthDurationTriticale <- tempData2023$CumulGDDT[idxEnd] - tempData2023$CumulGDDT[idxStart] # 218

# Faba bean leaf growth duration
ggplot(data = filter(dataLeaves2023A_2, Crop == "Faba Bean" & Rank == 3 & Treatment == "F"), aes(x = Time, y = Biomass, col = Treatment, shape = Rank)) +
  geom_point()

startPars <- c("r" = 0.02, "h" = 350, "d" = 0.2, "sd" = 0.05)
Opt <- optim(par = startPars, fn = logisticNormal, x = filter(dataLeaves2023A_2, Crop == "Faba Bean" & Rank == 3 & Treatment == "F")$Time, z = as.numeric(filter(dataLeaves2023A_2, Crop == "Faba Bean" & Rank == 3 & Treatment == "F")$Biomass),
             method = "Nelder-Mead",
             control = list(maxit = 1000))

ggplot() +
  geom_point(data = filter(dataLeaves2023A_2, Crop == "Faba Bean" & Rank == 3 & Treatment == "F"), aes(x = Time, y = Biomass)) +
  geom_function(fun = function(x)Opt$par["d"] * (exp(Opt$par["r"]*(x - Opt$par["h"])))/(1 + exp(Opt$par["r"]*(x - Opt$par["h"]))), col = "red") +
  geom_function(fun = function(x)startPars["d"] * (exp(startPars["r"]*(x - startPars["h"])))/(1 + exp(startPars["r"]*(x - startPars["h"]))))

x <- seq(0, max(filter(dataLeaves2023A_2, Crop == "Faba Bean" & Rank == 3 & Treatment == "F")$Time), length = 1000)
y <- Opt$par["d"] * (exp(Opt$par["r"]*(x - Opt$par["h"])))/(1 + exp(Opt$par["r"]*(x - Opt$par["h"])))

xStart <- max(x[which(y < 0.05 * max(y))]) # x below which y < 5% of max
xEnd <- min(x[which(y > 0.95 * max(y))]) # x above which y > 95% of max

leafGrowthDurationFabaTC <- xEnd - xStart
idxStart <- which.min(abs(tempData2023$CumulTemp - xStart))
idxEnd <- which.min(abs(tempData2023$CumulTemp - xEnd))
leafGrowthDurationFaba <- tempData2023$CumulGDDF[idxEnd] - tempData2023$CumulGDDF[idxStart]


# --- Leaf mass per area (LMA) ---
dataLeaves2023A <- read_xlsx("data_traits_2023.xlsx", sheet = "Leaves", range = "A1:R676", col_names = TRUE) %>%
  mutate(across(matches("^(R|W|S)\\d+$"), as.numeric)) %>%
  pivot_longer(
    cols = matches("^(R|W|S)\\d+$"),
    names_to = c(".value", "Measurement"),
    names_pattern = "([RWS])(\\d+)"
  ) %>%
  rename(
    LeafArea = R,
    Biomass  = W,
    N        = S
  ) %>%
  mutate(DAS = as.integer(as.Date(Date) - sowingDate2023)) %>%
  mutate(Time = tempData2023$CumulTemp[match(DAS, tempData2023$Time)]) %>%
  dplyr::select(-Date) %>%
  mutate(
    Treatment = case_when(
      Treatment == "3T:1F" & Crop == 1 ~ paste0(Treatment, "-", RowType),
      Treatment == "1T:3F" & Crop == 2 ~ paste0(Treatment, "-", RowType),
      TRUE ~ Treatment
    )
  ) %>%
  dplyr::select(-RowType) %>%
  mutate(Biomass = Biomass / N,
         LeafArea = LeafArea / N) %>%
  mutate(LMA = Biomass * 1000 / LeafArea)

# --- Triticale LMA ---
dataLeaves2023ATriticale <- dataLeaves2023A %>%
  filter(Crop == 1)

dataLeaves2023ATriticaleAvg <- dataLeaves2023ATriticale %>%
  group_by(Treatment, Crop, Time) %>%
  summarise(
    mLMA = mean(LMA, na.rm = TRUE),
    mLeafArea = mean(LeafArea, na.rm = TRUE),
    mBiomass = mean(Biomass, na.rm = TRUE),
    LMASD = sd(LMA, na.rm = TRUE),
    LeafAreaSD = sd(LeafArea, na.rm = TRUE),
    BiomassSD = sd(Biomass, na.rm = TRUE),
    .groups = "drop"
  )

ggplot(data = dataLeaves2023ATriticaleAvg, aes(x = Time, y = mLMA, col = Treatment)) +
  geom_line() +
  geom_point() +
  geom_ribbon(aes(ymin = mLMA - LMASD, ymax = mLMA + LMASD, fill = Treatment), alpha = 0.2)

lapply(unique(dataLeaves2023ATriticale$Time), function(time){
  Anova(lm(LMA ~ Treatment, data = filter(dataLeaves2023ATriticale, Time == time)))["Treatment", "Pr(>F)"]
})

# No differences in LMA between treatments; use average from final measurement
lmaTriticale2023 <- dataLeaves2023ATriticale %>%
  filter(Time == 814.00) %>%
  group_by() %>%
  summarise(mLMA = mean(LMA, na.rm = TRUE),
            sdLMA = sd(LMA, na.rm = TRUE),
            nLMA = sum(!is.na(LMA)),
            .groups = "drop")

LMASETriticale <- lmaTriticale2023$sdLMA / sqrt(lmaTriticale2023$nLMA)
LMATTriticale <- qt(0.975, df = lmaTriticale2023$nLMA - 1)
cerealLMA <- lmaTriticale2023$mLMA # 4.90
LMALower95Triticale <- lmaTriticale2023$mLMA - LMATTriticale * LMASETriticale # 4.78
LMAUpper95Triticale <- lmaTriticale2023$mLMA + LMATTriticale * LMASETriticale # 5.02

# --- Faba bean LMA ---
dataLeaves2023AFaba <- dataLeaves2023A %>%
  filter(Crop == 2)

dataLeaves2023AFabaAvg <- dataLeaves2023AFaba %>%
  group_by(Treatment, Crop, Time) %>%
  summarise(
    mLMA = mean(LMA, na.rm = TRUE),
    mLeafArea = mean(LeafArea, na.rm = TRUE),
    mBiomass = mean(Biomass, na.rm = TRUE),
    LMASD = sd(LMA, na.rm = TRUE),
    LeafAreaSD = sd(LeafArea, na.rm = TRUE),
    BiomassSD = sd(Biomass, na.rm = TRUE),
    .groups = "drop"
  )

ggplot(data = dataLeaves2023AFabaAvg, aes(x = Time, y = mLMA, col = Treatment)) +
  geom_line() +
  geom_point()

lapply(unique(dataLeaves2023AFaba$Time), function(time){
  Anova(lm(LMA ~ Treatment, data = filter(dataLeaves2023AFaba, Time == time)))["Treatment", "Pr(>F)"]
})

# LMA pattern: less triticale -> higher LMA, decreasing over time.
# Use first measurement date averaged across systems (no significant differences).
lmaFaba2023 <- dataLeaves2023AFaba %>%
  filter(Time == 308.10) %>%
  group_by() %>%
  summarise(mLMA = mean(LMA, na.rm = TRUE),
            sdLMA = sd(LMA, na.rm = TRUE),
            nLMA = sum(!is.na(LMA)),
            .groups = "drop")

LMASEFaba <- lmaFaba2023$sdLMA / sqrt(lmaFaba2023$nLMA)
LMATFaba <- qt(0.975, df = lmaFaba2023$nLMA - 1)
legumeLMA <- lmaFaba2023$mLMA # 5.01
LMALower95Faba <- lmaFaba2023$mLMA - LMATFaba * LMASEFaba # 4.84
LMAUpper95Faba <- lmaFaba2023$mLMA + LMATFaba * LMASEFaba # 5.18

# --- Potential leaf biomass ---
potentialLeafBiomassTriticale <- max(filter(dataLeaves2023A, Crop == 1)$Biomass, na.rm = TRUE) * 1.1 # 2167
potentialLeafBiomassFaba <- max(filter(dataLeaves2023A, Crop == 2)$Biomass, na.rm = TRUE) * 1.1 # 1030


# === Leaf Geometry ===

# --- Faba bean length-width ratio ---
lengthsFaba <- c(
  273.74, 199.70, 203.23, 160.80, 188.04,
  171.77, 292.59, 300.51, 197.57, 165.98
)

widthsFaba <- c(
  127.91, 127.91, 116.50, 115.41, 122.59,
  129.32, 154.87, 181.82, 148.55, 85.33
)

lengthWidthFaba <- tibble(
  Length = lengthsFaba / sin(70 * (pi / 180)),
  Width = widthsFaba,
) %>%
  mutate(LWRatio = Length/Width) %>%
  summarise(
    mLWRatio = mean(LWRatio),
    sdLWRatio = sd(LWRatio),
    nLWRatio = n()
  )
LWRatioSEFaba <- lengthWidthFaba$sdLWRatio / sqrt(lengthWidthFaba$nLWRatio)
LWRatioTFaba <- qt(0.975, df = lengthWidthFaba$nLWRatio - 1)
lengthWidthRatioFaba <- lengthWidthFaba$mLWRatio # 1.65
LWRatioLower95Faba <- lengthWidthFaba$mLWRatio - LWRatioTFaba * LWRatioSEFaba # 1.45
LWRatioUpper95Faba <- lengthWidthFaba$mLWRatio + LWRatioTFaba * LWRatioSEFaba # 1.85

# --- Triticale length-width ratio (from literature: doi.org/10.5039/agraria.v14i2a5656) ---
lengthWidthTriticale <- 19.38
lengthWidthTriticaleVar <- 6.55
lengthWidthTriticaleSD <- sqrt(lengthWidthTriticaleVar)
lengthWidthTriticaleN <- 200
LWRatioSETriticale <- lengthWidthTriticaleSD / sqrt(lengthWidthTriticaleN)
LWRatioTTriticale <- qt(0.975, df = lengthWidthTriticaleN - 1)
LWRatioLower95Triticale <- lengthWidthTriticale - LWRatioTTriticale * LWRatioSETriticale # 13.40
LWRatioUpper95Triticale <- lengthWidthTriticale + LWRatioTTriticale * LWRatioSETriticale # 25.36

# --- Leaf angle function estimation ---
# Based on piecewise-linear function in doi.org/10.1093/aob/mcj04
x = 1:23 / 4 # Divide by four branches
y = ifelse(x < 18/4, 45, 1.84*x*4+48.2)

LAParsFaba <- c("r" = 4, "h" = 4.25)

ggplot() +
  geom_point(data = tibble(x = x, y = -(y - 45) / (45 - 90)), aes(x = x, y = y)) +
  geom_function(fun = function(x)(exp(LAParsFaba["r"]*(x - LAParsFaba["h"])))/(1 + exp(LAParsFaba["r"]*(x - LAParsFaba["h"]))))

x = 1:10
LAParsTriticale <- c("r" = 0.5, "h" = 5)
max = 67.1
min = 44.1
ggplot() +
  geom_point(data = tibble(x = x, y = seq(44.1, 67.1, length.out = 10)), aes(x = x, y = y)) +
  geom_function(fun = function(x)(((max - min) / exp(-LAParsTriticale["r"]*(x - LAParsTriticale["h"])))/(1 + exp(LAParsTriticale["r"]*(x - LAParsTriticale["h"])))) + min)


# === Potential Fruit Biomass ===
# Data from Kottelenberg et al., 2026, doi:10.1016/j.eja.2026.128065; or directly download data from doi:10.17026/LS/GACETG
dataHarvest2023A <- read_xlsx("data_biomass_2023.xlsx", sheet = "FinalHarvestA", range = "A1:AJ81", col_names = TRUE) %>%
  dplyr::select(Plot, Treatment, Block, Weeds,
                "BiomassSeedsTriticaleA",
                "BiomassSeedsTriticaleM",
                "BiomassSeedsTriticale",
                "1000SeedWeightTriticaleA",
                "1000SeedWeightTriticaleM",
                "1000SeedWeightTriticale",
                "NSpikesTriticaleA",
                "NSpikesTriticaleM",
                "NSpikesTriticale",
                "NSeedsTriticaleA",
                "NSeedsTriticaleM",
                "NSeedsTriticale",
                "BiomassSeedsFabaA",
                "BiomassSeedsFabaM",
                "BiomassSeedsFaba",
                "1000SeedWeightFabaA",
                "1000SeedWeightFabaM",
                "1000SeedWeightFaba",
                "NPodsFabaA",
                "NPodsFabaM",
                "NPodsFaba",
                "NSeedsFabaA",
                "NSeedsFabaM",
                "NSeedsFaba") %>%
  rename("YieldTA" = "BiomassSeedsTriticaleA",
         "YieldTM" = "BiomassSeedsTriticaleM",
         "YieldT" = "BiomassSeedsTriticale",
         "YieldFA" = "BiomassSeedsFabaA",
         "YieldFM" = "BiomassSeedsFabaM",
         "YieldF" = "BiomassSeedsFaba",
         "NFTA" = "NSpikesTriticaleA",
         "NFTM" = "NSpikesTriticaleM",
         "NFT" = "NSpikesTriticale",
         "NFFA" = "NPodsFabaA",
         "NFFM" = "NPodsFabaM",
         "NFF" = "NPodsFaba",
         "TSWTA" = "1000SeedWeightTriticaleA",
         "TSWTM" = "1000SeedWeightTriticaleM",
         "TSWT" = "1000SeedWeightTriticale",
         "TSWFA" = "1000SeedWeightFabaA",
         "TSWFM" = "1000SeedWeightFabaM",
         "TSWF" = "1000SeedWeightFaba",
         "NSTA" = "NSeedsTriticaleA",
         "NSTM" = "NSeedsTriticaleM",
         "NST" = "NSeedsTriticale",
         "NSFA" = "NSeedsFabaA",
         "NSFM" = "NSeedsFabaM",
         "NSF" = "NSeedsFaba") %>%
  mutate(YieldTA = as.numeric(YieldTA),
         YieldTM = as.numeric(YieldTM),
         YieldT = as.numeric(YieldT),
         NFTA = as.numeric(NFTA),
         NFTM = as.numeric(NFTM),
         NFT = as.numeric(NFT),
         TSWTA = as.numeric(TSWTA),
         TSWTM = as.numeric(TSWTM),
         TSWT = as.numeric(TSWT),
         NSTA = as.numeric(NSTA),
         NSTM = as.numeric(NSTM),
         NST = as.numeric(NST),
         YieldFA = as.numeric(YieldFA),
         YieldFM = as.numeric(YieldFM),
         YieldF = as.numeric(YieldF),
         NFFA = as.numeric(NFFA),
         NFFM = as.numeric(NFFM),
         NFF = as.numeric(NFF),
         TSWFA = as.numeric(TSWFA),
         TSWFM = as.numeric(TSWFM),
         TSWF = as.numeric(TSWF),
         NSFA = as.numeric(NSFA),
         NSFM = as.numeric(NSFM),
         NSF = as.numeric(NSF)) %>%
  mutate(YieldT = ifelse(is.na(YieldT) & grepl("T", Treatment), YieldTA + YieldTM, YieldT),
         YieldF = ifelse(is.na(YieldF) & grepl("T", Treatment), YieldFA + YieldFM, YieldF),
         NFT = ifelse(is.na(NFT) & grepl("T", Treatment), NFTA + NFTM, NFT),
         NFF = ifelse(is.na(NFF) & grepl("T", Treatment), NFFA + NFFM, NFF),
         TSWT = ifelse(is.na(TSWT) & grepl("T", Treatment), TSWTA + TSWTM, TSWT),
         TSWF = ifelse(is.na(TSWF) & grepl("T", Treatment), TSWFA + TSWFM, TSWF),
         NST = ifelse(is.na(NST) & grepl("T", Treatment), NSTA + NSTM, NST),
         NSF = ifelse(is.na(NSF) & grepl("T", Treatment), NSFA + NSFM, NSF)) %>%
  arrange(Plot) %>%
  dplyr::select(Plot, Treatment, Block, Weeds, YieldT, YieldF, NFT, NFF)

biomassFruit <- dataHarvest2023A %>%
  mutate(
    FruitBiomassT = YieldT / NFT,
    FruitBiomassF = YieldF / NFF
  )

potentialBiomassFruitT <- max(biomassFruit$FruitBiomassT, na.rm = TRUE) * 1.3 # 3.047 g
potentialBiomassFruitF <- max(biomassFruit$FruitBiomassF, na.rm = TRUE) * 1.3 # 3.016 g


# === Root Growth Duration ===

# Assumed from sowing to anthesis; both crops started flowering on 2023-05-14
floweringDate2023 <- as.Date("2023-05-14")
anthesisDAS2023 <- as.integer(as.Date(floweringDate2023) - sowingDate2023)
anthesisTempSum2023 <- tempData2023$CumulTemp[match(anthesisDAS2023, tempData2023$Time)]

# Correct for base temperature
growingDurationRootsTriticale <- anthesisTempSum2023 - anthesisDAS2023 * baseTemperatureTriticale
growingDurationRootsFaba <- anthesisTempSum2023 - anthesisDAS2023 * baseTemperatureFaba


# === Number of Fruits (Faba Bean) ===

biomassFruitFabaAvg <- biomassFruit %>%
  dplyr::select(Plot, Treatment, Block, Weeds, NFF) %>%
  na.omit() %>%
  mutate(
    NFFP = case_when(
      Treatment == "3T:1F" ~ NFF / 24 / 4,
      Treatment == "1T:3F" ~ NFF / 24 / (4 / 3),
      Treatment %in% c("1T:1F", "TF-M") ~ NFF / 24 / 2,
      Treatment == "F+" ~ NFF / 36,
      Treatment == "F" ~ NFF / 24,
      TRUE ~ NA
    )
  ) %>%
  group_by(Treatment, Weeds) %>%
  summarise(NFFP = mean(NFFP, na.rm = TRUE),
            .groups = "drop")


# === Flowering and Fruit Growth Duration ===

# Flowering happened at 2023-05-14
floweringTimeTriticale <- filter(tempData2023, Date == "2023-05-14")$CumulGDDT
floweringTimeFaba <- filter(tempData2023, Date == "2023-05-14")$CumulGDDF

# Fruit growth duration: time after flowering ends until harvest
harvestDate2023 <- as.Date("2023-07-18")
# Degree days from fruit set (flowering + flower_transformation_time: 100 triticale, 200 faba bean) to harvest
growthDurationFruitTriticale <- filter(tempData2023, Date == harvestDate2023)$CumulGDDT - (floweringTimeTriticale + 100) # 894
growthDurationFruitFaba <- filter(tempData2023, Date == harvestDate2023)$CumulGDDF - (floweringTimeFaba + 200)           # 859


# === Summary of Calibrated Parameters ===

## Cereal
emergenceStartCereal
emergenceDelayCereal
cerealPhyllochron/2
potentialTriticaleInternodeBiomass
SILMeanTriticale # 0.300 - 0.490
triticaleInternodeWidth
cerealLMA
potentialLeafBiomassTriticale
leafGrowthDurationTriticale
lengthWidthTriticale
potentialBiomassFruitT
floweringTimeTriticale
growthDurationFruitTriticale

## Legume
emergenceStartLegume
emergenceDelayLegume
fabaPhyllochron
fabaIntGrowthDuration
fabaBranchChance
potentialFabaInternodeBiomass
SILMeanFaba # 0.152 - 0.193
fabaInternodeWidth
legumeLMA
potentialLeafBiomassFaba
leafGrowthDurationFaba
lengthWidthRatioFaba
potentialBiomassFruitF
floweringTimeFaba
growthDurationFruitFaba
