###set up and data wraggling for analyses
### Soil accumulation of invasive plant alkaloids scales with invader density 
### and is associated with plant community composition shifts across an 
### invasion gradient
### code by Andrew Le & Marc Cadotte
### Dec. 2026


# Libraies ####
library(dplyr)
library(ggplot2)
library(tidyr)
library(lme4)
library(MuMIn)
library(lmerTest)
library(emmeans)
library(GGally)
library(stringr)
library(patchwork)
library(vegan)
library(picante)
library(piecewiseSEM)
library(semEff)


# Prepare 2020 cover and chemistry data ####
com2020 <- local({
  read_cover <- function(file, habitat, prefix) {
    read.csv(file.path("data", file)) |>
      transmute(
        Habitat = habitat, Site = paste0(prefix, Site),
        Plot = sub("^P([0-9])$", "P0\\1", paste0("P", Plot)),
        Species = Code, Pct = X., ID = paste(Site, Plot, sep = "_")
      )
  }
  bind_rows(
    read_cover("RNUP_percent_cover_understory_2020.csv", "Understory", "U"),
    read_cover("RNUP_percent_cover_meadow_2020.csv", "Meadow", "M")
  )
})

##remove litter
com2020<-com2020[com2020$Species != "LITTER",]

AvgChem <- read.csv("data/All chemicals.csv") |>
  filter(Site != "sol") |>
  transmute(Site, Plot = P., Seco_PIA = X352, Antofine = X364,
    Dehydroantofine = X362, Hydroxylated_PIA = X396) |>
  group_by(Site, Plot) |>
  summarise(Reps = n(), across(Seco_PIA:Hydroxylated_PIA, ~ mean(log(.x + 1))),
            .groups = "drop_last")

Complete1B <- com2020 |>
  filter(Species == "VIRO") |>
  inner_join(AvgChem, by = c("Site", "Plot")) |>
  drop_na() |>
  distinct() |>
  mutate(BothAntofine = Antofine + Dehydroantofine)

LongComplete <- Complete1B |>
  select(-BothAntofine) |>
  pivot_longer(Seco_PIA:Hydroxylated_PIA, names_to = "Chemical", values_to = "Conc") |>
  distinct()

# Prepare 2014 soil nutrient and cover data ####
Complete_Nutrient <- local({
  nutrients <- bind_rows(
    read.csv("data/RNUP_nutrient_meadow_2014.csv") |>
      transmute(Habitat = "Meadow", Site = paste0("M", site), Plot = paste0("P", plot),
        Ammonium = `NH3.µg.g`, Nitrate = `NO3.µg.g`, Moisture = moisture...., pH),
    read.csv("data/RNUP_nutrient_understory_2014.csv") |>
      transmute(Habitat = "Understory",
        Site = paste0("U", str_split_fixed(id, "_", 2)[, 1]),
        Plot = paste0("P", str_split_fixed(id, "_", 2)[, 2]),
        Ammonium = nh4per1g, Nitrate = no3per1g, Moisture = moisture, pH = ph)
  )

  meadow_cover <- read.csv("data/RNUP_percent_cover_meadow_2014.csv") |>
    transmute(Habitat = "Meadow", Site = paste0("M", site),Plot = paste0("P", plot), Pct = VIRO)
  understory_cover <- read.csv("data/RNUP_percent_cover_understory_2014.csv") |>
    transmute(Habitat = "Understory",
      Site = paste0("U", str_split_fixed(X, "_", 2)[, 1]),
      Plot = paste0("P", str_split_fixed(X, "_", 2)[, 2]),
      Pct = Vincetoxicum_rossicum)

  nutrients |>
    full_join(meadow_cover, by = c("Habitat", "Site", "Plot")) |>
    full_join(understory_cover, by = c("Habitat", "Site", "Plot", "Pct")) |>
    mutate(Pct = replace_na(as.double(Pct), 0))
})

Complete_Nutrient_1 <- na.omit(Complete_Nutrient)

# Pivot before dropping NAs so a measured nutrient survives if the other is missing.
LongNutrient_1 <- Complete_Nutrient |>
  pivot_longer(c(Ammonium, Nitrate), names_to = "Chemical", values_to = "Conc") |>
  na.omit()

#set colours for use throughout
habitat_colours <- c(Meadow = "#9aa13b", Understory = "#2c6b2e")
