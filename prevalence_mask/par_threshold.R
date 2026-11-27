# par_threshold.R
#
# Select the admin2 units to include in later modelling: those whose
# population at risk (PAR) meets a threshold. Writes a csv listing only the
# included admin2 units with their admin1 and admin0 names and codes, so a
# country or admin1 unit appears only if at least one of its admin2 units
# passes.
#
# Run from the project root, after prevalence_admin2.R:
#   Rscript prevalence_mask/par_threshold.R

library(dplyr)

# ---- settings ----
year <- 2024

# PAR = pop * PfPR, in people: the expected number of people infected with
# P. falciparum in the unit. Note this applies PfPR2-10 (the prevalence in
# 2-10 year olds) to the whole population.
PAR_threshold <- 100

dat <- readRDS(sprintf("prevalence_mask/output/PfPR_admin2_%d.rds", year))

# ---- admin2 units passing the threshold ----
# PfPR is NA only where pop is 0, so PAR is 0 there.
# Countries without admin2 in GADM contribute their admin1 units, with GID_2
# and NAME_2 left NA.
included <- dat |>
  mutate(PAR = coalesce(pop * PfPR, 0)) |>
  filter(PAR >= PAR_threshold) |>
  select(GID_0, COUNTRY, GID_1, NAME_1, GID_2, NAME_2)

# readr always writes UTF-8, whatever the session locale
readr::write_csv(included,
                 sprintf("prevalence_mask/output/admin2_included_PAR%d_%d.csv",
                         PAR_threshold, year), na = "")
