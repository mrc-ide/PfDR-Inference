# prevalence_admin2.R
#
# Download the MAP PfPR2-10 surface for Africa and aggregate it to GADM 4.1
# admin2 units. Output is one table with a row per admin2 unit giving its
# population and population-weighted mean PfPR2-10, so that
# population at risk = pop * PfPR. Also saves a figure of PfPR and population
# at admin0, admin1 and admin2.
#
# Countries without admin2 in GADM fall back to their finest available level;
# the column gadm_level records which level each row is.
#
# Run from the project root:
#   Rscript prevalence_mask/prevalence_admin2.R

library(malariaAtlas)
library(geodata)
library(terra)
library(sf)
library(exactextractr)
library(ggplot2)
library(patchwork)

# ---- settings ----
countries <- setdiff(country_codes()$ISO3[country_codes()$continent == "Africa"],
                     "ATF")  # French Southern Territories
year <- 2024
dataset_id <- "Malaria__202608_Global_Pf_Parasite_Rate"  # MAP release, 2000-2025

data_dir <- "prevalence_mask/data"     # cache for MAP, GADM and population downloads
out_dir <- "prevalence_mask/output"
dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---- PfPR for the whole continent, downloaded once and cached ----
# first layer is the posterior mean (others: sparse-pop mask, LCI, UCI)
pfpr_file <- file.path(data_dir, sprintf("%s_%d_africa.tif", dataset_id, year))
if (!file.exists(pfpr_file)) {
  africa_ext <- matrix(c(-26, -35, 64, 38), nrow = 2,
                       dimnames = list(c("x", "y"), c("min", "max")))
  pfpr <- getRaster(dataset_id = dataset_id, extent = africa_ext, year = year)[[1]]
  writeRaster(pfpr, pfpr_file)
}
pfpr <- rast(pfpr_file)

# GPW v4 2020 population density (people/km2) on the same 5km grid as MAP;
# multiplied by cell area to give counts
pop <- crop(population(year = 2020, res = 2.5, path = data_dir), pfpr)
pop <- pop * cellSize(pop, unit = "km")

# ---- admin2 units for one country, with PfPR and population ----
id_cols <- c("GID_0", "COUNTRY", "GID_1", "NAME_1", "GID_2", "NAME_2")

get_units <- function(iso3, resolution = 1) {
  for (level in 2:0) {
    units <- gadm(iso3, level = level, version = "4.1", resolution = resolution,
                  path = data_dir)
    if (!is.null(units)) break
  }
  units <- st_as_sf(units)
  units[setdiff(id_cols, names(units))] <- NA_character_
  units$gadm_level <- level
  units[c(id_cols, "gadm_level")]
}

aggregate_country <- function(iso3) {
  units <- get_units(iso3)

  # exact_extract weights partially covered pixels at unit boundaries. MAP
  # leaves land outside the limits of transmission as NA, so count it as zero
  # prevalence rather than dropping it from the mean; likewise NA population
  # (water, coast) counts as zero people.
  units$pop <- exact_extract(pop, units, "sum", progress = FALSE)
  units$PfPR <- exact_extract(pfpr, units, "weighted_mean", weights = pop,
                              default_value = 0, default_weight = 0,
                              progress = FALSE)
  units
}

admin2 <- do.call(rbind, lapply(countries, aggregate_country))

saveRDS(st_drop_geometry(admin2),
        file.path(out_dir, sprintf("PfPR_admin2_%d.rds", year)))

# ---- figure: PfPR and population at admin0, admin1, admin2 ----
# admin0/admin1 values are aggregated from the admin2 table, so all three
# levels are consistent; their outlines use GADM's lighter low-res geometry
aggregate_up <- function(by) {
  d <- st_drop_geometry(admin2)
  d$infected <- ifelse(d$pop == 0, 0, d$pop * d$PfPR)  # PfPR is NA when pop is 0
  d <- aggregate(d[c("pop", "infected")], d[by], sum)
  d$PfPR <- d$infected / d$pop
  d
}

get_outlines <- function(level) {
  shp <- lapply(countries, function(iso3)
    gadm(iso3, level = level, version = "4.1", resolution = 2, path = data_dir))
  st_as_sf(do.call(rbind, Filter(Negate(is.null), shp)))
}

admin0 <- merge(get_outlines(0)[c("GID_0")], aggregate_up("GID_0"))
admin1 <- merge(get_outlines(1)[c("GID_1")], aggregate_up("GID_1"))
# malariaAtlas switches s2 off, so set it explicitly: tolerance in degrees (~1km)
sf_use_s2(FALSE)
admin2_plot <- st_simplify(admin2, dTolerance = 0.01, preserveTopology = TRUE)

panel <- function(shp, var, title) {
  p <- ggplot(shp) +
    geom_sf(aes(fill = .data[[var]]), colour = "grey40", linewidth = 0.02) +
    labs(title = title) +
    theme_void()
  if (var == "PfPR") {
    p + scale_fill_viridis_c(name = "PfPR2-10", option = "magma", direction = -1,
                             limits = c(0, 1))
  } else {
    p + scale_fill_viridis_c(name = "Population", trans = "log10",
                             limits = c(1e3, 3e8), oob = scales::squish,
                             labels = scales::label_number(scale_cut = scales::cut_short_scale()))
  }
}

fig <- panel(admin0, "PfPR", "Admin0 PfPR2-10") + panel(admin0, "pop", "Admin0 population") +
  panel(admin1, "PfPR", "Admin1 PfPR2-10") + panel(admin1, "pop", "Admin1 population") +
  panel(admin2_plot, "PfPR", "Admin2 PfPR2-10") + panel(admin2_plot, "pop", "Admin2 population") +
  plot_layout(ncol = 2, guides = "collect") +
  plot_annotation(title = sprintf("MAP PfPR2-10 (%d) and GPW population, GADM 4.1", year))

ggsave(file.path(out_dir, sprintf("PfPR_admin_levels_%d.png", year)), fig,
       width = 10, height = 14, dpi = 200, bg = "white")
