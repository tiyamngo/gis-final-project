# The Spatial Legacy of Historical Mission Stations
# in South Africa
# PPOL 6805 / DSAN 6750
# Tiyandza Mngomezulu

# 1. Load packages and import data

library(tidyverse)
library(sf)
library(spdep)

schools <- read_csv(
  "data/raw/schools/masterlist-2023-q2-anon-v1.csv"
)

missions_sf <- st_read(
  "data/raw/bj_missions.shp"
)

# 2. Clean school data

# Correct reversed coordinates in the Eastern
# Cape and Northern Cape

schools_clean <- schools |>
  mutate(
    reversed = Province %in% c(
      "2. Eastern Cape",
      "3. Northern Cape"
    ),
    longitude = if_else(reversed, GIS_Lat, GIS_Long),
    latitude = if_else(reversed, GIS_Long, GIS_Lat)
  ) |>
  filter(
    !is.na(longitude),
    !is.na(latitude),
    between(longitude, 16, 33),
    between(latitude, -35, -22)
  )

# Restrict the sample to public primary and secondary schools
# with valid learner and educator counts

schools_analysis <- schools_clean |>
  filter(
    Sector == "1. Public",
    Phase_PED %in% c("2. Primary School",
                     "4. Secondary School"),
    !is.na(Learners_2023),
    !is.na(Educators_2023),
    Learners_2023 > 0,
    Educators_2023 > 0
  ) |>
  mutate(
    ler = Learners_2023 / Educators_2023
  )

# Convert schools to spatial points

schools_sf <- st_as_sf(
  schools_analysis,
  coords = c("longitude", "latitude"),
  crs = 4326
)

# 3. Restrict schools and mission stations to South Africa

sa_sf <- rnaturalearth::ne_countries(
  scale = "medium",
  country = "South Africa",
  returnclass = "sf"
)

schools_sa_sf <- st_filter(schools_sf, sa_sf)

missions_sa_sf <- st_filter(missions_sf, sa_sf)

# 4. Calculate distance to nearest historical mission station

nearest_mission <- st_nearest_feature(
  schools_sa_sf,
  missions_sa_sf
)

schools_sa_sf$mission_dist_km <- as.numeric(
  st_distance(
    schools_sa_sf,
    missions_sa_sf[nearest_mission, ],
    by_element = TRUE
  )
) / 1000

# Project coordinates for spatial grid construction

schools_proj_sf <- st_transform(schools_sa_sf, 32735)
missions_proj_sf <- st_transform(missions_sa_sf, 32735)

# 5. Define high staffing pressure

ler_threshold <- quantile(schools_sa_sf$ler, 0.75)

schools_sa_sf <- schools_sa_sf |>
  mutate(high_pressure = ler >= ler_threshold)

# 6. Examine spatial autocorrelation in staffing pressure

schools_coords <- st_coordinates(schools_proj_sf)

schools_nb <- knn2nb(
  knearneigh(schools_sa_sf, k = 8),
  sym = TRUE
)

schools_listw <- nb2listw(
  schools_nb,
  style = "W"
)

print(
  moran.test(
    as.numeric(schools_sa_sf$high_pressure),
    schools_listw
  )
)
# 7. Construct geographically restricted simulation groups

schools_sa_sf <- schools_sa_sf |>
  mutate(
    grid_x_10 = floor(schools_coords[, 1] / 10000),
    grid_y_10 = floor(schools_coords[, 2] / 10000),
    sim_group_10 = interaction(
      Province, grid_x_10, grid_y_10,
      drop = TRUE
    ),
    grid_x_25 = floor(schools_coords[, 1] / 25000),
    grid_y_25 = floor(schools_coords[, 2] / 25000),
    sim_group_25 = interaction(
      Province, grid_x_25, grid_y_25,
      drop = TRUE
    )
  )

sim_groups_10 <- split(
  seq_len(nrow(schools_sa_sf)),
  schools_sa_sf$sim_group_10
)

sim_groups_25 <- split(
  seq_len(nrow(schools_sa_sf)),
  schools_sa_sf$sim_group_25
)
# 8. Assess spatial autocorrelation under restricted random labeling

set.seed(123)

pilot_moran_10 <- replicate(99, {
  sim_high <- schools_sa_sf$high_pressure

  for (idx in sim_groups_10) {
    sim_high[idx] <- sample(sim_high[idx])
  }

  moran.test(
    as.numeric(sim_high),
    schools_listw
  )$estimate[1]
})

set.seed(123)

pilot_moran_25 <- replicate(99, {
  sim_high <- schools_sa_sf$high_pressure

  for (idx in sim_groups_25) {
    sim_high[idx] <- sample(sim_high[idx])
  }

  moran.test(
    as.numeric(sim_high),
    schools_listw
  )$estimate[1]
})

print(summary(pilot_moran_10))
print(summary(pilot_moran_25))

# 9. Estimate observed relative intensity

density_all <- density(
  schools_sa_sf$mission_dist_km,
  from = 0,
  to = 100,
  n = 512
)

density_high <- density(
  schools_sa_sf$mission_dist_km[
    schools_sa_sf$high_pressure
  ],
  bw = density_all$bw,
  from = 0,
  to = 100,
  n = 512
)

relative_intensity <- data.frame(
  distance = density_all$x,
  probability = mean(schools_sa_sf$high_pressure) *
    density_high$y / density_all$y
)

# 10. Monte Carlo simulations using 10 km blocks

set.seed(123)

sim_intensity <- replicate(999, {

  sim_high <- schools_sa_sf$high_pressure

  for (idx in sim_groups_10) {
    sim_high[idx] <- sample(sim_high[idx])
  }

  sim_density <- density(
    schools_sa_sf$mission_dist_km[sim_high],
    bw = density_all$bw,
    from = 0,
    to = 100,
    n = 512
  )

  mean(sim_high) * sim_density$y / density_all$y
})

relative_intensity <- relative_intensity |>
  mutate(
    sim_mean = rowMeans(sim_intensity),
    lower = apply(sim_intensity, 1, quantile, 0.025),
    upper = apply(sim_intensity, 1, quantile, 0.975)
  )

# 11. Global Monte Carlo test

all_curves <- cbind(
  relative_intensity$probability,
  sim_intensity
)

curve_mean <- rowMeans(all_curves)
curve_sd <- apply(all_curves, 1, sd)

valid <- is.finite(curve_mean) &
  is.finite(curve_sd) &
  curve_sd > 0

standardized_curves <- sweep(
  all_curves[valid, ],
  1,
  curve_mean[valid],
  "-"
)

standardized_curves <- sweep(
  standardized_curves,
  1,
  curve_sd[valid],
  "/"
)

global_stats <- apply(
  abs(standardized_curves),
  2,
  max
)

observed_stat <- global_stats[1]
sim_stats <- global_stats[-1]

global_p <- (
  1 + sum(sim_stats >= observed_stat)
) / (length(sim_stats) + 1)

print(observed_stat)
print(global_p)

# 12. Sensitivity analysis using 25 km blocks

set.seed(123)

sim_curves_25 <- replicate(999, {

  sim_high <- schools_sa_sf$high_pressure

  for (idx in sim_groups_25) {
    sim_high[idx] <- sample(sim_high[idx])
  }

  sim_density <- density(
    schools_sa_sf$mission_dist_km[sim_high],
    bw = density_all$bw,
    from = 0,
    to = 100,
    n = 512
  )

  mean(sim_high) * sim_density$y / density_all$y
})

relative_intensity_25 <- data.frame(
  distance = density_all$x,
  probability = relative_intensity$probability,
  sim_mean = rowMeans(sim_curves_25),
  lower = apply(sim_curves_25, 1, quantile, 0.025),
  upper = apply(sim_curves_25, 1, quantile, 0.975)
)

# 13. Global Monte Carlo test using 25 km blocks

all_curves_25 <- cbind(
  relative_intensity_25$probability,
  sim_curves_25
)

curve_mean_25 <- rowMeans(all_curves_25)
curve_sd_25 <- apply(all_curves_25, 1, sd)

valid_25 <- is.finite(curve_mean_25) &
  is.finite(curve_sd_25) &
  curve_sd_25 > 0

standardized_curves_25 <- sweep(
  all_curves_25[valid_25, ],
  1,
  curve_mean_25[valid_25],
  "-"
)

standardized_curves_25 <- sweep(
  standardized_curves_25,
  1,
  curve_sd_25[valid_25],
  "/"
)

global_stats_25 <- apply(
  abs(standardized_curves_25),
  2,
  max
)

observed_stat_25 <- global_stats_25[1]
sim_stats_25 <- global_stats_25[-1]

global_p_25 <- (
  1 + sum(sim_stats_25 >= observed_stat_25)
) / (length(sim_stats_25) + 1)

print(observed_stat_25)
print(global_p_25)

# 14. Calculate distances by mission denomination

catholic_missions_sf <- missions_sa_sf |>
  filter(denom == "Catholic")

protestant_missions_sf <- missions_sa_sf |>
  filter(denom == "Protestant")

catholic_proj_sf <- st_transform(
  catholic_missions_sf, 32735
)

protestant_proj_sf <- st_transform(
  protestant_missions_sf, 32735
)

nearest_catholic <- st_nearest_feature(
  schools_proj_sf,
  catholic_proj_sf
)

nearest_protestant <- st_nearest_feature(
  schools_proj_sf,
  protestant_proj_sf
)

schools_sa_sf$catholic_dist_km <- as.numeric(
  st_distance(
    schools_proj_sf,
    catholic_proj_sf[nearest_catholic, ],
    by_element = TRUE
  )
) / 1000

schools_sa_sf$protestant_dist_km <- as.numeric(
  st_distance(
    schools_proj_sf,
    protestant_proj_sf[nearest_protestant, ],
    by_element = TRUE
  )
) / 1000

# 15. Estimate relative intensity by denomination

catholic_all <- density(
  schools_sa_sf$catholic_dist_km,
  bw = density_all$bw,
  from = 0,
  to = 50,
  n = 512
)

protestant_all <- density(
  schools_sa_sf$protestant_dist_km,
  bw = density_all$bw,
  from = 0,
  to = 50,
  n = 512
)

catholic_high <- density(
  schools_sa_sf$catholic_dist_km[
    schools_sa_sf$high_pressure
  ],
  bw = density_all$bw,
  from = 0,
  to = 50,
  n = 512
)

protestant_high <- density(
  schools_sa_sf$protestant_dist_km[
    schools_sa_sf$high_pressure
  ],
  bw = density_all$bw,
  from = 0,
  to = 50,
  n = 512
)

relative_intensity_denom <- data.frame(
  distance = catholic_all$x,
  catholic = mean(schools_sa_sf$high_pressure) *
    catholic_high$y / catholic_all$y,
  protestant = mean(schools_sa_sf$high_pressure) *
    protestant_high$y / protestant_all$y
)

observed_diff <- relative_intensity_denom$protestant -
  relative_intensity_denom$catholic

# 16. Monte Carlo simulations for denominational differences

set.seed(123)

sim_diff <- replicate(999, {

  sim_high <- schools_sa_sf$high_pressure

  for (idx in sim_groups_10) {
    sim_high[idx] <- sample(sim_high[idx])
  }

  sim_catholic <- density(
    schools_sa_sf$catholic_dist_km[sim_high],
    bw = density_all$bw,
    from = 0,
    to = 50,
    n = 512
  )

  sim_protestant <- density(
    schools_sa_sf$protestant_dist_km[sim_high],
    bw = density_all$bw,
    from = 0,
    to = 50,
    n = 512
  )

  sim_catholic_intensity <- mean(sim_high) *
    sim_catholic$y / catholic_all$y

  sim_protestant_intensity <- mean(sim_high) *
    sim_protestant$y / protestant_all$y

  sim_protestant_intensity - sim_catholic_intensity
})

denom_results <- data.frame(
  distance = catholic_all$x,
  difference = observed_diff,
  sim_mean = rowMeans(sim_diff),
  lower = apply(sim_diff, 1, quantile, 0.025),
  upper = apply(sim_diff, 1, quantile, 0.975)
)

# 17. Global significance test for denominational differences

all_curves_denom <- cbind(observed_diff, sim_diff)

curve_mean_denom <- rowMeans(all_curves_denom)

curve_sd_denom <- apply(all_curves_denom, 1, sd)

valid_denom <- is.finite(curve_mean_denom) &
  is.finite(curve_sd_denom) &
  curve_sd_denom > 0

standardized_curves_denom <- sweep(
  all_curves_denom[valid_denom, ],
  1,
  curve_mean_denom[valid_denom],
  "-"
)

standardized_curves_denom <- sweep(
  standardized_curves_denom,
  1,
  curve_sd_denom[valid_denom],
  "/"
)

global_stats_denom <- apply(
  abs(standardized_curves_denom),
  2,
  max
)

observed_stat_denom <- global_stats_denom[1]

sim_stats_denom <- global_stats_denom[-1]

global_p_denom <- (
  1 + sum(sim_stats_denom >= observed_stat_denom)
) / (length(sim_stats_denom) + 1)

print(observed_stat_denom)
print(global_p_denom)

# 18. Prepare objects for manuscript

relative_intensity_denom <- relative_intensity_denom |>
  rename(
    Catholic = catholic,
    Protestant = protestant
  )

# 19. Preliminary simulations using 50 km blocks

schools_sa_sf <- schools_sa_sf |>
  mutate(
    grid_x_50 = floor(schools_coords[, 1] / 50000),
    grid_y_50 = floor(schools_coords[, 2] / 50000),
    sim_group_50 = interaction(
      Province, grid_x_50, grid_y_50,
      drop = TRUE
    )
  )

sim_groups_50 <- split(
  seq_len(nrow(schools_sa_sf)),
  schools_sa_sf$sim_group_50
)

set.seed(123)

pilot_moran_50 <- replicate(99, {
  sim_high <- schools_sa_sf$high_pressure

  for (idx in sim_groups_50) {
    sim_high[idx] <- sample(sim_high[idx])
  }

  moran.test(
    as.numeric(sim_high),
    schools_listw
  )$estimate[1]
})

print(summary(pilot_moran_50))

