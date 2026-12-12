# Population-adjusted sensitivity analysis

library(tidyverse)
library(sf)
library(terra)
library(spdep)

# 1. Load population raster

population <- rast(
  "data/raw/population/zaf_pop_2023_CN_1km_R2025A_UA_v1.tif"
)

# 2. Create 5 km buffers around schools

schools_buffers <- terra::buffer(
  terra::vect(schools_sa_sf),
  width = 5000
)

# 3. Extract population within 5 km of each school

school_population <- terra::extract(
  population,
  schools_buffers,
  fun = sum,
  exact = TRUE,
  na.rm = TRUE
)

schools_sa_sf$population_5km <- school_population[[2]]

# 4. Create population quartiles

schools_sa_sf <- schools_sa_sf |>
  mutate(
    population_group = ntile(population_5km, 4)
  )

# 5. Create population-adjusted simulation groups

schools_sa_sf <- schools_sa_sf |>
  mutate(
    sim_group_pop = interaction(
      sim_group_10,
      population_group,
      drop = TRUE
    )
  )

sim_groups_pop <- split(
  seq_len(nrow(schools_sa_sf)),
  schools_sa_sf$sim_group_pop
)

# 6. Check simulation groups

length(sim_groups_pop)

table(schools_sa_sf$population_group)

mixed_groups_pop <- sapply(
  sim_groups_pop,
  function(idx) {
    length(unique(schools_sa_sf$high_pressure[idx])) > 1
  }
)

sum(mixed_groups_pop)

sum(lengths(sim_groups_pop)[mixed_groups_pop])

sum(lengths(sim_groups_pop)[mixed_groups_pop]) /
  nrow(schools_sa_sf)

# 7. Population-adjusted Monte Carlo simulations

set.seed(123)

sim_intensity_pop <- replicate(999, {

  sim_high <- schools_sa_sf$high_pressure

  for (idx in sim_groups_pop) {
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

relative_intensity_pop <- data.frame(
  distance = density_all$x,
  probability = relative_intensity$probability,
  sim_mean = rowMeans(sim_intensity_pop),
  lower = apply(sim_intensity_pop, 1, quantile, 0.025),
  upper = apply(sim_intensity_pop, 1, quantile, 0.975)
)

dim(sim_intensity_pop)

# 8. Global Monte Carlo test

all_curves_pop <- cbind(
  relative_intensity$probability,
  sim_intensity_pop
)

curve_mean_pop <- rowMeans(all_curves_pop)
curve_sd_pop <- apply(all_curves_pop, 1, sd)

valid_pop <- is.finite(curve_mean_pop) &
  is.finite(curve_sd_pop) &
  curve_sd_pop > 0

standardized_curves_pop <- sweep(
  all_curves_pop[valid_pop, , drop = FALSE],
  1,
  curve_mean_pop[valid_pop],
  "-"
)

standardized_curves_pop <- sweep(
  standardized_curves_pop,
  1,
  curve_sd_pop[valid_pop],
  "/"
)

global_stats_pop <- apply(
  abs(standardized_curves_pop), 2, max
)

observed_stat_pop <- global_stats_pop[1]
sim_stats_pop <- global_stats_pop[-1]

p_value_pop <- (
  1 + sum(sim_stats_pop >= observed_stat_pop)
) / (length(sim_stats_pop) + 1)

observed_stat_pop
p_value_pop

# 9. Assess retained spatial autocorrelation

set.seed(123)

pilot_moran_pop <- replicate(99, {

  sim_high <- schools_sa_sf$high_pressure

  for (idx in sim_groups_pop) {
    sim_high[idx] <- sample(sim_high[idx])
  }

  moran.test(
    as.numeric(sim_high),
    schools_listw
  )$estimate[1]
})

summary(pilot_moran_pop)

# 10. Plot population-adjusted relative intensity

ggplot(relative_intensity_pop, aes(x = distance)) +
  geom_ribbon(
    aes(ymin = lower, ymax = upper),
    fill = "grey80"
  ) +
  geom_line(
    aes(y = sim_mean),
    linetype = "dashed",
    color = "black"
  ) +
  geom_line(
    aes(y = probability),
    color = "red",
    linewidth = 1
  ) +
  labs(
    title = "Population-stratified sensitivity analysis",
    subtitle = "10 km blocks and local population quartiles",
    x = "Distance to nearest mission station (km)",
    y = "Probability of high staffing pressure"
  ) +
  theme_minimal()

# 11. Save population sensitivity results

save(
  relative_intensity_pop,
  observed_stat_pop,
  p_value_pop,
  pilot_moran_pop,
  file = "population_results.RData"
)

# 12. Map population distribution

population_map <- as.data.frame(
  population,
  xy = TRUE,
  na.rm = TRUE
)

names(population_map)[3] <- "population"

ggplot() +
  geom_raster(
    data = population_map,
    aes(x = x, y = y, fill = population)
  ) +
  geom_sf(
    data = sa_sf,
    fill = NA,
    color = "grey40",
    linewidth = 0.3
  ) +
  scale_fill_viridis_c(
  trans = "log1p",
  breaks = c(0, 10, 100, 1000, 10000),
  name = "Population\nper grid cell"
) +
  coord_sf(
    xlim = c(16, 33),
    ylim = c(-35, -22),
    expand = FALSE
  ) +
  labs(
    title = "Population Distribution in South Africa",
    subtitle = "WorldPop, 2023",
    x = NULL,
    y = NULL
  ) +
  theme_minimal()

# 13. Save population distribution map

ggsave(
  "images/population-distribution.png",
  width = 8,
  height = 6,
  dpi = 300
)

# 14. Population-stratified denominational comparison

set.seed(123)

sim_diff_pop <- replicate(999, {

  sim_high <- schools_sa_sf$high_pressure

  for (idx in sim_groups_pop) {
    sim_high[idx] <- sample(sim_high[idx])
  }

  catholic_sim <- density(
    schools_sa_sf$catholic_dist_km[sim_high],
    bw = density_all$bw,
    from = 0,
    to = 50,
    n = 512
  )

  protestant_sim <- density(
    schools_sa_sf$protestant_dist_km[sim_high],
    bw = density_all$bw,
    from = 0,
    to = 50,
    n = 512
  )

  catholic_intensity <- mean(sim_high) *
    catholic_sim$y / catholic_all$y

  protestant_intensity <- mean(sim_high) *
    protestant_sim$y / protestant_all$y

  protestant_intensity - catholic_intensity
})

dim(sim_diff_pop)

# 15. Global test for population-stratified
# denominational comparison

all_diff_pop <- cbind(observed_diff, sim_diff_pop)

diff_mean_pop <- rowMeans(all_diff_pop)
diff_sd_pop <- apply(all_diff_pop, 1, sd)

valid_diff_pop <- is.finite(diff_mean_pop) &
  is.finite(diff_sd_pop) &
  diff_sd_pop > 0

standardized_diff_pop <- sweep(
  all_diff_pop[valid_diff_pop, , drop = FALSE],
  1,
  diff_mean_pop[valid_diff_pop],
  "-"
)

standardized_diff_pop <- sweep(
  standardized_diff_pop,
  1,
  diff_sd_pop[valid_diff_pop],
  "/"
)

global_diff_stats_pop <- apply(
  abs(standardized_diff_pop),
  2,
  max
)

observed_diff_stat_pop <- global_diff_stats_pop[1]
sim_diff_stats_pop <- global_diff_stats_pop[-1]

p_value_diff_pop <- (
  1 + sum(sim_diff_stats_pop >= observed_diff_stat_pop)
) / (length(sim_diff_stats_pop) + 1)

observed_diff_stat_pop
p_value_diff_pop

# 16. Population-stratified denominational plot

denom_results_pop <- data.frame(
  distance = catholic_all$x,
  difference = observed_diff,
  sim_mean = rowMeans(sim_diff_pop),
  lower = apply(sim_diff_pop, 1, quantile, 0.025),
  upper = apply(sim_diff_pop, 1, quantile, 0.975)
)

ggplot(denom_results_pop, aes(x = distance)) +
  geom_ribbon(
    aes(ymin = lower, ymax = upper),
    fill = "grey80"
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dotted"
  ) +
  geom_line(
    aes(y = sim_mean),
    linetype = "dashed",
    color = "black"
  ) +
  geom_line(
    aes(y = difference),
    color = "darkgreen",
    linewidth = 1
  ) +
  labs(
    title = "Population-stratified denominational comparison",
    x = "Distance to nearest mission station (km)",
    y = "Difference in probability (Protestant - Catholic)"
  ) +
  theme_minimal()

# 17. Save population-stratified analysis results

save(
  relative_intensity_pop,
  observed_stat_pop,
  p_value_pop,
  pilot_moran_pop,
  denom_results_pop,
  observed_diff_stat_pop,
  p_value_diff_pop,
  file = "population_results.RData"
)

ggsave(
  "images/denominational-population.png",
  width = 8,
  height = 5,
  dpi = 300
)