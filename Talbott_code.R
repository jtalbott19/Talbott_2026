#### BLRT Photo Analysis - Jason Talbott

library(tidyverse)
library(lme4)
library(lmerTest)
library(emmeans)
library(irr)
library(vegan)
library(ggrepel)
library(cluster)
library(patchwork)

set.seed(123)

df <- read.csv("Talbott_data.csv")

tracts <- c("alula", "p_covs", "s_covs", "primaries", "secondaries")

df <- df %>%
  mutate(
    season     = factor(season, levels = c("AugSep", "AprMay", "JunJul")),
    bird_group = factor(bird_group),
    photo_id   = factor(photo_id),
    reviewer   = factor(reviewer)
  )

# Photo-level means; tract means with fewer than 3 reviewer scores treated as missing
min_reviewers <- 3

photo_means <- df %>%
  group_by(photo_id, bird_group, season) %>%
  summarise(
    across(all_of(tracts), \(x) {
      valid <- x[!is.na(x)]
      if (length(valid) >= min_reviewers) mean(valid) else NA_real_
    }),
    .groups = "drop"
  )

#Check consistency across the three OR photos

or_photo_means <- photo_means %>%
  filter(bird_group == "OR") %>%
  select(photo_id, all_of(tracts))

print(or_photo_means)

# Pairwise distances among the three OR photos
# Pairwise-complete Euclidean distance between two score vectors
pairwise_dist <- function(v1, v2) {
  keep <- !is.na(v1) & !is.na(v2)
  if (sum(keep) == 0) return(NA)
  sqrt(sum((v1[keep] - v2[keep])^2))
}

or_photo_ids <- unique(or_photo_means$photo_id)

or_internal_dists <- combn(or_photo_ids, 2, simplify = FALSE) %>%
  map_dfr(function(p) {
    v1 <- or_photo_means %>% filter(photo_id == p[1]) %>% select(all_of(tracts)) %>% unlist()
    v2 <- or_photo_means %>% filter(photo_id == p[2]) %>% select(all_of(tracts)) %>% unlist()
    tibble(photo1 = p[1], photo2 = p[2], dist = pairwise_dist(v1, v2))
  })

print(or_internal_dists)

cat(sprintf("Mean within-OR distance: %.3f\n", mean(or_internal_dists$dist, na.rm = TRUE)))

# Shared plotting aesthetics
group_colors <- c(
  "ML AugSep" = "#4A7C59",
  "ML AprMay" = "gray50",
  "ML JunJul" = "#A0522D",
  "CA"        = "#E07B39",
  "OR"        = "#5B8DB8"
)

group_shapes <- c(
  "ML AugSep" = 21,   # filled circle
  "ML AprMay" = 22,   # filled square
  "ML JunJul" = 23,   # filled diamond
  "CA"        = 24,   # filled triangle (up)
  "OR"        = 25    # filled triangle (down)
)
tract_labels <- c(
  alula       = "Alula",
  p_covs      = "P. coverts",
  s_covs      = "S. coverts",
  primaries   = "Primaries",
  secondaries = "Secondaries"
)

# REVIEWER COVERAGE CHECK
coverage_check <- df %>%
  group_by(photo_id, bird_group, season) %>%
  summarise(across(all_of(tracts), \(x) sum(!is.na(x))), .groups = "drop") %>%
  arrange(bird_group, season, photo_id)

print(coverage_check)

sparse_combos <- coverage_check %>%
  pivot_longer(cols = all_of(tracts), names_to = "tract", values_to = "n_reviewers") %>%
  filter(n_reviewers < min_reviewers) %>%
  arrange(bird_group, season, photo_id, tract)

print(sparse_combos)

# INTER-RATER RELIABILITY

icc_results <- map_dfr(tracts, function(t) {
  wide <- df %>%
    filter(!is.na(.data[[t]])) %>%
    select(photo_id, reviewer, all_of(t)) %>%
    pivot_wider(names_from = reviewer, values_from = all_of(t)) %>%
    select(-photo_id) %>%
    filter(rowSums(!is.na(.)) >= 2)
  icc_res <- icc(wide, model = "twoway", type = "agreement", unit = "average")
  tibble(tract = t, icc = icc_res$value, icc_lower = icc_res$lbound, icc_upper = icc_res$ubound)
})

print(icc_results)

fig_icc <- ggplot() +
  geom_errorbar(
    data = icc_results %>% mutate(tract = factor(tract, levels = rev(tracts))),
    aes(y = tract, xmin = icc_lower, xmax = icc_upper),
    width = 0.2, color = "gray50", orientation = "y"
  ) +
  geom_point(
    data = icc_results %>% mutate(tract = factor(tract, levels = rev(tracts))),
    aes(x = icc, y = tract),
    color = "steelblue", shape = 16, size = 3
  ) +
  geom_vline(xintercept = 0.75, linetype = "dashed", color = "gray40", alpha = 0.7) +
  scale_x_continuous(limits = c(0.4, 1.05)) +
  scale_y_discrete(labels = tract_labels) +
  labs(x = "ICC (average measures)", y = NULL) +
  theme_classic() +
  theme(axis.text.y = element_text(size = 10))

fig_icc

# FEATHER WEAR COMPARISON - BOOTSTRAPPED CONFIDENCE INTERVALS

bootstrap_ci <- function(data, tract, n_boot = 10000) {
  scores <- data %>% filter(!is.na(.data[[tract]])) %>% pull(.data[[tract]])
  n <- length(scores)
  boot_means <- replicate(n_boot, mean(sample(scores, n, replace = TRUE)))
  tibble(
    tract = tract, n = n, mean = mean(scores),
    lower = quantile(boot_means, 0.025),
    upper = quantile(boot_means, 0.975),
    note  = "bootstrapped 95% CI"
  )
}

boot_ml_augsep <- map_dfr(tracts, \(t) bootstrap_ci(filter(df, bird_group == "ML", season == "AugSep"), t)) %>% mutate(bird_group = "ML AugSep")
boot_ml_aprmay <- map_dfr(tracts, \(t) bootstrap_ci(filter(df, bird_group == "ML", season == "AprMay"), t)) %>% mutate(bird_group = "ML AprMay")
boot_ml_junjul <- map_dfr(tracts, \(t) bootstrap_ci(filter(df, bird_group == "ML", season == "JunJul"), t)) %>% mutate(bird_group = "ML JunJul")
boot_ca        <- map_dfr(tracts, \(t) bootstrap_ci(filter(df, bird_group == "CA"), t))               %>% mutate(bird_group = "CA")
boot_or        <- map_dfr(tracts, \(t) bootstrap_ci(filter(df, bird_group == "OR"), t))               %>% mutate(bird_group = "OR")

boot_all <- bind_rows(boot_ml_augsep, boot_ml_aprmay, boot_ml_junjul, boot_ca, boot_or) %>%
  mutate(
    bird_group = factor(bird_group, levels = c("ML AugSep", "ML AprMay", "ML JunJul", "CA", "OR")),
    tract      = factor(tract, levels = tracts)
  )

overlap_check <- boot_ca %>%
  select(tract, ca_lower = lower, ca_upper = upper, ca_mean = mean) %>%
  left_join(boot_or %>% select(tract, or_mean = mean), by = "tract") %>%
  mutate(or_outside_ca_ci = or_mean < ca_lower | or_mean > ca_upper)

print(overlap_check)

fig_boot <- ggplot(boot_all, aes(y = tract, x = mean,
                                 color = bird_group,
                                 fill  = bird_group,
                                 shape = bird_group)) +
  geom_vline(xintercept = 0:3, color = "gray92", linewidth = 0.4) +
  geom_errorbar(
    aes(xmin = lower, xmax = upper),
    position = position_dodge(0.65), width = 0.3, linewidth = 0.65,
    na.rm = TRUE, orientation = "y"
  ) +
  geom_point(position = position_dodge(0.65), size = 3.5, na.rm = TRUE) +
  scale_color_manual(
    values = group_colors,
    labels = c("ML AugSep" = "ML Aug-Sep", "ML AprMay" = "ML Apr-May",
               "ML JunJul" = "ML Jun-Jul", "CA" = "California", "OR" = "Oregon")
  ) +
  scale_fill_manual(
    values = group_colors,
    labels = c("ML AugSep" = "ML Aug-Sep", "ML AprMay" = "ML Apr-May",
               "ML JunJul" = "ML Jun-Jul", "CA" = "California", "OR" = "Oregon")
  ) +
  scale_shape_manual(
    values = group_shapes,
    labels = c("ML AugSep" = "ML Aug-Sep", "ML AprMay" = "ML Apr-May",
               "ML JunJul" = "ML Jun-Jul", "CA" = "California", "OR" = "Oregon")
  ) +
  scale_x_continuous(
    limits = c(-0.1, 3.35), breaks = 0:3,
    labels = c("0\n(worn)", "1", "2", "3\n(fresh)"), expand = c(0, 0)
  ) +
  scale_y_discrete(labels = tract_labels, limits = rev(levels(boot_all$tract))) +
  guides(
    color = guide_legend(ncol = 1, override.aes = list(size = 3.5)),
    fill  = guide_legend(ncol = 1),
    shape = guide_legend(ncol = 1)
  ) +
  labs(x = "Wear score", y = NULL, color = "Group", fill = "Group", shape = "Group")
  theme_classic(base_size = 12)

fig_boot

# SENSITIVITY ANALYSIS
or_reviewer_long <- df %>%
  filter(bird_group == "OR") %>%
  pivot_longer(cols = all_of(tracts), names_to = "tract", values_to = "score") %>%
  filter(!is.na(score)) %>%
  mutate(tract = factor(tract, levels = tracts))

sensitivity <- map_dfr(tracts, function(t) {
  ca_ci     <- filter(boot_ca, tract == t)
  or_scores <- filter(or_reviewer_long, tract == t) %>% pull(score)
  tibble(
    tract       = t,
    ca_lower    = ca_ci$lower,
    ca_upper    = ca_ci$upper,
    ca_mean     = ca_ci$mean,
    or_mean     = mean(or_scores),
    or_min      = min(or_scores, na.rm = TRUE),
    or_max      = max(or_scores, na.rm = TRUE),
    any_overlap = min(or_scores) <= ca_ci$upper & max(or_scores) >= ca_ci$lower
  )
}) %>% mutate(tract = factor(tract, levels = tracts))

print(sensitivity)

or_score_counts <- or_reviewer_long %>%
  group_by(tract, score) %>%
  summarise(n_reviewers = n(), .groups = "drop") %>%
  mutate(tract = factor(tract, levels = rev(tracts)))

or_summary <- or_reviewer_long %>%
  group_by(tract) %>%
  summarise(or_mean = mean(score), or_min = min(score), or_max = max(score), .groups = "drop") %>%
  mutate(tract = factor(tract, levels = rev(tracts)))

ca_ref <- sensitivity %>% mutate(tract = factor(tract, levels = rev(tracts)))

fig_sens <- ggplot() +
  geom_rect(
    data = ca_ref,
    aes(xmin = ca_lower, xmax = ca_upper,
        ymin = as.numeric(tract) - 0.4, ymax = as.numeric(tract) + 0.4),
    fill = "#E07B39", alpha = 0.15, inherit.aes = FALSE
  ) +
  geom_segment(
    data = ca_ref,
    aes(x = ca_mean, xend = ca_mean,
        y = as.numeric(tract) - 0.4, yend = as.numeric(tract) + 0.4),
    color = "#E07B39", linewidth = 0.9, inherit.aes = FALSE
  ) +
  geom_segment(
    data = or_summary,
    aes(x = or_min, xend = or_max, y = as.numeric(tract), yend = as.numeric(tract)),
    color = "#5B8DB8", linewidth = 1.0
  ) +
  geom_point(
    data = or_summary %>% pivot_longer(c(or_min, or_max), names_to = "end", values_to = "score"),
    aes(x = score, y = as.numeric(tract)),
    color = "#5B8DB8", shape = 16, size = 2
  ) +
  geom_point(
    data = or_score_counts,
    aes(x = score, y = as.numeric(tract), size = n_reviewers),
    color = "#5B8DB8", alpha = 0.5, shape = 16
  ) +
  geom_point(
    data = or_summary,
    aes(x = or_mean, y = as.numeric(tract)),
    color = "#5B8DB8", shape = 15, size = 4
  ) +
  scale_x_continuous(limits = c(-0.2, 3.4), breaks = 0:3,
                     labels = c("0\n(worn)", "1", "2", "3\n(fresh)")) +
  scale_y_continuous(breaks = 1:5,
                     labels = rev(c("Alula", "P. coverts", "S. coverts", "Primaries", "Secondaries"))) +
  scale_size_continuous(range = c(3, 8), breaks = 1:4, name = "No. reviewers") +
  labs(x = "Wear score", y = NULL) +
  theme_classic() +
  theme(axis.text.y = element_text(size = 10), axis.text.x = element_text(size = 9),
        legend.position = "right", legend.title = element_text(size = 9),
        legend.text = element_text(size = 8),
        panel.grid.major.x = element_line(color = "gray92", linewidth = 0.4))

fig_sens

# MULTIVARIATE DISTANCE ANALYSES
or_vec <- photo_means %>%
  filter(bird_group == "OR") %>%
  summarise(across(all_of(tracts), \(x) mean(x, na.rm = TRUE))) %>%
  unlist()

ca_vec <- photo_means %>%
  filter(bird_group == "CA") %>%
  summarise(across(all_of(tracts), \(x) mean(x, na.rm = TRUE))) %>%
  unlist()

observed_dist <- pairwise_dist(or_vec, ca_vec)

# Within-CA pairwise distances
ca_photos    <- photo_means %>% filter(bird_group == "CA")
ca_photo_ids <- unique(ca_photos$photo_id)

null_dists_within_ca <- combn(ca_photo_ids, 2, simplify = FALSE) %>%
  map_dbl(function(p) {
    v1 <- ca_photos %>% filter(photo_id == p[1]) %>% select(all_of(tracts)) %>% unlist()
    v2 <- ca_photos %>% filter(photo_id == p[2]) %>% select(all_of(tracts)) %>% unlist()
    pairwise_dist(v1, v2)
  }) %>% na.omit()

# Between-individual ML AprMay pairwise distances
ml_apr_photos <- photo_means %>% filter(bird_group == "ML", season == "AprMay")
ml_photo_ids  <- unique(ml_apr_photos$photo_id)

null_dists_between <- combn(ml_photo_ids, 2, simplify = FALSE) %>%
  map_dbl(function(p) {
    v1 <- ml_apr_photos %>% filter(photo_id == p[1]) %>% select(all_of(tracts)) %>% unlist()
    v2 <- ml_apr_photos %>% filter(photo_id == p[2]) %>% select(all_of(tracts)) %>% unlist()
    pairwise_dist(v1, v2)
  }) %>% na.omit()

cat(sprintf("Within-CA mean distance:           %.3f (n = %d pairs)\n", mean(null_dists_within_ca), length(null_dists_within_ca)))
cat(sprintf("Between-individual ML AprMay mean: %.3f (n = %d pairs)\n", mean(null_dists_between),   length(null_dists_between)))
cat(sprintf("Observed OR-CA distance:           %.3f\n", observed_dist))

mean_within_ca   <- mean(null_dists_within_ca)
corrected_simple <- observed_dist - mean_within_ca
corrected_quad   <- sqrt(observed_dist^2 - mean_within_ca^2)

cat(sprintf("\nObserved OR-CA distance:                    %.3f\n", observed_dist))
cat(sprintf("Mean within-CA distance (noise estimate):   %.3f\n", mean_within_ca))
cat(sprintf("Noise-corrected OR-CA (simple):             %.3f\n", corrected_simple))
cat(sprintf("Noise-corrected OR-CA (quadrature):         %.3f\n", corrected_quad))
cat(sprintf("Mean between-individual ML distance:        %.3f\n", mean(null_dists_between)))

pct_simple <- mean(null_dists_between <= corrected_simple) * 100
pct_quad   <- mean(null_dists_between <= corrected_quad)   * 100

dist_plot_data <- bind_rows(
  tibble(dist = null_dists_within_ca, type = "Within-CA"),
  tibble(dist = null_dists_between,   type = "Between-individual\nML Apr-May")
) %>%
  mutate(type = factor(type, levels = c("Within-CA", "Between-individual\nML Apr-May")))

fig_dist_corrected <- ggplot(dist_plot_data, aes(x = dist, fill = type)) +
  geom_histogram(binwidth = 0.25, color = "white", alpha = 0.8, position = "identity") +
  geom_vline(xintercept = observed_dist,    color = "firebrick", linewidth = 1.2, linetype = "dashed") +
  geom_vline(xintercept = corrected_simple, color = "firebrick", linewidth = 0.8, linetype = "dotted") +
  geom_vline(xintercept = corrected_quad,   color = "darkred",   linewidth = 0.8, linetype = "dotdash") +
  scale_fill_manual(
    values = c("Within-CA" = "#E07B39", "Between-individual\nML Apr-May" = "gray60"),
    name = NULL
  ) +
  scale_x_continuous(limits = c(0, observed_dist + 0.8),
                     breaks = seq(0, ceiling(observed_dist + 0.8), by = 0.5)) +
  labs(x = "Euclidean distance (pairwise-complete tracts)", y = "Count") +
  theme_classic() +
  theme(legend.position = "top", legend.text = element_text(size = 9),
        panel.grid.major.y = element_line(color = "gray92", linewidth = 0.3))

fig_dist_corrected

# NMDS ORDINATION
nmds_input <- photo_means %>%
  filter(rowSums(!is.na(select(., all_of(tracts)))) >= 2)

nmds_meta <- nmds_input %>% select(photo_id, bird_group, season)

nmds_mat <- nmds_input %>%
  select(all_of(tracts)) %>%
  mutate(across(everything(), \(x) ifelse(is.na(x), mean(x, na.rm = TRUE), x))) %>%
  as.matrix()

nmds_fit <- metaMDS(dist(nmds_mat), k = 2, trymax = 100, trace = FALSE)
cat(sprintf("NMDS stress: %.4f\n", nmds_fit$stress))

nmds_scores <- as.data.frame(scores(nmds_fit, display = "sites")) %>%
  bind_cols(nmds_meta)

fig_nmds <- ggplot(nmds_scores, aes(x = NMDS1, y = NMDS2)) +
  stat_ellipse(data = filter(nmds_scores, bird_group == "ML", season == "AprMay"),
               color = "gray60", linetype = "dashed", level = 0.95) +
  stat_ellipse(data = filter(nmds_scores, bird_group == "CA"),
               color = "#E07B39", linetype = "dashed", level = 0.95) +
  geom_point(data = filter(nmds_scores, bird_group == "ML", season == "AprMay"),
             color = "gray60", shape = 16, size = 2.5) +
  geom_point(data = filter(nmds_scores, bird_group == "CA"),
             color = "#E07B39", shape = 17, size = 4) +
  geom_point(data = filter(nmds_scores, bird_group == "OR"),
             color = "#5B8DB8", shape = 15, size = 5) +
  stat_ellipse(data = filter(nmds_scores, bird_group == "OR"),
                color = "#5B8DB8", linetype = "dashed", level = 0.95) +
  labs(x = "NMDS1", y = "NMDS2") +
  theme_classic() +
  theme(legend.position = "none")

fig_nmds

#Combine figures
fig_combined <- (fig_icc | fig_sens) / (fig_dist_corrected | fig_nmds) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 12, face = "bold"), plot.tag.position = "topleft")

fig_combined

# SEASONAL WEAR ANALYSIS - LMM 
ml_long <- df %>%
  filter(bird_group == "ML") %>%
  pivot_longer(cols = all_of(tracts), names_to = "tract", values_to = "score") %>%
  filter(!is.na(score)) %>%
  mutate(tract = factor(tract))

lmm_models <- map(tracts, function(t) {
  dat <- filter(ml_long, tract == t)
  m <- tryCatch(
    lmer(score ~ season + (1 | photo_id) + (1 | reviewer), data = dat, REML = TRUE),
    error = \(e) NULL
  )
  if (is.null(m) || isSingular(m)) {
    m <- tryCatch(
      lmer(score ~ season + (1 | photo_id), data = dat, REML = TRUE),
      error = \(e) NULL
    )
    if (!is.null(m)) message(paste("Tract", t, ": reviewer RE dropped (singular)"))
  }
  m
}) %>% set_names(tracts)

lmm_coefs <- map_dfr(tracts, function(t) {
  if (is.null(lmm_models[[t]])) return(NULL)
  summary(lmm_models[[t]])$coefficients %>%
    as.data.frame() %>%
    rownames_to_column("term") %>%
    mutate(tract = t)
})

print(lmm_coefs)

lmm_means <- map_dfr(tracts, function(t) {
  if (is.null(lmm_models[[t]])) return(NULL)
  emmeans(lmm_models[[t]], ~ season) %>%
    as.data.frame() %>%
    mutate(tract = t)
}) %>% mutate(tract = factor(tract, levels = tracts))

fig_lmm <- ggplot(lmm_means, aes(x = season, y = emmean, color = tract, 
                                 group = tract, shape = tract)) +
  geom_point(position = position_dodge(0.3), size = 3) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL),
                position = position_dodge(0.3), width = 0.2) +
  geom_line(position = position_dodge(0.3), alpha = 0.4, linetype = "dashed") +
  coord_cartesian(ylim = c(0, 3.65)) +
  scale_y_continuous(breaks = 0:3) +
  scale_x_discrete(labels = c("Aug-Sep", "Apr-May", "Jun-Jul")) +
  scale_color_manual(
    values = c(
      alula       = "#E69F00",
      p_covs      = "#56B4E9",
      s_covs      = "#009E73",
      primaries   = "#0072B2",
      secondaries = "#CC79A7"
    ),
    labels = c(alula = "Alula", p_covs = "P. coverts", s_covs = "S. coverts",
               primaries = "Primaries", secondaries = "Secondaries")
  ) +
  scale_shape_manual(
    values = c(
      alula       = 16,  # filled circle
      p_covs      = 17,  # filled triangle
      s_covs      = 15,  # filled square
      primaries   = 18,  # filled diamond
      secondaries = 8    # asterisk
    ),
    labels = c(alula = "Alula", p_covs = "P. coverts", s_covs = "S. coverts",
               primaries = "Primaries", secondaries = "Secondaries")
  ) +
  labs(x = "Season", y = "Marginal mean wear score (\u00b195% C.I.)", 
       color = "Tract", shape = "Tract") +
  theme_classic(base_size = 12)

fig_lmm

#LMM for AprMay - JunJul difference
aprmay_junjul <- map_dfr(tracts, function(t) {
  if (is.null(lmm_models[[t]])) return(NULL)
  emmeans(lmm_models[[t]], ~ season) %>%
    pairs(adjust = "none") %>%
    as.data.frame() %>%
    filter(contrast == "AprMay - JunJul") %>%
    select(contrast, estimate, SE, df, t.ratio, p.value) %>%
    mutate(tract = t)
}) %>% mutate(tract = factor(tract, levels = tracts))

print(aprmay_junjul)
