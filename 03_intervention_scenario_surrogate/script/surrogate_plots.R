# =============================================================================
# Surrogate figures (ported from INFORM-HIV-Analysis surrogate_plots.Rmd)
# -----------------------------------------------------------------------------
# Inputs  (../output/):          surrogate.Rdata  (from surrogate.R)
#         (../data/checkpoint/): incidence_data.csv, proportion_summary.csv
#                                (simulated history, years 1-20, of the 100 checkpoints)
# Outputs (../output/):
#   surrogate_prevalence.png                                  composite surrogate, 4 scenarios
#   surrogate_prevalence_all_instances_with_checkpoint_wsc.png  per-checkpoint surrogates + history
#   predicted_incidence_heatmap_with_uncertainty_wsc.png      year-30 incidence over (ART, PrEP)
#
# Run surrogate.R first, then with script/ as the working directory:
#   cd 03_intervention_scenario_surrogate/script && Rscript surrogate_plots.R
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2); library(data.table); library(hetGP); library(dplyr)
})
source("common_theme.R")   # theme_winter(), save_winter()

out_dir <- "../output"; ckpt_dir <- "../data/checkpoint"
load(file.path(out_dir, "surrogate.Rdata"))  # gp_prevalence_fit, gp_incidence_fit, predict_* helpers

# ---- time x scenario x samples array -> long data.table ---------------------
samples_to_long <- function(pred_samples, time_offset = 20) {
  nt <- dim(pred_samples)[1L]; nsc <- dim(pred_samples)[2L]; nsamps <- dim(pred_samples)[3L]
  rbindlist(lapply(seq_len(nsc), function(s) {
    dt_s <- as.data.table(matrix(pred_samples[, s, ], nrow = nt, ncol = nsamps))
    setnames(dt_s, paste0("samp", seq_len(nsamps)))
    dt_s[, time := time_offset + seq_len(nt)]
    dt_s <- melt(dt_s, id.vars = "time", variable.name = "sample", value.name = "value")
    dt_s[, sample := as.integer(sub("samp", "", sample))]
    dt_s[, scenario := s]
    dt_s
  }))
}

# =============================================================================
# 1. Composite surrogate prevalence at 4 scenarios
# =============================================================================
plot_surrogate_timeseries <- function(
  pred_samples, art_prep_reduc, time_offset = 0, n_bg = 100,
  label_fn = function(r) paste0("art = ", r[1]*100, "% , prep = ", r[2]*100, "%"),
  facet_ncol = 2, title = NULL, ylab = "predicted prevalence",
  show_background = TRUE, seed = NULL, legend_position = "right") {

  if (!is.array(pred_samples) || length(dim(pred_samples)) != 3L)
    stop("pred_samples must be a 3D array: time x scenario x samples")
  nsc <- dim(pred_samples)[2L]; nsamps <- dim(pred_samples)[3L]
  if (!is.null(seed)) set.seed(seed)

  dt_all <- samples_to_long(pred_samples, time_offset)

  # background trajectories per scenario
  samples_keep <- lapply(seq_len(nsc), function(i) sample(seq_len(nsamps), min(n_bg, nsamps)))
  dt_bg <- rbindlist(lapply(seq_len(nsc), function(s) dt_all[scenario == s & sample %in% samples_keep[[s]]]))

  # mean and 90% CI by scenario & time
  stats <- dt_all[, .(mean  = mean(value, na.rm = TRUE),
                      lower = quantile(value, 0.05, na.rm = TRUE),
                      upper = quantile(value, 0.95, na.rm = TRUE)), by = .(scenario, time)]

  scenario_labels <- data.table(scenario = seq_len(nsc), label = apply(as.matrix(art_prep_reduc), 1, label_fn))
  dt_bg <- merge(dt_bg, scenario_labels, by = "scenario", all.x = TRUE)
  stats <- merge(stats, scenario_labels, by = "scenario", all.x = TRUE)

  p <- ggplot()
  if (show_background)
    p <- p + geom_line(data = dt_bg, aes(x = time, y = value, group = sample, color = "Individual trajectories"),
                       alpha = 0.6, show.legend = TRUE)
  p +
    geom_ribbon(data = stats, aes(x = time, ymin = lower, ymax = upper, fill = "90% CI"),
                alpha = 0.25, show.legend = TRUE) +
    geom_line(data = stats, aes(x = time, y = mean, color = "Mean trajectory"),
              linewidth = 0.9, show.legend = TRUE) +
    facet_wrap(~ label, ncol = facet_ncol) +
    scale_color_manual(name = NULL, values = c("Individual trajectories" = "lightgrey", "Mean trajectory" = "steelblue")) +
    scale_fill_manual(name = NULL, values = c("90% CI" = "steelblue")) +
    guides(fill = guide_legend(order = 1), color = guide_legend(order = 2)) +
    scale_x_continuous(
      breaks = function(x) {
        start <- ceiling(min(x) / 2) * 2; end <- floor(max(x) / 2) * 2
        if (start > end) seq(round(min(x)), round(max(x)), by = 1) else seq(start, end, by = 2)
      },
      minor_breaks = NULL) +
    labs(x = "Year", y = ylab, title = title) +
    theme_bw() +
    theme(legend.position = legend_position)
}

art_prep_reduc <- rbind(c(-0.6, -0.4), c(-0.5, -0.2), c(-0.2, -0.6), c(-0.2, -0.2))
pred_samples_prevalence <- predict_hiv_composite_surrogate(art_prep_reduc, gp_prevalence_fit,
                                                           n_samples_per_checkpoint = 50)
p_prevalence <- plot_surrogate_timeseries(pred_samples_prevalence, art_prep_reduc, time_offset = 20,
                                          ylab = "predicted mean HIV prevalence", seed = 1)
ggsave(file.path(out_dir, "surrogate_prevalence.png"), p_prevalence, width = 10, height = 5)

# =============================================================================
# 2. Per-checkpoint surrogates for all 100 checkpoints, with checkpoint history
#    (surrogate i is the emulator of checkpoint instance i)
# =============================================================================
incidence_prevalence <- left_join(read.csv(file.path(ckpt_dir, "incidence_data.csv")),
                                  read.csv(file.path(ckpt_dir, "proportion_summary.csv")),
                                  by = c("instance", "ycat"))

time_offset <- 20
art_prep_reduc <- rbind(c(-0.6, -0.4))
art_prep_reduc_01 <- matrix(apply(art_prep_reduc, 2, function(x) (x + 0.75) / 0.75), nrow = 1)
instance_nums <- 1:100
highlight <- c(1, 34, 39, 68, 87)

pred_samples <- lapply(instance_nums, function(i)
  predict_hiv_single_surrogate(art_prep_reduc_01, gp_prevalence_fit[[i]], n_samples = 100))
nsc <- dim(pred_samples[[1]])[2L]; nsamps <- dim(pred_samples[[1]])[3L]

dt_plot <- rbindlist(lapply(seq_along(pred_samples), function(i) {
  if (!all(dim(pred_samples[[i]]) == dim(pred_samples[[1]]))) stop("All pred_samples must have the same dimensions")
  d <- samples_to_long(pred_samples[[i]], time_offset)
  d[, .(instance = instance_nums[i], time, value, scenario, sample)]
}))

# carry the last checkpoint point into each surrogate trajectory so lines connect
last_points <- incidence_prevalence %>% filter(instance %in% instance_nums) %>%
  group_by(instance) %>% slice_tail(n = 1) %>% ungroup() %>%
  select(instance, ycat, mean_hiv_prevalence) %>%
  rename(time = ycat, value = mean_hiv_prevalence)
last_points <- merge(data.frame(last_points), expand.grid(scenario = 1:nsc, sample = 1:nsamps))
last_points$instance <- as.integer(last_points$instance)
dt_plot <- rbind(dt_plot, last_points, use.names = TRUE)

dt_plot[, instance_colored := ifelse(instance %in% highlight, instance, 100)]

hline_df <- tibble(xstart = 16, xend = 20, y = 29.4)   # ground-truth prevalence
scenario_label <- sprintf("ART: %+.0f%%\nPrEP: %+.0f%%", art_prep_reduc[1, 1] * 100, art_prep_reduc[1, 2] * 100)
annotation_df <- data.frame(x = time_offset + 0.5, y = max(dt_plot$value, na.rm = TRUE), label = scenario_label)

highlight_colors <- scales::hue_pal()(length(highlight))
names(highlight_colors) <- as.character(highlight)

dt_highlight <- dt_plot[instance_colored != 100]
dt_grey      <- dt_plot[instance_colored == 100]
p_all <- ggplot() +
  geom_line(data = dt_grey, aes(x = time, y = value, group = interaction(instance, sample), color = "Others"), alpha = 0.1) +
  geom_line(data = dt_highlight, aes(x = time, y = value, group = interaction(instance, sample),
            color = factor(instance_colored)), alpha = 0.4) +
  labs(x = "Year", y = "predicted mean HIV prevalence", color = "Instance") +
  scale_color_manual(name = "Instance", values = c(highlight_colors, "Others" = "grey90"),
                     labels = c(as.character(highlight), "Others")) +
  guides(color = guide_legend(override.aes = list(alpha = 1))) +
  geom_line(data = subset(incidence_prevalence, instance %in% instance_nums),
            aes(x = ycat, y = mean_hiv_prevalence, group = instance), color = "grey95", linewidth = 1) +
  geom_line(data = subset(incidence_prevalence, instance %in% highlight),
            aes(x = ycat, y = mean_hiv_prevalence, group = instance), color = "grey80", linewidth = 1) +
  geom_vline(xintercept = 20, linetype = "dashed", color = "black") +
  annotate("text", x = 20, y = max(dt_plot$value, na.rm = TRUE), label = "Checkpoint",
           color = "black", angle = 90, vjust = -0.5, hjust = 1.1) +
  geom_text(data = annotation_df, aes(x = x, y = y, label = label),
            color = "black", hjust = 0, vjust = 1, size = 3.5, inherit.aes = FALSE) +
  geom_segment(data = hline_df, aes(x = xstart, xend = xend, y = y, yend = y), color = "red",
               linewidth = 1, inherit.aes = FALSE) +
  scale_x_continuous(expand = c(0, 0)) +
  coord_cartesian(xlim = c(16, 30)) +
  theme_winter() +
  theme(legend.position = "top", legend.direction = "horizontal", legend.box = "horizontal")
save_winter(p_all, "surrogate_prevalence_all_instances_with_checkpoint_wsc", width = 4.7, height = 5.7, dir = out_dir)

# =============================================================================
# 3. Year-30 incidence heatmap over (ART, PrEP) reductions, mean ± 1.96 sd
# =============================================================================
ngrid <- 10
newX <- seq(-0.75, 0, length.out = ngrid)
newX_grid <- as.matrix(expand.grid(newX, newX))

predict_incidence <- predict_hiv_composite_surrogate(newX_grid, gp_incidence_fit, n_samples_per_checkpoint = 50)
mean_incidence <- apply(predict_incidence, c(1, 2), mean)
ci_incidence   <- apply(predict_incidence, c(1, 2), function(x) 1.96 * sd(x))

plot_dt <- data.table(expand.grid(art_reduction = newX, prep_reduction = newX),
                      mean_incidence = as.vector(mean_incidence[10, ]),
                      ci_incidence   = as.vector(ci_incidence[10, ]))
dy <- diff(range(plot_dt$prep_reduction)) / (ngrid - 1)   # vertical step between grid rows

p_heatmap <- ggplot(plot_dt, aes(x = art_reduction, y = prep_reduction, fill = mean_incidence)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.2f", mean_incidence)), color = "white", fontface = "bold", size = 3,
            position = position_nudge(y = dy * 0.18)) +
  geom_text(aes(label = sprintf("±%.2f", ci_incidence)), color = "white", size = 2.5,
            position = position_nudge(y = -dy * 0.18)) +
  scale_x_continuous(labels = function(x) paste0(x * 100, "%"), expand = c(0, 0)) +
  scale_y_continuous(labels = function(x) paste0(x * 100, "%"), expand = c(0, 0)) +
  scale_fill_gradient(low = "blue", high = "red", name = "Average\nincidence") +
  labs(title = "", x = "ART reduction", y = "PrEP reduction") +
  theme_winter() +
  theme(legend.position = "top", legend.direction = "horizontal", legend.box = "horizontal")
save_winter(p_heatmap, "predicted_incidence_heatmap_with_uncertainty_wsc", width = 5, height = 6, dir = out_dir)
