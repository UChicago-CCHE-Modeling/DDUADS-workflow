## =====================================
## DDUADS Workflow - Morris Method
## =====================================

library(sensitivity)
library(data.table)
library(ggplot2)

seed <- 1

morris_data_dir <- "../data/250910_morris_screening/"

params <- read.csv(file.path(morris_data_dir, "sensitivity_params.csv"))
p <- nrow(params)   # Number of inputs 
r <- 10 # Number of trials

## =============================
## Generate Morris Design
## =============================

set.seed(seed)
morris_design <- morris(model = NULL, factors = p, r = r, 
                        design = list(type = "oat", levels = r+1, grid.jump = 2),
                        binf = params[, "lb"], bsup = params[, "ub"], 
                        scale = F)

# scaled version
set.seed(seed)                    
morris_design_01 <- morris(model = NULL, factors = p, r = r,
                            design = list(type = "oat", levels = r+1, grid.jump = 2),
                            binf = 0, bsup = 1, 
                            scale = T)                

## =============================
## Import simulation results for Morris design
## =============================


load(paste0(morris_data_dir, "morris_design.rds"))
simout <- fread(paste0(morris_data_dir, "morris_design_outputs.csv"))

## standardize the simulation output
std <- function(x) (x-mean(x))/sd(x)
simout_01 <- copy(simout)
simout_01[, `:=`(avg_incidence_10yr_std = std(avg_incidence_10yr),
                 avg_incidence_5yr_std = std(avg_incidence_5yr),
                 avg_prevalence_10yr_std = std(avg_prevalence_10yr),
                 avg_prevalence_5yr_std = std(avg_prevalence_5yr))]



morris_design_01_sub <- morris_design_01


get_ee <- function(morris_obj, y){
  tell(morris_obj, y)
  mu <- apply(morris_obj$ee, 2, mean)
  mu.star <- apply(morris_obj$ee, 2, function(x) mean(abs(x)))
  sigma <- apply(morris_obj$ee, 2, sd)
  
  return(cbind(mu, mu.star, sigma))
}

m_dt <- data.table()

qois <- c("avg_incidence_10yr", "avg_incidence_5yr", "avg_prevalence_10yr", "avg_prevalence_5yr")
qois <- paste0(qois, "_std")
for (qoi in qois){
  m_dt <- rbind(m_dt, cbind(get_ee(morris_design_01_sub,
                                   unlist(simout_01[, ..qoi], use.names = F)), qoi))
}

m_dt[, `:=`(mu = as.numeric(mu),
            mu.star = as.numeric(mu.star),
            sigma = as.numeric(sigma),
            mu.sigma = as.numeric(mu.star) * as.numeric(sigma),
            param = rep(params$parameter, 4))]

## =============================
## Visualization
## =============================


# Create theta labels in the same order as params$parameter
n_params <- nrow(params)
theta_labels <- setNames(paste0("θ[", seq_len(n_params), "]"), params$parameter)

# Readable QOI labels
qoi_labels <- c(
  "avg_incidence_10yr_std"  = "Avg. Incidence\n(10 years)",
  "avg_incidence_5yr_std"   = "Avg. Incidence\n(5 years)",
  "avg_prevalence_10yr_std" = "Avg. Prevalence\n(10 years)",
  "avg_prevalence_5yr_std"  = "Avg. Prevalence\n(5 years)"
)

plot_dt <- copy(morris_results)
plot_dt[, param_theta := theta_labels[param]]
plot_dt[, qoi_label   := qoi_labels[qoi]]

# Keep factor order matching original parameter order
plot_dt[, param_theta := factor(param_theta, levels = theta_labels)]
plot_dt[, qoi_label   := factor(qoi_label,   levels = qoi_labels)]

# Adaptive text colour: white on dark tiles, black on light tiles
max_val <- max(plot_dt$mu.sigma)
plot_dt[, txt_col := ifelse(mu.sigma > 0.45 * max_val, "white", "black")]

p_musigma2 <- ggplot(plot_dt, aes(x = qoi_label, y = param_theta, fill = mu.sigma)) +
  geom_tile(color = "grey80") +
  geom_text(aes(label = round(mu.sigma, 2), color = txt_col), size = 3.2) +
  scale_fill_distiller(palette = "YlOrRd", direction = 1, name = "μ* × σ") +
  scale_color_identity() +
  scale_y_discrete(
    labels = \(x) parse(text = x),
    limits = rev(levels(plot_dt$param_theta))  # θ1 at top, θ21 at bottom
  ) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x  = element_text(size = 11),
    axis.text.y  = element_text(size = 10),
    axis.title   = element_text(size = 12),
    legend.title = element_text(size = 11)
  ) +
  labs(
    title = "",
    x     = "Quantity of Interest",
    y     = "Parameter"
  )

p_musigma2