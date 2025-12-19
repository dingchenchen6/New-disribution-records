# ===========================
# STEP 1: Load Required Packages
# ===========================
library(dplyr)
library(car)
library(performance)
library(ggplot2)
library(ggpubr)
library(MuMIn)
library(glmm.hp)
library(patchwork)
library(cowplot)
library(eoffice)
library(MASS)

# ===========================
# STEP 2: Load and Preprocess Data
# ===========================
Province_variables <- read.csv("Province_variables.csv")

# Normalize survey effort and calculate density-based variables
Province_variables$Previous <- Province_variables$Previous / (Province_variables$Area * Province_variables$Richness)
Province_variables$Current  <- Province_variables$Current  / (Province_variables$Area * Province_variables$Richness)
Province_variables$Richness_density <- Province_variables$Richness / Province_variables$Area
Province_variables$Habitat_density  <- Province_variables$Habitat / Province_variables$Area

# Apply log/sqrt transformation and standardization
Province_scaled <- Province_variables %>%
  mutate(
    across(c(Area, Previous, Richness, Richness_density, Current, current, GDP_per), log1p),
    across(c(Habitat, Habitat_density), sqrt)
  ) %>%
  mutate(
    across(c(Area, Previous, Richness, Richness_density, Current, current,
             GDP_per, Habitat, habitat_heterogeneity, habitat, Habitat_density), scale)
  )

# ===========================
# STEP 3: Fit Regression Models (Poisson, Quasipoisson, NB)
# ===========================
# Standard multiple linear regression for baseline
model_lm <- lm(New_records ~ Previous + Richness + Current + GDP_per + Area + Habitat, data = Province_scaled)

# GLM with Poisson and Quasipoisson
model_p <- glm(New_records ~ Previous + Richness + Current + GDP_per + Area + Habitat,
               data = Province_scaled, family = poisson())
model_q <- glm(New_records ~ Previous + Richness + Current + GDP_per + Area + Habitat,
               data = Province_scaled, family = quasipoisson())

check_overdispersion(model_p)
check_overdispersion(model_q)
# Negative Binomial GLM
model_nb <- glm.nb(New_records ~ Previous + Richness + Current + GDP_per + Area + Habitat,
                   data = Province_scaled)
model_nb1 <- glm.nb(New_records ~ Previous + Richness + Current + GDP_per + Area + habitat_heterogeneity,
                    data = Province_scaled)
check_overdispersion(model_nb)
# Model comparison
AIC(model_p, model_q, model_nb)
BIC(model_p, model_q, model_nb)

# Model summaries and VIF
summary(model_nb)
vif(model_nb)
r2(model_nb)

# ===========================
# STEP 4: Compute Partial Residuals for Partial Regression Plots
# ===========================
# Use GLM or NB model to obtain residuals for predictors and response

compute_partial_residuals <- function(response_var, predictor, other_predictors, data) {
  y_resid <- residuals(glm.nb(as.formula(paste0(response_var, " ~ ", predictor)), data = data))
  x_resid <- residuals(glm.nb(as.formula(paste0(predictor, " ~ ", paste(other_predictors, collapse = " + "))), data = data))
  return(list(y = y_resid, x = x_resid))
}

# List of predictors
predictors <- c("Previous", "Current", "Richness", "GDP_per", "Area", "Habitat")
for (var in predictors) {
  resids <- compute_partial_residuals("New_records", var, setdiff(predictors, var), Province_variables)
  Province_scaled[[paste0(tolower(var), "_residuals")]] <- resids$y
  Province_scaled[[paste0(tolower(var), "_against_others")]] <- resids$x
}

# ===========================
# STEP 5: Generate Partial Regression Plots
# ===========================
plot_partial <- function(data, xvar, yvar, color, label, xlabel, ylabel) {
  ggplot(data, aes_string(x = xvar, y = yvar)) +
    geom_point() +
    geom_smooth(method = "lm", color = color, fill = color) +
    annotate("text", x = max(data[[xvar]], na.rm = TRUE),
             y = max(data[[yvar]], na.rm = TRUE),
             label = label, parse = TRUE, hjust = 1, size = 4) +
    labs(x = xlabel, y = ylabel) +
    theme_bw()
}

# Generate plots
plots <- list()
colors <- c(Previous = "#FFE5B4", Current = "#FC8D59", Richness = "#361918",
            GDP_per = "#B30000", Area = "#ef478a", Habitat = "#d58be8")

for (var in predictors) {
  coef_val <- summary(model_nb)$coefficients[var, "Estimate"]
  p_val <- summary(model_nb)$coefficients[var, "Pr(>|z|)"]
  label <- paste0("italic(beta)==", round(coef_val, 3), "*','~~italic(p)==", signif(p_val, 2))
  xname <- paste0(tolower(var), "_against_others")
  yname <- paste0(tolower(var), "_residuals")
  plots[[var]] <- plot_partial(Province_scaled, xname, yname, colors[[var]], label,
                               paste("Residuals (", var, " against others)", sep = ""),
                               "Residuals (New records)")
}

# ===========================
# STEP 6: Coefficient Plot
# ===========================
result <- as.data.frame(summary(model_nb)$coefficients)
result$index <- rownames(result)
result <- result[-1, ]
result$index <- factor(result$index, levels = predictors)

new_labels <- c(
  "Richness" = "Species richness",
  "GDP_per" = "Per capita GDP",
  "Area" = "Area",
  "Habitat" = "Habitat heterogeneity",
  "Previous" = "Historical survey efforts",
  "Current" = "Current survey efforts"
)

coef_plot <- ggplot(result, aes(x = index, y = Estimate, color = index)) +
  geom_point(size = 6) +
  geom_errorbar(aes(ymin = Estimate - `Std. Error`, ymax = Estimate + `Std. Error`),
                width = 0.3, linewidth = 1) +
  scale_color_manual(values = colors) +
  coord_flip() +
  geom_hline(yintercept = 0, linetype = 2, linewidth = 1) +
  labs(x = '', y = 'Slope estimate') +
  theme_classic() +
  scale_x_discrete(labels = new_labels[result$index], position = 'top') +
  theme(axis.text = element_text(size = 12), axis.title = element_text(size = 12), legend.position = 'none')

# ===========================
# STEP 7: Variable Importance (glmm.hp)
# ===========================
importance_data <- data.frame(
  perc = c(9.76, 32.97, 41.22, 3.48, 9.01, 3.56),
  b = '',
  index = predictors
)
importance_data$index <- factor(importance_data$index, levels = levels(result$index))

importance_plot <- ggplot(importance_data, aes(x = b, y = perc, fill = index)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = colors) +
  labs(x = 'R² = 0.69', y = 'Relative importance estimates (%)') +
  theme_classic() +
  scale_y_continuous(limits = c(0, 100), expand = c(0, 0)) +
  theme(axis.text = element_text(size = 12), axis.title = element_text(size = 12), legend.position = 'none')

# ===========================
# STEP 8: Combine All Plots and Export
# ===========================
top_plots <- wrap_plots(plots, ncol = 2, nrow = 3) + plot_annotation(tag_levels = 'a')
top_plots <- as.ggplot(top_plots) + theme(aspect.ratio = 1)

# Save partial regression plots
topptx(top_plots, "top_plots.pptx", height = 6, width = 6)

# Save importance + coefficient plots
bottom_plots <- plot_grid(importance_plot, coef_plot, labels = c('g', 'h'), align = 'h', ncol = 2)
topptx(bottom_plots, "bottom_plots.pptx", height = 6, width = 10)

# Combine all
final_plot <- top_plots / bottom_plots + plot_layout(heights = c(3, 1))
final_plot
ggsave("partial_regression.pdf", final_plot, width = 10, height = 12, dpi = 300)
ggsave("partial_regression.png", final_plot, width = 10, height = 12, dpi = 300)
topptx(final_plot, "partial_regression.pptx", height = 6, width = 6)
