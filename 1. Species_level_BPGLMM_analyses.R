# =====================================================
# STEP 1: Load Required Packages
# =====================================================
library(ape)         # Phylogenetic tree processing
library(brms)        # Bayesian GLMM with phylogenetic random effects
library(phytools)    # Tree manipulation
library(dplyr)       # Data manipulation
library(ggplot2)     # Plotting
library(tidyr)       # Data reshaping
library(performance) # R² for brms models
library(tibble)      # For as_tibble()
library(eoffice)     # For exporting plots to PPTX
library(tidybayes)   # Posterior extraction and plotting
library(ggridges)    # Ridge plots

# =====================================================
# STEP 2: Load and Process Phylogenetic Tree
# =====================================================
tree <- read.nexus("mammals.nex")      # Load NEXUS tree file
tree <- multi2di(tree)                 # Resolve polytomies
tree <- compute.brlen(tree)           # Make ultrametric tree

# =====================================================
# STEP 3: Load and Prepare Trait and Environmental Data
# =====================================================
data_all <- read.csv("Chinese_mammals1.csv")
data_all <- left_join(data_all,new_records,by="species")
data_all$species <- as.character(data_all$species)
str(data_all)
#table(data_all$new_records)
# Retain relevant variables only
vars_keep <- c("new_records", "new_records1", "year1", "body_size1", "range_size1",
               "habitat_breadth1", "activity_breadth1", "no_genus1", "Bio1_1", "Bio4_1",
               "Bio12_1", "Bio15_1", "elevation1", "ele_range1", "Human_density1",
               "GDP1", "Accessibility1", "Activity_pattern","IUCN_red_list","Human_use","Endemic","species", "order")
data_all <- na.omit(data_all[, vars_keep])
str(data_all)
# 将变量转换为因子并指定水平顺序

# Activity_pattern: 将 "Diurnal" 放在前面
data_all$Activity_pattern <- factor(data_all$Activity_pattern, 
                                    levels = c("Diurnal", "Crepuscular", "Cathemeral", "Nocturnal"))

# IUCN_red_list: 按照 "LC", "NT", "VU", "EN", "CR", "DD" 排序
data_all$IUCN_red_list <- factor(data_all$IUCN_red_list, 
                                 levels = c("LC", "NT", "VU", "EN", "CR", "DD"))

# Human_use: 将 "No" 放在前面
data_all$Human_use <- factor(data_all$Human_use, 
                             levels = c("No", "Yes"))

# Endemic: 将 "No" 放在前面
data_all$Endemic <- factor(data_all$Endemic, 
                           levels = c("No", "Yes"))
# Subset by taxa
data_nonbat <- subset(data_all, order != "CHIROPTERA")
data_bat    <- subset(data_all, order == "CHIROPTERA")

# =====================================================
# STEP 4: Prepare Covariance Matrix for All Mammals
# =====================================================
species1 <- unique(data_all$species)
tree1 <- drop.tip(tree, setdiff(tree$tip.label, species1))
A1 <- ape::vcv.phylo(tree1, corr = TRUE)

data_all <- data_all[data_all$species %in% rownames(A1), ]
data_all$species <- factor(data_all$species, levels = rownames(A1))

# =====================================================
# STEP 5: Fit brms PGLMM for All Mammals
# =====================================================
prior_brms <- c(
  set_prior("normal(0, 1)", class = "b"),
  set_prior("student_t(3, 0, 1)", class = "sd"),
  set_prior("student_t(3, 0, 1)", class = "Intercept")
)

model_all <- brm(
  new_records ~ year1 + body_size1 + range_size1 + habitat_breadth1 +
    no_genus1 + Bio1_1 + Bio4_1 + Bio12_1 + Bio15_1 +
    elevation1 + ele_range1 + Human_density1 + Accessibility1 +
    (1 | gr(species, cov = A1)),
  data = data_all,
  data2 = list(A1 = A1),
  family = bernoulli(),
  prior = prior_brms,
  chains = 4, cores = 4,
  iter = 4000, warmup = 1000,
  control = list(adapt_delta = 0.95),
  seed = 123
)
model_all_ca <- brm(
  new_records ~  body_size1  + Human_use + IUCN_red_list + Endemic + Activity_pattern +
    (1 | gr(species, cov = A1)),
  data = data_all,
  data2 = list(A1 = A1),
  family = bernoulli(),
  prior = prior_brms,
  chains = 4, cores = 4,
  iter = 4000, warmup = 1000,
  control = list(adapt_delta = 0.95),
  seed = 123
)
summary(model_all_ca)
# =====================================================
# STEP 6: Repeat for Non-flying Mammals and Bats
# =====================================================
# Non-bats
species2 <- unique(data_nonbat$species)
tree2 <- drop.tip(tree, setdiff(tree$tip.label, species2))
A2 <- ape::vcv.phylo(tree2, corr = TRUE)
data_nonbat <- data_nonbat[data_nonbat$species %in% rownames(A2), ]
data_nonbat$species <- factor(data_nonbat$species, levels = rownames(A2))

model_nonbat <- brm(
  new_records ~ year1 + body_size1 + range_size1 + habitat_breadth1 +
    no_genus1 + Bio1_1 + Bio4_1 + Bio12_1 + Bio15_1 +
    elevation1 + ele_range1 + Human_density1 + Accessibility1 +
    (1 | gr(species, cov = A2)),
  data = data_nonbat,
  data2 = list(A2 = A2),
  family = bernoulli(),
  prior = prior_brms,
  chains = 4, cores = 4,
  iter = 4000, warmup = 1000,
  control = list(adapt_delta = 0.95),
  seed = 123
)
summary(model_nonbat)
# Bats
species3 <- unique(data_bat$species)
tree3 <- drop.tip(tree, setdiff(tree$tip.label, species3))
A3 <- ape::vcv.phylo(tree3, corr = TRUE)
data_bat <- data_bat[data_bat$species %in% rownames(A3), ]
data_bat$species <- factor(data_bat$species, levels = rownames(A3))

model_bat <- brm(
  new_records ~ year1 + body_size1 + range_size1 + habitat_breadth1 +
    no_genus1 + Bio1_1 + Bio4_1 + Bio12_1 + Bio15_1 +
    elevation1 + ele_range1 + Human_density1 + Accessibility1 +
    (1 | gr(species, cov = A3)),
  data = data_bat,
  data2 = list(A3 = A3),
  family = bernoulli(),
  prior = prior_brms,
  chains = 4, cores = 4,
  iter = 4000, warmup = 1000,
  control = list(adapt_delta = 0.95),
  seed = 123
)
summary(model_bat)
# =====================================================
# STEP 7: Diagnostics and Posterior Visualization
# =====================================================
# Posterior predictive checks
pp_check(model_all)
pp_check(model_nonbat)
pp_check(model_bat)

# Summary and R²
summary(model_all)
summary(model_nonbat)
summary(model_bat)
bayes_R2(model_all)
bayes_R2(model_nonbat)
bayes_R2(model_bat)

# Extract phylogenetic signal (lambda)
get_lambda <- function(model, group_label) {
  varcor <- as.data.frame(VarCorr(model))
  phylo_sd <- varcor$sd[which(varcor$group == group_label)]
  phylo_var <- phylo_sd^2
  resid_var <- (pi^2) / 3  # For logistic models
  lambda <- phylo_var / (phylo_var + resid_var)
  return(round(lambda, 3))
}

lambda_all <- get_lambda(model_all, "gr(species,A1)")
lambda_nonbat <- get_lambda(model_nonbat, "gr(species,A2)")
lambda_bat <- get_lambda(model_bat, "gr(species,A3)")

cat("Phylogenetic signal (lambda):\n")
cat("  All mammals:", lambda_all, "\n")
cat("  Non-flying mammals:", lambda_nonbat, "\n")
cat("  Bat species:", lambda_bat, "\n")

# Marginal and conditional R²
cat("R² values:\n")
print(r2(model_all))
print(r2(model_nonbat))
print(r2(model_bat))

# =====================================================
# STEP 8: Extract Fixed Effects and Visualize as Forest Plot
# =====================================================
fix_all <- as_tibble(fixef(model_all), rownames = "term") |> mutate(group = "All mammals")
fix_nonbat <- as_tibble(fixef(model_nonbat), rownames = "term") |> mutate(group = "Non-flying mammals")
fix_bat <- as_tibble(fixef(model_bat), rownames = "term") |> mutate(group = "Bat species")

fix_combined <- bind_rows(fix_all, fix_nonbat, fix_bat) %>%
  filter(term != "Intercept") %>%
  rename(estimate = Estimate, lower = Q2.5, upper = Q97.5)

# Replace technical term names
fix_combined$term <- dplyr::recode(as.character(fix_combined$term),
                                   "year1" = "Description year",
                                   "body_size1" = "Body size",
                                   "range_size1" = "Range size",
                                   "habitat_breadth1" = "Habitat breadth",
                                   "no_genus1" = "No. of congeners",
                                   "Bio1_1" = "Bio1",
                                   "Bio4_1" = "Bio4",
                                   "Bio12_1" = "Bio12",
                                   "Bio15_1" = "Bio15",
                                   "elevation1" = "Elevation",
                                   "ele_range1" = "Elevation range",
                                   "Human_density1" = "Human density",
                                   "Accessibility1" = "Accessibility")

# Identify significant estimates
fix_combined$sig <- ifelse(fix_combined$lower < 0 & fix_combined$upper > 0, "sig", "nonsig")

# Forest plot
ggplot(fix_combined, aes(x = term, y = estimate, color = group, shape = sig)) +
  geom_point(position = position_dodge(0.7), size = 2.2, stroke = 1.1, fill = "white") +
  geom_errorbar(aes(ymin = lower, ymax = upper),
                width = 0.2, position = position_dodge(0.7)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  scale_shape_manual(values = c("sig" = 16, "nonsig" = 21)) +
  scale_color_manual(values = c("All mammals" = "#0072B2",
                                "Non-flying mammals" = "#D55E00",
                                "Bat species" = "#228B22")) +
  coord_flip() +
  labs(x = "Predictors", y = "Posterior estimate (log-odds)", shape = "Significance") +
  theme_minimal(base_size = 13) +
  theme(legend.position = "top")

ggsave(filename ="brms_ForestPlot.pdf", width = 6, height = 8)
topptx(filename ="brms_ForestPlot.pptx", width = 6, height = 6)

# =====================================================
# STEP 9: Ridge Plot of Posterior Distributions
# =====================================================
library(tidybayes)
post_all <- as_draws_df(model_all) %>%
  select(starts_with("b_")) %>%
  pivot_longer(cols = everything(),
               names_to = "term",
               values_to = ".value") %>%
  mutate(group = "All mammals")

post_nonbat <- as_draws_df(model_nonbat) %>%
  select(starts_with("b_")) %>%
  pivot_longer(cols = everything(),
               names_to = "term",
               values_to = ".value") %>%
  mutate(group = "Non-flying mammals")

post_bat <- as_draws_df(model_bat) %>%
  select(starts_with("b_")) %>%
  pivot_longer(cols = everything(),
               names_to = "term",
               values_to = ".value") %>%
  mutate(group = "Bat species")
# Combine posterior draws from three models into one dataframe
post_combined <- bind_rows(post_all, post_nonbat, post_bat)
# Clean term names
post_combined$term <- gsub("^b_", "", post_combined$.variable)
post_combined$term <- dplyr::recode(post_combined$term,
                                    "year1" = "Description year",
                                    "body_size1" = "Body size",
                                    "range_size1" = "Range size",
                                    "habitat_breadth1" = "Habitat breadth",
                                    "no_genus1" = "No. of congeners",
                                    "Bio1_1" = "Bio1",
                                    "Bio4_1" = "Bio4",
                                    "Bio12_1" = "Bio12",
                                    "Bio15_1" = "Bio15",
                                    "elevation1" = "Elevation",
                                    "ele_range1" = "Elevation range",
                                    "Human_density1" = "Human density",
                                    "Accessibility1" = "Accessibility")

# Ridge plot
ggplot(post_combined, aes(x = .value, y = term, fill = group)) +
  geom_density_ridges(alpha = 0.7, scale = 1.2) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  scale_fill_manual(values = c("All mammals" = "#0072B2",
                               "Non-flying mammals" = "#D55E00",
                               "Bat species" = "#228B22")) +
  labs(x = "Posterior estimate (log-odds)", y = "Predictors", fill = "Group") +
  theme_minimal(base_size = 13) +
  theme(legend.position = "top")

ggsave("Fig.3a.pdf", width = 6, height = 8)
topptx("brms_RidgePlot.pptx", width = 6, height = 8)


# =====================================================
# STEP 10: Sensitivity Analysis - Zero-Inflated Negative Binomial PGLMM
# =====================================================

# For robustness, we repeat the analysis using a zero-inflated negative binomial model
# (suitable for overdispersed count data with excess zeros), using `new_records1` as response

# ---------------------------
# All Mammals
# ---------------------------
model_all1 <- brm(
  new_records1 ~ year1 + body_size1 + range_size1 + habitat_breadth1 +
    no_genus1 + Bio1_1 + Bio4_1 + Bio12_1 + Bio15_1 +
    elevation1 + ele_range1 + Human_density1 + Accessibility1 +
    (1 | gr(species, cov = A1)),
  data = data_all,
  data2 = list(A1 = A1),
  family = zero_inflated_negbinomial(),
  prior = prior_brms,
  chains = 4, cores = 4,
  iter = 4000, warmup = 1000,
  control = list(adapt_delta = 0.95),
  seed = 123
)
summary(model_all1)

# ---------------------------
# Non-flying Mammals
# ---------------------------
model_nonbat1 <- brm(
  new_records1 ~ year1 + body_size1 + range_size1 + habitat_breadth1 +
    no_genus1 + Bio1_1 + Bio4_1 + Bio12_1 + Bio15_1 +
    elevation1 + ele_range1 + Human_density1 + Accessibility1 +
    (1 | gr(species, cov = A2)),
  data = data_nonbat,
  data2 = list(A2 = A2),
  family = zero_inflated_negbinomial(),
  prior = prior_brms,
  chains = 4, cores = 4,
  iter = 4000, warmup = 1000,
  control = list(adapt_delta = 0.95),
  seed = 123
)
summary(model_nonbat1)

# ---------------------------
# Bats 
# ---------------------------
model_bat1 <- brm(
  new_records1 ~ year1 + body_size1 + range_size1 + habitat_breadth1 +
    no_genus1 + Bio1_1 + Bio4_1 + Bio12_1 + Bio15_1 +
    elevation1 + ele_range1 + Human_density1 + Accessibility1 +
    (1 | gr(species, cov = A3)),
  data = data_bat,
  data2 = list(A3 = A3),
  family = zero_inflated_negbinomial(),
  prior = prior_brms,
  chains = 4, cores = 4,
  iter = 4000, warmup = 1000,
  control = list(adapt_delta = 0.95),
  seed = 123
)
summary(model_bat1)

# =====================================================
# STEP 12: Extract and Visualize Posterior Estimates
# =====================================================

# Extract fixed effects and combine across three model sets
fix_all1 <- as_tibble(fixef(model_all1), rownames = "term") |> mutate(group = "All mammals")
fix_nonbat1 <- as_tibble(fixef(model_nonbat1), rownames = "term") |> mutate(group = "Non-flying mammals")
fix_bat1 <- as_tibble(fixef(model_bat1), rownames = "term") |> mutate(group = "Bat species")

fix_combined1 <- bind_rows(fix_all1, fix_nonbat1, fix_bat1) %>%
  filter(term != "Intercept") %>%
  rename(estimate = Estimate, lower = Q2.5, upper = Q97.5)

# Recode and annotate variables
fix_combined1$term <- as.character(fix_combined1$term)
fix_combined1$term <- dplyr::recode(fix_combined1$term,
                                    "year1" = "Description year",
                                    "body_size1" = "Body size",
                                    "range_size1" = "Range size",
                                    "habitat_breadth1" = "Habitat breadth",
                                    "no_genus1" = "No. of congeners",
                                    "Bio1_1" = "Bio1",
                                    "Bio4_1" = "Bio4",
                                    "Bio12_1" = "Bio12",
                                    "Bio15_1" = "Bio15",
                                    "elevation1" = "Elevation",
                                    "ele_range1" = "Elevation range",
                                    "Human_density1" = "Human density",
                                    "Accessibility1" = "Accessibility")

# Mark significant parameters
fix_combined1$sig <- ifelse(fix_combined1$lower < 0 & fix_combined1$upper > 0, "nonsig", "sig")

# =====================================================
# STEP 13: Plot Forest Plot for Sensitivity Models
# =====================================================

library(ggplot2)
write.csv(fix_combined1, "fix_combined1.csv")

ggplot(fix_combined1, aes(x = term, y = estimate, color = group, shape = sig)) +
  geom_point(position = position_dodge(0.7), size = 2.2, stroke = 1.1, fill = "white") +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.2,
                position = position_dodge(0.7)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  scale_shape_manual(values = c("sig" = 21, "nonsig" = 16)) +
  scale_color_manual(values = c("All mammals" = "#0072B2",
                                "Non-flying mammals" = "#D55E00",
                                "Bat species" = "#228B22")) +
  coord_flip() +
  labs(x = "Predictors", y = "Posterior estimate (log-odds)", shape = "Significance") +
  theme_minimal(base_size = 13) +
  theme(legend.position = "top")

ggsave("Fig.S4.pdf", width = 6, height = 8)
topptx("brms_zero_ForestPlot.pptx", width = 6, height = 8)





# ======== Using MCMCglmm model==============================
# STEP 1: Load required libraries
# =====================================================
library(ape)          # Phylogenetic trees
library(MCMCglmm)     # Bayesian PGLMM modeling
library(brms)         # Alternative Bayesian modeling
library(phytools)     # Phylogenetic tools
library(car)          # Data checking tools
library(MuMIn)        # R² for GLMMs
library(broom)        # Data tidying
library(dplyr)        # Data manipulation
library(knitr)        # Report formatting
library(kableExtra)   # Enhanced tables
library(eoffice)      # Export plots to PPTX
library(ggplot2)      # Plotting
library(tidyr)        # Data reshaping

# STEP 2: Load and process the phylogenetic tree
# =====================================================
tree <- read.nexus("mammals.nex")
tree <- multi2di(tree)                      # Resolve polytomies
tree <- compute.brlen(tree)                # Ensure ultrametricity
phylo_matrix <- inverseA(tree, nodes = "TIPS")$Ainv  # Inverse A matrix for MCMCglmm

# STEP 3: Load and prepare data
# =====================================================
comp.data <- read.csv("comp.data.csv")
comp.data$species <- as.character(comp.data$species)
comp.data <- comp.data[comp.data$species %in% rownames(phylo_matrix), ]

comp.data_new1 <- read.csv("comp.data_new1.csv")
comp.data_new1$species <- as.character(comp.data_new1$species)
comp.data_new1 <- comp.data_new1[comp.data_new1$species %in% rownames(phylo_matrix), ]

# Subset by bat vs. non-bat
data_bat    <- subset(comp.data_new1, order == "CHIROPTERA")
data_nonbat <- subset(comp.data_new1, order != "CHIROPTERA")

# Create dummy variables for activity cycle (diurnal as reference)
comp.data_new1$Activity_cycle <- relevel(as.factor(comp.data_new1$Activity_cycle), ref = "diurnal")
comp.data_new1$nocturnal  <- ifelse(comp.data_new1$Activity_cycle == "nocturnal", 1, 0)
comp.data_new1$cathemeral <- ifelse(comp.data_new1$Activity_cycle == "cathemeral", 1, 0)

# Clean NA values for model input
comp.data_model1 <- na.omit(comp.data_new1[, c(
  "new_records", "year1", "body_size1", "range_size1", "habitat_breadth1",
  "activity_breadth1", "no_genus1", "Bio1_1", "Bio4_1", "Bio12_1", "Bio15_1",
  "elevation1", "Human_density1", "GDP1", "Accessibility1",
  "nocturnal", "cathemeral", "species")])

# STEP 4: Set priors
# =====================================================
prior_mcmc <- list(
  R = list(V = 1, nu = 0.002),
  G = list(G1 = list(V = 1, nu = 0.002))
)

# STEP 5: Fit MCMCglmm models
# =====================================================
MCMC_PGLMM1 <- MCMCglmm(
  new_records ~ year1 + body_size1 + range_size1 + habitat_breadth1 + 
    no_genus1 + Bio1_1 + Bio4_1 + Bio12_1 + Bio15_1 + 
    elevation1 + ele_range_1 + Human_density1 + Accessibility1,
  random = ~ species,
  rcov = ~ units,
  family = "categorical",
  prior = prior_mcmc,
  ginverse = list(species = phylo_matrix),
  data = comp.data_new1,
  nitt = 12000, burnin = 2000, thin = 10
)

MCMC_PGLMM1_1 <- MCMCglmm(
  new_records ~ year1 + body_size1 + range_size1 + habitat_breadth1 + 
    activity_breadth1 + no_genus1 + Bio1_1 + Bio4_1 + Bio12_1 + Bio15_1 +
    elevation1 + Human_density1 + GDP1 + Accessibility1 + nocturnal + cathemeral,
  random = ~ species,
  rcov = ~ units,
  family = "categorical",
  prior = prior_mcmc,
  ginverse = list(species = phylo_matrix),
  data = comp.data_model1,
  nitt = 12000, burnin = 2000, thin = 10
)

MCMC_PGLMM2 <- update(MCMC_PGLMM1, data = data_nonbat)
MCMC_PGLMM3 <- update(MCMC_PGLMM1, data = data_bat)

# STEP 6: Extract fixed effects
# =====================================================
get_fixed_df <- function(model, model_label) {
  fixed <- summary(model)$solutions
  data.frame(
    term = rownames(fixed),
    estimate = fixed[, "post.mean"],
    lower_ci = fixed[, "l-95% CI"],
    upper_ci = fixed[, "u-95% CI"],
    model = model_label
  )
}

combined_df <- bind_rows(
  get_fixed_df(MCMC_PGLMM1, "All mammals"),
  get_fixed_df(MCMC_PGLMM2, "Non-flying mammals"),
  get_fixed_df(MCMC_PGLMM3, "Bat species")
) %>%
  filter(!grepl("(Intercept)", term))

# STEP 7: Recode variable names
# =====================================================
term_mapping <- c(
  "year1" = "Description year", "body_size1" = "Body size", "range_size1" = "Range size",
  "habitat_breadth1" = "Habitat breadth", "activity_breadth1" = "Activity pattern: nocturnal",
  "no_genus1" = "No. of congeners", "Bio1_1" = "Bio1", "Bio4_1" = "Bio4",
  "Bio12_1" = "Bio12", "Bio15_1" = "Bio15", "elevation1" = "Mean elevation",
  "Human_density1" = "Human density", "GDP1" = "GDP", "Accessibility1" = "Accessibility",
  "nocturnal" = "Nocturnal (vs diurnal)", "cathemeral" = "Cathemeral (vs diurnal)"
)
combined_df$term <- recode(combined_df$term, !!!term_mapping)

# STEP 8: Forest plot
# =====================================================
combined_df$model <- factor(combined_df$model, levels = c("All mammals", "Non-flying mammals", "Bat species"))

ggplot(combined_df, aes(x = factor(term, levels = rev(unique(term))), y = estimate, color = model)) +
  geom_point(position = position_dodge(0.6), size = 2) +
  geom_errorbar(aes(ymin = lower_ci, ymax = upper_ci), width = 0.2, position = position_dodge(0.6)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  coord_flip() +
  labs(x = "Predictors", y = "Posterior estimate") +
  scale_color_manual(values = c("All mammals" = "#0072B2", "Non-flying mammals" = "#D55E00", "Bat species" = "#228B22")) +
  theme_minimal() +
  theme(legend.position = "top", legend.title = element_blank())

ggsave("MCMC_ForestPlot.pdf", width = 10, height = 7)
topptx(filename = "MCMC_ForestPlot.pptx", width = 10, height = 7)

# STEP 9: Blomberg’s K phylogenetic signal
# =====================================================
trait_vars <- c("year1", "body_size1", "range_size1", "habitat_breadth1", "activity_breadth1",
                "no_genus1", "Bio1_1", "Bio4_1", "Bio12_1", "Bio15_1",
                "elevation1", "Human_density1", "GDP1", "Accessibility1")

phylo_signal_results <- data.frame()

for (trait in trait_vars) {
  values <- comp.data_new1[[trait]]
  names(values) <- comp.data_new1$species
  values <- values[!is.na(values)]
  sp_in_tree <- intersect(names(values), tree$tip.label)
  values_trimmed <- values[sp_in_tree]
  
  if (length(sp_in_tree) > 5) {
    tree_sub <- drop.tip(tree, setdiff(tree$tip.label, sp_in_tree))
    if (inherits(tree_sub, "phylo")) {
      res <- phylosig(tree_sub, values_trimmed, method = "K", test = TRUE)
      phylo_signal_results <- rbind(phylo_signal_results,
                                    data.frame(Trait = trait, K = res$K, P = res$P))
    }
  }
}

# STEP 10: Estimate phylogenetic signal λ (lambda)
# =====================================================
calc_phylo_signal <- function(model) {
  vcv <- model$VCV
  mean(vcv[, "species"] / (vcv[, "species"] + vcv[, "units"]))
}

lambda_all <- calc_phylo_signal(MCMC_PGLMM1)
lambda_nonbat <- calc_phylo_signal(MCMC_PGLMM2)
lambda_bat <- calc_phylo_signal(MCMC_PGLMM3)

cat("Phylogenetic signal (λ):\n",
    "All mammals:", lambda_all, "\n",
    "Non-flying mammals:", lambda_nonbat, "\n",
    "Bat species:", lambda_bat, "\n")



