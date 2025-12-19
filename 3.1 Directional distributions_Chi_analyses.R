
##########################################################
## R script: Chi-square tests on directional distributions
## Purpose:
## 1. Test if species distributions deviate from uniformity
##    across 8 cardinal/intercardinal directions.
## 2. Analyze both all-taxa combined and major taxonomic orders.
##
## Directions: N, NE, E, SE, S, SW, W, NW
##########################################################

### Step 1: Load necessary data (replace with actual counts)

# Total counts across 8 directions (all taxa combined)

total_counts <- c(92, 25, 59, 14, 18, 7, 19, 20)  # N, NE, E, SE, S, SW, W, NW

# Top three orders (replace with real values)
chiroptera_counts    <- c(42, 15, 31, 7, 9, 3, 6, 7)
rodentia_counts      <- c( 9,  2,  7, 3, 8, 3,10,10)
eulipotyphla_counts  <- c( 6,  2, 10, 2, 8, 3,10, 3)

# Expected probabilities under uniform distribution
expected_probs <- rep(1/8, 8)

### Step 2: Chi-square test for all taxa combined

cat("===== Chi-square Test: All Taxa Combined =====\n")
chisq_all <- chisq.test(total_counts, p = expected_probs)
print(chisq_all)
cat("Expected counts:\n"); print(chisq_all$expected)
cat("Observed counts:\n"); print(chisq_all$observed)

### Step 3: Define helper function for testing each order

run_chi_test <- function(counts_vec, group_name) {
  cat("\n----------------------------------------\n")
  cat("Chi-square test for ", group_name, "\n", sep = "")
  print(counts_vec)
  test_res <- chisq.test(x = counts_vec, p = expected_probs)
  print(test_res)
  return(test_res)
}

### Step 4: Apply tests to the top three orders

chi_chiroptera   <- run_chi_test(chiroptera_counts,   "Chiroptera")
chi_rodentia     <- run_chi_test(rodentia_counts,     "Rodentia")
chi_eulipotyphla <- run_chi_test(eulipotyphla_counts, "Eulipotyphla")

### Step 5: Targeted directional bias tests (e.g., N or E)

# Total number of records
total_records <- sum(total_counts)

## Test for bias toward North
observed_north <- total_counts[1]
observed_non_north <- total_records - observed_north
obs_vector_north <- c(observed_north, observed_non_north)
exp_probs_north <- c(1/8, 7/8)

cat("\n===== Chi-square Test: North vs. Non-North =====\n")
chisq_north <- chisq.test(obs_vector_north, p = exp_probs_north)
print(chisq_north)

## Test for bias toward East
observed_east <- total_counts[3]
observed_non_east <- total_records - observed_east
obs_vector_east <- c(observed_east, observed_non_east)
exp_probs_east <- c(1/8, 7/8)

cat("\n===== Chi-square Test: East vs. Non-East =====\n")
chisq_east <- chisq.test(obs_vector_east, p = exp_probs_east)
print(chisq_east)
##########################################################
## Step 6: Planned one-sided exact binomial tests (+ Holm)
## Purpose:
## - Test a priori focal directions (e.g., North, East)
## - H0: p = 1/8, H1: p > 1/8 (one-sided)
## - Adjust multiple p-values across planned contrasts using Holm
##########################################################

# Total number of records (already computed above as total_records)
# total_records <- sum(total_counts)

# 6.1 Define focal directions (by index in total_counts)
# Here: North = 1st, East = 3rd (N, NE, E, SE, S, SW, W, NW)
focal_idx <- c(North = 1, East = 3)

# 6.2 Run one-sided exact binomial tests for each focal direction
binom_list <- lapply(names(focal_idx), function(dir_name) {
  x <- total_counts[focal_idx[dir_name]]
  n <- total_records
  p0 <- 1/8
  bt <- binom.test(x = x, n = n, p = p0, alternative = "greater")
  data.frame(Direction = dir_name,
             x = x, n = n,
             p0 = p0,
             prop_obs = x / n,
             p_raw = bt$p.value,
             stringsAsFactors = FALSE)
})

binom_df <- do.call(rbind, binom_list)

# 6.3 Holm correction across planned contrasts
binom_df$p_adj_holm <- p.adjust(binom_df$p_raw, method = "holm")

# 6.4 (Optional) Combined North+East contrast (single planned test; no multiplicity if used alone)
x_NE <- total_counts[focal_idx["North"]] + total_counts[focal_idx["East"]]
bt_NE <- binom.test(x = x_NE, n = total_records, p = 2/8, alternative = "greater")
binom_NE <- data.frame(Direction = "North+East",
                       x = x_NE, n = total_records,
                       p0 = 2/8,
                       prop_obs = x_NE / total_records,
                       p_raw = bt_NE$p.value,
                       p_adj_holm = NA_real_,
                       stringsAsFactors = FALSE)

# 6.5 Print tidy outputs
cat("\n===== Planned One-Sided Exact Binomial Tests (Holm-adjusted) =====\n")
print(binom_df)

cat("\n===== Combined Contrast (North+East) =====\n")
print(binom_NE)



##########################################################
## End of script
## Author: [ Chenchen Ding]
## Last updated: [20-07-2025]
## Save as: ChiSquare_Direction_Distribution.R
##########################################################
