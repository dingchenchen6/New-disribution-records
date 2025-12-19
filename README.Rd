
\name{README}
\alias{README}
\title{README: R Scripts for Analyses of New Mammal Records in China}
\description{
This README file documents the purpose and content of each R script used in the manuscript titled "Taxonomic, spatiotemporal patterns and ecological correlates of new mammal distribution records in China" (submitted to Global Ecology and Biogeography, 2025). The scripts correspond to the analyses presented in the main text and supplementary materials.
}
\details{
\strong{1. Species_level_BPGLMM_analyses.R} \\
Conducts Bayesian Phylogenetic Generalized Linear Mixed Models (BPGLMM) using the 'brms' package to test the effects of ecological, environmental, and anthropogenic predictors on the probability of new mammal distribution records at the species level.

\strong{1.1 ChiSq_Categorical_variables.R} \\
Performs Chi-square tests and standardized residuals analyses on categorical traits (e.g., activity pattern, endemism, IUCN status, human use) to test for their association with new records.

\strong{2. Provincial_level_analyses.R} \\
Implements province-level regressions to examine the effects of historical and current survey efforts, species richness, GDP, area, and habitat heterogeneity on the number of new records per province. Includes partial regression analysis and hierarchical partitioning.

\strong{3. Directional_distributions_radar.R} \\
Creates radar plots visualizing the directional bias of new records along the periphery of known species ranges.

\strong{3.1 Directional_distributions_Chi_analyses.R} \\
Conducts Chi-square tests for non-random distribution of new records along compass directions relative to species' historical range boundaries.


All scripts were written in R version 4.4.1. For any questions or code-related queries, please contact the corresponding author.
}
\author{
Chenchen Ding
}
\date{
2025-07-01
}
