
##########################################################
## Contingency analyses for categorical predictors
## - Global test: Pearson’s chi-square; switch to Fisher (MC) if any expected < 5
## - Cell-wise p-values: from Pearson standardized residuals (two-sided) + Holm within table
## - Effect size: Cramér’s V
## - Output: faceted stacked bars with academic labels; optional CSV exports
##
## Input : New_mammal_records.csv
## Needs : categorical predictors + a 0/1 column 'new_records' (or 'New_records')
##########################################################

## =========================
## STEP 0. Load libraries
## =========================
library(dplyr)    # data manipulation
library(tidyr)    # data tidying
library(ggplot2)  # plotting
library(eoffice)  # export to PPTX

set.seed(20250813)  # for Fisher(MC) reproducibility

## =========================
## STEP 1. Configuration
## =========================
INPUT_CSV  <- "New_mammal_records.csv"
SAVE_PDF   <- "Fig.3b.pdf"
SAVE_PPTX  <- "Fig.3b.pptx"

# Optional CSV exports for SI (set to TRUE if you want to save)
EXPORT_CSV <- TRUE
SAVE_GLOBAL_CSV <- "Chi_global_summary.csv"
SAVE_CELLS_CSV  <- "Chi_cellwise_results.csv"

# Categorical predictors to analyze (must exist in the CSV)
vars <- c("Activity_pattern", "Endemic", "Human_use", "IUCN_Red_List")

## =========================
## STEP 2. Helper functions
## =========================

# 2.1 Robustly find a 'new records' binary column (0/1); supports common name variants
find_newrec_col <- function(data) {
  candidates <- c("new_records", "New_records", "new_record", "New_record")
  hit <- intersect(candidates, names(data))
  if (!length(hit)) {
    stop("Cannot find a 0/1 column for new records (tried: ",
         paste(candidates, collapse = ", "), ").")
  }
  hit[1]
}

# 2.2 Cramér’s V: effect size for contingency tables
cramers_v <- function(tab, chi_stat) {
  n <- sum(tab); r <- nrow(tab); c <- ncol(tab)
  sqrt(as.numeric(chi_stat) / (n * (min(r - 1, c - 1))))
}

# 2.3 Analyze one contingency table for a given categorical variable
#     Returns long-format results with counts, residuals, cell-wise p-values, and global info
analyze_table <- function(varname, data, fisher_MC_B = 1e5) {
  # (a) Check that the predictor exists
  if (!varname %in% names(data)) {
    stop("Column '", varname, "' not found. Available: ",
         paste(names(data), collapse = ", "))
  }
  # (b) Find and normalize the new-records column
  newrec_col <- find_newrec_col(data)
  
  # (c) Pairwise complete cases to ensure equal lengths for table()
  idx <- stats::complete.cases(data[[varname]], data[[newrec_col]])
  x <- data[[varname]][idx]
  y <- data[[newrec_col]][idx]
  
  # (d) Coerce y to 0/1 integers if necessary (supports Yes/No, True/False)
  if (!all(y %in% c(0, 1))) {
    y_chr <- as.character(y)
    y_chr[y_chr %in% c("yes","Yes","YES","true","True","TRUE")] <- "1"
    y_chr[y_chr %in% c("no","No","NO","false","False","FALSE")] <- "0"
    y <- suppressWarnings(as.integer(y_chr))
  }
  if (!all(y %in% c(0, 1))) {
    stop("'", newrec_col, "' must be 0/1 after recode.")
  }
  
  # (e) Build the contingency table: rows = predictor levels, cols = 0/1 new record
  tab <- table(x, y)
  
  # (f) Pearson chi-square for global stat and standardized residuals
  chi <- suppressWarnings(chisq.test(tab, correct = FALSE))
  exp_ok <- all(chi$expected >= 5)  # check minimum expected counts
  
  # (g) Global p-value: Fisher exact (Monte Carlo) if any expected < 5; otherwise Pearson
  if (!exp_ok) {
    fish <- fisher.test(tab, simulate.p.value = TRUE, B = fisher_MC_B)
    p_global  <- fish$p.value
    test_note <- "Fisher (MC) global p; Pearson residuals for cells"
  } else {
    p_global  <- chi$p.value
    test_note <- "Pearson χ² global p and residuals"
  }
  
  # (h) Standardized residuals -> two-sided cell-wise p-values (normal approx) + Holm within table
  std_df <- as.data.frame(as.table(chi$stdres))
  names(std_df) <- c("Level", "New_record", "Std_residual")
  std_df$p_cell_raw <- 2 * pnorm(-abs(std_df$Std_residual))     # two-sided
  std_df$p_cell_adj <- p.adjust(std_df$p_cell_raw, method = "holm")
  
  # (i) Counts as data frame
  cnt_df <- as.data.frame(tab)
  names(cnt_df) <- c("Level", "New_record", "Count")
  
  # (j) Merge everything into one long-format table
  merged <- dplyr::left_join(cnt_df, std_df, by = c("Level","New_record"))
  merged$Variable  <- varname
  merged$Chi_sq    <- as.numeric(chi$statistic)
  merged$df        <- as.numeric(chi$parameter)
  merged$p_global  <- p_global
  merged$CramersV  <- cramers_v(tab, chi$statistic)
  merged$Test_note <- test_note
  
  # (k) Label over-represented categories among "new record = 1" (positive residuals + Holm adj p < 0.05)
  merged$Sig_label <- ifelse(
    merged$New_record == 1 &
      merged$Std_residual > 0 &
      merged$p_cell_adj < 0.05,
    paste0(merged$Level, " (adj p<0.05)"),
    NA
  )
  
  return(merged)
}

## =========================
## STEP 3. Load data & run
## =========================
dat <- read.csv(INPUT_CSV)

# Normalize the new-records column once if needed (e.g., CSV uses 'New_records')
if ("New_records" %in% names(dat) && !"new_records" %in% names(dat)) {
  dat <- dat %>% dplyr::rename(new_records = New_records)
}

# Apply the analysis to all requested predictors and bind results
plot_data <- lapply(vars, analyze_table, data = dat) %>% dplyr::bind_rows()

## =========================
## STEP 4. Build summaries for plotting
## =========================
# (a) Human-readable factors for plotting
plot_data$New_record <- factor(plot_data$New_record,
                               levels = c(0, 1),
                               labels = c("New record = 0", "New record = 1"))
plot_data$Variable <- factor(plot_data$Variable, levels = vars)

# (b) Significant cell labels per variable (Holm-adjusted) to show above bars
sig_resid_labels <- plot_data %>%
  dplyr::filter(New_record == "New record = 1",
                Std_residual > 0,
                p_cell_adj < 0.05) %>%
  dplyr::mutate(Sig_info = paste0(Level, ": std.resid=",
                                  round(Std_residual, 2),
                                  ", adj p=", signif(p_cell_adj, 3))) %>%
  dplyr::group_by(Variable) %>%
  dplyr::summarise(Sig_resid_label = paste(Sig_info, collapse = "; "),
                   .groups = "drop")

# (c) Academic label per facet (χ²/df/p/Cramér’s V + which global test) + significant cells
chi_summary <- plot_data %>%
  dplyr::group_by(Variable) %>%
  dplyr::summarise(
    Chi_sq   = round(Chi_sq[1], 2),
    df       = df[1],
    p_global = signif(p_global[1], 3),
    CramersV = round(CramersV[1], 3),
    Test_note = Test_note[1],
    .groups = "drop"
  ) %>%
  dplyr::mutate(Chi_label = paste0("χ² (df = ", df, ") = ", Chi_sq,
                                   ", p = ", p_global,
                                   "; Cramér’s V = ", CramersV,
                                   "\n", Test_note)) %>%
  dplyr::left_join(sig_resid_labels, by = "Variable") %>%
  dplyr::mutate(Chi_label_full = ifelse(is.na(Sig_resid_label),
                                        Chi_label,
                                        paste0(Chi_label, "\n", Sig_resid_label)))

## =========================
## STEP 5. Plot (faceted stacked bars)
## =========================
# (a) Color palettes (two gentle gradients for 0 vs 1)
green_palette <- colorRampPalette(c("#c7f0c2", "#1b7837"))
red_palette   <- colorRampPalette(c("#f4cccc", "#990000"))

# (b) Assign distinct fills per level within each 0/1 bar
plot_data <- plot_data %>%
  dplyr::group_by(Variable, New_record) %>%
  dplyr::mutate(color = ifelse(New_record == "New record = 0",
                               green_palette(dplyr::n()),
                               red_palette(dplyr::n()))) %>%
  dplyr::ungroup()

plot_data$FillID <- paste(plot_data$New_record, plot_data$Level, sep = "_")
fill_map <- setNames(plot_data$color, plot_data$FillID)

# (c) Draw the figure
p <- ggplot(plot_data, aes(x = New_record, y = Count, fill = FillID)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7, color = "white") +
  facet_wrap(~Variable, scales = "free_x") +
  scale_fill_manual(values = fill_map) +
  # Level labels inside the bars
  geom_text(aes(label = Level),
            position = position_stack(vjust = 0.5),
            size = 3, color = "black", check_overlap = TRUE) +
  # Significant category labels (Holm-adjusted)
  geom_text(aes(label = Sig_label),
            position = position_stack(vjust = 1.05),
            size = 3.2, color = "black", na.rm = TRUE) +
  # Academic panel labels (χ²/df/p/V + test note + significant cells)
  geom_text(data = chi_summary,
            aes(x = 1.5, y = max(plot_data$Count) * 1.02, label = Chi_label_full),
            inherit.aes = FALSE, size = 3.7, fontface = "italic",
            hjust = 0.5, vjust = 0) +
  labs(x = "", y = "Number of species") +
  theme_bw() +
  theme(
    strip.text = element_text(size = 12, face = "bold"),
    axis.text.x = element_text(size = 11),
    axis.title  = element_text(size = 12),
    legend.position = "none",
    panel.grid.major.x = element_blank()
  )

print(p)

## =========================
## STEP 6. Save outputs
## =========================
ggsave(SAVE_PDF, plot = p, width = 10, height = 6, units = "in", dpi = 300)
topptx(file = SAVE_PPTX, width = 10, height = 6)

if (EXPORT_CSV) {
  # Global summary per variable
  write.csv(chi_summary, SAVE_GLOBAL_CSV, row.names = FALSE)
  # Cell-wise results (ordered by variable, record status, residual)
  write.csv(plot_data %>%
              dplyr::select(Variable, Level, New_record, Count,
                            Std_residual, p_cell_raw, p_cell_adj) %>%
              dplyr::arrange(Variable, New_record, dplyr::desc(Std_residual)),
            SAVE_CELLS_CSV, row.names = FALSE)
}


