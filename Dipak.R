library(readxl)
library(dplyr)
library(ggplot2)
library(viridis)
library(svglite)
library(broom)
library(stringr)
library(ggpubr)
library(lme4)
library(lmerTest)
library(emmeans)
library(ggsignif)
library(tidyr)
library(writexl)
library(purrr)

analyze_data <- function(wt_pattern = "Htr1B::WT/Htr1B::WT;",
                         het_pattern = "Htr1B::KO/Htr1B::WT;",
                         ko_pattern = "Htr1B::KO/Htr1B::KO;",
                         expected_probs_genotype = c(25, 50, 25),
                         expected_probs_sexgeno = c(12.5, 12.5, 25, 25, 12.5, 12.5),
                         base_size = 12,
                         base_family = "Arial",
                         title_size = 14,
                         axis_title_size = 14,
                         axis_text_size = 14,
                         strip_text_size = 12,
                         legend_title_size = 10,
                         legend_text_size = 9) {
  
  # Read the data from the xlsx file
  base <- read_xlsx("Aggregate.xlsx", sheet = "Pre_Challenge_Baseline")
  chal <- read_xlsx("Aggregate.xlsx", sheet = "Challenge_Baseline")
  
  # Define custom theme for publication-quality graphs
  pub_theme <- function() {
    theme_pubr(base_size = base_size, base_family = base_family) +
      theme(
        plot.title = element_text(size = title_size, face = "bold", hjust = 0.5),
        axis.title = element_text(size = axis_title_size, face = "bold"),
        axis.text = element_text(size = axis_text_size, color = "black"),
        strip.text = element_text(size = strip_text_size, face = "bold"),
        strip.background = element_rect(fill = "white", color = "black"),
        panel.border = element_rect(color = "black", fill = NA),
        panel.grid.major = element_line(color = "gray90"),
        panel.grid.minor = element_blank(),
        legend.title = element_text(size = legend_title_size, face = "bold"),
        legend.text = element_text(size = legend_text_size),
        legend.position = "right",
        legend.background = element_rect(fill = "white", color = "black"),
        plot.margin = margin(10, 10, 10, 10)
      )
  }
  
  # Verify required columns exist
  required_cols <- c("Genotype", "Sex", "RUID", "Challenges", "HR", "VF", "VT", "VE", "Weight")
  missing_cols <- required_cols[!required_cols %in% names(base)]
  if (length(missing_cols) > 0) {
    stop(paste("Missing required columns in Baseline sheet:", paste(missing_cols, collapse = ", ")))
  }
  
  # Add genotype columns with user-defined patterns
  base$Geno2 <- ifelse(!is.na(base$Genotype) & grepl(wt_pattern, base$Genotype), "WT",
                       ifelse(!is.na(base$Genotype) & grepl(het_pattern, base$Genotype), "Het",
                              ifelse(!is.na(base$Genotype) & grepl(ko_pattern, base$Genotype), "KO", NA)))
  
  chal$Geno2 <- ifelse(!is.na(chal$Genotype) & grepl(wt_pattern, chal$Genotype), "WT",
                       ifelse(!is.na(chal$Genotype) & grepl(het_pattern, chal$Genotype), "Het",
                              ifelse(!is.na(chal$Genotype) & grepl(ko_pattern, chal$Genotype), "KO", NA)))
  
  # Create additional columns
  base$SexGeno <- paste(base$Sex, base$Geno2)
  chal$SexGeno <- paste(chal$Sex, chal$Geno2)
  base$Indicator <- ifelse(base$Challenges <= 5, "Susceptible", "Normal")
  chal$Indicator <- ifelse(chal$`Number of Episodes` <= 5, "Susceptible", "Normal")
  
  # Identify problematic RUIDs (missing genotype or invalid SexGeno combinations)
  sexgeno_levels <- c("Female WT", "Male WT", "Female Het", "Male Het", "Female KO", "Male KO")
  problematic_ruids_list <- list()
  
  # Find RUIDs with NA values in Geno2 or Sex
  na_ruids <- base %>%
    filter(is.na(Geno2) | is.na(Sex)) %>%
    select(RUID) %>%
    distinct() %>%
    mutate(Reason = "Missing genotype")
  if (nrow(na_ruids) > 0) {
    problematic_ruids_list[[length(problematic_ruids_list) + 1]] <- na_ruids
    warning(paste("Found", nrow(na_ruids), "RUID(s) with NA values in Sex or Geno2:",
                  paste(na_ruids$RUID, collapse = ", ")))
  }
  
  # Find RUIDs with SexGeno combinations that don't match expected levels
  invalid_sexgeno <- base %>%
    filter(!is.na(Geno2) & !is.na(Sex)) %>%
    mutate(SexGeno = paste(Sex, Geno2)) %>%
    filter(!SexGeno %in% sexgeno_levels) %>%
    select(RUID) %>%
    distinct() %>%
    mutate(Reason = "Missing genotype")
  if (nrow(invalid_sexgeno) > 0) {
    problematic_ruids_list[[length(problematic_ruids_list) + 1]] <- invalid_sexgeno
    warning(paste("Found", nrow(invalid_sexgeno), "RUID(s) with invalid SexGeno combinations:",
                  paste(invalid_sexgeno$RUID, collapse = ", ")))
  }
  
  # Combine all problematic RUIDs
  if (length(problematic_ruids_list) > 0) {
    genotype_outliers <- bind_rows(problematic_ruids_list) %>%
      distinct(RUID, .keep_all = TRUE) %>%
      arrange(RUID)
  } else {
    genotype_outliers <- data.frame(RUID = character(), Reason = character(), stringsAsFactors = FALSE)
  }
  
  # Remove problematic RUIDs from datasets
  if (nrow(genotype_outliers) > 0) {
    base <- base %>%
      filter(!RUID %in% genotype_outliers$RUID)
    chal <- chal %>%
      filter(!RUID %in% genotype_outliers$RUID)
  }
  
  # Chi-square test: genotype distribution vs provided expected probabilities
  geno_counts <- base %>%
    filter(!is.na(Geno2)) %>%
    mutate(Geno2 = factor(Geno2, levels = c("WT", "Het", "KO"))) %>%
    count(Geno2, name = "Observed", .drop = FALSE) %>%
    arrange(Geno2)
  observed_geno <- geno_counts$Observed
  expected_probs <- expected_probs_genotype / 100
  geno_chisq <- suppressWarnings(chisq.test(x = observed_geno, p = expected_probs))
  geno_chisq_tidy <- broom::tidy(geno_chisq)
  geno_chisq_details <- geno_counts %>%
    mutate(
      Expected = sum(observed_geno) * expected_probs,
      Residuals = (Observed - Expected) / sqrt(Expected)
    )
  geno_chisq_combined <- geno_chisq_details %>%
    mutate(
      Chi_Square = as.numeric(geno_chisq$statistic),
      DF = as.numeric(geno_chisq$parameter),
      P_Value = as.numeric(geno_chisq$p.value)
    )
  
  # Chi-square test: SexGeno distribution vs specified expected percentages
  sexgeno_counts <- base %>%
    mutate(SexGeno = factor(SexGeno, levels = sexgeno_levels)) %>%
    count(SexGeno, name = "Observed", .drop = FALSE) %>%
    arrange(SexGeno)
  # Ensure we have exactly 6 observations (one for each level)
  if (nrow(sexgeno_counts) != 6) {
    # Add missing levels with 0 counts
    missing_levels <- setdiff(sexgeno_levels, sexgeno_counts$SexGeno)
    if (length(missing_levels) > 0) {
      missing_counts <- data.frame(SexGeno = factor(missing_levels, levels = sexgeno_levels), 
                                   Observed = 0)
      sexgeno_counts <- bind_rows(sexgeno_counts, missing_counts) %>%
        arrange(SexGeno)
    }
  }
  observed_sexgeno <- sexgeno_counts$Observed
  expected_probs_sexgeno_scaled <- expected_probs_sexgeno / 100
  sexgeno_chisq <- suppressWarnings(chisq.test(x = observed_sexgeno, p = expected_probs_sexgeno_scaled))
  sexgeno_chisq_details <- sexgeno_counts %>%
    mutate(
      Expected = sum(observed_sexgeno) * expected_probs_sexgeno_scaled,
      Residuals = (Observed - Expected) / sqrt(Expected)
    )
  sexgeno_chisq_combined <- sexgeno_chisq_details %>%
    mutate(
      Chi_Square = as.numeric(sexgeno_chisq$statistic),
      DF = as.numeric(sexgeno_chisq$parameter),
      P_Value = as.numeric(sexgeno_chisq$p.value)
    )
  
  # Remove animals with "Useable?" == "No" from both datasets
  if ("Usable?" %in% names(base)) {
    base <- base %>%
      filter(is.na(`Usable?`) | `Usable?` != "No")
  }
  if ("Usable?" %in% names(chal)) {
    chal <- chal %>%
      filter(is.na(`Usable?`) | `Usable?` != "No")
  }
  
  # Clean outliers
  variables_to_check <- c("Challenges", "HR", "VF", "Weight")
  outliers_list <- list()
  
  for (var in variables_to_check) {
    # Handle NA values
    na_outliers <- base %>%
      filter(is.na(!!sym(var))) %>%
      select(RUID) %>%
      mutate(Reason = paste("NA in", var))
    
    # Remove NA values for analysis
    base_no_na <- base %>%
      filter(!is.na(!!sym(var)))
    
    # Calculate statistical outliers using lm 
    model <- lm(as.formula(paste0(var, " ~ SexGeno")), data = base_no_na)
    stat_outliers <- base_no_na %>%
      mutate(residuals = residuals(model)) %>%
      filter(abs(residuals) > 2 * sd(residuals)) %>%
      select(RUID) %>%
      mutate(Reason = paste("Statistical outlier in", var))
    
    outliers_list[[var]] <- bind_rows(na_outliers, stat_outliers)
  }
  
  # Filter out RUIDs with Latency_Exposure_to_Apnea_BoB(B) >= 55
  challenge_outliers <- chal %>%
    filter(`Latency_Exposure_to_Apnea_BoB(B)` >= 55) %>%
    select(RUID) %>%
    mutate(Reason = "Challenge > 55 seconds")
  
  # Combine all outliers - ensure proper structure
  # Add genotype outliers if they exist
  if (nrow(genotype_outliers) > 0) {
    outliers_df_list <- c(outliers_list, list(challenge_outliers, genotype_outliers))
  } else {
    outliers_df_list <- c(outliers_list, list(challenge_outliers))
  }
  all_outliers <- bind_rows(outliers_df_list) %>%
    distinct(RUID, .keep_all = TRUE) %>%
    arrange(RUID)
  
  # Remove outliers from datasets
  base <- base %>%
    filter(!RUID %in% all_outliers$RUID)
  chal <- chal %>%
    filter(!RUID %in% all_outliers$RUID)
  
  # Set consistent factor levels for SexGeno
  sex_geno_levels <- c("Female WT", "Male WT", "Female Het", "Male Het", "Female KO", "Male KO")
  sex_geno_levels_2 <- c("Female WT", "Female Het", "Female KO", "Male WT", "Male Het", "Male KO")
  
  base$SexGeno <- factor(base$SexGeno, levels = sex_geno_levels)
  chal$SexGeno <- factor(chal$SexGeno, levels = sex_geno_levels)
  
  # Create chal1 subset 
  chal1 <- subset(chal, trial_number == 1)
  chal1$SexGeno <- factor(chal1$SexGeno, levels = sex_geno_levels)
  
  # Create color palette for SexGeno groups
  sex_geno_palette <- c(
    "Female WT" = "#1B9E77",  # Teal
    "Male WT" = "#66A61E",    # Green
    "Female Het" = "#7570B3", # Purple
    "Male Het" = "#A65628",   # Brown
    "Female KO" = "#66C2A5",  # Mint
    "Male KO" = "#8DA0CB"     # Lavender
  )
  
  # Indicator colors (for Susceptible/Normal)
  indicator_colors <- c(
    "Susceptible" = "#E41A1C",
    "Normal" = "#377EB8"
  )
  
  # Function to convert p-values to significance stars
  sig_stars <- function(p) {
    if (is.na(p)) return("")
    else if (p < 0.0001) return("****")
    else if (p < 0.001) return("***")
    else if (p < 0.01) return("**")
    else if (p < 0.05) return("*")
    else return("ns")
  }
  
  # Function to calculate adaptive Y-axis positions for significance bars
  calc_y_positions <- function(data, value_col, comparisons_sig) {
    if (!(value_col %in% names(data)) || all(is.na(data[[value_col]]))) {
      warning(paste("Column", value_col, "is missing or all NA. Using default y-limits."))
      return(list(
        y_positions_sig = NULL,
        y_axis_top = 1,
        step_size = 1,
        min_y = 0
      ))
    }
    
    max_y <- max(data[[value_col]], na.rm = TRUE)
    min_y <- min(data[[value_col]], na.rm = TRUE)
    data_range <- max_y - min_y
    
    if (data_range == 0 || is.na(data_range)) data_range <- abs(max_y) * 0.1 + 1e-6
    
    # Reduced buffer and gap to collapse graph more and show data points better
    buffer <- 0.08 * data_range  # Slightly increased to give room for stars
    
    # Significance bars - use smaller gaps to collapse the graph
    if (!is.null(comparisons_sig) && length(comparisons_sig) > 0) {
      n_comparisons <- length(comparisons_sig)
      
      # Gap between bars - enough to avoid overlap and show stars clearly
      gap_y <- 0.05 * data_range  # Increased slightly for star visibility
      
      y_positions_sig <- max_y + buffer + gap_y * seq_len(n_comparisons)
      y_axis_top_raw <- max(y_positions_sig, na.rm = TRUE) + 0.08 * data_range  # Slightly more buffer for stars
    } else {
      y_positions_sig <- NULL
      y_axis_top_raw <- max_y + buffer
    }
    
    # Round min_y down and y_axis_top up to nice multiples
    magnitude <- 10^floor(log10(data_range))
    y_lower <- floor(min_y / magnitude) * magnitude
    y_upper <- ceiling(y_axis_top_raw / magnitude) * magnitude
    
    # Compute step size (divide into ~5 ticks)
    step_size <- (y_upper - y_lower) / 5
    # Round step to a nice multiple
    step_size <- round(step_size / magnitude) * magnitude
    if (step_size == 0) step_size <- magnitude / 2
    
    list(
      y_positions_sig = y_positions_sig,
      y_axis_top = y_upper,
      step_size = step_size,
      min_y = y_lower
    )
  }
  
  # Function to add significance bars to a plot based on Tukey test results
  # Adds bars one at a time sequentially to avoid overlap
  add_significance_bars <- function(plot_obj, tukey_df, y_data) {
    # Extract significant comparisons (if any)
    if (!any(tukey_df$p.value < 0.05, na.rm = TRUE) || is.null(y_data$y_positions_sig)) {
      return(plot_obj)
    }
    
    sig_data <- tukey_df %>%
      filter(p.value < 0.05) %>%
      mutate(
        group1 = sub(" -.*", "", contrast),
        group2 = sub(".*- ", "", contrast),
        star = sapply(p.value, sig_stars)
      ) %>%
      arrange(p.value)  # Sort by p-value so most significant are added first
    
    # Add bars one at a time sequentially
    for (i in seq_len(nrow(sig_data))) {
      if (i <= length(y_data$y_positions_sig)) {
        plot_obj <- plot_obj +
          geom_signif(
            comparisons = list(c(sig_data$group1[i], sig_data$group2[i])),
            annotations = sig_data$star[i],
            y_position = y_data$y_positions_sig[i],
            tip_length = 0.01,
            textsize = 4,
            vjust = 0.5
          )
      }
    }
    
    return(plot_obj)
  }
  
  # Generate baseline graphs and statistics
  # VF Analysis - Statistical test first
  VF_stats <- lm(VF ~ SexGeno, data = base)
  VF_tukey <- emmeans(VF_stats, pairwise ~ SexGeno, adjust = "tukey")
  pairwise_VF_tukey <- as.data.frame(VF_tukey$contrasts)
  
  # Calculate y positions for significance bars
  VF_y_data <- calc_y_positions(base, "VF", 
                                if(any(pairwise_VF_tukey$p.value < 0.05, na.rm = TRUE)) {
                                  pairwise_VF_tukey %>%
                                    filter(p.value < 0.05) %>%
                                    mutate(
                                      group1 = sub(" -.*", "", contrast),
                                      group2 = sub(".*- ", "", contrast)
                                    ) %>%
                                    select(group1, group2) %>%
                                    purrr::pmap(c)
                                } else NULL)
  
  # Create VF plot with adaptive y-axis
  VF <- ggplot(base, aes(x = SexGeno, y = VF, fill = SexGeno)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, show.legend = FALSE, alpha = 0.7) +
    geom_point(size = 2.5, alpha = 1, stroke = 1, pch = 21, position = position_jitterdodge(dodge.width = 0.5), show.legend = FALSE) +
    labs(title = "Average Baseline VF",
         x = "",
         y = "VF (breaths/min)") +
    scale_fill_manual(values = sex_geno_palette) +
    scale_y_continuous(
      limits = c(VF_y_data$min_y, VF_y_data$y_axis_top),
      breaks = seq(VF_y_data$min_y, VF_y_data$y_axis_top, by = VF_y_data$step_size)
    ) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # Add significance bars
  VF <- add_significance_bars(VF, pairwise_VF_tukey, VF_y_data)
  ggsave("Average_VF.svg", plot = VF, device = 'svg', width = 10, height = 6, dpi = 300)
  
  # VF Analysis with Indicator
  VF_ind <- ggplot(base, aes(x = SexGeno, y = VF)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, fill = "white", alpha = 0.7) +
    geom_point(aes(fill = Indicator), size = 2.5, alpha = 1, stroke = 1, pch = 21, 
               position = position_jitter(width = 0.2)) +
    labs(title = "Average Baseline VF",
         x = "",
         y = "VF (breaths/min)") +
    scale_y_continuous(
      limits = c(VF_y_data$min_y, VF_y_data$y_axis_top),
      breaks = seq(VF_y_data$min_y, VF_y_data$y_axis_top, by = VF_y_data$step_size)
    ) +
    scale_fill_manual(values = indicator_colors, name = NULL) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # Add significance bars
  VF_ind <- add_significance_bars(VF_ind, pairwise_VF_tukey, VF_y_data)
  ggsave("Average_VF_Indicator.svg", plot = VF_ind, device = 'svg', width = 10, height = 6, dpi = 300)
  
  # HR Analysis - Statistical test first
  HR_stats <- lm(HR ~ SexGeno, data = base)
  HR_tukey <- emmeans(HR_stats, pairwise ~ SexGeno, adjust = "tukey")
  pairwise_HR_tukey <- as.data.frame(HR_tukey$contrasts)
  
  # Calculate y positions for significance bars
  HR_y_data <- calc_y_positions(base, "HR", 
                                if(any(pairwise_HR_tukey$p.value < 0.05, na.rm = TRUE)) {
                                  pairwise_HR_tukey %>%
                                    filter(p.value < 0.05) %>%
                                    mutate(
                                      group1 = sub(" -.*", "", contrast),
                                      group2 = sub(".*- ", "", contrast)
                                    ) %>%
                                    select(group1, group2) %>%
                                    purrr::pmap(c)
                                } else NULL)
  
  # Create HR plot with adaptive y-axis
  HR <- ggplot(base, aes(x = SexGeno, y = HR, fill = SexGeno)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, show.legend = FALSE, alpha = 0.7) +
    geom_point(size = 2.5, alpha = 1, stroke = 1, pch = 21, position = position_jitterdodge(dodge.width = 0.5), show.legend = FALSE) +
    labs(title = "Average Baseline HR",
         y = "HR (beats/min)",
         x = "") +
    scale_fill_manual(values = sex_geno_palette) +
    scale_y_continuous(
      limits = c(HR_y_data$min_y, HR_y_data$y_axis_top),
      breaks = seq(HR_y_data$min_y, HR_y_data$y_axis_top, by = HR_y_data$step_size)
    ) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # Add significance bars
  HR <- add_significance_bars(HR, pairwise_HR_tukey, HR_y_data)
  ggsave("Average_HR.svg", plot = HR, device = 'svg', width = 10, height = 6, dpi = 300)
  
  # HR Analysis with Indicator
  HR_ind <- ggplot(base, aes(x = SexGeno, y = HR)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, fill = "white", alpha = 0.7) +
    geom_point(aes(fill = Indicator), size = 2.5, alpha = 1, stroke = 1, pch = 21, 
               position = position_jitter(width = 0.2)) +
    labs(title = "Average Baseline HR",
         y = "HR (beats/min)",
         x = "") +
    scale_y_continuous(
      limits = c(HR_y_data$min_y, HR_y_data$y_axis_top),
      breaks = seq(HR_y_data$min_y, HR_y_data$y_axis_top, by = HR_y_data$step_size)
    ) +
    scale_fill_manual(values = indicator_colors, name = NULL) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # Add significance bars
  HR_ind <- add_significance_bars(HR_ind, pairwise_HR_tukey, HR_y_data)
  ggsave("Average_HR_Indicator.svg", plot = HR_ind, device = 'svg', width = 10, height = 6, dpi = 300)
  
  # VE Analysis - Statistical test first
  VE_stats <- lm(VE ~ SexGeno, data = base)
  VE_tukey <- emmeans(VE_stats, pairwise ~ SexGeno, adjust = "tukey")
  pairwise_VE_tukey <- as.data.frame(VE_tukey$contrasts)
  
  # Calculate y positions for significance bars
  VE_y_data <- calc_y_positions(base, "VE", 
                                if(any(pairwise_VE_tukey$p.value < 0.05, na.rm = TRUE)) {
                                  pairwise_VE_tukey %>%
                                    filter(p.value < 0.05) %>%
                                    mutate(
                                      group1 = sub(" -.*", "", contrast),
                                      group2 = sub(".*- ", "", contrast)
                                    ) %>%
                                    select(group1, group2) %>%
                                    purrr::pmap(c)
                                } else NULL)
  
  # Create VE plot with adaptive y-axis
  VE <- ggplot(base, aes(x = SexGeno, y = VE, fill = SexGeno)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, show.legend = FALSE, alpha = 0.7) +
    geom_point(size = 2.5, alpha = 1, stroke = 1, pch = 21, position = position_jitterdodge(dodge.width = 0.5), show.legend = FALSE) +
    labs(title = "Average Baseline VE",
         y = "VE (mL/min)",
         x = "") +
    scale_fill_manual(values = sex_geno_palette) +
    scale_y_continuous(
      limits = c(VE_y_data$min_y, VE_y_data$y_axis_top),
      breaks = seq(VE_y_data$min_y, VE_y_data$y_axis_top, by = VE_y_data$step_size)
    ) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # Add significance bars
  VE <- add_significance_bars(VE, pairwise_VE_tukey, VE_y_data)
  ggsave("Average_VE.svg", plot = VE, device = 'svg', width = 10, height = 6, dpi = 300)
  
  # VE Analysis with Indicator
  VE_ind <- ggplot(base, aes(x = SexGeno, y = VE)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, fill = "white", alpha = 0.7) +
    geom_point(aes(fill = Indicator), size = 2.5, alpha = 1, stroke = 1, pch = 21, 
               position = position_jitter(width = 0.2)) +
    labs(title = "Average Baseline VE",
         y = "VE (mL/min)",
         x = "") +
    scale_y_continuous(
      limits = c(VE_y_data$min_y, VE_y_data$y_axis_top),
      breaks = seq(VE_y_data$min_y, VE_y_data$y_axis_top, by = VE_y_data$step_size)
    ) +
    scale_fill_manual(values = indicator_colors, name = NULL) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # Add significance bars
  VE_ind <- add_significance_bars(VE_ind, pairwise_VE_tukey, VE_y_data)
  ggsave("Average_VE_Indicator.svg", plot = VE_ind, device = 'svg', width = 10, height = 6, dpi = 300)
  
  # VT Analysis - Statistical test first
  VT_stats <- lm(VT ~ SexGeno, data = base)
  VT_tukey <- emmeans(VT_stats, pairwise ~ SexGeno, adjust = "tukey")
  pairwise_VT_tukey <- as.data.frame(VT_tukey$contrasts)
  
  # Calculate y positions for significance bars
  VT_y_data <- calc_y_positions(base, "VT", 
                                if(any(pairwise_VT_tukey$p.value < 0.05, na.rm = TRUE)) {
                                  pairwise_VT_tukey %>%
                                    filter(p.value < 0.05) %>%
                                    mutate(
                                      group1 = sub(" -.*", "", contrast),
                                      group2 = sub(".*- ", "", contrast)
                                    ) %>%
                                    select(group1, group2) %>%
                                    purrr::pmap(c)
                                } else NULL)
  
  # Create VT plot with adaptive y-axis
  VT <- ggplot(base, aes(x = SexGeno, y = VT, fill = SexGeno)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, show.legend = FALSE, alpha = 0.7) +
    geom_point(size = 2.5, alpha = 1, stroke = 1, pch = 21, position = position_jitterdodge(dodge.width = 0.5), show.legend = FALSE) +
    labs(title = "Average Baseline VT",
         y = "VT (mL/breath)",
         x = "") +
    scale_fill_manual(values = sex_geno_palette) +
    scale_y_continuous(
      limits = c(VT_y_data$min_y, VT_y_data$y_axis_top),
      breaks = seq(VT_y_data$min_y, VT_y_data$y_axis_top, by = VT_y_data$step_size)
    ) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # Add significance bars
  VT <- add_significance_bars(VT, pairwise_VT_tukey, VT_y_data)
  ggsave("Average_VT.svg", plot = VT, device = 'svg', width = 10, height = 6, dpi = 300)
  
  # VT Analysis with Indicator
  VT_ind <- ggplot(base, aes(x = SexGeno, y = VT)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, fill = "white", alpha = 0.7) +
    geom_point(aes(fill = Indicator), size = 2.5, alpha = 1, stroke = 1, pch = 21, 
               position = position_jitter(width = 0.2)) +
    labs(title = "Average Baseline VT",
         y = "VT (mL/breath)",
         x = "") +
    scale_y_continuous(
      limits = c(VT_y_data$min_y, VT_y_data$y_axis_top),
      breaks = seq(VT_y_data$min_y, VT_y_data$y_axis_top, by = VT_y_data$step_size)
    ) +
    scale_fill_manual(values = indicator_colors, name = NULL) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # Add significance bars
  VT_ind <- add_significance_bars(VT_ind, pairwise_VT_tukey, VT_y_data)
  ggsave("Average_VT_Indicator.svg", plot = VT_ind, device = 'svg', width = 10, height = 6, dpi = 300)
  
  # Weight Analysis - Statistical test first
  Weight_stats <- lm(Weight ~ SexGeno, data = base)
  Weight_tukey <- emmeans(Weight_stats, pairwise ~ SexGeno, adjust = "tukey")
  pairwise_Weight_tukey <- as.data.frame(Weight_tukey$contrasts)
  
  # Calculate y positions for significance bars
  Weight_y_data <- calc_y_positions(base, "Weight", 
                                    if(any(pairwise_Weight_tukey$p.value < 0.05, na.rm = TRUE)) {
                                      pairwise_Weight_tukey %>%
                                        filter(p.value < 0.05) %>%
                                        mutate(
                                          group1 = sub(" -.*", "", contrast),
                                          group2 = sub(".*- ", "", contrast)
                                        ) %>%
                                        select(group1, group2) %>%
                                        purrr::pmap(c)
                                    } else NULL)
  
  # Create Weight plot with adaptive y-axis
  Weight <- ggplot(base, aes(x = SexGeno, y = Weight, fill = SexGeno)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, show.legend = FALSE, alpha = 0.7) +
    geom_point(size = 2.5, alpha = 1, stroke = 1, pch = 21, position = position_jitterdodge(dodge.width = 0.5), show.legend = FALSE) +
    labs(title = "Average Baseline Weight",
         y = "Weight (g)",
         x = "") +
    scale_fill_manual(values = sex_geno_palette) +
    scale_y_continuous(
      limits = c(Weight_y_data$min_y, Weight_y_data$y_axis_top),
      breaks = seq(Weight_y_data$min_y, Weight_y_data$y_axis_top, by = Weight_y_data$step_size)
    ) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # Add significance bars
  Weight <- add_significance_bars(Weight, pairwise_Weight_tukey, Weight_y_data)
  ggsave("Average_Weight.svg", plot = Weight, device = 'svg', width = 10, height = 6, dpi = 300)
  
  # Weight Analysis with Indicator
  Weight_ind <- ggplot(base, aes(x = SexGeno, y = Weight)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, fill = "white", alpha = 0.7) +
    geom_point(aes(fill = Indicator), size = 2.5, alpha = 1, stroke = 1, pch = 21, 
               position = position_jitter(width = 0.2)) +
    labs(title = "Average Baseline Weight",
         y = "Weight (g)",
         x = "") +
    scale_y_continuous(
      limits = c(Weight_y_data$min_y, Weight_y_data$y_axis_top),
      breaks = seq(Weight_y_data$min_y, Weight_y_data$y_axis_top, by = Weight_y_data$step_size)
    ) +
    scale_fill_manual(values = indicator_colors, name = NULL) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # Add significance bars
  Weight_ind <- add_significance_bars(Weight_ind, pairwise_Weight_tukey, Weight_y_data)
  ggsave("Average_Weight_Indicator.svg", plot = Weight_ind, device = 'svg', width = 10, height = 6, dpi = 300)
  
  #Survival - Statistical test first
  surv_stats <- lm(Challenges ~ SexGeno, data = base)
  surv_tukey <- emmeans(surv_stats, pairwise ~ SexGeno, adjust = "tukey")
  pairwise_surv_tukey <- as.data.frame(surv_tukey$contrasts)
  
  # Calculate y positions for significance bars
  Surv_y_data <- calc_y_positions(base, "Challenges", 
                                  if(any(pairwise_surv_tukey$p.value < 0.05, na.rm = TRUE)) {
                                    pairwise_surv_tukey %>%
                                      filter(p.value < 0.05) %>%
                                      mutate(
                                        group1 = sub(" -.*", "", contrast),
                                        group2 = sub(".*- ", "", contrast)
                                      ) %>%
                                      select(group1, group2) %>%
                                      purrr::pmap(c)
                                  } else NULL)
  
  # Create Survival plot with adaptive y-axis
  Surv <- ggplot(base, aes(x = SexGeno, y = Challenges, fill = SexGeno)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, show.legend = FALSE, alpha = 0.7) +
    geom_jitter(size = 2.5, alpha = 1, stroke = 1, pch = 21, show.legend = FALSE) +
    labs(title = "Trials Survived",
         y = "Trials Survived",
         x = "") +
    scale_fill_manual(values = sex_geno_palette) +
    scale_y_continuous(
      limits = c(Surv_y_data$min_y, Surv_y_data$y_axis_top),
      breaks = seq(Surv_y_data$min_y, Surv_y_data$y_axis_top, by = Surv_y_data$step_size)
    ) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # Add significance bars
  Surv <- add_significance_bars(Surv, pairwise_surv_tukey, Surv_y_data)
  ggsave("Survival_KO.svg", plot = Surv, device = 'svg', width = 10, height = 6, dpi = 300)
  
  #Decouple graphs comparing HR and VF recovery
  Decoup <- ggplot(chal, aes(x = `Latency_Apnea_BoB(B)_to_HR_Recovery`, y = `Latency_Apnea_BoB(B)_to_VF_Recovery`, 
                             color = factor(trial_number))) +
    facet_wrap(vars(factor(SexGeno, levels = sex_geno_levels_2))) +
    geom_point(size = 2.5, alpha = 0.8, stroke = 1) +  
    geom_abline(slope = 1, intercept = 0, linetype = "solid", color = "black", alpha = 0.5) +
    scale_color_viridis_d(option = "turbo") +
    scale_shape_manual(values = c(16, 17)) +
    pub_theme() +
    coord_fixed(ratio = 1) +
    scale_x_continuous(breaks = seq(0, 1000, by = 500), limits = c(0, 1000)) +
    scale_y_continuous(breaks = seq(0, 1000, by = 500), limits = c(0, 1000)) +
    labs(title = "HR vs VF Recovery (All Trials)",
         y = "Apnea to VF Recovery (s)", 
         x = "Apnea to HR Recovery (s)",
         color = "Trial") +
    theme(strip.text = element_text(size = 12))
  ggsave("Decouple.svg", plot = Decoup, device = 'svg', width = 12, height = 10, dpi = 300)
  
  #Decouple C1
  DecoupC1 <- ggplot(chal1, aes(x = `Latency_Apnea_BoB(B)_to_HR_Recovery`, y = `Latency_Apnea_BoB(B)_to_VF_Recovery`, 
                                color = factor(trial_number))) +
    facet_wrap(vars(factor(SexGeno, levels = sex_geno_levels_2))) +
    geom_point(size = 2.5, alpha = 1, stroke = 1) +  
    geom_abline(slope = 1, intercept = 0, linetype = "solid", color = "black") +
    scale_color_viridis_d(guide = "none") +
    scale_shape_manual(values = c(16, 17)) +
    pub_theme() +
    coord_fixed(ratio = 1) +
    scale_x_continuous(breaks = seq(0, 1000, by = 500), limits = c(0, 1000)) +
    scale_y_continuous(breaks = seq(0, 1000, by = 500), limits = c(0, 1000)) +
    labs(title = "HR vs VF Recovery (Trial 1)",
         y = "Apnea to VF Recovery (s)", 
         x = "Apnea to HR Recovery (s)") +
    theme(strip.text = element_text(size = 12))
  ggsave("DecoupleC1.svg", plot = DecoupC1, device = 'svg', width = 12, height = 10, dpi = 300)
  
  #Decouple - Susceptible
  DecoupID <- ggplot(chal1, aes(x = `Latency_Apnea_BoB(B)_to_HR_Recovery`, y = `Latency_Apnea_BoB(B)_to_VF_Recovery`, 
                                color = factor(Indicator))) +
    facet_wrap(vars(factor(SexGeno, levels = sex_geno_levels_2))) +
    geom_point(size = 2.5, alpha = 1, stroke = 1) +  
    geom_abline(slope = 1, intercept = 0, linetype = "solid", color = "black") +
    scale_color_manual(values = indicator_colors) +
    scale_shape_manual(values = c(16, 17)) +
    pub_theme() +
    coord_fixed(ratio = 1) +
    scale_x_continuous(breaks = seq(0, 1000, by = 500), limits = c(0, 1000)) +
    scale_y_continuous(breaks = seq(0, 1000, by = 500), limits = c(0, 1000)) +
    labs(title = "HR vs VF Recovery (Trial 1)",
         y = "Apnea to VF Recovery (s)", 
         x = "Apnea to HR Recovery (s)",
         color = "Susceptibility") +
    theme(strip.text = element_text(size = 12))
  ggsave("DecoupleC1ID.svg", plot = DecoupID, device = 'svg', width = 12, height = 10, dpi = 300)
  
  #Recovery VF and HR graphs for challenge 1
  #VFR - Statistical tests first
  VFR_stats_all <- lmer(`Latency_Apnea_BoB(B)_to_VF_Recovery` ~ SexGeno + (1|RUID), data = chal)
  VFR_tukey_all <- emmeans(VFR_stats_all, pairwise ~ SexGeno, adjust = "tukey")
  pairwise_VFR_tukey_all <- as.data.frame(VFR_tukey_all$contrasts)
  
  VFR_stats <- lm(`Latency_Apnea_BoB(B)_to_VF_Recovery` ~ SexGeno, data = chal1)
  VFR_tukey <- emmeans(VFR_stats, pairwise ~ SexGeno, adjust = "tukey")
  pairwise_VFR_tukey <- as.data.frame(VFR_tukey$contrasts)
  
  # Calculate y positions for significance bars
  VFR_all_y_data <- calc_y_positions(chal, "Latency_Apnea_BoB(B)_to_VF_Recovery", 
                                     if(any(pairwise_VFR_tukey_all$p.value < 0.05, na.rm = TRUE)) {
                                       pairwise_VFR_tukey_all %>%
                                         filter(p.value < 0.05) %>%
                                         mutate(
                                           group1 = sub(" -.*", "", contrast),
                                           group2 = sub(".*- ", "", contrast)
                                         ) %>%
                                         select(group1, group2) %>%
                                         purrr::pmap(c)
                                     } else NULL)
  
  VFR_C1_y_data <- calc_y_positions(chal1, "Latency_Apnea_BoB(B)_to_VF_Recovery", 
                                    if(any(pairwise_VFR_tukey$p.value < 0.05, na.rm = TRUE)) {
                                      pairwise_VFR_tukey %>%
                                        filter(p.value < 0.05) %>%
                                        mutate(
                                          group1 = sub(" -.*", "", contrast),
                                          group2 = sub(".*- ", "", contrast)
                                        ) %>%
                                        select(group1, group2) %>%
                                        purrr::pmap(c)
                                    } else NULL)
  
  # Create VFR_all plot with adaptive y-axis
  VFR_all <- ggplot(chal, aes(x = SexGeno, y = `Latency_Apnea_BoB(B)_to_VF_Recovery`, fill = SexGeno)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, show.legend = FALSE, alpha = 0.7) +
    geom_point(size = 2.5, alpha = 1, stroke = 1, pch = 21, position = position_jitterdodge(dodge.width = 0.5), show.legend = FALSE) +
    labs(title = "Apnea to VF Recovery (All Trials)",
         y = "Apnea to VF Recovery (s)",
         x = "") +
    scale_fill_manual(values = sex_geno_palette) +
    scale_y_continuous(
      limits = c(VFR_all_y_data$min_y, VFR_all_y_data$y_axis_top),
      breaks = seq(VFR_all_y_data$min_y, VFR_all_y_data$y_axis_top, by = VFR_all_y_data$step_size)
    ) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # Add significance bars
  VFR_all <- add_significance_bars(VFR_all, pairwise_VFR_tukey_all, VFR_all_y_data)
  ggsave("Apnea_to_VFR_All.svg", plot = VFR_all, device = 'svg', width = 10, height = 6, dpi = 300)
  
  VFR_ind_all <- ggplot(chal, aes(x = SexGeno, y = `Latency_Apnea_BoB(B)_to_VF_Recovery`)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, fill = "white", alpha = 0.7) +
    geom_point(aes(fill = Indicator), size = 2.5, alpha = 1, stroke = 1, pch = 21, 
               position = position_jitter(width = 0.2)) +
    labs(title = "Apnea to VF Recovery (All Trials)",
         y = "Apnea to VF Recovery (s)",
         x = "") +
    scale_y_continuous(
      limits = c(VFR_all_y_data$min_y, VFR_all_y_data$y_axis_top),
      breaks = seq(VFR_all_y_data$min_y, VFR_all_y_data$y_axis_top, by = VFR_all_y_data$step_size)
    ) +
    scale_fill_manual(values = indicator_colors, name = NULL) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # Add significance bars
  VFR_ind_all <- add_significance_bars(VFR_ind_all, pairwise_VFR_tukey_all, VFR_all_y_data)
  ggsave("Apnea_to_VFR_Indicator_All.svg", plot = VFR_ind_all, device = 'svg', width = 10, height = 6, dpi = 300)
  
  # Create VFR_C1 plot with adaptive y-axis
  VFR_C1 <- ggplot(chal1, aes(x = SexGeno, y = `Latency_Apnea_BoB(B)_to_VF_Recovery`, fill = SexGeno)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, show.legend = FALSE, alpha = 0.7) +
    geom_point(size = 2.5, alpha = 1, stroke = 1, pch = 21, position = position_jitterdodge(dodge.width = 0.5), show.legend = FALSE) +
    labs(title = "Apnea to VF Recovery (Trial 1)",
         y = "Apnea to VF Recovery (s)",
         x = "") +
    scale_fill_manual(values = sex_geno_palette) +
    scale_y_continuous(
      limits = c(VFR_C1_y_data$min_y, VFR_C1_y_data$y_axis_top),
      breaks = seq(VFR_C1_y_data$min_y, VFR_C1_y_data$y_axis_top, by = VFR_C1_y_data$step_size)
    ) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # Add significance bars
  VFR_C1 <- add_significance_bars(VFR_C1, pairwise_VFR_tukey, VFR_C1_y_data)
  ggsave("Apnea_to_VFR_C1.svg", plot = VFR_C1, device = 'svg', width = 10, height = 6, dpi = 300)
  
  # VFR Analysis with Indicator
  VFR_ind_C1 <- ggplot(chal1, aes(x = SexGeno, y = `Latency_Apnea_BoB(B)_to_VF_Recovery`)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, fill = "white", alpha = 0.7) +
    geom_point(aes(fill = Indicator), size = 2.5, alpha = 1, stroke = 1, pch = 21, 
               position = position_jitter(width = 0.2)) +
    labs(title = "Apnea to VF Recovery (Trial 1)",
         y = "Apnea to VF Recovery (s)",
         x = "") +
    scale_y_continuous(
      limits = c(VFR_C1_y_data$min_y, VFR_C1_y_data$y_axis_top),
      breaks = seq(VFR_C1_y_data$min_y, VFR_C1_y_data$y_axis_top, by = VFR_C1_y_data$step_size)
    ) +
    scale_fill_manual(values = indicator_colors, name = NULL) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # Add significance bars
  VFR_ind_C1 <- add_significance_bars(VFR_ind_C1, pairwise_VFR_tukey, VFR_C1_y_data)
  ggsave("Apnea_to_VFR_Indicator_C1.svg", plot = VFR_ind_C1, device = 'svg', width = 10, height = 6, dpi = 300)
  
  #HRR - Statistical tests first
  HRR_stats_all <- lmer(`Latency_Apnea_BoB(B)_to_HR_Recovery` ~ SexGeno + (1|RUID), data = chal)
  HRR_tukey_all <- emmeans(HRR_stats_all, pairwise ~ SexGeno, adjust = "tukey")
  pairwise_HRR_tukey_all <- as.data.frame(HRR_tukey_all$contrasts)
  
  HRR_stats <- lm(`Latency_Apnea_BoB(B)_to_HR_Recovery` ~ SexGeno, data = chal1)
  HRR_tukey <- emmeans(HRR_stats, pairwise ~ SexGeno, adjust = "tukey")
  pairwise_HRR_tukey <- as.data.frame(HRR_tukey$contrasts)
  
  # Calculate y positions for significance bars
  HRR_all_y_data <- calc_y_positions(chal, "Latency_Apnea_BoB(B)_to_HR_Recovery", 
                                     if(any(pairwise_HRR_tukey_all$p.value < 0.05, na.rm = TRUE)) {
                                       pairwise_HRR_tukey_all %>%
                                         filter(p.value < 0.05) %>%
                                         mutate(
                                           group1 = sub(" -.*", "", contrast),
                                           group2 = sub(".*- ", "", contrast)
                                         ) %>%
                                         select(group1, group2) %>%
                                         purrr::pmap(c)
                                     } else NULL)
  
  HRR_C1_y_data <- calc_y_positions(chal1, "Latency_Apnea_BoB(B)_to_HR_Recovery", 
                                    if(any(pairwise_HRR_tukey$p.value < 0.05, na.rm = TRUE)) {
                                      pairwise_HRR_tukey %>%
                                        filter(p.value < 0.05) %>%
                                        mutate(
                                          group1 = sub(" -.*", "", contrast),
                                          group2 = sub(".*- ", "", contrast)
                                        ) %>%
                                        select(group1, group2) %>%
                                        purrr::pmap(c)
                                    } else NULL)
  
  # Create HRR_all plot with adaptive y-axis
  HRR_all <- ggplot(chal, aes(x = SexGeno, y = `Latency_Apnea_BoB(B)_to_HR_Recovery`, fill = SexGeno)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, show.legend = FALSE, alpha = 0.7) +
    geom_point(size = 2.5, alpha = 1, stroke = 1, pch = 21, position = position_jitterdodge(dodge.width = 0.5), show.legend = FALSE) +
    labs(title = "Apnea to HR Recovery (All Trials)",
         y = "Apnea to HR Recovery (s)",
         x = "") +
    scale_fill_manual(values = sex_geno_palette) +
    scale_y_continuous(
      limits = c(HRR_all_y_data$min_y, HRR_all_y_data$y_axis_top),
      breaks = seq(HRR_all_y_data$min_y, HRR_all_y_data$y_axis_top, by = HRR_all_y_data$step_size)
    ) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # Add significance bars
  HRR_all <- add_significance_bars(HRR_all, pairwise_HRR_tukey_all, HRR_all_y_data)
  ggsave("Apnea_to_HRR_All.svg", plot = HRR_all, device = 'svg', width = 10, height = 6, dpi = 300)
  
  HRR_ind_all <- ggplot(chal, aes(x = SexGeno, y = `Latency_Apnea_BoB(B)_to_HR_Recovery`)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, fill = "white", alpha = 0.7) +
    geom_point(aes(fill = Indicator), size = 2.5, alpha = 1, stroke = 1, pch = 21, 
               position = position_jitter(width = 0.2)) +
    labs(title = "Apnea to HR Recovery (All Trials)",
         y = "Apnea to HR Recovery (s)",
         x = "") +
    scale_y_continuous(
      limits = c(HRR_all_y_data$min_y, HRR_all_y_data$y_axis_top),
      breaks = seq(HRR_all_y_data$min_y, HRR_all_y_data$y_axis_top, by = HRR_all_y_data$step_size)
    ) +
    scale_fill_manual(values = indicator_colors, name = NULL) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # Add significance bars
  HRR_ind_all <- add_significance_bars(HRR_ind_all, pairwise_HRR_tukey_all, HRR_all_y_data)
  ggsave("Apnea_to_HRR_All_Indicator.svg", plot = HRR_ind_all, device = 'svg', width = 10, height = 6, dpi = 300)
  
  # Create HRR_C1 plot with adaptive y-axis
  HRR_C1 <- ggplot(chal1, aes(x = SexGeno, y = `Latency_Apnea_BoB(B)_to_HR_Recovery`, fill = SexGeno)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, show.legend = FALSE, alpha = 0.7) +
    geom_point(size = 2.5, alpha = 1, stroke = 1, pch = 21, position = position_jitterdodge(dodge.width = 0.5), show.legend = FALSE) +
    labs(title = "Apnea to HR Recovery (Trial 1)",
         y = "Apnea to HR Recovery (s)",
         x = "") +
    scale_fill_manual(values = sex_geno_palette) +
    scale_y_continuous(
      limits = c(HRR_C1_y_data$min_y, HRR_C1_y_data$y_axis_top),
      breaks = seq(HRR_C1_y_data$min_y, HRR_C1_y_data$y_axis_top, by = HRR_C1_y_data$step_size)
    ) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # Add significance bars
  HRR_C1 <- add_significance_bars(HRR_C1, pairwise_HRR_tukey, HRR_C1_y_data)
  ggsave("Apnea_to_HRR_C1.svg", plot = HRR_C1, device = 'svg', width = 10, height = 6, dpi = 300)
  
  # HRR Analysis with Indicator
  HRR_ind_C1 <- ggplot(chal1, aes(x = SexGeno, y = `Latency_Apnea_BoB(B)_to_HR_Recovery`)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, fill = "white", alpha = 0.7) +
    geom_point(aes(fill = Indicator), size = 2.5, alpha = 1, stroke = 1, pch = 21, 
               position = position_jitter(width = 0.2)) +
    labs(title = "Apnea to HR Recovery (Trial 1)",
         y = "Apnea to HR Recovery (s)",
         x = "") +
    scale_y_continuous(
      limits = c(HRR_C1_y_data$min_y, HRR_C1_y_data$y_axis_top),
      breaks = seq(HRR_C1_y_data$min_y, HRR_C1_y_data$y_axis_top, by = HRR_C1_y_data$step_size)
    ) +
    scale_fill_manual(values = indicator_colors, name = NULL) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # Add significance bars
  HRR_ind_C1 <- add_significance_bars(HRR_ind_C1, pairwise_HRR_tukey, HRR_C1_y_data)
  ggsave("Apnea_to_HRR_Indicator_C1.svg", plot = HRR_ind_C1, device = 'svg', width = 10, height = 6, dpi = 300)
  
  #Gasping graphs
  #Initial Gasp - Statistical tests first
  gasp_stats_all <- lmer(`Latency_Apnea_BoB(B)_to_1st_Gasp` ~ SexGeno + (1|RUID), data = chal)
  gasp_tukey_all <- emmeans(gasp_stats_all, pairwise ~ SexGeno, adjust = "tukey")
  pairwise_gasp_tukey_all <- as.data.frame(gasp_tukey_all$contrasts)
  
  gasp_stats <- lm(`Latency_Apnea_BoB(B)_to_1st_Gasp` ~ SexGeno, data = chal1)
  gasp_tukey <- emmeans(gasp_stats, pairwise ~ SexGeno, adjust = "tukey")
  pairwise_gasp_tukey <- as.data.frame(gasp_tukey$contrasts)
  
  # Calculate y positions for significance bars
  gaspall_y_data <- calc_y_positions(chal, "Latency_Apnea_BoB(B)_to_1st_Gasp", 
                                     if(any(pairwise_gasp_tukey_all$p.value < 0.05, na.rm = TRUE)) {
                                       pairwise_gasp_tukey_all %>%
                                         filter(p.value < 0.05) %>%
                                         mutate(
                                           group1 = sub(" -.*", "", contrast),
                                           group2 = sub(".*- ", "", contrast)
                                         ) %>%
                                         select(group1, group2) %>%
                                         purrr::pmap(c)
                                     } else NULL)
  
  gaspC1_y_data <- calc_y_positions(chal1, "Latency_Apnea_BoB(B)_to_1st_Gasp", 
                                    if(any(pairwise_gasp_tukey$p.value < 0.05, na.rm = TRUE)) {
                                      pairwise_gasp_tukey %>%
                                        filter(p.value < 0.05) %>%
                                        mutate(
                                          group1 = sub(" -.*", "", contrast),
                                          group2 = sub(".*- ", "", contrast)
                                        ) %>%
                                        select(group1, group2) %>%
                                        purrr::pmap(c)
                                    } else NULL)
  
  # Create gaspall plot with adaptive y-axis
  gaspall <- ggplot(chal, aes(x = SexGeno, y = `Latency_Apnea_BoB(B)_to_1st_Gasp`, fill = SexGeno)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, show.legend = FALSE, alpha = 0.7) +
    geom_point(size = 2.5, alpha = 1, stroke = 1, pch = 21, position = position_jitterdodge(dodge.width = 0.5), show.legend = FALSE) +
    labs(title = "Apnea to Initial Gasp (All Trials)",
         y = "Apnea to Initial Gasp (s)",
         x = "") +
    scale_fill_manual(values = sex_geno_palette) +
    scale_y_continuous(
      limits = c(gaspall_y_data$min_y, gaspall_y_data$y_axis_top),
      breaks = seq(gaspall_y_data$min_y, gaspall_y_data$y_axis_top, by = gaspall_y_data$step_size)
    ) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # Add significance bars
  gaspall <- add_significance_bars(gaspall, pairwise_gasp_tukey_all, gaspall_y_data)
  ggsave("Apnea_to_Initial_Gasp_All.svg", plot = gaspall, device = 'svg', width = 10, height = 6, dpi = 300)
  
  gaspall_ind <- ggplot(chal, aes(x = SexGeno, y = `Latency_Apnea_BoB(B)_to_1st_Gasp`)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, fill = "white", alpha = 0.7) +
    geom_point(aes(fill = Indicator), size = 2.5, alpha = 1, stroke = 1, pch = 21, 
               position = position_jitter(width = 0.2)) +
    labs(title = "Apnea to Initial Gasp (All Trials)",
         y = "Apnea to Initial Gasp (s)",
         x = "") +
    scale_y_continuous(
      limits = c(gaspall_y_data$min_y, gaspall_y_data$y_axis_top),
      breaks = seq(gaspall_y_data$min_y, gaspall_y_data$y_axis_top, by = gaspall_y_data$step_size)
    ) +
    scale_fill_manual(values = indicator_colors, name = NULL) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # Add significance bars
  gaspall_ind <- add_significance_bars(gaspall_ind, pairwise_gasp_tukey_all, gaspall_y_data)
  ggsave("Apnea_to_Initial_Gasp_All_Indicator.svg", plot = gaspall_ind, device = 'svg', width = 10, height = 6, dpi = 300)
  
  # Create gaspC1 plot with adaptive y-axis
  gaspC1 <- ggplot(chal1, aes(x = SexGeno, y = `Latency_Apnea_BoB(B)_to_1st_Gasp`, fill = SexGeno)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, show.legend = FALSE, alpha = 0.7) +
    geom_point(size = 2.5, alpha = 1, stroke = 1, pch = 21, position = position_jitterdodge(dodge.width = 0.5), show.legend = FALSE) +
    labs(title = "Apnea to Initial Gasp (Trial 1)",
         y = "Apnea to Initial Gasp (s)",
         x = "") +
    scale_fill_manual(values = sex_geno_palette) +
    scale_y_continuous(
      limits = c(gaspC1_y_data$min_y, gaspC1_y_data$y_axis_top),
      breaks = seq(gaspC1_y_data$min_y, gaspC1_y_data$y_axis_top, by = gaspC1_y_data$step_size)
    ) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # Add significance bars
  gaspC1 <- add_significance_bars(gaspC1, pairwise_gasp_tukey, gaspC1_y_data)
  ggsave("Apnea_to_Initial_Gasp_C1.svg", plot = gaspC1, device = 'svg', width = 10, height = 6, dpi = 300)
  
  # Initial Gasp Analysis with Indicator
  gasp_indC1 <- ggplot(chal1, aes(x = SexGeno, y = `Latency_Apnea_BoB(B)_to_1st_Gasp`)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, fill = "white", alpha = 0.7) +
    geom_point(aes(fill = Indicator), size = 2.5, alpha = 1, stroke = 1, pch = 21, 
               position = position_jitter(width = 0.2)) +
    labs(title = "Apnea to Initial Gasp (Trial 1)",
         y = "Apnea to Initial Gasp (s)",
         x = "") +
    scale_y_continuous(
      limits = c(gaspC1_y_data$min_y, gaspC1_y_data$y_axis_top),
      breaks = seq(gaspC1_y_data$min_y, gaspC1_y_data$y_axis_top, by = gaspC1_y_data$step_size)
    ) +
    scale_fill_manual(values = indicator_colors, name = NULL) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # Add significance bars
  gasp_indC1 <- add_significance_bars(gasp_indC1, pairwise_gasp_tukey, gaspC1_y_data)
  ggsave("Apnea_to_Initial_Gasp_Indicator_C1.svg", plot = gasp_indC1, device = 'svg', width = 10, height = 6, dpi = 300)
  
  #Gasp Latency - Statistical tests first
  gFreq_stats_all <- lmer(`Latency_1st_to_2nd_Gasp` ~ SexGeno + (1|RUID), data = chal)
  gFreq_tukey_all <- emmeans(gFreq_stats_all, pairwise ~ SexGeno, adjust = "tukey")
  pairwise_gFreq_tukey_all <- as.data.frame(gFreq_tukey_all$contrasts)
  
  gFreq_stats <- lm(`Latency_1st_to_2nd_Gasp` ~ SexGeno, data = chal1)
  gFreq_tukey <- emmeans(gFreq_stats, pairwise ~ SexGeno, adjust = "tukey")
  pairwise_gFreq_tukey <- as.data.frame(gFreq_tukey$contrasts)
  
  # Calculate y positions for significance bars
  gaspLall_y_data <- calc_y_positions(chal, "Latency_1st_to_2nd_Gasp", 
                                      if(any(pairwise_gFreq_tukey_all$p.value < 0.05, na.rm = TRUE)) {
                                        pairwise_gFreq_tukey_all %>%
                                          filter(p.value < 0.05) %>%
                                          mutate(
                                            group1 = sub(" -.*", "", contrast),
                                            group2 = sub(".*- ", "", contrast)
                                          ) %>%
                                          select(group1, group2) %>%
                                          purrr::pmap(c)
                                      } else NULL)
  
  gaspLC1_y_data <- calc_y_positions(chal1, "Latency_1st_to_2nd_Gasp", 
                                     if(any(pairwise_gFreq_tukey$p.value < 0.05, na.rm = TRUE)) {
                                       pairwise_gFreq_tukey %>%
                                         filter(p.value < 0.05) %>%
                                         mutate(
                                           group1 = sub(" -.*", "", contrast),
                                           group2 = sub(".*- ", "", contrast)
                                         ) %>%
                                         select(group1, group2) %>%
                                         purrr::pmap(c)
                                     } else NULL)
  
  # Create gaspLall plot with adaptive y-axis
  gaspLall <- ggplot(chal, aes(x = SexGeno, y = `Latency_1st_to_2nd_Gasp`, fill = SexGeno)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, show.legend = FALSE, alpha = 0.7) +
    geom_point(size = 2.5, alpha = 1, stroke = 1, pch = 21, position = position_jitterdodge(dodge.width = 0.5), show.legend = FALSE) +
    labs(title = "Latency from 1st to 2nd Gasp (All Trials)",
         y = "Gasp Latency (s)",
         x = "") +
    scale_fill_manual(values = sex_geno_palette) +
    scale_y_continuous(
      limits = c(gaspLall_y_data$min_y, gaspLall_y_data$y_axis_top),
      breaks = seq(gaspLall_y_data$min_y, gaspLall_y_data$y_axis_top, by = gaspLall_y_data$step_size)
    ) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # Add significance bars
  gaspLall <- add_significance_bars(gaspLall, pairwise_gFreq_tukey_all, gaspLall_y_data)
  ggsave("Latency_1st_to_2nd_Gasp_All.svg", plot = gaspLall, device = 'svg', width = 10, height = 6, dpi = 300)
  
  gaspLall_ind <- ggplot(chal, aes(x = SexGeno, y = `Latency_1st_to_2nd_Gasp`)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, fill = "white", alpha = 0.7) +
    geom_point(aes(fill = Indicator), size = 2.5, alpha = 1, stroke = 1, pch = 21, 
               position = position_jitter(width = 0.2)) +
    labs(title = "Latency from 1st to 2nd Gasp (All Trials)",
         y = "Gasp Latency (s)",
         x = "") +
    scale_y_continuous(
      limits = c(gaspLall_y_data$min_y, gaspLall_y_data$y_axis_top),
      breaks = seq(gaspLall_y_data$min_y, gaspLall_y_data$y_axis_top, by = gaspLall_y_data$step_size)
    ) +
    scale_fill_manual(values = indicator_colors, name = NULL) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # Add significance bars
  gaspLall_ind <- add_significance_bars(gaspLall_ind, pairwise_gFreq_tukey_all, gaspLall_y_data)
  ggsave("Latency_1st_to_2nd_Gasp_All_Indicator.svg", plot = gaspLall_ind, device = 'svg', width = 10, height = 6, dpi = 300)
  
  # Create gaspLC1 plot with adaptive y-axis
  gaspLC1 <- ggplot(chal1, aes(x = SexGeno, y = `Latency_1st_to_2nd_Gasp`, fill = SexGeno)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 1, show.legend = FALSE, alpha = 0.7) +
    geom_point(size = 2.5, alpha = 1, stroke = 1, pch = 21, position = position_jitterdodge(dodge.width = 0.5), show.legend = FALSE) +
    labs(title = "Latency from 1st to 2nd Gasp (Trial 1)",
         y = "Gasp Latency (s)",
         x = "") +
    scale_fill_manual(values = sex_geno_palette) +
    scale_y_continuous(
      limits = c(gaspLC1_y_data$min_y, gaspLC1_y_data$y_axis_top),
      breaks = seq(gaspLC1_y_data$min_y, gaspLC1_y_data$y_axis_top, by = gaspLC1_y_data$step_size)
    ) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # Add significance bars
  gaspLC1 <- add_significance_bars(gaspLC1, pairwise_gFreq_tukey, gaspLC1_y_data)
  ggsave("Latency_1st_to_2nd_Gasp_C1.svg", plot = gaspLC1, device = 'svg', width = 10, height = 6, dpi = 300)
  
  # Gasp Latency Analysis with Indicator
  gaspL_indC1 <- ggplot(chal1, aes(x = SexGeno, y = `Latency_1st_to_2nd_Gasp`)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, fill = "white", alpha = 0.7) +
    geom_point(aes(fill = Indicator), size = 2.5, alpha = 1, stroke = 1, pch = 21, 
               position = position_jitter(width = 0.2)) +
    labs(title = "Latency from 1st to 2nd Gasp (Trial 1)",
         y = "Gasp Latency (s)",
         x = "") +
    scale_y_continuous(
      limits = c(gaspLC1_y_data$min_y, gaspLC1_y_data$y_axis_top),
      breaks = seq(gaspLC1_y_data$min_y, gaspLC1_y_data$y_axis_top, by = gaspLC1_y_data$step_size)
    ) +
    scale_fill_manual(values = indicator_colors, name = NULL) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # Add significance bars
  gaspL_indC1 <- add_significance_bars(gaspL_indC1, pairwise_gFreq_tukey, gaspLC1_y_data)
  ggsave("Latency_1st_to_2nd_Gasp_Indicator_C1.svg", plot = gaspL_indC1, device = 'svg', width = 10, height = 6, dpi = 300)
  
  
  # Early Recovery VF Analysis for challenge 1
  Early_VFRC1 <- ggplot(chal1, aes(x = SexGeno, y = `early recovery_VF`, fill = SexGeno)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, show.legend = FALSE, alpha = 0.7) +
    geom_point(size = 2.5, alpha = 1, stroke = 1, pch = 21, position = position_jitterdodge(dodge.width = 0.5), show.legend = FALSE) +
    labs(title = "Early VF Recovery (Trial 1)",
         y = "Early VF Recovery (breaths/min)",
         x = "") +
    scale_fill_manual(values = sex_geno_palette) +
    scale_y_continuous(limits = c(0, 500), breaks = seq(0, 500, by = 100)) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave("Early_VF_Recovery_C1.svg", plot = Early_VFRC1, device = 'svg', width = 10, height = 6, dpi = 300)
  
  # Early Recovery HR Analysis
  Early_HRRC1 <- ggplot(chal1, aes(x = SexGeno, y = `early recovery_HR`, fill = SexGeno)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, show.legend = FALSE, alpha = 0.7) +
    geom_point(size = 2.5, alpha = 1, stroke = 1, pch = 21, position = position_jitterdodge(dodge.width = 0.5), show.legend = FALSE) +
    labs(title = "Early HR Recovery (Trial 1)",
         y = "Early HR Recovery (beats/min)",
         x = "") +
    scale_fill_manual(values = sex_geno_palette) +
    scale_y_continuous(limits = c(0, 700), breaks = seq(0, 700, by = 100)) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave("Early_HR_Recovery_C1.svg", plot = Early_HRRC1, device = 'svg', width = 10, height = 6, dpi = 300)
  
  # Late Recovery VF Analysis
  Late_VFR_all <- ggplot(chal, aes(x = SexGeno, y = `late recovery_VF`, fill = SexGeno)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, show.legend = FALSE, alpha = 0.7) +
    geom_point(size = 2.5, alpha = 1, stroke = 1, pch = 21, position = position_jitterdodge(dodge.width = 0.5), show.legend = FALSE) +
    labs(title = "Late VF Recovery (All Trials)",
         y = "Late VF Recovery (breaths/min)",
         x = "") +
    scale_fill_manual(values = sex_geno_palette) +
    scale_y_continuous(limits = c(0, 500), breaks = seq(0, 500, by = 100)) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave("Late_VF_Recovery_All.svg", plot = Late_VFR_all, device = 'svg', width = 10, height = 6, dpi = 300)
  
  Late_VFRC1 <- ggplot(chal1, aes(x = SexGeno, y = `late recovery_VF`, fill = SexGeno)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, show.legend = FALSE, alpha = 0.7) +
    geom_point(size = 2.5, alpha = 1, stroke = 1, pch = 21, position = position_jitterdodge(dodge.width = 0.5), show.legend = FALSE) +
    labs(title = "Late VF Recovery (Trial 1)",
         y = "Late VF Recovery (breaths/min)",
         x = "") +
    scale_fill_manual(values = sex_geno_palette) +
    scale_y_continuous(limits = c(0, 500), breaks = seq(0, 500, by = 100)) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave("Late_VF_Recovery_C1.svg", plot = Late_VFRC1, device = 'svg', width = 10, height = 6, dpi = 300)
  
  # Late Recovery HR Analysis
  Late_HRR_all <- ggplot(chal, aes(x = SexGeno, y = `late recovery_HR`, fill = SexGeno)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, show.legend = FALSE, alpha = 0.7) +
    geom_point(size = 2.5, alpha = 1, stroke = 1, pch = 21, position = position_jitterdodge(dodge.width = 0.5), show.legend = FALSE) +
    labs(title = "Late HR Recovery (All Trials)",
         y = "Late HR Recovery (beats/min)",
         x = "") +
    scale_fill_manual(values = sex_geno_palette) +
    scale_y_continuous(limits = c(0, 700), breaks = seq(0, 700, by = 100)) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave("Late_HR_Recovery_All.svg", plot = Late_HRR_all, device = 'svg', width = 10, height = 6, dpi = 300)
  
  Late_HRRC1 <- ggplot(chal1, aes(x = SexGeno, y = `late recovery_HR`, fill = SexGeno)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, show.legend = FALSE, alpha = 0.7) +
    geom_point(size = 2.5, alpha = 1, stroke = 1, pch = 21, position = position_jitterdodge(dodge.width = 0.5), show.legend = FALSE) +
    labs(title = "Late HR Recovery (Trial 1)",
         y = "Late HR Recovery (beats/min)",
         x = "") +
    scale_fill_manual(values = sex_geno_palette) +
    scale_y_continuous(limits = c(0, 700), breaks = seq(0, 700, by = 100)) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave("Late_HR_Recovery_C1.svg", plot = Late_HRRC1, device = 'svg', width = 10, height = 6, dpi = 300)
  
  # Early vs Late VF Comparison (All Trials)
  VF_Recovery_Comp <- ggplot(chal, aes(x = `early recovery_VF`, y = `late recovery_VF`, 
                                       color = factor(trial_number))) +
    facet_wrap(vars(factor(SexGeno, levels = sex_geno_levels_2))) +
    geom_point(size = 2.5, alpha = 0.8, stroke = 1) +  
    geom_abline(slope = 1, intercept = 0, linetype = "solid", color = "black", alpha = 0.5) +
    scale_color_viridis_d(option = "turbo") +
    pub_theme() +
    coord_fixed(ratio = 1) +
    scale_x_continuous(breaks = seq(0, 500, by = 100), limits = c(0, 500)) +
    scale_y_continuous(breaks = seq(0, 500, by = 100), limits = c(0, 500)) +
    labs(title = "Early vs Late VF Recovery (All Trials)",
         y = "Late VF Recovery (breaths/min)", 
         x = "Early VF Recovery (breaths/min)",
         color = "Trial") +
    theme(strip.text = element_text(size = 12))
  ggsave("VF_Recovery_Comparison.svg", plot = VF_Recovery_Comp, device = 'svg', width = 12, height = 10, dpi = 300)
  
  # Early vs Late VF Comparison with Indicator (All Trials)
  VF_Recovery_CompID <- ggplot(chal, aes(x = `early recovery_VF`, y = `late recovery_VF`, 
                                         color = factor(Indicator))) +
    facet_wrap(vars(factor(SexGeno, levels = sex_geno_levels_2))) +
    geom_point(size = 2.5, alpha = 1, stroke = 1) +  
    geom_abline(slope = 1, intercept = 0, linetype = "solid", color = "black") +
    scale_color_manual(values = indicator_colors) +
    pub_theme() +
    coord_fixed(ratio = 1) +
    scale_x_continuous(breaks = seq(0, 500, by = 100), limits = c(0, 500)) +
    scale_y_continuous(breaks = seq(0, 500, by = 100), limits = c(0, 500)) +
    labs(title = "Early vs Late VF Recovery (All Trials)",
         y = "Late VF Recovery (breaths/min)", 
         x = "Early VF Recovery (breaths/min)",
         color = "Susceptibility") +
    theme(strip.text = element_text(size = 12))
  ggsave("VF_Recovery_ComparisonID.svg", plot = VF_Recovery_CompID, device = 'svg', width = 12, height = 10, dpi = 300)
  
  # Early vs Late HR Comparison (All Trials)
  HR_Recovery_Comp <- ggplot(chal, aes(x = `early recovery_HR`, y = `late recovery_HR`, 
                                       color = factor(trial_number))) +
    facet_wrap(vars(factor(SexGeno, levels = sex_geno_levels_2))) +
    geom_point(size = 2.5, alpha = 0.8, stroke = 1) +  
    geom_abline(slope = 1, intercept = 0, linetype = "solid", color = "black", alpha = 0.5) +
    scale_color_viridis_d(option = "turbo") +
    pub_theme() +
    coord_fixed(ratio = 1) +
    scale_x_continuous(breaks = seq(0, 700, by = 100), limits = c(0, 700)) +
    scale_y_continuous(breaks = seq(0, 700, by = 100), limits = c(0, 700)) +
    labs(title = "Early vs Late HR Recovery (All Trials)",
         y = "Late HR Recovery (beats/min)", 
         x = "Early HR Recovery (beats/min)",
         color = "Trial") +
    theme(strip.text = element_text(size = 12))
  ggsave("HR_Recovery_Comparison.svg", plot = HR_Recovery_Comp, device = 'svg', width = 12, height = 10, dpi = 300)
  
  # Early vs Late HR Comparison with Indicator (All Trials)
  HR_Recovery_CompID <- ggplot(chal, aes(x = `early recovery_HR`, y = `late recovery_HR`, 
                                         color = factor(Indicator))) +
    facet_wrap(vars(factor(SexGeno, levels = sex_geno_levels_2))) +
    geom_point(size = 2.5, alpha = 1, stroke = 1) +  
    geom_abline(slope = 1, intercept = 0, linetype = "solid", color = "black") +
    scale_color_manual(values = indicator_colors) +
    pub_theme() +
    coord_fixed(ratio = 1) +
    scale_x_continuous(breaks = seq(0, 700, by = 100), limits = c(0, 700)) +
    scale_y_continuous(breaks = seq(0, 700, by = 100), limits = c(0, 700)) +
    labs(title = "Early vs Late HR Recovery (All Trials)",
         y = "Late HR Recovery (beats/min)", 
         x = "Early HR Recovery (beats/min)",
         color = "Susceptibility") +
    theme(strip.text = element_text(size = 12))
  ggsave("HR_Recovery_ComparisonID.svg", plot = HR_Recovery_CompID, device = 'svg', width = 12, height = 10, dpi = 300)
  
  # Early vs Late VF Comparison (Trial 1)
  VF_Recovery_Comp_T1 <- ggplot(chal1, aes(x = `early recovery_VF`, y = `late recovery_VF`, 
                                           color = factor(trial_number))) +
    facet_wrap(vars(factor(SexGeno, levels = sex_geno_levels_2))) +
    geom_point(size = 2.5, alpha = 0.8, stroke = 1) +  
    geom_abline(slope = 1, intercept = 0, linetype = "solid", color = "black", alpha = 0.5) +
    scale_color_viridis_d(guide = "none") +
    pub_theme() +
    coord_fixed(ratio = 1) +
    scale_x_continuous(breaks = seq(0, 500, by = 100), limits = c(0, 500)) +
    scale_y_continuous(breaks = seq(0, 500, by = 100), limits = c(0, 500)) +
    labs(title = "Early vs Late VF Recovery (Trial 1)",
         y = "Late VF Recovery (breaths/min)", 
         x = "Early VF Recovery (breaths/min)") +
    theme(strip.text = element_text(size = 12))
  ggsave("VF_Recovery_Comparison_T1.svg", plot = VF_Recovery_Comp_T1, device = 'svg', width = 12, height = 10, dpi = 300)
  
  # Early vs Late VF Comparison with Indicator (Trial 1)
  VF_Recovery_CompID_T1 <- ggplot(chal1, aes(x = `early recovery_VF`, y = `late recovery_VF`, 
                                             color = factor(Indicator))) +
    facet_wrap(vars(factor(SexGeno, levels = sex_geno_levels_2))) +
    geom_point(size = 2.5, alpha = 1, stroke = 1) +  
    geom_abline(slope = 1, intercept = 0, linetype = "solid", color = "black") +
    scale_color_manual(values = indicator_colors) +
    pub_theme() +
    coord_fixed(ratio = 1) +
    scale_x_continuous(breaks = seq(0, 500, by = 100), limits = c(0, 500)) +
    scale_y_continuous(breaks = seq(0, 500, by = 100), limits = c(0, 500)) +
    labs(title = "Early vs Late VF Recovery (Trial 1)",
         y = "Late VF Recovery (breaths/min)", 
         x = "Early VF Recovery (breaths/min)",
         color = "Susceptibility") +
    theme(strip.text = element_text(size = 12))
  ggsave("VF_Recovery_ComparisonID_T1.svg", plot = VF_Recovery_CompID_T1, device = 'svg', width = 12, height = 10, dpi = 300)
  
  # Early vs Late HR Comparison (Trial 1)
  HR_Recovery_Comp_T1 <- ggplot(chal1, aes(x = `early recovery_HR`, y = `late recovery_HR`, 
                                           color = factor(trial_number))) +
    facet_wrap(vars(factor(SexGeno, levels = sex_geno_levels_2))) +
    geom_point(size = 2.5, alpha = 0.8, stroke = 1) +  
    geom_abline(slope = 1, intercept = 0, linetype = "solid", color = "black", alpha = 0.5) +
    scale_color_viridis_d(guide = "none") +
    pub_theme() +
    coord_fixed(ratio = 1) +
    scale_x_continuous(breaks = seq(0, 700, by = 100), limits = c(0, 700)) +
    scale_y_continuous(breaks = seq(0, 700, by = 100), limits = c(0, 700)) +
    labs(title = "Early vs Late HR Recovery (Trial 1)",
         y = "Late HR Recovery (beats/min)", 
         x = "Early HR Recovery (beats/min)") +
    theme(strip.text = element_text(size = 12))
  ggsave("HR_Recovery_Comparison_T1.svg", plot = HR_Recovery_Comp_T1, device = 'svg', width = 12, height = 10, dpi = 300)
  
  # Early vs Late HR Comparison with Indicator (Trial 1)
  HR_Recovery_CompID_T1 <- ggplot(chal1, aes(x = `early recovery_HR`, y = `late recovery_HR`, 
                                             color = factor(Indicator))) +
    facet_wrap(vars(factor(SexGeno, levels = sex_geno_levels_2))) +
    geom_point(size = 2.5, alpha = 1, stroke = 1) +  
    geom_abline(slope = 1, intercept = 0, linetype = "solid", color = "black") +
    scale_color_manual(values = indicator_colors) +
    pub_theme() +
    coord_fixed(ratio = 1) +
    scale_x_continuous(breaks = seq(0, 700, by = 100), limits = c(0, 700)) +
    scale_y_continuous(breaks = seq(0, 700, by = 100), limits = c(0, 700)) +
    labs(title = "Early vs Late HR Recovery (Trial 1)",
         y = "Late HR Recovery (beats/min)", 
         x = "Early HR Recovery (beats/min)",
         color = "Susceptibility") +
    theme(strip.text = element_text(size = 12))
  ggsave("HR_Recovery_ComparisonID_T1.svg", plot = HR_Recovery_CompID_T1, device = 'svg', width = 12, height = 10, dpi = 300)
  
  
  # Early Recovery VF and HR Statistics (for Excel export)
  Early_VFR_stats_all <- lmer(`early recovery_VF` ~ SexGeno + (1|RUID), data = chal)
  Early_VFR_tukey_all <- emmeans(Early_VFR_stats_all, pairwise ~ SexGeno, adjust = "tukey")
  pairwise_Early_VFR_tukey_all <- as.data.frame(Early_VFR_tukey_all$contrasts)
  
  Early_VFR_stats <- lm(`early recovery_VF` ~ SexGeno, data = chal1)
  Early_VFR_tukey <- emmeans(Early_VFR_stats, pairwise ~ SexGeno, adjust = "tukey")
  pairwise_Early_VFR_tukey <- as.data.frame(Early_VFR_tukey$contrasts)
  
  Early_HRR_stats_all <- lmer(`early recovery_HR` ~ SexGeno + (1|RUID), data = chal)
  Early_HRR_tukey_all <- emmeans(Early_HRR_stats_all, pairwise ~ SexGeno, adjust = "tukey")
  pairwise_Early_HRR_tukey_all <- as.data.frame(Early_HRR_tukey_all$contrasts)
  
  Early_HRR_stats <- lm(`early recovery_HR` ~ SexGeno, data = chal1)
  Early_HRR_tukey <- emmeans(Early_HRR_stats, pairwise ~ SexGeno, adjust = "tukey")
  pairwise_Early_HRR_tukey <- as.data.frame(Early_HRR_tukey$contrasts)
  
  # Late Recovery VF and HR Statistics (for Excel export)
  Late_VFR_stats_all <- lmer(`late recovery_VF` ~ SexGeno + (1|RUID), data = chal)
  Late_VFR_tukey_all <- emmeans(Late_VFR_stats_all, pairwise ~ SexGeno, adjust = "tukey")
  pairwise_Late_VFR_tukey_all <- as.data.frame(Late_VFR_tukey_all$contrasts)
  
  Late_VFR_stats <- lm(`late recovery_VF` ~ SexGeno, data = chal1)
  Late_VFR_tukey <- emmeans(Late_VFR_stats, pairwise ~ SexGeno, adjust = "tukey")
  pairwise_Late_VFR_tukey <- as.data.frame(Late_VFR_tukey$contrasts)
  
  Late_HRR_stats_all <- lmer(`late recovery_HR` ~ SexGeno + (1|RUID), data = chal)
  Late_HRR_tukey_all <- emmeans(Late_HRR_stats_all, pairwise ~ SexGeno, adjust = "tukey")
  pairwise_Late_HRR_tukey_all <- as.data.frame(Late_HRR_tukey_all$contrasts)
  
  Late_HRR_stats <- lm(`late recovery_HR` ~ SexGeno, data = chal1)
  Late_HRR_tukey <- emmeans(Late_HRR_stats, pairwise ~ SexGeno, adjust = "tukey")
  pairwise_Late_HRR_tukey <- as.data.frame(Late_HRR_tukey$contrasts)
  
  #Decouple Calculation
  chal$Decouple <- abs((chal$`Latency_Apnea_BoB(B)_to_VF_Recovery` - chal$`Latency_Apnea_BoB(B)_to_HR_Recovery`)/sqrt(2))
  Decouple_stats_all <- lmer(Decouple ~ SexGeno + (1|RUID), data = chal)
  Decouple_tukey_all <- emmeans(Decouple_stats_all, pairwise ~ SexGeno, adjust = "tukey")
  pairwise_Decouple_tukey_all <- as.data.frame(Decouple_tukey_all$contrasts)
  
  chal1$Decouple <- abs((chal1$`Latency_Apnea_BoB(B)_to_VF_Recovery` - chal1$`Latency_Apnea_BoB(B)_to_HR_Recovery`)/sqrt(2))
  Decouple_stats <- lm(Decouple ~ SexGeno, data = chal1)
  Decouple_tukey <- emmeans(Decouple_stats, pairwise ~ SexGeno, adjust = "tukey")
  pairwise_Decouple_tukey <- as.data.frame(Decouple_tukey$contrasts)
  
  # Calculate group sizes for Baseline dataset only
  group_sizes <- base %>%
    group_by(SexGeno) %>%
    summarise(Count = n(), .groups = 'drop') %>%
    arrange(SexGeno)
  
  # Create list with named sheets for Excel
  excel_data <- list(
    "Outliers" = all_outliers,
    "Group_Size" = group_sizes,
    "Genotype_ChiSquare" = geno_chisq_combined,
    "SexGeno_ChiSquare" = sexgeno_chisq_combined,
    "VF_Statistics" = pairwise_VF_tukey,
    "HR_Statistics" = pairwise_HR_tukey,
    "VE_Statistics" = pairwise_VE_tukey,
    "VT_Statistics" = pairwise_VT_tukey,
    "Weight_Statistics" = pairwise_Weight_tukey,
    "Survival_Statistics" = pairwise_surv_tukey,
    "VF_Recovery_Statistics" = pairwise_VFR_tukey,
    "VF_Recovery_Statistics_All" = pairwise_VFR_tukey_all,
    "HR_Recovery_Statistics" = pairwise_HRR_tukey,
    "HR_Recovery_Statistics_All" = pairwise_HRR_tukey_all,
    "Early_VF_Recovery_Statistics" = pairwise_Early_VFR_tukey,
    "Early_HR_Recovery_Statistics" = pairwise_Early_HRR_tukey,
    "Early_VF_Recovery_Statistics_All" = pairwise_Early_VFR_tukey_all,
    "Early_HR_Recovery_Statistics_All" = pairwise_Early_HRR_tukey_all,
    "Late_VF_Recovery_Statistics" = pairwise_Late_VFR_tukey,
    "Late_HR_Recovery_Statistics" = pairwise_Late_HRR_tukey,
    "Late_VF_Recovery_Statistics_All" = pairwise_Late_VFR_tukey_all,
    "Late_HR_Recovery_Statistics_All" = pairwise_Late_HRR_tukey_all,
    "Inital_Gasp_Statistics" = pairwise_gasp_tukey,
    "Gasp_Frequency_Statistics" = pairwise_gFreq_tukey,
    "Inital_Gasp_Statistics_All" = pairwise_gasp_tukey_all,
    "Gasp_Frequency_Statistics_All" = pairwise_gFreq_tukey_all,
    "Decouple_Statistics" = pairwise_Decouple_tukey,
    "Decouple_Statistics_All" = pairwise_Decouple_tukey_all
  )
  
  # Write to Excel
  write_xlsx(excel_data, "Final_Results.xlsx")
  
  return(excel_data)
}

results <- analyze_data(
  wt_pattern = "UBAL::NEG/UBAL::NEG;", 
  het_pattern = "UBAL/Hemizygous;",
  ko_pattern = "UBAL/UBAL;",
  expected_probs_genotype = c(25, 50, 25),
  expected_probs_sexgeno = c(12.5, 12.5, 25, 25, 12.5, 12.5)
)