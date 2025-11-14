######Libraries###########
library(readxl)
library(dplyr)
library(ggplot2)
library(viridis)
library(svglite)
library(broom)
library(stringr)
library(ggpubr)
library(lme4)
library(emmeans)
library(ggsignif)
library(tidyr)
library(writexl)
library(forcats)
library(hms)
library(openxlsx)
library(tibble)
library(lmerTest)

######Define Function Parameters###########
analyze_data <- function(wt_pattern = "UBAL::NEG/UBAL::NEG;", 
                        het_pattern = "UBAL/Hemizygous;",
                        ko_pattern = "UBAL/UBAL;",
                        base_size = 12,
                        base_family = "Arial",
                        title_size = 14,
                        axis_title_size = 14,
                        axis_text_size = 14,
                        strip_text_size = 12,
                        legend_title_size = 10,
                        legend_text_size = 9) {

  
  ######Set Graphing Theme###########
  # Define custom theme for publication-quality graphs
  pub_theme <- function() {
    theme_pubr(base_size = base_size, base_family = base_family) +
      theme_minimal() +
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
  
  
  ######Read Data###########
  # Read the data from the xlsx file
  base <- read_xlsx("Aggregate.xlsx", sheet = "Pre_Challenge_Baseline")
  chal <- read_xlsx("Aggregate.xlsx", sheet = "Challenge_Baseline")
  
  
  ######Prep Data###########
  # Read the data from the xlsx file
  base <- read_xlsx("Aggregate.xlsx", sheet = "Pre_Challenge_Baseline")
  chal <- read_xlsx("Aggregate.xlsx", sheet = "Challenge_Baseline")
  # Verify required columns exist
  required_cols <- c("Genotype", "Sex", "RUID", "Challenges", "HR", "VF", "VT", "VE")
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
  
  ######Mendelian Distribution###########
  mendel_counts <- base %>%
    filter(Geno2 %in% c("WT", "Het", "KO")) %>%
    count(Geno2) %>%
    deframe()
  
  # Ensure order: WT first, Het second, KO last
  mendel_counts <- mendel_counts[c("WT", "Het", "KO")]
  
  # Expected proportions for 1:2:1
  expected_props <- c(1/4, 2/4, 1/4)
  names(expected_props) <- names(mendel_counts)
  
  # Run chi-squared test
  chisq_result <- chisq.test(mendel_counts, p = expected_props)
  
  # Overall Mendelian table
  mendel_overall <- tibble(
    Genotype = names(mendel_counts),
    Observed = as.numeric(mendel_counts),
    Expected = round(sum(mendel_counts) * expected_props, 2),
    `Expected Ratio` = paste(names(expected_props), collapse = ":"),
    Chi2 = chisq_result$statistic,
    df = chisq_result$parameter,
    p.value = chisq_result$p.value
  )
  
  # By-sex breakdown
  mendel_by_sex <- base %>%
    filter(Geno2 %in% c("WT", "Het", "KO")) %>%
    group_by(Sex) %>%
    summarise(
      WT = sum(Geno2 == "WT"),
      Het = sum(Geno2 == "Het"),
      KO = sum(Geno2 == "KO"),
      p_value = chisq.test(c(WT, Het, KO), p = c(1/4, 2/4, 1/4))$p.value,
      .groups = "drop"
    )
  
  ######Marking Unusable Files (if any)###########
  base$`Usable?` <- str_trim(base$`Usable?`)      # remove leading/trailing spaces
  base$`Usable?`[base$`Usable?` == ""] <- NA     # treat empty strings as NA
  
  # Mark data explicitly labeled as unusable
  unusable_ids <- base %>%
    select(RUID, `Usable?`, Geno2) %>%
    filter(is.na(`Usable?`) | `Usable?` != "Yes" | is.na(Geno2)) %>%
    mutate(Reason = case_when(
      is.na(Geno2) & (is.na(`Usable?`) | `Usable?` != "Yes") ~ "Missing genotype; Marked not usable",
      is.na(Geno2) ~ "Missing genotype",
      TRUE ~ "Marked not usable"
    )) %>%
    select(RUID, Reason)
  
  
  ######Indicating Susceptible vs. Normal###########
  # Create additional columns
  base$SexGeno <- paste(base$Sex, base$Geno2)
  chal$SexGeno <- paste(chal$Sex, chal$Geno2)
  
  # ------- Fix this to be based on mean +/- sd
  
  base$Indicator <- ifelse(base$Challenges <= 5, "Susceptible", "Normal")
  chal$Indicator <- ifelse(chal$`Number of Episodes` <= 5, "Susceptible", "Normal")
  
  
  ######Label and Remove All Outliers###########
  # Clean outliers
  variables_to_check <- c("Challenges", "HR", "VF")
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
    
    # Calculate statistical outliers using lm instead of lmer
    model <- lm(as.formula(paste0(var, " ~ SexGeno")), data = base_no_na)
    stat_outliers <- base_no_na %>%
      mutate(residuals = residuals(model)) %>%
      filter(abs(residuals) > 2 * sd(residuals)) %>%
      select(RUID) %>%
      mutate(Reason = paste("Statistical outlier in", var))
    
    outliers_list[[var]] <- bind_rows(na_outliers, stat_outliers)
  }
  
  # Challenge-specific outliers
  challenge_outliers <- chal %>%
    group_by(RUID) %>%
    summarise(Flag = any(`Latency_Exposure_to_Apnea_BoB(B)` > 55, na.rm = TRUE), .groups = "drop") %>%
    filter(Flag) %>%
    transmute(RUID, Reason = "Challenge > 55 seconds")
  
  # Combine all exclusion reasons
  all_outliers <- bind_rows(!!!outliers_list, challenge_outliers, unusable_ids) %>%
    group_by(RUID) %>%
    summarise(Reason = paste(unique(Reason), collapse = "; "), .groups = "drop") %>%
    arrange(RUID)
  
  # Remove outliers from datasets
  base <- base %>%
    filter(!RUID %in% all_outliers$RUID)
  chal <- chal %>%
    filter(!RUID %in% all_outliers$RUID)
  
  ######Set Base Groups (Genotype x Sex)###########
  # Set consistent factor levels for SexGeno (F/M F/M) and SexGeno1 (F/F/F M/M/M)
  sex_geno_levels <- c("Female WT", "Male WT", "Female Het", "Male Het", "Female KO", "Male KO")
  base$SexGeno <- factor(base$SexGeno, levels = sex_geno_levels)
  chal$SexGeno <- factor(chal$SexGeno, levels = sex_geno_levels)
  
  plot_sex_geno_levels <- c("Female WT", "Female Het", "Female KO", "Male WT", "Male Het", "Male KO")
  base$SexGeno1 <- factor(base$SexGeno, levels = plot_sex_geno_levels)
  chal$SexGeno1 <- factor(chal$SexGeno, levels = plot_sex_geno_levels)

  # Create chal1 subset 
  chal1 <- subset(chal, trial_number == 1)
  chal1$SexGeno <- factor(chal1$SexGeno, levels = sex_geno_levels)
  
  # Create color palette for SexGeno groups
  full_palette <- c(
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
  
  sig_stars <- function(p) {
    if (is.na(p)) return("")
    else if (p < 0.0001) return("****")
    else if (p < 0.001) return("***")
    else if (p < 0.01) return("**")
    else if (p < 0.05) return("*")
    else return("ns")
  }
  
  # --- Function to calculate adaptive Y-axis positions for plots - used for both scaling graphs but also adding significance bars to non-susceptible marked plots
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
    gap_y <- 0.08 * data_range
    buffer <- 0.2 * data_range
    
    # --- Significance bars
    if (!is.null(comparisons_sig) && length(comparisons_sig) > 0) {
      n_comparisons <- length(comparisons_sig)
      
      # Increase vertical spacing depending on number of comparisons
      gap_y <- (0.10 + 0.02 * n_comparisons) * data_range
      
      y_positions_sig <- max_y + gap_y * seq_len(n_comparisons)
      y_axis_top_raw <- max(y_positions_sig, na.rm = TRUE) + 0.2 * gap_y
    } else {
      y_positions_sig <- NULL
      y_axis_top_raw <- max_y + buffer
    }
    
    # --- Round min_y down and y_axis_top up to nice multiples
    magnitude <- 10^floor(log10(data_range))
    y_lower <- floor(min_y / magnitude) * magnitude
    y_upper <- ceiling(y_axis_top_raw / magnitude) * magnitude
    
    # --- Compute step size (divide into ~5 ticks)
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
  
  run_tukey_and_plot <- function(data, response, y_label, filename_prefix,
                                 full_palette, pub_theme, use_lmer = FALSE,
                                 plot_title = NULL) {
    
    if (is.null(plot_title)) {
      plot_title <- y_label
    }
    
    # --- Build safe formula with backticks around response
    formula_safe <- if (use_lmer) {
      if (!("RUID" %in% names(data))) stop("use_lmer = TRUE but 'RUID' column not found in data.")
      as.formula(paste0("`", response, "` ~ SexGeno + (1|RUID)"))
    } else {
      as.formula(paste0("`", response, "` ~ SexGeno"))
    }
    
    # --- Fit model
    model <- if (use_lmer) {
      lmer(formula_safe, data = data)
    } else {
      lm(formula_safe, data = data)
    }
    
    # --- Tukey test
    tukey_res <- emmeans(model, pairwise ~ SexGeno)
    tukey_df <- as.data.frame(tukey_res$contrasts)
    
    # --- Clean Tukey table
    tukey_clean <- tukey_df %>%
      mutate(Significance = sapply(p.value, sig_stars))
    
    # --- Extract significant comparisons (if any)
    comparisons_sig <- NULL
    annotations_sig <- NULL
    comparisons_sig_list <- NULL
    if (any(tukey_df$p.value < 0.05, na.rm = TRUE)) {
      comparisons_sig <- tukey_df %>%
        filter(p.value < 0.05) %>%
        mutate(
          group1 = sub(" -.*", "", contrast),
          group2 = sub(".*- ", "", contrast)
        ) %>%
        select(group1, group2)
      
      annotations_sig <- tukey_df %>%
        filter(p.value < 0.05) %>%
        mutate(star = sapply(p.value, sig_stars)) %>%
        pull(star)
      
      # --- Convert to list of vectors for geom_signif
      comparisons_sig_list <- purrr::pmap(comparisons_sig, c)
    }
    
    # --- Adaptive Y-axis scaling
    y_data <- calc_y_positions(data, response, comparisons_sig_list)
    y_lower <- y_data$min_y
    y_upper <- y_data$y_axis_top
    
    # --- Base plot setup
    base_plot <- ggplot(data, aes(x = SexGeno, y = .data[[response]], fill = SexGeno)) +
      geom_boxplot(outlier.colour = "black", outlier.shape = 20,
                   show.legend = FALSE, alpha = 0.7) +
      geom_point(size = 2.5, alpha = 1, stroke = 1, pch = 21,
                 position = position_jitterdodge(dodge.width = 0.5),
                 show.legend = FALSE) +
      scale_fill_manual(values = full_palette) +
      labs(title = plot_title, x = "", y = y_label) +
      scale_y_continuous(
        limits = c(y_lower, y_upper),
        breaks = seq(y_lower, y_upper, by = y_data$step_size)
      ) +
      pub_theme() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
    
    # --- Add significance bars if there are any
    if (!is.null(comparisons_sig_list) && length(comparisons_sig_list) > 0) {
      base_plot <- base_plot +
        geom_signif(
          comparisons = comparisons_sig_list,
          annotations = annotations_sig,
          y_position = y_data$y_positions_sig,
          tip_length = 0.01,
          textsize = 5,
          vjust = 0.5  # slight offset to reduce overlap
        )
    }
    
    # --- Save plot
    ggsave(paste0(filename_prefix, ".svg"), plot = base_plot, device = "svg",
           width = 10, height = 6, dpi = 300)
    
    message(paste(filename_prefix, "- Completed"))
    
    list(
      plot = base_plot,
      tukey_raw = tukey_df,
      tukey_clean = tukey_clean
    )
  }
  
  VF_y_data    <- calc_y_positions(base, "VF", NULL)
  HR_y_data    <- calc_y_positions(base, "HR", NULL)
  VFR_y_data   <- calc_y_positions(chal1, "Latency_Apnea_BoB(B)_to_VF_Recovery", NULL)
  HRR_y_data   <- calc_y_positions(chal1, "Latency_Apnea_BoB(B)_to_HR_Recovery", NULL)
  Gaspall_y_data <- calc_y_positions(chal, "Latency_Apnea_BoB(B)_to_1st_Gasp", NULL)
  gasp_y_data    <- calc_y_positions(chal1, "Latency_Apnea_BoB(B)_to_1st_Gasp", NULL)
  gFreqall_y_data <- calc_y_positions(chal, "Latency_1st_to_2nd_Gasp", NULL)
  gFreq_y_data    <- calc_y_positions(chal1, "Latency_1st_to_2nd_Gasp", NULL)
  
  VF_results <- run_tukey_and_plot(
    data = base,
    response = "VF",
    y_label = "VF (breaths/min)",
    filename_prefix = "Average_Baseline_VF",
    plot_title = "Baseline Ventilatory Frequency",
    full_palette = full_palette,
    pub_theme = pub_theme,
    use_lmer = FALSE
  )
  
  VF_ind <- ggplot(base, aes(x = SexGeno, y = VF)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20,
                 fill = "white", alpha = 0.7) +
    geom_point(aes(fill = Indicator), size = 2.5, alpha = 1, stroke = 1,
               pch = 21, position = position_jitter(width = 0.2)) +
    labs(
      title = "Average Baseline VF",
      x = "",
      y = "VF (breaths/min)"
    ) +
    scale_y_continuous(
      limits = c(
        VF_y_data$min_y - 0.05 * (VF_y_data$y_axis_top - VF_y_data$min_y),
        VF_y_data$y_axis_top
      ),
      breaks = seq(
        from = VF_y_data$min_y,
        to = VF_y_data$y_axis_top,
        by = VF_y_data$step_size
      )
    ) +
    scale_fill_manual(values = indicator_colors, name = NULL) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  ggsave("VF_Indicator.svg", plot = VF_ind, device = 'svg', width = 10, height = 6, dpi = 300)
  
  base <- base %>%
    mutate(VT_g = `VT/g`)
  
  # Calculate y-axis limits using the new function
  VT_y_data <- calc_y_positions(base, "VT_g", NULL)
  
  VT_results <- run_tukey_and_plot(
    data = base,
    response = "VT_g",
    y_label = "VT (mL/breath/g)",
    filename_prefix = "Average_Baseline_VT",
    plot_title = "Baseline Tidal Volume",
    full_palette = full_palette,
    pub_theme = pub_theme,
    use_lmer = FALSE
  )
  
  VT_ind <- ggplot(base, aes(x = SexGeno, y = VT_g)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, fill = "white", alpha = 0.7) +
    geom_point(aes(fill = Indicator), size = 2.5, alpha = 1, stroke = 1, pch = 21, 
               position = position_jitter(width = 0.2)) +
    labs(title = "Average Baseline VT",
         y = "VT (mL/breath/g)",
         x = "") +
    scale_y_continuous(
      limits = c(
        VT_y_data$min_y - 0.05 * (VT_y_data$y_axis_top - VT_y_data$min_y),
        VT_y_data$y_axis_top),
      breaks = seq(
        from = VT_y_data$min_y,
        to = VT_y_data$y_axis_top,
        by = VT_y_data$step_size)) +
    scale_fill_manual(values = indicator_colors, name = NULL) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave("VT_Indicator.svg", plot = VT_ind, device = 'svg', width = 10, height = 6, dpi = 300)
  
  
  HR_results <- run_tukey_and_plot(
    data = base,
    response = "HR",
    y_label = "HR (beats/min)",
    filename_prefix = "Average_Baseline_HR",
    plot_title = "Baseline Heart Rate",
    full_palette = full_palette,
    pub_theme = pub_theme,
    use_lmer = FALSE
  )
  
  HR_ind <- ggplot(base, aes(x = SexGeno, y = HR)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, fill = "white", alpha = 0.7) +
    geom_point(aes(fill = Indicator), size = 2.5, alpha = 1, stroke = 1, pch = 21, 
               position = position_jitter(width = 0.2)) +
    labs(title = "Average Baseline HR", y = "HR (beats/min)", x = "") +
    scale_y_continuous(
      limits = c(
        HR_y_data$min_y - 0.05 * (HR_y_data$y_axis_top - HR_y_data$min_y),
        HR_y_data$y_axis_top
      ),
      breaks = seq(from = HR_y_data$min_y, to = HR_y_data$y_axis_top, by = HR_y_data$step_size)
    ) +
    scale_fill_manual(values = indicator_colors, name = NULL) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave("HR_Indicator.svg", plot = HR_ind, device = 'svg', width = 10, height = 6, dpi = 300)
  
  base <- base %>%
    mutate(VE_g = `VE/g`)
  
  VE_y_data    <- calc_y_positions(base, "VE_g", NULL)
  
  VE_results <- run_tukey_and_plot(
    data = base,
    response = "VE_g",
    y_label = "VE (mL/min/g)",
    filename_prefix = "Average_Baseline_VE",
    plot_title = "Baseline Minute Ventilation",
    full_palette = full_palette,
    pub_theme = pub_theme,
    use_lmer = FALSE
  )
  
  VE_ind <- ggplot(base, aes(x = SexGeno, y = VE_g)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, fill = "white", alpha = 0.7) +
    geom_point(
      aes(fill = Indicator),
      size = 2.5, alpha = 1, stroke = 1, pch = 21,
      position = position_jitterdodge(dodge.width = 0.5, jitter.width = 0.2)
    ) +
    labs(title = "Average Baseline VE", y = "VE (mL/min/g)", x = "") +
    scale_y_continuous(
      limits = c(
        VE_y_data$min_y - 0.05 * (VE_y_data$y_axis_top - VE_y_data$min_y),
        VE_y_data$y_axis_top 
      ),
      breaks = seq(from = VE_y_data$min_y, to = VE_y_data$y_axis_top, by = VE_y_data$step_size)
    ) +
    scale_fill_manual(values = indicator_colors, name = NULL) +
    pub_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave("VE_Indicator.svg", plot = VE_ind, device = 'svg', width = 10, height = 6, dpi = 300)
  
  surv_results <- run_tukey_and_plot(
    data = base,
    response = "Challenges",
    y_label = "Number of Challenges",
    filename_prefix = "survival",
    plot_title = "Total Number of Challenges Survived",
    full_palette = full_palette,
    pub_theme = pub_theme,
    use_lmer = FALSE
  )
  
  ###--------DECOUPLE ALL (HR AND VF)-----
  chal$Decouple <- abs((chal$`Latency_Apnea_BoB(B)_to_VF_Recovery` - chal$`Latency_Apnea_BoB(B)_to_HR_Recovery`)/sqrt(2))
  
  Decouple_stats_all <- lmer(Decouple ~ SexGeno + (1 | RUID), data = chal)
  
  Decouple_tukey_all <- emmeans(Decouple_stats_all, pairwise ~ SexGeno, adjust = "tukey")
  filtered_pairwise_Decouple_tukey_all_clean <- as.data.frame(Decouple_tukey_all$contrasts) %>%
    tidyr::separate(contrast, into = c("Group1", "Group2"), sep = " - ")
  
  Decoup <- ggplot(chal, aes(x = `Latency_Apnea_BoB(B)_to_HR_Recovery`, y = `Latency_Apnea_BoB(B)_to_VF_Recovery`, 
                             color = factor(trial_number))) +
    facet_wrap(vars(factor(SexGeno1, levels = plot_sex_geno_levels))) +
    geom_point(size = 2.5, alpha = 0.8, stroke = 1) +  
    geom_abline(slope = 1, intercept = 0, linetype = "solid", color = "black", alpha = 0.5) +
    scale_color_viridis_d(option = "turbo") +
    scale_shape_manual(values = c(16, 17)) +
    pub_theme() +
    coord_fixed(ratio = 1) +
    scale_x_continuous(breaks = seq(0, 1000, by = 250), limits = c(0, 1000)) +
    scale_y_continuous(breaks = seq(0, 1000, by = 250), limits = c(0, 1000)) +
    labs(title = "HR vs VF Recovery (All Challenges)",
         y = "Apnea to VF Recovery (s)", 
         x = "Apnea to HR Recovery (s)",
         color = "Trial") +
    theme(strip.text = element_text(size = 12))
  ggsave("Decouple.svg", plot = Decoup, device = 'svg', width = 12, height = 10, dpi = 300)
  
  message("Decouple ALL- Completed")
  
  ###--------DECOUPLE CHALLENGE 1 (HR and VF)-----
  chal1$Decouple <- abs((chal1$`Latency_Apnea_BoB(B)_to_VF_Recovery` - chal1$`Latency_Apnea_BoB(B)_to_HR_Recovery`)/sqrt(2))
  Decouple_stats <- lm(Decouple ~ SexGeno, data = chal1)
  Decouple_tukey <- emmeans(Decouple_stats, pairwise ~ SexGeno, adjust = "tukey")
  pairwise_Decouple_tukey <- as.data.frame(Decouple_tukey$contrasts)
  
  pairwise_Decouple_tukey <- pairwise_Decouple_tukey %>%
    dplyr::rename(Contrast = dplyr::matches("contrast"))
  
  filtered_pairwise_Decouple_tukey_clean <- pairwise_Decouple_tukey %>%
    tidyr::separate(Contrast, into = c("Group1", "Group2"),
                    sep = " - | vs ", remove = FALSE)
  
  DecoupC1 <- ggplot(chal1, aes(x = `Latency_Apnea_BoB(B)_to_HR_Recovery`, y = `Latency_Apnea_BoB(B)_to_VF_Recovery`, 
                                color = factor(trial_number))) +
    facet_wrap(vars(factor(SexGeno1, levels = plot_sex_geno_levels))) +
    geom_point(size = 2.5, alpha = 1, stroke = 1) +  
    geom_abline(slope = 1, intercept = 0, linetype = "solid", color = "black") +
    scale_color_viridis_d(guide = "none") +
    scale_shape_manual(values = c(16, 17)) +
    pub_theme() +
    coord_fixed(ratio = 1) +
    scale_x_continuous(breaks = seq(0, 1000, by = 250), limits = c(0, 1000)) +
    scale_y_continuous(breaks = seq(0, 1000, by = 250), limits = c(0, 1000)) +
    labs(title = "HR vs VF Recovery (Challenge 1)",
         y = "Apnea to VF Recovery (s)", 
         x = "Apnea to HR Recovery (s)") +
    theme(strip.text = element_text(size = 12))
  ggsave("DecoupleC1.svg", plot = DecoupC1, device = 'svg', width = 12, height = 10, dpi = 300)
  
  DecoupID <- ggplot(chal1, aes(x = `Latency_Apnea_BoB(B)_to_HR_Recovery`, y = `Latency_Apnea_BoB(B)_to_VF_Recovery`, 
                                color = factor(Indicator))) +
    facet_wrap(vars(factor(SexGeno1, levels = plot_sex_geno_levels))) +
    geom_point(size = 2.5, alpha = 1, stroke = 1) +  
    geom_abline(slope = 1, intercept = 0, linetype = "solid", color = "black") +
    scale_color_manual(values = indicator_colors) +
    scale_shape_manual(values = c(16, 17)) +
    pub_theme() +
    coord_fixed(ratio = 1) +
    scale_x_continuous(breaks = seq(0, 1000, by = 250), limits = c(0, 1000)) +
    scale_y_continuous(breaks = seq(0, 1000, by = 250), limits = c(0, 1000)) +
    labs(title = "HR vs VF Recovery (Challenge 1)",
         y = "Apnea to VF Recovery (s)", 
         x = "Apnea to HR Recovery (s)",
         color = "Susceptibility") +
    theme(strip.text = element_text(size = 12))
  ggsave("DecoupleC1ID.svg", plot = DecoupID, device = 'svg', width = 12, height = 10, dpi = 300)
  
  message("Decouple Challenge 1- Completed")
  
  VFR_results <- run_tukey_and_plot(
    data = chal1,
    response = "Latency_Apnea_BoB(B)_to_VF_Recovery",
    y_label = "Apnea to VF Recovery (s)",
    filename_prefix = "VFR",
    plot_title = "Latency From Apnea to Ventilatory Frequency Recovery (Challenge 1)",
    full_palette = full_palette,
    pub_theme = pub_theme,
    use_lmer = FALSE
  )
  
  VFR_ind <- ggplot(chal1, aes(x = SexGeno, y = `Latency_Apnea_BoB(B)_to_VF_Recovery`)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, fill = "white", alpha = 0.7) +
    geom_point(aes(fill = Indicator), size = 2.5, stroke = 1, pch = 21, position = position_jitter(width = 0.2)) +
    labs(title = "Apnea to VF Recovery (Challenge 1)", y = "Apnea to VF Recovery (s)", x = "") +
    scale_y_continuous(
      limits = c(0, VFR_y_data$y_axis_top),
      breaks = seq(0, VFR_y_data$y_axis_top, by = VFR_y_data$step_size)
    ) +
    scale_fill_manual(values = indicator_colors, name = NULL) +
    pub_theme() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave("VF_Recovery_Indicator.svg", plot = VFR_ind, device = 'svg', width = 10, height = 6, dpi = 300)
  
  VFR_all_results <- run_tukey_and_plot(
    data = chal,
    response = "Latency_Apnea_BoB(B)_to_VF_Recovery",
    y_label = "Apnea to VF Recovery (s)",
    filename_prefix = "VFR_all",
    plot_title = "Latency From Apnea to Ventilatory Frequency Recovery (All Challenges)",
    full_palette = full_palette,
    pub_theme = pub_theme,
    use_lmer = TRUE
  )
  
  HRR_results <- run_tukey_and_plot(
    data = chal1,
    response = "Latency_Apnea_BoB(B)_to_HR_Recovery",
    y_label = "Apnea to HR Recovery (s)",
    filename_prefix = "HRR",
    plot_title = "Latency From Apnea to Heart Rate Recovery (Challenge 1)",
    full_palette = full_palette,
    pub_theme = pub_theme,
    use_lmer = FALSE
  )
  
  HRR_ind <- ggplot(chal1, aes(x = SexGeno, y = `Latency_Apnea_BoB(B)_to_HR_Recovery`)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, fill = "white", alpha = 0.7) +
    geom_point(aes(fill = Indicator), size = 2.5, stroke = 1, pch = 21, position = position_jitter(width = 0.2)) +
    labs(title = "Apnea to HR Recovery (Challenge 1)", y = "Apnea to HR Recovery (s)", x = "") +
    scale_y_continuous(
      limits = c(0, HRR_y_data$y_axis_top),
      breaks = seq(0, HRR_y_data$y_axis_top, by = HRR_y_data$step_size)
    ) +
    scale_fill_manual(values = indicator_colors, name = NULL) +
    pub_theme() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave("HR_Recovery_Indicator.svg", plot = HRR_ind, device = 'svg', width = 10, height = 6, dpi = 300)
  
  HRR_all_results <- run_tukey_and_plot(
    data = chal,
    response = "Latency_Apnea_BoB(B)_to_HR_Recovery",
    y_label = "Apnea to HR Recovery (s)",
    filename_prefix = "HRR_all",
    plot_title = "Latency From Apnea to Heart Rate Recovery (All Challenges)",
    full_palette = full_palette,
    pub_theme = pub_theme,
    use_lmer = TRUE
  )
  
  Gasp_all_results <- run_tukey_and_plot(
    data = chal,
    response = "Latency_Apnea_BoB(B)_to_1st_Gasp",
    y_label = "Apnea to Initial Gasp (s)",
    filename_prefix = "Gasp_all",
    plot_title = "Latency From Apnea to 1st Gasp (All Challenges)",
    full_palette = full_palette,
    pub_theme = pub_theme,
    use_lmer = TRUE
  )
  
  gaspall_ind <- ggplot(chal, aes(x = SexGeno, y = `Latency_Apnea_BoB(B)_to_1st_Gasp`)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, fill = "white", alpha = 0.7) +
    geom_point(aes(fill = Indicator), size = 2.5, stroke = 1, pch = 21, position = position_jitter(width = 0.2)) +
    labs(title = "Apnea to Initial Gasp (All Challenges)", y = "Apnea to Initial Gasp (s)", x = "") +
    scale_fill_manual(values = indicator_colors, name = NULL) +
    scale_y_continuous(
      limits = c(0, Gaspall_y_data$y_axis_top),
      breaks = seq(0, Gaspall_y_data$y_axis_top, by = Gaspall_y_data$step_size)
    ) +
    pub_theme() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave("Gasp_All_Indicator.svg", plot = gaspall_ind, device = 'svg', width = 10, height = 6, dpi = 300)
  
  Gasp_results <- run_tukey_and_plot(
    data = chal1,
    response = "Latency_Apnea_BoB(B)_to_1st_Gasp",
    y_label = "Apnea to Initial Gasp (s)",
    filename_prefix = "Gasp",
    plot_title = "Latency From Apnea to 1st Gasp (Challenge 1)",
    full_palette = full_palette,
    pub_theme = pub_theme,
    use_lmer = FALSE
  )
  
  gasp_indC1 <- ggplot(chal1, aes(x = SexGeno, y = `Latency_Apnea_BoB(B)_to_1st_Gasp`)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, fill = "white", alpha = 0.7) +
    geom_point(aes(fill = Indicator), size = 2.5, stroke = 1, pch = 21, position = position_jitter(width = 0.2)) +
    labs(title = "Apnea to Initial Gasp (Challenge 1)", y = "Apnea to Initial Gasp (s)", x = "") +
    scale_y_continuous(
      limits = c(0, gasp_y_data$y_axis_top),
      breaks = seq(0, gasp_y_data$y_axis_top, by = gasp_y_data$step_size)
    ) +
    scale_fill_manual(values = indicator_colors, name = NULL) +
    pub_theme() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave("Gasp_Indicator_C1.svg", plot = gasp_indC1, device = 'svg', width = 10, height = 6, dpi = 300)
  
  Gfreq_all_results <- run_tukey_and_plot(
    data = chal,
    response = "Latency_1st_to_2nd_Gasp",
    y_label = "Gasp Latency (s)",
    filename_prefix = "Gfreq_all",
    plot_title = "Latency From 1st to 2nd Gasp (All Challenges)",
    full_palette = full_palette,
    pub_theme = pub_theme,
    use_lmer = TRUE
  )
  
  gaspLall_ind <- ggplot(chal, aes(x = SexGeno, y = `Latency_1st_to_2nd_Gasp`)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, fill = "white", alpha = 0.7) +
    geom_point(aes(fill = Indicator), size = 2.5, stroke = 1, pch = 21, position = position_jitter(width = 0.2)) +
    labs(title = "Latency from 1st to 2nd Gasp (All Challenges)", y = "Gasp Latency (s)", x = "") +
    scale_fill_manual(values = indicator_colors, name = NULL) +
    scale_y_continuous(
      limits = c(0, gFreqall_y_data$y_axis_top),
      breaks = seq(0, gFreqall_y_data$y_axis_top, by = gFreqall_y_data$step_size)
    ) +
    pub_theme() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave("Gasp_Frequency_All_Indicator.svg", plot = gaspLall_ind, device = 'svg', width = 10, height = 6, dpi = 300)
  
  Gfreq_results <- run_tukey_and_plot(
    data = chal1,
    response = "Latency_1st_to_2nd_Gasp",
    y_label = "Gasp Latency (s)",
    plot_title = "Latency From 1st to 2nd Gasp (Challenge 1)",
    filename_prefix = "Gfreq",
    full_palette = full_palette,
    pub_theme = pub_theme,
    use_lmer = FALSE
  )
  
  gaspL_indC1 <- ggplot(chal1, aes(x = SexGeno, y = `Latency_1st_to_2nd_Gasp`)) +
    geom_boxplot(outlier.colour = "black", outlier.shape = 20, fill = "white", alpha = 0.7) +
    geom_point(aes(fill = Indicator), size = 2.5, stroke = 1, pch = 21, position = position_jitter(width = 0.2)) +
    labs(title = "Latency from 1st to 2nd Gasp (Challenge 1)", y = "Gasp Latency (s)", x = "") +
    scale_fill_manual(values = indicator_colors, name = NULL) +
    scale_y_continuous(
      limits = c(0, gFreq_y_data$y_axis_top),
      breaks = seq(0, gFreq_y_data$y_axis_top, by = gFreq_y_data$step_size)
    ) +
    pub_theme() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave("Gasp_Frequency_Indicator_C1.svg", plot = gaspL_indC1, device = 'svg', width = 10, height = 6, dpi = 300)
  
  eVFR_all_results <- run_tukey_and_plot(
    data = chal,
    response = "early recovery_VF",
    y_label = "Early VF Recovery (breaths/min)",
    filename_prefix = "eVFR_all",
    plot_title = "Early Ventilatory Frequency Recovery (All Challenges)",
    full_palette = full_palette,
    pub_theme = pub_theme,
    use_lmer = TRUE
  )
  
  eVFR_results <- run_tukey_and_plot(
    data = chal1,
    response = "early recovery_VF",
    y_label = "Early VF Recovery (breaths/min)",
    plot_title = "Early Ventilatory Frequency Recovery (Challenge 1)",
    filename_prefix = "eVFR",
    full_palette = full_palette,
    pub_theme = pub_theme,
    use_lmer = FALSE
  )
  
  lVFR_all_results <- run_tukey_and_plot(
    data = chal,
    response = "late recovery_VF",
    y_label = "Late VF Recovery (breaths/min)",
    filename_prefix = "lVFR_all",
    plot_title = "Late Ventilatory Frequency Recovery (All Challenges)",
    full_palette = full_palette,
    pub_theme = pub_theme,
    use_lmer = TRUE
  )
  
  lVFR_results <- run_tukey_and_plot(
    data = chal1,
    response = "late recovery_VF",
    y_label = "Late VF Recovery (breaths/min)",
    filename_prefix = "lVFR",
    plot_title = "Late Ventilatory Frequency Recovery (Challenge 1)",
    full_palette = full_palette,
    pub_theme = pub_theme,
    use_lmer = FALSE
  )
  
  eHRR_all_results <- run_tukey_and_plot(
    data = chal,
    response = "early recovery_HR",
    y_label = "Early HR Recovery (beats/min)",
    filename_prefix = "eHRR_all",
    plot_title = "Early Heart Rate Recovery (All Challenges)",
    full_palette = full_palette,
    pub_theme = pub_theme,
    use_lmer = TRUE
  )
  
  eHRR_results <- run_tukey_and_plot(
    data = chal1,
    response = "early recovery_HR",
    y_label = "Early HR Recovery (beats/min)",
    filename_prefix = "eHRR",
    plot_title = "Early Heart Rate Recovery (Challenge 1)",
    full_palette = full_palette,
    pub_theme = pub_theme,
    use_lmer = FALSE
  )
  
  lHRR_all_results <- run_tukey_and_plot(
    data = chal,
    response = "late recovery_HR",
    y_label = "Late HR Recovery (beats/min)",
    filename_prefix = "lHRR_all",
    plot_title = "Late Heart Rate Recovery (All Challenges)",
    full_palette = full_palette,
    pub_theme = pub_theme,
    use_lmer = TRUE
  )
  
  lHRR_results <- run_tukey_and_plot(
    data = chal1,
    response = "late recovery_HR",
    y_label = "Late HR Recovery (beats/min)",
    filename_prefix = "lHRR",
    plot_title = "Late Heart Rate Recovery (Challenge 1)",
    full_palette = full_palette,
    pub_theme = pub_theme,
    use_lmer = FALSE
  )
  
  ###--------EARLY VS LATE VF RECOVERY ALL-----
  VF_Recovery_Comp <- ggplot(chal, aes(x = `early recovery_VF`, y = `late recovery_VF`, 
                                       color = factor(trial_number))) +
    facet_wrap(vars(factor(SexGeno1, levels = plot_sex_geno_levels))) +
    geom_point(size = 2.5, alpha = 0.8, stroke = 1) +  
    geom_abline(slope = 1, intercept = 0, linetype = "solid", color = "black", alpha = 0.5) +
    scale_color_viridis_d(option = "turbo") +
    pub_theme() +
    coord_fixed(ratio = 1) +
    scale_x_continuous(breaks = seq(100, 500, by = 100), limits = c(100, 500)) +
    scale_y_continuous(breaks = seq(100, 500, by = 100), limits = c(100, 500)) +
    labs(title = "Early vs Late VF Recovery (All Challenges)",
         y = "Late VF Recovery (breaths/min)", 
         x = "Early VF Recovery (breaths/min)",
         color = "Trial") +
    theme(strip.text = element_text(size = 12))
  ggsave("VF_Recovery_Comparison.svg", plot = VF_Recovery_Comp, device = 'svg', width = 12, height = 10, dpi = 300)
  
  VF_Recovery_CompID <- ggplot(chal, aes(x = `early recovery_VF`, y = `late recovery_VF`, 
                                         color = factor(Indicator))) +
    facet_wrap(vars(factor(SexGeno1, levels = plot_sex_geno_levels))) +
    geom_point(size = 2.5, alpha = 1, stroke = 1) +  
    geom_abline(slope = 1, intercept = 0, linetype = "solid", color = "black") +
    scale_color_manual(values = indicator_colors) +
    pub_theme() +
    coord_fixed(ratio = 1) +
    scale_x_continuous(breaks = seq(100, 500, by = 100), limits = c(100, 500)) +
    scale_y_continuous(breaks = seq(100, 500, by = 100), limits = c(100, 500)) +
    labs(title = "Early vs Late VF Recovery (All Challenges)",
         y = "Late VF Recovery (breaths/min)", 
         x = "Early VF Recovery (breaths/min)",
         color = "Susceptibility") +
    theme(strip.text = element_text(size = 12))
  ggsave("VF_Recovery_ComparisonID.svg", plot = VF_Recovery_CompID, device = 'svg', width = 12, height = 10, dpi = 300)
  
  message("Early VS Late VF Recovery ALL- Completed")
  
  ###--------EARLY VS LATE VF RECOVERY CHALLENGE 1-----
  VF_Recovery_Comp_T1 <- ggplot(chal1, aes(x = `early recovery_VF`, y = `late recovery_VF`, 
                                           color = factor(trial_number))) +
    facet_wrap(vars(factor(SexGeno1, levels = plot_sex_geno_levels))) +
    geom_point(size = 2.5, alpha = 0.8, stroke = 1) +  
    geom_abline(slope = 1, intercept = 0, linetype = "solid", color = "black", alpha = 0.5) +
    scale_color_viridis_d(guide = "none") +
    pub_theme() +
    coord_fixed(ratio = 1) +
    scale_x_continuous(breaks = seq(100, 500, by = 100), limits = c(100, 500)) +
    scale_y_continuous(breaks = seq(100, 500, by = 100), limits = c(100, 500)) +
    labs(title = "Early vs Late VF Recovery (Challenge 1)",
         y = "Late VF Recovery (breaths/min)", 
         x = "Early VF Recovery (breaths/min)") +
    theme(strip.text = element_text(size = 12))
  ggsave("VF_Recovery_Comparison_T1.svg", plot = VF_Recovery_Comp_T1, device = 'svg', width = 12, height = 10, dpi = 300)
  
  VF_Recovery_CompID_T1 <- ggplot(chal1, aes(x = `early recovery_VF`, y = `late recovery_VF`, 
                                             color = factor(Indicator))) +
    facet_wrap(vars(factor(SexGeno1, levels = plot_sex_geno_levels))) +
    geom_point(size = 2.5, alpha = 1, stroke = 1) +  
    geom_abline(slope = 1, intercept = 0, linetype = "solid", color = "black") +
    scale_color_manual(values = indicator_colors) +
    pub_theme() +
    coord_fixed(ratio = 1) +
    scale_x_continuous(breaks = seq(100, 500, by = 100), limits = c(100, 500)) +
    scale_y_continuous(breaks = seq(100, 500, by = 100), limits = c(100, 500)) +
    labs(title = "Early vs Late VF Recovery (Challenge 1)",
         y = "Late VF Recovery (breaths/min)", 
         x = "Early VF Recovery (breaths/min)",
         color = "Susceptibility") +
    theme(strip.text = element_text(size = 12))
  ggsave("VF_Recovery_ComparisonID_T1.svg", plot = VF_Recovery_CompID_T1, device = 'svg', width = 12, height = 10, dpi = 300)
  
  message("Early VS Late VF Recovery Challenge 1- Completed")
  
  ###--------EARLY VS LATE HR RECOVERY ALL-----
  HR_Recovery_Comp <- ggplot(chal, aes(x = `early recovery_HR`, y = `late recovery_HR`, 
                                       color = factor(trial_number))) +
    facet_wrap(vars(factor(SexGeno1, levels = plot_sex_geno_levels))) +
    geom_point(size = 2.5, alpha = 0.8, stroke = 1) +  
    geom_abline(slope = 1, intercept = 0, linetype = "solid", color = "black", alpha = 0.5) +
    scale_color_viridis_d(option = "turbo") +
    pub_theme() +
    coord_fixed(ratio = 1) +
    scale_x_continuous(breaks = seq(400, 700, by = 50), limits = c(400, 700)) +
    scale_y_continuous(breaks = seq(400, 700, by = 50), limits = c(400, 700)) +
    labs(title = "Early vs Late HR Recovery (All Challenges)",
         y = "Late HR Recovery (beats/min)", 
         x = "Early HR Recovery (beats/min)",
         color = "Trial") +
    theme(strip.text = element_text(size = 12))
  ggsave("HR_Recovery_Comparison.svg", plot = HR_Recovery_Comp, device = 'svg', width = 12, height = 10, dpi = 300)
  
  HR_Recovery_CompID <- ggplot(chal, aes(x = `early recovery_HR`, y = `late recovery_HR`, 
                                         color = factor(Indicator))) +
    facet_wrap(vars(factor(SexGeno1, levels = plot_sex_geno_levels))) +
    geom_point(size = 2.5, alpha = 1, stroke = 1) +  
    geom_abline(slope = 1, intercept = 0, linetype = "solid", color = "black") +
    scale_color_manual(values = indicator_colors) +
    pub_theme() +
    coord_fixed(ratio = 1) +
    scale_x_continuous(breaks = seq(400, 700, by = 50), limits = c(400, 700)) +
    scale_y_continuous(breaks = seq(400, 700, by = 50), limits = c(400, 700)) +
    labs(title = "Early vs Late HR Recovery (All Challenges)",
         y = "Late HR Recovery (beats/min)", 
         x = "Early HR Recovery (beats/min)",
         color = "Susceptibility") +
    theme(strip.text = element_text(size = 12))
  ggsave("HR_Recovery_ComparisonID.svg", plot = HR_Recovery_CompID, device = 'svg', width = 12, height = 10, dpi = 300)
  
  message("Early VS Late HR Recovery ALL- Completed")
  
  ###--------EARLY VS LATE HR RECOVERY CHALLENGE 1-----
  HR_Recovery_Comp_T1 <- ggplot(chal1, aes(x = `early recovery_HR`, y = `late recovery_HR`, 
                                           color = factor(trial_number))) +
    facet_wrap(vars(factor(SexGeno1, levels = plot_sex_geno_levels))) +
    geom_point(size = 2.5, alpha = 0.8, stroke = 1) +  
    geom_abline(slope = 1, intercept = 0, linetype = "solid", color = "black", alpha = 0.5) +
    scale_color_viridis_d(guide = "none") +
    pub_theme() +
    coord_fixed(ratio = 1) +
    scale_x_continuous(breaks = seq(400, 700, by = 50), limits = c(400, 700)) +
    scale_y_continuous(breaks = seq(400, 700, by = 50), limits = c(400, 700)) +
    labs(title = "Early vs Late HR Recovery (Challenge 1)",
         y = "Late HR Recovery (beats/min)", 
         x = "Early HR Recovery (beats/min)") +
    theme(strip.text = element_text(size = 12))
  ggsave("HR_Recovery_Comparison_T1.svg", plot = HR_Recovery_Comp_T1, device = 'svg', width = 12, height = 10, dpi = 300)
  
  # Early vs Late HR Comparison with Indicator (Challenge 1)
  HR_Recovery_CompID_T1 <- ggplot(chal1, aes(x = `early recovery_HR`, y = `late recovery_HR`, 
                                             color = factor(Indicator))) +
    facet_wrap(vars(factor(SexGeno1, levels = plot_sex_geno_levels))) +
    geom_point(size = 2.5, alpha = 1, stroke = 1) +  
    geom_abline(slope = 1, intercept = 0, linetype = "solid", color = "black") +
    scale_color_manual(values = indicator_colors) +
    pub_theme() +
    coord_fixed(ratio = 1) +
    scale_x_continuous(breaks = seq(400, 700, by = 50), limits = c(400, 700)) +
    scale_y_continuous(breaks = seq(400, 700, by = 50), limits = c(400, 700)) +
    labs(title = "Early vs Late HR Recovery (Challenge 1)",
         y = "Late HR Recovery (beats/min)", 
         x = "Early HR Recovery (beats/min)",
         color = "Susceptibility") +
    theme(strip.text = element_text(size = 12))
  ggsave("HR_Recovery_ComparisonID_T1.svg", plot = HR_Recovery_CompID_T1, device = 'svg', width = 12, height = 10, dpi = 300)
  
  message("Early VS Late HR Recovery Challenge 1- Completed")
  
  Induc_all_results <- run_tukey_and_plot(
    data = chal,
    response = "Latency_Exposure_to_Apnea_BoB(B)",
    y_label = "Induction Length (s)",
    filename_prefix = "Induc_all",
    plot_title = "Latency From Exposure to Apnea (All Challenges)",
    full_palette = full_palette,
    pub_theme = pub_theme,
    use_lmer = TRUE
  )
  
  subsetEtAU <- subset(chal, challenge_number_prior_to_death == 0)
  
  Induc_Ult_results <- run_tukey_and_plot(
    data = subsetEtAU,
    response = "Latency_Exposure_to_Apnea_BoB(B)",
    y_label = "Induction Length (s)",
    filename_prefix = "Induc_Ult",
    plot_title = "Latency From Exposure to Apnea (Ultimate Challenge)",
    full_palette = full_palette,
    pub_theme = pub_theme,
    use_lmer = FALSE
  )
  
  subsetEtAPU <- subset(chal, challenge_number_prior_to_death == 1)
  
  Induc_Pen_results <- run_tukey_and_plot(
    data = subsetEtAPU,
    response = "Latency_Exposure_to_Apnea_BoB(B)",
    y_label = "Induction Length (s)",
    filename_prefix = "Induc_Pen",
    plot_title = "Latency From Exposure to Apnea (Penultimate Challenge)",
    full_palette = full_palette,
    pub_theme = pub_theme,
    use_lmer = FALSE
  )
  
  subsetEtAPU2 <- subset(chal, challenge_number_prior_to_death == 2)
  
  Induc_Pen2_results <- run_tukey_and_plot(
    data = subsetEtAPU2,
    response = "Latency_Exposure_to_Apnea_BoB(B)",
    y_label = "Induction Length (s)",
    filename_prefix = "Induc_Pen2",
    plot_title = "Latency From Exposure to Apnea (2nd to Last Challenge)",
    full_palette = full_palette,
    pub_theme = pub_theme,
    use_lmer = FALSE
  )
  
  subsetEtAPU3 <- subset(chal, challenge_number_prior_to_death == 3)
  
  Induc_Pen3_results <- run_tukey_and_plot(
    data = subsetEtAPU3,
    response = "Latency_Exposure_to_Apnea_BoB(B)",
    y_label = "Induction Length (s)",
    filename_prefix = "Induc_Pen3",
    plot_title = "Latency From Exposure to Apnea (3rd to Last Challenge)",
    full_palette = full_palette,
    pub_theme = pub_theme,
    use_lmer = FALSE
  )
  
  subsetEtAPU4 <- subset(chal, challenge_number_prior_to_death == 4)
  
  Induc_Pen4_results <- run_tukey_and_plot(
    data = subsetEtAPU4,
    response = "Latency_Exposure_to_Apnea_BoB(B)",
    y_label = "Induction Length (s)",
    filename_prefix = "Induc_Pen4",
    plot_title = "Latency From Exposure to Apnea (4th to Last Challenge)",
    full_palette = full_palette,
    pub_theme = pub_theme,
    use_lmer = FALSE
  )
  
  subsetEtAPU5 <- subset(chal, challenge_number_prior_to_death == 5)
  
  Induc_Pen5_results <- run_tukey_and_plot(
    data = subsetEtAPU5,
    response = "Latency_Exposure_to_Apnea_BoB(B)",
    y_label = "Induction Length (s)",
    filename_prefix = "Induc_Pen5",
    plot_title = "Latency From Exposure to Apnea (5th to Last Challenge)",
    full_palette = full_palette,
    pub_theme = pub_theme,
    use_lmer = FALSE
  )
  
  Induc_results <- run_tukey_and_plot(
    data = chal1,
    response = "Latency_Exposure_to_Apnea_BoB(B)",
    y_label = "Induction Length (s)",
    filename_prefix = "Induc",
    plot_title = "Latency From Exposure to Apnea (Challenge 1)",
    full_palette = full_palette,
    pub_theme = pub_theme,
    use_lmer = FALSE
  )
  
  # Calculate group sizes for Baseline dataset only
  group_sizes <- base %>%
    group_by(SexGeno) %>%
    summarise(Count = n(), .groups = 'drop') %>%
    arrange(SexGeno)
  
  ###--------EXCEL SHEET RESULTS----
  
  # Create the workbook  
  wb <- createWorkbook()
  
  # Formatting
  header_style <- createStyle(textDecoration = "bold", fontSize = 20)
  pval_style <- createStyle(
    fontColour = "red",
    textDecoration = "bold"
  )
  bold_contrast_style <- createStyle(textDecoration = "bold")
  
  # Create list with named sheets for Excel
  excel_data <- list(
    "Outliers" = all_outliers,
    "Mendelian_Overall" = mendel_overall,
    "Mendelian_by_Sex" = mendel_by_sex,
    "Group_Size" = group_sizes,
    "VF" = VF_results$tukey_clean,
    "HR" = HR_results$tukey_clean,
    "VE" = VE_results$tukey_clean,
    "VT" = VT_results$tukey_clean,
    "Survival" = surv_results$tukey_clean,
    "VFR" = VFR_results$tukey_clean,
    "VFR_All" = VFR_all_results$tukey_clean,
    "HRR" = HRR_results$tukey_clean,
    "HRR_All" = HRR_all_results$tukey_clean,
    "Early_VFR" = eVFR_results$tukey_clean,
    "Early_VFR_All" = eVFR_all_results$tukey_clean,
    "Early_HRR" = eHRR_results$tukey_clean,
    "Early_HRR_All" = eHRR_all_results$tukey_clean,
    "Late_VFR" = lVFR_results$tukey_clean,
    "Late_VFR_All" = lVFR_all_results$tukey_clean,
    "Late_HRR" = lHRR_results$tukey_clean,
    "Late_HRR_All" = lHRR_all_results$tukey_clean,
    "Gasp" = Gasp_results$tukey_clean,
    "Gasp_All" = Gasp_all_results$tukey_clean,
    "Gasp_Freq" = Gfreq_results$tukey_clean,
    "Gasp_Freq_All" = Gfreq_all_results$tukey_clean,
    "Decouple" = filtered_pairwise_Decouple_tukey_clean,
    "Decouple_All" = filtered_pairwise_Decouple_tukey_all_clean,
    "Induction_Length" = Induc_results$tukey_clean, 
    "Induction_Length_ALL" = Induc_all_results$tukey_clean, 
    "Induction_Length_Ultimate" = Induc_Ult_results$tukey_clean, 
    "Induction_Length_Penultimate" = Induc_Pen_results$tukey_clean,
    "Induction_Length_2tL" = Induc_Pen2_results$tukey_clean,
    "Induction_Length_3tL" = Induc_Pen3_results$tukey_clean,
    "Induction_Length_4tL" = Induc_Pen4_results$tukey_clean,
    "Induction_Length_5tL" = Induc_Pen5_results$tukey_clean
  )
  
  for (sheet_name in names(excel_data)) {
    df <- excel_data[[sheet_name]]
    
    # Remove redundant columns if present
    df <- df[, !names(df) %in% c("sex1", "treat1", "sex2", "treat2")]
    
    # Add significance stars column if p.value exists
    if ("p.value" %in% names(df)) {
      df$p.value <- as.numeric(as.character(df$p.value))
      df$Significance <- sapply(df$p.value, sig_stars)
    }
    
    # Create worksheet
    addWorksheet(wb, sheet_name)
    
    # Write updated data frame
    writeData(wb, sheet = sheet_name, x = df, headerStyle = header_style)
    
    # Highlights significant p-values, if applicable
    if ("p.value" %in% names(df)) {
      pval_col <- which(names(df) == "p.value")
      sig_rows <- which(!is.na(df$p.value) & df$p.value < 0.05)
      if (length(sig_rows) > 0) {
        addStyle(wb, sheet = sheet_name, style = pval_style,
                 rows = sig_rows + 1, cols = pval_col, gridExpand = TRUE)
      }
    }
    
    # Bold 'contrast' column if it exists
    if ("contrast" %in% names(df)) {
      contrast_col <- which(names(df) == "contrast")
      addStyle(wb, sheet = sheet_name, style = bold_contrast_style,
               rows = 2:(nrow(df) + 1), cols = contrast_col, gridExpand = TRUE)
    }
    
    # Column width and freeze headers
    setColWidths(wb, sheet = sheet_name, cols = 1:ncol(df), widths = "auto")
    freezePane(wb, sheet = sheet_name, firstRow = TRUE)
  }
  
  # Save workbook
  saveWorkbook(wb, "Final_Results.xlsx", overwrite = TRUE)
  
  message("Spreadsheet Analysis- Completed")
  
  return(excel_data)
}

results <- analyze_data(
  wt_pattern = "UBAL::NEG/UBAL::NEG;", 
  het_pattern = "UBAL/Hemizygous;",
  ko_pattern = "UBAL/UBAL;"
)
