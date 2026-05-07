# ----------------------------
# 0. Load/install packages
# ----------------------------
packages <- c("readxl", "dplyr", "openxlsx", "purrr")

for (p in packages) {
  if (!require(p, character.only = TRUE)) {
    install.packages(p, dependencies = TRUE)
    library(p, character.only = TRUE)
  }
}

# ----------------------------
# 1. File paths
# ----------------------------
file1 <- "/Volumes/bcm-neuroscience-ray/Projects/PM316_ST_Trapp_Mutant_Screening_Rig_Runs/PM316_ST_Trapp_Mutant_Screening_Rig_Runs_ANALYSIS/SHAM/SHAM_V6 - simplified_timestamp_harmonization/Aggregate.xlsx"

file2 <- "/Volumes/bcm-neuroscience-ray/Projects/PM316_ST_Trapp_Mutant_Screening_Rig_Runs/PM316_ST_Trapp_Mutant_Screening_Rig_Runs_ANALYSIS/SHAM/SHAM_V5/Aggregate.xlsx"

file3 <- "/Volumes/bcm-neuroscience-ray/Projects/PM316_ST_Trapp_Mutant_Screening_Rig_Runs/PM316_ST_Trapp_Mutant_Screening_Rig_Runs_ANALYSIS/SHAM/SHAM_V9 - fix_broken_timestamps/Aggregate.xlsx"

# ----------------------------
# 2. Read FIRST sheet
# ----------------------------
df1 <- read_excel(file1, sheet = 1)
df2 <- read_excel(file2, sheet = 1)
df3 <- read_excel(file3, sheet = 1)

# ----------------------------
# 3. Clean column names
# ----------------------------
colnames(df1) <- make.names(colnames(df1))
colnames(df2) <- make.names(colnames(df2))
colnames(df3) <- make.names(colnames(df3))

key_col <- "RUID"

if (!(key_col %in% colnames(df1)) |
    !(key_col %in% colnames(df2)) |
    !(key_col %in% colnames(df3))) {
  stop("RUID column not found in all three files.")
}

# ----------------------------
# 4. Check duplicate RUIDs
# ----------------------------
check_dups <- function(df, file_label) {
  dups <- df %>%
    count(.data[[key_col]]) %>%
    filter(n > 1)
  
  if (nrow(dups) > 0) {
    print(dups)
    stop(paste("Duplicate RUIDs found in", file_label))
  }
}

check_dups(df1, "File1")
check_dups(df2, "File2")
check_dups(df3, "File3")

# ----------------------------
# 5. Identify common columns across all files
# ----------------------------
common_cols <- Reduce(intersect, list(colnames(df1), colnames(df2), colnames(df3)))
common_cols <- setdiff(common_cols, key_col)

# ----------------------------
# 6. Missing RUIDs
# ----------------------------
all_ruids <- Reduce(union, list(df1[[key_col]], df2[[key_col]], df3[[key_col]]))

missing_df <- data.frame(
  RUID = all_ruids,
  Missing_in_File1 = !(all_ruids %in% df1[[key_col]]),
  Missing_in_File2 = !(all_ruids %in% df2[[key_col]]),
  Missing_in_File3 = !(all_ruids %in% df3[[key_col]])
)

# ----------------------------
# 7. Tag columns and full join
# ----------------------------
df1.tagged <- df1 %>%
  rename_with(~ paste0(.x, ".f1"), -all_of(key_col))

df2.tagged <- df2 %>%
  rename_with(~ paste0(.x, ".f2"), -all_of(key_col))

df3.tagged <- df3 %>%
  rename_with(~ paste0(.x, ".f3"), -all_of(key_col))

merged <- df1.tagged %>%
  full_join(df2.tagged, by = key_col) %>%
  full_join(df3.tagged, by = key_col) %>%
  mutate(
    branch_status = case_when(
      .data[[key_col]] %in% df1[[key_col]] &
        .data[[key_col]] %in% df2[[key_col]] &
        .data[[key_col]] %in% df3[[key_col]] ~ "Present in all three",
      
      .data[[key_col]] %in% df1[[key_col]] &
        .data[[key_col]] %in% df2[[key_col]] ~ "Present in File1 and File2 only",
      
      .data[[key_col]] %in% df1[[key_col]] &
        .data[[key_col]] %in% df3[[key_col]] ~ "Present in File1 and File3 only",
      
      .data[[key_col]] %in% df2[[key_col]] &
        .data[[key_col]] %in% df3[[key_col]] ~ "Present in File2 and File3 only",
      
      .data[[key_col]] %in% df1[[key_col]] ~ "Only in File1",
      .data[[key_col]] %in% df2[[key_col]] ~ "Only in File2",
      .data[[key_col]] %in% df3[[key_col]] ~ "Only in File3",
      TRUE ~ "Unknown"
    )
  )

# ----------------------------
# 8. Comparison function using near()
# ----------------------------
compare_pair <- function(merged, common_cols, key_col, suffix_a, suffix_b, label_a, label_b, tol = 1e-6) {
  
  diff_list <- list()
  
  for (col in common_cols) {
    
    col_a <- paste0(col, suffix_a)
    col_b <- paste0(col, suffix_b)
    
    if (!(col_a %in% colnames(merged)) | !(col_b %in% colnames(merged))) {
      next
    }
    
    v_a <- merged[[col_a]]
    v_b <- merged[[col_b]]
    
    if (is.numeric(v_a) && is.numeric(v_b)) {
      
      different <- case_when(
        is.na(v_a) & is.na(v_b) ~ FALSE,
        is.na(v_a) != is.na(v_b) ~ TRUE,
        TRUE ~ !near(v_a, v_b, tol = tol)
      )
      
      numeric_diff <- abs(v_a - v_b)
      
    } else {
      
      different <- case_when(
        is.na(v_a) & is.na(v_b) ~ FALSE,
        is.na(v_a) != is.na(v_b) ~ TRUE,
        TRUE ~ as.character(v_a) != as.character(v_b)
      )
      
      numeric_diff <- rep(NA_real_, length(v_a))
    }
    
    diffs <- which(different)
    
    if (length(diffs) > 0) {
      diff_list[[col]] <- data.frame(
        RUID = merged[[key_col]][diffs],
        Column = col,
        Comparison = paste0(label_a, "_vs_", label_b),
        FileA = label_a,
        FileB = label_b,
        FileA_Value = as.character(v_a[diffs]),
        FileB_Value = as.character(v_b[diffs]),
        Numeric_Diff = numeric_diff[diffs],
        stringsAsFactors = FALSE
      )
    }
  }
  
  if (length(diff_list) > 0) {
    bind_rows(diff_list)
  } else {
    data.frame()
  }
}

# ----------------------------
# 9. Run pairwise comparisons
# ----------------------------
diff_f1_f2 <- compare_pair(merged, common_cols, key_col, ".f1", ".f2", "File1", "File2")
diff_f1_f3 <- compare_pair(merged, common_cols, key_col, ".f1", ".f3", "File1", "File3")
diff_f2_f3 <- compare_pair(merged, common_cols, key_col, ".f2", ".f3", "File2", "File3")

# ----------------------------
# 9b. Three-way comparison table
# Shows File1, File2, and File3 values for any column/RUID
# where at least one pair differs
# ----------------------------
compare_three_way <- function(merged, common_cols, key_col, tol = 1e-6) {
  
  diff_list <- list()
  
  for (col in common_cols) {
    
    col1 <- paste0(col, ".f1")
    col2 <- paste0(col, ".f2")
    col3 <- paste0(col, ".f3")
    
    if (!(col1 %in% colnames(merged)) |
        !(col2 %in% colnames(merged)) |
        !(col3 %in% colnames(merged))) {
      next
    }
    
    v1 <- merged[[col1]]
    v2 <- merged[[col2]]
    v3 <- merged[[col3]]
    
    if (is.numeric(v1) && is.numeric(v2) && is.numeric(v3)) {
      
      diff_12 <- case_when(
        is.na(v1) & is.na(v2) ~ FALSE,
        is.na(v1) != is.na(v2) ~ TRUE,
        TRUE ~ !near(v1, v2, tol = tol)
      )
      
      diff_13 <- case_when(
        is.na(v1) & is.na(v3) ~ FALSE,
        is.na(v1) != is.na(v3) ~ TRUE,
        TRUE ~ !near(v1, v3, tol = tol)
      )
      
      diff_23 <- case_when(
        is.na(v2) & is.na(v3) ~ FALSE,
        is.na(v2) != is.na(v3) ~ TRUE,
        TRUE ~ !near(v2, v3, tol = tol)
      )
      
      numeric_diff_12 <- abs(v1 - v2)
      numeric_diff_13 <- abs(v1 - v3)
      numeric_diff_23 <- abs(v2 - v3)
      
    } else {
      
      v1_chr <- as.character(v1)
      v2_chr <- as.character(v2)
      v3_chr <- as.character(v3)
      
      diff_12 <- case_when(
        is.na(v1_chr) & is.na(v2_chr) ~ FALSE,
        is.na(v1_chr) != is.na(v2_chr) ~ TRUE,
        TRUE ~ v1_chr != v2_chr
      )
      
      diff_13 <- case_when(
        is.na(v1_chr) & is.na(v3_chr) ~ FALSE,
        is.na(v1_chr) != is.na(v3_chr) ~ TRUE,
        TRUE ~ v1_chr != v3_chr
      )
      
      diff_23 <- case_when(
        is.na(v2_chr) & is.na(v3_chr) ~ FALSE,
        is.na(v2_chr) != is.na(v3_chr) ~ TRUE,
        TRUE ~ v2_chr != v3_chr
      )
      
      numeric_diff_12 <- rep(NA_real_, length(v1))
      numeric_diff_13 <- rep(NA_real_, length(v1))
      numeric_diff_23 <- rep(NA_real_, length(v1))
    }
    
    any_diff <- diff_12 | diff_13 | diff_23
    diffs <- which(any_diff)
    
    if (length(diffs) > 0) {
      diff_list[[col]] <- data.frame(
        RUID = merged[[key_col]][diffs],
        Column = col,
        File1_Value = as.character(v1[diffs]),
        File2_Value = as.character(v2[diffs]),
        File3_Value = as.character(v3[diffs]),
        F1_vs_F2_Diff = numeric_diff_12[diffs],
        F1_vs_F3_Diff = numeric_diff_13[diffs],
        F2_vs_F3_Diff = numeric_diff_23[diffs],
        F1_vs_F2_Different = diff_12[diffs],
        F1_vs_F3_Different = diff_13[diffs],
        F2_vs_F3_Different = diff_23[diffs],
        stringsAsFactors = FALSE
      )
    }
  }
  
  if (length(diff_list) > 0) {
    bind_rows(diff_list)
  } else {
    data.frame()
  }
}

diff_all <- compare_three_way(merged, common_cols, key_col, tol = 1e-6)




# ----------------------------
# 10. Create Excel output
# ----------------------------
wb <- createWorkbook()

addWorksheet(wb, "Matched_Data")
writeData(wb, "Matched_Data", merged)

addWorksheet(wb, "F1_vs_F2")
writeData(wb, "F1_vs_F2", diff_f1_f2)

addWorksheet(wb, "F1_vs_F3")
writeData(wb, "F1_vs_F3", diff_f1_f3)

addWorksheet(wb, "F2_vs_F3")
writeData(wb, "F2_vs_F3", diff_f2_f3)

addWorksheet(wb, "All_Differences")
writeData(wb, "All_Differences", diff_all)

addWorksheet(wb, "Missing_RUIDs")
writeData(wb, "Missing_RUIDs", missing_df)

# ----------------------------
# 11. Highlight differences in Matched_Data
# ----------------------------
highlight_style <- createStyle(fgFill = "#FFC7CE")

highlight_pair <- function(diff_df, suffix_a, suffix_b) {
  
  if (nrow(diff_df) == 0) return(NULL)
  
  for (i in seq_len(nrow(diff_df))) {
    
    ruid_val <- diff_df$RUID[i]
    col_name <- diff_df$Column[i]
    
    row_index <- which(merged[[key_col]] == ruid_val)
    
    col_a <- match(paste0(col_name, suffix_a), colnames(merged))
    col_b <- match(paste0(col_name, suffix_b), colnames(merged))
    
    if (length(row_index) > 0 && !is.na(col_a)) {
      addStyle(
        wb, "Matched_Data", highlight_style,
        rows = row_index + 1,
        cols = col_a,
        gridExpand = FALSE
      )
    }
    
    if (length(row_index) > 0 && !is.na(col_b)) {
      addStyle(
        wb, "Matched_Data", highlight_style,
        rows = row_index + 1,
        cols = col_b,
        gridExpand = FALSE
      )
    }
  }
}

highlight_pair(diff_f1_f2, ".f1", ".f2")
highlight_pair(diff_f1_f3, ".f1", ".f3")
highlight_pair(diff_f2_f3, ".f2", ".f3")

# ----------------------------
# 12. Save
# ----------------------------
output_file <- "RUID_comparison_3_files.xlsx"
saveWorkbook(wb, output_file, overwrite = TRUE)

# ----------------------------
# 13. Summary
# ----------------------------
cat("Comparison complete.\n")
cat("Total unique RUIDs:", nrow(merged), "\n")
cat("Common columns compared:", length(common_cols), "\n")
cat("F1 vs F2 differences:", nrow(diff_f1_f2), "\n")
cat("F1 vs F3 differences:", nrow(diff_f1_f3), "\n")
cat("F2 vs F3 differences:", nrow(diff_f2_f3), "\n")
cat("All pairwise differences:", nrow(diff_all), "\n")
cat("Output:", output_file, "\n")