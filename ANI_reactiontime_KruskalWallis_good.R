# Load required libraries
library(data.table)
library(dplyr)
library(ggplot2)
library(plotly)
library(tidyr)
library(purrr)
library(broom)
library(ggpubr)
library(AICcmodavg)
library(tidyverse)
library(rstatix)
library(mzR)

# Define file paths
file_paths <- c(
  `10ms` = "C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI17/ANI17MRM10KE-ANI16_200RF_MRM_KE10.mzML",
  `20ms` = "C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI18/ANI18MRM20ms-ANI18_200RF_MRM_KE10.mzML",
  `40ms` = "C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI18/ANI17MRM40ms-ANI18_200RF_MRM_KE15.mzML",
  `45ms` = "C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI18/ANI18MRM45ms-ANI18_200RF_MRM_ms45.mzML",
  `50ms` = "C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI18/ANI18MRM50ms-ANI18_200RF_MRM_ms50.mzML",
  `55ms` = "C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI18/ANI18MRM55ms-ANI18_200RF__MRM_ms55.mzML",
  `60ms` = "C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI18/ANI17MRM60ms-ANI18_200RF__MRM_KE20.mzML",
  `80ms` = "C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI18/ANI18MRM80ms-ANI18_200RF_MRM_ms8.mzML",
  `100ms` = "C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI18/ANI18MRM100ms-ANI18_200RF__MRM_ms100.mzML"
)

# Define lipid classes and target m/z values
lipid_classes <- list(
  PC = c(762.600, 818.663, 930.788),
  CL = c(1258.90, 1240.85),
  PE = c(720.553, 748.585),
  PG = c(768.575),
  PS = c(702.431, 786.528, 680.880, 764.570),
  GlucSph = c(462.342),
  LacSph = c(624.395),
  Cer = c(538.519),
  HexCer = c(700.572)
)

# AUC using trapezoidal rule
calculate_auc <- function(x, y) {
  if (length(x) != length(y)) stop("x and y must be the same length")
  if (length(x) < 2) return(0)
  sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2)
}

# Function to extract AUC and summary info from a file
process_lipid_scans_to_df <- function(file_path, reaction_time, lipid_classes, rt_window = 5) {
  msfile <- mzR::openMSfile(file_path)
  header <- mzR::header(msfile) %>%
    filter(msLevel == 2) 
  results <- tibble()
  
  for (lipid in names(lipid_classes)) {
    for (mz in lipid_classes[[lipid]]) {
      target_scans <- header %>%
        filter(msLevel == 2, abs(precursorMZ - mz) < 0.01)%>%
        arrange(desc(totIonCurrent)) %>%
        slice(1)
      
      if (nrow(target_scans) == 0) next
      
      rt_range <- c(target_scans$retentionTime - rt_window,
                    target_scans$retentionTime + rt_window)
      
      scans_in_window <- header %>%
        filter(retentionTime >= rt_range[1],
               retentionTime <= rt_range[2]) %>%
        arrange(retentionTime)
      
      eic_data <- map_df(scans_in_window$acquisitionNum, ~{
        peaks <- mzR::peaks(msfile, .x)
        if (nrow(peaks) == 0) return(tibble(rt = NA, intensity = NA))
        valid_idx <- which(peaks[,1] > 200 & peaks[,1] < (mz - 3))
        tibble(
          rt = scans_in_window$retentionTime[scans_in_window$acquisitionNum == .x],
          intensity = if (length(valid_idx) > 0) sum(peaks[valid_idx, 2]) else 0
        )
      }) %>%
        filter(!is.na(intensity))
      
      auc_value <- if (nrow(eic_data) >= 2) calculate_auc(eic_data$rt, eic_data$intensity) else 0
      
      results <- bind_rows(results, tibble(
        reaction_time = reaction_time,
        lipid_class = lipid,
        mz = mz,
        auc = auc_value,
        peak_rt = target_scans$retentionTime,
        max_intensity = if (nrow(eic_data) > 0) max(eic_data$intensity) else NA,
        n_scans = nrow(eic_data),
        sum_intensity = sum(eic_data$intensity)
      ))
    }
  }
  
  mzR::close(msfile)
  return(results)
}

# Process all files into one dataset
all_scan_data <- imap_dfr(file_paths, ~process_lipid_scans_to_df(.x, as.numeric(gsub("ms", "", .y)), lipid_classes))

# Add metadata and format
final_data <- all_scan_data %>%
  mutate(
    reaction_time = factor(reaction_time, 
                           levels = c(10, 20, 40, 45, 50, 55, 60, 80, 100),
                           ordered = TRUE),
    lipid_class = factor(lipid_class)
  ) %>%
  arrange(lipid_class, mz, reaction_time, peak_rt)

# Analysis and plotting for a given lipid class
analyze_lipid_class <- function(lipid_class = NULL, scan_data = final_data) {
  if (is.null(lipid_class)) {
    lipid_class <- select.list(
      choices = unique(scan_data$lipid_class),
      title = "Select lipid class to analyze"
    )
  }
  
  lipid_data <- scan_data %>%
    filter(lipid_class == !!lipid_class) %>%
    mutate(
      reaction_time_f = factor(paste0(reaction_time, "ms"), 
                               levels = c("10ms", "20ms", "40ms", "45ms", "50ms", "55ms", "60ms", "80ms", "100ms"),
                               ordered = TRUE),
      mz_f = factor(round(mz, 3))
    )
  
  kruskal_test <- lipid_data %>%
    group_by(mz_f) %>%
    kruskal_test(auc ~ reaction_time_f) %>%
    adjust_pvalue(method = "BH") %>%
    add_significance() %>%
    mutate(
      p_label = paste0("m/z ", round(as.numeric(as.character(mz_f)), 3), 
                       ": p = ", format.pval(p, digits = 2)),
      mz_num = as.numeric(as.character(mz_f)),
      y_pos = max(lipid_data$auc, na.rm = TRUE) * 1.05
    )
  
  summary_data <- lipid_data %>%
    group_by(reaction_time_f, mz_f) %>%
    summarise(
      mean_auc = mean(auc, na.rm = TRUE),
      median_auc = median(auc, na.rm = TRUE),
      .groups = "drop"
    )
  
  p <- ggplot(lipid_data, aes(x = reaction_time_f)) +
    geom_bar(
      data = summary_data,
      aes(y = median_auc, fill = mz_f),
      stat = "identity",
      position = position_dodge(width = 0.9),
      alpha = 0.5,
      width = 0.8
    ) +
    geom_boxplot(
      aes(y = auc, fill = mz_f),
      width = 0.6,
      position = position_dodge(width = 0.9),
      outlier.shape = NA,
      alpha = 0.7
    ) +
    geom_point(
      aes(y = auc, color = mz_f),
      position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.9),
      alpha = 0.4,
      size = 1.5
    ) +
    labs(
      title = paste("AUC by Reaction Time for", lipid_class),
      subtitle = "Bars = median AUC, Boxes = IQR",
      x = "Reaction Time",
      y = "AUC (a.u.)",
      fill = "m/z",
      color = "m/z"
    ) +
    theme_minimal() +
    theme(
      legend.position = "bottom",
      plot.title = element_text(face = "bold"),
      panel.grid.major.x = element_blank()
    ) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.1)))
  
  return(list(
    plot = p,
    test_results = kruskal_test,
    raw_data = lipid_data,
    summary_data = summary_data
  ))
}

# Example: Analyze HexCer
HexCer_results <- analyze_lipid_class("PC")
print(HexCer_results$plot)
print(HexCer_results$test_results)
