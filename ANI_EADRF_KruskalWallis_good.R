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

#import retention times mzML file for raw peaks
peaks_file_path_80RF <-file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/EAD/ANI_MRMcheckEAD_5microM.mzML")
peaks_file_path_200RF <-file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI16/ANI16_MRMkEAD_200RF-ANI16_MRMcheckEAD_5microM_200RF.mzML")
peaks_file_path_300RF <-file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI16/ANI16_MRMkEAD_300RF-ANI_MRMcheckEAD_5microM.mzML")

#import MZ files and put them into table
centroid_msfile_handle_80RF <- mzR::openMSfile(peaks_file_path_80RF)
centroid_msfile_handle_200RF <- mzR::openMSfile(peaks_file_path_200RF)
centroid_msfile_handle_300RF <- mzR::openMSfile(peaks_file_path_300RF)

centroid_header_table_80RF <- mzR::header(centroid_msfile_handle_80RF)
centroid_header_table_200RF <- mzR::header(centroid_msfile_handle_200RF)
centroid_header_table_300RF <- mzR::header(centroid_msfile_handle_300RF)

## 1. Define Inputs ----
file_paths <- c(
  `80RF` = "C:/Users/alecn/Desktop/msc project_lipodomics/MS data/EAD/ANI_MRMcheckEAD_5microM.mzML",
  `200RF` = "C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI16/ANI16_MRMkEAD_200RF-ANI16_MRMcheckEAD_5microM_200RF.mzML",
  `300RF` = "C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI16/ANI16_MRMkEAD_300RF-ANI_MRMcheckEAD_5microM.mzML"
  
)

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
process_lipid_scans_to_df <- function(file_path, radio_freq, lipid_classes, rt_window = 5) {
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
        radio_freq = radio_freq,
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
all_scan_data <- imap_dfr(file_paths, ~process_lipid_scans_to_df(.x, as.numeric(gsub("RF", "", .y)), lipid_classes))

## 4. Add Metadata and Cleanup ----
final_data <- all_scan_data %>%
  mutate(
    radio_freq = factor(radio_freq, 
                            levels = c(80, 200, 300),
                            ordered = TRUE),
    lipid_class = factor(lipid_class)
  ) %>%
  arrange(lipid_class, mz, radio_freq, peak_rt)

analyze_lipid_class <- function(lipid_class = NULL, scan_data = final_data) {
  # Interactive selection if needed
  if (is.null(lipid_class)) {
    lipid_class <- select.list(
      choices = unique(scan_data$lipid_class),
      title = "Select lipid class to analyze"
    )
  }
  
  # Filter data for the selected lipid class --> 10 ms removed
  lipid_data <- scan_data %>%
    filter(lipid_class == !!lipid_class) %>%
    mutate(
      radio_freq_f = factor(paste0(radio_freq, "RF"), 
                                levels = c("80RF", "200RF", "300RF"),
                                ordered = TRUE),
      mz_f = factor(round(mz, 3))
    )
  
  # Statistical test accounting for multiple m/z values
  kruskal_test <- lipid_data %>%
    group_by(mz_f) %>%
    kruskal_test(auc ~ radio_freq_f) %>%
    adjust_pvalue(method = "BH") %>%
    add_significance() %>%
    mutate(
      p_label = paste0("m/z ", round(as.numeric(as.character(mz_f)), 3), 
                       ": p = ", format.pval(p, digits = 2)),
      mz_num = as.numeric(as.character(mz_f)),
      y_pos = max(lipid_data$auc, na.rm = TRUE) * 1.05
    )
  
  # Calculate summary statistics for visualization
  summary_data <- lipid_data %>%
    group_by(radio_freq_f, mz_f) %>%
    summarise(
      mean_auc = mean(auc, na.rm = TRUE),
      median_auc = median(auc, na.rm = TRUE),
      .groups = "drop"
    )
  
  p_value_y_pos <- max(lipid_data$auc) * seq(2.1, 2.3, length.out = nrow(kruskal_test))
  
  # Create combined plot
  p <- ggplot(lipid_data, aes(x = radio_freq_f)) +
    # Bar chart for medians (background)
    geom_bar(
      data = summary_data,
      aes(y = median_auc, fill = mz_f),
      stat = "identity",
      position = position_dodge(width = 0.9),
      alpha = 0.5,
      width = 0.8
    ) +
    # Boxplots (foreground)
    geom_boxplot(
      aes(y = auc, fill = mz_f),
      width = 0.6,
      position = position_dodge(width = 0.9),
      outlier.shape = NA,
      alpha = 0.7
    ) +
    # Individual points
    geom_point(
      aes(y = auc, color = mz_f),
      position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.9),
      alpha = 0.4,
      size = 1.5
    ) +
    # Add p-values
    geom_text(
      data = kruskal_test,
      aes(x = as.numeric(mz_f), y = y_pos, label = p_label),
      hjust = 0.5,
      size = 3,
      inherit.aes = FALSE
    ) +
    labs(
      title = paste(lipid_class, "auc by Radio Frequency"),
      subtitle = "Bars show median values, boxes show IQR",
      x = "Reaction Time",
      y = "auc (a.u.)",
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

# Example usage
HexCer_results <- analyze_lipid_class("CL")
print(HexCer_results$plot)
print(HexCer_results$test_results)
