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
library(MESS)

#import retention times mzML file for raw peaks
peaks_file_path_10ms <- file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI19/ANI19_10ms.mzML")
peaks_file_path_30ms <- file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI19/ANI19_30ms.mzML")
peaks_file_path_50ms <- file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI19/ANI19_50ms.mzML")
peaks_file_path_100ms <- file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI19/ANI19_100ms.mzML")
peaks_file_path_150ms <- file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI19/ANI19_150ms.mzML")
peaks_file_path_200ms <- file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI19/ANI19_200ms.mzML")


#import MZ files and put them into table
centroid_msfile_handle_10ms <- mzR::openMSfile(peaks_file_path_10ms)
centroid_msfile_handle_30ms <- mzR::openMSfile(peaks_file_path_30ms)
centroid_msfile_handle_50ms <- mzR::openMSfile(peaks_file_path_50ms)
centroid_msfile_handle_100ms <- mzR::openMSfile(peaks_file_path_100ms)
centroid_msfile_handle_150ms <- mzR::openMSfile(peaks_file_path_150ms)
centroid_msfile_handle_200ms <- mzR::openMSfile(peaks_file_path_200ms)

centroid_header_table_10ms <- mzR::header(centroid_msfile_handle_10ms)
centroid_header_table_30ms <- mzR::header(centroid_msfile_handle_30ms)
centroid_header_table_50ms <- mzR::header(centroid_msfile_handle_50ms)
centroid_header_table_100ms <- mzR::header(centroid_msfile_handle_100ms)
centroid_header_table_150ms <- mzR::header(centroid_msfile_handle_150ms)
centroid_header_table_200ms <- mzR::header(centroid_msfile_handle_200ms)

## 1. Define Inputs ----
file_paths <- c(
  `10ms` = "C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI19/ANI19_10ms.mzML",
  `30ms` = "C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI19/ANI19_30ms.mzML",
  `50ms` = "C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI19/ANI19_50ms.mzML",
  `100ms` = "C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI19/ANI19_100ms.mzML",
  `150ms` = "C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI19/ANI19_150ms.mzML",
  `200ms` = "C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI19/ANI19_200ms.mzML"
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
process_lipid_scans_to_df <- function(file_path, dwell_time, lipid_classes, rt_window = 5) {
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
        dwell_time = dwell_time,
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

## 4. Add Metadata and Cleanup ----
final_data <- all_scan_data %>%
  mutate(
    dwell_time = factor(dwell_time, 
                        levels = c(10, 30, 50, 100, 150, 200),
                        ordered = TRUE),
    lipid_class = factor(lipid_class),
  ) %>%
  filter(!is.na(auc)) %>%  # Remove missing values
  arrange(lipid_class, mz, dwell_time, peak_rt)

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
      dwell_time_f = factor(paste0(dwell_time, "ms"), 
                            levels = c("30ms", "50ms", "100ms", "150ms", "200ms"),
                            ordered = TRUE),
      mz_f = factor(round(mz, 3))
    )
  
  # Statistical test accounting for multiple m/z values
  kruskal_test <- lipid_data %>%
    group_by(mz_f) %>%
    kruskal_test(auc ~ dwell_time_f) %>%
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
    group_by(dwell_time_f, mz_f) %>%
    summarise(
      mean_auc = mean(auc, na.rm = TRUE),
      median_auc = median(auc, na.rm = TRUE),
      .groups = "drop"
    )
  
  # Create combined plot
  p <- ggplot(lipid_data, aes(x = dwell_time_f)) +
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
    labs(
      title = paste(lipid_class, "auc by Accumulation Time"),
      subtitle = "Bars show median values, boxes show IQR",
      x = "Accumulation Time",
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
print(all_scan_data$lipid_class)
HexCer_results <- analyze_lipid_class("PC")
print(HexCer_results$plot)
print(HexCer_results$test_results)
