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

#import retention times mzML file for raw peaks
peaks_file_path_10ms <- file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI19/ANI19_10ms.mzML")
peaks_file_path_30ms <- file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI19/ANI19_30ms.mzML")
peaks_file_path_50ms <- file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI19/ANI19_50ms.mzML")
peaks_file_path_100ms <- file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI19/ANI19_100ms.mzML")
peaks_file_path_150ms <- file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI19/ANI19_150ms.mzML")
peaks_file_path_200ms <- file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI19/ANI19_200ms.mzML")

peaks_file_path_80RF <-file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/EAD/ANI_MRMcheckEAD_5microM.mzML")
peaks_file_path_200RF <-file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI16/ANI16_MRMkEAD_200RF-ANI16_MRMcheckEAD_5microM_200RF.mzML")
peaks_file_path_300RF <-file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI16/ANI16_MRMkEAD_300RF-ANI_MRMcheckEAD_5microM.mzML")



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



centroid_msfile_handle_80RF <- mzR::openMSfile(peaks_file_path_80RF)
centroid_msfile_handle_200RF <- mzR::openMSfile(peaks_file_path_200RF)
centroid_msfile_handle_300RF <- mzR::openMSfile(peaks_file_path_300RF)

centroid_header_table_80RF <- mzR::header(centroid_msfile_handle_80RF)
centroid_header_table_200RF <- mzR::header(centroid_msfile_handle_200RF)
centroid_header_table_300RF <- mzR::header(centroid_msfile_handle_300RF)


# First, organize your files and handles properly
file_handles <- list(
  `10ms` = centroid_msfile_handle_10ms,
  `30ms` = centroid_msfile_handle_30ms,
  `50ms` = centroid_msfile_handle_50ms,
  `100ms` = centroid_msfile_handle_100ms,
  `150ms` = centroid_msfile_handle_150ms,
  `200ms` = centroid_msfile_handle_200ms,
  `80RF` = centroid_msfile_handle_80RF,
  `200RF` = centroid_msfile_handle_200RF,
  `300RF` = centroid_msfile_handle_300RF
)

header_tables <- list(
  centroid_header_table_10ms,
  centroid_header_table_30ms,
  centroid_header_table_50ms,
  centroid_header_table_100ms,
  centroid_header_table_150ms,
  centroid_header_table_200ms,
  centroid_header_table_80RF,
  centroid_header_table_200RF,
  centroid_header_table_300RF
)

# First, let's properly name the lipid classes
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

# Modified processing function
process_lipid_class <- function(handle, header, lipid_values, rt_window = 5) {
  results <- list()
  for (mz in lipid_values) {
    message("Processing m/z ", mz)
    
    # Find target scans
    target_scans <- header %>%
      filter(abs(precursorMZ - mz) < 0.01) %>%
      arrange(desc(totIonCurrent)) %>%
      slice(1)
    
    if (nrow(target_scans) == 0) {
      results[[as.character(mz)]] <- NA
      next
    }
    
    # Define RT window
    rt_range <- c(target_scans$retentionTime - rt_window,
                  target_scans$retentionTime + rt_window)
    
    # Get scans in window
    scans_in_window <- header %>%
      filter(retentionTime >= rt_range[1],
             retentionTime <= rt_range[2],
             abs(precursorMZ - mz) < 0.01) %>%  # Fixed to use mz instead of precursor_mz
      pull(acquisitionNum)
    
    # Extract spectra
    intensities <- sapply(scans_in_window, function(scan) {
      peaks <- mzR::peaks(handle, scan)
      if (nrow(peaks) == 0) 0 else sum(peaks[peaks[, 1] >200, 2])
    })
    
    # Store results
    results[[as.character(mz)]] <- if (length(intensities) > 0) mean(intensities) else NA
  }
  return(results)
}

# Process all files
combined_results <- list()
for (lipid in names(lipid_classes)) {  # Fixed to use lipid instead of PC
  cat("\nProcessing lipid class:", lipid, "\n")
  
  # Get m/z values for this lipid class
  mz_values <- lipid_classes[[lipid]]
  
  lipid_results <- lapply(seq_along(file_handles), function(i) {
    process_lipid_class(file_handles[[i]], header_tables[[i]], mz_values)
  })
  names(lipid_results) <- names(file_handles)
  combined_results[[lipid]] <- lipid_results
}


# Extract PC data from combined_results
pc_data <- combined_results[["PC"]]

# Convert to a structured data frame
df_pc <- map_df(names(pc_data), function(file_name) {
  # Get m/z values and intensities
  mz_values <- names(pc_data[[file_name]])
  intensities <- unlist(pc_data[[file_name]])
  
  # Extract accumulation time (e.g., "10ms", "30ms", etc.)
  acc_time <- str_extract(file_name, "\\d+ms|\\d+RF")  
  
  data.frame(
    mz = mz_values,
    intensity = intensities,
    acc_time = acc_time,
    stringsAsFactors = FALSE
  )
}) %>% 
  drop_na(intensity)  # Remove NA values

# Check the data
head(df_pc)

kruskal_test <- df_pc %>%
  kruskal_test(intensity ~ acc_time)

kruskal_test

# Extract PC data and convert to dataframe (same as before)
df_pc2 <- map_df(names(combined_results[["PC"]]), function(file_name) {
  data.frame(
    mz = names(combined_results[["PC"]][[file_name]]),
    intensity = unlist(combined_results[["PC"]][[file_name]]),
    acc_time = str_extract(file_name, "\\d+ms|\\d+RF"),
    stringsAsFactors = FALSE
  )
}) %>% 
  drop_na(intensity)

# Order accumulation times logically (e.g., 10ms, 30ms, 50ms...)
df_pc2$acc_time <- factor(df_pc2$acc_time, levels = c("10ms", "30ms", "50ms", "100ms", "150ms", "200ms"))

p <- ggboxplot(
  df_pc2, 
  x = "acc_time", 
  y = "intensity", 
  fill = "acc_time",
  palette = "jco",       # Journal of Clinical Oncology color scheme
  width = 0.6,           # Adjust box width
  outlier.shape = NA      # Hide outliers (optional)
) +
  geom_jitter(width = 0.1, alpha = 0.5, size = 2) +  # Add data points
  labs(
    title = "PC Intensity Across Accumulation Times",
    subtitle = "Kruskal-Wallis test:0.0715",
    x = "Accumulation Time",
    y = "Intensity (a.u.)"
  ) +
  theme_minimal() +
  theme(
    legend.position = "none",  # Remove legend
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5)
  )

print(p)
