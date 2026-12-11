library(data.table)
library(dplyr)
library(ggplot2)
library(plotly)
library(tidyr)
library(purrr)


#import retention times mzML file for raw peaks
peaks_file_path_10ms <- file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI17/ANI17MRM10KE-ANI16_200RF_MRM_KE10.mzML")
peaks_file_path_20ms <- file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI18/ANI18MRM20ms-ANI18_200RF_MRM_KE10.mzML")
peaks_file_path_40ms <- file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI18/ANI17MRM40ms-ANI18_200RF_MRM_KE15.mzML")
peaks_file_path_45ms <- file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI18/ANI18MRM45ms-ANI18_200RF_MRM_ms45.mzML")
peaks_file_path_50ms <- file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI18/ANI18MRM50ms-ANI18_200RF_MRM_ms50.mzML")
peaks_file_path_55ms <- file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI18/ANI18MRM55ms-ANI18_200RF__MRM_ms55.mzML")
peaks_file_path_60ms <- file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI18/ANI17MRM60ms-ANI18_200RF__MRM_KE20.mzML")
peaks_file_path_80ms <- file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI18/ANI18MRM80ms-ANI18_200RF_MRM_ms8.mzML")
peaks_file_path_100ms <- file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI18/ANI18MRM100ms-ANI18_200RF__MRM_ms100.mzML")

peaks_file_path_KE10 <-file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI17/ANI17MRM10KE-ANI16_200RF_MRM_KE10.mzML")
peaks_file_path_KE15 <-file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI17/ANI17MRM15KE-ANI16_200RF_MRM_KE15.mzML")
peaks_file_path_KE20 <-file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI17/ANI17MRM20KE-ANI16_200RF__MRM_KE20.mzML")
peaks_file_path_KE25 <-file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI17/ANI17MRM25KE-ANI16_200RF_MRM_KE25.mzML")


#import MZ files and put them into table
centroid_msfile_handle_10ms <- mzR::openMSfile(peaks_file_path_10ms)
centroid_msfile_handle_20ms <- mzR::openMSfile(peaks_file_path_20ms)
centroid_msfile_handle_40ms <- mzR::openMSfile(peaks_file_path_40ms)
centroid_msfile_handle_45ms <- mzR::openMSfile(peaks_file_path_45ms)
centroid_msfile_handle_50ms <- mzR::openMSfile(peaks_file_path_50ms)
centroid_msfile_handle_55ms <- mzR::openMSfile(peaks_file_path_55ms)
centroid_msfile_handle_60ms <- mzR::openMSfile(peaks_file_path_60ms)
centroid_msfile_handle_80ms <- mzR::openMSfile(peaks_file_path_80ms)
centroid_msfile_handle_100ms <- mzR::openMSfile(peaks_file_path_100ms)

centroid_header_table_10ms <- mzR::header(centroid_msfile_handle_10ms)
centroid_header_table_20ms <- mzR::header(centroid_msfile_handle_20ms)
centroid_header_table_40ms <- mzR::header(centroid_msfile_handle_40ms)
centroid_header_table_45ms <- mzR::header(centroid_msfile_handle_45ms)
centroid_header_table_50ms <- mzR::header(centroid_msfile_handle_50ms)
centroid_header_table_55ms <- mzR::header(centroid_msfile_handle_55ms)
centroid_header_table_60ms <- mzR::header(centroid_msfile_handle_60ms)
centroid_header_table_80ms <- mzR::header(centroid_msfile_handle_80ms)
centroid_header_table_100ms <- mzR::header(centroid_msfile_handle_100ms)


centroid_msfile_handle_KE10 <- mzR::openMSfile(peaks_file_path_KE10)
centroid_msfile_handle_KE15 <- mzR::openMSfile(peaks_file_path_KE15)
centroid_msfile_handle_KE20 <- mzR::openMSfile(peaks_file_path_KE20)
centroid_msfile_handle_KE25 <- mzR::openMSfile(peaks_file_path_KE25)

centroid_header_table_KE10 <- mzR::header(centroid_msfile_handle_KE10)
centroid_header_table_KE15 <- mzR::header(centroid_msfile_handle_KE15)
centroid_header_table_KE20 <- mzR::header(centroid_msfile_handle_KE20)
centroid_header_table_KE25 <- mzR::header(centroid_msfile_handle_KE25)

# First, organize your files and handles properly
file_handles <- list(
  `10ms` = centroid_msfile_handle_10ms,
  `20ms` = centroid_msfile_handle_20ms,
  `40ms` = centroid_msfile_handle_40ms,
  `45ms` = centroid_msfile_handle_45ms,
  `50ms` = centroid_msfile_handle_50ms,
  `55ms` = centroid_msfile_handle_55ms,
  `60ms` = centroid_msfile_handle_60ms,
  `80ms` = centroid_msfile_handle_80ms,
  `100ms` = centroid_msfile_handle_100ms,
  `KE10` = centroid_msfile_handle_KE10,
  `KE15` = centroid_msfile_handle_KE15,
  `KE20` = centroid_msfile_handle_KE20,
  `KE25` = centroid_msfile_handle_KE25
)

header_tables <- list(
  centroid_header_table_10ms,
  centroid_header_table_20ms,
  centroid_header_table_40ms,
  centroid_header_table_45ms,
  centroid_header_table_50ms,
  centroid_header_table_55ms,
  centroid_header_table_60ms,
  centroid_header_table_80ms,
  centroid_header_table_100ms,
  centroid_header_table_KE10,
  centroid_header_table_KE15,
  centroid_header_table_KE20,
  centroid_header_table_KE25
)

#define the possible the precursor mz values
standard_precursors <- unique(centroid_header_table_10ms$precursorMZ)

#show the available precursors
cat("Precursor that are available: \n")
print(standard_precursors)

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
      if (nrow(peaks) == 0) 0 else sum(peaks[, 2])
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

# Convert to structured data frame
summary_results <- map_dfr(names(combined_results), function(lipid) {
  map_dfr(names(combined_results[[lipid]]), function(file_name) {
    map_dfr(names(combined_results[[lipid]][[file_name]]), function(mz) {
      data.frame(
        Lipid_Class = lipid,
        Precursor_mz = as.numeric(mz),
        File = file_name,
        Avg_Intensity = combined_results[[lipid]][[file_name]][[mz]]
      )
    })
  })
})

# Clean and separate data
cleaned_results <- summary_results %>%
  mutate(
    dwell_time = as.numeric(gsub(".*?(\\d+)(ms|KE).*", "\\1", File)),
    KE = as.numeric(gsub(".*KE(\\d+).*", "\\1", File)),
    experiment_type = ifelse(grepl("KE", File), "Collision Energy", "Dwell Time")
  ) %>%
  filter(!is.na(Avg_Intensity))

# For heatmap visualization, we need to decide what to plot
# Here's an example for dwell time vs. intensity for each lipid class
ggplot(cleaned_results %>% filter(experiment_type == "Dwell Time"), 
       aes(x = factor(dwell_time), y = Lipid_Class, fill = Avg_Intensity)) +
  geom_tile() +
  scale_fill_gradient(low = "white", high = "red") +
  labs(title = "Intensity by Reaction Time and Lipid Class",
       x = "Reaction Time (ms)",
       y = "Lipid Class") +
  theme_minimal()

# For collision energy vs. intensity
ggplot(cleaned_results %>% filter(experiment_type == "Collision Energy"), 
       aes(x = factor(KE), y = Lipid_Class, fill = Avg_Intensity)) +
  geom_tile() +
  scale_fill_gradient(low = "white", high = "blue") +
  labs(title = "Intensity by Collision Energy and Lipid Class",
       x = "Collision Energy (KE)",
       y = "Lipid Class") +
  theme_minimal()
