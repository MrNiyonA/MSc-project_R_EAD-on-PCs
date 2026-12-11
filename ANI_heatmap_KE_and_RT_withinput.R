library(data.table)
library(dplyr)
library(ggplot2)
library(plotly)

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

#ask for wanted precursor
precursor_input <- as.numeric(readline("Enter one available precursor m/z: "))

#see to which precursor the input matches the most
closest_precursor <- standard_precursors[which.min(abs(standard_precursors - precursor_input))]

#show which one is the closest
cat("closest matched precursor:", closest_precursor,"\n" )

# Define a function to process each file
process_file <- function(handle, header, precursor_mz, rt_window = 5) {
  # Find target scans
  target_scans <- header %>%
    filter(abs(precursorMZ - precursor_mz) < 0.01) %>%
    arrange(desc(totIonCurrent)) %>%
    slice(1)
  
  # Define RT window
  rt_range <- c(target_scans$retentionTime - rt_window,
                target_scans$retentionTime + rt_window)
  
  # Get scans in window
  scans_in_window <- header %>%
    filter(retentionTime >= rt_range[1],
           retentionTime <= rt_range[2],
           abs(precursorMZ - precursor_mz) < 0.01) %>%
    pull(acquisitionNum)
  
  # Extract spectra
  intensities <- sapply(scans_in_window, function(scan) {
    peaks <- mzR::peaks(handle, scan)
    if (nrow(peaks) == 0) 0 else sum(peaks[, 2])
  })
  
  # Return results
  if (length(intensities) > 0) {
    mean(intensities)
  } else {
    NA
  }
}

# Process all files
results <- data.frame(
  file = names(file_handles),
  dwell_time = gsub(".*(\\d+).*", "\\1", names(file_handles)),
  avg_intensity = mapply(function(h, ht) {
    process_file(h, ht, closest_precursor)
  }, file_handles, header_tables)
)

# View results
print(results)

# Clean and separate the data
cleaned_results <- results %>%
  mutate(
    # Extract numeric values from filenames
    dwell_time = as.numeric(gsub(".*?(\\d+).*", "\\1", file)),  # Gets all numbers
    KE = as.numeric(gsub(".*KE(\\d+).*", "\\1", file)),         # Gets only KE values
    # Classify experiment types
    experiment_type = ifelse(is.na(KE), "Dwell Time", "Collision Energy")
  ) %>%
  filter(!is.na(avg_intensity))  # Remove NA values

# Split into separate datasets
ke_data <- cleaned_results %>% 
  filter(experiment_type == "Collision Energy") %>%
  select(KE, avg_intensity, file) %>%
  arrange(KE)  # Sort by KE value

dwell_data <- cleaned_results %>% 
  filter(experiment_type == "Dwell Time") %>%
  select(dwell_time, avg_intensity, file) %>%
  arrange(dwell_time)  # Sort by dwell time

# View the separated data
cat("=== Collision Energy (KE) Results ===\n")
print(ke_data)

cat("\n=== Dwell Time Results ===\n")
print(dwell_data)

# Create a combined matrix of average intensities
heatmap_matrix <- matrix(nrow = nrow(dwell_data), 
                         ncol = nrow(ke_data),
                         dimnames = list(
                           paste0(dwell_data$dwell_time, "ms"),
                           paste0("KE", ke_data$KE)
                         ))

# Fill the matrix (example: using mean intensities)
# Replace this with your actual intensity relationship logic
for (i in 1:nrow(dwell_data)) {
  for (j in 1:nrow(ke_data)) {
    heatmap_matrix[i,j] <- mean(c(dwell_data$avg_intensity[i], ke_data$avg_intensity[j]))
  }
}

# Convert to long format for ggplot
heatmap_long <- reshape2::melt(heatmap_matrix) %>%
  rename(Dwell_Time = Var1, Collision_Energy = Var2, Intensity = value)

ggplot(heatmap_long, aes(x = Collision_Energy, y = Dwell_Time, fill = Intensity)) +
  geom_tile(color = "white", linewidth = 0.8) +
  scale_fill_gradientn(
    colors = c("blue", "green", "yellow", "red"),
    name = "Average\nIntensity"
  ) +
  labs(
    title = paste("Intensity Heatmap for Precursor m/z =", closest_precursor),
    x = "Collision Energy (KE)",
    y = "Dwell Time (ms)"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank()
  ) +
  coord_fixed()
