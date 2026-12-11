#import retention times mzML file for raw peaks
peaks_file_path_10ms <- file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI18/ANI18_10ms.mzML")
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

library(data.table)
library(dplyr)
library(ggplot2)
library(plotly)
library(tidyr)
library(purrr)
library(stringr)
library(mzR)
library(patchwork) # For combining plots
library(ggpubr)    # Alternative for arranging plots

# Your existing file paths and data loading code remains the same...

# Define precursor groups
precursor_groups <- list(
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

# Process all groups and store plots
all_plots <- list()

for (selected_group in names(precursor_groups)) {
  selected_precursors <- precursor_groups[[selected_group]]
  
  # Process all files for the selected group
  results <- data.frame(
    file = names(file_handles),
    avg_intensity = mapply(function(h, ht) {
      process_group(h, ht, selected_precursors)
    }, file_handles, header_tables),
    group = selected_group,
    stringsAsFactors = FALSE
  )
  
  # Clean and separate the data
  cleaned_results <- results %>%
    mutate(
      KE = as.numeric(str_replace(file, "KE", "")),
      is_ke = !is.na(KE),
      reaction_time = ifelse(!is_ke, as.numeric(str_extract(file, "\\d+")), NA_real_),
      experiment_type = ifelse(is_ke, "Collision Energy", "Reaction time")
    ) %>%
    filter(!is.na(avg_intensity))
  
  # Split into separate datasets
  ke_data <- cleaned_results %>% 
    filter(experiment_type == "Collision Energy") %>%
    select(KE, avg_intensity, file, group) %>%
    arrange(KE)
  
  reaction_data <- cleaned_results %>% 
    filter(experiment_type == "Reaction time") %>%
    select(reaction_time, avg_intensity, file, group) %>%
    arrange(reaction_time)
  
  # Create heatmap matrix
  heatmap_matrix <- matrix(
    nrow = nrow(reaction_data),
    ncol = nrow(ke_data),
    dimnames = list(
      as.character(paste0(reaction_data$reaction_time, "ms")),
      as.character(paste0("KE", ke_data$KE)))
  )
  
  # Fill the matrix
  for (i in 1:nrow(reaction_data)) {
    for (j in 1:nrow(ke_data)) {
      heatmap_matrix[i,j] <- mean(c(reaction_data$avg_intensity[i], ke_data$avg_intensity[j]))
    }
  }
  
  # Create the heatmap plot
  heatmap_long <- reshape2::melt(heatmap_matrix) %>%
    rename(reaction_time = Var1, Collision_Energy = Var2, Intensity = value)
  
  # Create individual plot
  p <- ggplot(heatmap_long, aes(x = Collision_Energy, y = reaction_time, fill = Intensity)) +
    geom_tile(color = "white", linewidth = 0.8) +
    scale_fill_gradientn(
      colors = c("blue", "green", "yellow", "red"),
      name = "Average\nIntensity"
    ) +
    labs(
      title = paste("Intensity Heatmap for", selected_group),
      subtitle = paste("Precursors:", paste(selected_precursors, collapse = ", ")),
      x = "Kinetic Energy (KE)",
      y = "Reaction time (ms)"
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 10),
      plot.subtitle = element_text(hjust = 0.5, size = 8),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 6),
      axis.text.y = element_text(size = 6),
      panel.grid = element_blank()
    ) +
    coord_fixed()
  
  # Store the plot
  all_plots[[selected_group]] <- p
}

# Combine all plots into one image
# Option 1: Using patchwork (simple grid)
combined_plot <- wrap_plots(all_plots, ncol = 3) # Adjust ncol as needed
print(combined_plot)

# Option 2: Using ggarrange (more control)
combined_plot <- ggarrange(plotlist = all_plots, 
                           ncol = 3, nrow = ceiling(length(all_plots)/3))
print(combined_plot)

# Save to file
ggsave("all_lipid_heatmaps.png", combined_plot, width = 16, height = 12, dpi = 300)
