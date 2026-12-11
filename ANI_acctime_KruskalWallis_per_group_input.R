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


# First, organize your files and handles properly
file_handles <- list(
  `10ms` = centroid_msfile_handle_10ms,
  `30ms` = centroid_msfile_handle_30ms,
  `50ms` = centroid_msfile_handle_50ms,
  `100ms` = centroid_msfile_handle_100ms,
  `150ms` = centroid_msfile_handle_150ms,
  `200ms` = centroid_msfile_handle_200ms
)

header_tables <- list(
  centroid_header_table_10ms,
  centroid_header_table_30ms,
  centroid_header_table_50ms,
  centroid_header_table_100ms,
  centroid_header_table_150ms,
  centroid_header_table_200ms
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
for (lipid in names(lipid_classes)) {  
  cat("\nProcessing lipid class:", lipid, "\n")
  
  # Get m/z values for this lipid class
  mz_values <- lipid_classes[[lipid]]
  
  lipid_results <- lapply(seq_along(file_handles), function(i) {
    process_lipid_class(file_handles[[i]], header_tables[[i]], mz_values)
  })
  names(lipid_results) <- names(file_handles)
  combined_results[[lipid]] <- lipid_results
}

# Function to plot results for a selected lipid class
analyze_lipid_class <- function(lipid_class = NULL) {
  # If no class provided, show interactive menu
  if (is.null(lipid_class)) {
    if (interactive()) {
      # Try graphical menu if available
      if ("utils" %in% loadedNamespaces()) {
        lipid_class <- select.list(
          choices = names(lipid_classes),
          title = "Select lipid class to analyze",
          graphics = TRUE
        )
      } else {
        # Fallback to console menu
        cat("Available lipid classes:\n")
        cat(paste0(1:length(lipid_classes), ": ", names(lipid_classes), "\n"))
        choice <- as.numeric(readline(prompt = "Enter number of lipid class to analyze: "))
        lipid_class <- names(lipid_classes)[choice]
      }
    } else {
      stop("Please specify lipid_class argument directly in non-interactive mode")
    }
  }
  
  # Check if valid selection was made
  if (length(lipid_class) == 0 || !lipid_class %in% names(lipid_classes)) {
    stop("Invalid lipid class selection. Available classes are: ", 
         paste(names(lipid_classes), collapse = ", "))
  }
  
  # Extract data for selected class
  lipid_data <- combined_results[[lipid_class]]
  
  # Convert to dataframe
  df_lipid <- map_df(names(lipid_data), function(file_name) {
    data.frame(
      mz = names(lipid_data[[file_name]]),
      intensity = unlist(lipid_data[[file_name]]),
      acc_time = str_extract(file_name, "\\d+ms"),
      stringsAsFactors = FALSE
    )
  }) %>% 
    drop_na(intensity)
  
  # Order conditions logically
  df_lipid$acc_time <- factor(df_lipid$acc_time, 
                              levels = c("10ms", "30ms", "50ms", "100ms", "150ms", "200ms"))
  
  # Statistical test
  kruskal_test <- df_lipid %>%
    kruskal_test(intensity ~ acc_time)
  
  # Calculate mean intensities for the bar chart
  mean_data <- df_lipid %>%
    group_by(acc_time) %>%
    summarise(mean_intensity = mean(intensity, na.rm = TRUE))
  
  # Create the plot with both boxplots and bars
  p <- ggplot(df_lipid, aes(x = acc_time)) +
    # Bar chart (background) - using mean_data
    geom_bar(
      data = mean_data,
      aes(y = mean_intensity, fill = acc_time),
      stat = "identity",
      alpha = 0.3,  # Semi-transparent
      width = 0.7
    ) +
    # Boxplots (foreground)
    geom_boxplot(
      aes(y = intensity, fill = acc_time),
      width = 0.5,
      outlier.shape = NA
    ) +
    # Individual points
    geom_jitter(
      aes(y = intensity),
      width = 0.1,
      alpha = 0.5,
      size = 2
    ) +
    # Aesthetics
    scale_fill_brewer(palette = "Set2") + 
    labs(
      title = paste0(lipid_class, " Intensity Across accumulation times"),
      subtitle = paste("Kruskal-Wallis test: p =", round(kruskal_test$p, 3)),
      x = "Condition",
      y = "Intensity (a.u.)"
    ) +
    theme_minimal() +
    theme(
      legend.position = "none",
      plot.title = element_text(face = "bold", hjust = 0.5),
      plot.subtitle = element_text(hjust = 0.5),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
  
  return(list(plot = p, test_results = kruskal_test, data = df_lipid, mean_data = mean_data))
}

# Usage examples:

# 1. Automatic popup menu (in interactive R session)
results <- analyze_lipid_class()

# 2. Specify class directly (works in all environments)

# Display results
print(results$plot)
print(results$test_results)
