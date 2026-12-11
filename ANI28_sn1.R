file_paths <- c(
  '16_181IDA' = "",
  '181_16IDA' =  "",
  '16_181ANI23' = "C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI23_sn1_sn2/ANI23_16_181-ANI23_16181.mzXML",
  '181_16ANI23' = "C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI23_sn1_sn2/ANI23_181_16-ANI23_18116.mzXML", 
  'BL_sn1EAD' = "C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI28/ANI28_BLsn1_EAD-ANI28_rerun_BL_sn1_IDAEAD_10micM.mzXML",
  'BL_sn1CID' = "C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI28/ANI28_BLsn1_CID-ANI28_rerun_BL_sn1_IDACID_10micM.mzXML",
  'bl_empty' = ""
)

library(data.table)
library(dplyr)
library(ggplot2)
library(plotly)
library(mzR)

# Function to select precursor
select_precursor <- function(available_precursors) {
  cat("Available precursors:\n")
  print(sort(available_precursors))
  precursor_input <- as.numeric(readline("Enter one available precursor m/z: "))
  precursor <- available_precursors[which.min(abs(available_precursors - precursor_input))]
  return(precursor)
}

# Function to select retention time (instead of scan number)
select_rt <- function(header_table) {
  cat("Retention time range (minutes):\n")
  cat(sprintf("Min: %.2f, Max: %.2f\n", min(header_table$retentionTime)/60, max(header_table$retentionTime)/60))
  
  rt_input <- as.numeric(readline("Enter retention time (minutes): ")) * 60  # Convert to seconds
  closest_scan <- header_table$acquisitionNum[which.min(abs(header_table$retentionTime - rt_input))]
  
  cat(sprintf("Selected scan: %d at %.2f min\n", closest_scan, header_table$retentionTime[header_table$acquisitionNum == closest_scan]/60))
  return(closest_scan)
}

# Function to process and average spectra around a given RT (with precursor filtering)
process_averaged_spectrum <- function(msfile_handle, header_table, target_rt, precursor, time_window = 5, mz_tol = 1.00) {
  # Find scans within time window AND matching precursor m/z
  scan_nums <- header_table %>%
    filter(
      between(retentionTime, target_rt - time_window, target_rt + time_window),
      abs(precursorMZ - precursor) <= mz_tol  # Only include matching precursors
    ) %>%
    pull(acquisitionNum)
  
  if (length(scan_nums) == 0) {
    warning("No scans found with precursor m/z ", precursor, " ± ", mz_tol, " in RT window ", 
            target_rt - time_window, " to ", target_rt + time_window, " seconds.")
    return(data.frame(mz = numeric(), intensity = numeric()))
  }
  
  # Extract and average spectra
  spectra_list <- lapply(scan_nums, function(scan) {
    spec <- mzR::peaks(msfile_handle, scan)
    if (nrow(spec) == 0) return(NULL)
    data.frame(mz = spec[, 1], intensity = spec[, 2], scan = scan)
  })
  
  # Combine and average
  averaged_spectrum <- bind_rows(Filter(Negate(is.null), spectra_list)) %>%
    group_by(mz) %>%
    summarise(intensity = mean(intensity, na.rm = TRUE), .groups = 'drop')
  
  return(averaged_spectrum)
}

# Open files and get headers
msfile1 <- mzR::openMSfile(file_paths["16_181ANI23"])
msfile2 <- mzR::openMSfile(file_paths["181_16ANI23"])
header1 <- header(msfile1)
header2 <- header(msfile2)

# Select precursor
precursor <- select_precursor(unique(c(header1$precursorMZ, header2$precursorMZ)))

# Let user select retention time (converts to closest scan)
cat("\nSelect retention time for 16:0 / 18:1 :\n")
scan1 <- select_rt(header1)
target_rt1 <- header1$retentionTime[header1$acquisitionNum == scan1]  # Get exact RT of selected scan

cat("\nSelect retention time for 18:1 / 16:0:\n")
scan2 <- select_rt(header2)
target_rt2 <- header2$retentionTime[header2$acquisitionNum == scan2]

# Process spectra (now using target_rt instead of scan number)
avg_cis <- process_averaged_spectrum(msfile1, header1, target_rt1, precursor)
avg_trans <- process_averaged_spectrum(msfile2, header2, target_rt2, precursor)

# Close file handles
close(msfile1)
close(msfile2)

# Create comparison plot (same as before)
create_spaced_labeled_plot <- function(df1, df2, precursor, intensity_threshold = .00001, precursor_tol = 1.0, min_mz_spacing = 3) {
  # Normalize intensities (keeping your original normalization)
  df1 <- df1 %>% mutate(intensity = 100 * intensity / max(intensity, na.rm = TRUE))
  df2 <- df2 %>% mutate(intensity = -100 * intensity / max(intensity, na.rm = TRUE))
  
  plot_data <- bind_rows(
    mutate(df1, technique = "PC 16:0 / 18:1"),
    mutate(df2, technique = "PC 18:1 / 16:0")
  )
  
  # Peak selection logic (unchanged from your spacing requirement)
  select_spaced_peaks <- function(data, min_spacing) {
    if (nrow(data) == 0) return(data)
    data <- data %>% arrange(desc(abs(intensity)))
    selected <- data[1, ]
    for (i in 2:nrow(data)) {
      current_mz <- data$mz[i]
      if (all(abs(current_mz - selected$mz) >= min_spacing)) {
        selected <- bind_rows(selected, data[i, ])
      }
      if (nrow(selected) >= 30) break
    }
    return(selected)
  }
  
  # Get labels (excluding precursor and enforcing spacing)
  label_data <- plot_data %>%
    filter(
      abs(intensity) > intensity_threshold,
      abs(mz - precursor) > precursor_tol
    ) %>%
    group_by(technique) %>%
    group_modify(~ select_spaced_peaks(.x, min_mz_spacing)) %>%
    ungroup()
  
  # PLOT WITH YOUR ORIGINAL STYLING
  ggplot(plot_data, aes(x = mz, y = intensity, fill = technique)) +
    geom_col(width = 0.5, position = position_dodge(width = 0.3), alpha = 0.7) +
    # Restored your exact colors ("red4" and "blue4")
    scale_fill_manual(values = c("PC 16:0 / 18:1" = "red4", "PC 18:1 / 16:0" = "blue4")) +
    # Peak labels (now with spacing)
    geom_text(
      data = label_data,
      aes(label = sprintf("%.2f", mz)),
      size = 2.3,
      position = position_dodge(width = 0.4),
      vjust = ifelse(label_data$intensity > 0, -20, 20),
      color = "black"
    ) +
    # Your original title (now explicitly added back)
    labs(
      title = paste("PC18:1 EAD", round(precursor, 4)),
      x = "m/z",
      y = "Relative Intensity (%)",
      fill = "Condition"
    ) +
    geom_hline(yintercept = 0, color = "black") +
    scale_y_continuous(
      breaks = seq(-100, 100, by = 1),  # Ticks every 20 units
      minor_breaks = seq(-100, 100, by = .5),  # Optional: Faint minor ticks
      limits = c(-100, 100)
    )+
    theme_minimal() +
    theme(
      legend.position = "top",
      axis.text.x = element_text(angle = 45, hjust = 1),
      panel.grid.major.x = element_line(color = "gray80"),
      panel.grid.minor.x = element_line(color = "gray90"),
      plot.title = element_text(hjust = 0.5)  # Center title
    ) +
    theme(
      plot.title = element_text(
        hjust = 0.1,
        margin = margin(b = 20, unit = "pt")
      )
    )
}

# Generate plot
p <- create_spaced_labeled_plot(avg_cis, avg_trans, precursor)
ggplotly(p, tooltip = c("x", "y")) %>% 
  layout(hovermode = "x unified", legend = list(orientation = "h", x = 0.4, y = 1.1))

