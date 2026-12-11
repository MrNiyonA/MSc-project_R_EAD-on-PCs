library(data.table)
library(dplyr)
library(tidyr)
library(purrr)
library(broom)
library(mzR)

## 1. Define Inputs ----
file_paths <- setNames(
  paste0("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/ANI21DoE/ANI21_", 1:15, "d.mzXML"),
  1:15
)

lipids <- list(
  PC16 = c(734.56),
  PC17 = c(762.6),
  PC19 = c(818.663),
  PC20 = c(846.687),
  PC23 = c(930.788),
  PC1618 = c(762.593),
  PC16181 = c(760.578),
  PC181cis = c(786.593),
  PC181trans = c(786.593),
  PC18116 = c(760.578),
  PC182cis = c(782.562)
)

## 2. Processing Function All ----
process_all_scans_per_precursor <- function(file_path, sample_id, lipid_list, mz_tol = 0.01) {
  msfile <- mzR::openMSfile(file_path)
  header <- mzR::header(msfile)
  
  results <- tibble()
  
  for (lipid in names(lipid_list)) {
    for (target_mz in lipid_list[[lipid]]) {
      # Find ALL scans matching the precursor m/z (± tolerance)
      target_scans <- header %>%
        filter(abs(precursorMZ - target_mz) < mz_tol) %>%
        select(acquisitionNum, retentionTime, totIonCurrent)
      
      if (nrow(target_scans) == 0) next  # Skip if no scans found
      
      # Process each matching scan
      scan_data <- lapply(1:nrow(target_scans), function(i) {
        scan_num <- target_scans$acquisitionNum[i]
        peaks <- mzR::peaks(msfile, scan_num)
        
        # Calculate intensity (sum of peaks between 200 and mz-3)
        intensity <- if (nrow(peaks) == 0) 0 else {
          valid_peaks <- peaks[, 1] > 450 & peaks[, 1] < (target_mz - 3)
          sum(peaks[valid_peaks, 2])
        }
        
        tibble(
          sample_id = sample_id,
          lipid_class = lipid,
          mz = target_mz,
          scan = scan_num,
          retention_time = target_scans$retentionTime[i],
          intensity = intensity,
          totIonCurrent = target_scans$totIonCurrent[i]
        )
      }) %>% bind_rows()
      
      results <- bind_rows(results, scan_data)
    }
  }
  
  mzR::close(msfile)
  return(results)
}

##cumulative processing
process_cumulative_intensity <- function(file_path, sample_id, lipid_list, mz_tol = 0.01) {
  msfile <- mzR::openMSfile(file_path)
  header <- mzR::header(msfile)
  
  results <- tibble()
  
  for (lipid in names(lipid_list)) {
    for (target_mz in lipid_list[[lipid]]) {
      # Find ALL scans matching the precursor m/z (± tolerance)
      target_scans <- header %>%
        filter(abs(precursorMZ - target_mz) < mz_tol) %>%
        select(acquisitionNum, retentionTime, totIonCurrent)
      
      if (nrow(target_scans) == 0) next  # Skip if no scans found
      
      # Calculate cumulative intensity across all matching scans
      cumulative_intensity <- 0
      retention_times <- numeric(0)
      
      for (i in 1:nrow(target_scans)) {
        scan_num <- target_scans$acquisitionNum[i]
        peaks <- mzR::peaks(msfile, scan_num)
        
        # Sum peaks between 200 and mz-3
        if (nrow(peaks) > 0) {
          valid_peaks <- peaks[, 1] > 200 & peaks[, 1] < (target_mz - 3)
          cumulative_intensity <- cumulative_intensity + sum(peaks[valid_peaks, 2])
        }
        retention_times <- c(retention_times, target_scans$retentionTime[i])
      }
      
      # Record average retention time (or min/max if preferred)
      avg_rt <- mean(retention_times)
      
      results <- bind_rows(results, tibble(
        sample_id = sample_id,
        lipid_class = lipid,
        mz = target_mz,
        cumulative_intensity = cumulative_intensity,
        avg_retention_time = avg_rt,
        num_scans = nrow(target_scans)
      ))
    }
  }
  
  mzR::close(msfile)
  return(results)
}
## 3. Process all files ----
all_results <- map_dfr(
  names(file_paths),
  ~ process_cumulative_intensity(
    file_path = file_paths[[.x]],
    sample_id = .x,  # Using the names (1-15) as sample IDs
    lipid_list = lipids
  )
)

# Export to CSV
write.csv(all_results, "lipid_intensities_cumulative_above450d.csv", row.names = FALSE)

# Print confirmation
cat("CSV files exported successfully:\n")
cat("- lipid_intensities_raw.csv (raw data)\n")
cat("- lipid_intensities_summary.csv (summary statistics)\n")
