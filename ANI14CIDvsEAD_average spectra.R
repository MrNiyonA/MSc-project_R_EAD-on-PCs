#import CID of PC17, first WIFF files transformed to XML with Proteowizard. Wizard centroids the data too
peaks_file_path <- file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/EAD/ANI_MRMcheckEAD_5microM.mzML")
raw_mzml_path <- file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/EAD/ANI_MRMcheckEAD_5microM.mzXML")
peaks_file_path2 <- file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/CID/ANIMRMcheckCID_5microM-ANI_MRMcheckCID_5microM.mzML")
raw_mzml_path2 <- file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/CID/ANIMRMcheckCID_5microM-ANI_MRMcheckCID_5microM.mzXML")

#import MZ files and put them into table
centroid_msfile_handle <- mzR::openMSfile(peaks_file_path)
profile_spectra_handle <- mzR::openMSfile(raw_mzml_path)
centroid_header_table <- mzR::header(centroid_msfile_handle)
profile_header_table <- mzR::header(profile_spectra_handle)

centroid_msfile_handle2 <- mzR::openMSfile(peaks_file_path2)
profile_spectra_handle2 <- mzR::openMSfile(raw_mzml_path2)
centroid_header_table2 <- mzR::header(centroid_msfile_handle2)
profile_header_table2 <- mzR::header(profile_spectra_handle2)

library(data.table)
library(dplyr)
library(ggplot2)
library(plotly)

#define the possible the precursor mz values
standard_precursors <- unique(profile_header_table$precursorMZ)

#show the available precursors
cat("Precursor that are available: \n")
print(standard_precursors)

#ask for wanted precursor
precursor_input <- as.numeric(readline("Enter one available precursor m/z: "))

#see to which precursor the input matches the most
closest_precursor <- standard_precursors[which.min(abs(standard_precursors - precursor_input))]

#show which one is the closest
cat("closest matched precursor:", closest_precursor,"\n" )

#Find the scan with highest TIC
highest_tic_scan <- profile_header_table %>%
  filter(precursorMZ == closest_precursor) %>%
  arrange(desc(totIonCurrent)) %>%
  slice(1)

highest_tic_scan2 <- profile_header_table2 %>%
  filter(precursorMZ == closest_precursor) %>%
  arrange(desc(totIonCurrent)) %>%
  slice(1)

#lower limit is the scan that is 5 seconds before and upper limit is 5 seconds after. 
EAD_num <- as.numeric(print(highest_tic_scan$acquisitionNum))
EAD_num_time <- as.numeric(print(highest_tic_scan$retentionTime))

EAD_num_lowerlimit_time <- highest_tic_scan$retentionTime - 5
EAD_num_upperlimit_time <- highest_tic_scan$retentionTime + 5

CID_num <- as.numeric(print(highest_tic_scan2$acquisitionNum))
CID_num_lowerlimit_time <- highest_tic_scan2$retentionTime - 5
CID_num_upperlimit_time <- highest_tic_scan2$retentionTime + 5

# Get acquisition numbers of all the scans within time frame as vector
scan_nums_EAD <- profile_header_table %>%
  filter(
    retentionTime >= EAD_num_lowerlimit_time,
    retentionTime <= EAD_num_upperlimit_time
  ) %>%
  pull(acquisitionNum)  # Extract as numeric vector

scan_nums_CID <- profile_header_table2 %>%
  filter(
    retentionTime >= CID_num_lowerlimit_time,
    retentionTime <= CID_num_upperlimit_time
  ) %>%
  pull(acquisitionNum)  # Extract as numeric vector

# Extract the spectra for each scan and store in a list
centroid_spectra_list_EAD <- lapply(scan_nums_EAD, function(scan_nums_EAD) {
  spec <- mzR::peaks(centroid_msfile_handle, scans = scan_nums_EAD)
  colnames(spec) <- c("mz", "intensity")
  as.data.frame(spec)
})

#For CID, some spectra are empty, so have to remove them
centroid_spectra_list_CID <- lapply(scan_nums_CID, function(scan_nums_CID) {
  spec <- mzR::peaks(centroid_msfile_handle2, scans = scan_nums_CID)
  if (nrow(spec) == 0) return(NULL)
  df2 <- as.data.frame(spec)
  colnames(spec) <- c("mz", "intensity")
  as.data.frame(spec)
})
centroid_spectra_list_CID <- Filter(Negate(is.null), centroid_spectra_list_CID) # Remove NULLs (empty scans)
scan_nums_CID <- scan_nums_CID[lengths(centroid_spectra_list_CID) > 0] # Update the scan numbers accordingly

# Combine all spectra into one big data frame with scan number tag
centroid_all_spectra_EAD <- do.call(rbind, Map(function(df, id) {
  df$scan <- id
  df
}, centroid_spectra_list_EAD, scan_nums_EAD))

centroid_all_spectra_CID <- do.call(rbind, Map(function(df2, id) {
  df2$scan <- id
  df2
}, centroid_spectra_list_CID, scan_nums_CID))

# Bin the m/z values (you can tweak the bin size)
centroid_binned_spectra_EAD <- centroid_all_spectra_EAD %>%
  mutate(mz_bin = round(mz, .01)) %>%  # bin size of 0.01
  group_by(mz_bin) %>%
  summarise(mean_intensity = mean(intensity), .groups = 'drop')

centroid_binned_spectra_CID <- centroid_all_spectra_CID %>%
  mutate(mz_bin = round(mz, .01)) %>%  # bin size of 0.01
  group_by(mz_bin) %>%
  summarise(mean_intensity = mean(intensity), .groups = 'drop')

#transforms the rectangles into bigger bars
transform_df <- function(df){
  df$x1 = df$mass - 0.75
  df$x2 = df$mass + 0.75
  df$y1 = 0
  df$y2 = df$intensity
  df3=df
  df3$mass <- NULL
  df3$intensity <- NULL
  return(df3)
}

#mirrors df2 plot on a negative axis 
centroid_plot <- function(df1, df2, top_color="red4", bottom_color="blue4", intensity_threshold=1.0){
  df2$intensity <- -df2$intensity  # Mirror the second spectrum
  
  df1 <- transform_df(df1)
  df2 <- transform_df(df2)
  
  # Filter peaks above 5% intensity (EAD: y2 > 5, CID: y2 < -5)
  df1_labels <- df1[df1$y2 > intensity_threshold, ]
  df2_labels <- df2[df2$y2 < -intensity_threshold, ]  # Negative because df2 was mirrored
  
  p <- ggplot() + 
    scale_x_continuous(name="m/z") + 
    scale_y_continuous(name="Relative intensity (%)",     
                       breaks = seq(-100, 100, by = 1),
                       minor_breaks = seq(-100, 100, by = 1),  
                       limits = c(-100, 100))  +
    
    # Plot bars
    geom_rect(data=df1, mapping=aes(xmin=x1, xmax=x2, ymin=y1, ymax=y2), color=top_color, fill=top_color, alpha=0.5) +
    geom_rect(data=df2, mapping=aes(xmin=x1, xmax=x2, ymin=y1, ymax=y2), color=bottom_color, fill=bottom_color, alpha=0.5) +
    
    # Add text annotations (only for peaks >5%)
    geom_text(
      data=df1_labels, 
      aes(x=(x1 + x2)/2, y=y2 + 0.015, label=round(x1 + 0.75, 2)), 
      size=2.7, color="black", vjust=0
    ) +
    geom_text(
      data=df2_labels, 
      aes(x=(x1 + x2)/2, y=y2 - 0.015, label=round(x1 + 0.75, 2)), 
      size=2.7, color="black", vjust=1
    ) +
    
    # Optional: Add horizontal line at 0 for clarity
    geom_hline(yintercept=0, linetype="dashed", color="gray50") +
    
    # Optional: Improve readability
    theme_minimal() +
    labs(title=paste("Mirrored Centroid Spectrum (Precursor m/z =", closest_precursor, ")"),
         subtitle="Top: EAD | Bottom: CID (Mirrored)")
  
  return(p)
}

#create frame work again
df <- as.data.frame(centroid_binned_spectra_EAD)
colnames(df) <- c("mass", "intensity")

df2 <- as.data.frame(centroid_binned_spectra_CID)
colnames(df2) <- c("mass", "intensity")

df$intensity <- df$intensity / max(df$intensity) * 100
df2$intensity <- df2$intensity / max(df2$intensity) * 100

ggplotly(centroid_plot(df,df2)) 
# execute code with ggplotly(centroid_plot(df,df2))
