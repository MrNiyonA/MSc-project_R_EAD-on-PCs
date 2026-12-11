#import CID of PC17, first WIFF files transformed to XML with Proteowizard. Wizard centroids the data too
peaks_file_path <- file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/CID/ANI_PC17.mzXML")
raw_mzml_path <- file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/CID/ANI_PC17.mzML")
peaks_file_path2 <- file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/EAD/ANI_PC17.mzXML")
raw_mzml_path2 <- file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/EAD/ANI_PC17.mzML")

#import MZ files and put them into table
centroid_msfile_handle <- mzR::openMSfile(peaks_file_path)
profile_spectra_handle <- mzR::openMSfile(raw_mzml_path)
centroid_header_table <- mzR::header(centroid_msfile_handle)
profile_header_table <- header(profile_spectra_handle)

centroid_msfile_handle2 <- mzR::openMSfile(peaks_file_path2)
profile_spectra_handle2 <- mzR::openMSfile(raw_mzml_path2)
centroid_header_table2 <- mzR::header(centroid_msfile_handle2)
profile_header_table2 <- mzR::header(profile_spectra_handle2)

#generate and select table of specific scan number
profile_header_table[profile_header_table$acquisitionNum > 7469 & profile_header_table$acquisitionNum < 7469, ]
profile_header_table2[profile_header_table2$acquisitionNum > 1515 & profile_header_table2$acquisitionNum < 1515, ]

#put this single scan table into an mass spec table, plot graph with plot (single_spectrum, type= "1",)
single_spectrum <- mzR::peaks(profile_spectra_handle, scans=7469)
single_spectrum <- as.data.frame(single_spectrum)

single_spectrum2 <- mzR::peaks(profile_spectra_handle2, scans=1515)
single_spectrum2 <- as.data.frame(single_spectrum2)

#centroid spectrum plotted with these lines
centroid_spectrum <- as.data.table(mzR::peaks(centroid_msfile_handle, 7469))
colnames(centroid_spectrum) <- c("mass", "intensity")
plot(centroid_spectrum, type="b", pch = 16)

centroid_spectrum2 <- as.data.table(mzR::peaks(centroid_msfile_handle, 1515))
colnames(centroid_spectrum2) <- c("mass", "intensity")
plot(centroid_spectrum2, type="b", pch = 16)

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
centroid_plot <- function(df1, df2, top_color="red", bottom_color="blue"){
  df2$intensity <- -df2$intensity  # Mirror the second spectrum
  
  df1 <- transform_df(df1)
  df2 <- transform_df(df2)
  
  # Filter peaks with intensity > 10
  df1_labels <- df1[df1$y2 > 5, ]
  df2_labels <- df2[df2$y2 < -5, ]  # Negative because df2 was mirrored
  
  p <- ggplot() + 
    scale_x_continuous(name="m/z") + 
    scale_y_continuous(name="Intensity") +
    
    # Plot bars
    geom_rect(data=df1, mapping=aes(xmin=x1, xmax=x2, ymin=y1, ymax=y2), color="grey30", fill=top_color, alpha=0.5) +
    geom_rect(data=df2, mapping=aes(xmin=x1, xmax=x2, ymin=y1, ymax=y2), color="grey30", fill=bottom_color, alpha=0.5) +
    
    # Add text annotations
    geom_text(data=df1_labels, aes(x=(x1 + x2) / 2, y=y2 + 5, label=round(x1 + 0.75, 2)), size=3, color="black") +
    geom_text(data=df2_labels, aes(x=(x1 + x2) / 2, y=y2 - 5, label=round(x1 + 0.75, 2)), size=3, color="black")
  
  
  return(p)
}

#create frame work again
df <- as.data.table(mzR::peaks(centroid_msfile_handle, 7469))
colnames(df) <- c("mass", "intensity")

df2 <- as.data.table(mzR::peaks(centroid_msfile_handle2, 1515))
colnames(df2) <- c("mass", "intensity")

df$intensity <- df$intensity / max(df$intensity) * 100
df2$intensity <- df2$intensity / max(df2$intensity) * 100

ggplotly(centroid_plot(df,df2)) 
# execute code with ggplotly(centroid_plot(df,df2))