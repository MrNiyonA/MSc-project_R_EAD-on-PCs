#import CID of PC17, first WIFF files transformed to XML with Proteowizard. Wizard centroids the data too
peaks_file_path <- file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/CID/ANI_PC17.mzXML")
raw_mzml_path <- file.path("C:/Users/alecn/Desktop/msc project_lipodomics/MS data/CID/ANI_PC17.mzML")

#import MZ files and put them into table
centroid_msfile_handle <- mzR::openMSfile(peaks_file_path)
profile_spectra_handle <- mzR::openMSfile(raw_mzml_path)
centroid_header_table <- mzR::header(centroid_msfile_handle)
profile_header_table <- header(profile_spectra_handle)

#generate and select table of specific scan number
profile_header_table[profile_header_table$acquisitionNum > 7469 & profile_header_table$acquisitionNum < 7469, ]

#put this single scan table into an mass spec table, plot graph with plot (single_spectrum, type= "1",)
single_spectrum <- mzR::peaks(profile_spectra_handle, scans=7469)
single_spectrum <- as.data.frame(single_spectrum)

#centroid spectrum plotted with these lines
centroid_spectrum <- as.data.table(mzR::peaks(centroid_msfile_handle, 7469))
colnames(centroid_spectrum) <- c("mass", "intensity")
plot(centroid_spectrum, type="b", pch = 16)

#makes x and y axis names, puts it in table
centroid_msfile_handle <- mzR::openMSfile(peaks_file_path)
df <- as.data.table(mzR::peaks(centroid_msfile_handle, 7469 ))
colnames(df) <- c("mass", "intensity")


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

#mirrors plot on a negative axis 
centroid_plot <- function(df1, df2, top_color="red", bottom_color="blue"){
  df2$intensity <- -df2$intensity
  df1 <- transform_df(df1)
  df2 <- transform_df(df2)
  
  p <- ggplot() + 
    ggplot2::scale_x_continuous(name="m/z") + 
    ggplot2::scale_y_continuous(name="Intensity") +
    geom_rect(data=df1, mapping=ggplot2::aes(xmin=x1, xmax=x2, ymin=y1, ymax=y2), color="grey30", fill=top_color, alpha=0.5) +
    geom_rect(data=df2, mapping=ggplot2::aes(xmin=x1, xmax=x2, ymin=y1, ymax=y2), fill=bottom_color, color="grey30", alpha=0.5)
  
  return(p) }

#create frame work again
df <- as.data.table(mzR::peaks(centroid_msfile_handle, 7469))
colnames(df) <- c("mass", "intensity")

ggplotly(centroid_plot(df,df))

# execute code with ggplotly(centroid_plot(df,df2))