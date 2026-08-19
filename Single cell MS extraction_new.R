# Load necessary libraries
library(Cardinal)
library(viridis)
library(openxlsx)  # For writing to Excel
library(ggplot2)   # For plotting
library(moments)   # For skewness
library(nortest)   # For normality tests

# Load the file
path_processed <- "C:/MALDI_temp/Pt11_5ALApos_posmode1.imzML"

# Load the processed imzML file
msa_peaks <- readMSIData(path_processed)
msa <- msa_peaks
    
# Data pre-processing - specifications can be changed as per individual experiment 
msa_pre <- normalize(msa, method="tic")
msa_pre <- reduceBaseline(msa_pre, method="locmin")
process(msa_pre)
msa_peaks <- peakPick(msa_pre, method="mad", SNR=2)
process(msa_peaks)
mse_peaks <- peakAlign(msa_peaks, tolerance=5, units="ppm")
mse <- mse_peaks

# Optional - Data pre-processing step 
mse_filt <- subsetFeatures(mse_peaks, freq > 0.1)
mse <- mse_filt


# ----------------------------
# ROI Extraction for 10 Cells
# ----------------------------

# Extract the coordinates data frame
coords <- coord(mse)

# Create a list to store the ROI data
roi_list <- list()
all_intensities <- c()  # Store all intensities for histogram

# Loop to select and name 10 ROIs
for (i in 1:10) {
  roi_name <- paste("cell", i, sep = "_")
  sampleROI <- selectROI(mse, mz=369.3514, mode="region")
  
  # Extract intensities and coordinates from the ROI
  roi_intensities <- intensity(mse)[, sampleROI]
  roi_coordinates <- coord(mse)[sampleROI, ]
  
  # Compute mean intensities for each m/z across extracted pixels
  mean_intensities <- rowMeans(roi_intensities, na.rm = TRUE)
  
  # Store intensities for histogram
  all_intensities <- c(all_intensities, mean_intensities)
  
  # Create a data frame with m/z and mean intensities
  roi_data <- data.frame(mz = mz(mse), Mean_Intensity = mean_intensities)
  names(roi_data)[2] <- roi_name  # Rename column to reflect cell name
  
  # Store data in the list
  roi_list[[roi_name]] <- roi_data
}

# Combine all cell data frames into a single data frame
combined_roi_data <- Reduce(function(x, y) merge(x, y, by = "mz", all = TRUE), roi_list)

# ----------------------------
# Filter and format data
# ----------------------------

# Identify the intensity columns (all columns except mz)
intensity_columns <- setdiff(names(combined_roi_data), "mz")

# Remove rows where more than 60% of intensity values are zero
zero_fraction <- rowMeans(combined_roi_data[, intensity_columns] == 0, na.rm = TRUE)

combined_roi_data <- combined_roi_data[zero_fraction <= 0.60, ]

# Round m/z values to 4 decimal places
combined_roi_data$mz <- round(combined_roi_data$mz, 4)


# ----------------------------
# Create Excel workbook
# ----------------------------

output_excel_file <- "C:/MALDI_temp/predictP11_5ALApos_posmode.xlsx"

# Create a new workbook
wb <- createWorkbook()

# ----------------------------
# Worksheet 1: ROI data
# ----------------------------

addWorksheet(wb, "ROI_Data")

writeData(
  wb,
  sheet = "ROI_Data",
  x = combined_roi_data,
  rowNames = FALSE
)


# ----------------------------
# Worksheet 2: m/z values
# ----------------------------

# Get the m/z values
mz_values <- combined_roi_data$mz

# Create the second worksheet
addWorksheet(wb, "mz_1000")

# Write m/z values into row 1
writeData(
  wb,
  sheet = "mz_1000",
  x = as.data.frame(t(mz_values)),
  startRow = 1,
  startCol = 1,
  colNames = FALSE,
  rowNames = FALSE
)

# Create a row of 1000s with the same number of columns as m/z values
values_1000 <- as.data.frame(matrix(1000, nrow = 1, ncol = length(mz_values)))

# Write the 1000 values into row 2
writeData(
  wb,
  sheet = "mz_1000",
  x = values_1000,
  startRow = 2,
  startCol = 1,
  colNames = FALSE,
  rowNames = FALSE
)


# ----------------------------
# Save the Excel workbook
# ----------------------------

saveWorkbook(wb, output_excel_file, overwrite = TRUE)

print(paste("Excel file saved at:", output_excel_file))

# ----------------------------
# Histogram of Intensities
# ----------------------------

# Convert to data frame for plotting
intensity_df <- data.frame(Intensity = all_intensities)

# Plot histogram
hist_plot <- ggplot(intensity_df, aes(x = Intensity)) +
  geom_histogram(bins = 30, fill = "steelblue", color = "black", alpha = 0.7) +
  labs(title = "Distribution of Intensities Across ROIs",
       x = "Mean Intensity",
       y = "Frequency") +
  theme_minimal()

# Save the plot
output_plot_file <- "~/Documents/file_name.png"
ggsave(output_plot_file, plot = hist_plot, width = 8, height = 6)
print(paste("Histogram plot saved at:", output_plot_file))

# Display the plot
print(hist_plot)
