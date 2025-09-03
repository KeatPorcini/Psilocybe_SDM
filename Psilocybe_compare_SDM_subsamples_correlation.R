#######################################
#######################################
#######################################
#Compare random subsamples to the full model using rf

#load first batch of packages
library(terra)
library(geodata)
library(predicts)
library(randomForest)
library(raster)
library(ENMeval)
library(scrubr)
library(mecofun)
library(sdm)
library(sf)

# Set up
set.seed(42)  # for reproducibility

#load in your data this is a directory of tif files (downloaded from bioclim or paleoclim)
#prepare your bioclim data
####################################
rastlist <- list.files(path = "C:/Bioclim/wc2.1_5m_bio/", pattern='.tif', all.files=TRUE, full.names=FALSE)

#set this as directory of tiff rasters above
setwd("C:/Bioclim/wc2.1_5m_bio/")
bioclim_data <- rast(rastlist)

#make a raster stack as well
bioclim_stack <- raster::stack(bioclim_data)

####################################
#here you load in a csv of your location data with lat and long columns
obs_data <- read.table("C:/Psilocybe_SDM/P_cube_no_africa.txt", header = TRUE, sep = "\t")

#check for NA
obs_data <- obs_data[!is.na(obs_data$Lat), ]


# Use your full presence/absence dataset
full_presence <- obs_data[, c("Lon", "Lat")]
full_presence$pa <- 1

# Randomly sample points (same number as our observed points)
background <- spatSample(x = bioclim_data,
                         size = 1000,    # generate 1,000 pseudo-absence points
                         values = FALSE, # don't need values
                         na.rm = TRUE,   # don't sample from ocean
                         xy = TRUE)      # just need coordinates


# Assume your full background data is already generated
full_absence <- as.data.frame(background)
colnames(full_absence) <- c("Lon", "Lat")
full_absence$pa <- 0

# Combine full dataset
full_all_points <- rbind(full_presence, full_absence)

# Extract bioclim values
full_bioclim_extract <- extract(x = bioclim_data, y = full_all_points[, c("Lon", "Lat")], ID = FALSE)
full_points_climate <- cbind(full_all_points, full_bioclim_extract)
coordinates(full_points_climate) <- ~ Lon + Lat

# Build full SDM
full_speciesDATA <- sdmData(formula = pa ~ .,
                            train = full_points_climate,
                            predictors = bioclim_stack)

full_speciesSDM <- sdm(pa ~ ., data = full_speciesDATA,
                       methods = c("rf"),
                       replication = "none",
                       parallelSettings = list(ncore = 16, method = "parallel"))

# Predict full model
full_prediction <- predict(full_speciesSDM, newdata = bioclim_stack, method = "rf", mean = TRUE)
plot(full_prediction)

full_prediction_raster <- raster::raster(full_prediction)

# Get maximum number of presence points
Nmax <- nrow(full_presence)

# Create subsample sizes (100 to Nmax by 250 steps, including Nmax)
sample_sizes <- seq(100, Nmax, by = 100)
if (tail(sample_sizes, 1) != Nmax) sample_sizes <- c(sample_sizes, Nmax)

# Storage for results
results <- data.frame(sample_size = integer(), correlation = numeric(), schoener_D = numeric())

for (n in sample_sizes) {
  
  message(paste0("Running model for ", n, " points..."))
  
  # Randomly subsample n presence points
  sampled_presence <- full_presence[sample(1:nrow(full_presence), n), ]
  
  # Subsample the absence points randomly (optional: you could keep them constant if you prefer)
  sampled_absence <- full_absence[sample(1:nrow(full_absence), 1000), ] # fix to 1000 absence points
  
  # Merge
  subsample_points <- rbind(sampled_presence, sampled_absence)
  
  # Extract climate
  bioclim_extract_sub <- extract(x = bioclim_data, y = subsample_points[, c("Lon", "Lat")], ID = FALSE)
  points_climate_sub <- cbind(subsample_points, bioclim_extract_sub)
  coordinates(points_climate_sub) <- ~ Lon + Lat
  
  # Build new SDM
  speciesDATA_sub <- sdmData(formula = pa ~ ., train = points_climate_sub, predictors = bioclim_stack)
  
  speciesSDM_sub <- sdm(pa ~ ., data = speciesDATA_sub,
                        methods = c("rf"),
                        replication = "none")
  
  # Predict new SDM
  prediction_sub <- predict(speciesSDM_sub, newdata = bioclim_stack, method = "rf", mean = TRUE)
  
  
  prediction_sub_raster <- raster::raster(prediction_sub)
  
  # Extract values
  full_values <- values(full_prediction_raster)
  sub_values <- values(prediction_sub_raster)
  
  # Remove NA pairs
  valid_idx <- which(!is.na(full_values) & !is.na(sub_values))
  
  # Check if there are enough valid points to compute correlation
  if (length(valid_idx) > 10) {  # arbitrary threshold, can be 2 if you want
    correlation_val <- cor(full_values[valid_idx], sub_values[valid_idx], method = "pearson")
  } else {
    correlation_val <- NA
  }
  
  # Schoener's D
  full_values <- values(full_prediction)
  sub_values <- values(prediction_sub)
  
  # Normalize
  full_values <- full_values / sum(full_values, na.rm = TRUE)
  sub_values <- sub_values / sum(sub_values, na.rm = TRUE)
  
  schoener_D_val <- 1 - 0.5 * sum(abs(full_values - sub_values), na.rm = TRUE)
  
  # Store
  results <- rbind(results, data.frame(sample_size = n, correlation = correlation_val, schoener_D = schoener_D_val))
}

# View results
print(results)

mycoportal_2.5m_results <- results

# Plot
library(ggplot2)
library(tidyr)

# First, pivot the results into "long format" so ggplot can plot multiple lines with a legend
results_long <- results %>%
  pivot_longer(cols = c("correlation", "schoener_D"), names_to = "metric", values_to = "value")

pdf("C:/Psilocybe_SDM/contemporary_bioclim/without_africa/Variance_in_SDM_mycoportal_2.5M.pdf",
    height = 10, width = 10)
# Now plot
ggplot(results_long, aes(x = sample_size, y = value, color = metric)) +
  geom_line(size = 1.2) +
  geom_point(size = 2) +
  scale_color_manual(values = c("correlation" = "blue", "schoener_D" = "green")) +
  labs(title = "Variance in SDM Predictions with Different Sample Sizes",
       y = "Similarity (Correlation or Schoener's D)",
       x = "Sample Size of Presence Points",
       color = "Metric") + # <-- this adds the legend title
  theme_minimal() +
  theme(legend.position = "right",
        legend.title = element_text(size = 12),
        legend.text = element_text(size = 10))
dev.off()

