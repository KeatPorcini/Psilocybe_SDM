####################################
####################################
####################################
####################################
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

#comparing different dataset and resolutions
# Set up
set.seed(42)  # for reproducibility

#load in your data this is a directory of tif files (downloaded from bioclim or paleoclim)
#prepare your bioclim data

#BIOCLIM2.5 resoltuion
####################################
rastlist <- list.files(path = "C:/Bioclim/wc2.1_2.5m_bio/", pattern='.tif', all.files=TRUE, full.names=FALSE)

#set this as directory of tiff rasters above
setwd("C:/Bioclim/wc2.1_2.5m_bio/")
bioclim_data_2.5 <- rast(rastlist)

#make a raster stack as well
bioclim_stack_2.5 <- raster::stack(bioclim_data_2.5)

# Randomly sample points (same number as our observed points)
background <- spatSample(x = bioclim_data_2.5,
                         size = 1000,    # generate 1,000 pseudo-absence points
                         values = FALSE, # don't need values
                         na.rm = TRUE,   # don't sample from ocean
                         xy = TRUE)      # just need coordinates

#BIOCLIM5 resoltuion
####################################
rastlist <- list.files(path = "C:/Bioclim/wc2.1_5m_bio/", pattern='.tif', all.files=TRUE, full.names=FALSE)

#set this as directory of tiff rasters above
setwd("C:/Bioclim/wc2.1_5m_bio/")
bioclim_data_5 <- rast(rastlist)

#make a raster stack as well
bioclim_stack_5 <- raster::stack(bioclim_data_5)


#BIOCLIM10m resoltuion
####################################
rastlist <- list.files(path = "C:/Bioclim/wc2.1_10m_bio/", pattern='.tif', all.files=TRUE, full.names=FALSE)

#set this as directory of tiff rasters above
setwd("C:/Bioclim/wc2.1_10m_bio/")
bioclim_data_10 <- rast(rastlist)

#make a raster stack as well
bioclim_stack_10 <- raster::stack(bioclim_data_10)

#BIOCLIM30s resoltuion
####################################
rastlist <- list.files(path = "C:/Bioclim/wc2.1_30s_bio/", pattern='.tif', all.files=TRUE, full.names=FALSE)

#set this as directory of tiff rasters above
setwd("C:/Bioclim/wc2.1_30s_bio/")
bioclim_data_30s <- rast(rastlist)

#make a raster stack as well
bioclim_stack_30s <- raster::stack(bioclim_data_30s)


####################################
#here you load in a csv of your location data with lat and long columns
#mycocosm
mycocosm_obs_data <- read.table("C:/Psilocybe_SDM/P_cube_no_africa.txt", header = TRUE, sep = "\t")

#check for NA
mycocosm_obs_data <- mycocosm_obs_data[!is.na(mycocosm_obs_data$Lat), ]


# Use your full presence/absence dataset
mycocosm_presence <- mycocosm_obs_data[, c("Lon", "Lat")]
mycocosm_presence$pa <- 1


# Assume your full background data is already generated
mycocosm_absence <- as.data.frame(background)
colnames(mycocosm_absence) <- c("Lon", "Lat")
mycocosm_absence$pa <- 0

# Combine full dataset
mycocosm_all_points <- rbind(mycocosm_presence, mycocosm_absence)

#mycocosm_all_points$dataset <- "mycocosm"


#######################################
###iNat
iNat_obs_data <- read.table("C:/Psilocybe_SDM/observations-563106.csv", 
                            header = TRUE, sep = ",", fill = TRUE)

#check for NA
iNat_obs_data <- iNat_obs_data[!(is.na(iNat_obs_data$latitude) | iNat_obs_data$latitude==""), ]

iNat_obs_data <- iNat_obs_data[!(iNat_obs_data$captive_cultivated == "true"),]

iNat_research_obs_data <- iNat_obs_data[(iNat_obs_data$quality_grade == "research"),]

#sample 1001 random points

#iNat_research_obs_data <- iNat_research_obs_data[sample(nrow(iNat_research_obs_data), 1001), ]

# Use your full presence/absence dataset
iNat_research_presence <- iNat_research_obs_data[, c("longitude", "latitude")]
iNat_research_presence$pa <- 1


# Assume your full background data is already generated
iNat_research_absence <- as.data.frame(background)
colnames(iNat_research_absence) <- c("longitude", "latitude")
iNat_research_absence$pa <- 0

# Combine full dataset
iNat_research_all_points <- rbind(iNat_research_presence, iNat_research_absence)

colnames(iNat_research_all_points) <- c("Lon","Lat", "pa")

#iNat_research_all_points$dataset <- "iNat_research"

iNat_research_all_points$Lon <-  as.numeric(iNat_research_all_points$Lon)

iNat_research_all_points$Lat <-  as.numeric(iNat_research_all_points$Lat)

#create mega dataset
all_points <- rbind(iNat_research_all_points[(iNat_research_all_points$pa != 0),], mycocosm_all_points)

###################################
# Extract bioclim values
mycocosm_bioclim_10_extract <- extract(x = bioclim_data_10, y = mycocosm_all_points[, c("Lon", "Lat")], ID = FALSE)

mycocosm_bioclim_5_extract <- extract(x = bioclim_data_5, y = mycocosm_all_points[, c("Lon", "Lat")], ID = FALSE)

mycocosm_bioclim_2.5_extract <- extract(x = bioclim_data_2.5, y = mycocosm_all_points[, c("Lon", "Lat")], ID = FALSE)

#mycocosm_bioclim_30s_extract <- extract(x = bioclim_data_30s, y = mycocosm_all_points[, c("Lon", "Lat")], ID = FALSE)

# Extract bioclim values
iNat_research_bioclim_10_extract <- extract(x = bioclim_data_10, y = iNat_research_all_points[, c("Lon", "Lat")], ID = FALSE)

iNat_research_bioclim_5_extract <- extract(x = bioclim_data_5, y = iNat_research_all_points[, c("Lon", "Lat")], ID = FALSE)

iNat_research_bioclim_2.5_extract <- extract(x = bioclim_data_2.5, y = iNat_research_all_points[, c("Lon", "Lat")], ID = FALSE)

#iNat_research_bioclim_30s_extract <- extract(x = bioclim_data_30s, y = iNat_research_all_points[, c("Lon", "Lat")], ID = FALSE)


##combine data

mycocosm_all_points_climate10 <- cbind(mycocosm_all_points, mycocosm_bioclim_10_extract)
coordinates(mycocosm_all_points_climate10) <- ~ Lon + Lat

mycocosm_all_points_climate5 <- cbind(mycocosm_all_points, mycocosm_bioclim_5_extract)
coordinates(mycocosm_all_points_climate5) <- ~ Lon + Lat

mycocosm_all_points_climate2.5 <- cbind(mycocosm_all_points, mycocosm_bioclim_2.5_extract)
coordinates(mycocosm_all_points_climate2.5) <- ~ Lon + Lat

#mycocosm_all_points_climate30 <- cbind(mycocosm_all_points, mycocosm_bioclim_30s_extract)
#coordinates(mycocosm_all_points_climate30) <- ~ Lon + Lat


iNat_research_all_points_climate10 <- cbind(iNat_research_all_points, iNat_research_bioclim_10_extract)
coordinates(iNat_research_all_points_climate10) <- ~ Lon + Lat

iNat_research_all_points_climate5 <- cbind(iNat_research_all_points, iNat_research_bioclim_5_extract)
coordinates(iNat_research_all_points_climate5) <- ~ Lon + Lat

iNat_research_all_points_climate2.5 <- cbind(iNat_research_all_points, iNat_research_bioclim_2.5_extract)
coordinates(iNat_research_all_points_climate2.5) <- ~ Lon + Lat

#iNat_research_all_points_climate30 <- cbind(iNat_research_all_points, iNat_research_bioclim_30s_extract)
#coordinates(iNat_research_all_points_climate30) <- ~ Lon + Lat

#################################
###now we build SDMs

# Build full SDM
mycocosm_10_speciesDATA <- sdmData(formula = pa ~ .,
                                   train = mycocosm_all_points_climate10,
                                   predictors = bioclim_stack_10)

mycocosm_10_speciesSDM <- sdm(pa ~ ., data = mycocosm_10_speciesDATA,
                              methods = c("rf"),
                              replication = "sub", test.percent = 30, n = 2,
                              parallelSettings = list(ncore = 16, method = "parallel"))

# Predict full model
mycocosm_10_prediction <- predict(mycocosm_10_speciesSDM, newdata = bioclim_stack_10, 
                                  method = "rf", mean = TRUE)

writeRaster(mycocosm_10_prediction, 
            "C:/Psilocybe_SDM/contemporary_bioclim/mycocosm_10_predict.tif", overwrite = TRUE)


pdf("C:/Psilocybe_SDM/contemporary_bioclim/without_africa/mycocosm_10m_SDM.pdf",
    width = 10,
    height = 6)
plot(mycocosm_10_prediction)
dev.off()

################################
#mycocosm_5

# Build full SDM
mycocosm_5_speciesDATA <- sdmData(formula = pa ~ .,
                                  train = mycocosm_all_points_climate5,
                                  predictors = bioclim_stack_5)

mycocosm_5_speciesSDM <- sdm(pa ~ ., data = mycocosm_5_speciesDATA,
                             methods = c("rf"),
                             replication = "sub", test.percent = 30, n = 2,
                             parallelSettings = list(ncore = 16, method = "parallel"))

# Predict full model
mycocosm_5_prediction <- predict(mycocosm_5_speciesSDM, newdata = bioclim_stack_5, 
                                 method = "rf", mean = TRUE)

writeRaster(mycocosm_5_prediction, 
            "C:/Psilocybe_SDM/contemporary_bioclim/mycocosm_5_predict.tif", overwrite = TRUE)


pdf("C:/Psilocybe_SDM/contemporary_bioclim/without_africa/mycocosm_5m_SDM.pdf",
    width = 10,
    height = 6)
plot(mycocosm_5_prediction)
dev.off()

################################
#mycocosm_2.5

# Build full SDM
mycocosm_2.5_speciesDATA <- sdmData(formula = pa ~ .,
                                    train = mycocosm_all_points_climate2.5,
                                    predictors = bioclim_stack_2.5)

mycocosm_2.5_speciesSDM <- sdm(pa ~ ., data = mycocosm_2.5_speciesDATA,
                               methods = c("rf"),
                               replication = "sub", test.percent = 30, n = 2,
                               parallelSettings = list(ncore = 16, method = "parallel"))

# Predict full model
mycocosm_2.5_prediction <- predict(mycocosm_2.5_speciesSDM, newdata = bioclim_stack_2.5, 
                                   method = "rf", mean = TRUE)

writeRaster(mycocosm_2.5_prediction, 
            "C:/Psilocybe_SDM/contemporary_bioclim/mycocosm_2.5_predict.tif", overwrite = TRUE)


pdf("C:/Psilocybe_SDM/contemporary_bioclim/without_africa/mycocosm_2.5m_SDM.pdf",
    width = 10,
    height = 6)
plot(mycocosm_2.5_prediction)
dev.off()


##############
#now for iNat turn 10m

# Build full SDM
iNat_research_10_speciesDATA <- sdmData(formula = pa ~ .,
                                        train = iNat_research_all_points_climate10,
                                        predictors = bioclim_stack_10)

iNat_research_10_speciesSDM <- sdm(pa ~ ., data = iNat_research_10_speciesDATA,
                                   methods = c("rf"),
                                   replication = "sub", test.percent = 30, n = 2,
                                   parallelSettings = list(ncore = 16, method = "parallel"))

# Predict full model
iNat_research_10_prediction <- predict(iNat_research_10_speciesSDM, newdata = bioclim_stack_10, 
                                       method = "rf", mean = TRUE)

writeRaster(iNat_research_10_prediction, 
            "C:/Psilocybe_SDM/contemporary_bioclim/inat_10_random2_predict.tif", overwrite = TRUE)


pdf("C:/Psilocybe_SDM/contemporary_bioclim/without_africa/iNat_research_10m_random2_SDM.pdf",
    width = 10,
    height = 6)
plot(iNat_research_10_prediction)
dev.off()

################################
#inat_5

# Build full SDM
iNat_research_5_speciesDATA <- sdmData(formula = pa ~ .,
                                       train = iNat_research_all_points_climate5,
                                       predictors = bioclim_stack_5)

iNat_research_5_speciesSDM <- sdm(pa ~ ., data = iNat_research_5_speciesDATA,
                                  methods = c("rf"),
                                  replication = "sub", test.percent = 30, n = 2,
                                  parallelSettings = list(ncore = 16, method = "parallel"))

# Predict full model
iNat_research_5_prediction <- predict(iNat_research_5_speciesSDM, newdata = bioclim_stack_5, 
                                      method = "rf", mean = TRUE)

writeRaster(iNat_research_5_prediction, 
            "C:/Psilocybe_SDM/contemporary_bioclim/inat_5_random2_predict.tif", overwrite = TRUE)

pdf("C:/Psilocybe_SDM/contemporary_bioclim/without_africa/iNat_research_5m_random2_SDM.pdf",
    width = 10,
    height = 6)
plot(iNat_research_5_prediction)
dev.off()

################################
#mycocosm_2.5

# Build full SDM
iNat_research_2.5_speciesDATA <- sdmData(formula = pa ~ .,
                                         train = iNat_research_all_points_climate2.5,
                                         predictors = bioclim_stack_2.5)

iNat_research_2.5_speciesSDM <- sdm(pa ~ ., data = iNat_research_2.5_speciesDATA,
                                    methods = c("rf"),
                                    replication = "sub", test.percent = 30, n = 2,
                                    parallelSettings = list(ncore = 16, method = "parallel"))

# Predict full model
iNat_research_2.5_prediction <- predict(iNat_research_2.5_speciesSDM, newdata = bioclim_stack_2.5, 
                                        method = "rf", mean = TRUE)

writeRaster(iNat_research_2.5_prediction, 
            "C:/Psilocybe_SDM/contemporary_bioclim/inat_2.5_random2_predict.tif", overwrite = TRUE)

pdf("C:/Psilocybe_SDM/contemporary_bioclim/without_africa/iNat_research_2.5m_random2_SDM.pdf",
    width = 10,
    height = 6)
plot(iNat_research_2.5_prediction)
dev.off()


############now turn predictions into presence/absence ENM

dt <- as.data.frame(iNat_research_10_speciesDATA)

dt <- data.frame(as.data.frame(iNat_research_10_speciesDATA), 
                 iNat_research_10_speciesDATA@info@coords)

prediction <- raster::extract(iNat_research_10_prediction, dt[, c("Lon", "Lat")])

evaluation <- sdm::evaluates(dt$pa, prediction$sp_pa__m_rf__re_subs) # observed versus expected

threshold_sel <- evaluation@threshold_based$threshold[2]

round(threshold_sel, 2)

iNat_research_10_prediction_SDM <- iNat_research_10_prediction

iNat_research_10_prediction_SDM[] <- ifelse(iNat_research_10_prediction_SDM[] >= threshold_sel, 1, 0)

pdf("C:/Psilocybe_SDM/contemporary_bioclim/iNat_10m_random1_binary_SDM.pdf",
    width = 10,
    height = 10)
plot(iNat_research_10_prediction_SDM)
dev.off()

###################
#iNat random
dt <- as.data.frame(iNat_research_5_speciesDATA)

dt <- data.frame(as.data.frame(iNat_research_5_speciesDATA), 
                 iNat_research_5_speciesDATA@info@coords)

prediction <- raster::extract(iNat_research_5_prediction, dt[, c("Lon", "Lat")])

evaluation <- sdm::evaluates(dt$pa, prediction$sp_pa__m_rf__re_subs) # observed versus expected

threshold_sel <- evaluation@threshold_based$threshold[2]

round(threshold_sel, 2)

iNat_research_5_prediction_SDM <- iNat_research_5_prediction

iNat_research_5_prediction_SDM[] <- ifelse(iNat_research_5_prediction_SDM[] >= threshold_sel, 1, 0)

pdf("C:/Psilocybe_SDM/contemporary_bioclim/iNat_5m_random1_binary_SDM.pdf",
    width = 10,
    height = 10)
plot(iNat_research_5_prediction_SDM)
dev.off()

##############
#iNat 2.5
dt <- as.data.frame(iNat_research_2.5_speciesDATA)

dt <- data.frame(as.data.frame(iNat_research_2.5_speciesDATA), 
                 iNat_research_2.5_speciesDATA@info@coords)

prediction <- raster::extract(iNat_research_2.5_prediction, dt[, c("Lon", "Lat")])

evaluation <- sdm::evaluates(dt$pa, prediction$sp_pa__m_rf__re_subs) # observed versus expected

threshold_sel <- evaluation@threshold_based$threshold[2]

round(threshold_sel, 2)

iNat_research_2.5_prediction_SDM <- iNat_research_2.5_prediction

iNat_research_2.5_prediction_SDM[] <- ifelse(iNat_research_2.5_prediction_SDM[] >= threshold_sel, 1, 0)

pdf("C:/Psilocybe_SDM/contemporary_bioclim/iNat_2.5m_random1_binary_SDM.pdf",
    width = 10,
    height = 10)
plot(iNat_research_2.5_prediction_SDM)
dev.off()

##############
#myco 10

dt <- as.data.frame(mycocosm_10_speciesDATA)

dt <- data.frame(as.data.frame(mycocosm_10_speciesDATA), 
                 mycocosm_10_speciesDATA@info@coords)

prediction <- raster::extract(mycocosm_10_prediction, dt[, c("Lon", "Lat")])

evaluation <- sdm::evaluates(dt$pa, prediction$sp_pa__m_rf__re_subs) # observed versus expected

threshold_sel <- evaluation@threshold_based$threshold[2]

round(threshold_sel, 2)

mycocosm_10_prediction_SDM <- mycocosm_10_prediction

mycocosm_10_prediction_SDM[] <- ifelse(mycocosm_10_prediction_SDM[] >= threshold_sel, 1, 0)

pdf("C:/Psilocybe_SDM/contemporary_bioclim/myco_10m_binary_SDM.pdf",
    width = 10,
    height = 10)
plot(mycocosm_10_prediction_SDM)
dev.off()

##############
#myco 5

dt <- as.data.frame(mycocosm_5_speciesDATA)

dt <- data.frame(as.data.frame(mycocosm_5_speciesDATA), 
                 mycocosm_5_speciesDATA@info@coords)

prediction <- raster::extract(mycocosm_5_prediction, dt[, c("Lon", "Lat")])

evaluation <- sdm::evaluates(dt$pa, prediction$sp_pa__m_rf__re_subs) # observed versus expected

threshold_sel <- evaluation@threshold_based$threshold[2]

round(threshold_sel, 2)

mycocosm_5_prediction_SDM <- mycocosm_5_prediction

mycocosm_5_prediction_SDM[] <- ifelse(mycocosm_5_prediction_SDM[] >= threshold_sel, 1, 0)

pdf("C:/Psilocybe_SDM/contemporary_bioclim/myco_5m_binary_SDM.pdf",
    width = 10,
    height = 10)
plot(mycocosm_5_prediction_SDM)
dev.off()

##############
#myco 2.5

dt <- as.data.frame(mycocosm_2.5_speciesDATA)

dt <- data.frame(as.data.frame(mycocosm_2.5_speciesDATA), 
                 mycocosm_2.5_speciesDATA@info@coords)

prediction <- raster::extract(mycocosm_2.5_prediction, dt[, c("Lon", "Lat")])

evaluation <- sdm::evaluates(dt$pa, prediction$sp_pa__m_rf__re_subs) # observed versus expected

threshold_sel <- evaluation@threshold_based$threshold[2]

round(threshold_sel, 2)

mycocosm_2.5_prediction_SDM <- mycocosm_2.5_prediction

mycocosm_2.5_prediction_SDM[] <- ifelse(mycocosm_2.5_prediction_SDM[] >= threshold_sel, 1, 0)

pdf("C:/Psilocybe_SDM/contemporary_bioclim/myco_2.5m_binary_test_SDM.pdf",
    width = 10,
    height = 10)
plot(mycocosm_2.5_prediction_SDM)
dev.off()


################calculate area per map

cellarea  <- terra::cellSize(iNat_research_10_prediction_SDM, 
                             transform=FALSE,
                             unit="km")         # km² per cell (area() gives m²)
total_area <- sum(cellarea)

total_area

zonal(total_area)

area(iNat_research_10_prediction_SDM)

expanse(iNat_research_2.5_prediction_SDM, unit="km", byValue=TRUE)

expanse(mycocosm_2.5_prediction_SDM, unit="km", byValue=TRUE)


###############################################

all_points

mycocosm_all_points

iNat_research_all_points

iNat_research_obs_data <- iNat_research_obs_data[sample(nrow(iNat_research_obs_data), 1001), ]

samples <- seq(100, 4000, by = 250)

#full dataset
all_points_bioclim_10_extract <- extract(x = bioclim_data_10, y = all_points[, c("Lon", "Lat")], ID = FALSE)

all_points_climate10 <- cbind(all_points, all_points_bioclim_10_extract)
coordinates(all_points_climate10) <- ~ Lon + Lat

# Build full SDM
all_points_10_speciesDATA <- sdmData(formula = pa ~ .,
                                   train = all_points_climate10,
                                   predictors = bioclim_stack_10)

speciesSDM <- sdm(pa~., data = all_points_10_speciesDATA, # formula and data
                  methods = c("bioclim", "domain.dismo", "glm", "gam", "rf", "svm"), # algorithms
                  replication = "sub", test.percent = 30, n = 2, # training-testing subsampling
                  parallelSettings = list(ncore = 16, method = "parallel")) # parallel computation


#get info of the runs
getModelInfo(speciesSDM)

#get model statistics
getEvaluation(speciesSDM)


all_points_10_speciesSDM <- sdm(pa ~ ., data = all_points_10_speciesDATA,
                              methods = c("rf"),
                              replication = "sub", test.percent = 30, n = 2,
                              parallelSettings = list(ncore = 16, method = "parallel"))

# Predict full model
all_points_10_prediction <- predict(all_points_10_speciesSDM, newdata = bioclim_stack_10, 
                                  method = "rf", mean = TRUE)


all_points_values <- raster::values(all_points_10_prediction)

res <- as.data.frame(matrix(nrow = (0), ncol = 5))

colnames(res) <- c("sampleSize","replicate","pearsons","schoenersD","num_match_cells")

#samples <- seq(200, 600, by = 100)
#for loop walking through random sets
for (sample in samples){
  print(sample)
  
  #second for loop to make iterations
  for (i in 1:10){
    print(i)
    sub_points <- all_points[sample(nrow(all_points), sample), ]
    
    sub_extract <- extract(x = bioclim_data_10, y = sub_points[, c("Lon", "Lat")], ID = FALSE)
    
    sub_climate <- cbind(sub_points, sub_extract)
    coordinates(sub_climate) <- ~ Lon + Lat
    
    
    #now run the data construction
   sub_data <- sdmData(formula = pa ~ .,
                                         train = sub_climate,
                                         predictors = bioclim_stack_10)
    
    sub_sdm <- sdm(pa ~ ., data = sub_data,
                                    methods = c("rf"),
                                    parallelSettings = list(ncore = 16, method = "parallel"))
    
    # Predict full model
    sub_prediction <- predict(sub_sdm, newdata = bioclim_stack_10, 
                                        method = "rf", mean = TRUE)
    
    #calculate pearsons correlation  
    sub_values <- raster::values(sub_prediction)
    
    valid_idx <- which(!is.na(sub_values) & !is.na(all_points_values))
    
    if (length(valid_idx) > 10) {  # arbitrary threshold, can be 2 if you want
      correlation_val <- cor(sub_prediction[valid_idx], all_points_10_prediction[valid_idx], method = "pearson")
    } else {
      correlation_val <- NA
    }
    
    #calculate schoners D
    
    vals <- values(c(all_points_10_prediction, sub_prediction), mat = TRUE)
    # remove cells that are NA in either raster
    vals <- vals[complete.cases(vals), ]
    
    nrow(vals)
    
    p <- vals[,1] / sum(vals[,1])
    q <- vals[,2] / sum(vals[,2])
    
    schoener_D <- 1 - 0.5 * sum(abs(p - q))
    
    sub_res <- c(sample, i, correlation_val, schoener_D, nrow(vals))
    
    res <- rbind(sub_res,res)
  }
  
}

colnames(res) <- c("sampleSize","replicate","pearsons","schoenersD", "num_match_cells")

write.table(res, "C:/Psilocybe_SDM/contemporary_bioclim/subsampling_against_allPoints_res.txt")

res


library(tidyverse)

# --- 1. read / reshape ---------------------------------------------------------
df <- read.table("yourFile.tsv", header = TRUE)        # or read_csv(...)
long_df <- df |>
  pivot_longer(cols = c(pearsons, schoenersD),
               names_to  = "metric",
               values_to = "value")

# --- 2. plot -------------------------------------------------------------------
ggplot(long_df, aes(x = sampleSize, y = value, colour = metric)) +
  geom_point(alpha = 0.65, size = 2) +
  stat_summary(fun = mean, geom = "line", linewidth = 1.2) +
  scale_colour_manual(values = c(pearsons   = "#1b9e77",
                                 schoenersD = "#d95f02"),
                      labels = c(Pearson‑r, "Schoener’s D"),
                      name   = NULL) +
  scale_x_reverse(breaks = sort(unique(long_df$sampleSize), decreasing = TRUE)) +
  labs(x = "Presence‑sample size",
       y = "Similarity to full model",
       title = "Sub‑sampling stability of SDMs") +
  theme_minimal(base_size = 13) +
  theme(legend.position = "top")