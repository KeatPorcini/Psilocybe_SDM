########################################
#install first batch of packages
install.packages("terra")
install.packages("geodata")
install.packages("predicts")

#load first batch of packages
library(terra)
library(geodata)
library(predicts)
library(randomForest)

#install mecofun
remotes::install_git("https://gitup.uni-potsdam.de/macroecology/mecofun.git", force=TRUE)

#install scrubr
remotes::install_github("ropensci/scrubr")

#load all packages
packages <- c("raster", "sp", "rgeos", "rworldmap", 
              "corrplot", "dismo", "rgdal", "maptools", 
              "rgbif", "spThin", "corrplot", "sdmvspecies", "mmap") 

installed_packages <- packages %in% rownames(installed.packages())

if (any(installed_packages == FALSE)) {
  install.packages(packages[!installed_packages], dependencies = TRUE)
}

install.packages("sdm", dependencies = TRUE)

sdm::installAll()

#load all packages neccesary
sapply(packages, require, character.only = TRUE)
library(scrubr)
library(mecofun)
library(sdm)
library(sf)
####################################
#start here

#load in your data this is a directory of tif files (downloaded from bioclim or paleoclim)
#prepare your bioclim data
####################################
rastlist <- list.files(path = "C:/Bioclim/paleoclim_10m/youngerDryasStadial_v1_10m/", pattern='.tif$', all.files=TRUE, full.names=FALSE)

#set this as directory of tiff rasters above
setwd("C:/Bioclim/paleoclim_10m/youngerDryasStadial_v1_10m/")
bioclim_data <- rast(rastlist)

#make a raster stack as well
bioclim_stack <- raster::stack(bioclim_data)

####################################
#here you load in a csv of your location data with lat and long columns
obs_data <- read.table("C:/Psilocybe_SDM/P_cube_no_africa.txt", header = TRUE, sep = "\t")

#check for NA
obs_data <- obs_data[!is.na(obs_data$Lat), ]

# Determine geographic extent of our data
max_lat <- ceiling(max(obs_data$Lat))
min_lat <- floor(min(obs_data$Lat))
max_lon <- ceiling(max(obs_data$Lon))
min_lon <- floor(min(obs_data$Lon))
# Store boundaries in a single extent object
geographic_extent <- ext(x = c(min_lon, max_lon, min_lat, max_lat))

#download world map
world_map <- world(resolution = 3,
                   path = "C:/Psilocybe_SDM/")
# Crop the map to our area of interest
my_map <- crop(x = world_map, y = geographic_extent)


#plot gps points

pdf("C:/Psilocybe_SDM/basemap_without_africa.pdf",
    width = 8, height = 3)
 Plot the base map
plot(my_map,
     axes = TRUE, 
     col = "grey95")

# Add the points for individual observations
points(x = obs_data$Lon, 
       y = obs_data$Lat, 
       col = "olivedrab", 
       pch = 20, 
       cex = 1)

dev.off()

# Make an extent that is 25% larger
sample_extent <- geographic_extent * 1.25

# Crop bioclim data to desired extent
bioclim_data <- crop(x = bioclim_data, y = sample_extent)

# Plot the first of the bioclim variables to check on cropping
plot(bioclim_data[[1]])

xy <- cbind(obs_data$Lon, obs_data$Lat)

# create a set of thined GPS points so that there is only one point per grid to avoid oversampling
thin_mat <- gridSample(xy, bioclim_data[[1]], n = 1)
thin_pts <- st_as_sf(
  data.frame(thin_mat),
  coords = c("V1", "V2"), crs = 4326
)


#################################
#now generate random absent points


# Set the seed for the random-number generator to ensure results are similar
set.seed(20210707)

# Randomly sample points (same number as our observed points)
background <- spatSample(x = bioclim_data,
                         size = nrow(thin_pts),    # generate 1,000 pseudo-absence points
                         values = FALSE, # don't need values
                         na.rm = TRUE,   # don't sample from ocean
                         xy = TRUE)      # just need coordinates

# Look at first few rows of background
head(background)

###plot background points
pdf("C:/Psilocybe_SDM/basemap_without_africa_withrandom.pdf",
    width = 8, height = 3)
 Plot the base map
plot(my_map,
     axes = TRUE, 
     col = "grey95")

# Add the background points
points(background,
       col = "grey30",
       pch = 1,
       cex = 0.75)

# Add the points for individual observations
points(thin_pts, 
       col = "olivedrab", 
       pch = 20, 
       cex = 0.75)
dev.off()


# Pull out coordinate columns, x (longitude) first, then y (latitude)
#presence <- obs_data[, c("Lon", "Lat")]
presence <- as.data.frame(st_coordinates(thin_pts))

colnames(presence) <- c("Lon", "Lat")
# Add column indicating presence
presence$pa <- 1

# Convert background data to a data frame
absence <- as.data.frame(background)
# Update column names so they match presence points
colnames(absence) <- c("Lon", "Lat")
# Add column indicating absence
absence$pa <- 0

# Join data into single data frame
all_points <- rbind(presence, absence)

# Reality check on data
head(all_points)

#extract points
bioclim_extract <- extract(x = bioclim_data,
                           y = all_points[, c("Lon", "Lat")],
                           ID = FALSE) # No need for an ID column

# Add the point and climate datasets together
points_climate <- cbind(all_points, bioclim_extract)

#turn points climate into a spatial dataset
coordinates(points_climate) <- ~ Lon + Lat

#build the SDM model this will test presence column versus all bioclim variables
speciesDATA <- sdmData(formula = pa ~ .,
                      train=points_climate, #points spatial dataset
                      predictors = bioclim_stack) #raster stack


#run the models, this will test 6 of the most common models
speciesSDM <- sdm(pa~., data = speciesDATA, # formula and data
                 methods = c("bioclim", "domain.dismo", "glm", "gam", "rf", "svm"), # algorithms
                 replication = "sub", test.percent = 30, n = 2, # training-testing subsampling
                 parallelSettings = list(ncore = 16, method = "parallel")) # parallel computation

#just RF
#speciesSDM <- sdm(pa~., data = speciesDATA, # formula and data
#                  methods = c("rf"), # algorithms
#                  replication = "sub", test.percent = 30, n = 2, # training-testing subsampling
#                  parallelSettings = list(ncore = 16, method = "parallel")) # parallel computation

#get info of the runs
getModelInfo(speciesSDM)

#get model statistics
getEvaluation(speciesSDM)


#plot model curves
pdf("C:/Psilocybe_SDM/contemporary_bioclim/without_africa/ROC_model_comparison_10M.pdf",
    width = 10, height = 10)
roc(speciesSDM, smooth = TRUE)
dev.off()

#predict the distribution using the SDM takes a long time
#change method to equal the best model above
species_ENM_rf <- predict(speciesSDM, newdata = bioclim_stack, 
                              method = "rf", mean = TRUE, 
                              parallelSettings = list(ncore = 16, method = "parallel"))


#plot the prediction
plot(species_ENM_rf)


#now create a threshold for prediction
dt <- as.data.frame(speciesDATA)

speciesDATA@info@coords

dt <- data.frame(as.data.frame(speciesDATA), speciesDATA@info@coords)
head(dt)

prediction <- raster::extract(species_ENM_rf, dt[, c("Lon", "Lat")])

evaluation <- sdm::evaluates(dt$pa, prediction$sp_pa__m_rf__re_subs) # observed versus expected

threshold_sel <- evaluation@threshold_based$threshold[2]

round(threshold_sel, 2)

species_SDM_rf <- species_ENM_rf

species_SDM_rf[] <- ifelse(species_SDM_rf[] >= threshold_sel, 1, 0)

#make world
world <- rnaturalearth::ne_countries(scale = "medium",
                                     returnclass = "sf")
world <- vect(world)                 # sf → SpatVector

# 2. focus on the same window as your SDM
     # trims polygons to the box


pdf("C:/Psilocybe_SDM/analyses_redo/youngerDryasStadial_10M_SDM.pdf",
    width = 20,
    height = 10)
plot(species_SDM_rf)
plot(world, add = TRUE, border = "grey30", lwd = 0.8)
dev.off()

pdf("C:/Psilocybe_SDM/analyses_redo/youngerDryasStadial_10M_ENM.pdf",
    width = 20,
    height = 10)
plot(species_ENM_rf)
plot(world, add = TRUE, border = "grey30", lwd = 0.8)
dev.off()


#central america
pdf("C:/Psilocybe_SDM/analyses_redo/youngerDryasStadial_10M_SDM_centralAmerica.pdf",
    width = 10,
    height = 10)
ext   <- ext(-120, -60, 5, 35)
world_ca <- crop(world, ext) 
plot(
  species_SDM_rf,
  ext = ext
)
plot(world_ca, add = TRUE, border = "grey30", lwd = 2)
dev.off()
pdf("C:/Psilocybe_SDM/analyses_redo/youngerDryasStadial_10M_ENM_centralAmerica.pdf",
    width = 10,
    height = 10)
ext   <- ext(-120, -60, 5, 35)
world_ca <- crop(world, ext) 
plot(
  species_ENM_rf,
  ext = ext
)
plot(world_ca, add = TRUE, border = "grey30", lwd = 2)
dev.off()


#alaska
pdf("C:/Psilocybe_SDM/analyses_redo/youngerDryasStadial_10M_SDM_alaska.pdf",
    width = 10,
    height = 10)
ext   <- ext(-173, -116, 46, 70)
world_ca <- crop(world, ext) 
plot(
  species_SDM_rf,
  ext = ext   
)
plot(world_ca, add = TRUE, border = "grey30", lwd = 1)
dev.off()
pdf("C:/Psilocybe_SDM/analyses_redo/youngerDryasStadial_10M_ENM_alaska.pdf",
    width = 10,
    height = 10)
ext   <- ext(-173, -116, 46, 70)
world_ca <- crop(world, ext) 
plot(
  species_ENM_rf,
  ext = ext   
)
plot(world_ca, add = TRUE, border = "grey30", lwd = 1)
dev.off()

#alaska extended
pdf("C:/Psilocybe_SDM/analyses_redo/youngerDryasStadial_10M_SDM_alaska_extended.pdf",
    width = 10,
    height = 10)
ext   <- ext(-173, -105, 35, 70)
world_ca <- crop(world, ext) 
plot(
  species_SDM_rf,
  ext = ext   
)
plot(world_ca, add = TRUE, border = "grey30", lwd = 1)
dev.off()
pdf("C:/Psilocybe_SDM/analyses_redo/youngerDryasStadial_10M_ENM_alaska_extended.pdf",
    width = 10,
    height = 10)
ext   <- ext(-173, -105, 35, 70)
world_ca <- crop(world, ext) 
plot(
  species_ENM_rf,
  ext = ext   
)
plot(world_ca, add = TRUE, border = "grey30", lwd = 1)
dev.off()



#SE asia
pdf("C:/Psilocybe_SDM/analyses_redo/youngerDryasStadial_10M_SDM_SEAsia.pdf",
    width = 10,
    height = 10)
ext   <- ext(90, 135, -5, 25)
world_ca <- crop(world, ext) 
plot(
  species_SDM_rf,
  ext = ext   
)
plot(world_ca, add = TRUE, border = "grey30", lwd = 2)
dev.off()
pdf("C:/Psilocybe_SDM/analyses_redo/youngerDryasStadial_10M_ENM_SEAsia.pdf",
    width = 10,
    height = 10)
ext   <- ext(90, 135, -5, 25)
world_ca <- crop(world, ext) 
plot(
  species_ENM_rf,
  ext = ext   
)
plot(world_ca, add = TRUE, border = "grey30", lwd = 2)
dev.off()
