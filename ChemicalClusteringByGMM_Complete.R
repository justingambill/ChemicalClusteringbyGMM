install.packages("remotes")
remotes::install_github("https://github.com/ethanbass/chromConverter/")
install.packages("pvclust")

install.packages("remotes")
remotes::install_github("https://github.com/ethanbass/chromConverter/")

install.packages("remotes")
remotes::install_github("https://github.com/ethanbass/chromatographR/")


library(chromatographR)
library(pvclust)
library(chromConverter)

#establish your pathway where you have saved all of your raw data files. make sure they are saved as AGILENT.D
path <- 'File Name' # path to parent directory
folders <- list.files(path = path, full.names = TRUE)
dat <- read_chroms(folders, format_in = "chemstation_uv")
new.ts <- seq(0.1, 8, by = 0.01)


plot_chroms(dat, lambda = 230, show_legend = FALSE)

plot_chroms_heatmap(dat, lambda = 350)

dat.pr <- preprocess(dat, p = .001, lambda = 1e5)

plot_chroms(dat.pr, lambdas = 190)

#realign based on entire range of wavelengths tested (ensures NA values are not retained)
warping.models <- correct_rt(dat.pr, what = "models", lambdas = c(seq(190, 900, by = 5)), scale = TRUE)
warp <- correct_rt(chrom_list = dat.pr, models = warping.models, what = "corrected.values")

plot_chroms_heatmap(warp, lambdas = 190)
#Check data for abnormal alignment procedures (change the wavelengths as needed)
plot_chroms(dat, lambdas = 350, show_legend = FALSE)

plot_chroms(dat.pr, lambdas = 350, show_legend = FALSE)

plot_chroms(warp, lambdas = 350, show_legend = FALSE)

#Generate Peak Landscape for Each Sample Tested (will generate file names as "entry_01", but headings in data frame will correspond to what sample the CSV is refering to)

for (i in 1:length(warp)){
  landscape = as.data.frame(warp[i])
  file_name <- paste0("File Name", i, ".csv")
  write.csv(landscape, file_name)
}

wavelengths = seq(190, 900, by = 5)

#pull out targeted wavelengths (can be modulated based on study)
pks_egh <- get_peaks(warp, lambdas = wavelengths , sd.max = 40, fit = "egh")

plot(pks_egh)

#building the peak table
pk_tab <- get_peaktable(pks_egh, response = "area", hmax = 0.2)
pk_tab <- attach_ref_spectra(pk_tab, warp, ref = "max.cor")

#normalize peak areas by dividing out sample weights
meta <- read.csv("File Name.csv", header = T)

pk_tab <- attach_metadata(peak_table = pk_tab, metadata = meta, column = "Sample")
pk_tab <- normalize_data(peak_table = pk_tab, column = "Weights")



#droping homologous peaks and retaining the maximum intensity at a particular wavelength for a given standard retention time
Pk_combined <- combine_peaks(pk_tab, tol = 0.05, min.cor = 0.9, choose = "max")

#Generate Peak Table
write.csv(Pk_combined$tab, "File NameAreas.csv")

#Generate Peak Meta Data (Cut and past desired data fields manually in excel into Peak Table File [e.g. retention times, wavelenghts])
write.csv(Pk_combined$pk_meta, "File NameMeta.csv")

#identifies the samples that describe the maximum absorbance of each peak to be used in the manual peak picking method. 
ChemRed <- read.csv("File NameAreas.csv", header = T)

which(colnames(ChemRed) == "Species")

#extract all absorbance landscapes from the file labeld "[species name] Landscape"
RT <- ChemRed[1, -c(1)]
taxon <- "Lactuca"
files <- paste0(taxon, " Landscape")
ReadFiles <- list.files(path = files, pattern = "*.csv", full.names = TRUE)

Landscape <- lapply(ReadFiles, read.csv)

for (i in 1:length(Landscape)) {
  if (i == 1) {
    # Initialize the first iteration with the first data frame
    combined_df <- Landscape[[i]]
  } else {
    # Combine subsequent data frames by columns using cbind()
    combined_df <- cbind(combined_df, Landscape[[i]])
  }
}


#extract only the peaks that are used in the final data set
matched_rows <- data.frame()


for (i in 1:nrow(combined_df)) {
  if (combined_df[i, "X"] %in% RT) {
    matched_rows <- rbind(matched_rows, combined_df[i, ])
    transposed <- as.data.frame(t(matched_rows[, -1]))
    colnames(transposed) <- matched_rows[, 1]# Append the matching row to the new data frame
  }
}


write.csv(transposed, paste0(taxon, "AbsorptionSpectra.csv"))

data <- read.csv("File NameAreas.csv")

which(colnames(data) == "Species")

data <- data[-c(1), -c(1)]

find_max_rows <- function(data) {
  # Apply the function to each column to find the row with the maximum value
  max_rows <- apply(data, 2, function(col) which.max(col))
  return(max_rows)
}


max_rows <- find_max_rows(data)

write.csv(max_rows, paste0(taxon, "Indicies.csv"))

#after user specific post-processing, the remainder of the pipeline collects overall chemical diversity data without chemical class descriptions. 
#this is assuming the matrix is set with the peaks as columns and the samples as rows, one column should be labeled with the "overall" identifier.
#for example, instead of Species A R1,2,3, it would be listed simply as Species A for each replicate in a column titled "Species".

#function to average across replicates
Chemical_Data <- read.csv("File Name_InjectionNorm.csv", header = T)

Red <- Chemical_Data[-1, -1] #remove the retention time row and the sample name column
Chem <- Red %>%
  group_by(Species) %>%
  summarise(across(everything(), mean, na.rm = TRUE), .groups = "drop")

Chem <- as.data.frame(Chem)
write.csv(Chem, "File Name_Averaged.csv")


Chem <- read.csv("RhododendronAreas_Averaged.csv", header = TRUE)

Chem_Clean <- Chem[, -c(1:2)] #remove the first column and any other columns that are not peak area values
Chem_Clean <- lapply(Chem_Clean, as.numeric) # if needed
Chem_Clean <- as.data.frame(Chem_Clean)

#collect the shannon and inverse simpson index values
Shannon <- diversity(Chem_Clean, index = "shannon")
Inv_Simpson <- diversity(Chem_Clean, index = "invsimpson")

#collect the total absorbance for each species
Total_Absorbance <- rowSums(Chem_Clean)

#generate the binary matrix
Chem_Binary <- Chem_Clean
Chem_Binary[Chem_Binary > 0] <- 1
Chem_Binary[Chem_Binary == 0] <- 0

Metabolites <- rowSums(Chem_Binary > 0)


#generate the Jaccard Similarity Matrix
df <- Chem_Binary

jaccard_matrix <- matrix(0, nrow = 34, ncol = 34) #change with number of species in data set

jaccard_similarity <- function(row1, row2) {
  # Calculate the intersection and union of the two rows
  intersection <- sum(row1 & row2)  # Number of common elements (1s in both)
  union <- sum(row1 | row2)         # Number of unique elements (1s in either)
  
  # Calculate and return the Jaccard index
  return(intersection / union)
}

# Calculate the Jaccard similarity for each pair of rows
for (i in 1:nrow(df)) {
  for (j in 1:nrow(df)) {
    if (i != j) {
      jaccard_matrix[i, j] <- jaccard_similarity(df[i, ], df[j, ])
    } else {
      jaccard_matrix[i, j] <- 1  # Similarity of a row with itself is 1
    }
  }
}

# Convert the matrix to a data frame for easier viewing
jaccard_df <- as.data.frame(jaccard_matrix)


# Function to calculate the average of each row, skipping 1's on the diagonal
average_skipping_ones <- function(dataset) {
  # Apply the function to each row
  row_averages <- apply(dataset, 1, function(row) {
    # Filter out 1's from the row
    filtered_row <- row[row != 1]
    
    # Check if the filtered row is not empty
    if (length(filtered_row) == 0) {
      return(NA)  # Return NA if no valid numbers are left
    }
    
    # Calculate and return the average of the filtered row
    return(mean(filtered_row))
  })
  
  return(row_averages)
}

# Calculate the averages for each row, skipping 1's
Mean_Jaccard <- average_skipping_ones(jaccard_df)

#construct data matrix
Chemical.Indicies <- data.frame(Species = Chem[, c(1:2)], Jaccard = Mean_Jaccard, 
                                Shannon = Shannon, Inv_Simpson = Inv_Simpson,
                                Total_Metabolites = Metabolites, Total_Absorbance = Total_Absorbance)

write.csv(Chemical.Indicies, "File Name_ChemicalDiversity.csv")


#generate min-max data set for use after classification
Chem_Class <- Chem_Clean
Chem_Class <- as.data.frame(lapply(Chem_Class, as.numeric))



min_max_scale <- function(column) {
  min_val <- min(column, na.rm = TRUE)
  max_val <- max(column, na.rm = TRUE)
  scaled <- (column - min_val) / (max_val - min_val)
  return(scaled)
}

data<- min_max_scale(Chem_Class)

Chem_Class <- cbind(Chem[, 2], data)

write.csv(Chem_Class, "Rhododendron_Class.csv")

#makes assumption that all compounds in the same chemical class are attributed to a single chromophore, and all deviations are attributed to other functional groups.
# Perform GMM clustering, data input is the maximum absorbance for each peak, collected from the manual "peak picking" section of the pipeline.
genus <- "Lactuca"

AbsSpec <- read.csv(paste0(genus, "_MaxAbsorbance.csv"), header = T)

Global <- read.csv("Global_Cluster.csv", header = T)
ScaledChem <- (AbsSpec[, -c(1:2)])


ScaledChem <- apply(ScaledChem, 2, as.numeric)

Smoothed <- sgolayfilt(ScaledChem, p = 2, n = p + 3 - p%%2, m = 0, ts = 1, rowwise = TRUE)

BIC <- mclustBIC(ScaledChem, G = 1:20, prior = priorControl())


plot(BIC, what = "BIC")

#generate model
gmm_model <- Mclust(ScaledChem, x = BIC)

#visualize model results
fviz_mclust(gmm_model, what = "BIC", legend = "bottom")
fviz_mclust(gmm_model, what = "classification")
fviz_mclust(gmm_model, what = "uncertainty")

#extract cluster assignments
cluster_assignments <- predict(gmm_model)$classification

Total.Data <- cbind(AbsSpec[, 1:2], cluster_assignments)

write.csv(Total.Data, "File Name_Clusters.csv") #input clusters as a column in the MaxAbsorbance.csv file.

Model_Checking <- read.csv(paste0(genus, "_MaxAbsorbance.csv"), header = TRUE)
Model_Checking <- read.csv("Global_Cluster.csv", header = T)
#Model_Checking <- read.csv("Global_MaxAbs.csv", header = TRUE)
Model_Checking <- Model_Checking[, -c(1:2)]
Model_Checking[, "Cluster"] <- as.numeric(Model_Checking$Cluster)
Lambda <- seq(190, 900, by = 5)
get_collumn  <- "Cluster"

dev.off()

##Repeat for total number of clusters in each dataset
df_1 <- Model_Checking %>% filter(Model_Checking$Cluster == 1)
matplot(Lambda, t(df_1[, -c(1)]), type = "l", pch = 1,
        xlab = "Wavelength (nm)", ylab = "Normalized ODU",
        main = "Spectra for Cluster 1")


df_2 <- Model_Checking %>% filter(Model_Checking$Cluster == 2)

matplot(Lambda, t(df_2[, -c(1)]), type = "l", pch = 1,
        xlab = "Wavelength (nm)", ylab = "Normalized ODU",
        main = "Spectra for Cluster 2")
y <- t(df_2[, -1])


df_3 <- Model_Checking %>% filter(Model_Checking$Cluster == 3)

matplot(Lambda, t(df_3[, -c(1)]), type = "l", pch = 1,
        xlab = "Wavelength (nm)", ylab = "Normalized ODU",
        main = "Spectra for Cluster 3")

df_4 <- Model_Checking %>% filter(Model_Checking$Cluster == 4)

matplot(Lambda, t(df_4[, -c(1)]), type = "l", pch = 1,
        xlab = "Wavelength (nm)", ylab = "Normalized ODU",
        main = "Spectra for Cluster 4")
y <- t(df_4[, -1])

df_5 <- Model_Checking %>% filter(Model_Checking$Cluster == 5)

matplot(Lambda, t(df_5[, -c(1)]), type = "l", pch = 1,
        xlab = "Wavelength (nm)", ylab = "Normalized ODU",
        main = "Spectra for Cluster 4")
df_6 <-  Model_Checking %>% filter(Model_Checking$Cluster == 6)

matplot(Lambda, t(df_6[, -c(1)]), type = "l", pch = 1,
        xlab = "Wavelength (nm)", ylab = "Normalized ODU",
        main = "Spectra for Cluster 4")

df_7 <- Model_Checking %>% filter(Model_Checking$Cluster == 7)

matplot(Lambda, t(df_7[, -c(1)]), type = "l", pch = 1,
        xlab = "Wavelength (nm)", ylab = "Normalized ODU",
        main = "Spectra for Cluster 7", xlim = c(240, 500))
y <- t(df_7[, -1])


df_8 <- Model_Checking %>% filter(Model_Checking$Cluster == 8)

matplot(Lambda, t(df_8[, -c(1)]), type = "l", pch = 1,
        xlab = "Wavelength (nm)", ylab = "Normalized ODU",
        main = "Spectra for Cluster 8")
y <- t(df_8[, -1])


df_9 <- Model_Checking %>% filter(Model_Checking$Cluster == 9)

matplot(Lambda, t(df_9[, -c(1)]), type = "l", pch = 1,
        xlab = "Wavelength (nm)", ylab = "Normalized ODU",
        main = "Spectra for Cluster 4")

df_10 <- Model_Checking %>% filter(Model_Checking$Cluster == 10)

matplot(Lambda, t(df_10[-1, -c(1)]), type = "l", pch = 1,
        xlab = "Wavelength (nm)", ylab = "Normalized ODU",
        main = "Spectra for Cluster 4")

df_11 <- Model_Checking %>% filter(Model_Checking$Cluster == 11)

matplot(Lambda, t(df_11[, -c(1)]), type = "l", pch = 1,
        xlab = "Wavelength (nm)", ylab = "Normalized ODU",
        main = "Spectra for Cluster 4")

df_12 <- Model_Checking %>% filter(Model_Checking$Cluster == 12)

matplot(Lambda, t(df_12[, -c(1)]), type = "l", pch = 1,
        xlab = "Wavelength (nm)", ylab = "Normalized ODU",
        main = "Spectra for Cluster 4")

df_13 <- Model_Checking %>% filter(Model_Checking$Cluster == 13)

matplot(Lambda, t(df_13[, -c(1)]), type = "l", pch = 1,
        xlab = "Wavelength (nm)", ylab = "Normalized ODU",
        main = "Spectra for Cluster 4")

df_14 <- Model_Checking %>% filter(Model_Checking$Cluster == 14)

matplot(Lambda, t(df_14[, -c(1)]), type = "l", pch = 1,
        xlab = "Wavelength (nm)", ylab = "Normalized ODU",
        main = "Spectra for Cluster 4")

df_15 <- Model_Checking %>% filter(Model_Checking$Cluster == 15)

matplot(Lambda, t(df_15[, -c(1)]), type = "l", pch = 1,
        xlab = "Wavelength (nm)", ylab = "Normalized ODU",
        main = "Spectra for Cluster 4")

df_16 <- Model_Checking %>% filter(Model_Checking$Cluster == 16)

matplot(Lambda, t(df_16[, -c(1)]), type = "l", pch = 1,
        xlab = "Wavelength (nm)", ylab = "Normalized ODU",
        main = "Spectra for Cluster 4")

df_17 <- Model_Checking %>% filter(Model_Checking$Cluster == 17)

matplot(Lambda, t(df_17[, -c(1)]), type = "l", pch = 1,
        xlab = "Wavelength (nm)", ylab = "Normalized ODU",
        main = "Spectra for Cluster 4")

df_18 <- Model_Checking %>% filter(Model_Checking$Cluster == 18)

matplot(Lambda, t(df_18[, -c(1)]), type = "l", pch = 1,
        xlab = "Wavelength (nm)", ylab = "Normalized ODU",
        main = "Spectra for Cluster 4")

df_19 <- Model_Checking %>% filter(Model_Checking$Cluster == 19)

matplot(Lambda, t(df_19[, -c(1)]), type = "l", pch = 1,
        xlab = "Wavelength (nm)", ylab = "Normalized ODU",
        main = "Spectra for Cluster 4")

df_20 <- Model_Checking %>% filter(Model_Checking$Cluster == 20)

matplot(Lambda, t(df_20[, -c(1)]), type = "l", pch = 1,
        xlab = "Wavelength (nm)", ylab = "Normalized ODU",
        main = "Spectra for Cluster 4")

#Generate Data Sets (will need one for every cluster)
summary(gmm_model)
library(dplyr)
Lambdas <- c(seq(190, 900, by = 5))

transposed_df <- t(df_6[, -1])
all <- as.data.frame(cbind(Lambdas, transposed_df))

all <- reshape::melt(all, id.vars = "Lambdas")

#write.csv(all, "Global_Cluster9.csv")
write.csv(all, paste0(genus, "_Cluster6.csv"))


#Run Regression on Clusters, Ensure all Compounds Fit Within Each "Class"
#Combine Manually As Needed
install.packages("caret", dependencies = c("Depends", "Suggests"))
install.packages("parallelly")
library(caret)

# Load necessary libraries
library(caret)
library(ggplot2)
library(tidyverse)
library(dplyr)
library(data.table)

summary(gmm_model)

ToCluster <- read.csv("Global_ChemPCA.csv", header = TRUE)

Lambdas <- seq(190, 900, by = 5)

Cluster <- read.csv(paste0(genus, "_Cluster6.csv"), header = T)
#Cluster <- read.csv("Global_Cluster7.csv", header = TRUE)

ScaledClust <- as.data.frame(cbind(Cluster[, 2], scale(Cluster[, 4])))

colnames(ScaledClust) <- c("Lambda", "Absorbance")
ScaledClust[, "Lambda"] <- as.numeric(ScaledClust$Lambda)

# Load the dataset, use the first compound as the training dataset
Cluster_Train <- ScaledClust[1:143, ]

# Define the range of polynomial degrees to explore
degrees <- 1:25

# Initialize a vector to store the RMSE values
rmse_values <- numeric(length(degrees))

# Loop through the polynomial degrees
for (i in 1:length(degrees)) {
  # Set the polynomial degree
  degree <- degrees[i]
  
  # Create the formula for the polynomial regression
  formula <- as.formula(paste("Absorbance ~ poly(Lambda, ", degree, ")", sep = ""))
  
  # Set up cross-validation control
  train_control <- trainControl(method = "cv", number = 10) # 10-fold cross-validation
  
  # Train the model
  model <- train(formula, data = Cluster_Train, method = "lm", trControl = train_control, metric = "RMSE")
  
  # Store the RMSE value
  rmse_values[i] <- model$results$RMSE
}


# Print the RMSE values for each degree
print(rmse_values)
plot(rmse_values)

# Find the best degree
best_degree <- degrees[which.min(rmse_values)]
print(paste("Best degree:", best_degree))

ScaledClust <- data.frame(ScaledClust)

#fit model using derived polynomial degree
polynomial <- lm(Absorbance ~ poly(Lambda, best_degree), data = ScaledClust)

Lambda <- with(ScaledClust, seq(min(Lambda), max(Lambda), length.out = 143))
y <- predict(polynomial, newdata = data.frame(hp = Lambda))

Derivative_Data <- data.frame(cbind(Lambda, y))

find_local_maxima <- function(data) {
  # Initialize an empty vector to store the indices of local maxima
  local_maxima_indices <- integer(0)
  
  # Loop through the data (excluding the first and last elements)
  for (i in 2:(length(data) - 1)) {
    # Check if the current element is greater than its neighbors
    if (data[i] > data[i - 1] && data[i] > data[i + 1]) {
      # If so, store the index of the local maximum
      local_maxima_indices <- c(local_maxima_indices, i)
    }
  }
  
  # Return the indices of the local maxima
  return(local_maxima_indices)
}

Maxima <- find_local_maxima(y)
Maxima

Derivative_Data[c(Maxima), ]

#recall the gmm_model, note the numbe of compounds in each cluster
summary(gmm_model)

#plots will be made in style below. not all cluster plots will be used every time, and the pipeline will need to be re-run each time 
#before a new cluster plot can be made.
Cluster1_plot <- ggplot(data = ScaledClust, aes(x = Lambda, y = Absorbance)) +
  geom_smooth(method = "lm", formula = y ~ poly(x, best_degree),
              se = TRUE, color = "red")+
  geom_vline(xintercept = c())+ #if desired, add the maximum absorbance peaks identified by the "Derivative_Data" function
  theme_bw()+
  ggtitle("First Cluster", subtitle = "21st degree polynomial, N = 4")

print(Cluster1_plot)


library("ggpubr")

par(mfrow = c(3, 1))
print(Cluster1_plot)
print(Cluster2_plot)  
print(Cluster3_plot)

ClusterPlots <- ggarrange(Cluster1_plot, Cluster2_plot, Cluster3_plot, Cluster4_plot, 
                          Cluster5_plot, Cluster6_plot) #Cluster7_plot, Cluster8_plot, Cluster9_plot,
#Cluster10_plot, Cluster11_plot, Cluster12_plot, Cluster13_plot, Cluster14_plot,
#Cluster15_plot, Cluster16_plot, Cluster17_plot) #Cluster18_plot, Cluster19_plot,
#Cluster20_plot)

print(ClusterPlots)









