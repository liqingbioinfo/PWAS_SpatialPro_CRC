#Step1_Import GeoMx DSP nCounter Protein Data into GeomxTools
rccFiles <- list.files(
  "R:/PRBLab/Shared/SYH/GrantSupport/GuoXY/GeoMxDSP_results_20260216/GeoMx Data/RCC_files/",
  pattern = "\\.RCC$",
  full.names = TRUE,
  ignore.case = TRUE
)
pkcFiles <- list.files(
  "R:/PRBLab/Shared/SYH/GrantSupport/GuoXY/GeoMxDSP_results_20260216/GeoMx Data/PKC_files/",
  pattern = "\\.pkc$",
  full.names = TRUE,
  ignore.case = TRUE
)
pheno <- readxl::read_xlsx("R:/PRBLab/Shared/SYH/GrantSupport/GuoXY/GeoMxDSP_results_20260216/GeoMx Data/Annotation.xlsx")


#Create NanoStringGeoMxSet
geoData <- readNanoStringGeoMxSet(
  dccFiles = rccFiles, # for protein RCC workflow
  pkcFiles = pkcFiles,
  phenoData = pheno,
  phenoDataDccColName = "AOI_ID_Name",
  analyte = "protein"
)
#Failed_Error in readNanoStringGeoMxSet(dccFiles = rccFiles, pkcFiles = pkcFiles,  : 
#Specify valid dcc files.

geoData <- suppressWarnings(
  readNanoStringGeoMxSet(
    dccFiles = rccFiles,
    pkcFiles = pkcFiles,
    phenoData = pheno
  )
)
################################################################
################################################################

#Give up GeomxTools.Using readxl to read Raw Data.
# 1st step_Import data
library(tidyverse)
expr <- read.csv(
  "R:/PRBLab/Shared/SYH/GeoMx Analysis/GeoMx Data/ExpressionMatrix_AnalysisReady.csv",
  row.names = 1,
  check.names = FALSE
)
meta <- read.csv(
  "R:/PRBLab/Shared/SYH/GeoMx Analysis/GeoMx Data/MetadataMatrix_AnalysisReady.csv",
  row.names = 1,
  check.names = FALSE
)

dim(expr) #1102  77
dim(meta) #1102  16


# Verify AOI matching
all(rownames(expr) == rownames(meta)) # TRUE


nrow(expr)
nrow(meta)

dim(expr)
head(expr[,1:5])

dim(meta)
head(meta[,1:5])

rownames(expr)[1:10]
colnames(expr)[1:10]

rownames(meta)[1:10]
colnames(meta)[1:10]


#2dn step_create a SummarizedExperiment
library(SummarizedExperiment)
se <- SummarizedExperiment(
  assays = list(
    counts = t(as.matrix(expr))
  ),
  colData = meta
)

se


#3rd step_QC
#Calculate QC metrics
library(dplyr)
meta$percent_fov_counted <-
  as.numeric(meta$FovCounted) /
  as.numeric(meta$FovCount) * 100
meta$BindingDensity <-
  as.numeric(meta$BindingDensity)
meta$AOI_nuclei_count <-
  as.numeric(meta$AOI_CellCount)
meta$AOI_surface_area <-
  as.numeric(meta$AOI_Area)

#Apply criteria
keep_aoi <-
  meta$percent_fov_counted >= 75 &
  meta$BindingDensity >= 0.05 &
  meta$BindingDensity <= 2.25 &
  meta$AOI_nuclei_count >= 100 &
  meta$AOI_surface_area >= 1000

#Filter AOIs
meta_qc <- meta[keep_aoi, ]
expr_qc <- expr[
  rownames(meta_qc),
]

#Check retained AOIs
cat(
  "AOIs before QC:",
  nrow(meta),
  "\n"
) #AOIs before QC: 1102
cat(
  "AOIs after QC:",
  nrow(meta_qc),
  "\n"
) #AOIs after QC: 1075


#Remove proteins expressed in <10% AOIs
keep_protein <-
  colSums(expr_qc > 5) >=
  (0.10 * nrow(expr_qc))
expr_filt <-
  expr_qc[, keep_protein]

#Check filtering
cat(
  "Proteins before filtering:",
  ncol(expr_qc),
  "\n"
) #Proteins before filtering: 77
cat(
  "Proteins after filtering:",
  ncol(expr_filt),
  "\n"
) #Proteins after filtering: 76

#Find retained proteins
keep_protein <-
  colSums(expr_qc > 5) >=
  (0.10 * nrow(expr_qc))

#Find removed proteins
removed_proteins <- colnames(expr_qc)[!keep_protein]
length(removed_proteins)
removed_proteins
#removed_proteins_"HYB-NEG"

#Identify retained custom targets
custom_targets <- c(
  "eNOS3",
  "LAMC2",
  "SATB2",
  "rhophilin",
  "PGDH",
  "EPCR/CD201",
  "Thioredoxin 1",
  "PYGL",
  "V-ATPase G2"
)
custom_targets[
  custom_targets %in%
    colnames(expr_filt)
]

##Normalization_Negative control normalization using IgGs
#better for GeoMx protein
grep(
  "IgG",
  colnames(expr_filt),
  value = TRUE,
  ignore.case = TRUE
)#"Rb IgG"   "Ms IgG2a" "Ms IgG1"

#Normalization with IgGs
igg_controls <- c(
  "Rb IgG",      
  "Ms IgG2a" ,        
  "Ms IgG1"
)
igg_controls %in% colnames(expr_filt) #TURE TRUE TRUE
#Calculate mean IgG background per AOI
expr_filt$IgG_mean <- rowMeans(
  expr_filt[, igg_controls],
  na.rm = TRUE
)
#Background subtraction
expr_bgsub <- expr_filt

protein_cols <- setdiff(
  colnames(expr_filt),
  igg_controls
)

expr_bgsub[, protein_cols] <-
  sweep(
    expr_filt[, protein_cols],
    1,
    expr_filt$IgG_mean,
    "-"
  )


###Use 3 hourse keepers (S6, GAPGH and Histone H3) to normalize expr-bgsub data
##dividing each AOI by the mean hk signal of that AOI
#Verify HK names
grep(
  "GAPDH|S6|Histone H3",
  colnames(expr_bgsub),
  value = TRUE,
  ignore.case = TRUE
)

hk_controls <- c(
  "GAPDH",
  "S6",
  "Histone H3"
)

#Calculate housekeeping normalization factor for each AOI
hk_mean <- rowMeans(
  expr_bgsub[, hk_controls],
  na.rm = TRUE
)
summary(hk_mean)
#Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
#13.23   446.07  1093.59  1949.22  2553.75 17029.90 

##Normalize all proteins
expr_hk_norm <- sweep(
  expr_filt,
  1,
  hk_mean,
  "/"
)*100


#Transform data used for visualization and spatial overlays
#Log Transform
expr_hk_log <- log2(expr_hk_norm + 1)


#####################
#Better option: Impute NAs instead of dropping proteins
expr_pca <- expr_hk_log

for(i in seq_len(ncol(expr_pca))){
  
  expr_pca[is.na(expr_pca[,i]), i] <-
    median(
      expr_pca[,i],
      na.rm = TRUE
    )
  
}

pca <- prcomp(
  expr_pca,
  center = TRUE,
  scale. = TRUE
)

#Build PCA plot for tumor only
pca_df <- data.frame(
  PC1 = pca$x[,1],
  PC2 = pca$x[,2]
)

pca_df <- cbind(
  pca_df,
  meta_qc
)

library(ggplot2)

ggplot(
  pca_df,
  aes(
    PC1,
    PC2,
    colour = Compartment
  )
) +
  geom_point(size = 3) +
  theme_bw()


##Exclude all control AOIs data 
#other than "Small adenoma", "Large adenoma" and "CRC" 
#in the meta_qc column from "meta_qc" data
library(dplyr)

meta_qc_filtered <- meta_qc %>%
  filter(
    DiseaseGroup %in% c(
      "Small adenoma",
      "Large adenoma",
      "CRC"
    )
  )


###Run PCA for tumors only

#match by AOI ID
#First determine whether AOI names in PCA correspond to row names of meta_qc_filtered.
nrow(pca$x)

nrow(meta_qc_filtered)

head(rownames(pca$x))
head(rownames(meta_qc_filtered))

#create meta_tem
library(dplyr)
library(tibble)

meta_tmp <- meta_qc_filtered %>%
  rownames_to_column("AOI")

#create your PCA dataframe:
pca_df <- data.frame(
  AOI = rownames(pca$x),
  PC1 = pca$x[,1],
  PC2 = pca$x[,2]
)

#Convert metadata rownames to a column
meta_tmp <- meta_qc_filtered %>%
  rownames_to_column("AOI")

#Merge safely
pca_df <- left_join(
  pca_df,
  meta_tmp,
  by = "AOI"
)
#verify
dim(pca_df)
head(pca_df)

#PCA Plot
ggplot(
  pca_df,
  aes(
    PC1,
    PC2,
    colour = Compartment
  )
) +
  geom_point(size = 3) +
  theme_bw()
###########################################################################
###########################################################################
#Input Large adenoma image into R
library(SpatialOmicsOverlay)
library(EBImage)
library(ggplot2)
library(dplyr)
library(viridisLite)
library(scales)

#Your GeoMx OME-TIFF files are 16-bit fluorescence images
#Change OME-TIFF to PNG by QuPath and read by EBImage
library(EBImage)
img <- readImage(
  "R:/PRBLab/Shared/SYH/GeoMx Analysis/01c LargeAd_TP9400.png"
)
dim(img)

exists("img")#TURE

#Display image
img_rgb <- channel(img, "rgb")
display(img_rgb)
#Successful!


##Use QuPath to get ROI coordinates of the exported region
#x=4489, y=16595, w=9070, h=8062
meta_tmp$x_png_TP9400 <-
  meta_tmp$ROI_X_Coordinate - 4489

meta_tmp$y_png_TP9400 <-
  meta_tmp$ROI_Y_Coordinate - 16595


##subset the metadata to only the AOIs that belong to the TP9400 image
unique(meta_tmp$TissueID)
#create a TP9400-only metadata object
meta_tp9400 <- meta_tmp %>%
  dplyr::filter(TissueID == "TP9400")


##Check ranges
range(meta_tp9400$x_png_TP9400, na.rm = TRUE)
range(meta_tp9400$y_png_TP9400, na.rm = TRUE)


#verify the coordinates
head(meta_tp9400[, c("x_png_TP9400", "y_png_TP9400")])

#create an overlay
library(EBImage)

img_disp <- img_rgb

for(i in 1:nrow(meta_tp9400)) {
  
  x <- round(meta_tp9400$x_png_TP9400[i])
  y <- round(meta_tp9400$y_png_TP9400[i])
  
  img_disp[
    max(1,y-20):min(nrow(img_disp),y+20),
    max(1,x-20):min(ncol(img_disp),x+20),
    1
  ] <- 1
  
  img_disp[
    max(1,y-20):min(nrow(img_disp),y+20),
    max(1,x-20):min(ncol(img_disp),x+20),
    2
  ] <- 0
  
  img_disp[
    max(1,y-20):min(nrow(img_disp),y+20),
    max(1,x-20):min(ncol(img_disp),x+20),
    3
  ] <- 0
}

display(img_disp)



##Check Plot AOI locations
meta_tp9400[,c(
  "ROI_X_Coordinate",
  "ROI_Y_Coordinate"
)]

meta_tp9400[, c(
  "AOI",
  "ROI_X_Coordinate",
  "ROI_Y_Coordinate"
)]

###Plot AOI labels
plot(
  meta_tp9400$x_png_TP9400,
  8062 - meta_tp9400$y_png_TP9400,
  pch = 19,
  col = "red",
  xlim = c(0,9070),
  ylim = c(0,8062)
)

text(
  meta_tp9400$x_png_TP9400,
  8062 - meta_tp9400$y_png_TP9400,
  labels = rownames(meta_tp9400),
  pos = 3
)

###Verify by plotting labels on the image
meta_unique <- meta_tp9400[!duplicated(
  paste(meta_tp9400$ROI_X_Coordinate,
        meta_tp9400$ROI_Y_Coordinate)
), ]

meta_unique


plot(
  meta_unique$x_png_TP9400,
  meta_unique$y_png_TP9400,
  pch = 19,
  col = "red",
  cex = 2,
  xlim = c(0,9070),
  ylim = c(8062,0)
)

text(
  meta_unique$x_png_TP9400,
  meta_unique$y_png_TP9400,
  labels = meta_unique$AOI,
  pos = 3
)


###overlay quantitative eNOS3 expression
library(png)
library(ggplot2)
library(grid)
#read image
img <- readPNG("R:/PRBLab/Shared/SYH/GeoMx Analysis/01c LargeAd_TP9400.png")

g <- rasterGrob(
  img,
  width = unit(1, "npc"),
  height = unit(1, "npc")
)
#Prepare AOI data
meta_plot <- meta_tp9400[
  !duplicated(meta_tp9400$AOI),
]
#For eNOS3
meta_plot$eNOS3 <-
  expr_hk_log[
    match(meta_plot$AOI,
          rownames(expr_hk_log)),
    "eNOS3"
  ]
#Plot
ggplot() +
  annotation_custom(
    g,
    xmin = 0,
    xmax = 9070,
    ymin = 0,
    ymax = 8062
  ) +
  geom_point(
    data = meta_plot,
    aes(
      x = x_png_TP9400,
      y = 8062 - y_png_TP9400,
      color = eNOS3
    ),
    size = 8
  ) +
  scale_color_gradientn(
    colours = c("blue","yellow","red")
  ) +
  coord_fixed(
    xlim = c(0, 9070),
    ylim = c(0, 8062),
    expand = FALSE
  ) +
  theme_void()


#########DIsplay 9 custom markers in 3 CK+ AOIs: 
########color for markers and circle size for intensity
#Keep only CK+ AOIs
meta_ck <- meta_tp9400 %>%
  dplyr::filter(Compartment == "PanCK+")
meta_ck[, c("AOI","Compartment")]

#Create long-format expression table
library(dplyr)
library(tidyr)

##extract expression for your 9 markers
custom_targets <- c(
  "eNOS3",
  "LAMC2",
  "SATB2",
  "rhophilin",
  "PGDH",
  "EPCR/CD201",
  "Thioredoxin 1",
  "PYGL",
  "V-ATPase G2"
)

expr_sub <- expr_hk_log[
  meta_ck$AOI,
  custom_targets,
  drop = FALSE
]

expr_long <- expr_sub %>%
  as.data.frame() %>%
  tibble::rownames_to_column("AOI") %>%
  pivot_longer(
    -AOI,
    names_to = "Marker",
    values_to = "Expression"
  )

plot_df <- left_join(
  expr_long,
  meta_ck[,c("AOI",
             "x_png_TP9400",
             "y_png_TP9400")],
  by = "AOI"
)
#Spread the 9 markers around each AOI
plot_df$x_plot <- plot_df$x_png_TP9400 + 500 * cos(
  match(plot_df$Marker, custom_targets) *
    2*pi/length(custom_targets)
)

plot_df$y_plot <- plot_df$y_png_TP9400 + 500 * sin(
  match(plot_df$Marker, custom_targets) *
    2*pi/length(custom_targets)
)

##
angles <- seq(
  0,
  2*pi,
  length.out = length(custom_targets) + 1
)[1:length(custom_targets)]

offset_df <- data.frame(
  Marker = custom_targets,
  
  ## increase from 180-250 to 450 pixels
  dx = 450 * cos(angles),
  
  dy = 450 * sin(angles)
)

plot_df <- left_join(
  plot_df,
  offset_df,
  by = "Marker"
)

plot_df$x_plot <- plot_df$x_png_TP9400 + plot_df$dx
plot_df$y_plot <- plot_df$y_png_TP9400 + plot_df$dy

##Plot png image
ggplot() +
  annotation_custom(
    g,
    xmin = 0,
    xmax = w,
    ymin = 0,
    ymax = h
  ) +
  
  geom_point(
    data = plot_df,
    aes(
      x = x_plot,
      y = h - y_plot,
      colour = Marker,
      size = Expression
    ),
    alpha = 0.7
  ) +
  
  scale_size(
    range = c(5, 21)
  ) +
  
  coord_fixed(
    xlim = c(0, w),
    ylim = c(0, h),
    expand = FALSE
  ) +
  
  theme_void() +
  
  theme(
    legend.position = "right"
  )

##Save high resolution image
p <- ggplot() +
  annotation_custom(
    g,
    xmin = 0,
    xmax = w,
    ymin = 0,
    ymax = h
  ) +
  
  geom_point(
    data = plot_df,
    aes(
      x = x_plot,
      y = h - y_plot,
      colour = Marker,
      size = Expression
    ),
    alpha = 0.7
  ) +
  
  scale_size(
    range = c(5, 21)
  ) +
  
  coord_fixed(
    xlim = c(0, w),
    ylim = c(0, h),
    expand = FALSE
  ) +
  
  theme_void() +
  
  theme(
    legend.position = "right"
  )

p

ggsave(
  "TP9400_9protein_CKpos.png",
  width = 16,
  height = 14,
  units = "in",
  dpi = 600
)


######################################################
#Create white ROI circles
roi_radius <- 450 # adjust to match QuPath ROI size

p <- ggplot() +
  
  annotation_custom(
    g,
    xmin = 0,
    xmax = w,
    ymin = 0,
    ymax = h
  ) +
  
  ## White ROI boundary
  geom_point(
    data = meta_ck,
    aes(
      x = x_png_TP9400,
      y = h - y_png_TP9400
    ),
    shape = 21,
    size = roi_radius/6,
    stroke = 1.5,
    colour = "white",
    fill = NA
  ) +
  
  ## Protein markers
  geom_point(
    data = plot_df,
    aes(
      x = x_plot,
      y = h - y_plot,
      colour = Marker,
      size = Expression
    ),
    alpha = 0.7
  ) +
  
  scale_size(
    range = c(4, 20)
  ) +
  
  coord_fixed(
    xlim = c(0, w),
    ylim = c(0, h),
    expand = FALSE
  ) +
  
  theme_void() +
  
  theme(
    legend.position = "right",
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 14)
  )

p

#Save image
ggsave(
  "TP9400_9protein_CKpos2.png",
  plot = p,
  width = 15,
  height = 13,
  units = "in",
  dpi = 600,
  bg = "white"
)


ggsave(
  "TP9400_9protein_CKpos.tiff",
  plot = p,
  width = 15,
  height = 13,
  units = "in",
  dpi = 600,
  compression = "lzw",
  bg = "white"
)


#########DIsplay 9 custom markers in 3 CK- AOIs: 
########color for markers and circle size for intensity
#Keep only CK- AOIs
meta_ckneg <- meta_tp9400 %>%
  dplyr::filter(Compartment == "PanCK-")
meta_ckneg[, c("AOI","Compartment")]

#Create long-format expression table
library(dplyr)
library(tidyr)

##extract expression for your 9 markers
custom_targets <- c(
  "eNOS3",
  "LAMC2",
  "SATB2",
  "rhophilin",
  "PGDH",
  "EPCR/CD201",
  "Thioredoxin 1",
  "PYGL",
  "V-ATPase G2"
)

expr_sub <- expr_hk_log[
  meta_ckneg$AOI,
  custom_targets,
  drop = FALSE
]

expr_long <- expr_sub %>%
  as.data.frame() %>%
  tibble::rownames_to_column("AOI") %>%
  pivot_longer(
    -AOI,
    names_to = "Marker",
    values_to = "Expression"
  )

plot_df <- left_join(
  expr_long,
  meta_ckneg[,c("AOI",
             "x_png_TP9400",
             "y_png_TP9400")],
  by = "AOI"
)
#Spread the 9 markers around each AOI
plot_df$x_plot <- plot_df$x_png_TP9400 + 500 * cos(
  match(plot_df$Marker, custom_targets) *
    2*pi/length(custom_targets)
)

plot_df$y_plot <- plot_df$y_png_TP9400 + 500 * sin(
  match(plot_df$Marker, custom_targets) *
    2*pi/length(custom_targets)
)

##
angles <- seq(
  0,
  2*pi,
  length.out = length(custom_targets) + 1
)[1:length(custom_targets)]

offset_df <- data.frame(
  Marker = custom_targets,
  
  ## increase from 180-250 to 450 pixels
  dx = 450 * cos(angles),
  
  dy = 450 * sin(angles)
)

plot_df <- left_join(
  plot_df,
  offset_df,
  by = "Marker"
)

plot_df$x_plot <- plot_df$x_png_TP9400 + plot_df$dx
plot_df$y_plot <- plot_df$y_png_TP9400 + plot_df$dy

##Plot png image
ggplot() +
  annotation_custom(
    g,
    xmin = 0,
    xmax = w,
    ymin = 0,
    ymax = h
  ) +
  
  geom_point(
    data = plot_df,
    aes(
      x = x_plot,
      y = h - y_plot,
      colour = Marker,
      size = Expression
    ),
    alpha = 0.7
  ) +
  
  scale_size(
    range = c(5, 21)
  ) +
  
  coord_fixed(
    xlim = c(0, w),
    ylim = c(0, h),
    expand = FALSE
  ) +
  
  theme_void() +
  
  theme(
    legend.position = "right"
  )

##Save high resolution image
p <- ggplot() +
  annotation_custom(
    g,
    xmin = 0,
    xmax = w,
    ymin = 0,
    ymax = h
  ) +
  
  geom_point(
    data = plot_df,
    aes(
      x = x_plot,
      y = h - y_plot,
      colour = Marker,
      size = Expression
    ),
    alpha = 0.7
  ) +
  
  scale_size(
    range = c(5, 21)
  ) +
  
  coord_fixed(
    xlim = c(0, w),
    ylim = c(0, h),
    expand = FALSE
  ) +
  
  theme_void() +
  
  theme(
    legend.position = "right"
  )

p

ggsave(
  "TP9400_9protein_CKneg.png",
  width = 16,
  height = 14,
  units = "in",
  dpi = 600
)


######################################################
#Create white ROI circles
roi_radius <- 450 # adjust to match QuPath ROI size

p <- ggplot() +
  
  annotation_custom(
    g,
    xmin = 0,
    xmax = w,
    ymin = 0,
    ymax = h
  ) +
  
  ## White ROI boundary
  geom_point(
    data = meta_ckneg,
    aes(
      x = x_png_TP9400,
      y = h - y_png_TP9400
    ),
    shape = 21,
    size = roi_radius/6,
    stroke = 1.5,
    colour = "white",
    fill = NA
  ) +
  
  ## Protein markers
  geom_point(
    data = plot_df,
    aes(
      x = x_plot,
      y = h - y_plot,
      colour = Marker,
      size = Expression
    ),
    alpha = 0.7
  ) +
  
  scale_size(
    range = c(4, 20)
  ) +
  
  coord_fixed(
    xlim = c(0, w),
    ylim = c(0, h),
    expand = FALSE
  ) +
  
  theme_void() +
  
  theme(
    legend.position = "right",
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 14)
  )

p

#Save image
ggsave(
  "TP9400_9protein_CKneg.png",
  plot = p,
  width = 15,
  height = 13,
  units = "in",
  dpi = 600,
  bg = "white"
)


ggsave(
  "TP9400_9protein_CKneg.tiff",
  plot = p,
  width = 15,
  height = 13,
  units = "in",
  dpi = 600,
  compression = "lzw",
  bg = "white"
)

####################################################################
####################################################################
#Input Small adenoma image into R
library(SpatialOmicsOverlay)
library(EBImage)
library(ggplot2)
library(dplyr)
library(viridisLite)
library(scales)

#Your GeoMx OME-TIFF files are 16-bit fluorescence images
#Change OME-TIFF to PNG by QuPath and read by EBImage
img <- readPNG(
  "R:/PRBLab/Shared/SYH/GeoMx Analysis/02a SmallAd_NonTCPS1.png"
)

##############
crop_x <- 19255
crop_y <- 14098

x_offset <- 0
y_offset <- 0

meta_nonTCPS1$x_png_adj <-
  meta_nonTCPS1$x_png_nonTCPS1 + x_offset

meta_nonTCPS1$y_png_adj <-
  meta_nonTCPS1$y_png_nonTCPS1 + y_offset

######################

ggplot() +
  annotation_custom(
    g,
    xmin = 0,
    xmax = w,
    ymin = 0,
    ymax = h
  ) +
  geom_point(
    data = meta_nonTCPS1,
    aes(
      x = x_png_adj,
      y = y_png_adj
    ),
    colour = "red",
    size = 5
  ) +
  coord_fixed(
    xlim = c(0,w),
    ylim = c(0,h),
    expand = FALSE
  ) +
  theme_void()

####Keep only PanCK+ AOIs
meta_panck <- meta_nonTCPS1 %>%
  dplyr::filter(Compartment == "PanCK+")


##Modify these values until the AOIs sit on top of the QuPath boxes
x_offset <- 50
y_offset <- -600

meta_panck$x_png_adj <- meta_panck$x_png_nonTCPS1 + x_offset

meta_panck$y_png_adj <- meta_panck$y_png_nonTCPS1 + y_offset


##Create expression table
library(dplyr)
library(tidyr)

custom_targets <- c(
  "eNOS3",
  "LAMC2",
  "SATB2",
  "rhophilin",
  "PGDH",
  "EPCR/CD201",
  "Thioredoxin 1",
  "PYGL",
  "V-ATPase G2"
)

expr_sub <- expr_hk_log[
  meta_panck$AOI,
  custom_targets,
  drop = FALSE
]

plot_df <- expr_sub %>%
  as.data.frame() %>%
  tibble::rownames_to_column("AOI") %>%
  pivot_longer(
    -AOI,
    names_to = "Marker",
    values_to = "Expression"
  ) %>%
  left_join(
    meta_panck %>%
      dplyr::select(
        AOI,
        x_png_adj,
        y_png_adj
      ),
    by = "AOI"
  )

##Position 9 markers INSIDE each AOI rectangle
outer_markers <- custom_targets[1:5]
inner_markers <- custom_targets[6:9]

outer_r <- 120
inner_r <- 60

outer_angles <- seq(
  0,
  2*pi,
  length.out = 6
)[1:5]

inner_angles <- seq(
  0,
  2*pi,
  length.out = 5
)[1:4]

offset_df <- rbind(
  
  data.frame(
    Marker = outer_markers,
    dx = outer_r*cos(outer_angles),
    dy = outer_r*sin(outer_angles)
  ),
  
  data.frame(
    Marker = inner_markers,
    dx = inner_r*cos(inner_angles),
    dy = inner_r*sin(inner_angles)
  )
  
)

plot_df <- left_join(
  plot_df,
  offset_df,
  by = "Marker"
)

plot_df$x_plot <- plot_df$x_png_adj + plot_df$dx
plot_df$y_plot <- plot_df$y_png_adj + plot_df$dy

##Draw white AOI rectangles
rect_w <- 1700
rect_h <- 2000

rect_df <- meta_panck %>%
  mutate(
    xmin = x_png_adj - rect_w/2,
    xmax = x_png_adj + rect_w/2,
    ymin = y_png_adj - rect_h/2,
    ymax = y_png_adj + rect_h/2
  )

##plot
p <- ggplot() +
  
  annotation_custom(
    g,
    xmin = 0,
    xmax = w,
    ymin = 0,
    ymax = h
  ) +
  
  geom_rect(
    data = rect_df,
    aes(
      xmin = xmin,
      xmax = xmax,
      ymin = ymin,
      ymax = ymax
    ),
    fill = NA,
    colour = "white",
    linewidth = 1.2
  ) +
  
  geom_point(
    data = plot_df,
    aes(
      x = x_plot,
      y = y_plot,
      colour = Marker,
      size = Expression
    ),
    alpha = 0.85
  ) +
  
  scale_size(
    range = c(6,20)
  ) +
  
  coord_fixed(
    xlim = c(0,w),
    ylim = c(0,h),
    expand = FALSE
  ) +
  
  theme_void() +
  
  theme(
    legend.position = "right",
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 14)
  )

p


#####Check errors
class(g)

head(rect_df)

nrow(rect_df)

##Test image only
ggplot() +
  annotation_custom(
    g,
    xmin = 0,
    xmax = w,
    ymin = 0,
    ymax = h
  ) +
  coord_fixed(
    xlim = c(0,w),
    ylim = c(0,h)
  )


head(plot_df[,c(
  "AOI",
  "Marker",
  "Expression",
  "x_plot",
  "y_plot"
)])

head(plot_df)

sum(is.na(plot_df$x_plot))
sum(is.na(plot_df$y_plot))
sum(is.na(plot_df$Expression))


##plotting without the image
ggplot() +
  geom_rect(
    data = rect_df,
    aes(
      xmin = xmin,
      xmax = xmax,
      ymin = ymin,
      ymax = ymax
    ),
    fill = NA,
    colour = "white"
  ) +
  geom_point(
    data = plot_df,
    aes(
      x = x_plot,
      y = y_plot,
      colour = Marker,
      size = Expression
    )
  )

###########################################
##Use the image as a raster layer__more robust method
##Increase rectangle size
rect_w <- 1700
rect_h <- 2000

##Arrange 9 markers along the 4 sides
half_w <- rect_w/2
half_h <- rect_h/2

offset_df <- data.frame(
  
  Marker = custom_targets,
  
  dx = c(
    -0.60*half_w, # top left
    -0.20*half_w, # top
    0.20*half_w, # top
    0.60*half_w, # top right
    
    0.70*half_w, # right side
    
    0.40*half_w, # bottom right
    0.00*half_w, # bottom middle
    -0.40*half_w, # bottom left
    
    -0.70*half_w # left side
  ),
  
  dy = c(
    0.45*half_h, # top row
    0.45*half_h,
    0.45*half_h,
    0.45*half_h,
    
    0.05*half_h, # right side
    
    -0.35*half_h, # bottom row
    -0.35*half_h,
    -0.35*half_h,
    
    0.05*half_h # left side
  )
  
)
###regenerate coordinates:
plot_df <- plot_df %>%
  dplyr::select(-any_of(c("dx","dy","x_plot","y_plot")))

plot_df <- dplyr::left_join(
  plot_df,
  offset_df,
  by = "Marker"
)

plot_df$x_plot <- plot_df$x_png_adj + plot_df$dx
plot_df$y_plot <- plot_df$y_png_adj + plot_df$dy

##Move entire marker pattern upward
plot_df$y_plot <- plot_df$y_plot + 350

##Move entire marker pattern downward
plot_df$y_plot <- plot_df$y_plot - 350


#Plot
library(ggplot2)
library(grid)

img_grob <- rasterGrob(
  img,
  interpolate = FALSE
)

p <- ggplot() +
  
  annotation_custom(
    img_grob,
    xmin = 0,
    xmax = w,
    ymin = 0,
    ymax = h
  ) +
  
  geom_rect(
    data = rect_df,
    aes(
      xmin = xmin,
      xmax = xmax,
      ymin = ymin,
      ymax = ymax
    ),
    fill = NA,
    colour = "white",
    linewidth = 1.0
  ) +
  
  geom_point(
    data = plot_df,
    aes(
      x = x_plot,
      y = y_plot,
      colour = Marker,
      size = Expression
    ),
    alpha = 0.85
  ) +
  
  scale_size(range = c(6,20)) +
  
  coord_fixed(
    xlim = c(0,w),
    ylim = c(0,h),
    expand = FALSE
  ) +
  
  theme_void() +
  theme(
    legend.position = "right",
    plot.background = element_rect(
      fill = "white",
      colour = NA
    )
  )

print(p)

dim(img)

##Save image
library(ggplot2)

ggsave(
  filename = "SmallAd_nonTCPS1_CKpos4.png",
  plot = p,
  width = w,
  height = h,
  units = "px",
  dpi = 600,
  limitsize = FALSE,
  bg = "white"
)






########################################


#Display image
img_rgb <- channel(img, "rgb")
display(img_rgb)
#Successful!


##Use QuPath to get ROI coordinates of the exported region
#x=19255, y=14098, w=9200, h=10464
meta_tmp$x_png_nonTCPS1 <-
  meta_tmp$ROI_X_Coordinate - 19255

meta_tmp$y_png_nonTCPS1 <-
  10464 -
  (meta_tmp$ROI_Y_Coordinate - 14098) #Y-axis needs flipping


##subset the metadata to only the AOIs that belong to NonTCPS1 image
unique(meta_tmp$TissueID)
#create a NonTCPS1-only metadata object
meta_nonTCPS1 <- meta_tmp %>%
  dplyr::filter(TissueID == "NonTCPS1-S23-20429")


##Check ranges
range(meta_nonTCPS1$x_png_nonTCPS1, na.rm = TRUE)
range(meta_nonTCPS1$y_png_nonTCPS1, na.rm = TRUE)


#verify the coordinates
head(meta_nonTCPS1[, c("x_png_nonTCPS1", "y_png_nonTCPS1")])

#create an overlay
library(EBImage)

img_disp <- img_rgb

for(i in 1:nrow(meta_nonTCPS1)) {
  
  x <- round(meta_nonTCPS1$x_png_nonTCPS1[i])
  y <- round(meta_nonTCPS1$y_png_nonTCPS1[i])
  
  img_disp[
    max(1,y-20):min(nrow(img_disp),y+20),
    max(1,x-20):min(ncol(img_disp),x+20),
    1
  ] <- 1
  
  img_disp[
    max(1,y-20):min(nrow(img_disp),y+20),
    max(1,x-20):min(ncol(img_disp),x+20),
    2
  ] <- 0
  
  img_disp[
    max(1,y-20):min(nrow(img_disp),y+20),
    max(1,x-20):min(ncol(img_disp),x+20),
    3
  ] <- 0
}

display(img_disp)



##Check Plot AOI locations
meta_nonTCPS1[,c(
  "ROI_X_Coordinate",
  "ROI_Y_Coordinate"
)]

meta_nonTCPS1[, c(
  "AOI",
  "ROI_X_Coordinate",
  "ROI_Y_Coordinate"
)]

###overlay quantitative eNOS3 expression
library(png)
library(ggplot2)
library(grid)
#read image
img <- readPNG("R:/PRBLab/Shared/SYH/GeoMx Analysis/02a SmallAd_NonTCPS1.png")

g <- rasterGrob(
  img,
  width = unit(1, "npc"),
  height = unit(1, "npc")
)
#Prepare AOI data
meta_plot <- meta_nonTCPS1[
  !duplicated(meta_nonTCPS1$AOI),
]
#For eNOS3
meta_plot$eNOS3 <-
  expr_hk_log[
    match(meta_plot$AOI,
          rownames(expr_hk_log)),
    "eNOS3"
  ]
#Plot
ggplot() +
  annotation_custom(
    g,
    xmin = 0,
    xmax = 9200,
    ymin = 0,
    ymax = 10464
  ) +
  geom_point(
    data = meta_plot,
    aes(
      x = x_png_nonTCPS1,
      y = 8062 - y_png_nonTCPS1,
      color = eNOS3
    ),
    size = 8
  ) +
  scale_color_gradientn(
    colours = c("blue","yellow","red")
  ) +
  coord_fixed(
    xlim = c(0, 9070),
    ylim = c(0, 8062),
    expand = FALSE
  ) +
  theme_void()


#########DIsplay 9 custom markers in 3 CK+ AOIs: 
########color for markers and circle size for intensity
#Keep only CK+ AOIs
meta_ck <- meta_tp9400 %>%
  dplyr::filter(Compartment == "PanCK+")
meta_ck[, c("AOI","Compartment")]

#Create long-format expression table
library(dplyr)
library(tidyr)

##extract expression for your 9 markers
custom_targets <- c(
  "eNOS3",
  "LAMC2",
  "SATB2",
  "rhophilin",
  "PGDH",
  "EPCR/CD201",
  "Thioredoxin 1",
  "PYGL",
  "V-ATPase G2"
)

expr_sub <- expr_hk_log[
  meta_ck$AOI,
  custom_targets,
  drop = FALSE
]

expr_long <- expr_sub %>%
  as.data.frame() %>%
  tibble::rownames_to_column("AOI") %>%
  pivot_longer(
    -AOI,
    names_to = "Marker",
    values_to = "Expression"
  )

plot_df <- left_join(
  expr_long,
  meta_ck[,c("AOI",
             "x_png_TP9400",
             "y_png_TP9400")],
  by = "AOI"
)
#Spread the 9 markers around each AOI
plot_df$x_plot <- plot_df$x_png_TP9400 + 500 * cos(
  match(plot_df$Marker, custom_targets) *
    2*pi/length(custom_targets)
)

plot_df$y_plot <- plot_df$y_png_TP9400 + 500 * sin(
  match(plot_df$Marker, custom_targets) *
    2*pi/length(custom_targets)
)

##
angles <- seq(
  0,
  2*pi,
  length.out = length(custom_targets) + 1
)[1:length(custom_targets)]

offset_df <- data.frame(
  Marker = custom_targets,
  
  ## increase from 180-250 to 450 pixels
  dx = 450 * cos(angles),
  
  dy = 450 * sin(angles)
)

plot_df <- left_join(
  plot_df,
  offset_df,
  by = "Marker"
)

plot_df$x_plot <- plot_df$x_png_TP9400 + plot_df$dx
plot_df$y_plot <- plot_df$y_png_TP9400 + plot_df$dy

##Plot png image
ggplot() +
  annotation_custom(
    g,
    xmin = 0,
    xmax = w,
    ymin = 0,
    ymax = h
  ) +
  
  geom_point(
    data = plot_df,
    aes(
      x = x_plot,
      y = h - y_plot,
      colour = Marker,
      size = Expression
    ),
    alpha = 0.7
  ) +
  
  scale_size(
    range = c(5, 21)
  ) +
  
  coord_fixed(
    xlim = c(0, w),
    ylim = c(0, h),
    expand = FALSE
  ) +
  
  theme_void() +
  
  theme(
    legend.position = "right"
  )

##Save high resolution image
p <- ggplot() +
  annotation_custom(
    g,
    xmin = 0,
    xmax = w,
    ymin = 0,
    ymax = h
  ) +
  
  geom_point(
    data = plot_df,
    aes(
      x = x_plot,
      y = h - y_plot,
      colour = Marker,
      size = Expression
    ),
    alpha = 0.7
  ) +
  
  scale_size(
    range = c(5, 21)
  ) +
  
  coord_fixed(
    xlim = c(0, w),
    ylim = c(0, h),
    expand = FALSE
  ) +
  
  theme_void() +
  
  theme(
    legend.position = "right"
  )

p

ggsave(
  "TP9400_9protein_CKpos.png",
  width = 16,
  height = 14,
  units = "in",
  dpi = 600
)


######################################################
#Create white ROI circles
roi_radius <- 450 # adjust to match QuPath ROI size

p <- ggplot() +
  
  annotation_custom(
    g,
    xmin = 0,
    xmax = w,
    ymin = 0,
    ymax = h
  ) +
  
  ## White ROI boundary
  geom_point(
    data = meta_ck,
    aes(
      x = x_png_TP9400,
      y = h - y_png_TP9400
    ),
    shape = 21,
    size = roi_radius/6,
    stroke = 1.5,
    colour = "white",
    fill = NA
  ) +
  
  ## Protein markers
  geom_point(
    data = plot_df,
    aes(
      x = x_plot,
      y = h - y_plot,
      colour = Marker,
      size = Expression
    ),
    alpha = 0.7
  ) +
  
  scale_size(
    range = c(4, 20)
  ) +
  
  coord_fixed(
    xlim = c(0, w),
    ylim = c(0, h),
    expand = FALSE
  ) +
  
  theme_void() +
  
  theme(
    legend.position = "right",
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 14)
  )

p

#Save image
ggsave(
  "TP9400_9protein_CKpos2.png",
  plot = p,
  width = 15,
  height = 13,
  units = "in",
  dpi = 600,
  bg = "white"
)


ggsave(
  "TP9400_9protein_CKpos.tiff",
  plot = p,
  width = 15,
  height = 13,
  units = "in",
  dpi = 600,
  compression = "lzw",
  bg = "white"
)


#########DIsplay 9 custom markers in 3 CK- AOIs: 
########color for markers and circle size for intensity
#Keep only CK- AOIs
meta_ckneg <- meta_tp9400 %>%
  dplyr::filter(Compartment == "PanCK-")
meta_ckneg[, c("AOI","Compartment")]

#Create long-format expression table
library(dplyr)
library(tidyr)

##extract expression for your 9 markers
custom_targets <- c(
  "eNOS3",
  "LAMC2",
  "SATB2",
  "rhophilin",
  "PGDH",
  "EPCR/CD201",
  "Thioredoxin 1",
  "PYGL",
  "V-ATPase G2"
)

expr_sub <- expr_hk_log[
  meta_ckneg$AOI,
  custom_targets,
  drop = FALSE
]

expr_long <- expr_sub %>%
  as.data.frame() %>%
  tibble::rownames_to_column("AOI") %>%
  pivot_longer(
    -AOI,
    names_to = "Marker",
    values_to = "Expression"
  )

plot_df <- left_join(
  expr_long,
  meta_ckneg[,c("AOI",
                "x_png_TP9400",
                "y_png_TP9400")],
  by = "AOI"
)
#Spread the 9 markers around each AOI
plot_df$x_plot <- plot_df$x_png_TP9400 + 500 * cos(
  match(plot_df$Marker, custom_targets) *
    2*pi/length(custom_targets)
)

plot_df$y_plot <- plot_df$y_png_TP9400 + 500 * sin(
  match(plot_df$Marker, custom_targets) *
    2*pi/length(custom_targets)
)

##
angles <- seq(
  0,
  2*pi,
  length.out = length(custom_targets) + 1
)[1:length(custom_targets)]

offset_df <- data.frame(
  Marker = custom_targets,
  
  ## increase from 180-250 to 450 pixels
  dx = 450 * cos(angles),
  
  dy = 450 * sin(angles)
)

plot_df <- left_join(
  plot_df,
  offset_df,
  by = "Marker"
)

plot_df$x_plot <- plot_df$x_png_TP9400 + plot_df$dx
plot_df$y_plot <- plot_df$y_png_TP9400 + plot_df$dy

##Plot png image
ggplot() +
  annotation_custom(
    g,
    xmin = 0,
    xmax = w,
    ymin = 0,
    ymax = h
  ) +
  
  geom_point(
    data = plot_df,
    aes(
      x = x_plot,
      y = h - y_plot,
      colour = Marker,
      size = Expression
    ),
    alpha = 0.7
  ) +
  
  scale_size(
    range = c(5, 21)
  ) +
  
  coord_fixed(
    xlim = c(0, w),
    ylim = c(0, h),
    expand = FALSE
  ) +
  
  theme_void() +
  
  theme(
    legend.position = "right"
  )

##Save high resolution image
p <- ggplot() +
  annotation_custom(
    g,
    xmin = 0,
    xmax = w,
    ymin = 0,
    ymax = h
  ) +
  
  geom_point(
    data = plot_df,
    aes(
      x = x_plot,
      y = h - y_plot,
      colour = Marker,
      size = Expression
    ),
    alpha = 0.7
  ) +
  
  scale_size(
    range = c(5, 21)
  ) +
  
  coord_fixed(
    xlim = c(0, w),
    ylim = c(0, h),
    expand = FALSE
  ) +
  
  theme_void() +
  
  theme(
    legend.position = "right"
  )

p

ggsave(
  "TP9400_9protein_CKneg.png",
  width = 16,
  height = 14,
  units = "in",
  dpi = 600
)


######################################################
#Create white ROI circles
roi_radius <- 450 # adjust to match QuPath ROI size

p <- ggplot() +
  
  annotation_custom(
    g,
    xmin = 0,
    xmax = w,
    ymin = 0,
    ymax = h
  ) +
  
  ## White ROI boundary
  geom_point(
    data = meta_ckneg,
    aes(
      x = x_png_TP9400,
      y = h - y_png_TP9400
    ),
    shape = 21,
    size = roi_radius/6,
    stroke = 1.5,
    colour = "white",
    fill = NA
  ) +
  
  ## Protein markers
  geom_point(
    data = plot_df,
    aes(
      x = x_plot,
      y = h - y_plot,
      colour = Marker,
      size = Expression
    ),
    alpha = 0.7
  ) +
  
  scale_size(
    range = c(4, 20)
  ) +
  
  coord_fixed(
    xlim = c(0, w),
    ylim = c(0, h),
    expand = FALSE
  ) +
  
  theme_void() +
  
  theme(
    legend.position = "right",
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 14)
  )

p

#Save image
ggsave(
  "TP9400_9protein_CKneg.png",
  plot = p,
  width = 15,
  height = 13,
  units = "in",
  dpi = 600,
  bg = "white"
)


ggsave(
  "TP9400_9protein_CKneg.tiff",
  plot = p,
  width = 15,
  height = 13,
  units = "in",
  dpi = 600,
  compression = "lzw",
  bg = "white"
)

####################################################################
#####################################################################
# 9 markers
n <- length(custom_targets)

# first 5 markers on outer ring
outer_markers <- custom_targets[1:5]

# next 4 markers on inner ring
inner_markers <- custom_targets[6:9]

outer_r <- 320
inner_r <- 120

outer_angles <- seq(0, 2*pi, length.out = 6)[1:5]
inner_angles <- seq(0, 2*pi, length.out = 5)[1:4]

offset_df <- rbind(
  
  data.frame(
    Marker = outer_markers,
    dx = outer_r * cos(outer_angles),
    dy = outer_r * sin(outer_angles)
  ),
  
  data.frame(
    Marker = inner_markers,
    dx = inner_r * cos(inner_angles),
    dy = inner_r * sin(inner_angles)
  )
  
)

#Check the layout by plotting just the circles without the image
ggplot(plot_df,
       aes(x_plot,
           y_plot,
           colour = Marker,
           size = Expression)) +
  geom_point()



##Now remove the old offset columns and join the new ones
plot_df <- plot_df[, !names(plot_df) %in%
                     c("dx","dy","dx.x","dy.x","dx.y","dy.y",
                       "x_plot","y_plot")]

plot_df <- dplyr::left_join(
  plot_df,
  offset_df,
  by = "Marker"
)
##Then create the plotting coordinates
plot_df$x_plot <- plot_df$x_png_TP9400 + plot_df$dx

plot_df$y_plot <- plot_df$y_png_TP9400 + plot_df$dy



###Plot on PNG
library(ggplot2)
library(grid)
library(png)

img <- readPNG("R:/PRBLab/Shared/SYH/GeoMx Analysis/01c LargeAd_TP9400.png")

h <- dim(img)[1]
w <- dim(img)[2]

g <- rasterGrob(
  img,
  width = unit(1,"npc"),
  height = unit(1,"npc")
)

ggplot() +
  annotation_custom(
    g,
    xmin = 0,
    xmax = w,
    ymin = 0,
    ymax = h
  ) +
  
  geom_point(
    data = plot_df,
    aes(
      x = x_plot,
      y = h - y_plot,
      colour = Marker,
      size = Expression
    ),
    alpha = 0.9
  ) +
  
  scale_size(range = c(2, 10)) +
  
  coord_fixed(
    xlim = c(0, w),
    ylim = c(0, h),
    expand = FALSE
  ) +
  
  theme_void() +
  theme(
    legend.position = "right"
  )

#############Error:No x_plot and y_plot
names(plot_df)
colnames(plot_df)

#Quick fix
angles <- seq(
  0,
  2*pi,
  length.out = length(custom_targets)+1
)[1:length(custom_targets)]

offset_df <- data.frame(
  Marker = custom_targets,
  dx = 250*cos(angles),
  dy = 250*sin(angles)
)

plot_df <- dplyr::left_join(
  plot_df,
  offset_df,
  by = "Marker"
)

plot_df$x_plot <- plot_df$x_png_TP9400 + plot_df$dx
plot_df$y_plot <- plot_df$y_png_TP9400 + plot_df$dy
##verify
head(plot_df[,c("AOI","Marker","x_plot","y_plot")])
#yes, got x_plot and y_plot



expr <- expr_hk_log[rownames(expr_hk_log) %in%
                      meta_tp9400$AOI, "eNOS3"]

cols <- colorRampPalette(
  c("blue","yellow","red")
)(100)

idx <- cut(
  expr,
  breaks = 100,
  labels = FALSE
)

display(img_rgb)

points(
  meta_tp9400$x_png_TP9400,
  meta_tp9400$y_png_TP9400,
  pch = 16,
  cex = 4,
  col = cols[idx]
)

#If color intensity 413 not in 0:255, normalize first
img_rgb <- normalize(img_rgb)
display(img_rgb)

##Check ROI coordinates
#Typical GeoMx metadata contains:
colnames(meta_tmp)
#Comtain 22 columns

##If coordinates are stored as:
  #ROI_X_Coordinate
  #ROI_Y_Coordinate
#then create:
meta_tmp$X <- meta_tmp$ROI_X_Coordinate
meta_tmp$Y <- meta_tmp$ROI_Y_Coordinate

###Create plotting dataframe
##For one marker:
  marker <- "NOS3"

plot_df <- data.frame(
  ROI = colnames(expr_log),
  Expression = as.numeric(expr_log[marker, ])
)

plot_df <- left_join(
  meta_qc,
  plot_df,
  by = "ROI"
)

#Check X and Y
summary(meta_tmp$ROI_X_Coordinate)
summary(meta_tmp$ROI_Y_Coordinate)

summary(meta_tmp$X)
summary(meta_tmp$Y)

#Create TP9400 metadata
library(dplyr)

meta_tp9400 <- meta_tmp %>%
  filter(TissueID == "TP9400")

#Verify AOIs:
nrow(meta_tp9400)
head(meta_tp9400[,c(
  "AOI",
  "ROI_X_Coordinate",
  "ROI_Y_Coordinate"
)])

#Read image
library(png)

img <- readPNG("R:/PRBLab/Shared/SYH/GeoMx Analysis/01c LargeAd_TP9400.png")

img_width <- dim(img)[2]
img_height <- dim(img)[1]

img_width
img_height

#Define custom proteins
markers <- c(
  "eNOS3",
  "LAMC2",
  "SATB2",
  "rhophilin",
  "PGDH",
  "EPCR/CD201",
  "Thioredoxin 1",
  "PYGL",
  "V-ATPase G2"
)

#Global scaling
global_min <- min(
  expr_hk_log[,markers],
  na.rm = TRUE
)

global_max <- max(
  expr_hk_log[,markers],
  na.rm = TRUE
)

#Single protein example (LAMC2)
library(ggplot2)

plot_df <- data.frame(
  AOI = rownames(expr_hk_log),
  Expression = expr_hk_log[,"LAMC2"]
)

plot_df <- left_join(
  plot_df,
  meta_tp9400,
  by = "AOI"
)

plot_df$Y_flip <- img_height -
  plot_df$ROI_Y_Coordinate

ggplot() +
  
  annotation_raster(
    img,
    xmin = 0,
    xmax = img_width,
    ymin = 0,
    ymax = img_height
  ) +
  
  geom_point(
    data = plot_df,
    aes(
      x = ROI_X_Coordinate,
      y = Y_flip,
      colour = Expression,
      size = Expression
    ),
    alpha = 0.9
  ) +
  
  scale_colour_viridis_c(
    option = "plasma"
  ) +
  
  coord_fixed() +
  theme_void() +
  
  ggtitle("TP9400 : LAMC2")

#Check image
dim(img)
#[1] 8062 9070    3

#How many TP9400 AOIs?
meta_tp9400 <- meta_tmp %>%
  dplyr::filter(TissueID == "TP9400")

nrow(meta_tp9400)##6

#Coordinate ranges
range(meta_tp9400$ROI_X_Coordinate, na.rm=TRUE)

range(meta_tp9400$ROI_Y_Coordinate, na.rm=TRUE)

range(meta_tp9400$X, na.rm=TRUE)

range(meta_tp9400$Y, na.rm=TRUE)

#Check AOI matching
plot_df <- data.frame(
  AOI = rownames(expr_hk_log),
  Expression = expr_hk_log[,"LAMC2"]
)

plot_df <- dplyr::left_join(
  plot_df,
  meta_tp9400,
  by="AOI"
)

sum(is.na(plot_df$ROI_X_Coordinate))
nrow(plot_df)

#Check AOI column
head(rownames(expr_hk_log))

head(meta_tp9400$AOI)

####Run and past to solve th eissues
nrow(meta_tp9400)

range(meta_tp9400$ROI_X_Coordinate, na.rm=TRUE)

range(meta_tp9400$ROI_Y_Coordinate, na.rm=TRUE)

head(rownames(expr_hk_log))

head(meta_tp9400$AOI)


##Alternative plotting approach Instead of annotation_raster(),
library(grid)

g <- rasterGrob(
  img,
  interpolate = TRUE
)

ggplot() +
  annotation_custom(
    g,
    xmin = 0,
    xmax = 9070,
    ymin = 0,
    ymax = 8062
  ) +
  geom_point(
    data = plot_df,
    aes(
      ROI_X_Coordinate,
      ROI_Y_Coordinate,
      color = Expression
    ),
    size = 5
  ) +
  scale_y_reverse() +
  coord_fixed()


##For all 9 proteins
library(ggplot2)
library(dplyr)

for(protein in markers){
  
  plot_df <- data.frame(
    AOI = rownames(expr_hk_log),
    Expression = expr_hk_log[,protein]
  )
  
  plot_df <- left_join(
    plot_df,
    meta_tp9400,
    by = "AOI"
  )
  
  plot_df$Y_flip <-
    img_height - plot_df$ROI_Y_Coordinate
  
  p <- ggplot() +
    
    annotation_raster(
      img,
      xmin = 0,
      xmax = img_width,
      ymin = 0,
      ymax = img_height
    ) +
    
    geom_point(
      data = plot_df,
      aes(
        x = ROI_X_Coordinate,
        y = Y_flip,
        colour = Expression,
        size = Expression
      ),
      alpha = 0.85
    ) +
    
    scale_colour_viridis_c(
      option = "plasma",
      limits = c(global_min, global_max)
    ) +
    
    scale_size(
      range = c(3,15)
    ) +
    
    coord_fixed() +
    theme_void() +
    
    labs(
      title = paste("TP9400", protein)
    )
  
  ggsave(
    paste0(
      "TP9400_",
      gsub("[ /]", "_", protein),
      ".png"
    ),
    p,
    width = 8,
    height = 8,
    dpi = 300
  )
}





#######################################
#You can create the spatial map geometry first:
library(ggplot2)
library(ggforce)

meta_plot <- meta_qc_filtered

meta_plot$Radius <- sqrt(
  meta_plot$AOI_Area / pi
)

ggplot(meta_plot) +
  geom_circle(
    aes(
      x0 = ROI_X_Coordinate,
      y0 = ROI_Y_Coordinate,
      r = Radius/20
    ),
    alpha = 0.4
  ) +
  scale_y_reverse() +
  coord_fixed()






