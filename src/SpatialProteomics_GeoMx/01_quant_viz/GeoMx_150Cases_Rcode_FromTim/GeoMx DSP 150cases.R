library(GeomxTools)
library(SpatialOmicsOverlay)
library(ggplot2)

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


#Give up GeomxTools.Using readxl to read Raw Data.
# 1st step_Import data
library(tidyverse)
expr <- read.csv(
  "R:/PRBLab/Shared/SYH/GrantSupport/GuoXY/GeoMxDSP_results_20260216/GeoMx Data/ExpressionMatrix_AnalysisReady.csv",
  row.names = 1,
  check.names = FALSE
)
meta <- read.csv(
  "R:/PRBLab/Shared/SYH/GrantSupport/GuoXY/GeoMxDSP_results_20260216/GeoMx Data/MetadataMatrix_AnalysisReady.csv",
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


#Normalization_Negative control normalization using IgGs
#better for GeoMx protein
#Identify controls
grep(
  "IgG",
  colnames(expr_filt),
  value = TRUE,
  ignore.case = TRUE
)


#Transform data used for visualization and spatial overlays
expr_log <- log2(expr_qc + 1)














#QC Plots
#Percent FOV counted
library(ggplot2)
ggplot(
  meta,
  aes(percent_fov_counted)
) +
geom_histogram(
  bins = 40
) +
geom_vline(
  xintercept = 75,
  colour = "red"
) +
theme_bw()

#Binding density
ggplot(
  meta,
  aes(BindingDensity)
) +
geom_histogram(
  bins = 40
) +
geom_vline(
  xintercept = c(
    0.05,
    2.25
  ),
  colour = "red"
) +
theme_bw()

#Nuclear count
ggplot(
  meta,
  aes(AOI_nuclei_count)
) +
geom_histogram(
  bins = 40
) +
geom_vline(
  xintercept = 100,
  colour = "red"
) +
theme_bw()


#Create a summary table
protein_detection <- data.frame(
  Protein = colnames(expr_qc),
  AOIs_detected = colSums(expr_qc > 5),
  Percent_AOIs =
  colSums(expr_qc > 5) /
  nrow(expr_qc) * 100
)
removed_table <-
protein_detection[
  protein_detection$Percent_AOIs < 10,
]
removed_table

####Define the 9 custom proteins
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

#verify
custom_targets %in% colnames(expr_qc) #True

#CK+ vs CK− AOIs_BoxPlot
library(ggplot2)
for(gene in custom_targets){
  p <- ggplot(
    data.frame(
      Expression = expr_qc[, gene],
      meta_qc
    ),
    aes(
      Compartment,
      Expression,
      fill = Compartment
    )
  ) +
  geom_boxplot() +
  geom_jitter(width = 0.15) +
  ggtitle(gene) +
  theme_bw()
  print(p)
}

#Wilcoxon test
ck_results <- lapply(
  custom_targets,
  function(g){
    test <- wilcox.test(
      expr_norm[,g] ~ meta_qc$Compartment
    )
    data.frame(
      Protein = g,
      Pvalue = test$p.value
    )
  }
)
ck_results <- do.call(rbind, ck_results)
ck_results$FDR <-
p.adjust(
  ck_results$Pvalue,
  method = "BH"
)
ck_results

# Export result to suy/Documents
write.csv(
  ck_results,
  file = "C:/Users/suy/Documents/CKplus_vs_CKminus_Wilcoxon.csv",
  row.names = FALSE
)


#Small Adenoma → Large Adenoma → CRC
# Create ordered factor
meta_qc$DiseaseGroup <- factor(
  meta_qc$DiseaseGroup,
  levels = c(
    "Small adenoma",
    "Large adenoma",
    "CRC"
  )
)

# Boxplots
for(gene in custom_targets){
  
  ggplot(
    data.frame(
      Expression = expr_norm[,gene],
      meta_qc
    ),
    aes(
      DiseaseGroup,
      Expression,
      fill = DiseaseGroup
    )
  ) +
  geom_boxplot() +
  theme_bw() +
  ggtitle(gene) ->
  p
  print(p)
}

#Restriction to CRC
crc_idx <- meta_qc$DiseaseGroup == "CRC"
expr_crc <- expr_norm[crc_idx, ]
meta_crc <- meta_qc[crc_idx, ]

#BoxPlot
for(gene in custom_targets){
  ggplot(
    data.frame(
      Expression =
      expr_crc[,gene],
      meta_crc
    ),
    aes(
      MS_Status,
      Expression,
      fill = MS_Status
    )
  ) +
  geom_boxplot() +
  theme_bw() +
  ggtitle(gene) ->
  p
  print(p)
}

#Statistics
msi_results <- lapply(
  custom_targets,
  function(g){
    test <- wilcox.test(
      expr_crc[,g] ~
      meta_crc$MS_Status
    )
    data.frame(
      Protein = g,
      Pvalue = test$p.value
    )
  }
)
msi_results <- do.call(
  rbind,
  msi_results
)

# Export result to suy/Documents
write.csv(
  msi_results,
  file = "C:/Users/suy/Documents/MS Status in CRC for 9 custom proteins.csv",
  row.names = FALSE
)

#Spatial-region changes
#Adenoma_Ordered regions
meta_qc$ROI_Region <- factor(
  meta_qc$ROI_Region,
  levels = c(
    "Surface",
    "Middle",
    "Bottom"
  )
)
#Check LAMC2
ggplot(
  data.frame(
    Expression =
    expr_norm[,"LAMC2"],
    meta_qc
  ),
  aes(
    ROI_Region,
    Expression
  )
) +
geom_boxplot() +
theme_bw()

###Spatial visualization
#Using ROI coordinates
ggplot(
  data.frame(
    LAMC2 =
    expr_norm[,"LAMC2"],
    meta_qc
  ),
  aes(
    ROI_X_Coordinate,
    ROI_Y_Coordinate,
    colour = LAMC2
  )
) +
geom_point(size = 5) +
coord_equal() +
scale_color_viridis_c() +
theme_bw()



###Spatial graphing with TIFF images
#Load Packages
library(EBImage)
library(terra)
library(igraph)
library(ggraph)
library(ggplot2)
library(patchwork)
library(SpatialOmicsOverlay)
library(tidyverse)

#Prepare metadata
colnames(meta_qc)
#AOI_ID Unique
#ROI_X
#ROI_Y
#Compartment
#TissueID
#DiseaseGroup
#ROI_Region


#Custom Protein Panel
targets <- c(
  "eNOS3", # eNOS3
  "LAMC2",
  "SATB2",
  "rhophilin",
  "PGDH",
  "EPCR/CD201", # EPCR/CD201
  "Thioredoxin 1", # Thioredoxin 1
  "PYGL",
  "V-ATPase G2" # modify to actual column name
)


#verify exact column names
grep(
  "eNOS3|LAMC2|SATB2|rhophilin|PGDH|EPCR/CD201|Thioredoxin 1|PYGL|V-ATPase G2",
  colnames(expr),
  value=TRUE
)

#Build SpatialOmicsOverlay object
library(SpatialOmicsOverlay)
expr_sub <- expr[, targets]
#expr_sub <- log2(expr_sub + 1)???

soo <- createSpatialOverlay(
  expression = expr_sub,
  metadata = meta,
  x_coord = "ROI_X_Coordinate",
  y_coord = "ROI_Y_Coordinate",
  sample_id = "ScanName"
)

###Step 1_Read the OME-TIFF image
library(terra)
img <- rast(
  "R:/PRBLab/Shared/SYH/GrantSupport/GuoXY/GeoMxDSP_results_20260216/GeoMx Data/TP9400.ome.tiff"
)
img
nlyr(img)


# Inspect channels:
par(mfrow=c(2,2))
for(i in 1:min(4,nlyr(img))){
  plot(
    img[[i]],
    main=paste("Channel",i)
  )
}

###Step 2: Create a display image
# For GeoMx morphology images, channel 1 is often the nuclei channel.
morph <- img[[1]]
rng <- global(
  morph,
  c("min","max"),
  na.rm=TRUE
)
morph_scaled <- (
  morph - rng[1,1]
) /
  (
    rng[2,1] - rng[1,1]
  )
plot(
  morph_scaled,
  col=gray.colors(256),
  axes=FALSE,
  legend=FALSE
)


###Step 3: Read your metadata
meta <- meta
head(
  meta[,c(
    "ROI_X_Coordinate",
    "ROI_Y_Coordinate",
    "DiseaseGroup",
    "Compartment"
  )]
)

###Step 4: Check coordinate alignment
##GeoMx often exports Y coordinates upside down relative to TIFF display
# Test both
plot(
  morph_scaled,
  col=gray.colors(256),
  axes=FALSE
)
points(
  meta$ROI_X_Coordinate,
  meta$ROI_Y_Coordinate,
  col="red",
  pch=16
)

#If AOIs don't align:
meta$Yplot <-
  max(meta$ROI_Y_Coordinate) -
  meta$ROI_Y_Coordinate
plot(
  morph_scaled,
  col=gray.colors(256),
  axes=FALSE
)
points(
  meta$ROI_X_Coordinate,
  meta$Yplot,
  col="red",
  pch=16
)


###Example for NOS3
##Assume expression matrix
  expr <- expr_norm
  
#Your rownames should match metadata rownames.
meta$eNOS3 <- log2(
  expr[rownames(meta),"eNOS3"] + 1
)

###Overlay NOS3 on tissue
library(ggplot2)
library(viridis)
ggplot(meta)+
  annotation_raster(
    as.raster(
      as.matrix(morph_scaled)
    ),
    xmin=min(meta$ROI_X_Coordinate),
    xmax=max(meta$ROI_X_Coordinate),
    ymin=min(meta$Yplot),
    ymax=max(meta$Yplot)
  )+
  geom_point(
    aes(
      ROI_X_Coordinate,
      Yplot,
      color=NOS3,
      size=NOS3
    ),
    alpha=.9
  )+
  scale_color_viridis_c()+
  theme_void()+
  ggtitle("NOS3")
##Error in library(viridis) : there is no package called ‘viridis’

#Install viridis package
install.packages("viridis")
library(viridis)

install.packages(c("viridis", "ggplot2"))

#Load
library(viridis)
library(ggplot2)

# Verify installation
installed.packages()[,"Package"] |> grep("viridis", x = _, value = TRUE)


#General function for all 9 proteins
plot_geoMx_protein <- function(
    gene,
    disease_group
){
  data_sub <- meta[
    meta$DiseaseGroup ==
      disease_group,
  ]
  data_sub$expr <-
    log2(
      expr[
        rownames(data_sub),
        gene
      ] + 1
    )
  ggplot(data_sub)+
    geom_point(
      aes(
        ROI_X_Coordinate,
        Yplot,
        color=expr,
        size=expr
      )
    )+
    scale_color_viridis_c()+
    theme_bw()+
    ggtitle(
      paste(
        gene,
        disease_group
      )
    )
}

#Generate all 27 figures

disease_groups <- c(
  "Small adenoma",
  "Large adenoma",
  "CRC"
)
for(p in proteins){
  for(g in disease_groups){
    fig <- plot_geoMx_protein(
      gene = p,
      disease_group = g
    )
    ggsave(
      paste0(
        p,"_",
        g,
        "_SpatialMap.png"
      ),
      fig,
      width=8,
      height=6,
      dpi=300
    )
  }
}


#Once coordinates are validated, build a KNN graph
library(FNN)
coords <- meta[
  ,
  c(
    "ROI_X_Coordinate",
    "Yplot"
  )
]
knn <- get.knn(
  coords,
  k=5
)


