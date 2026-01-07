setwd("D:/thesis_new")
getwd()
###Importing libraries:
library(ggplot2)
library(gplots)
library(reshape2)
library(plyr)
library(limma)
library(GEOquery)
library(pheatmap)
library(rgl)
library(Biobase)
library(dplyr)
library(data.table)
library(sva)
library(tidyverse)
library(RColorBrewer)
library(dendextend)
library(BiocGenerics)
library(org.Hs.eg.db)
library(Heatplus)
library(igraph)
library(BiocManager)
library(autoplotly)
library(splines)
library(plotly)
library(htmltools)
library(pdftools)

#######################_Downloading DataSets_###################################

# Data Set_1:
dataset_1 <- "GSE4797"
platform_1 <- "GPL2891"
Sys.setenv("VROOM_CONNECTION_SIZE" = 131072 * 2)
gset1 <- getGEO(dataset_1, GSEMatrix = T, AnnotGPL = T, destdir = "Data/")
if(length(gset1) > 1) {
  idx_1 <- grep(platform_1, attr(gset1, "names"))
}else{ idx_1 <- 1}

gset1 <- gset1[[idx_1]] # Platform selection
ex1 <- exprs(gset1) # Expression data extraction
ph1 <- pData(gset1) # Sample annotation information
F1 <- fData(gset1)  # Genes annotation information
max(ex1, na.rm = T)
min(ex1,na.rm = T)


#_______________________________________________________________________________

# Data Set_2:
dataset_2 <- "GSE9210"
platform_2 <- "GPL887"
gset2 <- getGEO(dataset_2, GSEMatrix = T, AnnotGPL = T, destdir = "Data/")
if(length(gset2) > 1) {
  idx_2 <- grep(platform_2, attr(gset2, "names"))
}else{ idx_2 <- 1}

gset2 <- gset2[[idx_2]]
ex2 <- exprs(gset2)
ph2 <- pData(gset2)
F2 <- fData(gset2)
max(ex2, na.rm = T)
min(ex2,na.rm = T)

#_______________________________________________________________________________

# Data Set_3:
dataset_3 <- "GSE45885"
platform_3 <- "GPL6244"
gset3 <- getGEO(dataset_3, GSEMatrix = T, AnnotGPL = T, destdir = "Data/")
if(length(gset3) > 1) {
  idx_3 <- grep(platform_3, attr(gset3, "names"))
}else{ idx_3 <- 1}

gset3 <- gset3[[idx_3]]
ex3 <- exprs(gset3)
ph3 <- pData(gset3)
F3 <- fData(gset3)
max(ex3, na.rm = T)
min(ex3,na.rm = T)

#_______________________________________________________________________________

# Data Set_4:
dataset_4 <- "GSE45887"
platform_4 <- "GPL6244"
gset4 <- getGEO(dataset_4, GSEMatrix = T, AnnotGPL = 4, destdir = "Data/")
if(length(gset4) > 1) {
  idx_4 <- grep(platform_4, attr(gset4, "names"))
}else{ idx_4 <- 1}

gset4 <- gset4[[idx_4]]
ex4 <- exprs(gset4)
ph4 <- pData(gset4)
F4 <- fData(gset4)
max(ex4, na.rm = T)
min(ex4,na.rm = T)

#_______________________________________________________________________________

# Data Set_5:
dataset_5 <- "GSE108886"
platform_5 <- "GPL10558"
gset5 <- getGEO(dataset_5, GSEMatrix = T, AnnotGPL = T, destdir = "Data/")
if(length(gset5) > 1) {
  idx_5 <- grep(platform_5, attr(gset5, "names"))
}else{ idx_5 <- 1}

gset5 <- gset5[[idx_5]]
ex5 <- exprs(gset5)
ph5 <- pData(gset5)
F5 <- fData(gset5)
max(ex5, na.rm = T)
min(ex5,na.rm = T)

#_______________________________________________________________________________

# Data Set_6:
dataset_6 <- "GSE145467"
platform_6 <- "GPL4133"
gset6 <- getGEO(dataset_6, GSEMatrix = T, AnnotGPL = T, destdir = "Data/")
if(length(gset6) > 1) {
  idx_6 <- grep(platform_6, attr(gset6, "names"))
}else{ idx_6 <- 1}

gset6 <- gset6[[idx_6]]
ex6 <- exprs(gset6)
ph6 <- pData(gset6)
F6 <- fData(gset6)
max(ex6, na.rm = T)
min(ex6,na.rm = T)

#_______________________________________________________________________________

# Data Set_7:
dataset_7 <- "GSE268452"
platform_7 <- "GPL17077"
gset7 <- getGEO(dataset_7, GSEMatrix = T, AnnotGPL = T, destdir = "Data/")
if(length(gset7) > 1) {
  idx_7 <- grep(platform_7, attr(gset7, "names"))
}else{ idx_7 <- 1}

gset7 <- gset7[[idx_7]]
ex7 <- exprs(gset7)
ph7 <- pData(gset7)
F7 <- fData(gset7)
max(ex7, na.rm = T)
min(ex7,na.rm = T)

#_______________________________________________________________________________

############ Befor Quantile_normalization ####################:

# Data set_1:
pdf("Results/boxplot1.pdf")
par(mar = c(10, 5, 5, 4))
boxplot(ex1, outline = T,las= 2 ,main="Dataset 1")
dev.off()

# Data set_2:
pdf("Results/boxplot2.pdf")
par(mar = c(10, 5, 5, 4))
boxplot(ex2, outline = T,las= 2 ,main="Dataset 2")
dev.off()

# Data set_3:
pdf("Results/boxplot3.pdf")
par(mar = c(10, 5, 5, 4))
boxplot(ex3, outline = T,las= 2 ,main="Dataset 3")
dev.off()

# Data set_4:
pdf("Results/boxplot4.pdf")
par(mar = c(10, 5, 5, 4))
boxplot(ex4, outline = T,las= 2 ,main="Dataset 4")
dev.off()

# Data set_5:
pdf("Results/boxplot5.pdf")
par(mar = c(10, 5, 5, 4))
boxplot(ex5, outline = T,las= 2 ,main="Dataset 5")
dev.off()

# Data set_6:
pdf("Results/boxplot6.pdf")
par(mar = c(10, 5, 5, 4))
boxplot(ex6, outline = T,las= 2 ,main="Dataset 6")
dev.off()

# Data set_7:
pdf("Results/boxplot7.pdf")
par(mar = c(10, 5, 5, 4))
boxplot(ex7, outline = T,las= 2 ,main="Dataset 7")
dev.off()
#_______________________________________________________________________________

# Data set_1:
pdf("Results/boxplot1_F.pdf")
par(mar = c(10, 5, 5, 4))
boxplot(ex1, outline = F,las= 2 ,main="Dataset 1")
dev.off()

# Data set_2:
pdf("Results/boxplot2_F.pdf")
par(mar = c(10, 5, 5, 4))
boxplot(ex2, outline = F,las= 2 ,main="Dataset 2")
dev.off()

# Data set_3:
pdf("Results/boxplot3_F.pdf")
par(mar = c(10, 5, 5, 4))
boxplot(ex3, outline = F,las= 2 ,main="Dataset 3")
dev.off()

# Data set_4:
pdf("Results/boxplot4_F.pdf")
par(mar = c(10, 5, 5, 4))
boxplot(ex4, outline = F,las= 2 ,main="Dataset 4")
dev.off()

# Data set_5:
pdf("Results/boxplot5_F.pdf")
par(mar = c(10, 5, 5, 4))
boxplot(ex5, outline = F,las= 2 ,main="Dataset 5")
dev.off()

# Data set_6:
pdf("Results/boxplot6_F.pdf")
par(mar = c(10, 5, 5, 4))
boxplot(ex6, outline = F,las= 2 ,main="Dataset 6")
dev.off()

# Data set_7:
pdf("Results/boxplot7_F.pdf")
par(mar = c(10, 5, 5, 4))
boxplot(ex7, outline = F,las= 2 ,main="Dataset 6")
dev.off()
#_______________________________________________________________________________

############## Quantile_normalization #######################:

# Data Set_1:
max(ex1, na.rm = T)
min(ex1 , na.rm = T)
qx_1<-(quantile(ex1, c(0.0, 0.25, 0.5, 0.75, 0.99, 1.0),
                na.rm=T))
LogC_1 <- (qx_1[5] > 100) ||
  (qx_1[6]-qx_1[1] > 50 && qx_1[2] > 0)
if (LogC_1) { ex1 <- log2((ex1 + 1)- min(ex1 , na.rm = T))
exprs(gset1) <- ex1
}
max(ex1, na.rm = T)
min(ex1 , na.rm = T)
#_______________________________________________________________________________

# Data Set_2
max(ex2, na.rm = T)
min(ex2 , na.rm = T)
qx_2 <- as.numeric(quantile(ex2, c(0., 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
LogC_2 <- (qx_2[5] > 100) ||
  (qx_2[6]-qx_2[1] > 50 && qx_2[2] > 0)
if (LogC_2) { ex2 <- log2((ex2 + 1)- min(ex2 , na.rm = T))
  exprs(gset2) <- ex2
}
max(ex2, na.rm = T)
min(ex2 , na.rm = T)
#_______________________________________________________________________________

# Data Set_3
max(ex3, na.rm = T)
min(ex3 , na.rm = T)
qx_3 <- as.numeric(quantile(ex3, c(0., 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
LogC_3 <- (qx_3[5] > 100) ||
  (qx_3[6]-qx_3[1] > 50 && qx_3[2] > 0)
if (LogC_3) { ex3 <- log2(ex3)
  exprs(gset3) <- ex3
}
max(ex3, na.rm = T)
min(ex3 , na.rm = T)
#_______________________________________________________________________________

# Data Set_4
max(ex4, na.rm = T)
min(ex4 , na.rm = T)
qx_4 <- as.numeric(quantile(ex4, c(0., 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
LogC_4 <- (qx_4[5] > 100) ||
  (qx_4[6]-qx_4[1] > 50 && qx_4[2] > 0)
if (LogC_4) { 
  ex4 <- log2(ex4 + 1)
  exprs(gset4) <- ex4
}
max(ex4, na.rm = T)
min(ex4 , na.rm = T)
#_______________________________________________________________________________

# Data Set_5
max(ex5, na.rm = T)
min(ex5 , na.rm = T)
qx_5 <- as.numeric(quantile(ex5, c(0., 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
LogC_5 <- (qx_5[5] > 100) ||
  (qx_5[6]-qx_5[1] > 50 && qx_5[2] > 0)
if (LogC_5) { 
  ex5 <- log2(ex5)
  exprs(gset5) <- ex5
}
max(ex5, na.rm = T)
min(ex5 , na.rm = T)
#_______________________________________________________________________________

# Data Set_6
max(ex6, na.rm = T)
min(ex6 , na.rm = T)
qx_6 <- as.numeric(quantile(ex6, c(0., 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
LogC_6 <- (qx_6[5] > 100) ||
  (qx_6[6]-qx_6[1] > 50 && qx_6[2] > 0)
if (LogC_6) { ex6 <- log2((ex6 + 1) - min(ex6, na.rm = T))
  exprs(gset6) <- ex6
}
max(ex6, na.rm = T)
min(ex6 , na.rm = T)
#_______________________________________________________________________________

# Data Set_7
max(ex7, na.rm = T)
min(ex7 , na.rm = T)
qx_7 <- as.numeric(quantile(ex7, c(0., 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
LogC_7 <- (qx_7[5] > 100) ||
  (qx_7[6]-qx_7[1] > 50 && qx_7[2] > 0)
if (LogC_7) { ex7 <- log2((ex7 + 1) - min(ex7, na.rm = T))
exprs(gset7) <- ex7
}
max(ex7, na.rm = T)
min(ex7 , na.rm = T)

################################################################################

### Normalization Quality Control:

# Data set_1
pdf("Results/boxplot-1 after Norm.pdf")
par(mar = c(10, 5, 5, 4))
boxplot(ex1, outline = F,las= 2 ,main="Dataset_1 after Norm")
dev.off()

# Data set_2
pdf("Results/boxplot-2 after Norm.pdf")
par(mar = c(10, 5, 5, 4))
boxplot(ex2, outline = F, las= 2, main="Dataset_2 after Norm")
dev.off()

# Data set_3
pdf("Results/boxplot-3 after Norm.pdf")
par(mar = c(10, 5, 5, 4))
boxplot(ex3, outline = F,las= 2, main="Dataset_3 after Norm")
dev.off()

# Data set_4
pdf("Results/boxplot-4 after Norm.pdf")
par(mar = c(10, 5, 5, 4))
boxplot(ex4, outline = F, las= 2, main="Dataset_4 after Norm")
dev.off()

# Data set_5
pdf("Results/boxplot-5 after Norm.pdf")
par(mar = c(10, 5, 5, 4))
boxplot(ex5, outline = F,las= 2, main="Dataset_5 after Norm")
dev.off()

# Data set_6
pdf("Results/boxplot-6 after Norm.pdf")
par(mar = c(10, 5, 5, 4))
boxplot(ex6, outline = F, las= 2, main="Dataset_6 after Norm")
dev.off()

# Data set_7
pdf("Results/boxplot-7 after Norm.pdf")
par(mar = c(10, 5, 5, 4))
boxplot(ex7, outline = F, las= 2, main="Dataset_7 after Norm")
dev.off()
#_______________________________________________________________________________

 ################ Normalization if required #######################

# Data Set_1:

ex1 <- normalizeQuantiles(ex1)
exprs(gset1) <- ex1

# Data Set_2:

ex2 <- normalizeQuantiles(ex2)
exprs(gset2) <- ex2

# Data Set_3:

ex3 <- normalizeQuantiles(ex3)
exprs(gset3) <- ex3

# Data Set_4:

ex4 <- normalizeQuantiles(ex4)
exprs(gset4) <- ex4

# Data Set_5:

ex5 <- normalizeQuantiles(ex5)
exprs(gset5) <- ex5

# Data Set_6:

ex6 <- normalizeQuantiles(ex6)
exprs(gset6) <- ex6

# Data Set_7:

ex7 <- normalizeQuantiles(ex7)
exprs(gset7) <- ex7
#_______________________________________________________________________________


       ################### After normalization ##################### 

# Data set_1
pdf("Results/boxplot1_N.pdf")
par(mar = c(10, 5, 5, 4))
boxplot(ex1, outline = F,las= 2 ,main="Dataset 1")
dev.off()

# Data set_2
pdf("Results/boxplot2_N.pdf")
par(mar = c(10, 5, 5, 4))
boxplot(ex2, outline = F, las= 2, main="Dataset 2")
dev.off()

# Data set_3
pdf("Results/boxplot3_N.pdf")
par(mar = c(10, 5, 5, 4))
boxplot(ex3, outline = F,las= 2, main="Dataset 3")
dev.off()

# Data set_4
pdf("Results/boxplot4_N.pdf")
par(mar = c(10, 5, 5, 4))
boxplot(ex4, outline = F, las= 2, main="Dataset 4")
dev.off()

# Data set_5
pdf("Results/boxplot5_N.pdf")
par(mar = c(10, 5, 5, 4))
boxplot(ex5, outline = F,las= 2, main="Dataset 5")
dev.off()

# Data set_6
pdf("Results/boxplot6_N.pdf")
par(mar = c(10, 5, 5, 4))
boxplot(ex6, outline = F, las= 2, main="Dataset 6")
dev.off()

# Data set_7
pdf("Results/boxplot6_N.pdf")
par(mar = c(10, 5, 5, 4))
boxplot(ex6, outline = F, las= 2, main="Dataset 6")
dev.off()

######################## hierarchical clustering plot ##########################

# Data Set_1:

ex1<-exprs(gset1)
range(exprs(gset1), na.rm = TRUE)
colnames(ex1)
p1<-ph1$characteristics_ch1
p1<-sub(pattern ="Patient with full testicular spermatogenesis",replacement = "control",p1)
p1<-sub(pattern ="Patient with hypospermatogenesis",replacement = "NOA",p1)
p1<-sub(pattern ="Patient with aspermatogenesis",replacement = "NOA",p1)
p1<-sub(pattern ="Patient with Sertoli-cell-only syndrom",replacement = "NOA",p1)
colnames(ex1) <- paste(colnames(ex1),p1)

p1<-data.frame(p1)
dist1 <- as.dist(1 - cor(na.omit(ex1)))
hclust1<- hclust(dist1)
dend1 <- as.dendrogram(hclust1)
pdf("Results/dend-1.pdf")
par(cex=0.30)
par(mar=c(10,4,4,2))
plot(color_branches(dend1, k=2))
title("Dataset 1 Clustering befor outlier removal",font.main=1000)
dev.off()
#_______________________________________________________________________________

# Data set_2:

ex2<-exprs(gset2)
range(exprs(gset2), na.rm = TRUE)
p2<-sub(pattern =",.*",replacement = "",ph2$title)
p2 <- gsub("-St", "", p2)
p2 <- gsub("Testis_NOA_ID", "NOA", p2)
p2 <- gsub("Testis_OA_ID", "control", p2)
p2 <- gsub(pattern = "[0-9]", replacement = "", p2)
colnames(ex2) <- paste(colnames(ex2),p2)
colnames(ex2)

p2<-data.frame(p2)
dist2 <- as.dist(1 - cor(na.omit(ex2)))
hclust2<- hclust(dist2)
dend2 <- as.dendrogram(hclust2)
pdf("Results/dend-2.pdf")
par(cex=0.65)
par(mar=c(12,4,4,2))
plot(color_branches(dend2, k=2))
title("Dataset 2 Clustering befor outlier removal",font.main=1000)
dev.off()
#_______________________________________________________________________________

# Data set_3:

ex3<-exprs(gset3)
range(exprs(gset3), na.rm = TRUE)
p3 <- sub(",.*", "", ph3$title)
p3 <- gsub("NOA_(POST|MEI|PRE|SCOS)_", "NOA", p3)
p3 <- gsub("control_", "control", p3)
p3 <- gsub("[0-9]", "", p3)
p3 <- trimws(p3)
colnames(ex3) <- paste(colnames(ex3), p3, sep = " ")

p3<-data.frame(p3)
dist3 <- as.dist(1 - cor(na.omit(ex3)))
hclust3<- hclust(dist3)
dend3 <- as.dendrogram(hclust3)
pdf("Results/dend-3.pdf")
par(cex=0.65)
par(mar=c(12,4,4,2))
plot(color_branches(dend3, k=2))
title("Dataset 3 Clustering befor outlier removal",font.main=1000)
dev.off()
#_______________________________________________________________________________

# Data set_4
ex4<-exprs(gset4)
range(exprs(gset4), na.rm = TRUE)
p4 <- ph4$title
p4 <- sub("control-.*", "control", p4)
p4 <- sub("NOA-POST-.*", "NOA", p4)
p4 <- sub("NOA-MEI-.*", "NOA", p4)
p4 <- sub("NOA-PRE-.*", "NOA", p4)
p4 <- sub("NOA-SCOS-.*", "NOA", p4)
p4 <- gsub("[^A-Za-z_]", "", p4)
colnames(ex4) <- paste(colnames(ex4),p4)

p4<-data.frame(p4)
dist4 <- as.dist(1 - cor(ex4))
hclust4<- hclust(dist4)
dend4 <- as.dendrogram(hclust4)
pdf("Results/dend-4.pdf")
par(cex=0.65)
par(mar=c(10,4,4,2))
plot(color_branches(dend4, k=2))
title("Dataset 4 Clustering befor outlier removal",font.main=1000)
dev.off()
#_______________________________________________________________________________

# Data set_5:
ex5<-exprs(gset5)
range(exprs(gset5), na.rm = TRUE)
p5 <- ph5$characteristics_ch1.2
p5<- sub("disease state: pooled control","control", p5)
p5<- sub("disease state: Non obstructive azoospermia with pre-meiotic arrest","NOA", p5)
p5<- sub("disease state: Non obstructive azoospermia with meiotic arrest","NOA", p5)
p5<- sub("disease state: Obstructive azoospermia","control", p5)
colnames(ex5)<-paste(colnames(ex5),p5)

p5<-data.frame(p5)
dist5 <- as.dist(1 - cor(na.omit(ex5)))
hclust5 <- hclust(dist5)
dend5 <- as.dendrogram(hclust5)
pdf("Results/dend-5.pdf")
par(cex=0.65)
par(mar=c(12,4,4,2))
plot(color_branches(dend5, k=2))
title("Dataset 5 Clustering befor outlier removal",font.main=1000)
dev.off()
#_______________________________________________________________________________

# Data Set_6:
ex6 <- log2((ex6 + 1) - min(ex6, na.rm = T))
range(ex6, na.rm = TRUE)
p6 <- ph6$title
p6<- sub("Testis sample with normal spermatogenesis, Sample","control", p6)
p6<- sub("Testis sample with impaired spermatogenesis, Sample","NOA", p6)
p6 <- gsub(pattern = "[0-9]", replacement = "", p6)
colnames(ex6)<-paste(colnames(ex6),p6)

p6<-data.frame(p6)
dist6 <- as.dist(1 - cor(na.omit(ex6)))
hclust6 <- hclust(dist6)
dend6 <- as.dendrogram(hclust6)
pdf("Results/dend-6.pdf")
par(cex=0.65)
par(mar=c(12,4,4,2))
plot(color_branches(dend6, k=2))
title("Dataset 6 Clustering befor outlier removal",font.main=1000)
dev.off()
#_______________________________________________________________________________


############################### Principle Component Analysis ##################

# Data set_1
max(ex1, na.rm = T)
min(ex1, na.rm = T)
pc1<- prcomp(na.omit(ex1))

# Scaling PC:
ex1scaled <- t(scale(t(ex1), scale = F))
pc1Scaled <- prcomp(na.omit(ex1scaled))
pdf("results/PCA-1.pdf")
par(mfcol=c(2,2))
plot(pc1)
plot(pc1$x[,1:2],main="before")
plot(pc1Scaled)
plot(pc1Scaled$x[,1:2],main="after")
dev.off()
#_______________________________________________________________________________

# Dataset_2
max(ex2, na.rm = T)
min(ex2, na.rm = T)
pc2<- prcomp(na.omit(ex2))

#Scaling PC:
ex2scaled <- t(scale(t(ex2), scale = F))
pc2Scaled<- prcomp(na.omit(ex2scaled))
pdf("Results/PCA-2.pdf")
par(mfcol=c(2,2))
plot(pc2)
plot(pc2$x[,1:2],main="before")
plot(pc2Scaled)
plot(pc2Scaled$x[,1:2],main="after")
dev.off()
#_______________________________________________________________________________

# Data set_3
max(ex3, na.rm = T)
min(ex3, na.rm = T)
pc3<- prcomp(na.omit(ex3))

#Scaling PC:
ex3scaled <- t(scale(t(na.omit(ex3)), scale = F))
pc3Scaled <- prcomp(ex3scaled)
pdf("Results/PCA-3.pdf")
par(mfcol=c(2,2))
plot(pc3)
plot(pc3$x[,1:2],main="before")
plot(pc3Scaled)
plot(pc3Scaled$x[,1:2],main="after")
dev.off()
#_______________________________________________________________________________

# Data set_4
max(ex4, na.rm = T)
min(ex4, na.rm = T)
pc4<- prcomp(ex4)

#Scaling PC:
ex4scaled <- t(scale(t(ex4), scale = F))
pc4Scaled <- prcomp(ex4scaled)
pdf("Results/PCA-4.pdf")
par(mfcol=c(2,2))
plot(pc4)
plot(pc4$x[,1:2],main="before")
plot(pc4Scaled)
plot(pc4Scaled$x[,1:2],main="after")
dev.off()
#_______________________________________________________________________________

#Data set_5
max(ex5, na.rm = T)
min(ex5, na.rm = T)
pc5<- prcomp(ex5)

#Scaling PC:
ex5scaled <- t(scale(t(ex5), scale = F))
pc5Scaled <- prcomp(ex5scaled)
pdf("Results/PCA-5.pdf")
par(mfcol=c(2,2))
plot(pc5)
plot(pc5$x[,1:2],main="before")
plot(pc5Scaled)
plot(pc5Scaled$x[,1:2],main="after")
dev.off()
#_______________________________________________________________________________

# Data set_6
max(ex6, na.rm = T)
min(ex6, na.rm = T)
pc6<- prcomp(ex6)

#Scaling PC:
ex6scaled <- t(scale(t(ex6), scale = F))
pc6Scaled <- prcomp(ex6scaled)
pdf("Results/PCA-6.pdf")
par(mfcol=c(2,2))
plot(pc6)
plot(pc6$x[,1:2],main="before")
plot(pc6Scaled)
plot(pc6Scaled$x[,1:2],main="after")
dev.off()
#_______________________________________________________________________________

           ############# PCA based on samples ################

# Data Set_1:

#ex1<- ex1[!duplicated(ex1),]
gr1 <- colnames(ex1)
#gr1 <- sub(pattern = "GSM", replacement = "", gr1)
#gr1 <- gsub(pattern = "[0-9]", "", gr1)
pcsample1 <- data.frame(pc1Scaled$rotation[,1:2],Group = paste(sub(".* ","",gr1)))
pdf("Results/pcsample-1.pdf")
ggplot(pcsample1,aes(PC1, PC2, color = Group))+
  geom_point(size = 2)+
  geom_text(label = paste(row.names(sub(".* ","",pcsample1)), c(1:28), sep = "_"),size = 3,nudge_y =0.01,)+
  stat_ellipse(aes(x=PC1,y=PC2,fill=factor(Group)),
               geom="polygon", level=0.95, alpha=0.2,color=NA)+
  labs(title="dataset 1, befor outlier removal")+
  theme(plot.title = element_text(hjust = 0.5))
dev.off()

# Data Set_2:

gr2 <- colnames(ex2)
#gr2 <- sub(pattern = "GSM", replacement = "", gr2)
#gr2 <- gsub(pattern = "[0-9]", "", gr2)
gr2
pcsample2 <- data.frame(pc2Scaled$rotation[,1:2],
                        Group = sub(".* ","",x = gr2))

pdf("Results/pcsample-2.pdf")
ggplot(pcsample2,aes(PC1, PC2, color = Group))+
  geom_point(size = 2)+
  geom_text(label = paste(row.names(sub(".* ","",pcsample2)), c(1:58), sep = "_"),size = 3,nudge_y =0.01,)+
  stat_ellipse(aes(x=PC1,y=PC2,fill=factor(Group)),
               geom="polygon", level=0.95, alpha=0.2,color=NA)+
  labs(title="dataset 2, befor outlier removal")+
  theme(plot.title = element_text(hjust = 0.5))
dev.off()

# Data Set_3:

gr3 <- colnames(ex3)
#gr3 <- sub(pattern = "GSM", replacement = "", gr3)
#gr3 <- gsub(pattern = "[0-9]", "", gr3)
gr3
pcsample3 <- data.frame(pc3Scaled$rotation[,1:2],
                        Group = sub(".* ","",x = gr3))
pdf("Results/pcsample-3.pdf")
ggplot(pcsample3, aes(PC1, PC2, color = Group)) +
  geom_point(size = 2) +
  geom_text(label = paste(row.names(sub(".* ","",pcsample2)),c(1:31),sep = "_"),size = 3,nudge_y =0.01) + 
  stat_ellipse(aes(x=PC1,y=PC2,fill=factor(Group)),
               geom="polygon", level=0.95, alpha=0.1,color=NA) +
  labs(title="dataset 3, befor outlier removal")+
  theme(plot.title = element_text(hjust = 0.5))
dev.off()


#DataSet_4:

gr4 <- colnames(na.omit(ex4))
#gr4 <- sub(pattern = "GSM", replacement = "", gr4)
#gr4 <- gsub(pattern = "[0-9]", "", gr4)
gr4

pcsample4 <- data.frame(pc4Scaled$rotation[,1:2],
                        Group = sub(".* ","",x = gr4))
pdf("Results/pcsample4.pdf")
ggplot(pcsample4, aes(PC1, PC2, color = Group)) +
  geom_point(size = 2) +
  geom_text(label = paste(row.names(sub(".* ","",pcsample4)), c(1:20), sep = "_"),size = 3,nudge_y =0.01) + 
  stat_ellipse(aes(x=PC1,y=PC2,fill=factor(Group)),
               geom="polygon", level=0.95, alpha=0.1,color=NA) +
  labs(title="dataset 4, befor outlier removal")+
  theme(plot.title = element_text(hjust = 0.5))
dev.off()
#_______________________________________________________________________________
# Data Sat_5:

gr5 <- colnames(ex5)
#gr5 <- sub(pattern = "GSM", replacement = "", gr5)
#gr5 <- gsub(pattern = "[0-9]", "", gr5)
pcsample5 <- data.frame(pc5Scaled$rotation[,1:2],
                        Group = sub(".* ","",x = gr5))
pdf("Results/pcsample5.pdf")
ggplot(pcsample5, aes(PC1, PC2, color = Group)) +
  geom_point(size = 2) +
  geom_text(label = paste(row.names(sub(".* ","",pcsample5)),c(1:12),sep = "_"),size = 3,nudge_y =0.01) + 
  stat_ellipse(aes(x=PC1,y=PC2,fill=factor(Group)),
               geom="polygon", level=0.95, alpha=0.1,color=NA) +
  labs(title="dataset 5, befor outlier removal")+
  theme(plot.title = element_text(hjust = 0.5))
dev.off()

#DataSet_6:

gr6 <- colnames(na.omit(ex6))
gr6 <- sub(pattern = "GSM", replacement = "", gr6)
gr6 <- gsub(pattern = "[0-9]", "", gr6)
gr6

pcsample6 <- data.frame(pc6Scaled$rotation[,1:2],
                      Group = sub(".* ","",x = gr6))
pcsample6$Group <- paste(pcsample6$Group, gr6)

pdf("Results/pcsample6.pdf")
ggplot(pcsample6, aes(PC1, PC2, color = Group)) +
  geom_point(size = 2) +
  geom_text(label = paste(row.names(sub(".* ","",pcsample6)),c(1:20),sep = "_"),size = 3,nudge_y =0.01) + 
  stat_ellipse(aes(x=PC1,y=PC2,fill=factor(Group)),
               geom="polygon", level=0.95, alpha=0.1,color=NA) +
  labs(title="dataset 6, befor outlier removal")+
  theme(plot.title = element_text(hjust = 0.5))
dev.off()

############################ outlier removal ###################################

#DataSet_1:

###PC after OR1

ex1_OR1<-ex1[,-c(17)]
which(colnames(ex1)=="")
pc1_OR1<-prcomp(na.omit(ex1_OR1))
ex1_OR1scaled<-t(scale(t(ex1_OR1),scale = F))
pc1_OR1scaled<-prcomp(na.omit(ex1_OR1scaled))
pdf("results/PCA1_OR1.pdf")
par(mfcol=c(2,2))
plot(pc1_OR1)
plot(pc1_OR1$x,main="before")
plot(pc1_OR1scaled)
plot(pc1_OR1scaled$x,main="after")
dev.off()
gr1_OR1<-gr1[-c(17)]

pcsample1_OR1 <- data.frame(pc1_OR1scaled$rotation[,1:2], 
                            Group = sub(".* ","",gr1_OR1))
pdf("Results/pcsample1_OR1.pdf")
ggplot(pcsample1_OR1, aes(PC1, PC2, color = Group)) +
  geom_point(size = 2)+
  geom_text(label = row.names(ph1)[-c(17)],size = 2,nudge_y =0.01)+ 
  stat_ellipse(aes(x=PC1,y=PC2,fill=factor(Group)),
               geom="polygon", level=0.95, alpha=0.1,color=NA)+
  labs(title="dataset 1, after outlier removal")+
  theme(plot.title = element_text(hjust = 0.5))
dev.off()

#### hclust(dataset1_OR1):
dist1_OR1 <- as.dist(1 - cor(na.omit(ex1_OR1)))
hclust1_OR1<- hclust(dist1_OR1)
dend1_OR1 <- as.dendrogram(hclust1_OR1)
pdf("Results/dend1_OR1.pdf")
par(cex=0.30)
par(mar=c(10,4,4,2))
plot(color_branches(dend1_OR1, k=2))
title("Dataset 1 Clustering after outlier removal",font.main=1000)
dev.off()

#DataSet_2:

###PC after OR1:

ex2_OR1<-ex2[,-c(57,49,36, 44)]
which(colnames(ex2)=="")
pc2_OR1<-prcomp(na.omit(ex2_OR1))
ex2_OR1scaled<-t(scale(t(ex2_OR1),scale = F))
pc2_OR1scaled<-prcomp(na.omit(ex2_OR1scaled))
pdf("results/PCA2_OR1.pdf")
par(mfcol=c(2,2))
plot(pc2_OR1)
plot(pc2_OR1$x,main="before")
plot(pc2_OR1scaled)
plot(pc2_OR1scaled$x,main="after")
dev.off()
gr2_OR1<-gr2[-c(57,49,36, 44)]

pcsample2_OR1 <- data.frame(pc2_OR1scaled$rotation[,1:2], 
                            Group = sub(".* ","",gr2_OR1))
pdf("Results/pcsample2_OR1.pdf")
ggplot(pcsample2_OR1, aes(PC1, PC2, color = Group)) +
  geom_point(size = 2)+
  geom_text(label = row.names(ph2)[-c(57,49,36, 44)],size = 2,nudge_y =0.01)+ 
  stat_ellipse(aes(x=PC1,y=PC2,fill=factor(Group)),
               geom="polygon", level=0.95, alpha=0.1,color=NA)+
  labs(title="dataset 2, after outlier removal")+
  theme(plot.title = element_text(hjust = 0.5))
dev.off()

#### hclust(dataset2_OR1):

dist2_OR1 <- as.dist(1 - cor(na.omit(ex2_OR1)))
hclust2_OR1<- hclust(dist2_OR1)
dend2_OR1 <- as.dendrogram(hclust2_OR1)
pdf("Results/dend2_OR1.pdf")
par(cex=0.30)
par(mar=c(10,4,4,2))
plot(color_branches(dend2_OR1, k=2))
title("Dataset 2 Clustering after outlier removal",font.main=1000)
dev.off()

#DataSet_3:

###PC after OR3:

ex3_OR1<-ex3[,-c(6,16,1)]
which(colnames(ex3)=="")
pc3_OR1<-prcomp(ex3_OR1)
ex3_OR1scaled<-t(scale(t(ex3_OR1),scale = F))
pc3_OR1scaled<-prcomp(ex3_OR1scaled)
pdf("results/PCA3_OR1.pdf")
par(mfcol=c(2,2))
plot(pc3_OR1)
plot(pc3_OR1$x,main="before")
plot(pc3_OR1scaled)
plot(pc3_OR1scaled$x,main="after")
dev.off()

gr3_OR1<-gr3[-c(6,16,1)]
pcsample3_OR1 <- data.frame(pc3_OR1scaled$rotation[,1:2], 
                            Group = sub(".* ","",gr3_OR1))
pdf("Results/pcsample3_OR1.pdf")
ggplot(pcsample3_OR1, aes(PC1, PC2, color = Group)) +
  geom_point(size = 2)+
  geom_text(label = row.names(ph3)[-c(6,16,1)],size = 2,nudge_y =0.01)+ 
  stat_ellipse(aes(x=PC1,y=PC2,fill=factor(Group)),
               geom="polygon", level=0.95, alpha=0.1,color=NA)+
  labs(title="dataset 3, after outlier removal")+
  theme(plot.title = element_text(hjust = 0.5))
dev.off()

#### hclust(dataset3_OR1):

dist3_OR1 <- as.dist(1 - cor(ex3_OR1))
hclust3_OR1<- hclust(dist3_OR1)
dend3_OR1 <- as.dendrogram(hclust3_OR1)
pdf("Results/dend3_OR1.pdf")
par(cex=0.30)
par(mar=c(10,4,4,2))
plot(color_branches(dend3_OR1, k=2))
title("Dataset 3 Clustering after outlier removal",font.main=1000)
dev.off()

#DataSet_4:

###PC after OR4:

ex4_OR1<-ex4[,-c(1,5,9,12)]
which(colnames(ex4)=="")
pc4_OR1<-prcomp(ex4_OR1)
ex4_OR1scaled<-t(scale(t(ex4_OR1),scale = F))
pc4_OR1scaled<-prcomp(ex4_OR1scaled)
pdf("results/PCA4_OR1.pdf")
par(mfcol=c(2,2))
plot(pc4_OR1)
plot(pc4_OR1$x,main="before")
plot(pc4_OR1scaled)
plot(pc4_OR1scaled$x,main="after")
dev.off()
gr4_OR1<-gr4[-c(1,5,9,12)]

pcsample4_OR1 <- data.frame(pc4_OR1scaled$rotation[,1:2], 
                            Group = sub(".* ","",gr4_OR1))
pdf("Results/pcsample4_OR1.pdf")
ggplot(pcsample4_OR1, aes(PC1, PC2, color = Group)) +
  geom_point(size = 2)+
  geom_text(label = row.names(ph4)[-c(1,5,9,12)],size = 2,nudge_y =0.01)+ 
  stat_ellipse(aes(x=PC1,y=PC2,fill=factor(Group)),
               geom="polygon", level=0.95, alpha=0.1,color=NA)+
  labs(title="dataset 4, after outlier removal")+
  theme(plot.title = element_text(hjust = 0.5))
dev.off()

#### hclust(dataset4_OR1):

dist4_OR1 <- as.dist(1 - cor(ex4_OR1))
hclust4_OR1<- hclust(dist4_OR1)
dend4_OR1 <- as.dendrogram(hclust4_OR1)
pdf("Results/dend4_OR1.pdf")
par(cex=0.30)
par(mar=c(10,4,4,2))
plot(color_branches(dend4_OR1, k=2))
title("Dataset 4 Clustering after outlier removal",font.main=1000)
dev.off()

#DataSet_5: it dosent have any outlier removal:
# this code is just for uniforming Data Set 5 to other Datasets.
gr5 <- colnames(na.omit(ex5))
pcsample5 <- data.frame(pc5Scaled$rotation[,1:2],
                        Group = sub(".* ","",x = gr5))
pdf("Results/pcsample5.1.pdf")
ggplot(pcsample5, aes(PC1, PC2, color = Group)) +
  geom_point(size = 2) +
  geom_text(label = paste(row.names(ph5),c(1:12),sep = "_"),size = 2,nudge_y =0.01, nudge_x = 0.04) + 
  stat_ellipse(aes(x=PC1,y=PC2,fill=factor(Group)),
               geom="polygon", level=0.95, alpha=0.1,color=NA) +
  labs(title="dataset 5, befor outlier removal")+
  theme(plot.title = element_text(hjust = 0.5))
dev.off()


#DataSet_6:


ex6_OR1<-ex6[,-c(10)]
which(colnames(ex6)=="")
pc6_OR1<-prcomp(ex6_OR1)
ex6_OR1scaled<-t(scale(t(ex6_OR1),scale = F))
pc6_OR1scaled<-prcomp(ex6_OR1scaled)
pdf("results/PCA6_OR1.pdf")
par(mfcol=c(2,2))
plot(pc6_OR1)
plot(pc6_OR1$x,main="before")
plot(pc6_OR1scaled)
plot(pc6_OR1scaled$x,main="after")
dev.off()
gr6_OR1<-gr6[-c(10)]

pcsample6_OR1 <- data.frame(pc6_OR1scaled$rotation[,1:2], 
                            Group = sub(".* ","",gr6_OR1))
pcsample6_OR1$Group <- paste(pcsample6_OR1$Group, gr6_OR1)
pdf("Results/pcsample6_OR1.pdf")
ggplot(pcsample6_OR1, aes(PC1, PC2, color = Group)) +
  geom_point(size = 2)+
  geom_text(label = row.names(ph6)[-c(10)],size = 2,nudge_y =0.01,nudge_x =0.02 )+ 
  stat_ellipse(aes(x=PC1,y=PC2,fill=factor(Group)),
               geom="polygon", level=0.95, alpha=0.1,color=NA)+
  labs(title="dataset 6, after outlier removal")+
  theme(plot.title = element_text(hjust = 0.5))
dev.off()

#### hclust(dataset6_OR1):

dist6_OR1 <- as.dist(1 - cor(ex6_OR1))
hclust6_OR1<- hclust(dist6_OR1)
dend6_OR1 <- as.dendrogram(hclust6_OR1)
pdf("Results/dend6_OR1.pdf")
par(cex=0.30)
par(mar=c(10,4,4,2))
plot(color_branches(dend6_OR1, k=2))
title("Dataset 6 Clustering after outlier removal",font.main=1000)
dev.off()



################################ Batch Effect Removal ##########################

#making sure the data has no NULL:

any(is.null(ex1_OR1))
any(is.null(ex2_OR1))
any(is.null(ex3_OR1))
any(is.null(ex4_OR1))
any(is.null(ex5))
any(is.null(ex6_OR1))

#data1[data1=="NULL"] <- 0    #if the data has null


################ Working on feature data files:

##Creating annot_number data from features data:

anot1 <- fData(gset1)
anot2 <- fData(gset2)
anot3 <- fData(gset3)
#anot3_check <- read.delim2(file = "D:\\Ph.D thesis\\Thesis\\microarray-GSE\\My_META\\GPL6244.txt",
                          #header = T, sep ="\t",skip = 12 )
anot4 <- fData(gset4)
anot5 <- fData(gset5)
anot6 <- fData(gset6)

###Getting annot_number subset including the columns that we needed:
###It is recommended that '_' is used rather than ' '.

#Dataset_1
#subset
anot1 <- subset(anot1, select = c("ID","Gene symbol","Gene ID"))
colnames(anot1)

#Removing extra signs and spaces if required:
anot1$`Gene symbol` <- sub("/.*", "", anot1$`Gene symbol`)
anot1$`Gene ID` <- sub("/.*", "", anot1$`Gene ID`)
sum(anot1=="")
anot1[anot1==""]<- NA
sum(is.na(anot1))
#anot1$`Gene ID` <- as.numeric(anot1$`Gene ID`)
anot1 <- na.omit(anot1)
colnames(anot1) <- c("ID","symbol","Entrez")

#Dataset_2
anot2 <- subset(anot2, select = c("ID","Gene symbol","Gene ID"))
colnames(anot2)

#Removing extra signs and spaces if required
anot2$`Gene symbol` <- sub("/.*", "", anot2$`Gene symbol`)
anot2$`Gene ID` <- sub("/.*", "", anot2$`Gene ID`)
#anot2$`Gene ID` <- as.numeric(anot2$`Gene ID`)
sum(anot2=="")
anot2[anot2==""]<- NA
sum(is.na(anot2))
anot2 <- na.omit(anot2)
colnames(anot2) <- c("ID","symbol","Entrez")

#Dataset_3
anot3 <- subset(anot3, select = c("ID","Gene symbol","Gene ID"))
colnames(anot3)

#Removing extra signs and spaces if required
anot3$`Gene symbol` <- sub("/.*", "", anot3$`Gene symbol`)
anot3$`Gene ID` <- sub("/.*", "", anot3$`Gene ID`)
#anot3$`Gene ID` <- as.numeric(anot3$`Gene ID`)
sum(anot3=="")
anot3[anot3==""]<- NA
sum(is.na(anot3))
anot3 <- na.omit(anot3)
colnames(anot3) <- c("ID","symbol","Entrez")

#Dataset_4
anot4 <- subset(anot4, select = c("ID","Gene symbol","Gene ID"))
colnames(anot4)

#Removing extra signs and spaces if required
anot4$`Gene symbol` <- sub("/.*", "", anot4$`Gene symbol`)
anot4$`Gene ID` <- sub("/.*", "", anot4$`Gene ID`)
#anot4$`Gene ID` <- as.numeric(anot4$`Gene ID`)
sum(anot4=="")
anot4[anot4==""]<- NA
sum(is.na(anot4))
anot4 <- na.omit(anot4)
colnames(anot4) <- c("ID","symbol","Entrez")


#Dataset5
anot5 <- subset(anot5, select = c("ID","Gene symbol","Gene ID"))
colnames(anot5)

#Removing extra signs and spaces if required
anot5$`Gene symbol` <- sub("/.*", "", anot5$`Gene symbol`)
anot5$`Gene ID` <- sub("/.*", "", anot5$`Gene ID`)
#anot5$`Gene ID` <- as.numeric(anot5$`Gene ID`)
sum(anot5=="")
anot5[anot5==""]<- NA
sum(is.na(anot5))
anot5 <- na.omit(anot5)
colnames(anot5) <- c("ID","symbol","Entrez")

#Dataset_6
anot6 <- subset(anot6, select = c("ID","Gene symbol","Gene ID"))
colnames(anot6)

#Removing extra signs and spaces if required
anot6$`Gene symbol` <- sub("/.*", "", anot6$`Gene symbol`)
anot6$`Gene ID` <- sub("/.*", "", anot6$`Gene ID`)
#anot6$`Gene ID` <- as.numeric(anot6$`Gene ID`)
sum(anot6=="")
anot6[anot6==""]<- NA
sum(is.na(anot6))
anot6 <- na.omit(anot6)
colnames(anot6) <- c("ID","symbol","Entrez")



##Getting the size of shared genes between datasets:

I12s <- intersect(anot1$symbol,anot2$symbol)
I123s <- intersect(I12s,anot3$symbol)
I1234s <- intersect(I123s,anot4$symbol)
I12345s <- intersect(I1234s,anot5$symbol)
I123456s <- intersect(I12345s,anot6$symbol)
class(I123456s)
length(I123456s)

## find the intersection across all lists:

I12E <- intersect(anot1$Entrez,anot2$Entrez)
I123E <- intersect(I12E,anot3$Entrez)
I1234E <- intersect(I123E,anot4$Entrez)
I12345E <- intersect(I1234E,anot5$Entrez)
I123456E <- intersect(I12345E,anot6$Entrez)
length(I123456E)

###Converting Expression matrix of datasets to dataframe:

ex1_OR1df <- as.data.frame(ex1_OR1)
ex2_OR1df <- as.data.frame(ex2_OR1)
ex3_OR1df <- as.data.frame(ex3_OR1)
ex4_OR1df <- as.data.frame(ex4_OR1)
ex5df <- as.data.frame(ex5)
ex6_OR1df <- as.data.frame(ex6_OR1)

###Adding ID_REF column to Expression matrices if don't have it:

ex1_OR1df$ID <- row.names(ex1_OR1df)
ex2_OR1df$ID <- row.names(ex2_OR1df)
ex3_OR1df$ID <- row.names(ex3_OR1df)
ex4_OR1df$ID <- row.names(ex4_OR1df)
ex5df$ID <- row.names(ex5df)
ex6_OR1df$ID <- row.names(ex6_OR1df)

###Getting Gene ID or Entrez information from annot_number data according ID_REF##
###And adding Gene Id or Entrez in a column to Expression matrices according to ID_REF:

ex1_OR1df$symbol <- anot1[as.character(ex1_OR1df$ID),"symbol"]
ex2_OR1df$symbol <- anot2[as.character(ex2_OR1df$ID),"symbol"]
ex3_OR1df$symbol <- anot3[as.character(ex3_OR1df$ID),"symbol"]
ex4_OR1df$symbol <- anot4[as.character(ex4_OR1df$ID),"symbol"]
ex5df$symbol <- anot5[as.character(ex5df$ID),"symbol"]
ex6_OR1df$symbol <- anot6[as.character(ex6_OR1df$ID),"symbol"]

### NA removal from Expression matrices:

ex1_OR1df <- na.omit(ex1_OR1df)
ex2_OR1df <- na.omit(ex2_OR1df)
ex3_OR1df <- na.omit(ex3_OR1df)
ex4_OR1df <- na.omit(ex4_OR1df)
ex5df <- na.omit(ex5df)
ex6_OR1df <- na.omit(ex6_OR1df)

ex1_OR1df$symbol 
ex2_OR1df$symbol 
ex3_OR1df$symbol 
ex4_OR1df$symbol 
ex5df$symbol 
ex6_OR1df$symbol



### Removing ID column from Expression matrices:

ex1_OR1df <- ex1_OR1df[,-(ncol(ex1_OR1df)-1)]
ex2_OR1df <- ex2_OR1df[,-(ncol(ex2_OR1df)-1)]
ex3_OR1df <- ex3_OR1df[,-(ncol(ex3_OR1df)-1)]
ex4_OR1df <- ex4_OR1df[,-(ncol(ex4_OR1df)-1)]
ex5df <- ex5df[,-(ncol(ex5df)-1)]
ex6_OR1df <- ex6_OR1df[,-(ncol(ex6_OR1df)-1)]

head(ex1_OR1df)
head(ex2_OR1df)
head(ex3_OR1df)
head(ex4_OR1df)
head(ex5df)
head(ex6_OR1df)

###Incorporating rows with the same Gene_ID or symbol by getting mean:
###the first column would be symbol now:

ex1_OR1df <- aggregate(x = ex1_OR1df,
                       by= list(ex1_OR1df$symbol),
                       FUN="mean")
ex1_OR1df$symbol <- ex1_OR1df[,1]
ex1_OR1df <-ex1_OR1df[,-c(1)]


ex2_OR1df <- aggregate(x = ex2_OR1df,
                   by= list(ex2_OR1df$symbol),
                   FUN="mean")
ex2_OR1df$symbol <-ex2_OR1df[,1]
ex2_OR1df <-ex2_OR1df[,-c(1)]

ex3_OR1df <- aggregate(x = ex3_OR1df,
                   by= list(ex3_OR1df$symbol),
                   FUN="mean")
ex3_OR1df$symbol <-ex3_OR1df[,1]
ex3_OR1df <-ex3_OR1df[,-c(1)]

ex4_OR1df <- aggregate(x = ex4_OR1df,
                       by= list(ex4_OR1df$symbol),
                       FUN="mean")
ex4_OR1df$symbol <-ex4_OR1df[,1]
ex4_OR1df <-ex4_OR1df[,-c(1)]

ex5df <- aggregate(x = ex5df,
                   by= list(ex5df$symbol),
                   FUN="mean")
ex5df$symbol <-ex5df[,1]
ex5df <-ex5df[,-c(1)]

ex6_OR1df <- aggregate(x = ex6_OR1df,
                     by= list(ex6_OR1df$symbol),
                     FUN="mean")
ex6_OR1df$symbol <-ex6_OR1df[,1]
ex6_OR1df <-ex6_OR1df[,-c(1)]


###Combining Expression matrices and creating "all" matrix:

merge12 <- merge(ex1_OR1df,ex2_OR1df,by= "symbol")
merge123 <- merge(merge12,ex3_OR1df,by= "symbol")
merge1234 <- merge(merge123,ex4_OR1df,by= "symbol")
merge12345 <- merge(merge1234,ex5df,by="symbol")
merge123456 <- merge(merge12345,ex6_OR1df,by="symbol")

###Naming "all" matrix rows based on symbol or Gene_ID:
###And removing symbol or Gene_ID column from "all" matrix:

rownames(merge123456) <- merge123456$symbol
merge123456 <- subset(merge123456,select=-symbol)

###Normalization quality control before batch effect removal:

pdf("Results/boxplot_merge123456.pdf")
par(las=3)
par(cex=0.5)
par(mar=c(14,1,1,1))
boxplot(merge123456,outline=F,
        main="datasets after merge, befor batch effect removal")
dev.off()


###determining the samples of different datasets as different batches in combined matrix:

batch <- factor(c(rep(1,ncol(ex1_OR1df)-1),
                  rep(2,ncol(ex2_OR1df)-1),
                  rep(3,ncol(ex3_OR1df)-1),
                  rep(4,ncol(ex4_OR1df)-1),
                  rep(5,ncol(ex5df)-1),
                  rep(6,ncol(ex6_OR1df)-1)))

length(batch)
###creating a group for "all" matrix:

grp_123456  <- factor(c(sub(".* ","",gr1_OR1),
                            sub(".* ","",gr2_OR1),
                            sub(".* ","",gr3_OR1),
                            sub(".* ","",gr4_OR1),
                            sub(".* ","",gr5),
                            sub(".* ","",gr6_OR1)))
                          
length(grp_123456)
levels(grp_123456)                  

###Principle Component Analysis after combining Expression matrices and before Batch Effect removal:
merge123456_scaled <- t(scale(t(merge123456),scale = F))
pc_merge123456_scaled <- prcomp(na.omit(merge123456_scaled))
pcr_merge123456_scaled <- data.frame(pc_merge123456_scaled$rotation[,1:3],
                                         batch,grp_123456)
nrow(pc_merge123456_scaled$rotation)
length(batch)
length(grp_123456)
pdf("Results/pcmerge123456_before_batchremoval.pdf")
ggplot(pcr_merge123456_scaled,
       aes(PC1,PC2, color=batch,shape=grp_123456)) +
  
  scale_shape_manual(values=c(0,1,2,3,4,5,6,7,8,9,10,11,12)) +
  geom_point(size=2)+
  geom_text(label = sub(" .*","",colnames(merge123456)),size = 1) +
  stat_ellipse(aes(x=PC1,y=PC2,fill=factor(batch)),
               geom="polygon", level=0.95, alpha=0.3,color=NA) +
  labs(title="PCA plot befor batch effect removal")+
  theme(plot.title = element_text(hjust = 0.5))
dev.off()

###Batch Effect removal:

library(sva)
library(limma)


sv123456 <- ComBat(merge123456,batch = batch) #NA interfere with SVA
lim123456 <- removeBatchEffect(merge123456,batch = batch)
ComBat(merge123456, batch, mod=NULL, par.prior = TRUE, prior.plots = FALSE)

###Normalization quality control after Batch Effect removal

pdf("Results/boxplot_sva123456.pdf")
par(las=3)
par(cex.axis=0.25)
boxplot(lim123456,outline=F,
        main="merge123456, batch removal with SVA")
dev.off()

pdf("Results/boxplot_lim123456.pdf")
par(las=3)
par(cex.axis=0.25)
boxplot(lim123456,outline=F,
        main="merge123456, batch removal with limma")
dev.off()


###Principle Component Analysis after Batch Effect removal:
#PC of limma:

pc_lim123456<-prcomp(na.omit(lim123456))
lim123456scaled <- t(scale(t(lim123456),scale = F))
pc_lim123456scaled <- prcomp(na.omit(lim123456scaled))

pdf("Results/PCAlim123456.pdf")
par(mfcol=c(2,2))
plot(pc_lim123456)
plot(pc_lim123456$x,main="before")
plot(pc_lim123456scaled)
plot(pc_lim123456scaled$x,main="after")
dev.off()


pcrlim123456<- data.frame(pc_lim123456scaled$rotation[,1:3],batch,grp_123456)
pdf("Results/pclim123456.pdf")
ggplot(pcrlim123456,aes(PC1,PC2,color=batch),shape=grp_123456) +
  scale_shape_manual(values=c(0,1,2,3,4,7,8,9,10,11,12))+
  geom_text(label = sub(" .*","",colnames(merge123456)),size = 1)+
  stat_ellipse(aes(x=PC1,y=PC2,fill=factor(batch)),
               geom="polygon", level=0.95, alpha=0.3,color=NA)+
  geom_point(size=1)+
  labs(title="PCA after limma removal")+
  theme(plot.title = element_text(hjust = 0.5))
dev.off()

###Differential Expression Analysis of lim123456:
levels(grp_123456)
levels(grp_123456) <- make.names(levels(grp_123456))
lim123456 <- as.data.frame(t(lim123456))
lim123456$description <- grp_123456
design_lim <- model.matrix(~description + 0, lim123456)
colnames(design_lim) <- levels(grp_123456)
lim123456 <- lim123456[,-ncol(lim123456)]
lim123456 <- as.data.frame(t(lim123456))
colnames(lim123456) <- grp_123456
lim123456<-as.data.frame(lim123456)
lmfit <- lmFit(lim123456, design_lim)
contrast_POSTvsCo <- makeContrasts(PvsC=NOA_POST - control, levels=design_lim)
fit <- contrasts.fit(lmfit, contrast_POSTvsCo)
fit2 <- eBayes(fit,0.01)
tT_PvsC <- topTable(fit2, adjust="fdr", sort.by="B", number=Inf)
fit2 <- eBayes(fit,0.01)

tT_PvsC_meaningfull<-subset(x=tT_PvsC,subset=adj.P.Val<0.05)
rownames(tT_PvsC)

#tT_PvsC_meaningfull$Symbol <- getSYMBOL(x=row.names(tT_PvsC_meaningfull), data = "org.Hs.eg.db")
#tT_PvsC$Symbol <- getSYMBOL(x=row.names(tT_PvsC), data = "org.Hs.eg.db")

write.table(tT_PvsC, "Results/PvsC123456.txt", row.names=T, col.names = T, sep="\t", quote = F)
write.table(tT_PvsC_meaningfull, "Results/PvsC-meaningfull123456.txt", row.names=T,sep="\t", quote(FALSE))

