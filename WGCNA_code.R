#R.version
#install.packages("BiocManager")
#BiocManager::install("WGCNA")
#library(WGCNA)
#library(AnnotationDbi)
#library(impute)
#library(preprocessCore)
#library(Hmisc)
#library(foreach)
#library(doParallel)
#library(fastcluster)
#library(dynamicTreeCut)
#library(survival)
#library(reshape2)
#library(openxlsx)
#library(readr)
#library(dplyr)


setwd("C:")

load(" .RData");
#save.image(".RData");

library(WGCNA);
 

#=======================

# The following setting is important, do not omit.
options(stringsAsFactors = FALSE)
femData = read.csv("65up_female_experission.csv")


# Take a quick look at what is in the data set:
head(femData)   
names(femData)  
dim(femData)    

datExpr0 = as.data.frame(t(femData[, -c(1:1)]));
names(datExpr0) = femData[, 1]                  
rownames(datExpr0) = names(femData)[-c(1:1)];   
head(datExpr0)
dim(datExpr0)


gsg = goodSamplesGenes(datExpr0, verbose = 3)
gsg$allOK;

if (!gsg$allOK)
{
  # Optionally, print the gene and sample names that were removed:
  if (sum(!gsg$goodGenes)>0)
    printFlush(paste("Removing genes:", paste(names(datExpr0)[!gsg$goodGenes], collapse = ", ")));
  if (sum(!gsg$goodSamples)>0)
    printFlush(paste("Removing samples:", paste(rownames(datExpr0)[!gsg$goodSamples], collapse = ", ")));
  # Remove the offending genes and samples from the data:
 
  datExpr0 = datExpr0[gsg$goodSamples, gsg$goodGenes]
}

# hclusts
sampleTree = hclust(dist(datExpr0), method = "average");



# Plot the sample tree: Open a graphic output window of size 12 by 9 inches
# The user should change the dimensions if the window is too large or too small.
pdf(file = "sampleClustering.65up male.pdf", width = 12, height = 9);
par(cex = 0.5);    
plot(sampleTree, main = "Sample clustering to detect outliers_65up male", sub="", xlab="", cex.lab = 2, cex.axis = 2, cex.main = 3)
dev.off()




#remove outliers
# Plot a line to show the cut
pdf(file = "sampleClustering to detect outliers.65up male.pdf", width = 12, height = 9);
par(cex = 0.5); 
plot(sampleTree, main = "Sample clustering to detect outliers_65up male", sub="", xlab="", cex.lab = 1.5, cex.axis = 1.5, cex.main = 2)
abline(h = 1500000, col = "red");
# Determine cluster under the line
clust = cutreeStatic(sampleTree, cutHeight = 1500000, minSize = 10)
dev.off()
table(clust)
# clust 1 contains the samples we want to keep
keepSamples = (clust==1)
datExpr = datExpr0[keepSamples, ]
dim(datExpr)
nSamples = nrow(datExpr)  
nGenes = ncol(datExpr)    
dim(datExpr)    
dim(datExpr0)    
#rownames(datExpr) <- rowames(femData)


##1.3 Load clinical trait data

traitData = read.csv("65up_female_design_.csv");
dim(traitData)
#names(traitData)
# remove columns that hold information we do not need.
allTraits = traitData
dim(allTraits)
head(allTraits)
names(allTraits)



covidSamples = rownames(datExpr)
dim(covidSamples)
traitRows = match(covidSamples, allTraits$alt_name);
datTraits = allTraits[traitRows, -1];
rownames(datTraits) = allTraits[traitRows, 1];
collectGarbage();
dim(datTraits)
dim(datExpr)
pdf(file = "Sample dendrogram and trait heatmap.pdf", width = 12, height = 9);
sampleTree2 = hclust(dist(datExpr), method = "average")

# Convert traits to a color representation: white means low, red means high, grey means missing entry
traitColors = numbers2colors(datTraits, signed =FALSE);

# Plot the sample dendrogram and the colors underneath.
plotDendroAndColors(sampleTree2, traitColors,groupLabels = names(datTraits),main = "Sample dendrogram and trait heatmap_65up male")
dev.off()


##2 Creating the Network

# Choose a set of soft-thresholding powers
powers = c(c(1:10), seq(from = 12, to=20, by=2))
powers

# Call the network topology analysis function
sft = pickSoftThreshold(datExpr, powerVector = powers, verbose = 0);
str(sft)

#par(mfrow = c(1,2));
pdf(file = "scale.pdf", width = 12, height = 9);
cex1 = 3;

# Scale-free topology fit index as a function of the soft-thresholding power
plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     xlab="Soft Threshold (power)",ylab="Scale Free Topology Model Fit,signed R^2",type="n",
     main = paste("Scale independence"))
text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     labels=powers,cex=2.5,col="red");

# this line corresponds to using an R^2 cut-off of h
abline(h=0.85,col="red")

# Mean connectivity as a function of the soft-thresholding power
plot(sft$fitIndices[,1], sft$fitIndices[,5],
     xlab="Soft Threshold (power)",ylab="Mean Connectivity", type="n",
     main = paste("Mean connectivity"))
text(sft$fitIndices[,1], sft$fitIndices[,5], labels=powers, cex=2.5,col="red")
dev.off()

#betal=10
#Connectivity=softConnectivity(datExpr,power=betal)
#pdf(file="csaletest3",15,10)
#plot(scaleFreePlot(Connectivity ,main=paste("soft threshoid,power=",betal),truncated=T))
#dev.off()

sft$powerEstimate       
sft=9                 

net = blockwiseModules(datExpr, power = sft,TOMType = "unsigned", minModuleSize = 50,reassignThreshold = 0, 
                       mergeCutHeight = 100000,numericLabels = TRUE, pamRespectsDendro = FALSE,saveTOMs = TRUE,
                       saveTOMFileBase = "covid_male",verbose = 3)
table(net$colors)






pdf(file = "Module color_45~64 female 00 .pdf", width = 12, height = 9);
  # Convert labels to colors for plotting
mergedColors = labels2colors(net$colors)
  # Plot the dendrogram and the module colors underneath
 plotDendroAndColors(net$dendrograms[[1]], mergedColors[net$blockGenes[[1]]],"Module colors",
                    dendroLabels = FALSE, hang = 0.03,addGuide = TRUE, guideHang = 0.05)

dev.off() 
 
moduleLabels = net$colors
moduleColors = labels2colors(net$colors)
MEs = net$MEs;
geneTree = net$dendrograms[[1]];
#save(MEs, moduleLabels, moduleColors, geneTree,
#     file = "covid-networkConstruction-auto_male.RData")

table(moduleLabels)
names(MEs)

##Topological Overlap Matrix (TOM)


##3.1 Grouping Genes in Modules
##3.a Quantifying module–trait associations

nGenes = ncol(datExpr);
nSamples = nrow(datExpr);

# Recalculate MEs with color labels

MEs0 = moduleEigengenes(datExpr, moduleColors)$eigengenes
MEs = orderMEs(MEs0)
moduleTraitCor = cor(MEs, datTraits, use = "p");
moduleTraitPvalue = corPvalueStudent(moduleTraitCor, nSamples);
textMatrix = paste(signif(moduleTraitCor, 2), "\n(",signif(moduleTraitPvalue, 1), ")", sep = "");

# Will display correlations and their p-values
# Display the correlation values within a heatmap plot
pdf(file="module-trait- 65up male.pdf", width = 12, height = 9);
dim(textMatrix) = dim(moduleTraitCor)
par(mar = c(6, 10, 3, 3));
labeledHeatmap(Matrix = moduleTraitCor,
               xLabels = names(datTraits),
               yLabels = names(MEs),
               ySymbols = names(MEs),
               colorLabels = FALSE,
               colors = greenWhiteRed(50),
               textMatrix = textMatrix,
               setStdMargins = FALSE,
               cex.text = 0.7,
               zlim = c(-1,1),
               main = paste("Module-trait relationships_65up male"))
dev.off()



#3.b Gene relationship to trait and important modules: Gene Significance and Module Membership
# Define variable weight containing the weight column of datTrait
viral_load= as.data.frame(datTraits$viral_load);
names(viral_load) = "viral_load"
geneModuleMembership = as.data.frame(cor(datExpr, MEs, use = "p"));
modNames = substring(names(MEs), 3)
geneModuleMembership = as.data.frame(cor(datExpr, MEs, use = "p"));
MMPvalue = as.data.frame(corPvalueStudent(as.matrix(geneModuleMembership), nSamples));
names(geneModuleMembership) = paste("MM", modNames, sep="");
names(MMPvalue) = paste("p.MM", modNames, sep="");

geneTraitSignificance = as.data.frame(cor(datExpr,viral_load , use = "p"));
GSPvalue = as.data.frame(corPvalueStudent(as.matrix(geneTraitSignificance), nSamples));
names(geneTraitSignificance) = paste("GS.", names(viral_load), sep="");
names(GSPvalue) = paste("p.GS.", names(viral_load), sep="");

dim(traitData)
dim(datExpr)
dim(viral_load)
head(viral_load)



##3.c Intramodular analysis: identifying genes with high GS and MM

# module color
module = "pink" 
column = match(module, modNames);
moduleGenes = moduleColors==module;
#sizeGrWindow(7, 7);
pdf(file="65 male_pink2.pdf", width = 12, height = 9);
par(mfrow = c(1,1));
verboseScatterplot(abs(geneModuleMembership[moduleGenes, column]),
                   abs(geneTraitSignificance[moduleGenes, 1]),
                   xlab = paste("Module Membership in", module, "module"),
                   ylab = "Gene significance for viral lord",
                   main = paste("Module membership vs. gene significance\n"),
                   cex.main = 1.2, cex.lab = 1.2, cex.axis = 1.2, col = "red")
dev.off()

write.csv(moduleColors, file = "malemodule_colors_male.csv")  




# 3-2.Identify hub genes
head(datExpr)

datKME=signedKME(datExpr, MEs, outputColumnName="kME_MM.")
rownames(datKME) =ncol(datExpr[, 1]) 
hubgenes=function(datKME){
  FilterGenes=abs(moudle) > 0.95
  hubgene=dimnames(data.frame(datExpr))[[2]][FilterGenes]
}

library(data.table)
total=NULL


#1
moudle=datKME$kME_MM.lightcyan
total$lightcyan =hubgenes(datKME)

#2
moudle=datKME$kME_MM.violet  
total$violet=hubgenes(datKME)



total_hubgenes=data.frame(unlist(total, use.names=FALSE))
names(total_hubgenes)[1]="gene"
total