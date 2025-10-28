setwd("/home/ibab/Desktop/DIBYENDU/s3/RA/microarray/E-MTAB-6095/")
getwd()
library(oligo)

# stores the names of cel files
celFiles = list.celfiles()

# read all the cell files into a FeatureSet object
rawData = read.celfiles(celFiles)

# returns chip type eg pd.e.coli.2, hgu133plus2 etc.
annotation(rawData)

# install annotation pkgs for that chip style & verify installation
BiocManager::install("pd.e.coli.2") 
BiocManager::install("ecoli2.db")
library(pd.e.coli.2)

# get pm & mm info
mmdata = data.frame(mm(rawData))
pmdata = data.frame(pm(rawData))
dim(pmdata)
dim(mmdata)
summary(mmdata)
summary(pmdata)

# get noise free data
x = pmdata$EWE11465_0001_WT1.CEL-mmdata$EWE11465_0001_WT1.CEL
class(x) # gives data structure of x
length(x)
y = (-x)

# plot the expression levels of noise free data
plot(x)
plot(x,y,col="red")

# log transformation
transform1 = log(pmdata$EWE11465_0001_WT1.CEL , base = 2)
transform2 = log(pmdata$EWE11465_0004_drna1.CEL , base = 2)
plot(pmdata$EWE11465_0001_WT1.CEL,col="red")
plot(transform1,col="red")

# compare raw & transformed data
par(mfrow=c(1,2))
hist(pmdata$EWE11465_0001_WT1.CEL , col="green",mains="histogram of Raw Data")
hist(transform1 , col="pink",mains="histogram of Transformed Data")
par(mfrow=c(1,2))
plot(pmdata$EWE11465_0001_WT1.CEL,pmdata$EWE11465_0004_drna1.CEL, col="orange", mains= "Plot of Raw Data(WT1 V/S SMT1)")
plot(transform1,transform2, col="purple",mains= "Plot of Transformed Data(transform1 V/S transform2)")

# Quality Control -------------------------

# boxplot of all .CEL files
boxplot(rawData, col="blue")

# density plot
oligo::hist(rawData,col=rainbow(6))

# normalization through RMA
oligo::hist(rawData,col=rainbow(6))
normData = rma(rawData)

# get an expression matrix. dim(exprsData) gives 10208*6 matrix meaning 10208 probe sets for each of the 6 samples(.CEL files). Each probe set has avg. 11 probes (some have more. some less). These 10208*6 values are obtained by removing mmprobes from rawData (which has both mm & pm probes in its probe set) background polishing, quantile normalizing, median polishing & log2 transforming across 11 probes (in each set) & getting one representative values for the whole set. So 10208 rows (each having one value) & 6 columns.
exprsData = exprs(normData)
head(exprsData)
boxplot(exprsData, col="lightgreen")

# PCA
pca = prcomp(t(exprsData), scale.=TRUE) # t transposes to put features (expression values) in columns & samples in the rows
plot(pca$x[,1], pca$x[,2], col="tomato", xlab="PC1", ylab="PC2", main="PCA of Samples")

# MA plot with affy
library(affy)
raw_data = ReadAffy(celfile.path = ".")
MAplot(raw_data, which = c(1, 2), plot.method = "normal") 

# MA plot with oligo
#MAplot(rawData) 
#MAplot(normData)

# Differential expression analysis
library(limma)
group = factor(c("WT", "WT", "WT", "TRT", "TRT", "TRT"))
design = model.matrix(~ 0 + group)
colnames(design) = levels(group) # creates a table, run design & check 
fit = lmFit(exprsData, design)
contrast.matrix = makeContrasts(TRTvsWT = TRT - WT, levels=design)
fit2 = contrasts.fit(fit, contrast.matrix)
fit2 = eBayes(fit2)
results = topTable(fit2, adjust="fdr", number=10)

# Annotation of results
# BiocManager::install("annotate")
library(annotate)
library(ecoli2.db)
library(AnnotationDbi)  # for mapIds()
# Map Gene Symbols (probe IDs -> symbols)
results$GeneSymbol = unname(mapIds(ecoli2.db,
                                   keys = rownames(results),
                                   column = "SYMBOL",
                                   keytype = "PROBEID",
                                   multiVals = "first"))
# Map Gene Names (probe IDs -> full names)
results$GeneName = unname(mapIds(ecoli2.db,
                                 keys = rownames(results),
                                 column = "GENENAME",
                                 keytype = "PROBEID",
                                 multiVals = "first"))
# Check first few rows
head(results)

# volcano plot
#install.packages("ggplot2")
library(ggplot)
# Volcano plot using base R (compatible with older versions)
volcano_data <- data.frame(
  logFC = results$logFC,
  p_value = results$P.Value,
  GeneSymbol = results$GeneSymbol
)
# Calculate -log10 p-values
volcano_data$neg_log10_p <- -log10(volcano_data$p_value)
# Define significance thresholds
fc_threshold <- 1.0  # |log2FC| > 1
p_threshold <- 0.05  # p-value < 0.05
# Identify significant genes
volcano_data$significant <- ifelse(
  abs(volcano_data$logFC) > fc_threshold & volcano_data$p_value < p_threshold,
  "Significant",
  "Not significant"
)
# Create the volcano plot
par(mar = c(5, 5, 4, 2))  # Set margins
plot(volcano_data$logFC, volcano_data$neg_log10_p,
     pch = 16,
     cex = 0.8,
     col = ifelse(volcano_data$significant == "Significant", "red", "gray60"),
     xlab = "log2 Fold Change",
     ylab = "-log10(p-value)",
     main = "Volcano Plot - Differential Expression",
     cex.lab = 1.2,
     cex.main = 1.3)
# Add threshold lines
abline(h = -log10(p_threshold), col = "blue", lty = 2, lwd = 1.5)
abline(v = c(-fc_threshold, fc_threshold), col = "blue", lty = 2, lwd = 1.5)
# Add legend
legend("topright",
       legend = c("Significant", "Not significant"),
       col = c("red", "gray60"),
       pch = 16,
       bty = "n")
# Label top significant genes (optional)
top_genes <- volcano_data[volcano_data$significant == "Significant", ]
top_genes <- top_genes[order(top_genes$p_value), ][1:5, ]  # Top 5 most significant
text(top_genes$logFC, top_genes$neg_log10_p,
     labels = top_genes$GeneSymbol,
     pos = 3,  # position above the point
     cex = 0.7,
     col = "darkred")
     


# volcano plot with normData
exprsData = exprs(normData)
# Create design matrix for differential expression
# Adjust the group factor based on your actual sample names
# This example assumes 3 WT and 3 treatment samples based on typical naming
group = factor(c("WT", "WT", "WT", "TRT", "TRT", "TRT"))
design = model.matrix(~ 0 + group)
colnames(design) = levels(group)
# Fit linear model
fit = lmFit(exprsData, design)
# Create contrasts (TRT vs WT)
contrast.matrix = makeContrasts(TRTvsWT = TRT - WT, levels = design)
fit2 = contrasts.fit(fit, contrast.matrix)
fit2 = eBayes(fit2)
# Get results
results = topTable(fit2, adjust = "fdr", number = Inf)  # Get all results
# Prepare data for volcano plot
volcano_data <- data.frame(
  logFC = results$logFC,
  p_value = results$P.Value,
  probe_id = rownames(results)
)
# Calculate -log10 p-values
volcano_data$neg_log10_p <- -log10(volcano_data$p_value)
# Define significance thresholds
fc_threshold <- 1.0  # |log2FC| > 1
p_threshold <- 0.05  # p-value < 0.05
# Identify significant genes
volcano_data$significant <- ifelse(
  abs(volcano_data$logFC) > fc_threshold & volcano_data$p_value < p_threshold,
  "Significant",
  "Not significant"
)
# Create the volcano plot using base R
par(mar = c(5, 5, 4, 2))  # Set margins
# Create empty plot
plot(volcano_data$logFC, volcano_data$neg_log10_p,
     type = "n",
     xlab = "log2 Fold Change",
     ylab = "-log10(p-value)",
     main = "Volcano Plot - Normalized Data",
     cex.lab = 1.2,
     cex.main = 1.5,
     xlim = c(-max(abs(volcano_data$logFC)), max(abs(volcano_data$logFC))))
# Add points for non-significant genes
points(volcano_data$logFC[volcano_data$significant == "Not significant"],
       volcano_data$neg_log10_p[volcano_data$significant == "Not significant"],
       col = "gray60", pch = 16, cex = 0.6)
# Add points for significant genes
points(volcano_data$logFC[volcano_data$significant == "Significant"],
       volcano_data$neg_log10_p[volcano_data$significant == "Significant"],
       col = "red", pch = 16, cex = 0.8)
# Add threshold lines
abline(h = -log10(p_threshold), col = "blue", lty = 2, lwd = 2)
abline(v = c(-fc_threshold, fc_threshold), col = "blue", lty = 2, lwd = 2)
# Add legend
legend("topright",
       legend = c("Significant", "Not significant"),
       col = c("red", "gray60"),
       pch = 16,
       bty = "n")
# Add counts of significant genes
sig_count <- sum(volcano_data$significant == "Significant")
total_count <- nrow(volcano_data)
text(par("usr")[1], par("usr")[4], 
     paste("Significant:", sig_count, "/", total_count),
     pos = 4, col = "darkred", cex = 0.9)
