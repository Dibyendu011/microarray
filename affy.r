#moving to the working directory
setwd("/home/ibab/Desktop/DIBYENDU/s3/RA/microarray/E-MTAB-6095/")
getwd()

#load the CEL files on the script
library(affy)
celFiles = list.celfiles(full.name=TRUE)

# reading the CEL files 
rawData = ReadAffy(filenames = celFiles)

# getting pm & mm info
mmdata<-data.frame(mm(rawData))
pmdata<-data.frame(pm(rawData))
X = (pmdata$EWE11465_0001_WT1.CEL-mmdata$EWE11465_0001_WT1.CEL)
Y = (-X)
plot(X)
plot(X,Y,col="red")

# log Transformation of Raw plot
transform1<-log(pmdata$EWE11465_0001_WT1.CEL , base = 2)
transform2<-log(pmdata$EWE11465_0004_drna1.CEL , base = 2)

# plotting the log transformed data and raw data column
plot(pmdata$EWE11465_0001_WT1.CEL,col="red")
plot(transform1, col="Blue")


# histogram of raw and transformed data
par(mfrow = c(1, 2))
hist(pmdata$EWE11465_0001_WT1.CEL , col="green",main="histogram of Raw Data")
hist(transform1 , col="pink",main="histogram of Transformed Data")

# Scatterplot of raw and transformed data(WT1 V/S SMT1)
par(mfrow = c(1, 2))
plot(pmdata$EWE11465_0001_WT1.CEL,pmdata$EWE11465_0004_drna1.CEL, col="orange", main= "scatter plot of Raw Data")
plot(transform1,transform2, col="purple",main= "scatter plot of Transformed Data")

# density plot of raw and transformed data
par(mfrow = c(1, 2))
plot(density(pmdata[, "EWE11465_0001_WT1.CEL"]), col = "#D2691E",main="density plot of Raw Data")
plot(density(transform1),col="magenta",main="density plot of transformed Data")

library(affy)
library(limma)
library(affyPLM)

# robust normalization
normData <-rma(rawData)

# density plot of Normalized data and raw data
par(mfrow = c(1, 2))
plotDensity(exprs(normData), main = "Density Plot: Normalized Data")
plotDensity(pmdata, main = "Density Plot: Raw Data")

# box plot of raw data and Normalized data
par(mfrow = c(1, 2))
boxplot(rawData, main = "Boxplot: Raw Data", las = 2 ,ylim = c(0, 100))
boxplot(exprs(normData), main = "Boxplot: Normalized Data", las = 2)

# grouping our data
pData(normData)
Groups = c("WT","WT","WT","MUT","MUT","MUT")
design = model.matrix(~Groups)
fit = lmFit(normData,design)

# plotting Density Plot of Log Fold Changes
fit<-eBayes(fit)
DiffExp<-topTable(fit, number = Inf, adjust.method = "BH")
plot(density(DiffExp$logFC),
main = "Density Plot of Log Fold Changes",
col = "red",
lwd = 2 ,
breaks=0.6)

# writing differentially expressed gene data into a .csv file
write.csv(DiffExp, file = "DiffExp.csv", row.names = FALSE)
UP_Reg <- subset(DiffExp, logFC > 0.6 & adj.P.Val< 0.05)
UP_Reg_1 <- subset(DiffExp, logFC > 1 & adj.P.Val < 0.001)
UP_Reg_2 <- subset(DiffExp, logFC > 2 & adj.P.Val< 0.001)
UP_Reg_3 <- subset(DiffExp, logFC > 1 & adj.P.Val < 0.0001)
UP_Reg_4 <- subset(DiffExp, logFC > 2 & adj.P.Val < 0.0001)
DiffExp$Significant=(DiffExp$adj.P.Val < 0.05 & DiffExp$logFC > 0.6)

# creating MA plot
ma_df <- na.omit(DiffExp[, c("AveExpr", "logFC", "adj.P.Val")])
plot(ma_df$AveExpr, ma_df$logFC,
     pch = 20, cex = 0.7,
     col = ifelse(ma_df$adj.P.Val < 0.05 & abs(ma_df$logFC) > 0.6, "red", "black"),
     xlab = "Average Expression (A)",
     ylab = "Log2 Fold Change (M)",
     main = "MA Plot")
abline(h = 0, col = "blue", lwd = 1.5)
abline(h = c(-0.6, 0.6), col = "darkgray", lty = 2)

# creating volcano plot
DiffExp$Significant1 = (DiffExp$adj.P.Val < 0.009 & DiffExp$logFC > 0.8)
DiffExp$Significant2 = (DiffExp$adj.P.Val < 0.009 & DiffExp$logFC < -0.8)
plot(DiffExp$logFC, -log10(DiffExp$adj.P.Val), pch = 20, col = ifelse(DiffExp$Significant1, "red", ifelse(DiffExp$Significant2, "blue", "black")), xlab = "log2 Fold Change", ylab = "-log10 Adjusted P-value", main = "Volcano Plot")


