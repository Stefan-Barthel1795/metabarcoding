# install.packages("GGally")
# install.packages("gplots")
# devtools::install_github("kassambara/ggcorrplot")
#install.packages("heatmaply")
# install.packages("webshot2")
library(heatmaply)
library(GGally)
library(gplots)
library(vegan)
library(ggcorrplot)
library(webshot2)

path <- "D:/PATH"
setwd(path)


RawData_1 <- read.csv(file.path(path, "FUNGI.csv"), sep=",", header=TRUE, row.names=1) 
RawData_1_rel  <-  decostand(RawData_1, method = "total")
# apply filter
#RawData_1_rel <- RawData_1_rel[, (colSums(RawData_1_rel)/nrow(RawData_1_rel))>0.005] # on average bigger than 0.5 %
min_samples <- 5#nrow(RawData_1_rel) * 0.5
RawData_1_rel <- RawData_1_rel[,colSums(RawData_1_rel > 0) >= min_samples ]



RawData_2 <- read.csv(file.path(path, "Algae.csv"), sep=",", header=TRUE, row.names=1) 
RawData_2_rel  <-  decostand(RawData_2, method = "total")
# apply filter
#RawData_2_rel <- RawData_2_rel[, (colSums(RawData_2_rel)/nrow(RawData_2_rel))>0.005] # on average bigger than 0.5 %
min_samples <- 5#nrow(RawData_2_rel) * 0.5
RawData_2_rel <- RawData_2_rel[,colSums(RawData_2_rel > 0) >= min_samples ] # in more than half the samples




CORR <- cor(x = RawData_1_rel,
            #y= RawData_2_rel,
            method = "pearson")



# Get some colors
col<- colorRampPalette(c("#455bcdff", "#dddcdcff", "#d75345ff"))(50) #"blue",
#pdf(file = "Correlation_Algae_Fungi.pdf", width = 5, height = 15)
svg(file = "Correlation_FUNGI.svg", width = 5, height = 15)
heatmap.2(x = CORR,
        col = col,
        symm = FALSE,
        #Rowv = FALSE,
        #Colv = FALSE,
        dendrogram = "none",
        cexRow = 0.5,
        cexCol = 1,
        trace = "none",
        na.rm = TRUE,
        srtCol = 45,         
        adjCol = c(1, 0.5),
        margins = c(6, 6),
        lwid = c(1, 4),
        lhei = c(1, 6),
        cellnote = round(CORR, 2), 
        notecol = "gray",
        notecex = 0.5
        )

dev.off()



# set Check to FALSE for threshold lower/higher than (-)0.4 (absolute value)
CHECK_mat <- CORR
for (i in 1:nrow(CORR)) {
  for (j in 1:ncol(CORR)) {
    if(abs(CORR[i,j])<0.5){CHECK_mat[i,j]=FALSE}else{CHECK_mat[i,j]=TRUE}
  }
}


CORR <- CORR[rowSums(CHECK_mat)>0,]
CORR <-  CORR[,colSums(CHECK_mat)>0]


col<- colorRampPalette(c("#455bcdff", "#dddcdcff", "#d75345ff"))(50) #"blue",
#pdf(file = "Correlation_Algae_Fungi_threshold.pdf", width = 5, height = 8)
svg(file = "Correlation_FUNGI_threshold.svg", width = 4, height = 8)
heatmap.2(x = CORR,
          col = col,
          symm = FALSE,
          #Rowv = FALSE,
          #Colv = FALSE,
          dendrogram = "none",
          cexRow = 0.8,
          cexCol = 1,
          trace = "none",
          na.rm = TRUE,
          srtCol = 45,         
          adjCol = c(1, 0.5),
          margins = c(6, 6),
          lwid = c(1, 4),
          lhei = c(1, 6),
          cellnote = round(CORR, 2), 
          notecol = "gray",
          notecex = 0.5
        )

dev.off()


