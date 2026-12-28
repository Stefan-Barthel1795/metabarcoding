library(data.table)
library(stringr)

path <- "D:/PATH"

RawTable <- as.data.frame(fread(file.path(path, "09_Blast_results_SILVA_NewTax_Abundance_genus.csv"), header = TRUE))

# FungalTraits <- as.data.frame(fread(file.path("C:/Users/Stefan/Dropbox/FungalTraits/FungalTraits1.2.csv"), header = TRUE))
FungalTraits <- as.data.frame(fread(file.path("D:/Dropbox/FungalTraits/FungalTraits1.2.csv"), header = TRUE))


################### UNITE ##############################################
RawTable$genus <- gsub("g__", "", RawTable$genus)
id <- fastmatch::fmatch(RawTable$genus, FungalTraits$GENUS)
# rows that matched
ok <- !is.na(id)

RawTable$primary_Lifestyle[ok] <- FungalTraits$primary_lifestyle[id[ok]]
RawTable$secondary_Lifestyle[ok]      <- FungalTraits$Secondary_lifestyle[id[ok]]

#rows that didnt match
Not_ok <- is.na(id)

RawTable$primary_Lifestyle[Not_ok] <- "unknown"
RawTable$secondary_Lifestyle[Not_ok]  <- "unknown"


################### NEW taxonomy ##############################################
NEWgenus <-lapply(RawTable$NewTaxonomy, str_split_1, "\\s")
RawTable$NEWgenus <- sapply(NEWgenus, "[[", 1)

id <- fastmatch::fmatch(RawTable$NEWgenus, FungalTraits$GENUS)
# rows that matched
ok <- !is.na(id)

RawTable$NEWprimary_lifestyle[ok] <- FungalTraits$primary_lifestyle[id[ok]]
RawTable$NEWSecondary_lifestyle[ok]      <- FungalTraits$Secondary_lifestyle[id[ok]]

#rows that didnt match
Not_ok <- is.na(id)

RawTable$NEWprimary_lifestyle[Not_ok] <- "unknown"
RawTable$NEWSecondary_lifestyle[Not_ok]  <- "unknown"



#fwrite(RawTable, file.path(path, "07_Blast_results_UNITE_Rarefied_TRAITS.csv"))
fwrite(RawTable, file.path(path, "09_Blast_results_SILVA_NewTax_Abundance_genus_Traits.csv"))
################################### COUNTING #######################################################################
# library(dplyr)
# RawTable[,1] <- NULL
# bundled_data <- RawTable %>% # pipe operator %>% passes edges to function 
#   group_by(primary_Lifestyle) %>% # take all the groups and count
#   summarise(value = n(), .groups = 'drop') # drop, so temp data is not saved

CleanTable <- as.data.frame(fread(file.path(path, "07_Blast_results_UNITE_Rarefied_TRAITS.csv"), header = TRUE))
CleanTable[,1] <- NULL

# find the first and last sample in table
col.start <- 2     # first sample after ASV Column
col.end <- (which( colnames(CleanTable)=="Sequence" ) - 1)   # last sample before Sequence
NrSamples <- (col.end - col.start + 1)
Samples <- colnames(CleanTable)[col.start:col.end]

# rewrite NAs in class column
CleanTable$NEWprimary_lifestyle[is.na(CleanTable$NEWprimary_lifestyle)] <- "unknown"
CleanTable$NEWprimary_lifestyle[CleanTable$NEWprimary_lifestyle == ""] <- "unknown"


###### list of matrices that consists of one matrix per primary lifestyle
Classes <- unique(CleanTable$NEWprimary_lifestyle)
NrClasses <- length(Classes)
Classes_matrix <- list()
for (i in 1:NrClasses) {
  Classes_matrix[[i]] <- CleanTable[Classes[i] == CleanTable$NEWprimary_lifestyle,]
}


###### create and name tables
Class_Abundance <- data.frame()
ASV_Count <- data.frame()

#rownames
for (i in 1:NrClasses) {
  ASV_Count[i,1] <- Classes[i]
  Class_Abundance[i,1] <- Classes[i]
}

# Zeroes
for (i in 2:(NrSamples+1)) {
  for (j in 1:nrow(Class_Abundance)) {
    ASV_Count[j,i] <- 0
    Class_Abundance[j,i] <- 0
  }
}

#colnames
colnames(Class_Abundance) = c("primary_Lifestyle", Samples)
colnames(ASV_Count) = c("genus", Samples)

#take each submatrix (one per phylum) and count the non zeroes (=ASV count) and the abundance (read count)
for (i in 1:NrClasses) {       # for all phyla  
  SubMatrix <- Classes_matrix[[i]]
  for(j in col.start:col.end){ # for all samples
    Class_Abundance[i,j] <- sum(as.integer(SubMatrix[,j]))
  }
  ASV_Count[i,2:col.end] <- colSums(SubMatrix != 0)[2:col.end]
  print(paste(i, "/", NrClasses))
}
  


# transform to percent
for (i in 2:ncol(Class_Abundance)) {
  SUM <- sum(Class_Abundance[,i])
  for (j in 1:nrow(Class_Abundance)) {
    Class_Abundance[j,i] <- (100 * Class_Abundance[j,i]) / SUM
  }
  
}


#new order
Class_Abundance <- Class_Abundance[order(-rowSums(Class_Abundance[,2:col.end])),]


write.csv(Class_Abundance, file.path(path,  "09_Blast_results_NewTax_Abundance_Traits.csv"))
write.csv(ASV_Count, file.path(path,  "09_Blast_results_NewTax_ASV_Traits.csv"))

