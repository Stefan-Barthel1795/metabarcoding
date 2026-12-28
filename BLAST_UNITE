#this script was used to assign taxonomy to ASVs using the UNITE database
library(ShortRead)
library(Biostrings)
library(beepr)
library(stringr)
library(ggplot2)
library(data.table)
library(RcppParallel)

path <- "D:/Dropbox/Chronosequence/00_6_year_old/05_ITS2"

#####################################################################################################################
#####################################################################################################################
#####################################################################################################################
beep(sound = 2)######################################################################################################
beep(sound = 2)########################## BLAST #####################################################################
beep(sound = 2)######################################################################################################
#####################################################################################################################
#####################################################################################################################
#####################################################################################################################
start.time <- Sys.time()

# output 6 is table
setwd("E:/UNITE") # place for nt DB

# copy fasta to DB directory, do blast and delete fasta
file.copy(file.path(path,  "UniqSeq.fasta"), "E:/UNITE")

blast.out <- system2("blastn", paste(" -db UNITE_DB -query UniqSeq.fasta -perc_identity 70 -outfmt 6 -num_threads 19 -mt_mode 2 -max_target_seqs 30"), stdout=TRUE )

file.remove(file.path("E:/UNITE",  "UniqSeq.fasta"))


end.time <- Sys.time()
time.taken <- round(end.time - start.time,2)
time.taken

TABLE <- read.table(quote="" , sep='\t', textConnection(blast.out) ) # convert to table
colnames(TABLE) <- c("qseqid", "sseqid", "pident", "length", "mismatch",
                     "gapopen", "qstart", "qend", "sstart", "send", "evalue", "bitscore")

write.csv(TABLE, file.path(path, "01_Blast_results_UNITE.csv"))
beep(sound = 5)



#####################################################################################################################
#####################################################################################################################
#####################################################################################################################
beep(sound = 5)######################################################################################################
beep(sound = 5)########################## TAXONOMY ##################################################################
beep(sound = 5)######################################################################################################
#####################################################################################################################
#####################################################################################################################
#####################################################################################################################
blast_result <- read.csv(file.path(path, "01_Blast_results_UNITE.csv"), header = TRUE)
TaxonomyTable <- read.csv(file.path("E:/UNITE/Taxonomy_UNITE.csv"), sep = ",",
                          header = TRUE)


idx <- fastmatch::fmatch(blast_result$sseqid, TaxonomyTable$primaryAccession)

# rows that matched
ok <- !is.na(idx)

blast_result$path[ok] <- TaxonomyTable$path[idx[ok]]

write.csv(blast_result, file.path(path,  "02_Blast_results_UNITE_TaxAssigned.csv"))
beep(5)


#####################################################################################################################
#####################################################################################################################
#####################################################################################################################
beep(sound = 5)######################################################################################################
beep(sound = 5)########################## TABLE #####################################################################
beep(sound = 5)######################################################################################################
#####################################################################################################################
#####################################################################################################################
#####################################################################################################################


seqtab_READ <- as.data.frame(fread(file.path(path, "SeqTab.csv"), header = FALSE))
seqtab_READ_t <- t(seqtab_READ)

#ASV names
finished_table <- data.frame()
NrSeq <- nrow(seqtab_READ_t) - 1
finished_table <- data.frame(ASV = paste0("ASV_", seq_len(NrSeq))) # vectorized


#asv abundance
finished_table[1:(nrow(seqtab_READ_t)-1),2:(ncol(seqtab_READ_t))] <- seqtab_READ_t[2:nrow(seqtab_READ_t),2:ncol(seqtab_READ_t)]


#add sequences
finished_table$Seq <- c(seqtab_READ_t[2:nrow(seqtab_READ_t),1])
colnames(finished_table) <- c("ASV", seqtab_READ_t[1,2:ncol(seqtab_READ_t)], "Sequence")
finished_table$length[1:nrow(finished_table)] <- width(as.character(finished_table$Sequence[1:nrow(finished_table)]))

colnames(finished_table) <- c("qseqid", seqtab_READ[2:nrow(seqtab_READ),1], "Sequence", "Seq_length")


#blast results 
blast_result <- as.data.frame(fread(file.path(path, "02_Blast_results_UNITE_TaxAssigned.csv"), header = TRUE))
blast_result$ASV_nr <- as.integer(str_split_fixed(blast_result$qseqid, "_", 2)[, 2])
blast_result <- blast_result[order(blast_result$ASV_nr, -blast_result$bitscore, blast_result$evalue  ),]  

# test if the result found is correct
invalid <- is.na(blast_result$path) 


invalid <- is.na(blast_result$path) |         # if no result
  grepl("p__Fungi_phy_Incertae_sedis|p__Eukaryota_phy_Incertae_sedis|c__Ascomycota_cls_Incertae_sedis|c__Basidiomycota_cls_Incertae_sedis",   # if uncultured
        blast_result$path,
        ignore.case = TRUE)




blast_result$valid <- !invalid


# First valid hit per ASV
valid_hits <- blast_result[blast_result$valid, ]
first_valid <- valid_hits[!duplicated(valid_hits$qseqid), ] # duplicated takes the first and not the rest

# First hit overall per ASV (fallback)
first_any <- blast_result[!duplicated(blast_result$qseqid), ]

## take the first hit and if there was a better one with higher NB take that one
selected_hits <- first_any
idx <- match(first_valid$qseqid, selected_hits$qseqid) # if no match than no idx
selected_hits[idx, ] <- first_valid


finished_table <- merge(
  finished_table,
  selected_hits[, -1],  # adjust if needed
  by = "qseqid",
  all.x = TRUE
)

finished_table[is.na(finished_table)] <- "NA"



############################# NB - Normalized Bitscore ##########################
finished_table <- cbind(finished_table,
                        Colum_Add = NA)
colnames(finished_table)[ncol(finished_table)] = "NormBitscore"
finished_table$NormBitscore[1:nrow(finished_table)] = as.numeric(finished_table$bitscore[1:nrow(finished_table)])/as.numeric(finished_table$length[1:nrow(finished_table)])

finished_table <- finished_table[order(as.integer(finished_table$ASV_nr)),]
finished_table <- as.matrix(finished_table)
write.csv(finished_table, file.path(path,  "03_Blast_results_UNITE_TaxAssigned_Selected.csv"))


#############################################################################################
#############################################################################################
########### add Phylum  #####################################################################
#############################################################################################
#############################################################################################
# EXAMPLE: k__Fungi;p__Ascomycota;c__Eurotiomycetes;o__Chaetothyriales;f__Cyphellophoraceae;g__Cyphellophora;s__Cyphellophora_sessilis
blast_result <- read.csv(file.path(path, "03_Blast_results_UNITE_TaxAssigned_Selected.csv"), header = TRUE)

blast_result <- blast_result[!is.na(blast_result$path),]

taxonomy <-lapply(blast_result$path, str_split_1, ";")
blast_result$kingdom <- sapply(taxonomy, "[[", 1)
blast_result$phylum <- sapply(taxonomy, "[[", 2)
blast_result$class <- sapply(taxonomy, "[[", 3)
blast_result$order <- sapply(taxonomy, "[[", 4)
blast_result$family <- sapply(taxonomy, "[[", 5)
blast_result$genus <- sapply(taxonomy, "[[", 6)
blast_result$species <- sapply(taxonomy, "[[", 7)


blast_result <- blast_result[order(blast_result$path ,blast_result$phylum), ]

write.csv(blast_result, file.path(path,  "04_Blast_results_UNITE_phylum.csv"))


#############################################################################################
#############################################################################################
########### cleanup #########################################################################
#############################################################################################
#############################################################################################
RawTable <- as.data.frame(fread(file.path(path, "04_Blast_results_UNITE_phylum.csv"), header = TRUE))

# #delete first col, remnant of previous processing
RawTable[,1:2] <-  NULL

Delete <-    grepl("Polypodiopsida", RawTable$path) |
             grepl("Pinopsida", RawTable$path) |
             grepl("Magnoliopsida", RawTable$path) |
             grepl("Bryopsida", RawTable$path) |
             grepl("Annelida", RawTable$path) |
             grepl("Nematoda", RawTable$path) |
             grepl("Arthropoda", RawTable$path) |
             grepl("Tardigrada", RawTable$path) |
             grepl("Rotifera", RawTable$path) |
             grepl("Porifera", RawTable$path) |
             grepl("Platyhelminthes", RawTable$path) |
             grepl("Cnidaria", RawTable$path) |
             grepl("Chordata", RawTable$path) |
             grepl("Chloroplast", RawTable$path) |
             grepl("Mitochodrium", RawTable$path) |
             grepl("Anthophyta", RawTable$path) |
             grepl("Bryophyta", RawTable$path) |
             grepl("Nematoda", RawTable$path) 



RawTable$Delete <- Delete

DeletedTable <- RawTable[RawTable$Delete,]
CleanTable <- RawTable[!RawTable$Delete,]

DeletedTable <- DeletedTable[order(DeletedTable$path ,DeletedTable$phylum), ]
CleanTable <- CleanTable[order(CleanTable$path ,CleanTable$phylum), ]


write.csv(CleanTable, file.path(path,  "05_Blast_results_UNITE_Clean.csv"))
write.csv(DeletedTable, file.path(path,  "06_Blast_results_UNITE_Deleted.csv"))


#get genera
Genera <- unique(CleanTable$genus)
Genera <-  gsub("g__", "", Genera)
write.csv(Genera, file.path(path,  "UniqueGenera_CleanTable.csv"))


#######################################################################################################################
################# Rarefy ##############################################################################################
#######################################################################################################################
library("phyloseq")
library("mirlyn")
library("ape")

RawTable <- as.data.frame(fread(file.path(path, "05_Blast_results_UNITE_Clean.csv"), header = TRUE))
#delete first col, remnant of previous processing
RawTable[,1] <-  NULL

ASV_TABLE <- as.matrix(RawTable[ ,2:(which(colnames(RawTable) == "Sequence")-1)])
rownames(ASV_TABLE) <- RawTable[,1]

TAX_TABLE <- as.matrix( RawTable[ , (which(colnames(RawTable) == "Sequence")):ncol(RawTable)] )
rownames(TAX_TABLE) <- RawTable[,1]

OTU = otu_table(ASV_TABLE, taxa_are_rows = TRUE)
TAX = tax_table(TAX_TABLE)

physeq_Data = phyloseq(OTU, TAX)

SPLIT <- c()
for (i in 1:length(sample_names(physeq_Data)) ) {
  SPLIT[i] <-  str_split_1(sample_names(physeq_Data)[i], "_")[[1]]
}

sampledata = sample_data(data.frame(
  SAMPLE = SPLIT,
  row.names=sample_names(physeq_Data),
  stringsAsFactors=FALSE
))



############################## rarefy with phyloseq ###################################################################
physeq_Data = phyloseq(OTU, TAX, sampledata)
sample_names(physeq_Data) <- SPLIT
physeq_Data_RAREFY <- rarefy_even_depth(physeq_Data,
                                        sample.size = min(sample_sums(physeq_Data)), #
                                        rngseed = TRUE,
                                        replace = FALSE,
                                        trimOTUs = TRUE,
                                        verbose = TRUE
)
FINAL_TABLE <- cbind(data.frame(otu_table(physeq_Data_RAREFY)), data.frame(tax_table(physeq_Data_RAREFY)))
write.csv(FINAL_TABLE, file.path(path,  "07_Blast_results_UNITE_Rarefied.csv"))


################################ Vizualizing libsize #################################################################
# NEEDS Tree for data conversion, but data is not used for calculation, so random tree will do the trick
random_tree = rtree(ntaxa(physeq_Data), rooted=TRUE, tip.label=taxa_names(physeq_Data))

physeq_Data = phyloseq(OTU, TAX, random_tree, sampledata)
sample_names(physeq_Data) <- SPLIT
# Creation of rarefaction curve data frame
Rarefy_whole_rep_example <- rarefy_whole_rep(physeq_Data, rep = 10)

#Visualization of rarefaction curve
Rarecurve_ex <- rarecurve(Rarefy_whole_rep_example, sample = "Sample")
Rarecurve_ex

ggsave(file.path(path,"Rarefactioncurve.svg"), plot = last_plot(),  scale = 0.5,
       limitsize = FALSE,
       dpi = 300, width = 800, height = 450, units = c("mm")
)






############################# All phyla Abundance #########################################################################
CleanTable <- as.data.frame(fread(file.path(path, "07_Blast_results_UNITE_Rarefied.csv"), header = TRUE))

# find the first and last sample in table
col.start <- 2     # first sample after ASV Column
col.end <- (which( colnames(CleanTable)=="Sequence" ) - 1)   # last sample before Sequence
NrSamples <- (col.end - col.start + 1)
Samples <- colnames(CleanTable)[col.start:col.end]

# rewrite NAs in phylum column
for (i in 1:nrow(CleanTable)) {
  if(is.na(CleanTable$phylum[i])){
    CleanTable$phylum[i]="Unknown"
  }
}


###### list of matrices that consists of one matrix per phylum
Classes <- unique(CleanTable$phylum)
NrClasses <- length(Classes)
Classes_matrix <- list()
for (i in 1:NrClasses) {
  Classes_matrix[[i]] <- CleanTable[grepl(Classes[i], CleanTable$phylum),]
}


###### create and name tables
ASV_Count <- data.frame()
Class_Abundance <- data.frame()

#rownames
for (i in 1:NrClasses) {
  ASV_Count[i,1] <- Classes[i]
  Class_Abundance[i,1] <- Classes[i]
}

# Zeroes
for (i in 2:(NrSamples+1)) {
  for (j in 1:nrow(ASV_Count)) {
    ASV_Count[j,i] <- 0
    Class_Abundance[j,i] <- 0
  }
}

#colnames
colnames(ASV_Count) = c("Class", Samples)
colnames(Class_Abundance) = c("Class", Samples)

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

for (i in 1:NrClasses) {
  ASV_Count[i,1] <- Classes[i]
  Class_Abundance[i,1] <- Classes[i]
}

#new order
ASV_Count <- ASV_Count[order(-rowSums(ASV_Count[,2:col.end])),]
Class_Abundance <- Class_Abundance[order(-rowSums(Class_Abundance[,2:col.end])),]


write.csv(ASV_Count, file.path(path,  "08_Blast_results_UNITE_ASV_Count_Phyla.csv"))
write.csv(Class_Abundance, file.path(path,  "09_Blast_results_UNITE_Abundance_phyla.csv"))

beep(5)

#get genera
Genera <- unique(CleanTable$genus)
Genera <-  gsub("g__", "", Genera)
write.csv(Genera, file.path(path,  "UniqueGenera_RarefiedTable.csv"))


############################# All CLASSes Abundance #########################################################################
CleanTable <- as.data.frame(fread(file.path(path, "07_Blast_results_UNITE_Rarefied.csv"), header = TRUE))

# find the first and last sample in table
col.start <- 2     # first sample after ASV Column
col.end <- (which( colnames(CleanTable)=="Sequence" ) - 1)   # last sample before Sequence
NrSamples <- (col.end - col.start + 1)
Samples <- colnames(CleanTable)[col.start:col.end]

# rewrite NAs in class column
for (i in 1:nrow(CleanTable)) {
  if(is.na(CleanTable$class[i])){
    CleanTable$class[i]="Unknown"
  }
}


###### list of matrices that consists of one matrix per class
Classes <- unique(CleanTable$class)
NrClasses <- length(Classes)
Classes_matrix <- list()
for (i in 1:NrClasses) {
  Classes_matrix[[i]] <- CleanTable[grepl(Classes[i], CleanTable$class),]
}


###### create and name tables
ASV_Count <- data.frame()
Class_Abundance <- data.frame()

#rownames
for (i in 1:NrClasses) {
  ASV_Count[i,1] <- Classes[i]
  Class_Abundance[i,1] <- Classes[i]
}

# Zeroes
for (i in 2:(NrSamples+1)) {
  for (j in 1:nrow(ASV_Count)) {
    ASV_Count[j,i] <- 0
    Class_Abundance[j,i] <- 0
  }
}

#colnames
colnames(ASV_Count) = c("Class", Samples)
colnames(Class_Abundance) = c("Class", Samples)

#take each submatrix (one per class) and count the non zeroes (=ASV count) and the abundance (read count)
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

for (i in 1:NrClasses) {
  ASV_Count[i,1] <- Classes[i]
  Class_Abundance[i,1] <- Classes[i]
}

#new order
ASV_Count <- ASV_Count[order(-rowSums(ASV_Count[,2:col.end])),]
Class_Abundance <- Class_Abundance[order(-rowSums(Class_Abundance[,2:col.end])),]


write.csv(ASV_Count, file.path(path,  "08_Blast_results_UNITE_ASV_Count_Class.csv"))
write.csv(Class_Abundance, file.path(path,  "09_Blast_results_UNITE_Abundance_class.csv"))

beep(5)


######################################################################################################################################
############################# All phyla Abundance NO CLEANUP #########################################################################
######################################################################################################################################
CleanTable <- as.data.frame(fread(file.path(path, "04_Blast_results_UNITE_phylum.csv"), header = TRUE))

# find the first and last sample in table
col.start <- 2     # first sample after ASV Column
col.end <- (which( colnames(CleanTable)=="Sequence" ) - 1)   # last sample before Sequence
NrSamples <- (col.end - col.start + 1)
Samples <- colnames(CleanTable)[col.start:col.end]

# rewrite NAs in phylum column
for (i in 1:nrow(CleanTable)) {
  if(is.na(CleanTable$phylum[i])){
    CleanTable$phylum[i]="Unknown"
  }
}


###### list of matrices that consists of one matrix per phylum
Classes <- unique(CleanTable$phylum)
NrClasses <- length(Classes)
Classes_matrix <- list()
for (i in 1:NrClasses) {
  Classes_matrix[[i]] <- CleanTable[grepl(Classes[i], CleanTable$phylum),]
}


###### create and name tables
ASV_Count <- data.frame()
Class_Abundance <- data.frame()

#rownames
for (i in 1:NrClasses) {
  ASV_Count[i,1] <- Classes[i]
  Class_Abundance[i,1] <- Classes[i]
}

# Zeroes
for (i in 2:(NrSamples+1)) {
  for (j in 1:nrow(ASV_Count)) {
    ASV_Count[j,i] <- 0
    Class_Abundance[j,i] <- 0
  }
}

#colnames
colnames(ASV_Count) = c("Class", Samples)
colnames(Class_Abundance) = c("Class", Samples)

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

for (i in 1:NrClasses) {
  ASV_Count[i,1] <- Classes[i]
  Class_Abundance[i,1] <- Classes[i]
}

#new order
ASV_Count <- ASV_Count[order(-rowSums(ASV_Count[,2:col.end])),]
Class_Abundance <- Class_Abundance[order(-rowSums(Class_Abundance[,2:col.end])),]


write.csv(ASV_Count, file.path(path,  "08_Blast_results_ASV_Count_Phyla_noCleanup.csv"))
write.csv(Class_Abundance, file.path(path,  "09_Blast_results_Abundance_Phyla_noCleanup.csv"))

beep(5)


############################# All GENERA Abundance #########################################################################
CleanTable <- as.data.frame(fread(file.path(path, "07_Blast_results_UNITE_Rarefied.csv"), header = TRUE))

# find the first and last sample in table
col.start <- 2     # first sample after ASV Column
col.end <- (which( colnames(CleanTable)=="Sequence" ) - 1)   # last sample before Sequence
NrSamples <- (col.end - col.start + 1)
Samples <- colnames(CleanTable)[col.start:col.end]

# rewrite NAs in genus column
for (i in 1:nrow(CleanTable)) {
  if(is.na(CleanTable$genus[i])){
    CleanTable$genus[i]="Unknown"
  }
}


###### list of matrices that consists of one matrix per genus
Classes <- unique(CleanTable$genus)
NrClasses <- length(Classes)
Classes_matrix <- list()
for (i in 1:NrClasses) {
  Classes_matrix[[i]] <- CleanTable[grepl(Classes[i], CleanTable$genus),]
}


###### create and name tables
ASV_Count <- data.frame()
Class_Abundance <- data.frame()

#rownames
for (i in 1:NrClasses) {
  ASV_Count[i,1] <- Classes[i]
  Class_Abundance[i,1] <- Classes[i]
}

# Zeroes
for (i in 2:(NrSamples+1)) {
  for (j in 1:nrow(ASV_Count)) {
    ASV_Count[j,i] <- 0
    Class_Abundance[j,i] <- 0
  }
}

#colnames
colnames(ASV_Count) = c("genus", Samples)
colnames(Class_Abundance) = c("genus", Samples)

#take each submatrix (one per class) and count the non zeroes (=ASV count) and the abundance (read count)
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

for (i in 1:NrClasses) {
  ASV_Count[i,1] <- Classes[i]
  Class_Abundance[i,1] <- Classes[i]
}

#new order
#ASV_Count <- ASV_Count[order(-rowSums(ASV_Count[,2:col.end])),]
#Class_Abundance <- Class_Abundance[order(-rowSums(Class_Abundance[,2:col.end])),]


write.csv(ASV_Count, file.path(path,  "08_Blast_results_UNITE_ASV_Count_genus.csv"))
write.csv(Class_Abundance, file.path(path,  "09_Blast_results_UNITE_Abundance_genus.csv"))


##############################################################################################################
############# correct Taxonomy ###############################################################################
##############################################################################################################
#this part requires a correction of the taxonomy based on phylogenetic placement
path <- "D:/Dropbox/Chronosequence/ReAnalyse/Meng_et_al_2025/Fungi"

CleanTable <- as.data.frame(fread(file.path(path, "07_Blast_results_UNITE_Rarefied_Threshold.csv"), header = TRUE))

# find the first and last sample in table
col.start <- 2     # first sample after ASV Column
col.end <- (which( colnames(CleanTable)=="Sequence" ) - 1)   # last sample before Sequence
NrSamples <- (col.end - col.start + 1)
Samples <- colnames(CleanTable)[col.start:col.end]

#remove singletons
CleanTable <- CleanTable[rowSums(CleanTable[,col.start:col.end] > 0) > 1, ]


TAXONOMY <- as.data.frame(fread(file.path(path, "New_Taxonomy.csv"), sep="\t", header = TRUE))

CleanTable$NewTaxonomy <- NA
for (i in 1:nrow(TAXONOMY)) {
    TAXONOMY[i,2] <- gsub("\\s",  "", TAXONOMY[i,2])
    ASV_Nr <- str_split_1(TAXONOMY[i,2], "\\,")
    CleanTable$NewTaxonomy[match(ASV_Nr, as.integer(CleanTable$ASV_nr))] <- TAXONOMY[i,1]
}


write.csv(CleanTable, file.path(path,  "07_Blast_results_UNITE_Rarefied_corrected.csv"))

################################## manually changes may be applied before running
CleanTable <- as.data.frame(fread(file.path(path, "07_Blast_results_UNITE_Rarefied.csv"), header = TRUE))
CleanTable[,1] <-  NULL
CleanTable$NewTaxonomy<-NA
# rewrite NAs in NewTaxonomy column
for (i in 1:nrow(CleanTable)) {
  if(is.na(CleanTable$NewTaxonomy[i])){
    CleanTable$NewTaxonomy[i]=CleanTable$genus[i]
  }
}


###### list of matrices that consists of one matrix per NewTaxonomy
Classes <- unique(CleanTable$NewTaxonomy)
NrClasses <- length(Classes)
Classes_matrix <- list()
for (i in 1:NrClasses) {
  Classes_matrix[[i]] <- CleanTable[Classes[i] == CleanTable$NewTaxonomy,]
}


###### create and name tables
ASV_Count <- data.frame()
Class_Abundance <- data.frame()

#rownames
for (i in 1:NrClasses) {
  ASV_Count[i,1] <- Classes[i]
  Class_Abundance[i,1] <- Classes[i]
}

# Zeroes
for (i in 2:(NrSamples+1)) {
  for (j in 1:nrow(ASV_Count)) {
    ASV_Count[j,i] <- 0
    Class_Abundance[j,i] <- 0
  }
}

#colnames
colnames(ASV_Count) = c("NewTaxonomy", Samples)
colnames(Class_Abundance) = c("NewTaxonomy", Samples)

#take each submatrix (one per class) and count the non zeroes (=ASV count) and the abundance (read count)
for (i in 1:NrClasses) {       # for all phyla  
  SubMatrix <- Classes_matrix[[i]]
  for(j in col.start:col.end){ # for all samples
    Class_Abundance[i,j] <- sum(as.integer(SubMatrix[,j]))
  }
  ASV_Count[i,2:col.end] <- colSums(SubMatrix != 0)[2:col.end]
  print(paste(i, "/", NrClasses))
}

write.csv(Class_Abundance, file.path(path,  "08_Blast_results_UNITE_NewTax_Readcount_genus.csv"))

# transform to percent
for (i in 2:ncol(Class_Abundance)) {
  SUM <- sum(Class_Abundance[,i])
  for (j in 1:nrow(Class_Abundance)) {
    Class_Abundance[j,i] <- (100 * Class_Abundance[j,i]) / SUM
  }
  
}

for (i in 1:NrClasses) {
  ASV_Count[i,1] <- Classes[i]
  Class_Abundance[i,1] <- Classes[i]
}

#new order
ASV_Count <- ASV_Count[order(-rowSums(ASV_Count[,2:col.end])),]
Class_Abundance <- Class_Abundance[order(-rowSums(Class_Abundance[,2:col.end])),]


write.csv(ASV_Count, file.path(path,  "08_Blast_results_UNITE_NewTax_ASV_Count_genus.csv"))
write.csv(Class_Abundance, file.path(path,  "09_Blast_results_UNITE_NewTax_Abundance_genus.csv"))
