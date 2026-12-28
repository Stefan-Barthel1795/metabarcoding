# install.packages("Rtools")
# if (!requireNamespace("BiocManager", quietly=TRUE))
#   install.packages("BiocManager")
# BiocManager::install("dada2")
# # install package dependencies
# BiocManager::install(
#   c(
#     "Biostrings",
#     "GenomicFeatures",
#     "GenomicRanges",
#     "Rsamtools",
#     "IRanges",
#     "rtracklayer")
# )
# 
# install.packages("devtools")
# # install the current version of metablastr on your system
# devtools::install_github("drostlab/metablastr", build_vignettes = TRUE, dependencies = TRUE)
# 


#citation("taxonomizr")


library(dada2)
library(ShortRead)
library(Biostrings)
library(beepr)
library(stringr)
library(ggplot2)
library(data.table)
library(RcppParallel)
library("phyloseq")
library("mirlyn")
library("ape")
# library("DESeq2")
library(svglite)


path <- "D:/PATH"

#####################################################################################################################
#####################################################################################################################
#####################################################################################################################
beep(sound = 5)######################################################################################################
beep(sound = 5)########################## NCBI BLAST SPLIT ##########################################################
beep(sound = 5)######################################################################################################
#####################################################################################################################
#####################################################################################################################
#####################################################################################################################

start.time <- Sys.time()
setwd("E:/GenBankCORE") # place for nt DB
# copy fasta to DB directory, do blast and delete fasta
file.copy(file.path(path,  "UniqSeq.fasta"), "E:/GenBankCORE")


for(i in 0:92){
 if(i<10){
   blast.out <- system2("blastn", 
                        paste( 
                          paste0(" -db core_nt.0",i ," -query UniqSeq.fasta", 
                                                 " -perc_identity 75",
                                                 " -outfmt 6",
                                                 " -num_threads 19",
                                                 " -mt_mode 0",
                                                 " -qcov_hsp_perc 80",
                                                 " -max_target_seqs 30")
                          ), 
                        stdout=TRUE )
 }
  if(i>=10 && i<100){
    blast.out <- system2("blastn", 
                         paste( 
                           paste0(" -db core_nt.",i ," -query UniqSeq.fasta", 
                                  " -perc_identity 75",
                                  " -outfmt 6",
                                  " -num_threads 19",
                                  " -mt_mode 0",
                                  " -qcov_hsp_perc 80",
                                  " -max_target_seqs 30")
                         ), 
                         stdout=TRUE )
  }   
  
  # if(i>=100){
  #   blast.out <- system2("blastn", 
  #                        paste( 
  #                          paste0(" -db nt.",i ," -query UniqSeq.fasta", 
  #                                 " -perc_identity 75",
  #                                 " -outfmt 6",
  #                                 " -num_threads 19",
  #                                 " -mt_mode 0",
  #                                 " -qcov_hsp_perc 80",
  #                                 " -max_target_seqs 30")
  #                        ), 
  #                        stdout=TRUE )
  # }   
  if(length(blast.out)!=0){
    TABLE <- read.table(quote="" , sep='\t', textConnection(blast.out) ) # convert to table
    colnames(TABLE) <- c("qseqid", "sseqid", "pident", "length", "mismatch",
                         "gapopen", "qstart", "qend", "sstart", "send", "evalue", "bitscore")
    
    write.csv(TABLE, file.path(path, paste0("01_Blast_results_Genbank_",i,".csv")) )
    
    
  }else{
    print(paste0("no results found in nt.",i))
    
  }

  end.time <- Sys.time()
  time.taken <- round(end.time - start.time,2)
  print(paste0("time taken ", time.taken," core nt part ", i, "/91")) 
}

file.remove(file.path("E:/GenBankCORE/UniqSeq.fasta"))


end.time <- Sys.time()
time.taken <- round(end.time - start.time,2)
time.taken




#####################################################################################
######################## sort them by ASV, bitscore and E-value - take top 30 #######
#####################################################################################
temp <- list.files(path, full.names = TRUE, pattern = "01_Blast_results_Genbank_")
blast.out <- rbindlist(lapply(temp, fread), idcol = "file_name")
blast.out[, c(1, 2) := NULL] 

# 2. Extract ASV number and sort in place
blast.out[, ASV_nr := as.integer(str_split_fixed(qseqid, "_", 2)[, 2])]
setorder(blast.out, ASV_nr, -bitscore, evalue)

# 3. Use .SD to subset the top 100 rows per ASV group
blast.out.reduced <- blast.out[, head(.SD, 100), by = qseqid]

# }

write.csv(blast.out.reduced, file.path(path, "01_Blast_results_Genbank.csv"))

rm(blast.out, blast.out.reduced)

beep(sound = 5)


############################ Assign Species ################################################################
# only when ITS2 DB - only Accession numbers
#install.packages("taxonomizr")
library(taxonomizr)
library(tidyverse)


#make sure the drive you are using has enough space for the huge temp file, check directory: tempdir()
#note this will require a lot of hard drive space, bandwidth and time to process all the data from NCBI
#prepareDatabase('accessionTaxa.sql')

### Manual DB preparation
#getNamesAndNodes()
#getAccession2taxid()
#read.names.sql('names.dmp','accessionTaxa.sql')
#read.nodes.sql('nodes.dmp','accessionTaxa.sql')
#read.accession2taxid(list.files('.','accession2taxid.gz$'),'accessionTaxa.sql')

setwd("E:/Genbank")    # setting working directory

finished_table <- read.csv(file.path(path, "01_Blast_results_Genbank.csv"), header = TRUE)
accessions <- finished_table$sseqid

taxaId<-accessionToTaxa(accessions,"accessionTaxa.sql")

TaxRes <- getTaxonomy(taxaId,'accessionTaxa.sql')

finished_table <- cbind(finished_table, TaxRes)

#write.csv(finished_table, file.path(path,  "02_Blast_results_Genbank_TaxAssigned.csv"))

############################################ Own Sequences ###############################################################
TaxonomyTable <- read.csv(file.path("E:/Additional_Sequences_Taxonomy.csv"),
                          header = TRUE)


blast_result <- finished_table

idx <- fastmatch::fmatch(blast_result$sseqid, TaxonomyTable$id)

# rows that matched
ok <- !is.na(idx)

blast_result$superkingdom[ok] <- TaxonomyTable$superkingdom[idx[ok]]
blast_result$phylum[ok]       <- TaxonomyTable$phylum[idx[ok]]
blast_result$class[ok]        <- TaxonomyTable$class[idx[ok]]
blast_result$order[ok]        <- TaxonomyTable$order[idx[ok]]
blast_result$family[ok]       <- TaxonomyTable$family[idx[ok]]
blast_result$genus[ok]        <- TaxonomyTable$genus[idx[ok]]
blast_result$species[ok]      <- TaxonomyTable$species[idx[ok]]


write.csv(blast_result, file.path(path,  "02_Blast_results_Genbank_TaxAssigned.csv"))
beep(5)






######################## FASTA ASVs and table ############################################################
seqtab_READ <- as.data.frame(fread(file.path(path, "SeqTab.csv"), header = FALSE))
seqtab_READ_t <- t(seqtab_READ)

#blast results 
blast_result <- as.data.frame(fread(file.path(path, "02_Blast_results_Genbank_TaxAssigned.csv"), header = TRUE))


#ASV names
finished_table <- data.frame()
NrSeq <- nrow(seqtab_READ_t) - 1
finished_table <- data.frame(ASV = unique(blast_result$qseqid)[ seq_len(NrSeq)]) # vectorized


#asv abundance
finished_table[1:(nrow(seqtab_READ_t)-1),2:(ncol(seqtab_READ_t))] <- seqtab_READ_t[2:nrow(seqtab_READ_t),2:ncol(seqtab_READ_t)]


#add sequences
finished_table$Seq <- c(seqtab_READ_t[2:nrow(seqtab_READ_t),1])
colnames(finished_table) <- c("ASV", seqtab_READ_t[1,2:ncol(seqtab_READ_t)], "Sequence")
finished_table$Seq_length[1:nrow(finished_table)] <- width(as.character(finished_table$Sequence[1:nrow(finished_table)]))

colnames(finished_table) <- c("qseqid", seqtab_READ[2:nrow(seqtab_READ),1], "Sequence", "Seq_length")



#blast_result <- blast_result[order(blast_result$ASV_nr, -blast_result$NormBitscore ),]


# test if the result found is correct
invalid <- is.na(blast_result$species) |         # if no result
  grepl("uncultured organism|environmental sample|uncultured fungus|uncultured eukaryote|uncultured",   # if uncultured
        blast_result$species,
        ignore.case = TRUE)

blast_result$valid <- !invalid


# First valid hit per ASV
valid_hits <- blast_result[blast_result$valid, ]
first_valid <- valid_hits[!duplicated(valid_hits$qseqid), ] # duplicated takes the first and not the rest

# First hit overall per ASV (fallback)
first_any <- blast_result[!duplicated(blast_result$qseqid), ]

## take the first hit and if there was a better one with lower NB take that one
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
finished_table$ASV_nr <- as.integer(finished_table$ASV_nr)
finished_table <- finished_table[order(finished_table$ASV_nr),]
# NB - Normalized Bitscore = bitscor/ASV length
finished_table$NormBitscore[1:nrow(finished_table)] <- as.integer(finished_table$bitscore[1:nrow(finished_table)])/as.numeric(finished_table$Seq_length[1:nrow(finished_table)])
finished_table$valid <- NULL
finished_table <- as.matrix(finished_table)
write.csv(finished_table, file.path(path,  "03_Blast_results_Genbank_TaxAssigned_Selected.csv"))




#######################################################################################################################
#######################################################################################################################
############################### CLEAN UP ALGAE ########################################################################
#######################################################################################################################
#######################################################################################################################

RawTable <- as.data.frame(fread(file.path(path, "03_Blast_results_Genbank_TaxAssigned_Selected.csv"), header = TRUE))

#delete first col, remnant of previous processing
RawTable[,1] <-  NULL
DeletedTable <- matrix(data = NA, nrow = nrow(RawTable), ncol = (ncol(RawTable)+1) )
CleanTable   <- matrix(data = NA, nrow = nrow(RawTable), ncol = (ncol(RawTable)+1) )
Counter_Clean <- 1
Counter_Delete <- 1

RawTable <- cbind(RawTable, Bitscore = NA)
colnames(RawTable)[ncol(RawTable)] <- c("NormBitscore")


colnames(DeletedTable) <- colnames(RawTable)
colnames(CleanTable)   <- colnames(RawTable)




# find the first and last sample in table
col.start <- (which( colnames(CleanTable)=="ASV" ) + 1)     # first sample after ASV Column
col.end <- (which( colnames(CleanTable)=="Sequence" ) - 1)   # last sample before Sequence


for (i in 1:nrow(RawTable)) {
  if (    grepl("Chlorophyceae", RawTable$class[i]) ||
          grepl("Trebouxiophyceae", RawTable$class[i]) ||
          grepl("Prasinophyceae", RawTable$class[i]) ||
          grepl("Dinophyceae", RawTable$class[i]) ||
          grepl("Bacillariophyceae", RawTable$class[i]) ||
          grepl("Eustigmatophyceae", RawTable$class[i]) ||
          grepl("Synurophyceae", RawTable$class[i]) ||
          grepl("Klebsormidiophyceae", RawTable$class[i]) ||
          grepl("Chlorophyta", RawTable$class[i]) ||
          grepl("Euglenozoa ", RawTable$class[i]) ||
          grepl("Glaucocystophyceae", RawTable$class[i]) ||
          grepl("Xanthophyceae", RawTable$class[i]) ||
          grepl("Florideophyceae", RawTable$class[i]) ||
          grepl("Ulvophyceae", RawTable$class[i]) ||
          grepl("Pleurastrophyceae", RawTable$class[i])||
          grepl("Bacillariophyta", RawTable$phylum [i])||
          grepl("Cyanophyceae", RawTable$class[i])||
          grepl("Oscillatoriophycideae", RawTable$class[i])||
          grepl("Phaeophyceae", RawTable$class[i])||
          grepl("Chrysophyceae", RawTable$class[i])||
          grepl("Euglenophyceae", RawTable$class[i])||
          grepl("Euglenida", RawTable$class[i])||
          grepl("Chlorodendrophyceae", RawTable$class[i])||
          grepl("Chlamydiales", RawTable$class[i])||
          grepl("Raphidophyceae", RawTable$class[i])||
          grepl("Zygnemophyceae", RawTable$class[i])||
          grepl("Zygnematophyceae", RawTable$class[i])||
          grepl("Rhodophyta", RawTable$phylum[i])||
          grepl("Cyanobacteria", RawTable$class[i])||
          grepl("Dictyochophyceae", RawTable$class[i])||
          grepl("Mediophyceae", RawTable$class[i])||
          grepl("Cryptophyceae", RawTable$class[i])||
          grepl("Chlorophyta", RawTable$phylum[i])||
          grepl("Cyanobacteriota", RawTable$phylum[i])||
          grepl("uncultured alga", RawTable$species[i])
  ) 
  { 
    for (k in 1:ncol(RawTable)) {
      CleanTable[Counter_Clean, k] = RawTable[i,k]
    }
    Counter_Clean <- Counter_Clean + 1
  }else{
    for (k in 1:ncol(RawTable)) {
      DeletedTable[Counter_Delete,k] = RawTable[i,k]
    }
    Counter_Delete <- Counter_Delete + 1
  }
  
  print(paste(i, "/", nrow(RawTable)))
}


############# sorting ###########################################################
CleanTable <- as.data.frame(CleanTable[1:(match(NA, CleanTable[,1])-1),])
CleanTable <- CleanTable[ order(CleanTable$class, CleanTable$order, CleanTable$family, CleanTable$genus), ]
DeletedTable <- as.data.frame(DeletedTable[1:match(NA, DeletedTable[,1])-1,])
DeletedTable <- DeletedTable[ order(DeletedTable$class, DeletedTable$order, DeletedTable$family, DeletedTable$genus), ]

write.csv(CleanTable, file.path(path,  "04_Blast_results_Genbank_Algae.csv"))
write.csv(DeletedTable, file.path(path,  "05_Blast_results_Genbank_NonAlgae.csv"))



#######################################################################################################################
#######################################################################################################################
############################ NORMALIZE ################################################################################
#######################################################################################################################
#######################################################################################################################


RawTable <- as.data.frame(fread(file.path(path, "04_Blast_results_Genbank_Algae.csv"), header = TRUE))

#######################################################################################################################
################# Rarefy ##############################################################################################
#######################################################################################################################
#delete first col, remnant of previous processing
RawTable[,1] <-  NULL
#colnames(RawTable)[1] <- c("ASV")

ASV_TABLE <- as.matrix(RawTable[ ,2:(which(colnames(RawTable) == "Sequence")-1)])
rownames(ASV_TABLE) <- RawTable[,1]

TAX_TABLE <- as.matrix( RawTable[ , (which(colnames(RawTable) == "Sequence")):ncol(RawTable)] )
rownames(TAX_TABLE) <- RawTable[,1]

OTU = otu_table(ASV_TABLE, taxa_are_rows = TRUE)
TAX = tax_table(TAX_TABLE)

physeq_Data = phyloseq(OTU, TAX)

SPLIT <- c()
for (i in 1:length(sample_names(physeq_Data)) ) {
  SPLIT[i] <-  str_split_1(sample_names(physeq_Data)[i], "_R1")[[1]]
}

sampledata = sample_data(data.frame(
  SAMPLE = SPLIT,
  row.names=sample_names(physeq_Data),
  stringsAsFactors=FALSE
))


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




############################## rarefy with phyloseq ###################################################################
physeq_Data = phyloseq(OTU, TAX, sampledata)
sample_names(physeq_Data) <- SPLIT
physeq_Data_RAREFY <- rarefy_even_depth(physeq_Data,
                                        sample.size = min(sample_sums(physeq_Data)), #min(sample_sums(physeq_Data))
                                        rngseed = TRUE,
                                        replace = FALSE,
                                        trimOTUs = TRUE,
                                        verbose = TRUE
)
FINAL_TABLE <- cbind(data.frame(otu_table(physeq_Data_RAREFY)), data.frame(tax_table(physeq_Data_RAREFY)))
write.csv(FINAL_TABLE, file.path(path,  "06_Blast_results_Genbank_Algae_Rarefied.csv"))



#######################################################################################################################
################# THRESHOLD ###########################################################################################
#######################################################################################################################
RawTable <- as.data.frame(fread(file.path(path, "06_Blast_results_Genbank_Algae_Rarefied.csv"), header = TRUE))

colnames(RawTable)[1] <- c("ASV")
DeletedTable <- matrix(data = NA, nrow = 0, ncol = ncol(RawTable) )
CleanTable   <- matrix(data = NA, nrow = 0, ncol = ncol(RawTable) )
colnames(DeletedTable) <- c(colnames(RawTable))
colnames(CleanTable)   <- c(colnames(RawTable))

# find the  last sample in table
col.end <- (which( colnames(RawTable)=="Sequence" ) - 1)   # last sample before Sequence

#threshold:  0.1 % of ASVs in sample and absent in all other samples -> Set to 0 counts !
# Row_Sums <- c()
# for (i in 1:nrow(RawTable)) {
#   Row_Sums[i] <- sum(RawTable[i, 2:col.end])
# }

for (i in 2:col.end) {
  SUM<- sum(RawTable[1:nrow(RawTable),i])
  for (j in 1:nrow(RawTable)) {
    if(  ( (RawTable[j,i]*100) / SUM ) <= 0.1 ){ #0.1    #&& Row_Sums[j] - RawTable[j,i] == 0 
      RawTable[j,i] = 0
    }
  }
  print(paste((i-1), "/", (col.end-1)))
}


for (i in 1:nrow(RawTable)) {
  
  if(sum(RawTable[i,2:col.end]) != 0){
    CleanTable <- rbind(CleanTable, RawTable[i,])
  }else{
    DeletedTable <- rbind(DeletedTable, RawTable[i,])
  }
  
  print(paste(i, "/", nrow(RawTable)))
}

write.csv(CleanTable, file.path(path,  "07_Blast_results_Genbank_Algae_Threshold.csv"))

old.delete <- as.data.frame(fread(file.path(path, "05_Blast_results_Genbank_NonAlgae.csv"), header = TRUE))
old.delete[,1] <-  NULL
colnames(old.delete) <- colnames(DeletedTable)
DeletedTable <- rbind(DeletedTable, old.delete)
write.csv(DeletedTable, file.path(path,  "05_Blast_results_Genbank_NonAlgae.csv"))






#######################################################################################################################
#######################################################################################################################
############################### ASV count and Class Abundance #########################################################
#######################################################################################################################
#######################################################################################################################
#CleanTable <- as.data.frame(fread(file.path(path, "4_Blast_results_Algae.csv"), header = TRUE))
CleanTable <- as.data.frame(fread(file.path(path, "07_Blast_results_Genbank_Algae_Threshold.csv"), header = TRUE))

# find the first and last sample in table
col.start <- 2     # first sample after ASV Column
col.end <- (which( colnames(CleanTable)=="Sequence" ) - 1)   # last sample before Sequence
NrSamples <- (col.end - col.start + 1)
Samples <- colnames(CleanTable)[col.start:col.end]





# # rewrite NAs in class column
# for (i in 1:nrow(CleanTable)) {
#   if(is.na(CleanTable$phylum[i])){
#     CleanTable$phylum[i]="Unknown"
#   }
# }

# rewrite NAs in class column
for (i in 1:nrow(CleanTable)) {
  if(is.na(CleanTable$class[i])||grepl("NA",CleanTable$class[i])){
    
    if(grepl("Cercozoa",CleanTable$class[i])){
      CleanTable$class[i]= CleanTable$order
      if(is.na(CleanTable$class[i])){
        CleanTable$class[i]= "other Cercozoa"
      }
    }
    
    # if still unknown
    if(is.na(CleanTable$class[i])||grepl("NA",CleanTable$class[i])){CleanTable$class[i]="Unknown"}
  }
}
###### list of matrices that consists of one matrix per phylum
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


write.csv(ASV_Count, file.path(path,  "08_Blast_results_Genbank_ASV_Count_Algae.csv"))
write.csv(Class_Abundance, file.path(path,  "09_Blast_results_Genbank_Class_Abundance_Algae.csv"))

beep(5)




#######################################################################################################################
#######################################################################################################################
############################### All Phyla #############################################################################
#######################################################################################################################
#######################################################################################################################

RawTable <- as.data.frame(fread(file.path(path, "03_Blast_results_Genbank_TaxAssigned_Selected.csv"), header = TRUE))

#delete first col, remnant of previous processing
RawTable[,1] <-  NULL
DeletedTable <- matrix(data = NA, nrow = nrow(RawTable), ncol = (ncol(RawTable)+1) )
CleanTable   <- matrix(data = NA, nrow = nrow(RawTable), ncol = (ncol(RawTable)+1) )
Counter_Clean <- 1
Counter_Delete <- 1

RawTable <- cbind(RawTable, Bitscore = NA)
colnames(RawTable)[ncol(RawTable)] <- c("NormBitscore")


colnames(DeletedTable) <- colnames(RawTable)
colnames(CleanTable)   <- colnames(RawTable)


# find the first and last sample in table
col.start <- 2#(which( colnames(CleanTable)=="ASV" ) + 1)     # first sample after ASV Column
col.end <- (which( colnames(CleanTable)=="Sequence" ) - 1)   # last sample before Sequence

# find unwanted groups
for (i in 1:nrow(RawTable)) {
  if (    grepl("Polypodiopsida", RawTable$class[i]) ||
          grepl("Pinopsida", RawTable$class[i]) ||
          grepl("Magnoliopsida", RawTable$class[i]) ||
          grepl("Bryopsida", RawTable$class[i]) ||
          grepl("Annelida", RawTable$phylum[i]) ||
          grepl("Nematoda", RawTable$phylum[i]) ||
          grepl("Arthropoda", RawTable$phylum[i]) ||
          grepl("Tardigrada", RawTable$phylum[i]) ||
          grepl("Rotifera", RawTable$phylum[i]) ||
          grepl("Porifera", RawTable$phylum[i]) ||
          grepl("Platyhelminthes", RawTable$phylum[i]) ||
          grepl("Cnidaria", RawTable$phylum[i]) ||
          grepl("Chordata", RawTable$phylum[i]) ||
          grepl("Nematoda", RawTable$phylum[i])    
          
  ) 
  { 
    for (k in 1:ncol(RawTable)) {
      DeletedTable[Counter_Delete,k] = RawTable[i,k]
    }
    Counter_Delete <- Counter_Delete + 1
  }else{
    for (k in 1:ncol(RawTable)) {
      CleanTable[Counter_Clean, k] = RawTable[i,k]
    }
    Counter_Clean <- Counter_Clean + 1
  }
  
  print(paste(i, "/", nrow(RawTable)))
}

############################# NB - Normalized Bitscore ##########################

CleanTable <- as.data.frame(CleanTable[1:(Counter_Clean-1),])
for (i in 1:nrow(CleanTable)) {
  CleanTable$NormBitscore[i] = as.numeric(CleanTable$bitscore[i])/as.numeric(CleanTable$Seq_length[i])
}

DeletedTable <- as.data.frame(DeletedTable[1:(Counter_Delete-1),])
for (i in 1:nrow(DeletedTable)) {
  DeletedTable$NormBitscore[i] = as.numeric(DeletedTable$bitscore[i])/as.numeric(DeletedTable$Seq_length[i])
}


#delete NAs
CleanTable <- CleanTable[CleanTable$qseqid[]!="NA",]
CleanTable <- CleanTable[!is.na(CleanTable$qseqid[]),]
DeletedTable <- DeletedTable[DeletedTable$qseqid[]!="NA",]
DeletedTable <- DeletedTable[!is.na(DeletedTable$qseqid[]),]

############# sorting ###########################################################
CleanTable <- CleanTable[ with(CleanTable, order(CleanTable$phylum, CleanTable$class, CleanTable$order, CleanTable$family, CleanTable$genus)), ]
DeletedTable <- DeletedTable[ with(DeletedTable, order(DeletedTable$phylum, DeletedTable$class, DeletedTable$order, DeletedTable$family, DeletedTable$genus)), ]

write.csv(CleanTable, file.path(path,  "10_Blast_results_Genbank_Clean.csv"))
write.csv(DeletedTable, file.path(path,  "11_Blast_results_Genbank_Deleted.csv"))



#######################################################################################################################
#######################################################################################################################
############################ NORMALIZE ################################################################################
#######################################################################################################################
#######################################################################################################################


RawTable <- as.data.frame(fread(file.path(path, "10_Blast_results_Genbank_Clean.csv"), header = TRUE))

#######################################################################################################################
################# Rarefy ##############################################################################################
#######################################################################################################################
#delete first col, remnant of previous processing
RawTable[,1] <-  NULL
#colnames(RawTable)[1] <- c("ASV")

ASV_TABLE <- as.matrix(RawTable[ ,2:(which(colnames(RawTable) == "Sequence")-1)])
rownames(ASV_TABLE) <- RawTable[,1]

TAX_TABLE <- as.matrix( RawTable[ , (which(colnames(RawTable) == "Sequence")):ncol(RawTable)] )
rownames(TAX_TABLE) <- RawTable[,1]

OTU = otu_table(ASV_TABLE, taxa_are_rows = TRUE)
TAX = tax_table(TAX_TABLE)

physeq_Data = phyloseq(OTU, TAX)

SPLIT <- c()
for (i in 1:length(sample_names(physeq_Data)) ) {
  SPLIT[i] <-  str_split_1(sample_names(physeq_Data)[i], "_R1")[[1]]
}

sampledata = sample_data(data.frame(
  SAMPLE = SPLIT,
  row.names=sample_names(physeq_Data),
  stringsAsFactors=FALSE
))


# ################################ Vizualizing libsize #################################################################
# # NEEDS Tree for data conversion, but data is not used for calculation, so random tree will do the trick
# random_tree = rtree(ntaxa(physeq_Data), rooted=TRUE, tip.label=taxa_names(physeq_Data))
# 
# physeq_Data = phyloseq(OTU, TAX, random_tree, sampledata)
# sample_names(physeq_Data) <- SPLIT
# # Creation of rarefaction curve data frame
# Rarefy_whole_rep_example <- rarefy_whole_rep(physeq_Data, rep = 10)
# 
# #Visualization of rarefaction curve
# Rarecurve_ex <- rarecurve(Rarefy_whole_rep_example, sample = "Sample")
# Rarecurve_ex
# 
# ggsave(file.path(path,"RarefactioncurvePhyla.svg"), plot = last_plot(),  scale = 0.5,
#        limitsize = FALSE,
#        dpi = 300, width = 800, height = 450, units = c("mm")
# )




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
write.csv(FINAL_TABLE, file.path(path,  "11_Blast_results_Genbank_AllPhyla_Rarefied.csv"))



#######################################################################################################################
################# THRESHOLD ###########################################################################################
#######################################################################################################################
RawTable <- as.data.frame(fread(file.path(path, "11_Blast_results_Genbank_AllPhyla_Rarefied.csv"), header = TRUE))

colnames(RawTable)[1] <- c("ASV")
DeletedTable <- matrix(data = NA, nrow = 0, ncol = ncol(RawTable) )
CleanTable   <- matrix(data = NA, nrow = 0, ncol = ncol(RawTable) )
colnames(DeletedTable) <- c(colnames(RawTable))
colnames(CleanTable)   <- c(colnames(RawTable))

# find the  last sample in table
col.end <- (which( colnames(RawTable)=="Sequence" ) - 1)   # last sample before Sequence

#threshold:  0.1 % of ASVs in sample and absent in all other samples -> Set to 0 counts !
Row_Sums <- c()
for (i in 1:nrow(RawTable)) {
  Row_Sums[i] <- sum(RawTable[i, 2:col.end])
}

for (i in 2:col.end) {
  SUM<- sum(RawTable[1:nrow(RawTable),i])
  for (j in 1:nrow(RawTable)) {
    if(  ( (RawTable[j,i]*100) / SUM ) <= 0.1 ){ #&& Row_Sums[j] - RawTable[j,i] == 0 
      RawTable[j,i] = 0
    }
  }
  print(paste((i-1), "/", (col.end-1)))
}


for (i in 1:nrow(RawTable)) {
  
  if(sum(RawTable[i,2:col.end]) != 0){
    CleanTable <- rbind(CleanTable, RawTable[i,])
  }else{
    DeletedTable <- rbind(DeletedTable, RawTable[i,])
  }
  
  print(paste(i, "/", nrow(RawTable)))
}

write.csv(CleanTable, file.path(path,  "12_Blast_results_Genbank_Threshold.csv"))

old.delete <- as.data.frame(fread(file.path(path, "11_Blast_results_Genbank_Deleted.csv"), header = TRUE))
old.delete[,1] <-  NULL
colnames(old.delete) <- colnames(DeletedTable)
DeletedTable <- rbind(DeletedTable, old.delete)
write.csv(DeletedTable, file.path(path,  "11_Blast_results_Genbank_Deleted.csv"))





#######################################################################################################################
############################################# PHYLA ###################################################################
############################### ASV count and Class Abundance #########################################################
#######################################################################################################################
#######################################################################################################################
CleanTable <- as.data.frame(fread(file.path(path, "12_Blast_results_Genbank_Threshold.csv"), header = TRUE))
# find the first and last sample in table
col.start <- 2     # first sample after ASV Column
col.end <- (which( colnames(CleanTable)=="Sequence" ) - 1)   # last sample before Sequence
NrSamples <- (col.end - col.start + 1)
Samples <- colnames(CleanTable)[col.start:col.end]



# rewrite NAs in phylum column
for (i in 1:nrow(CleanTable)) {
  if(is.na(CleanTable$phylum[i])| CleanTable$phylum[i] == "NA"){
    if(grepl("Xanthophyceae",CleanTable$class[i])){ 
      CleanTable$phylum[i]="Xanthophyceae"
    }
    
    if(grepl("fungus",CleanTable$species[i]) ||
       grepl("fungal",CleanTable$species[i]) ||
       grepl("eukaryotic picoplankton environmental sample",CleanTable$species[i])
    ){
      CleanTable$phylum[i]="Fungi"
    }
    
    if(grepl("Viridiplantae",CleanTable$species[i]) ){
      CleanTable$phylum[i]="Streptophyta"
    }
    
    if(grepl("Dinophyceae",CleanTable$class[i])){
      CleanTable$phylum[i]="Alveolata"
    }
    
    if(grepl("Eustigmatophyceae",CleanTable$class[i])){
      CleanTable$phylum[i]="Eustigmatophyceae"
    }
    if(grepl("Synurophyceae",CleanTable$class[i])){
      CleanTable$phylum[i]="Chrysophyceae"
    }
    
    if(grepl("Chrysophyceae",CleanTable$class[i])){
      CleanTable$phylum[i]="Chrysophyceae"
    }
    
    # if still unknown
    if(is.na(CleanTable$phylum[i])|  CleanTable$phylum[i] == "NA"){CleanTable$phylum[i]="Unknown"}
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
colnames(ASV_Count) = c("phylum", Samples)
colnames(Class_Abundance) = c("phylum", Samples)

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


write.csv(ASV_Count, file.path(path,  "13_Blast_results_Genbank_ASV_Count_phyla.csv"))
write.csv(Class_Abundance, file.path(path,  "14_Blast_results_Genbank_Abundance_phyla.csv"))

beep(5)


############################# All GENERA Abundance #########################################################################
CleanTable <- as.data.frame(fread(file.path(path, "07_Blast_results_Genbank_Algae_Threshold.csv"), header = TRUE))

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
ASV_Count <- ASV_Count[order(-rowSums(ASV_Count[,2:col.end])),]
Class_Abundance <- Class_Abundance[order(-rowSums(Class_Abundance[,2:col.end])),]


write.csv(ASV_Count, file.path(path,  "08_Blast_results_GenBank_ASV_Count_genus.csv"))
write.csv(Class_Abundance, file.path(path,  "09_Blast_results_GenBank_Abundance_genus.csv"))


