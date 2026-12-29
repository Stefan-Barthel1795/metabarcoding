library(data.table)
library(stringr)
#library(readr)
library("roperators")
library(dplyr)
library(purrr)
library(seqinr)
library(Biostrings)
library(tidyverse)


path <- "C:/Users/PATH"

blast_result <- read.tsv(file.path(path, "Needles_NEW_260731-0040_corrected_18S_16S_counts.tsv"))

blast_result <- blast_result[order(blast_result$Taxonomy ), ]

fwrite(blast_result, file.path(path, "BAE_results.csv"))



#redo taxonomy
#merge 16S and 18S
ASV_16S <- readDNAStringSet(file.path(path, "260730-2237.Needles_NEW.16S.dna-sequences.fasta"), format="fasta",
          nrec=-1L, skip=0L, seek.first.rec=FALSE,
          use.names=TRUE, with.qualities=FALSE)
ASV_18S <- readDNAStringSet(file.path(path, "260730-2313.Needles_NEW.18S.dna-sequences.fasta"), format="fasta",
        nrec=-1L, skip=0L, seek.first.rec=FALSE,
        use.names=TRUE, with.qualities=FALSE)

AllASVs <- c(ASV_16S, ASV_18S)

writeXStringSet(AllASVs, file.path(path, "UniqSeq.fasta"), append =  FALSE)



#####################################################################################################################
###################################### SILVA ########################################################################
#####################################################################################################################
start.time <- Sys.time()

# output 6 is table
setwd("E:/SILVA/SILVA99") # place for nt DB


######## Split FASTA that is too big ####################
ASVs <- readDNAStringSet(file.path(path,  "UniqSeq.fasta"),
     format="fasta",
     nrec=-1L, 
     skip=0L, 
     seek.first.rec=FALSE,
     use.names=TRUE, 
     with.qualities=FALSE)

END <- FALSE
k <- 0
while(!END){
  i <- 1+(k*10000)
  k <- k+1
  if(!length(ASVs)<(i+9999)){
    ASV_part <- ASVs[i:(i+9999)]
  }else{
    ASV_part <- ASVs[i:length(ASVs)]
    END <- TRUE
  }
  writeXStringSet(ASV_part, file.path(path,  paste0("UniqSeq_",k,".fasta") ), append =  FALSE)
  
  # copy fasta to DB directory, do blast and delete fasta
  file.copy(file.path(path,  paste0("UniqSeq_",k,".fasta")),"E:/SILVA/SILVA99")
  
  blast.out <- system2("blastn", paste(" -db SILVA_138_NR99 -query ",paste0("UniqSeq_",k,".fasta"), " -perc_identity 70 -outfmt 6 -num_threads 22 -mt_mode 0 -max_target_seqs 30"), stdout=TRUE )
  
  file.remove(file.path("E:/SILVA/SILVA99",  paste0("UniqSeq_",k,".fasta")) )
  
  
  
  TABLE <- read.table(quote="" , sep='\t', textConnection(blast.out) ) # convert to table
  colnames(TABLE) <- c("qseqid", "sseqid", "pident", "length", "mismatch",
         "gapopen", "qstart", "qend", "sstart", "send", "evalue", "bitscore")
  
  write.csv(TABLE, file.path(path, paste0("01_Blast_results_SILVA_", k, ".csv")) )
  end.time <- Sys.time()
  time.taken <- round(end.time - start.time,2)
  print(paste0("time taken ", time.taken)) 
  
  
}

rm(ASVs, ASV_part)



end.time <- Sys.time()
time.taken <- round(end.time - start.time,2)
time.taken



#####################################################################################
######################## sort them by ASV, bitscore and E-value - take top 30 #######
#####################################################################################
temp <- list.files(path, full.names = TRUE, pattern = "1_Blast_results_SILVA_")
blast.out <- rbindlist(lapply(temp, fread), idcol = "file_name")
blast.out[, c(1, 2) := NULL] 

# 2. Extract ASV number and sort in place
blast.out[, ASV_nr := as.integer(str_split_fixed(qseqid, "_", 2)[, 2])]
setorder(blast.out, ASV_nr, -bitscore, evalue)

# 3. Use .SD to subset the top 30 rows per ASV group
blast.out.reduced <- blast.out[, head(.SD, 30), by = qseqid]


write.csv(blast.out.reduced, file.path(path, "01_Blast_results_SILVA.csv"))

rm(blast.out, blast.out.reduced)

beep(sound = 5)


#####################################################################################################################
######################################### TAXONOMY ##################################################################
#####################################################################################################################

blast_result <- as.data.frame(fread(file.path(path, "01_Blast_results_SILVA.csv"), header = TRUE))
TaxonomyTable <- as.data.frame(fread(file.path("E:/SILVA/SILVA99/taxmap_slv_ssu_ref_nr_138.2.csv"), sep = ",",header = TRUE))


idx <- fastmatch::fmatch(blast_result$sseqid, TaxonomyTable$primaryAccession)

# rows that matched
ok <- !is.na(idx)

blast_result$path2[ok] <- TaxonomyTable$path[idx[ok]]
blast_result$organism_name[ok] <- TaxonomyTable$organism_name[idx[ok]]
blast_result$path[ok] <- paste0(blast_result$path2,blast_result$organism_name[ok] )
blast_result$taxid[ok] <- TaxonomyTable$taxid[idx[ok]]


fwrite(blast_result, file.path(path,  "02_Blast_results_SILVA_TaxAssigned.csv"))
beep(5)


#####################################################################################################################
######################################### PR2 #######################################################################
#####################################################################################################################

start.time <- Sys.time()

# output 6 is table
setwd("E:/PR2") # place for nt DB

# copy fasta to DB directory, do blast and delete fasta
file.copy(file.path(path,  "UniqSeq.fasta"), "E:/PR2")

blast.out <- system2("blastn", paste(" -db pr2 -query UniqSeq.fasta -perc_identity 70 -outfmt 6 -num_threads 22 -mt_mode 2 -max_target_seqs 30"), stdout=TRUE )

file.remove(file.path("E:/PR2",  "UniqSeq.fasta"))


end.time <- Sys.time()
time.taken <- round(end.time - start.time,2)
time.taken

TABLE <- read.table(quote="" , sep='\t', textConnection(blast.out) ) # convert to table
colnames(TABLE) <- c("qseqid", "sseqid", "pident", "length", "mismatch",
                      "gapopen", "qstart", "qend", "sstart", "send", "evalue", "bitscore")

write.csv(TABLE, file.path(path, "01_Blast_results_PR2.csv"))
beep(sound = 5)


#####################################################################################################################
######################################### TAXONOMY ##################################################################
#####################################################################################################################
blast_result <- read.csv(file.path(path, "01_Blast_results_PR2.csv"), header = TRUE)
TaxonomyTable <- read.csv(file.path("E:/PR2/pr2_taxonomy.csv"), sep = ",",
      header = TRUE)


idx <- fastmatch::fmatch(blast_result$sseqid, TaxonomyTable$primaryAccession)

# rows that matched
ok <- !is.na(idx)

blast_result$path[ok] <- TaxonomyTable$path[idx[ok]]

write.csv(blast_result, file.path(path,  "02_Blast_results_PR2_TaxAssigned.csv"))
beep(5)


#####################################################################################
######################## sort them by ASV, bitscore and E-value - take top 30 #######
#####################################################################################

SILVA_res <- as.data.frame(fread(file.path(path, "02_Blast_results_SILVA_TaxAssigned.csv"), header = TRUE))
SILVA_res$Database <- "SILVA"
PR2_res   <- as.data.frame(fread(file.path(path, "02_Blast_results_PR2_TaxAssigned.csv"), header = TRUE))
PR2_res$Database <- "PR2"
combined_Table <- full_join(SILVA_res, PR2_res)

setorder(combined_Table, qseqid, -bitscore, evalue)

# 3. Use .SD to subset the top 30 rows per ASV group
combined_Table <- as.data.table(combined_Table)
combined_Table.reduced <- combined_Table[, head(.SD, 30), by = qseqid]


write.csv(combined_Table.reduced, file.path(path, "01_Blast_results_All.csv"))

rm(blast.out, blast.out.reduced)


##############################################################################################################
# combine old and new taxonomy ################################################################################
##############################################################################################################
seqtab_READ <- as.data.frame(fread(file.path(path, "BAE_results.csv"), header = TRUE))

#add sequences
ASVs <- readDNAStringSet(file.path(path, "UniqSeq.fasta"), format="fasta",
                            nrec=-1L, skip=0L, seek.first.rec=FALSE,
                            use.names=TRUE, with.qualities=FALSE)

seqtab_READ$Seq <- as.character(ASVs[match(seqtab_READ$ASV_hash, names(ASVs))] )

colnames(seqtab_READ) <- c("qseqid", colnames(seqtab_READ)[2:(ncol(seqtab_READ)-1)], "Sequence")


#blast results 
blast_result <- as.data.frame(fread(file.path(path, "01_Blast_results_All.csv"), header = TRUE))


# test if the result found is correct
invalid <- is.na(blast_result$path) 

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
  seqtab_READ,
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
write.csv(finished_table, file.path(path,  "03_Blast_results_TaxAssigned_Selected.csv"))


#############################################################################################
#############################################################################################
########### add Phylum  #####################################################################
#############################################################################################
#############################################################################################
blast_result <- read.csv(file.path(path, "03_Blast_results_TaxAssigned_Selected_manual.csv"), header = TRUE)

blast_result <- blast_result[!is.na(blast_result$path),]

#Bacteria;Pseudomonadota;Alphaproteobacteria;Sphingomonadales;Sphingomonadaceae;Sphingomonas;
taxonomy_raw_SILVA <- blast_result[blast_result$Database=="SILVA",]
# Split into a matrix with exactly 7 columns
tax_matrix <- str_split_fixed(taxonomy_raw_SILVA$path, ";", 7)

# Convert empty strings to NA
tax_matrix[tax_matrix == ""] <- NA

# Assign directly to your dataframe columns
taxonomy_raw_SILVA$kingdom <- tax_matrix[, 1]
taxonomy_raw_SILVA$phylum  <- tax_matrix[, 2]
taxonomy_raw_SILVA$class   <- tax_matrix[, 3]
taxonomy_raw_SILVA$order   <- tax_matrix[, 4]
taxonomy_raw_SILVA$family  <- tax_matrix[, 5]
taxonomy_raw_SILVA$genus   <- tax_matrix[, 6]
taxonomy_raw_SILVA$species <- tax_matrix[, 7]


# k:Eukaryota,d:Amoebozoa,p:Evosea-Evosea_X,c:Variosea,o:Variosea_X,f:Filamoebidae,g:Filamoeba,s:Filamoeba_sp.
taxonomy_raw_PR2 <- blast_result[blast_result$Database=="PR2",]

# Split into a matrix with exactly 8 columns
tax_matrix <- str_split_fixed(taxonomy_raw_PR2$path, "\\,", 8)

# Convert empty strings to NA
tax_matrix[tax_matrix == ""] <- NA
taxonomy_raw_PR2$kingdom <- tax_matrix[, 1]
taxonomy_raw_PR2$domain  <- tax_matrix[, 2]
taxonomy_raw_PR2$phylum  <- tax_matrix[, 3]
taxonomy_raw_PR2$class   <- tax_matrix[, 4]
taxonomy_raw_PR2$order   <- tax_matrix[, 5]
taxonomy_raw_PR2$family  <- tax_matrix[, 6]
taxonomy_raw_PR2$genus   <- tax_matrix[, 7]
taxonomy_raw_PR2$species <- tax_matrix[, 8]


blast_result <- full_join(taxonomy_raw_PR2, taxonomy_raw_SILVA)



setorder(blast_result, kingdom, phylum, class, order, family, genus, species )
fwrite(blast_result, file.path(path,  "04_Blast_results_phylum.csv"))


#######################################################################################################################
################# Rarefy ##############################################################################################
#######################################################################################################################
library("phyloseq")
library("mirlyn")
library("ape")

RawTable <- as.data.frame(fread(file.path(path, "04_Blast_results_phylum.csv"), header = TRUE))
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
otu_table(physeq_Data) <- round(otu_table(physeq_Data))
physeq_filtered <- prune_samples(sample_sums(physeq_Data) > 0, physeq_Data)
physeq_Data_RAREFY <- rarefy_even_depth(physeq_filtered,
                                        sample.size = min(sample_sums(physeq_filtered)), #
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


######################### Phyla count ###############################################################################################
CleanTable <- as.data.frame(fread(file.path(path, "07_Blast_results_UNITE_Rarefied.csv"), header = TRUE))

# find the first and last sample in table
col.start <- (which( colnames(CleanTable)=="Taxonomy" ) + 1)    # first sample after taxonomy Column
col.end   <- (which( colnames(CleanTable)=="Sequence" ) - 1)   # last sample before Sequence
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

#take each submatrix (one per phylum) and count the non zeroes (=ASV count) and the abundance (read count)
for (i in 1:NrClasses) {       # for all phyla  
  SubMatrix <- Classes_matrix[[i]]
  SubMatrix <- SubMatrix[, col.start:col.end]
  for(j in 1:ncol(SubMatrix)){ # for all samples
                                Class_Abundance[i,j+1] <- sum(as.integer(SubMatrix[,j]))
                              }
  ASV_Count[i,2:(NrSamples+1)] <- colSums(SubMatrix != 0)[1:ncol(SubMatrix)]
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
ASV_Count <- ASV_Count[order(-rowSums(ASV_Count[,2:ncol(ASV_Count)])),]
Class_Abundance <- Class_Abundance[order(-rowSums(Class_Abundance[,2:ncol(Class_Abundance)])),]


write.csv(ASV_Count, file.path(path,  "08_Blast_results_ASV_Count_Class_noCleanup.csv"))
write.csv(Class_Abundance, file.path(path,  "09_Blast_results_Abundance_Class_noCleanup.csv"))


