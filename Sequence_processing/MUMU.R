#script was run on the UBUNTU subsystem on windows 11

library(data.table)
library(Biostrings)
library(dada2)

path <- "/mnt/PATH/demux"
setwd(path)



# matching with VSEARCH ########################################################################
vsearch_args <- paste(
  "--usearch_global UniqSeq.fasta",
  "--self",
  "--db UniqSeq.fasta",
  "--id 0.84",             
  "--query_cov 0.80",   
  "--threads 22",         
  "--maxaccepts 0",  # consider all  
  "--maxhits 100",   # save only top 100
  "--output_no_hits",     
  "--blast6out vsearch_raw.txt"
)

system2("vsearch", args = vsearch_args)

vsearch_raw <- fread(file.path(path, "vsearch_raw.txt"), header = FALSE)
match_list <- vsearch_raw[, 1:3]  
colnames(match_list) <- c("qseqid", "sseqid", "pident")
data.table::fwrite(match_list,file.path(path, "match_list.txt"), sep="\t", col.names=FALSE)
file.remove("vsearch_raw.txt")

# Original Seqtab ########################################################################
otutab <- fread(file.path(path,"seqtab.csv"), header = FALSE)
otutab <- t(otutab)
otutab[2:nrow(otutab),1] <- paste0("ASV_", seq(nrow(otutab)-1) )
data.table::fwrite(otutab, "otu_table.txt", sep="\t", quote=FALSE, col.names=FALSE)


system2("mumu", args = paste("--t 19",
                             "--otu_table  otu_table.txt",
                             "--match_list match_list.txt",
                             "--new_otu_table curated_otu_table.txt",
                             "--log mumu_log.txt",
                             "--minimum_match 97.0"
                             )
        )


# match original

curated_otutab <- fread(file.path(path, "curated_otu_table.txt"), data.table = FALSE)
rownames(curated_otutab) <- curated_otutab[,1]
curated_otutab[,1] <- NULL

OriginalASV <- readDNAStringSet(file.path(path, "UniqSeq.fasta"), format="fasta",
                                nrec=-1L, skip=0L, seek.first.rec=FALSE,
                                use.names=TRUE, with.qualities=FALSE)


rownames(curated_otutab) <- as.character(OriginalASV[rownames(curated_otutab)])

curated_otutab <- t(curated_otutab)

file.rename(file.path(path, "UniqSeq.fasta"), file.path(path, "UniqSeq_original.fasta"))
file.rename(file.path(path, "seqtab.csv"), file.path(path, "seqtab_original.csv"))

uniquesToFasta(getUniques(curated_otutab),
               file.path(path, "UniqSeq.fasta"),
               ids=paste0("ASV_", seq(length(getSequences(curated_otutab)))))

write.csv(curated_otutab, file.path(path, "SeqTab.csv"))
