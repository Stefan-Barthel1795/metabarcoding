#script was run on the UBUNTU subsystem on windows 11

library(dada2)
library(ShortRead)
library(Biostrings)
library(stringr)
library(ggplot2)
library(data.table)
library(RcppParallel)


####################### MAKE SURE THAT NO SPACES ARE IN FILE PATH ##############################

path <- "/mnt/PATH/demux"

list.files(path)
# Forward and reverse fastq filenames have format: SAMPLENAME_R1.fastq and SAMPLENAME_R2.fastq
fnFs <- sort(list.files(path, pattern="_R1.fastq", full.names = TRUE))
fnRs <- sort(list.files(path, pattern="_R2.fastq", full.names = TRUE))


##################  Quality Check ##############
plotQualityProfile(fnFs[1:2])
ggsave(file.path(path,"Quality_fwd.jpg"), plot = last_plot(),  scale = 0.5,
       limitsize = FALSE,
       dpi = 300, width = 800, height = 450, units = c("mm")
)

plotQualityProfile(fnRs[1:2])
ggsave(file.path(path,"Quality_rev.jpg"), plot = last_plot(),  scale = 0.5,
       limitsize = FALSE,
       dpi = 300, width = 800, height = 450, units = c("mm")
)

# Place filtered files in filtered/ subdirectory
filtFs <- file.path(path, "filtered", basename(fnFs))
filtRs <- file.path(path, "filtered", basename(fnRs))

out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs,
                     maxN=0,  # filter Sequences with N
                     maxEE=c(1,2), # maxEE sets error rate for fwd and rev c(1,2)
                     truncQ=2,
                     #matchIDs=TRUE,
                     rm.phix=TRUE,
                     compress=TRUE,
                     verbose = TRUE,
                     multithread=FALSE # not to high, may interrupt
                     )

out

##################  ERROR RATES ##############
errF <- learnErrors(filtFs, multithread=15, nbases = 1e8, verbose = TRUE)
dadaFs <- dada(filtFs, err=errF, multithread=15)

errR <- learnErrors(filtRs, multithread=15, nbases = 1e8, verbose = TRUE)
dadaRs <- dada(filtRs, err=errR, multithread=15)


plotErrors(errF, nominalQ=TRUE)
ggsave(file.path(path,"ErrorRates.jpg"), plot = last_plot(),  scale = 0.5,
       limitsize = FALSE,
       dpi = 300, width = 800, height = 450, units = c("mm")
)


################# Sample Inference #####################
dadaFs[[1]]


################# Merge F and R #####################
mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs, verbose=TRUE,
                      minOverlap = 10,
                      maxMismatch = 1)
# Inspect the merger data.frame from the first sample
head(mergers[[1]])


#rm(dadaFs,filtFs, dadaRs, filtRs)

####################### ASV TABLE###############################
################# Construct sequence table #####################
seqtab <- makeSequenceTable(mergers)
dim(seqtab)

# Inspect distribution of sequence lengths
table(nchar(getSequences(seqtab)))


################# Remove chimeras #####################
seqtab.nochim <- removeBimeraDenovo(seqtab, method="consensus", multithread=20, verbose=TRUE)
dim(seqtab.nochim)
sum(seqtab.nochim)/sum(seqtab)


uniquesToFasta(getUniques(seqtab.nochim),
               file.path(path, "UniqSeq.fasta"),
               ids=paste0("ASV_", seq(length(getSequences(seqtab.nochim)))))

write.csv(seqtab.nochim, file.path(path, "SeqTab.csv"))



# ################# Track reads through the pipeline #####################
getN <- function(x) sum(getUniques(x))
track <- cbind(out, sapply(dadaFs, getN), sapply(dadaRs, getN), sapply(mergers, getN), rowSums(seqtab.nochim))
# If processing a single sample, remove the sapply calls: e.g. replace sapply(dadaFs, getN) with getN(dadaFs)
colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
rownames(track) <- basename(fnFs)
head(track)
write.csv(track, file.path(path, "DADA2_filtered_log.csv"))

