library(data.table)
library(stringr)
#library(readr)
#BiocManager::install("roperators")
library("roperators")
#BiocManager::install("fastmatch")
library("fastmatch")

path <- "/mnt/c/Users/PATH"

setwd(path)

RawTable <- as.data.frame(fread(file.path(path, "07_Blast_results_SILVA_Rarefied.csv"), header = TRUE))
col.start <- 2     # first sample after ASV Column
col.end <- (which( colnames(RawTable)=="Sequence" ) - 1)

CleanTable <- RawTable[, 1:col.end]

CleanTable$taxonomy <-  RawTable$path #RawTable$NewPath

fwrite(CleanTable, file.path(path, "07_Blast_results_SILVA_Rarefied_TAB.txt"), sep = "\t")

# if new taxonomy with numbers, remove the sp. and the number, otherwise no matches!!!!!



# the whole copy/delete system doesn't work properly with WSL, therefore, we copy and delete everything into the working directory

#path <- "/mnt/d/Dropbox/Chronosequence/00_6_year_old/03_PRO"
setwd(path)
#file.copy( file.path(path, "07_Blast_results_SILVA_Rarefied_TAB.txt"), file.path("/mnt/c/Users/stefan.barthel04/Dropbox/FAPROTAX_1.2.12"))
# Define source and destination paths cleanly
dest_file <- file.path(path)
CP <- "cp"
# faprotax
src_file <- file.path("/mnt/c/Users/Stefan/Dropbox/FAPROTAX_1.2.12/FAPROTAX.txt")
#src_file <- file.path("/mnt/d/Dropbox/FAPROTAX_1.2.12/FAPROTAX.txt")
args <- c("--force", src_file, dest_file)
# Force a native Linux system copy
system2(CP, args = args)
#Python script
src_file <- file.path("/mnt/c/Users/Stefan/Dropbox/FAPROTAX_1.2.12/collapse_table.py")
#src_file <- file.path("/mnt/d/Dropbox/FAPROTAX_1.2.12/collapse_table.py")
args <- c("--force", src_file, dest_file)
# Force a native Linux system copy
system2(CP, args = args)


setwd(file.path(path))
dir.create(file.path(path, "groups"))

CollapsePY <- "./collapse_table.py"
path_groups <- file.path(path, "groups")
args <- c("--input_table", "07_Blast_results_SILVA_Rarefied_TAB.txt",
          "--out_collapsed", "functional_table.txt",
          "-g", "FAPROTAX.txt",
          "-d", "taxonomy",  
          "--out_sub_tables_dir", path_groups,
          "-r", "faprotax_report.txt", 
          "--out_groups2records_table_dense", "Group_table.txt",
          #"--normalize_groups2records_table", "rows",
          "--verbose", "--force")

system2(CollapsePY, args = args)


list.files(path_groups)
group_files <- sort(list.files(path_groups, pattern=".tsv", full.names = TRUE))
RawTable$Function <- ""
for (files in group_files) {
  group_TSV <- read.tsv(files)
  Taxonomy <- unique(group_TSV$record)
  Name <- str_split_1(basename(files), "\\.")[1]
  
  idx <- fastmatch::fmatch(RawTable$path, Taxonomy)
  
  # rows that matched
  ok <- !is.na(idx)
  RawTable$Function[ok] <- paste0(RawTable$Function[ok], ", ", Name)
  
}
RawTable$Function[is.na(RawTable$Function)] <- ""
# Strip off the accidental leading comma and space left by the first paste0 operation
RawTable$Function <- gsub("^,\\s*", "", RawTable$Function)
RawTable$Function <- gsub("NA", "", RawTable$Function)


fwrite(RawTable, file.path(path, "07_Blast_results_SILVA_Rarefied_Functions.csv"), sep = "\t")

file.remove(file.path(path, "FAPROTAX.txt"))
file.remove(file.path(path, "collapse_table.py"))
