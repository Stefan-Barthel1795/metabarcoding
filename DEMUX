
library(beepr)
library(stringr)

#####################################################################################################################
#####################################################################################################################
#####################################################################################################################
beep(sound = 2)######################################################################################################
beep(sound = 2)########################## demultiplexing using cutadapt #############################################
beep(sound = 2)######################################################################################################
#####################################################################################################################
#####################################################################################################################
#####################################################################################################################

 path <- "D:/PATH/TO/RAW_FILES"
 

 path.demux <- file.path(path, "demux")
 if(!dir.exists(path.demux)) dir.create(path.demux)
 setwd(path)
 cutadapt <- "C:/Users/stefan.barthel04/AppData/Local/Python/pythoncore-3.14-64/Scripts/cutadapt.exe"  #path to cutadapt

 #Run Cutadapt
 output.cutadapt <- system2(cutadapt,
                            args = c(
                              "-e", "0.0",
                              "-O", "15",
                              "--cores=0",
                              "--discard-untrimmed",
                              "--pair-filter=both",
                              "--revcomp",
                              "-g ^file:C:/BarcodesMultiplex/Barcodes_fwd.fas", #file with foward primers
                              "-G ^file:C:/BarcodesMultiplex/Barcodes_rev.fas", #file with reverse primers
                              "-o demux/{name1}-{name2}_R1.fastq.gz",
                              "-p demux/{name1}-{name2}_R2.fastq.gz",
                              "POOL_L2_1.fq.gz", #RAW forward sequences
                              "POOL_L2_2.fq.gz"  #RAW reverse sequences                           
                            ),
                            stdout = TRUE
                           )
 

 write(output.cutadapt, file.path(path, paste0("CUTADAPT_log",str_split_1( basename(FWD[i]), "_")[1],".txt")   ))
 


# rename and delete false files################################################################################
# no - or _ in samplename
SampleSheet <- read.csv(file.path(path, "SampleSheet.csv"),
                        header = TRUE)
path <- paste0(path,"/demux")
setwd(path)
FILES <- list.files(path)

for (i in 1:length(FILES)) {
  
  BASENAME <- str_split_1(basename(FILES[i]), "-")  
  BASENAME[5] <- str_split_1(BASENAME[4], "_")[2]
  BASENAME[4] <- str_split_1(BASENAME[4], "_")[1]
  Renamed <- FALSE
  if(identical(BASENAME[1], BASENAME[3])){ #Fwd and reverse must be same gene
    for (j in 1:nrow(SampleSheet)) {
      if(identical(BASENAME[1], SampleSheet$Gene[j]) && 
         identical(BASENAME[2], SampleSheet$F[j]) &&
         identical(BASENAME[4], SampleSheet$R[j])
      ){
        file.rename(FILES[i], paste0(SampleSheet$Sample[j],"-",BASENAME[1],"_", BASENAME[5]))
        Renamed <- TRUE
      }
    }
    if(!Renamed){
      file.remove(FILES[i])
    }
  }else{
    file.remove(FILES[i])
  }
  
}
