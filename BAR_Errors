library(data.table)
library(ggplot2)
library(tidyr)
library(ggh4x)
library(khroma) #for colorblindness !
library(RColorBrewer)

path <- "C:/Users/PATH"

##################### BAR with errorbar #################################

# cluster and average 
FILE_NAME <- c("Bar_Genera_top20")

BOX <- as.data.frame(fread(file.path(path, paste0(FILE_NAME, ".csv")), header = TRUE))

Traits <- as.data.frame(fread(file.path(path, "Bar_Genera_TRAITS.csv"), header = TRUE))
  

###### list of matrices that consists of one matrix per group
Groups <- unique(BOX$group)
NrGroups <- length(Groups)
Group_matrix <- list()
for (i in 1:NrGroups) {
  Group_matrix[[i]] <- BOX[grepl(Groups[i], BOX$group),]
}



#+++++++++++++++++++++++++
# Function to calculate the mean and the standard deviation
# for each group
#+++++++++++++++++++++++++
# data : a data frame
# varname : the name of a column containing the variable
#to be summariezed
# groupnames : vector of column names to be used as
# grouping variables
data_summary <- function(data, varname, groupnames){
  require(plyr)
  summary_func <- function(x, col){
    c(mean = mean(x[[col]], na.rm=TRUE),
      sd = sd(x[[col]], na.rm=TRUE))
  }
  data_sum<-ddply(data, groupnames, .fun=summary_func,
                  varname)
  data_sum <- rename(data_sum, c("mean" = varname))
  return(data_sum)
}


Summary_All <- c()
for (i in 1:NrGroups) {
  BOX_long <- Group_matrix[[i]] %>%
    pivot_longer(
      cols = colnames(Group_matrix[[i]])[3:length(colnames(Group_matrix[[i]]))], # Columns to melt
      names_to = "genus",                                       # Name for the new category column
      values_to = "abundance"                                     # Name for the new numeric value column
    )
  
  # # reinstate group order
  BOX_long$group <- factor(BOX_long$group, levels = unique(BOX$group))
  BOX_long$genus <- factor(BOX_long$genus, levels = colnames(BOX)[3:length(colnames(BOX))]   )
  
  
  SUMMARY <- data_summary(BOX_long, "abundance",  "genus")
  #add group
  SUMMARY$group <- BOX_long$group[1]
  #SUMMARY$group2 <- BOX_long$group2[1]
  Summary_All <- rbind(Summary_All, SUMMARY)
  
}

Summary_All <- merge(Summary_All, Traits, by = "genus", sort = FALSE)



#function for creating colors
# make_palette <- color("soil")
# Nr_Classes <- length(unique(BOX_long$genus))
# Palette <- make_palette(24)
# Rest <- Nr_Classes - 24
# if(Rest>0){
#   make_palette <- color("land")
#   Palette2 <- make_palette(Rest)
#   Palette <- c(Palette, Palette2)
# }


#show colors
# plot_scheme(Palette, colours = TRUE)
# #simulate color blindness
# plot_scheme_colorblind(Palette)

unique_traits <- unique(Summary_All$Trait) # $genus

get_color <- colorRampPalette(brewer.pal(9, "Set3"))#Greens  YlGn PuBu YlOrBr YlGnBu Set3

colors <-rev(get_color(length(unique_traits)))



plot_BAR<- ggplot(Summary_All, aes(x=genus, y=abundance, fill=Trait)) + #genus
  geom_bar(stat = "identity",
           color="black") +
  theme(axis.text.x = element_text(angle = 0, vjust = 1, hjust= 0, size = 25),
        axis.text.y = element_text(size = 25),
        strip.text = element_text(size = 30, vjust= 1),
        strip.background = element_rect(fill = "#d3d3d3ff"),
        panel.background = element_rect(fill = "#f2f2f2ff", colour="black",linetype = "solid"),
        panel.grid.major = element_line(colour = "lightgray", linetype = "dotted"),
        panel.grid.minor = element_line(colour = "gray", size = 0.5)
        )+
  coord_flip() +
 # theme_classic()+
  geom_errorbar(aes(ymin=abundance-sd, ymax=abundance+sd), width=.2,
                position=position_dodge(.9))+
  #scale_fill_manual(values = Palette)+
  scale_fill_manual(values = colors, name = "Trait")+
  
  #ylim(-2, 60)+
  facet_wrap2(~group,
            #scales = "free_x", #"free_x
             remove_labels = "y",
             nrow = 3
             )

plot_BAR



ggsave(file.path(path,paste0(FILE_NAME,".pdf")), 
       plot = plot_BAR, 
       width = 30, height = 30, #8
       #scale = 1.5, 
       limitsize = FALSE)
ggsave(file.path(path,paste0(FILE_NAME,".svg")), 
       plot = plot_BAR, 
       width = 30, height = 30,
       #scale = 1.5, 
       limitsize = FALSE)



