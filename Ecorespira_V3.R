

#########     This is  a script to analyze the data from Ecorespira  ########


getwd()
# Absolute path
setwd("C:/Users/pradasal/Documents/Papers/paper9.Ecorespira")


# load package
library (vegan)
library (phyloseq)
library("ggplot2"); packageVersion("ggplot2")
library(ggpattern)
library(ranacapa) # rarecurve  with  colors
library(ggpubr) #for beta diversity
library(tidyverse)
library(agricolae)
library(FSA)
library(rcompanion)
library(glmmTMB)
library(metagMisc)
library(speedyseq)
library(ggpie)
library(DESeq2)
library(devtools)
library(Maaslin2)
library(sjPlot)
library(broom.mixed)
library(ggbreak)
#library(microbiome)

# some colors
Mycolors1 <- c(
  "#CBD588", "#5F7FC7","#DA5724", "#508578", "#CD9BCD",
  "#AD6F3B", "#673770","#D14285", "#652926", "#C84248", 
  "#8569D5", "#5E738F","#D1A33D", "#8A7C64", "#599861", 
  "#8DD3C7", "#FFFFB3", "#BEBADA", "#FB8072", "#66bd63",
  "#f46d43", "#4292c6", "#fa9fb5", "#8c510a", "#80cdc1",
  "#c2a5cf", "#bababa", "#fdbf6f", "#fb9a99", "#ffffb3",
  "#5ab4ac", "#a1d76a", "#af8dc3", "#d95f02", "#fbb4ae",
  "#b3e2cd", "#fdcdac", "#cbd5e8", "#e41a1c", "#377eb8",
  "#8dd3c7", "#ffffb3", "#fee090", "#313695", "#a50026",
  "#1E90FF", "#228B22", "#9400D3", "#D2691E", "#4682B4", 
  "#48D1CC", "#FFA500", "#FF4500")

Mycolors2 <- c(
  "#CD5C5C", "#00BFFF", "#8B4513", "#DC143C", "#8B0000", 
  "#00FA9A", "#2E8B57", "#008000", "#006400", "#9ACD32",
  "#808000", "#66CDAA", "#008B8B", "#00FFFF", "#48D1CC",
  "#FFFF00", "#BDB76B", "#EE82EE", "#FF00FF", "#9370DB",
  "#9400D3", "#4B0082", "#7B68EE", "#7FFF00", "#32CD32",
  "#C71585", "#FFA07A", "#FF4500", "#FFA500", "#FFD700",
  "#FA8072", "#0000CD", "#FF69B4", "#f46d43", "#4292c6", 
  "#fa9fb5", "#8c610a", "#80cdc1", "#8c510a", "#80cdc1",
  "#c2a5cf", "#bababa", "#fdbf6f", "#fb9a99", "#ffffb3",
  "#5ab4ac", "#a1d76a", "#af8dc3", "#d95f02", "#fbb4ae",
  "#c2a5cf", "#bababa", "#fdbf6f", "#fb9a99", "#FFA500")


#import metadata

#--------------Load information to phyloseq ----------------------------
#BAC
ASV.BAC.table <- read.table (file = "BAC_filtered.clusteredTab.traits_original_clean_abun.txt", head = T, row.names = 1)
Taxonomy.BAC.table <- read.delim ("BAC_filtered.clusteredTab.traits_original_clean_taxa.txt", row.names=1, stringsAsFactors = TRUE)
Enviromen_table_BAC <- read.delim ("Metadata_ecorespira_BAC_V7.txt", header = T, row.names=1)


##### importing bacterial traits ####

df_final <- read.csv("~/bacteria-archaea-traits-master/df_final_original_2022_12_05.csv", stringsAsFactors=TRUE)
#View(df_final_original_2022_12_05)

#subset for some more key functions:
df_final_traits_subset <- df_final[,c(3:18,24,25,27,28,29)]
names(df_final_traits_subset)
str(df_final_traits_subset)

#now summarize the information at genus level
# Summarize while handling both quantitative and qualitative data
df_final_traits_subset_unique <- df_final_traits_subset %>%
  group_by(genus) %>%
  summarise(
    across(where(is.numeric), mean, na.rm = TRUE),               # Average for all numeric columns
    across(where(is.factor), ~paste(unique(.), collapse = ", ")) # Concatenate unique values of all factor columns
  )

str(df_final_traits_subset_unique)
view(df_final_traits_subset_unique)

# make a new object and rename the id columm to match with the one in the  traits data frame
Taxonomy.BAC.table_traits <- Taxonomy.BAC.table
Taxonomy.BAC.table_traits <- rename(Taxonomy.BAC.table_traits,
                                    "domain_SILVA" = "Domain.mothur.SILVA_138_SSURef_NR99_cut",
                                    "phylum_SILVA" = "Phylum.mothur.SILVA_138_SSURef_NR99_cut",
                                    "class_SILVA" = "Class.mothur.SILVA_138_SSURef_NR99_cut",
                                    "order_SILVA" = "Order.mothur.SILVA_138_SSURef_NR99_cut",
                                    "family_SILVA"= "Family.mothur.SILVA_138_SSURef_NR99_cut",
                                    "genus_SILVA" = "Genus.mothur.SILVA_138_SSURef_NR99_cut",
                                    "species_SILVA" = "Species.mothur.SILVA_138_SSURef_NR99_cut")
names(Taxonomy.BAC.table_traits)


# Step 1: Convert row names to a column in Taxonomy.BAC.table_traits
Taxonomy.BAC.table_traits <- rownames_to_column(Taxonomy.BAC.table_traits, var = "rowname")

# Step 2: Perform left join using 'genus' as the joining key
Taxonomy.BAC.table_traits2 <- left_join(Taxonomy.BAC.table_traits, df_final_traits_subset_unique, 
                    by = c("genus_SILVA" = "genus"))  # Adjust if necessary
str(Taxonomy.BAC.table_traits2)

# Step 3: Restore original row names
rownames(Taxonomy.BAC.table_traits2) <- Taxonomy.BAC.table_traits2$rowname
Taxonomy.BAC.table_traits2$rowname <- NULL  # Remove the temporary column

# Display the result
print(Taxonomy.BAC.table_traits2)


#FUN
ASV.FUN.table <- read.table (file = "FUN_filtered.clusteredTab.traits_original_clean_abun.txt", head = T, row.names = 1)
Taxonomy.FUN.table <- read.delim ("FUN_filtered.clusteredTab.traits_original_clean_taxa.txt", row.names=1, stringsAsFactors = TRUE)
Enviromen_table_FUN <- read.delim ("Metadata_ecorespira_FUN_V7.txt", header = T, row.names=1)

####

#Prepared a phyloseq object
#to do Phyloseq method for BAC
ASV.BAC <- otu_table (ASV.BAC.table[1:6703, ], taxa_are_rows = TRUE)
TAX.BAC <- tax_table (as.matrix(Taxonomy.BAC.table[1:6703, ])) 
SAM <- sample_data(data.frame(Enviromen_table_BAC))
#TREE.BAC <- phy_tree(tree.BAC)
physeq_BAC <- phyloseq(ASV.BAC, TAX.BAC, SAM)


#Prepared a phyloseq object
#to do Phyloseq method for FUN
ASV.FUN <- otu_table (ASV.FUN.table[1:6526, ], taxa_are_rows = TRUE)
TAX.FUN <- tax_table (as.matrix(Taxonomy.FUN.table[1:6526, ])) 
SAM_FUN <- sample_data(data.frame(Enviromen_table_FUN))
#TREE.FUN <- phy_tree(tree.FUN)
physeq_FUN <- phyloseq(ASV.FUN, TAX.FUN, SAM_FUN)




####### Reads number and check samples ############

#rarecurve
##BAC
rarecurve_Phylo_BAC <- ggrare(physeq_BAC, step = 1000, color = "Land_use_group1_layer", label = "layer_cm", se = FALSE)
rarecurve_Phylo_BAC  +  theme_bw(base_size = 28) + scale_color_manual(values = Mycolors1) #+ facet_wrap(~depth)

#FUN
rarecurve_Phylo_FUN <- ggrare(physeq_FUN, step = 1000, color = "Land_use_group1_layer", label = "layer", se = FALSE)
rarecurve_Phylo_FUN   +  theme_bw(base_size = 28) + scale_color_manual(values = Mycolors1) #+ facet_wrap(~depth)


# rarification

physeq_BAC_rare <- rarefy_even_depth(physeq_BAC, rngseed = 1000, sample.size = 35000)

physeq_FUN_rare <- rarefy_even_depth(physeq_FUN, rngseed = 1000, sample.size = 30000)

## see again the curve
rarecurve_Phylo_BAC2 <- ggrare(physeq_BAC_rare, step = 1000, color = "land_use", label = "layer_cm", se = FALSE) 

rarecurve_Phylo_FUN2 <- ggrare(physeq_FUN_rare, step = 1000, color = "land_use", label = "layer", se = FALSE) 


##BAC
## Rename taxonomy

physeq_BAC_rare1 <- physeq_BAC_rare %>% rename_tax_table("Domain" = "Domain.mothur.SILVA_138_SSURef_NR99_cut",
                                    "Phylum" = "Phylum.mothur.SILVA_138_SSURef_NR99_cut",
                                    "Class" = "Class.mothur.SILVA_138_SSURef_NR99_cut",
                                    "Order" = "Order.mothur.SILVA_138_SSURef_NR99_cut",
                                    "Family"= "Family.mothur.SILVA_138_SSURef_NR99_cut",
                                    "Genus" = "Genus.mothur.SILVA_138_SSURef_NR99_cut",
                                    "Species" = "Species.mothur.SILVA_138_SSURef_NR99_cut")
#rank_names(physeq_BAC_rare1)


physeq_BAC_rare2 <- physeq_BAC_rare1 %>%
  subset_taxa(Domain != "" &
                Domain != "NA" &
                Domain != "unknown" &
                Domain != "Bacteriaunknown" &
                Domain != "unknownBacteria" &
                Domain != "Eukaryota" &
                Domain != "unknownEukaryota" &
                Domain != "unknownBacteriaEukaryota" &
                Phylum != "NA" &
                Phylum != "" &
                #Consensus_Phylum != "Cyanobacteria" &
                Phylum != "Chloroplast" &
                Class != "Chloroplast"
              #Phylum != "Candidatus" &
              #Phylum != "Dependentiae" &
              #Phylum != "Fungi" &
              #Phylum != "uncultured"
  )
physeq_BAC_rare2

##FUN
## Rename taxonomy

physeq_FUN_rare1 <- physeq_FUN_rare %>% rename_tax_table("Domain" = "Domain.mothur.UNITEv9_sh_dynamic",
                                                         "Phylum" = "Phylum.mothur.UNITEv9_sh_dynamic",
                                                         "Class" = "Class.mothur.UNITEv9_sh_dynamic",
                                                         "Order" = "Order.mothur.UNITEv9_sh_dynamic",
                                                         "Family"= "Family.mothur.UNITEv9_sh_dynamic",
                                                         "Genus" = "Genus.mothur.UNITEv9_sh_dynamic",
                                                         "Species" = "Species.mothur.UNITEv9_sh_dynamic")
rank_names(physeq_FUN_rare1)

### some cleaning

physeq_FUN_rare2 <- physeq_FUN_rare1 %>%
  subset_taxa(Domain != "" &
                Domain != "NA" &
                Domain != "unknown" &
                Domain != "Bacteriaunknown" &
                Domain != "unknownBacteria" &
                Domain != "Eukaryota" &
                Domain != "unknownEukaryota" &
                Domain != "unknownBacteriaEukaryota" &
                Phylum != "NA" &
                Phylum != "" &
                #Consensus_Phylum != "Cyanobacteria" &
                Phylum != "Chloroplast" &
                Class  != "Chloroplast" &
                Phylum != "Candidatus" &
                Phylum != "Dependentiae" &
                Phylum != "Fungi" &
                Phylum != "uncultured"
  )
physeq_FUN_rare2


#### Filtering steps  ####
### before the transform to relative abundaces (i did this to then use the absolute abundances for the netwotks)

##I am describing three types of filtering according to https://rdrr.io/github/vmikk/metagMisc/man/phyloseq_filter_prevalence.html

##BAC
# OTUs that are found in at least 5% of samples
#physeq_BAC1 <- phyloseq_filter_prevalence(physeq_BAC_rare, prev.trh = 0.05, abund.trh = NULL)  # 4370 taxa

# The same, but if total OTU abundance is >= 10 reads it'll be preserved too
#physeq_BAC1 <- phyloseq_filter_prevalence(physeq_BAC_rare, prev.trh = 0.05, abund.trh = 10, threshold_condition = "OR")  # 6159 taxa

# Include only taxa with more than 50 reads (on total) in at least 10% samples
physeq_BAC1 <- phyloseq_filter_prevalence(physeq_BAC_rare2, prev.trh = 0.1, abund.trh = 10, abund.type = "total", threshold_condition = "AND") # 460 taxa

##FUN
# OTUs that are found in at least 5% of samples
#physeq_FUN1 <- phyloseq_filter_prevalence(physeq_FUN_rare, prev.trh = 0.05, abund.trh = NULL)  # 4370 taxa

# The same, but if total OTU abundance is >= 10 reads it'll be preserved too
#physeq_FUN1 <- phyloseq_filter_prevalence(physeq_FUN_rare, prev.trh = 0.05, abund.trh = 10, threshold_condition = "OR")  # 6159 taxa

# Include only taxa with more than 50 reads (on total) in at least 10% samples
physeq_FUN1 <- phyloseq_filter_prevalence(physeq_FUN_rare2, prev.trh = 0.1, abund.trh = 10, abund.type = "total", threshold_condition = "AND") # 460 taxa


## to transform to relative abundances and melt the data

#BAC
#saveRDS(physeq_BAC1, "C:/Users/pradasal/Documents/Papers/paper9.Ecorespira/physeq_BAC1_V2.rds")
physeq_BAC_rare_rel_abun  <- transform_sample_counts(physeq_BAC1, function(x) x / sum(x))
#saveRDS(physeq_BAC_rare_rel_abun, "C:/Users/pradasal/Documents/Papers/paper9.Ecorespira/physeq_BAC_rare_rel_abun_V2.rds")
# Close and re-open R
#physeq_BAC_rare_rel_abun <- readRDS("C:/Users/pradasal/Documents/Papers/paper9.Ecorespira/physeq_BAC_rare_rel_abun.rds")

physeq_BAC_rare_rel_abun_psmelt <- psmelt(physeq_BAC_rare_rel_abun)

physeq_BAC_rare@otu_table
physeq_BAC_rare_rel_abun@otu_table


#Group low abundance in taxa other
# Group phyla with relative abundance less than 0.001 as "Other"
physeq_BAC_rare_rel_abun_psmelt$Phylum <- ifelse(physeq_BAC_rare_rel_abun_psmelt$Abundance < 0.001, "Other", physeq_BAC_rare_rel_abun_psmelt$Phylum)


#FUN
#saveRDS(physeq_FUN1, "C:/Users/pradasal/Documents/Papers/paper9.Ecorespira/physeq_FUN1_V2.rds")
physeq_FUN_rare_rel_abun  <- transform_sample_counts(physeq_FUN1, function(x) x / sum(x))
#saveRDS(physeq_FUN_rare_rel_abun, "C:/Users/pradasal/Documents/Papers/paper9.Ecorespira/physeq_FUN_rare_rel_abun_V2.rds")
# Close and re-open R
#physeq_FUN_rare_rel_abun <- readRDS("C:/Users/pradasal/Documents/Papers/paper9.Ecorespira/physeq_FUN_rare_rel_abun.rds")
physeq_FUN_rare_rel_abun_psmelt <- psmelt(physeq_FUN_rare_rel_abun)

physeq_FUN_rare@otu_table
physeq_FUN_rare_rel_abun@otu_table


#Group low abundance in taxa other
# Group phyla with relative abundance less than 0.05 as "Other"
physeq_FUN_rare_rel_abun_psmelt$Phylum <- ifelse(physeq_FUN_rare_rel_abun_psmelt$Abundance < 0.005, "Other", physeq_FUN_rare_rel_abun_psmelt$Phylum)



#save your workspace in a custom file
#save.image("Space until physeq.BAC1_prepare_data")

#open your saved data again
load("Space until physeq.BAC1_prepare_data")
ls() 



####plot general to see abundances

### BAC
physeq_BAC_rare_rel_abun_psmelt$Layer_code <- factor(physeq_BAC_rare_rel_abun_psmelt$Layer_code, levels = c("TOP","BOT"))
levels(physeq_BAC_rare_rel_abun_psmelt$Layer_code)

names(physeq_BAC_rare_rel_abun_psmelt)

Bac_Abun1 <- ggplot(physeq_BAC_rare_rel_abun_psmelt, aes( x = land_use, y = Abundance, fill = reorder(Phylum, -Abundance))) + 
  #aes( x = reorder(Temp_basic, -Abundance), y = Abundance, fill = Phylum)) + 
  #facet_wrap(Layer_code~.) +
  geom_bar(stat = "identity", width = 0.7, position = "fill") +
  theme_bw(base_size = 24) +
  theme(axis.text.x=element_text(angle = 90, vjust = 0.5)) +
  scale_fill_manual(values = Mycolors1) +
  #scale_y_continuous(limits = c(0, 0.01)) + #to make the zoom in, play with the scale
  ylab("Relative Abundance") + xlab("Sample") +
  theme(legend.position="bottom") 
#geom_text(aes(label=Abundance), position=position_stack(vjust=0.5), colour="white") 
#ggtitle("Order Composition of Soil for Europe Bacterial Communities by Sampling Site")

#To see detais in the plot
pg <- ggplot_build(Bac_Abun1)

# to extract the data
pg$plot$data

physeq_BAC_rare_rel_abun_psmelt$Land_use_group1_layer <- factor(physeq_BAC_rare_rel_abun_psmelt$Land_use_group1_layer, 
                                                                levels = c("forest_TOP","post_forest_TOP","forest_BOT","post_forest_BOT"))
levels(physeq_BAC_rare_rel_abun_psmelt$Land_use_group1_layer)

Rel_abund_phylum_BAC <- physeq_BAC_rare_rel_abun_psmelt %>% 
  group_by(Phylum, Land_use_group1_layer) %>%
  summarize_at("Abundance", sum)#

Bac_Abun2 <-  ggplot(Rel_abund_phylum_BAC, aes( x = "", y = Abundance, fill = reorder(Phylum, -Abundance))) + #reorder(Phylum, -Abundance)
  #aes( x = reorder(Temp_basic, -Abundance), y = Abundance, fill = Phylum)) + 
  facet_wrap(Land_use_group1_layer~.) +
  geom_bar(stat = "identity", width = 0.7, position = "fill") +
  theme_bw(base_size = 24) +
  coord_polar("y", start = 0, direction = -1) +
  theme(axis.text.x=element_text(angle = 0, vjust = 0.5)) +
  scale_fill_manual(values = Mycolors1) +
  #scale_y_continuous(limits = c(0, 0.01)) + #to make the zoom in, play with the scale
  ylab("Relative Abundance") + xlab("Sample") +
  theme(legend.position="right") 
Bac_Abun2
#geom_text(aes(label=Abundance), position=position_stack(vjust=0.5), colour="white") 
#ggtitle("Order Composition of Soil for Europe Bacterial Communities by Sampling Site")

##Stats using Maaslin2

##prepare the input data
#input data
physeq_phylum_BAC <- physeq_BAC_rare_rel_abun_psmelt %>%
  group_by(Sample, Phylum) %>%
  summarize(Abundance = sum(Abundance), .groups = "drop") %>%
  pivot_wider(names_from = Phylum, values_from = Abundance, values_fill = 0) %>%
  rename(ID = Sample)
physeq_phylum_BAC_df <- as.data.frame(physeq_phylum_BAC)
rownames(physeq_phylum_BAC_df) <- physeq_phylum_BAC_df$ID
# Remove the 'ID' column from the data frame
physeq_phylum_BAC_df$ID <- NULL

#Input metadata
metadata_BAC_df <- as.data.frame(sample_data(physeq_BAC_rare_rel_abun))
metadata_BAC_df$ID <- rownames(metadata_BAC_df)
#write.table(metadata, "maaslin2_metadata.tsv", sep="\t", quote=FALSE, row.names=FALSE)

#subset for simplicity for the Maaslin2 
metadata_minimal <- metadata_BAC_df[, "Land_use_group1_layer"] #c("Land_use_group1", "layer_cm")
metadata_minimal$Land_use_group1_layer <- as.factor(metadata_minimal$Land_use_group1_layer)
#metadata_minimal$layer_cm <- as.factor(metadata_minimal$layer_cm)
str(metadata_minimal)
metadata_minimal_df <- as.data.frame(as.matrix(metadata_minimal))
class(metadata_minimal_df)  # Should return only "data.frame"
str(metadata_minimal_df)

##### example Maaslin2 Run the Maaslin2  ####

input_data <- system.file(
  'extdata','HMP2_taxonomy.tsv', package="Maaslin2")
input_metadata <-system.file(
  'extdata','HMP2_metadata.tsv', package="Maaslin2")
fit_data <- Maaslin2(
  input_data, input_metadata, 'demo_output',
  fixed_effects = c('diagnosis', 'dysbiosisnonIBD','dysbiosisUC','dysbiosisCD', 'antibiotics', 'age'),
  random_effects = c('site', 'subject'),
  reference=c("diagnosis,CD"),
  standardize = FALSE, cores=1)

# my run

names(metadata_BAC_df)

fit_data_BAC <- Maaslin2(
    input_data = physeq_phylum_BAC_df, 
    input_metadata = metadata_minimal_df, 
    output = "Maaslin2_ERA_2", 
  fixed_effects = c('Land_use_group1_layer'),
  #random_effects = c('site', 'subject'),
  reference=c("Land_use_group1_layer,forest_TOP"),
  standardize = FALSE, cores=1)

str(metadata_BAC_df$Land_use_group1)
str(metadata_BAC_df$layer_cm)


## FAPROTAX functions

#After run the FAPROTAX in EVE we can import the result table
physeq_BAC1_general_FAPROTAX <- as.data.frame(read.delim("func_table_cluster_ecorespira.tsv", head = TRUE, stringsAsFactors = TRUE))
str(physeq_BAC1_general_FAPROTAX)

# remove functions with zero abundances
physeq_BAC1_general_FAPROTAX_clean <- physeq_BAC1_general_FAPROTAX[rowSums(physeq_BAC1_general_FAPROTAX[,2:49])>0,]
str(physeq_BAC1_general_FAPROTAX_clean)

physeq_BAC1_general_FAPROTAX_clean1 <- t(physeq_BAC1_general_FAPROTAX_clean)

# Set the first row as column names
colnames(physeq_BAC1_general_FAPROTAX_clean1) <- as.character(physeq_BAC1_general_FAPROTAX_clean1[1, ])

# Remove the first row from the dataframe
physeq_BAC1_general_FAPROTAX_clean1 <- physeq_BAC1_general_FAPROTAX_clean1[-1, ]

# Optionally, reset row names if needed
#rownames(physeq_BAC1_general_FAPROTAX_clean1) <- NULL

view(physeq_BAC1_general_FAPROTAX_clean1)

physeq_BAC1_sam_data <- as.data.frame(physeq_BAC1@sam_data)    
view(physeq_BAC1_sam_data)

physeq_BAC1_general_FAPROTAX_clean2 <- cbind(physeq_BAC1_general_FAPROTAX_clean1, physeq_BAC1_sam_data)

view(physeq_BAC1_general_FAPROTAX_clean2)
names(physeq_BAC1_general_FAPROTAX_clean2)

general_FAPROTAX_long <- physeq_BAC1_general_FAPROTAX_clean2 %>%
  select("methanotrophy", "methylotrophy", "sulfate_respiration", 
         "respiration_of_sulfur_compounds","nitrogen_fixation", "cellulolysis",                 
         "fermentation", "aerobic_chemoheterotrophy", "human_pathogens_all",            
         "human_associated", "animal_parasites_or_symbionts",  "hydrocarbon_degradation",        
         "iron_respiration", "intracellular_parasites",  "predatory_or_exoparasitic",      
         "chloroplasts", "photoheterotrophy", "phototrophy",                    
         "ureolysis", "chemoheterotrophy",
         "Land_use_group1_layer") %>%
  pivot_longer(!Land_use_group1_layer, names_to = "Function", values_to = "count")

general_FAPROTAX_long$count <- as.numeric(general_FAPROTAX_long$count)

general_FAPROTAX_long$Land_use_group1_layer <-   factor(general_FAPROTAX_long$Land_use_group1_layer,
                                            levels = c("forest_TOP","post_forest_TOP","forest_BOT","post_forest_BOT"))

#The Z score normalization    
#general_FAPROTAX_long_norm <- normalize(general_FAPROTAX_long, method = "standardize", margin = 1L, on.constant = "quiet")
str(general_FAPROTAX_long)
view(general_FAPROTAX_long)
names(general_FAPROTAX_long)

Abund_phylum_BAC_fun <- general_FAPROTAX_long %>% 
  group_by(Function, Land_use_group1_layer) %>%
  summarize_at("count", sum)#

Bac_Abun_general_fun <- ggplot(Abund_phylum_BAC_fun, aes( x = "", y = count, fill = reorder(Function, -count))) + 
  #aes( x = reorder(Temp_basic, -Abundance), y = Abundance, fill = Phylum)) + 
  facet_wrap(Land_use_group1_layer~.) +
  geom_bar(stat = "identity", width = 0.7, position = "fill") +
  theme_bw(base_size = 24) +
  coord_polar("y", start = 0, direction = -1) +
  theme(axis.text.x=element_text(angle = 0, vjust = 0.5)) +
  scale_fill_manual(values = Mycolors1) +
  #scale_y_continuous(limits = c(0, 0.01)) + #to make the zoom in, play with the scale
  ylab("Relative Abundance") + xlab("Sample") +
  theme(legend.position="right") 
#geom_text(aes(label=Abundance), position=position_stack(vjust=0.5), colour="white") 
#ggtitle("Order Composition of Soil for Europe Bacterial Communities by Sampling Site")
Bac_Abun_general_fun

##Stats using Maaslin2

##prepare the input data
#input data
general_FAPROTAX_wide <- physeq_BAC1_general_FAPROTAX_clean2 %>%
  select("methanotrophy", "methylotrophy", "sulfate_respiration", 
         "respiration_of_sulfur_compounds","nitrogen_fixation", "cellulolysis",                 
         "fermentation", "aerobic_chemoheterotrophy", "human_pathogens_all",            
         "human_associated", "animal_parasites_or_symbionts",  "hydrocarbon_degradation",        
         "iron_respiration", "intracellular_parasites",  "predatory_or_exoparasitic",      
         "chloroplasts", "photoheterotrophy", "phototrophy",                    
         "ureolysis", "chemoheterotrophy"
         ) #%>%
general_FAPROTAX_wide[] <- lapply(general_FAPROTAX_wide, function(x) as.numeric(as.character(x)))


#Input metadata
metadata_BAC_function_df <- as.data.frame(as.matrix(physeq_BAC1_general_FAPROTAX_clean2[,50:136]))

metadata_BAC_function_df$Land_use_group1_layer <-   factor(metadata_BAC_function_df$Land_use_group1_layer,
                                                        levels = c("forest_TOP","post_forest_TOP","forest_BOT","post_forest_BOT"))


#write.table(metadata_BAC_function_df, "maaslin2_metadata.tsv", sep="\t", quote=FALSE, row.names=FALSE)

#subset for simplicity for the Maaslin2 
#metadata_minimal <- metadata_BAC_df[, "Land_use_group1_layer"] #c("Land_use_group1", "layer_cm")
#metadata_minimal$Land_use_group1_layer <- as.factor(metadata_minimal$Land_use_group1_layer)
#metadata_minimal$layer_cm <- as.factor(metadata_minimal$layer_cm)
#str(metadata_minimal)
#metadata_minimal_df <- as.data.frame(as.matrix(metadata_minimal))
#class(metadata_minimal_df)  # Should return only "data.frame"
#str(metadata_minimal_df)


names(fit_data_function_BAC)
head(general_FAPROTAX_wide)

fit_data_function_BAC <- Maaslin2(
  input_data = general_FAPROTAX_wide, 
  input_metadata = metadata_BAC_function_df, 
  output = "Maaslin2_ERA_BAC_function2", 
  fixed_effects = c('Land_use_group1_layer'),
  random_effects = c('Latitude'),
  normalization = c("NONE"),
  reference=c("Land_use_group1_layer,forest_TOP"),
  standardize = FALSE, cores=1)

# import the results table and make a figure:

Maaslin2_BAC_sig_output <- read.delim("~/Papers/paper9.Ecorespira/Maaslin2_ERA_BAC_function2/all_results.tsv", stringsAsFactors=TRUE)
Maaslin2_BAC_sig_output <- Maaslin2_BAC_sig_output %>%
  mutate(color_val = ifelse(pval < 0.05, as.character(value), "grey"))

#To match the order of the abundances
feature_order <- c(
  "chemoheterotrophy", "aerobic_chemoheterotrophy", "phototrophy", "photoheterotrophy", "cellulolysis",
  "fermentation", "animal_parasites_or_symbionts", "ureolysis", "human_associated", "human_pathogens_all",
  "nitrogen_fixation", "predatory_or_exoparasitic", "chloroplasts", "iron_respiration", "intracellular_parasites",
  "methylotrophy", "hydrocarbon_degradation", "methanotrophy", "respiration_of_sulfur_compounds", 
  "sulfate_respiration"
)

# Apply this order to the feature column
Maaslin2_BAC_sig_output$feature <- factor(Maaslin2_BAC_sig_output$feature, levels = rev(feature_order))

Bac_Abun_stats_fun <- ggplot(Maaslin2_BAC_sig_output, aes(x = coef, y = feature, colour = color_val)) + 
  geom_point(size = 5) +
  geom_jitter() +
  theme_bw(base_size = 28) +
  theme(axis.text.x=element_text(angle = 0, vjust = 0.5)) +
  scale_color_manual(values = c("#2E8B57", "grey", "#8c510a", "#8A7C64")) +
  ylab("function") + xlab("coef") +
  theme(legend.position="right")
Bac_Abun_stats_fun



#### FUN
physeq_FUN_rare_rel_abun_psmelt$Layer_code <- factor(physeq_FUN_rare_rel_abun_psmelt$Layer_code, levels = c("TOP","BOT"))
levels(physeq_FUN_rare_rel_abun_psmelt$Layer_code)

FUN_Abun1 <- ggplot(physeq_FUN_rare_rel_abun_psmelt, aes( x = land_use, y = Abundance, fill = reorder(Phylum, -Abundance))) + 
  #aes( x = reorder(Temp_basic, -Abundance), y = Abundance, fill = Phylum)) + 
  #facet_wrap(Layer_code~.) +
  geom_bar(stat = "identity", width = 0.7, position = "fill") +
  theme_bw(base_size = 24) +
  theme(axis.text.x=element_text(angle = 90, vjust = 0.5)) +
  scale_fill_manual(values = Mycolors1) +
  #scale_y_continuous(limits = c(0, 0.01)) + #to make the zoom in, play with the scale
  ylab("Relative Abundance") + xlab("Sample") +
  theme(legend.position="bottom") 
#geom_text(aes(label=Abundance), position=position_stack(vjust=0.5), colour="white") 
#ggtitle("Order Composition of Soil for Europe FUNterial Communities by Sampling Site")

#To see detais in the plot
pg <- ggplot_build(FUN_Abun1)

# to extract the data
pg$plot$data

physeq_FUN_rare_rel_abun_psmelt$Land_use_group1_layer <- factor(physeq_FUN_rare_rel_abun_psmelt$Land_use_group1_layer, 
                                                                levels = c("forest_TOP","post_forest_TOP","forest_BOT","post_forest_BOT"))
levels(physeq_FUN_rare_rel_abun_psmelt$Land_use_group1_layer)

names(physeq_FUN_rare_rel_abun_psmelt)

Rel_abund_phylum_FUN <- physeq_FUN_rare_rel_abun_psmelt %>% 
  group_by(Phylum, Land_use_group1_layer) %>%
  summarize_at("Abundance", sum)#

Rel_abund_fun_FUN <- physeq_FUN_rare_rel_abun_psmelt %>% 
  group_by(primary_lifestyle.FungalTraits, Land_use_group1_layer) %>%
  summarize_at("Abundance", sum)#

FUN_Abun2 <-  ggplot(Rel_abund_fun_FUN, aes( x = "", y = Abundance, fill = reorder(primary_lifestyle.FungalTraits, -Abundance))) + 
  #aes( x = reorder(Temp_basic, -Abundance), y = Abundance, fill = Phylum)) + 
  facet_wrap(Land_use_group1_layer~.) +
  geom_bar(stat = "identity", width = 0.7, position = "fill") +
  theme_bw(base_size = 24) +
  coord_polar("y", start = 0, direction = -1) +
  theme(axis.text.x=element_text(angle = 0, vjust = 0.5)) +
  scale_fill_manual(values = Mycolors2) +
  #scale_y_continuous(limits = c(0, 0.01)) + #to make the zoom in, play with the scale
  ylab("Relative Abundance") + xlab("Sample") +
  theme(legend.position="right") 
FUN_Abun2
#geom_text(aes(label=Abundance), position=position_stack(vjust=0.5), colour="white") 
#ggtitle("Order Composition of Soil for Europe Bacterial Communities by Sampling Site")


##Stats using Maaslin2

##prepare the input data
#input data
physeq_fun_FUN <- physeq_FUN_rare_rel_abun_psmelt %>%
  group_by(Sample, primary_lifestyle.FungalTraits) %>%
  summarize(Abundance = sum(Abundance), .groups = "drop") %>%
  pivot_wider(names_from = primary_lifestyle.FungalTraits, values_from = Abundance, values_fill = 0) %>%
  rename(ID = Sample)
physeq_fun_FUN_df <- as.data.frame(physeq_fun_FUN)
rownames(physeq_fun_FUN_df) <- physeq_fun_FUN_df$ID
# Remove the 'ID' column from the data frame
#physeq_fun_FUN_df$ID <- NULL
#physeq_fun_FUN_df[] <- lapply(physeq_fun_FUN_df, function(x) as.numeric(as.character(x)))

#Input metadata
metadata_FUN_function_df <- as.data.frame(as.matrix(sample_data(physeq_BAC_rare_rel_abun)))
metadata_FUN_function_df$ID <- rownames(metadata_BAC_df)
#write.table(metadata, "maaslin2_metadata.tsv", sep="\t", quote=FALSE, row.names=FALSE)

metadata_FUN_function_df$Land_use_group1_layer <-   factor(metadata_FUN_function_df$Land_use_group1_layer,
                                                           levels = c("forest_TOP","post_forest_TOP","forest_BOT","post_forest_BOT"))


#write.table(metadata_FUN_function_df, "maaslin2_metadata.tsv", sep="\t", quote=FALSE, row.names=FALSE)

#subset for simplicity for the Maaslin2 
#metadata_minimal <- metadata_FUN_df[, "Land_use_group1_layer"] #c("Land_use_group1", "layer_cm")
#metadata_minimal$Land_use_group1_layer <- as.factor(metadata_minimal$Land_use_group1_layer)
#metadata_minimal$layer_cm <- as.factor(metadata_minimal$layer_cm)
#str(metadata_minimal)
#metadata_minimal_df <- as.data.frame(as.matrix(metadata_minimal))
#class(metadata_minimal_df)  # Should return only "data.frame"
#str(metadata_minimal_df)


names(metadata_FUN_function_df)
head(metadata_FUN_function_df)

fit_data_function_FUN <- Maaslin2(
  input_data = physeq_fun_FUN_df, 
  input_metadata = metadata_FUN_function_df, 
  output = "Maaslin2_ERA_FUN_function2", 
  fixed_effects = c('Land_use_group1_layer'),
  random_effects = c('Latitude'),
  normalization = c("NONE"),
  reference=c("Land_use_group1_layer,forest_TOP"),
  standardize = FALSE, cores=1)

# import the results table and make a figure:

Maaslin2_FUN_sig_output <- read.delim("~/Papers/paper9.Ecorespira/Maaslin2_ERA_FUN_function2/all_results.tsv", stringsAsFactors=TRUE)
Maaslin2_FUN_sig_output <- Maaslin2_FUN_sig_output %>%
  mutate(color_val = ifelse(pval < 0.05, as.character(value), "grey"))

#To match the order of the abundances
feature_order_FUN <- c("NA",
                       "Unidentified",
                       "animal_endosymbiont",
                       "moss_symbiont",
                       "nectar_tap_saprotroph",
                       "foliar_endophyte",
                       "ectomycorrhizal",
                       "root_endophyte",
                       "dung_saprotroph",
                       "litter_saprotroph",
                       "animal_parasite",
                       "plant_pathogen",
                       "mycoparasite",
                       "unspecified_saprotroph",
                       "wood_saprotroph",
                       "soil_saprotroph"
)

# Apply this order to the feature column
Maaslin2_FUN_sig_output$feature <- factor(Maaslin2_FUN_sig_output$feature, levels = feature_order_FUN)

FUN_Abun_stats_fun <- ggplot(Maaslin2_FUN_sig_output, aes(x = coef, y = feature, colour = color_val)) + 
  geom_point(size = 5) +
  geom_jitter() +
  theme_bw(base_size = 28) +
  theme(axis.text.x=element_text(angle = 0, vjust = 0.5)) +
  scale_color_manual(values = c( "grey", "#8c510a", "#8A7C64")) +
  ylab("function") + xlab("coef") +
  theme(legend.position="right")
FUN_Abun_stats_fun



### Especial subset for AMF with arbuscular Class = "Glomeromycetes"

physeq_FUN_rare2_tax_table <- as.data.frame(physeq_FUN_rare2@tax_table)
unique(physeq_FUN_rare2_tax_table$Class)

physeq_FUN_rare2_Glomero <- phyloseq::subset_taxa(physeq_FUN_rare2, Class == "Glomeromycetes")
physeq_FUN_rare2_Glomero_rel_abun  <- transform_sample_counts(physeq_FUN_rare2_Glomero, function(x) x / sum(x))
physeq_FUN_rare2_Glomero_rel_abun_rel_abun_psmelt <- psmelt(physeq_FUN_rare2_Glomero_rel_abun)

physeq_FUN_rare2_Glomero_rel_abun_rel_abun_psmelt$Land_use_group1_layer <- factor(physeq_FUN_rare2_Glomero_rel_abun_rel_abun_psmelt$Land_use_group1_layer, 
                                                                levels = c("forest_TOP","post_forest_TOP","forest_BOT","post_forest_BOT"))
levels(physeq_FUN_rare2_Glomero_rel_abun_rel_abun_psmelt$Land_use_group1_layer)


FUN_Abun3 <-  ggplot(physeq_FUN_rare2_Glomero_rel_abun_rel_abun_psmelt, aes( x = "", y = Abundance, fill = reorder(Genus, -Abundance))) + 
  #aes( x = reorder(Temp_basic, -Abundance), y = Abundance, fill = Phylum)) + 
  facet_wrap(Land_use_group1_layer~.) +
  geom_bar(stat = "identity", width = 0.7, position = "fill") +
  theme_bw(base_size = 24) +
  coord_polar("y", start = 0) +
  theme(axis.text.x=element_text(angle = 0, vjust = 0.5)) +
  scale_fill_manual(values = Mycolors2) +
  #scale_y_continuous(limits = c(0, 0.01)) + #to make the zoom in, play with the scale
  ylab("Relative Abundance") + xlab("Sample") +
  theme(legend.position="right")


###############----------General diversity alpha diversity---------#########
#BAC general Bac diversity
physeq_BAC_general_diversity <- estimate_richness(physeq_BAC_rare2, measures = c("Shannon","Observed", "simpson"))
#Evenness from:  https://github.com/joey711/phyloseq/issues/945
H_BAC <- physeq_BAC_general_diversity$Shannon
S1_BAC <- physeq_BAC_general_diversity$Observed
S_BAC <- log(S1_BAC)
evenness_BAC <- H_BAC/S_BAC
evenness_BAC

physeq_BAC_general_diversity_eveness <- cbind(sample_data(physeq_BAC_rare), physeq_BAC_general_diversity, evenness_BAC)

physeq_BAC_general_diversity_eveness$Land_use_group1_layer <- factor(physeq_BAC_general_diversity_eveness$Land_use_group1_layer, 
                                                                levels = c("forest_TOP","post_forest_TOP","forest_BOT","post_forest_BOT"))
levels(physeq_BAC_general_diversity_eveness$Land_use_group1_layer)

#Graphic and statistic comparation 
Bac_Dive1 <- plot_richness(physeq_BAC_rare, x="Land_use_group1_layer", color = "Land_use_group1_layer",
                                measures=c("Shannon")) + theme_bw(base_size = 24) +
  geom_boxplot() +  #fill = c("#DC143C", "#FF0000", "#B22222") +
  theme(axis.text.x=element_text(angle = 0, vjust = 0.5)) +
  #facet_wrap(~Land_use_group1, 1) + 
  scale_color_manual(values=c("#008000","#2E8B57","#8A7C64","#8c510a")) +
  coord_flip() +
  #geom_boxplot(fill = c("#4682B4", "#FFA500", "#4682B4", "#FFA500", "#4292c6", "#fa9fb5")) +
  #geom_point(colour = c("#FFA07A", "#FF7F50","#FF6347", "#DC143C", "#FF0000", "#B22222"), size = 10) +
  theme(legend.position="botton") +
  xlab("Sample") + ylab("Bacterial diversity") 
#ggtitle("Shannon diversity Bacterial Communities") 


#Graphic and statistic comparation 
BAC_Diver2 <- ggplot(physeq_BAC_general_diversity_eveness, aes( x = Layer_code, y = Shannon)) +
                                          #fill = Layer_code)) + #, pattern = EW_treatment)
  #aes( x = reorder(Temp_basic, -Abundance), y = Abundance, fill = Phylum)) + 
  #facet_wrap(Plant_culture_type~.) +
  facet_wrap(~Land_use_group1, 1) + 
  geom_boxplot(aes(fill =  Land_use_group1_layer)) +
  theme_bw(base_size = 24) +
  theme(axis.text.x=element_text(angle = 0, vjust = 0.5)) +
  scale_fill_manual(values=c("#008000","#8A7C64","#2E8B57","#8c510a")) +
  coord_flip() +
  #geom_boxplot_pattern(position = position_dodge(preserve = "single"), color = "black", pattern_fill = "white", pattern_angle = 45, pattern_density = 0.1, pattern_spacing = 0.025, pattern_key_scale_factor = 0.6) +
  #guides(pattern = guide_legend(override.aes = list(fill = "white")), fill = guide_legend(override.aes = list(pattern = "none")))
  #scale_y_continuous(limits = c(0, 0.01)) + #to make the zoom in, play with the scale
  ylab("Shannon bacterial diversity") + xlab("Soil depth") +
  theme(legend.position="bottom") 

## Regular ANOVA
Key_Bacterial_taxa_anova <- aov(Shannon ~ Land_use_group1_layer, data = physeq_BAC_general_diversity_eveness) #  + Error(Plot)
summary(Key_Bacterial_taxa_anova)
qqnorm(residuals(Key_Bacterial_taxa_anova))
hist((residuals(Key_Bacterial_taxa_anova)))
shapiro.test((residuals(Key_Bacterial_taxa_anova)))


#Posthoc
Diversity_Tukey <- TukeyHSD(Key_Bacterial_taxa_anova)
Diversity_Tukey
PosHoc.Key_Bacterial_Pathways_anova <- HSD.test(Key_Bacterial_taxa_anova, "Land_use_group1_layer", group=TRUE)
PosHoc.Key_Bacterial_Pathways_anova 

#Not normality test
kruskal.test(Shannon ~ Land_use_group1_layer, physeq_BAC_general_diversity_eveness)
Post_Hoc <- dunnTest(Shannon ~ Land_use_group1_layer, data = physeq_BAC_general_diversity_eveness, method="bh")  #Dunn test posthoc for non parametric data library ("FSA") and 
#library(rcompanion)
Post_Hoc = Post_Hoc$res
Post_Hoc
cldList(P.adj ~ Comparison, data = Post_Hoc, threshold = 0.05)

#t test for two sample
t_student_test <- t.test(Shannon ~ Land_use_group1, data = physeq_BAC_general_diversity_eveness)
t_student_test

# two variables test no parametric because the data is a little no parametric
physeq_BAC_general_diversity_eveness_forest <- subset(physeq_BAC_general_diversity_eveness, Land_use_group1 == "forest")
physeq_BAC_general_diversity_eveness_postforest <- subset(physeq_BAC_general_diversity_eveness, Land_use_group1 == "post_forest")

# Extract the Shannon diversity indices
shannon_forest <- physeq_BAC_general_diversity_eveness_forest$Shannon
shannon_postforest <- physeq_BAC_general_diversity_eveness_postforest$Shannon

# Perform the Wilcoxon rank-sum test (Mann-Whitney U test)
test_wilcox_BAC <- wilcox.test(shannon_forest, shannon_postforest)

# Display the results
print(test_wilcox_BAC)


#FUN general FUN diversity
physeq_FUN_general_diversity <- estimate_richness(physeq_FUN_rare, measures = c("Shannon","Observed"))
#Evenness from:  https://github.com/joey711/phyloseq/issues/945
H_FUN <- physeq_FUN_general_diversity$Shannon
S1_FUN <- physeq_FUN_general_diversity$Observed
S_FUN <- log(S1_FUN)
evenness_FUN <- H_FUN/S_FUN
evenness_FUN

physeq_FUN_general_diversity_eveness <- cbind(sample_data(physeq_FUN_rare), physeq_FUN_general_diversity, evenness_FUN)

physeq_FUN_general_diversity_eveness$Land_use_group1_layer <- factor(physeq_FUN_general_diversity_eveness$Land_use_group1_layer, 
                                                                     levels = c("forest_TOP","post_forest_TOP","forest_BOT","post_forest_BOT"))
levels(physeq_FUN_general_diversity_eveness$Land_use_group1_layer)

#Graphic and statistic comparation 
FUN_Dive1 <- plot_richness(physeq_FUN_rare, x="Layer_code", color = "Land_use_group1_layer",
                           measures=c("Shannon", "Observed", "simpson")) + theme_bw(base_size = 24) +
  geom_boxplot() +  #fill = c("#DC143C", "#FF0000", "#B22222") +
  theme(axis.text.x=element_text(angle = 0, vjust = 0.5)) +
  facet_wrap(~Land_use_group1, 1) + 
  scale_color_manual(values=c("#008000","#8A7C64","#2E8B57","#8c510a")) + 
  coord_flip() +
  #geom_boxplot(fill = c("#4682B4", "#FFA500", "#4682B4", "#FFA500", "#4292c6", "#fa9fb5")) +
  #geom_point(colour = c("#FFA07A", "#FF7F50","#FF6347", "#DC143C", "#FF0000", "#B22222"), size = 10) +
  xlab("Sample") + ylab("Fungal diversity") 
#ggtitle("Shannon diversity FUNterial Communities") 


#Graphic and statistic comparation 
FUN_Diver2 <- ggplot(physeq_FUN_general_diversity_eveness, aes( x = Layer_code, y = Shannon)) +
  #fill = Layer_code)) + #, pattern = EW_treatment)
  #aes( x = reorder(Temp_basic, -Abundance), y = Abundance, fill = Phylum)) + 
  #facet_wrap(Plant_culture_type~.) +
  facet_wrap(~Land_use_group1, 1) + 
  geom_boxplot(aes(fill =  Land_use_group1_layer)) +
  theme_bw(base_size = 24) +
  theme(axis.text.x=element_text(angle = 0, vjust = 0.5)) +
  scale_fill_manual(values=c("#008000","#8A7C64","#2E8B57","#8c510a")) +
  coord_flip() +
  #geom_boxplot_pattern(position = position_dodge(preserve = "single"), color = "black", pattern_fill = "white", pattern_angle = 45, pattern_density = 0.1, pattern_spacing = 0.025, pattern_key_scale_factor = 0.6) +
  #guides(pattern = guide_legend(override.aes = list(fill = "white")), fill = guide_legend(override.aes = list(pattern = "none")))
  #scale_y_continuous(limits = c(0, 0.01)) + #to make the zoom in, play with the scale
  ylab("Shannon fungal diversity") + xlab("Soil depth") +
  theme(legend.position="bottom") 

## Regular ANOVA
Key_Fungal_taxa_anova <- aov(Shannon ~ Land_use_group1, data = physeq_FUN_general_diversity_eveness) #  + Error(Plot)
summary(Key_Fungal_taxa_anova)
qqnorm(residuals(Key_Fungal_taxa_anova))
hist((residuals(Key_Fungal_taxa_anova)))
shapiro.test((residuals(Key_Fungal_taxa_anova)))

#Posthoc
Diversity_Tukey <- TukeyHSD(Key_Fungal_taxa_anova)
Diversity_Tukey
PosHoc.Key_Fungal_Pathways_anova <- HSD.test(Key_Fungal_taxa_anova, "Land_use_group1", group=TRUE)
PosHoc.Key_Fungal_Pathways_anova 

#Not normality test
kruskal.test(Shannon ~ Land_use_group1, physeq_FUN_general_diversity_eveness)
Post_Hoc <- dunnTest(Shannon ~ Land_use_group1, data = physeq_FUN_general_diversity_eveness, method="bh")  #Dunn test posthoc for non parametric data library ("FSA") and 
#library(rcompanion)
Post_Hoc = Post_Hoc$res
Post_Hoc
cldList(P.adj ~ Comparison, data = Post_Hoc, threshold = 0.05)

#t test for two sample
t_student_test <- t.test(Shannon ~ Land_use_group1, data = physeq_FUN_general_diversity_eveness)
t_student_test

# two variables test no parametric because the data is a little no parametric
physeq_FUN_general_diversity_eveness_forest <- subset(physeq_FUN_general_diversity_eveness, Land_use_group1 == "forest")
physeq_FUN_general_diversity_eveness_postforest <- subset(physeq_FUN_general_diversity_eveness, Land_use_group1 == "post_forest")

# Extract the Shannon diversity indices
shannon_forest <- physeq_FUN_general_diversity_eveness_forest$Shannon
shannon_postforest <- physeq_FUN_general_diversity_eveness_postforest$Shannon

# Perform the Wilcoxon rank-sum test (Mann-Whitney U test)
test_wilcox_FUN <- wilcox.test(shannon_forest, shannon_postforest)

# Display the results
print(test_wilcox_FUN)

##### models for the fluxes and elements   #############

#first subset key variables
names(physeq_BAC_general_diversity_eveness)
Data_BAC_key <- physeq_BAC_general_diversity_eveness %>%
  # Select only the desired columns
  select(
    Sample_seqcode, Sample_date, old_site_code, new__site_code, Region, Subsite_.Name_and_use.,
    land_use, layer_cm, Land_use_group1, storage, Land_use_group1_layer, Land_use_group2,
    Land_use_group2_layer, Layer_code, Latitude, Longitude, CO2, Ctot, Corg, NO2, Ntot,
    SO2, Stot, CaO, pHH2O, EC..l., P2O5, Cl, Sr, SiO2, Al2O3
  ) %>%
  # Filter out rows where storage is "bag"
  filter(storage != "bag")

#dfefine variables with na
vars_to_impute <- c("Ctot", "NO2", "Corg", "Ntot", "Stot")  

# Input variables with mean of the variable values
Data_BAC_key <- Data_BAC_key %>%
  mutate(across(all_of(vars_to_impute), ~ as.numeric(as.character(.)))) %>%
  mutate(across(all_of(vars_to_impute), ~ ifelse(is.na(.), mean(., na.rm = TRUE), .)))

### BAC as reference dataset

### function to stimate pseudo R
r2.corr.mer <- function(m)
{
  lmfit <-  lm(model.response(model.frame(m)) ~ fitted(m))
  summary(lmfit)$r.squared}

names(Data_BAC_key)

mod1_overall_BAC <-  glmmTMB(CO2 ~ Land_use_group1_layer, data=Data_BAC_key)  #SampleIDlognormal(link = "log")
summary(mod1_overall_BAC)
glmmTMB:::Anova.glmmTMB(mod1_overall_BAC)
r2.corr.mer(mod1_overall_BAC)

qqnorm(residuals(mod1_overall_BAC))
hist(residuals(mod1_overall_BAC))
shapiro.test(residuals(mod1_overall_BAC))

RM <- resid(mod1_overall_BAC) # model residuals
F1 <- fitted(mod1_overall_BAC) # fitted values of model
RE <- ranef(mod1_overall_BAC) # random effect modes

par(mfrow=c(2,2))
plot(RM[complete.cases(RM)] ~ F1, xlab = "Fitted values", ylab ="Residuals")
plot(RM ~ Data_BAC_key$Land_use_group1_layer, xlab = "Land_use_group1_layer", ylab ="Residuals")
qqnorm(F1, main = "Shannon")
qqline(F1)
hist(RM, breaks = 30)
par(mfrow=c(1,1))

### Note: from the model with the option "int" is to see marginal effects:
#https://strengejacke.github.io/sjPlot/articles/plot_marginal_effects.html
# then see another vinnete: 
#https://strengejacke.github.io/sjPlot/articles/plot_interactions.html. in this see the next message:
#For marginal effects plots, sjPlot calls functions from the ggeffects-package. 
#If you need more flexibility when creating marginal effects plots, consider directly using the ggeffects-package.
#The for more details see https://strengejacke.github.io/ggeffects/. this link shows the shaded areas like the confidence intervals with 95%


#plot Stimates with P values
Plot_stimates1 <- plot_model(mod1_overall_BAC, type = "est", show.values = TRUE, show.p = TRUE, dot.size = 3, colors = "Set2",
                             line.size = 2, value.size = 6, sort.est = TRUE, vline.color = "red", transform = NULL)
Plot_stimates1 + theme_bw(base_size = 23)

#Marginal effects for different groups

Plot_predictions2 <- plot_model(mod1_overall_BAC, type = "pred", terms = c("Land_use_group1_layer"),
                                line.size = 3, colors = "Dark2")
Plot_predictions2 + theme_bw(base_size = 28) #+ facet_wrap(~ Land_use_group1_layer, 1)  #+ scale_color_manual(values = Mycolors1) #+ ylim(4,7.5)

ggpredict(mod1_proportion_BAC)

### code for run the model with several variables

response_vars <- c("CO2", "Ctot", "Corg", "NO2", "Ntot",
                   "SO2", "Stot", "CaO", "pHH2O", "EC..l.",
                   "P2O5", "Cl", "Sr", "SiO2", "Al2O3")

results_list <- lapply(response_vars, function(var) {
  mod <- glmmTMB(as.formula(paste(var, "~ Land_use_group1_layer")), data = Data_BAC_key)
  tidy(mod, effects = "fixed", conf.int = TRUE)
})

# Label columns with response variable names
results_df <- do.call(rbind, Map(function(x, y) { x$response <- y; x }, results_list, response_vars))
results_df <- results_df[,c("response", "term", "estimate", "conf.low", "conf.high", "p.value")] # select columns


write.csv(results_df, "Summary_glmm_results.csv", row.names = FALSE)

Fluxes_elemnets_model <- ggplot(results_df, aes(x = estimate, y = response, colour = term)) + 
  geom
  geom_point(size = 5) +
  geom_jitter() +
  theme_bw(base_size = 28) +
  theme(axis.text.x=element_text(angle = 0, vjust = 0.5)) +
  scale_color_manual(values = c("#2E8B57", "grey", "#8c510a", "#8A7C64")) +
  ylab("function") + xlab("coef") +
  theme(legend.position="right")
Fluxes_elemnets_model

## now showing the significant
results_df_filtered <- results_df %>%
  filter(term != "(Intercept)")

results_df_filtered <- results_df_filtered %>%
  mutate(color_point = ifelse(p.value > 0.05, "grey", as.character(term)))

Fluxes_elemnets_model2 <- ggplot(results_df_filtered, aes(x = estimate, y = response)) + 
  geom_point(aes(color = color_point), size = 5, position = position_dodge(width = 0.7)) +
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high, color = color_point), height = 0.3, position = position_dodge(width = 0.7)) +
  scale_color_manual(values = c(
    "grey" = "grey",
    "Land_use_group1_layerpost_forest_TOP" = "#8A7C64",
    "Land_use_group1_layerforest_BOT" = "#2E8B57",
    "Land_use_group1_layerpost_forest_BOT" = "#8c510a"
  )) +
  theme_bw(base_size = 28) +
  theme(axis.text.x = element_text(angle = 0, vjust = 0.5),
        legend.position = "right") +
  ylab("Response Variable") + xlab("Coefficient Estimate") +
  guides(color = guide_legend(title = "Land Use Group (significant in color, else grey)"))
Fluxes_elemnets_model2 #+ scale_x_break(c(-10, -5)) + scale_x_break(c(5, 10))



###############----------General diversity beta diversity---------#########

#Function to transform phyloseq object to vegan 
veganotu = function(physeq) {
  require("vegan")
  OTU = otu_table(physeq)
  if (taxa_are_rows(OTU)) {
    OTU = t(OTU)
  }
  return(as(OTU, "matrix"))
}

##Bac
#Trasform to vegan
Phylo_BAC_vegan <- veganotu(physeq_BAC_rare) 

# Transform the data
Phylo_BAC_vegan_Hellinger <- decostand(Phylo_BAC_vegan, method = "total")

#The distance
Phylo_BAC_vegan_OTU_dist <- vegdist(Phylo_BAC_vegan_Hellinger, method = "bray") #gower
Phylo_BAC_vegan_dataframe <- as(sample_data(physeq_BAC_rare), "data.frame")

names(Phylo_BAC_vegan_dataframe)
str(Phylo_BAC_vegan_dataframe)
Phylo_BAC_vegan_dataframe$Elevation_.m.a.s.l.._total <- as.numeric(Phylo_BAC_vegan_dataframe$Elevation_.m.a.s.l.._total)


#Ordination method
cap_ord.BAC1 <- ordinate(
  physeq = physeq_BAC_rare, 
  method = "PCoA",
  distance = Phylo_BAC_vegan_OTU_dist,
  formula = ~ CO2 + Ctot + Corg + NO2 + Ntot + SO2 + 
              Stot + CaO + pHH2O + EC..l. + P2O5 + 
              Cl + Sr + SiO2 + Al2O3)

#cap_ord.BAC1$stress
#stressplot(cap_ord.BAC1)

summary(cap_ord.BAC1)


#The graphic community
### Working the plot from the dataframe
cap_plot.BAC1_DF <- plot_ordination(physeq_BAC_rare, ordination = cap_ord.BAC1, color = "Land_use_group1_layer", #label = "Microcosm_ID",#"biplot"
                                    axes = c(1,2),
                                    justDF = TRUE)

## For samples data
BAC_community1 <- cap_plot.BAC1_DF %>% #drop_na() %>% 
  ggscatter(x = "Axis.1", y = "Axis.2", color = "Land_use_group1_layer", #label = "Layer_code",
            shape = "Layer_code", 
            #label = "land_use",#size =  10, 
            mean.point = FALSE, star.plot = FALSE, size = 8,
            #ellipse = TRUE, ellipse.type = "norm", ellipse.alpha = 0, #Other ellipse types: “t”, “norm”, “euclid”, confidence
            #palette = c("lancet"),
            #facet_wrap(~ Time_treatment_basic, 1),
            ggtheme = theme_bw(base_size = 25))  

BAC_community1  + scale_colour_manual(values=c("#008000","#2E8B57","#8c510a","#8A7C64")) 
#scale_shape_manual(values = c(15, 16, 17, 18)) +
#facet_wrap(~ Time_treatment_basic, 1) +
#xlim(-0.2,0.2) # + theme(legend.position="bottom") #+ facet_wrap(~Country, 1)

### The graphic  with ordination

## Remove na data

# Remove samples where storage is "bag"
physeq_BAC_rare_filtered <- subset_samples(physeq_BAC_rare, storage != "bag")

# Impute NAs with mean for selected variables in sample data
physeq_BAC_rare_imput <- data.frame(sample_data(physeq_BAC_rare_filtered))
vars_to_impute <- c("Ctot", "NO2", "Corg", "Ntot", "Stot")

physeq_BAC_rare_imput[vars_to_impute] <- lapply(physeq_BAC_rare_imput[vars_to_impute], function(x) {
  x <- as.numeric(as.character(x))
  ifelse(is.na(x), mean(x, na.rm = TRUE), x)
})
sample_data(physeq_BAC_rare_filtered) <- sample_data(physeq_BAC_rare_imput)

##Bac
#Trasform to vegan
Phylo_BAC_vegan <- veganotu(physeq_BAC_rare_filtered) 

# Transform the data
Phylo_BAC_vegan_Hellinger <- decostand(Phylo_BAC_vegan, method = "total")

#The distance
Phylo_BAC_vegan_OTU_dist <- vegdist(Phylo_BAC_vegan_Hellinger, method = "bray") #gower
Phylo_BAC_vegan_dataframe <- as(sample_data(physeq_BAC_rare_filtered), "data.frame")

names(Phylo_BAC_vegan_dataframe)
str(Phylo_BAC_vegan_dataframe)


#Ordination method
cap_ord.BAC1 <- ordinate(
  physeq = physeq_BAC_rare_filtered, 
  method = "CAP",
  distance = Phylo_BAC_vegan_OTU_dist,
  formula = ~ CO2 + NO2 + Ntot + SO2 + pHCaCl2 + #+ Corg + Ctot  +  Ntot + SO2 +Stot + pHH2O
     CaO + P2O5) #Cl + Sr + SiO2 + Al2O3)


BAC_community2 <- plot_ordination(physeq_BAC_rare_filtered, ordination = cap_ord.BAC1,
                                  color = "Land_use_group1_layer", axes = c(1,2),
                                  #label = "EW_treatment", 
                                  shape = "Layer_code") +
  geom_point(size = 7) + #facet_wrap(~ Plant_culture_type, 1) +
  #geom_point(size = 10, aes(alpha = data.Modeling1_total )) + scale_alpha(range = c(0.1, 1)) + #size = 8
  #scale_shape_manual(values = c(20,17,17,17,17,17,17,17,17,17,17,17,17,17)) +
  theme_bw(base_size = 20)

BAC_community2 + theme(legend.position="right") + scale_colour_manual(values=c("#008000","#2E8B57","#8c510a","#8A7C64")) 

# Now add the environmental variables as arrows
arrowmat <- vegan::scores(cap_ord.BAC1, display = "bp")

# Add labels, make a data.frame
arrowdf <- data.frame(labels = rownames(arrowmat), arrowmat)

# Define the arrow aesthetic mapping
arrow_map <- aes(xend = CAP1, 
                 yend = CAP2, 
                 x = 0, 
                 y = 0, 
                 shape = NULL, 
                 color = NULL, 
                 label = labels)

label_map <- aes(x = 1.3 * CAP1, 
                 y = 1.3 * CAP2, 
                 shape = NULL, 
                 color = NULL, 
                 label = labels)

arrowhead = arrow(length = unit(0.02, "npc"))

BAC_community2 + 
  geom_segment(
    mapping = arrow_map, 
    size = .7, 
    data = arrowdf, 
    color = "Black",
    arrow = arrowhead
  ) + 
  geom_text(
    mapping = label_map, 
    size = 4,  
    data = arrowdf, 
    show.legend = FALSE
  ) + scale_colour_manual(values=c("#008000","#2E8B57","#8c510a","#8A7C64")) 




#PERMANOVA (for constrain data) by country to see the effect of the factors on the composition

mod1_PERMA_BAC <- adonis2(Phylo_BAC_vegan_OTU_dist ~ Land_use_group1_layer + CO2 + Ctot + Corg + NO2 + Ntot + SO2 + 
                            Stot + CaO + pHH2O + EC..l. + P2O5 + pHCaCl2 +
                            Cl + Sr + SiO2 + Al2O3, by = "terms", data = Phylo_BAC_vegan_dataframe)
mod1_PERMA_BAC



##FUN
#Trasform to vegan
Phylo_FUN_vegan <- veganotu(physeq_FUN_rare) 

# Transform the data
Phylo_FUN_vegan_Hellinger <- decostand(Phylo_FUN_vegan, method = "total")

#The distance
Phylo_FUN_vegan_OTU_dist <- vegdist(Phylo_FUN_vegan_Hellinger, method = "bray") #gower
Phylo_FUN_vegan_dataframe <- as(sample_data(physeq_FUN_rare1), "data.frame")

names(Phylo_FUN_vegan_dataframe)

#Ordination method
cap_ord.FUN1 <- ordinate(
  physeq = physeq_FUN_rare1, 
  method = "PCoA",
  distance = Phylo_FUN_vegan_OTU_dist)
#formula = ~ Gram_positive + Gram_negative)

#cap_ord.FUN1$stress
#stressplot(cap_ord.FUN1)

summary(cap_ord.FUN1)


#The graphic community
### Working the plot from the dataframe
cap_plot.FUN1_DF <- plot_ordination(physeq_FUN_rare1, ordination = cap_ord.FUN1, color = "Land_use_group1_layer", #label = "Microcosm_ID",#"biplot"
                                    axes = c(1,2),
                                    justDF = TRUE)

## For samples data
FUN_community1 <- cap_plot.FUN1_DF %>% #drop_na() %>% 
  ggscatter(x = "Axis.1", y = "Axis.2", color = "Land_use_group1_layer", #label = "Layer_code",
            shape = "Layer_code", 
            label = "land_use",#size =  10, 
            mean.point = FALSE, star.plot = FALSE, size = 8,
            #ellipse = TRUE, ellipse.type = "norm", ellipse.alpha = 0, #Other ellipse types: “t”, “norm”, “euclid”, confidence
            #palette = c("lancet"),
            #facet_wrap(~ Time_treatment_basic, 1),
            ggtheme = theme_bw(base_size = 25))  

FUN_community1  + scale_colour_manual(values=c("#006400", "#9ACD32","#9c610a","#8d710a")) 
#scale_shape_manual(values = c(15, 16, 17, 18)) +
#facet_wrap(~ Time_treatment_basic, 1) +
#xlim(-0.2,0.2) # + theme(legend.position="bottom") #+ facet_wrap(~Country, 1)

### The graphic  with ordination

## Remove na data

# Remove samples where storage is "bag"
physeq_FUN_rare_filtered <- subset_samples(physeq_FUN_rare, storage != "bag")

# Impute NAs with mean for selected variables in sample data
physeq_FUN_rare_imput <- data.frame(sample_data(physeq_FUN_rare_filtered))
vars_to_impute <- c("Ctot", "NO2", "Corg", "Ntot", "Stot")

physeq_FUN_rare_imput[vars_to_impute] <- lapply(physeq_FUN_rare_imput[vars_to_impute], function(x) {
  x <- as.numeric(as.character(x))
  ifelse(is.na(x), mean(x, na.rm = TRUE), x)
})
sample_data(physeq_FUN_rare_filtered) <- sample_data(physeq_FUN_rare_imput)

##FUN
#Trasform to vegan
Phylo_FUN_vegan <- veganotu(physeq_FUN_rare_filtered) 

# Transform the data
Phylo_FUN_vegan_Hellinger <- decostand(Phylo_FUN_vegan, method = "total")

#The distance
Phylo_FUN_vegan_OTU_dist <- vegdist(Phylo_FUN_vegan_Hellinger, method = "bray") #gower
Phylo_FUN_vegan_dataframe <- as(sample_data(physeq_FUN_rare_filtered), "data.frame")

names(Phylo_FUN_vegan_dataframe)
str(Phylo_FUN_vegan_dataframe)


#Ordination method
cap_ord.FUN1 <- ordinate(
  physeq = physeq_FUN_rare_filtered, 
  method = "CAP",
  distance = Phylo_FUN_vegan_OTU_dist,
  formula = ~ CO2 + Ctot + NO2 + SO2 + pHCaCl2 + EC..l. +#+ Corg + Ctot  +  Ntot + SO2 +Stot + pHH2O
    CaO) #Cl + Sr + SiO2 + Al2O3)


FUN_community2 <- plot_ordination(physeq_FUN_rare_filtered, ordination = cap_ord.FUN1,
                                  color = "Land_use_group1_layer", axes = c(1,2),
                                  #label = "EW_treatment", 
                                  shape = "Layer_code") +
  geom_point(size = 7) + #facet_wrap(~ Plant_culture_type, 1) +
  #geom_point(size = 10, aes(alpha = data.Modeling1_total )) + scale_alpha(range = c(0.1, 1)) + #size = 8
  #scale_shape_manual(values = c(20,17,17,17,17,17,17,17,17,17,17,17,17,17)) +
  theme_bw(base_size = 20)

FUN_community2 + theme(legend.position="right") + scale_colour_manual(values=c("#008000","#2E8B57","#8c510a","#8A7C64")) 

# Now add the environmental variables as arrows
arrowmat <- vegan::scores(cap_ord.FUN1, display = "bp")

# Add labels, make a data.frame
arrowdf <- data.frame(labels = rownames(arrowmat), arrowmat)

# Define the arrow aesthetic mapping
arrow_map <- aes(xend = CAP1, 
                 yend = CAP2, 
                 x = 0, 
                 y = 0, 
                 shape = NULL, 
                 color = NULL, 
                 label = labels)

label_map <- aes(x = 1.3 * CAP1, 
                 y = 1.3 * CAP2, 
                 shape = NULL, 
                 color = NULL, 
                 label = labels)

arrowhead = arrow(length = unit(0.02, "npc"))

FUN_community2 + 
  geom_segment(
    mapping = arrow_map, 
    size = .7, 
    data = arrowdf, 
    color = "Black",
    arrow = arrowhead
  ) + 
  geom_text(
    mapping = label_map, 
    size = 4,  
    data = arrowdf, 
    show.legend = FALSE
  ) + scale_colour_manual(values=c("#008000","#2E8B57","#8c510a","#8A7C64")) 


#PERMANOVA (for constrain data) by country to see the effect of the factors on the composition

mod2_PERMA_FUN <- adonis2(Phylo_FUN_vegan_OTU_dist ~ Land_use_group1_layer + CO2 + Ctot + Corg + NO2 + Ntot + SO2 + 
                            Stot + CaO + pHH2O + EC..l. + P2O5 + pHCaCl2 +
                            Cl + Sr + SiO2 + Al2O3, by = "terms", data = Phylo_FUN_vegan_dataframe)
mod2_PERMA_FUN


#### Mix models to see the impacts of factors on abundance of microbial gruops

names(physeq_BAC_rare_rel_abun_psmelt)
Rel_abund_phylum <- physeq_BAC_rare_rel_abun_psmelt %>% 
  group_by(Land_use_group1_layer) %>%
  summarise(
    mean_optimum_ph = mean(optimum_ph, na.rm = TRUE),
    sd_optimum_ph = sd(optimum_ph, na.rm = TRUE)
  )

str(Rel_abund_phylum)
physeq_BAC_rare_rel_abun_psmelt$genome_size <- as.numeric(physeq_BAC_rare_rel_abun_psmelt$genome_size)
physeq_BAC_rare_rel_abun_psmelt$optimum_ph <- as.numeric(physeq_BAC_rare_rel_abun_psmelt$optimum_ph)

str(physeq_BAC_rare_rel_abun_psmelt$optimum_ph)

#Graphic and statistic comparation 
Bac_traits1 <- ggplot(Rel_abund_phylum, aes( x=Land_use_group1_layer, y=optimum_ph)) + #color = "Land_use_group1_layer",
  geom_boxplot() +
  #geom_bar(stat = "identity", width = 0.7, position = "fill") +
  theme(axis.text.x=element_text(angle = 0, vjust = 0.5)) +
  #facet_wrap(~Land_use_group1, 1) + 
  scale_color_manual(values=c("#008000","#2E8B57","#8c510a","#8A7C64")) +
  #coord_flip() +
  #geom_boxplot(fill = c("#4682B4", "#FFA500", "#4682B4", "#FFA500", "#4292c6", "#fa9fb5")) +
  #geom_point(colour = c("#FFA07A", "#FF7F50","#FF6347", "#DC143C", "#FF0000", "#B22222"), size = 10) +
  theme(legend.position="botton") +
  xlab("Sample") + ylab("value") 
#ggtitle("Shannon diversity Bacterial Communities") 


######  DEseq2   #######

##Bacteria

## see differential gene abundances
physeq_BAC2 <- physeq_BAC %>%
  subset_samples(Layer_code == "BOT")
view(physeq_BAC2@sam_data)
view(physeq_BAC2@tax_table)
taxa_ranges <- as.data.frame(physeq_BAC2@tax_table)
names(taxa_ranges)
str(physeq_BAC2)


d.physeq.BAC1_FDis_mod <- phyloseq_to_deseq2(physeq_BAC2, ~ Land_use_group1)
d.physeq.BAC1_FDis <- DESeq(d.physeq.BAC1_FDis_mod, test="Wald", fitType="parametric")
plotDispEsts(d.physeq.BAC1_FDis)

resultsNames(d.physeq.BAC1_FDis)
resNorm <- lfcShrink(d.physeq.BAC1_FDis, coef=5, type="normal")


#Just to have the  results without specific contrats of treatments
d.physeq.BAC1_FDis_res <- results(d.physeq.BAC1_FDis, alpha = 0.05)

d.physeq.BAC1_FDis_res_DF <- as.data.frame(d.physeq.BAC1_FDis_res) 
d.physeq.BAC1_FDis_DF <- cbind(as(d.physeq.BAC1_FDis_res_DF, "data.frame"), as(tax_table(physeq_BAC)[rownames(d.physeq.BAC1_FDis_res_DF), ], "matrix"))
alpha = 0.05
d.physeq.BAC1_FDis_res_sig <- d.physeq.BAC1_FDis_res[which(d.physeq.BAC1_FDis_res$pvalue < alpha), ]
d.physeq.BAC1_FDis_res_sig_DF <- as.data.frame(d.physeq.BAC1_FDis_res_sig) 
Sig.OTU <- rownames(d.physeq.BAC1_FDis_res_sig_DF)

mcols(d.physeq.BAC1_FDis_res, use.names=TRUE)


#define the treshold
log_foldchange <- 0

d.physeq.BAC1_FDis_res_sig_DF1 <- cbind(as(d.physeq.BAC1_FDis_res_sig_DF, "data.frame"), as(tax_table(physeq_BAC2)[rownames(d.physeq.BAC1_FDis_res_sig_DF), ], "matrix"))
head(d.physeq.BAC1_FDis_res_sig_DF1)

d.physeq.BAC1_FDis_res_sig_DF1_land_use <- d.physeq.BAC1_FDis_res_sig_DF1 %>%
  mutate(Land_use_layer = ifelse(log2FoldChange > log_foldchange, "Forest_TOP", "Postforest_TOP")) %>%
  mutate(Layer = "TOP")
#write.csv(d.physeq.BAC1_FDis_res_sig_DF1_land_use, file="OUTPUT_d_physeq_BAC1_FDis_res_sig_DF1_land_use_TOP")



d.physeq.BAC1_FDis_res_sig_DF2 <- cbind(as(d.physeq.BAC1_FDis_res_sig_DF, "data.frame"), as(tax_table(physeq_BAC2)[rownames(d.physeq.BAC1_FDis_res_sig_DF), ], "matrix"))
head(d.physeq.BAC1_FDis_res_sig_DF2)

d.physeq.BAC1_FDis_res_sig_DF2_land_use <- d.physeq.BAC1_FDis_res_sig_DF2 %>%
  mutate(Land_use_layer = ifelse(log2FoldChange > log_foldchange, "Forest_BOT", "Postforest_BOT")) %>%
  mutate(Layer = "BOT")
#write.csv(d.physeq.BAC1_FDis_res_sig_DF2_land_use, file="OUTPUT_d_physeq_BAC1_FDis_res_sig_DF2_land_use_BOT")


## combine the rows of the tables for figures 
d.physeq.BAC1_FDis_res_sig_DF_land_use_combine <- bind_rows(d.physeq.BAC1_FDis_res_sig_DF1_land_use, d.physeq.BAC1_FDis_res_sig_DF2_land_use)
view(d.physeq.BAC1_FDis_res_sig_DF_land_use_combine)
write.csv(d.physeq.BAC1_FDis_res_sig_DF_land_use_combine, file="OUTPUT_d_physeq_BAC1_FDis_res_sig_DF_land_use_combine")

## some interpretation
#2. Log2 Fold Change:
#  A positive log2 fold change for Land_use_group1_post_forest_vs_forest means that gene expression is higher in the "post_forest" samples compared to the "forest" samples.
#  Conversely, a negative log2 fold change would indicate that gene expression is lower in "post_forest" compared to "forest".

## this is the one to use with two differet color according to the treatment levels


Differential_abundance_plot1 <- ggplot(d.physeq.BAC1_FDis_DF, 
                                       aes(x = log2FoldChange, 
                                           y = log10(baseMean))) +
  geom_point(aes(color = ifelse(pvalue < alpha & log2FoldChange > log_foldchange, "#008000", 
                         ifelse(pvalue < alpha & log2FoldChange < log_foldchange, "#8c510a", "Gainsboro"))), size = 6) + 
  geom_text(aes(label = ifelse(pvalue < alpha, as.character(genus_SILVA), '')), 
            hjust = 0.5, vjust = 0, size = 5) +
  #scale_shape_manual(values = c(15, 16, 17, 18, 3)) +
  scale_color_identity() +  # Use the colors defined in the aes() mapping
  theme_bw(base_size = 20) + 
  xlab("log2Foldchange") + 
  ylab("log10 of normalized counts") +
  ggtitle("Differential abundances of bacterial Communities between land uses")      

Differential_abundance_plot1

## plot for combine information

d.physeq.BAC1_FDis_res_sig_DF_land_use_combine$Land_use_layer <- factor(d.physeq.BAC1_FDis_res_sig_DF_land_use_combine$Land_use_layer, 
                                                                     levels = c("Forest_TOP","Postforest_TOP","Forest_BOT","Postforest_BOT"))

d.physeq.BAC1_FDis_res_sig_DF_land_use_combine$Layer <- factor(d.physeq.BAC1_FDis_res_sig_DF_land_use_combine$Layer, 
                                                                        levels = c("TOP","BOT"))

names(d.physeq.BAC1_FDis_res_sig_DF_land_use_combine)
physeq_BAC1_plot1 <- ggplot(d.physeq.BAC1_FDis_res_sig_DF_land_use_combine, aes(x= reorder(phylum,log2FoldChange), y = log2FoldChange)) 
physeq_BAC1_plot1 + geom_bar(stat="identity", aes(fill= genus)) +
  scale_fill_manual(values = Mycolors1) +
  facet_wrap(~Layer, 2) + 
  theme_bw(base_size = 18)  +
  coord_flip() +
  theme(axis.text.x=element_text(angle = 90, vjust = 0.5)) 
  #theme(legend.position="botton") 
  


##Fungi

## see differential gene abundances
physeq_FUN2 <- physeq_FUN %>%
  subset_samples(Layer_code == "BOT")
view(physeq_FUN2@sam_data)
view(physeq_FUN2@tax_table)
taxa_ranges <- as.data.frame(physeq_FUN2@tax_table)
names(taxa_ranges)
str(physeq_FUN2)


d.physeq.FUN1_FDis_mod <- phyloseq_to_deseq2(physeq_FUN2, ~ Land_use_group1)

gm_mean <- function(x, na.rm = TRUE) {
  exp(sum(log(x[x > 0]), na.rm = na.rm) / length(x))
}

geoMeans <- apply(counts(d.physeq.FUN1_FDis_mod), 1, gm_mean)
d.physeq.FUN1_FDis_mod_dds_filtered <- estimateSizeFactors(d.physeq.FUN1_FDis_mod, geoMeans = geoMeans)

d.physeq.FUN1_FDis <- DESeq(d.physeq.FUN1_FDis_mod_dds_filtered, test="Wald", fitType="parametric")
plotDispEsts(d.physeq.FUN1_FDis)

resultsNames(d.physeq.FUN1_FDis)
resNorm <- lfcShrink(d.physeq.FUN1_FDis, coef=5, type="normal")


#Just to have the  results without specific contrats of treatments
d.physeq.FUN1_FDis_res <- results(d.physeq.FUN1_FDis, alpha = 0.05)

d.physeq.FUN1_FDis_res_DF <- as.data.frame(d.physeq.FUN1_FDis_res) 
d.physeq.FUN1_FDis_DF <- cbind(as(d.physeq.FUN1_FDis_res_DF, "data.frame"), as(tax_table(physeq_FUN)[rownames(d.physeq.FUN1_FDis_res_DF), ], "matrix"))
alpha = 0.05
d.physeq.FUN1_FDis_res_sig <- d.physeq.FUN1_FDis_res[which(d.physeq.FUN1_FDis_res$pvalue < alpha), ]
d.physeq.FUN1_FDis_res_sig_DF <- as.data.frame(d.physeq.FUN1_FDis_res_sig) 
Sig.OTU <- rownames(d.physeq.FUN1_FDis_res_sig_DF)

mcols(d.physeq.FUN1_FDis_res, use.names=TRUE)


#define the treshold
log_foldchange <- 0

d.physeq.FUN1_FDis_res_sig_DF1 <- cbind(as(d.physeq.FUN1_FDis_res_sig_DF, "data.frame"), as(tax_table(physeq_FUN2)[rownames(d.physeq.FUN1_FDis_res_sig_DF), ], "matrix"))
head(d.physeq.FUN1_FDis_res_sig_DF1)

d.physeq.FUN1_FDis_res_sig_DF1_land_use <- d.physeq.FUN1_FDis_res_sig_DF1 %>%
  mutate(Land_use_layer = ifelse(log2FoldChange > log_foldchange, "Forest_TOP", "Postforest_TOP")) %>%
  mutate(Layer = "TOP")
#write.csv(d.physeq.FUN1_FDis_res_sig_DF1_land_use, file="OUTPUT_d_physeq_FUN1_FDis_res_sig_DF1_land_use_TOP")



d.physeq.FUN1_FDis_res_sig_DF2 <- cbind(as(d.physeq.FUN1_FDis_res_sig_DF, "data.frame"), as(tax_table(physeq_FUN2)[rownames(d.physeq.FUN1_FDis_res_sig_DF), ], "matrix"))
head(d.physeq.FUN1_FDis_res_sig_DF2)

d.physeq.FUN1_FDis_res_sig_DF2_land_use <- d.physeq.FUN1_FDis_res_sig_DF2 %>%
  mutate(Land_use_layer = ifelse(log2FoldChange > log_foldchange, "Forest_BOT", "Postforest_BOT")) %>%
  mutate(Layer = "BOT")
#write.csv(d.physeq.FUN1_FDis_res_sig_DF2_land_use, file="OUTPUT_d_physeq_FUN1_FDis_res_sig_DF2_land_use_BOT")


## combine the rows of the tables for figures 
d.physeq.FUN1_FDis_res_sig_DF_land_use_combine <- bind_rows(d.physeq.FUN1_FDis_res_sig_DF1_land_use, d.physeq.FUN1_FDis_res_sig_DF2_land_use)
view(d.physeq.FUN1_FDis_res_sig_DF_land_use_combine)
write.csv(d.physeq.FUN1_FDis_res_sig_DF_land_use_combine, file="OUTPUT_d_physeq_FUN1_FDis_res_sig_DF_land_use_combine")

## some interpretation
#2. Log2 Fold Change:
#  A positive log2 fold change for Land_use_group1_post_forest_vs_forest means 
#  that gene expression is higher in the "post_forest" samples compared to the "forest" samples.
#  Conversely, a negative log2 fold change would indicate that gene expression is lower in "post_forest" compared to "forest".

## this is the one to use with two differet color according to the treatment levels


Differential_abundance_plot1 <- ggplot(d.physeq.FUN1_FDis_DF, 
                                       aes(x = log2FoldChange, 
                                           y = log10(baseMean))) +
  geom_point(aes(color = ifelse(pvalue < alpha & log2FoldChange > log_foldchange, "#008000", 
                                ifelse(pvalue < alpha & log2FoldChange < log_foldchange, "#8c510a", "Gainsboro"))), size = 6) + 
  geom_text(aes(label = ifelse(pvalue < alpha, as.character(genus_SILVA), '')), 
            hjust = 0.5, vjust = 0, size = 5) +
  #scale_shape_manual(values = c(15, 16, 17, 18, 3)) +
  scale_color_identity() +  # Use the colors defined in the aes() mapping
  theme_bw(base_size = 20) + 
  xlab("log2Foldchange") + 
  ylab("log10 of normalized counts") +
  ggtitle("Differential abundances of FUNterial Communities between land uses")      

Differential_abundance_plot1

## plot for combine information

d.physeq.FUN1_FDis_res_sig_DF_land_use_combine$Land_use_layer <- factor(d.physeq.FUN1_FDis_res_sig_DF_land_use_combine$Land_use_layer, 
                                                                        levels = c("Forest_TOP","Postforest_TOP","Forest_BOT","Postforest_BOT"))

d.physeq.FUN1_FDis_res_sig_DF_land_use_combine$Layer <- factor(d.physeq.FUN1_FDis_res_sig_DF_land_use_combine$Layer, 
                                                               levels = c("TOP","BOT"))

names(d.physeq.FUN1_FDis_res_sig_DF_land_use_combine)
physeq_FUN1_plot1 <- ggplot(d.physeq.FUN1_FDis_res_sig_DF_land_use_combine, aes(x= reorder(Class.mothur.UNITEv9_sh_dynamic,log2FoldChange), y = log2FoldChange)) 
physeq_FUN1_plot1 + geom_bar(stat="identity", aes(fill= primary_lifestyle.FungalTraits)) +
  scale_fill_manual(values = Mycolors2) +
  facet_wrap(~Layer, 2) + 
  theme_bw(base_size = 18)  +
  coord_flip() +
  #theme(legend.position="botton") +
  theme(axis.text.x=element_text(angle = 90, vjust = 0.5))


##### Here correlation between the metals and alpha diversity #####

library(ggpubr)
physeq_BAC_general_diversity_eveness$Zn_shoot <- as.numeric(physeq_BAC_general_diversity_eveness$Zn_shoot)
physeq_BAC_general_diversity_eveness$Cd_shoot <- as.numeric(physeq_BAC_general_diversity_eveness$Cd_shoot)
physeq_BAC_general_diversity_eveness$Zn_root <- as.numeric(physeq_BAC_general_diversity_eveness$Zn_root)
physeq_BAC_general_diversity_eveness$Cd_root <- as.numeric(physeq_BAC_general_diversity_eveness$Cd_root)


sapply(physeq_BAC_general_diversity_eveness, class)

res <- cor.test(physeq_BAC_general_diversity_eveness$Shannon, as.numeric(physeq_BAC_general_diversity_eveness$Zn_shoot), 
                method = "spearman")
res

names(physeq_BAC_general_diversity_eveness)
ggscatter(physeq_BAC_general_diversity_eveness, x = "Zn_shoot", y = "Shannon", 
          color = "Soil", shape = "Climate",
          add = "reg.line", conf.int = TRUE, 
          cor.coef = TRUE, cor.method = "spearman",
          xlab = "Zn_concentration", ylab = "diversity")



##### Now correlation between taxa fluxes and elements   ######
## from Natalias (Marie Muehe) script

### BAC

#BAC
ASV.BAC.table_FAPROTAX <- as.data.frame(read.delim("func_table_cluster_ecorespira_counts.txt", head = TRUE, row.names=1, stringsAsFactors = TRUE))
Taxonomy.BAC.table_FAPROTAX  <- read.delim ("func_table_cluster_ecorespira_functions.txt", row.names=1, stringsAsFactors = TRUE)
Enviromen_table_BAC_FAPROTAX  <- read.delim ("Metadata_ecorespira_BAC_V6_08_25_FAPROTAX.txt", header = T, row.names=1)

#to do Phyloseq method for BAC with the FAPROTAX functions
ASV.BAC_FAPROTAX <- otu_table (ASV.BAC.table_FAPROTAX[1:92, ], taxa_are_rows = TRUE)
TAX.BAC_FAPROTAX <- tax_table (as.matrix(Taxonomy.BAC.table_FAPROTAX[1:92, ])) 
SAM_FAPROTAX <- sample_data(data.frame(Enviromen_table_BAC_FAPROTAX))
#TREE.BAC <- phy_tree(tree.BAC)
physeq_BAC_FAPROTAX <- phyloseq(ASV.BAC_FAPROTAX, TAX.BAC_FAPROTAX, SAM_FAPROTAX)

physeq_BAC4 <-  physeq_BAC_FAPROTAX %>%
  subset_samples(storage != "bag") %>%
  #subset_taxa(Phylum == "ProteoBACeria") %>%
  select_sample_data(Land_use_group1_layer, CO2, Ctot, Corg, NO2, Ntot, SO2, 
                     Stot, CaO, pHH2O, EC..l., P2O5, pHCaCl2,  Cl, Sr, SiO2, Al2O3)

#whole variables
#select_sample_data(Land_use_group1_layer, SiO2, TiO2, Al2O3, Fe2O3, MnO, MgO, CaO, Na2O, K2O, P2O5, 
#                   CO2, Ctot, Corg, NO2, Ntot, SO2, Stot, LOI, CIA, 
#                   pHH2O, pHCaCl2, As, Ba, Be, Br, Cd, Ce, Cl, Co, Cr, 
#                   Cs, Cu, Dy, Er, Eu, Ga, Gd, Ge, Hf, Hg, Ho, La, Li, Lu, Mn, 
#                   Mo, Nb, Nd, Ni, Pb, Pr, Rb, Sb, Sc, Sm, Sn, Sr, Ta, Th, Tl, 
#                   Tm, U, V, W, Y, Yb, Zn, Zr)
physeq_BAC4@sam_data

physeq_BAC4_taxa <- as.data.frame(physeq_BAC4@tax_table)
physeq_BAC4_taxa$RowNames <- rownames(physeq_BAC4_taxa)
colnames(physeq_BAC4_taxa)[colnames(physeq_BAC4_taxa) == "RowNames"] <- "Taxa"


Correlation_phylo_variables <- taxa.env.correlation(physeq_BAC4, "Land_use_group1_layer", method = "spearman",
                                                    pvalue.threshold = 0.05, padjust.method = "BH", adjustment = 3,
                                                    num.taxa = 50, select.variables = NULL)

Correlation_phylo_variables_taxo <- Correlation_phylo_variables %>%
  left_join(physeq_BAC4_taxa, by = "Taxa")
#write.csv(Correlation_phylo_variables_taxo, file="OUTPUT_Correlation_phylo_metabolites_taxo_total")

Correlation_phylo_variables_taxo$Type <- factor(Correlation_phylo_variables_taxo$Type, 
                                                levels = c("forest_TOP","forest_BOT","post_forest_TOP","post_forest_BOT"))



Figure_example1 <- ggplot(aes(x=Env, y=ta1, fill=Correlation), data=Correlation_phylo_variables_taxo) +
  scale_y_discrete(limits=rev) + ggplot2::geom_tile() + 
  scale_fill_gradient2(low="#2C7BB6", mid="white", high="#D7191C") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust=0.5)) +
  #theme(axis.title.x=element_blank(), # eliminar label en x
  #      axis.text.x=element_blank(),  # eliminar label en x
  #      axis.ticks.x=element_blank()) +  # eliminar label en x
  geom_text(aes(label=Significance), color="black", size=3)+labs(y=NULL, x=NULL) +
  facet_grid(. ~ Type, drop=TRUE,scale="free",space="free_x") +
  theme(strip.text.x = element_text(size = 7)) + # Aumentyar tama?o de titulo d eparametros
  theme(strip.background = element_rect(fill = "white"))


### FUN

names(physeq_FUN_rare_rel_abun_psmelt)
physeq_FUN_rare_rel_abun@tax_table
names(physeq_FUN_rare_rel_abun@sam_data)

physeq_FUN4 <-  physeq_FUN_rare_rel_abun %>%
  subset_samples(storage != "bag") %>%
  #subset_taxa(Phylum == "Proteobaceria") %>%
  select_sample_data(Land_use_group1_layer, CO2, Ctot, Corg, NO2, Ntot, SO2, 
  Stot, CaO, pHH2O, EC..l., P2O5, pHCaCl2,  Cl, Sr, SiO2, Al2O3)
  #whole variables
  #select_sample_data(Land_use_group1_layer, SiO2, TiO2, Al2O3, Fe2O3, MnO, MgO, CaO, Na2O, K2O, P2O5, 
  #                   CO2, Ctot, Corg, NO2, Ntot, SO2, Stot, LOI, CIA, 
  #                   pHH2O, pHCaCl2, As, Ba, Be, Br, Cd, Ce, Cl, Co, Cr, 
  #                   Cs, Cu, Dy, Er, Eu, Ga, Gd, Ge, Hf, Hg, Ho, La, Li, Lu, Mn, 
  #                   Mo, Nb, Nd, Ni, Pb, Pr, Rb, Sb, Sc, Sm, Sn, Sr, Ta, Th, Tl, 
  #                   Tm, U, V, W, Y, Yb, Zn, Zr)
physeq_FUN4@sam_data

physeq_FUN4_taxa <- as.data.frame(physeq_FUN4@tax_table)
physeq_FUN4_taxa$RowNames <- rownames(physeq_FUN4_taxa)
colnames(physeq_FUN4_taxa)[colnames(physeq_FUN4_taxa) == "RowNames"] <- "Taxa"


Correlation_phylo_variables <- taxa.env.correlation(physeq_FUN4, "Land_use_group1_layer", method = "spearman",
                                                    pvalue.threshold = 0.05, padjust.method = "BH", adjustment = 3,
                                                    num.taxa = 50, select.variables = NULL)

Correlation_phylo_variables_taxo <- Correlation_phylo_variables %>%
  left_join(physeq_FUN4_taxa, by = "Taxa")
#write.csv(Correlation_phylo_variables_taxo, file="OUTPUT_Correlation_phylo_metabolites_taxo_total")

Correlation_phylo_variables_taxo$Type <- factor(Correlation_phylo_variables_taxo$Type, 
                                                levels = c("forest_TOP","forest_BOT","post_forest_TOP","post_forest_BOT"))

Figure_example1 <- ggplot(aes(x=Env, y=primary_lifestyle.FungalTraits, fill=Correlation), data=Correlation_phylo_variables_taxo) +
  scale_y_discrete(limits=rev) + ggplot2::geom_tile() + 
  scale_fill_gradient2(low="#2C7BB6", mid="white", high="#D7191C") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust=0.5)) +
  #theme(axis.title.x=element_blank(), # eliminar label en x
  #      axis.text.x=element_blank(),  # eliminar label en x
  #      axis.ticks.x=element_blank()) +  # eliminar label en x
  geom_text(aes(label=Significance), color="black", size=3)+labs(y=NULL, x=NULL) +
  facet_grid(. ~ Type, drop=TRUE,scale="free",space="free_x") +
  theme(strip.text.x = element_text(size = 7)) + # Aumentyar tama?o de titulo d eparametros
  theme(strip.background = element_rect(fill = "white"))


                                                              I am making somke test for keep the chnages of ths file




