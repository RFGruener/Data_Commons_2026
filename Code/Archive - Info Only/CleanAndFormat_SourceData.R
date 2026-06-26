# Cleaning and Formatting DepMap Data

# Goal: format data into Expression-ProteinCoding-TPM_DepMap_25Q2_Original.csv

##### SET UP #################

## This script expects there to be a folder called "Source Data" in the working directory
### 


####### libraries ################
library(here) #working directory is set by the Rproj. Ensures consistency
library(tidyverse)
library(readxl)
library(magrittr)

############ load in the datasets ###################

### list all the files, with the full path: 
csv_source_files <- list.files(here("Source_Data/DepMap"), recursive = T, pattern = "\\.csv", full.names = T)

### get names of all the files, without the full path and without extension
csv_source_names <- gsub(pattern = ".*/|\\.csv", replacement = "", x = csv_source_files)

### read in all the files, providing names for the files (replace any - with an _)
for(i in 1:length(csv_source_files)){
  temp <- read_csv(file = csv_source_files[i])
  assign(value = temp, x = gsub(pattern = "-", replacement = "_", csv_source_names[i]))
}

rm(temp)

#rename columns for Expression and Drug_sensitivity_AUC matrices

colnames(CCLE_expression_full)[1] <- "DepMap_ID"
colnames(`Drug_sensitivity_AUC_(CTD^2)`)[1] <- "DepMap_ID"

#rename Drug_sensitivity matrix because that name sucks

Drug_sensitivity_AUC_CTD2 <- `Drug_sensitivity_AUC_(CTD^2)`
rm(`Drug_sensitivity_AUC_(CTD^2)`)


########## Cell Line Metadata ###########################

# first, issue: 
#there are actually two cell line in the harmonized data that are listed as having two different "Cell_Line_Name_In_Dataset" for the same database (CTRPv2)
#this creates an issue for joining the data later, the cell lines are MDA-MB-157 and Rh30

#look for duplicates in harmonized dataset: 
Harmonized_CCL_Data_v1.0 %>% 
  group_by(Dataset) %>% 
  filter(duplicated(Harmonized_Cell_Line_ID))

#get duplicate vector
dups_in_CTRP <- Harmonized_CCL_Data_v1.0 %>% 
  filter(Dataset == "CTRPv2") %>% 
  filter(duplicated(Harmonized_Cell_Line_ID)) %>% 
  pull(Harmonized_Cell_Line_ID)

#visualize duplicates
Harmonized_CCL_Data_v1.0 %>% 
  filter(Dataset == "CTRPv2",
         Harmonized_Cell_Line_ID %in% dups_in_CTRP)

#figure out what name DepMap uses

RRID_dups_in_CTRP <- gsub(pattern = ".* \\(RRID:|\\)", replacement = "", x = dups_in_CTRP)

temp <- sample_info %>% 
  filter(RRID %in% RRID_dups_in_CTRP)

# But only one for MDAMB157 with one Depmap identifier: ACH-000621, cell line name: MDA-MB-157
# turns out Depmap has two identifiers for RH30/SJRH30, even though they seem like they are the same cell line (according to Cellosaurus)
## ACH-000833 has both dose_response information
## ACH-001189 has neither, so I'm going to merge this sample_info data together this second occurrence from both 

RH30 <- sample_info %>% 
  filter(DepMap_ID%in% c("ACH-000833", "ACH-001189"))

RH30[1, as.vector(is.na(RH30[1,]))] <- RH30[2, as.vector(is.na(RH30[1,]))] #replace any information SJRH30 has for RH30
RH30[1, "alias"] <- "SJRH30" #add SJRH30 as an alias

sample_info[sample_info$DepMap_ID == "ACH-000833", ] <- RH30[1 , ] #now replace the sample_info row on RH30 with this updated row

sample_info[sample_info$DepMap_ID == "ACH-000833", ] #check, looks good

#remove ACH-001189 from the sample info to update sample_info 
sample_info <- sample_info %>% 
  filter(DepMap_ID != "ACH-001189")

#remove duplicates from Harmonized_CCL_Data_v1

Harmonized_CCL_Data_v1.0 <- Harmonized_CCL_Data_v1.0 %>% 
  group_by(Dataset) %>% 
  filter(!duplicated(Harmonized_Cell_Line_ID)) %>% 
  ungroup()

############# Names ################################## 
#CCL_Metadata file:
## IDs (from Sanger most likely)
## Names (Name in DepMap, Name in GDSC, Name in Huang, Synonyms from harmonized)
## Patient Data (cross-reference): Age, Male/Female, Primary/Metastasis, sample_collection_site
## Disease and disease subtypes

#separate the "harmonized_name" out into RRID for cross-reference
Harmonized_CCL_Data_v1.0 <- Harmonized_CCL_Data_v1.0 %>% 
  separate(col = Harmonized_Cell_Line_ID, into = c("Harmonized_Name", "RRID"), sep = " \\(RRID:", remove = FALSE) %>% 
  mutate(RRID = sub(pattern = "\\)", replacement = "", x = .$RRID))

length(unique(Harmonized_CCL_Data_v1.0$RRID)) #1448 CCLs
length(unique(sample_info$RRID)) #1672 CCLs, DepMap has more

#create CCL_meta outline
CCL_Meta <- sample_info %>% 
  select(DepMap_ID, RRID, COSMICID, WTSI_Master_Cell_ID, DepMap_Name = cell_line_name, everything())

#### Create a column for GDSC, CTRP, and PRISM

#### GDSC Names ####

#question: does GDSCv1 and GDSCv2 use the same names? 

Harmonized_CCL_Data_v1.0 %>% 
  filter(grepl(pattern = "GDSC", x = Dataset)) %>% #filters for CCLs that appear in either GDSC1 and GDSC2
  select(RRID, Cell_Line_Name_In_Dataset, Dataset) %>% 
  filter(RRID %in% .$RRID[duplicated(RRID)]) %>% #filters for only the names that appear both in GDSC1 and GDSC2
  count(Cell_Line_Name_In_Dataset) %$% #counts the Cell_Line_Name, should be 2 for every cell line
  table(.$n == 2) 

#answer, GDSCv1 and GDSCv2 use the same names, can just use one column for GDSC

CCL_Meta <- Harmonized_CCL_Data_v1.0 %>% 
  filter(grepl(pattern = "GDSC", x = Dataset)) %>% #filters for CCLs that appear in either GDSC1 and GDSC2
  select(RRID, GDSC_Name = Cell_Line_Name_In_Dataset) %>% 
  filter(!is.na(RRID)) %>% 
  distinct() %>% 
  full_join(CCL_Meta, ., by = "RRID") 
#NB: There are 2 CCLs that are in GDSC that don't have a DepMap ID 

# Future Robert: They actually do have DepMap ID's, just not in sample_info for some reason. Best to add those back in NOW!!! 
Missing_DepmapIDs <- CCL_Meta %>% 
  filter(is.na(DepMap_ID)) %>% 
  pull(RRID)

CCL_Meta[CCL_Meta$RRID %in% Missing_DepmapIDs, 1] <- c("ACH-000338", "ACH-001227")

#### CTRP Names #### 
#there is a discrepency between the CTRP data we have which has over 1000 cell lines in CTRP
  #and the DepMap CTRP data, which has only 815 DepMap_IDs...
  #so I guess we will put in both

#get this from Drug_sensitivity_AUC_CTD2 file

CCL_Meta <- Drug_sensitivity_AUC_CTD2 %>% 
  select(DepMap_ID) %>% 
  mutate(DepMap_AUC_Name = DepMap_ID)  %>% 
  full_join(CCL_Meta, ., by = "DepMap_ID")

CCL_Meta <- Harmonized_CCL_Data_v1.0 %>% 
  filter(grepl(pattern = "CTRP", x = Dataset)) %>% #filters for CCLs that appear in CTRP
  select(RRID, CTRP_Name_Original = Cell_Line_Name_In_Dataset) %>% 
  filter(!is.na(RRID)) %>% #filters out KRIJ but that's probably okay 
  distinct() %>% 
  full_join(CCL_Meta, ., by = "RRID")

#### PRISM Names #### 

#PRISM uses DepMap IDs for names, so use that for joining instead
CCL_Meta <- Harmonized_CCL_Data_v1.0 %>% 
  filter(grepl(pattern = "PRISM", x = Dataset)) %>% #filters for CCLs that appear in PRISM
  select(DepMap_ID = Cell_Line_Name_In_Dataset) %>% 
  mutate(PRISM_name = DepMap_ID) %>% 
  full_join(CCL_Meta, ., by = "DepMap_ID") 
  

#replace alias column in CCL_Meta with Harmonized Synonyms

CCL_Meta <- Harmonized_CCL_Data_v1.0 %>% 
  select(RRID, Harmonized_Name, Synonyms) %>% 
  distinct() %>% 
  filter(!is.na(RRID)) %>% 
  full_join(CCL_Meta, ., by = "RRID") %>% 
  mutate(Synonyms = if_else(is.na(Synonyms), alias, Synonyms)) %>% 
  select(-alias, -stripped_cell_line_name) 


#clean up the columns a bit
CCL_Meta <- CCL_Meta %>% 
  select(DepMap_ID, RRID, COSMICID, WTSI_Master_Cell_ID, 
         Harmonized_Name, DepMap_Name, GDSC_Name, PRISM_name, DepMap_AUC_Name, CTRP_Name_Original, CCLE_Name, Synonyms,
         everything())
  

############# Patient Data ################################## 
#CCL_Metadata file:
## IDs (from Sanger most likely)
## Names (Name in DepMap, Name in GDSC, Name in Huang, Synonyms from harmonized)
## Patient Data (cross-reference): Age, Male/Female, Primary/Metastasis, sample_collection_site
## Disease and disease subtypes

#Age
#Check if the ages match
meta_age <- CCL_Meta %>% 
  select(RRID, age) %>% 
  distinct() %>% 
  filter(!is.na(RRID))

harm_age <- Harmonized_CCL_Data_v1.0 %>% 
  select(RRID, Numeric_Age_in_Years) %>% 
  distinct() %>%
  filter(!is.na(RRID)) %>% 
  mutate(Numeric_Age_in_Years = as.numeric(Numeric_Age_in_Years)) #Numeric Age in Years has both "NA" and "Age Unspecified" Character values


age_crossreference <- full_join(meta_age, harm_age, by = "RRID") 

#there are quite a few differences between reported ages
age_crossreference %>% 
  mutate(Diff = age - Numeric_Age_in_Years) %>% 
  filter(Diff != 0)

#I trust cellosaurus more than DepMap for Age,
## so lets use the Harmonized ages unless DepMap can fill in the gap 
## there are 93 samples in this table where DepMap has the data but Cellosaurus didn't
## Also, use DepMap ages for any other cell line it has that Harmonized doesn't

age_crossreference <- age_crossreference %>% 
  mutate(Numeric_Age_in_Years = if_else(is.na(Numeric_Age_in_Years), age, Numeric_Age_in_Years)) %>% 
  select(RRID, Age_in_years = Numeric_Age_in_Years)

CCL_Meta <- full_join(CCL_Meta, age_crossreference, by = "RRID") %>% 
  select(-age)
  
######### Sex ##############

#sex data from DepMap
meta_sex <- CCL_Meta %>% 
  select(RRID, Sex_DepMap = sex) %>% 
  distinct() %>% 
  filter(!is.na(RRID))

#sex data from review
harm_sex <- Harmonized_CCL_Data_v1.0 %>% 
  select(RRID, Sex_Harmonized = Gender) %>% 
  distinct() %>%
  filter(!is.na(RRID)) 


#join them together
sex_crossreference <- full_join(meta_sex, harm_sex, by = "RRID") 

#get rid of Unknown and replace with NAs
sex_crossreference <- sex_crossreference %>% 
  mutate(across(.cols = c(Sex_DepMap, Sex_Harmonized),
                .fns = ~na_if(., "Unknown") )) %>% #probably not the best way to do it, but using na_if twice to remove unknown or sex unspecified values
  mutate(across(.cols = c(Sex_DepMap, Sex_Harmonized),
                .fns = ~na_if(., "Sex unspecified") )) 

#there is one CCL that where the data was incongruous between the datasets
problem_CCLs <- sex_crossreference %>% 
  drop_na() %>% #drop all rows with NA values
  mutate(check = if_else(Sex_DepMap == Sex_Harmonized, "Check", "Mismatch")) %>% 
  filter(check == "Mismatch") %>% 
  pull(RRID)

CCL_Meta <- sex_crossreference %>% 
  mutate(sex = if_else(is.na(Sex_DepMap), Sex_Harmonized, Sex_DepMap)) %>% 
  mutate(sex = ifelse(RRID %in% problem_CCLs, NA, sex)) %>% 
  select(RRID, sex_cross = sex) %>% 
  full_join(CCL_Meta, ., by = "RRID") %>% 
  mutate(sex = ifelse(is.na(sex_cross), sex, sex_cross)) %>% #use sex_cross if available, use sex otherwise
  select(-sex_cross) %>% 
  mutate(sex = na_if(x = sex, y = "Unknown")) #have to throw in another na_if because DepMap lists sex as "unknown" many times



 #Primary/Metastasis & sample_collection_site
  
#Primary/Metastasis and sample_collection_site columns are only available in DepMap's Dataset,
#so have to keep just those

#rename some columns to have consistent formatting

CCL_Meta <- CCL_Meta %>% 
  select(DepMap_ID, RRID, COSMIC_ID = COSMICID, WTSI_Master_Cell_ID, Sanger_Model_ID, #IDs
         Harmonized_Name, DepMap_Name, GDSC_Name, PRISM_Name = PRISM_name, DepMap_AUC_Name, CTRP_Name_Original, CCLE_Name, Synonyms, #names
         Sex = sex, Age_in_Years = Age_in_years, Primary_or_Metastasis = primary_or_metastasis, Sample_Collection_Site = sample_collection_site, #clinical info
         everything())

#remove two columns that are superfluous 
CCL_Meta <- CCL_Meta %>% 
  select(-source, -depmap_public_comments) #removes these two since source changes by dataset and depmap_public_comment is NA all the way down

#reorder the columns again
CCL_Meta <- CCL_Meta %>% 
  select(DepMap_ID, RRID, COSMIC_ID, WTSI_Master_Cell_ID, Sanger_Model_ID, #IDs
         Harmonized_Name, DepMap_Name, GDSC_Name, PRISM_Name, DepMap_AUC_Name, CTRP_Name_Original, CCLE_Name, Synonyms, #names
         Sex, Age_in_Years, Primary_or_Metastasis, Sample_Collection_Site, #clinical info
         everything())

############# Disease Data ################################## 
#CCL_Metadata file:
## IDs (from Sanger most likely)
## Names (Name in DepMap, Name in GDSC, Name in Huang, Synonyms from harmonized)
## Patient Data (cross-reference): Age, Male/Female, Primary/Metastasis, sample_collection_site
## Disease and disease subtypes


#ugh this is going to be a pain. DepMap's Subtype and lineage_sub_subtype are more specific than the harmonized dataset
## but the disease is less specific often
## Want to know if it is Lung Cancer > NSCLC > Adenocarcinoma (other details) or Leukemia > ALL > B-ALL (other details)
# So Tissue > Disease > Disease Subtype > Subcategory | | Category (Lung Cancer/Leukemia)

#first compare CCL_meta's primary_disease & lineage to Harmonized_CCL simple_cancer tyupe and primary category

tissue_CCL_meta <- CCL_Meta %>% select(RRID, primary_disease, lineage) %>% drop_na(RRID)
tissue_Harm <- Harmonized_CCL_Data_v1.0 %>% 
  select(RRID, Simple_Cancer_Type, Cancer_Statistics_2017_Primary_Category, Cancer_Statistics_2017_Subcategory) %>%
  drop_na(RRID) %>% 
  distinct()

disease_crossvalidate <- full_join(tissue_CCL_meta, tissue_Harm, by = "RRID")

#first, are there any NA values for primary disease for CCL_Meta
table(is.na(CCL_Meta$primary_disease)) #yes, 51
table(is.na(disease_crossvalidate$primary_disease)) #50 after removing NA from RRIDs

#let's look at them: 
temp <- disease_crossvalidate %>% 
  filter(is.na(primary_disease))

#there are at least a few that are known in Harmonized, but not in DepMap
##looks like once again, there are unknown and NA values as characters in the Harmonized data... sigh

disease_crossvalidate <- disease_crossvalidate %>% 
mutate(across(.cols = everything(),
              .fns = ~na_if(., "unknown") )) %>% #probably not the best way to do it, but using na_if twice to remove unknown or sex unspecified values
  mutate(across(.cols = everything(),
                .fns = ~na_if(., "NA") )) 

########### MANUAL CURATION AND CROSSREFERENCING OF DISEASE ################## 
#let's see if we can create a map by shrinking removing the IDs and seeing what combination of categories remain

map <- disease_crossvalidate %>% 
  select(RRID, primary_disease, lineage, Simple_Cancer_Type) %>%  #drop the other Harm ones because they map nicely 
  drop_na(primary_disease) %>% 
  drop_na(Simple_Cancer_Type) %>% 
  select(-RRID) %>% 
  distinct()

#okay, some of this looks pretty good, but some of this is TRASH!!! 

#all the problematic rows: 
map[c(13, 15, 21, 23, 25, 26, 29, 31, 32, 33, 40, 41, 44, 45, 46, 47, 50, 54, 55, 57, 59, 60, 61, 64, 65, 68), ]

problem_children <- map[c(13, 15, 21, 23, 25, 26, 29, 31, 32, 33, 40, 41, 44, 45, 46, 47, 50, 54, 55, 57, 59, 60, 61, 64, 65, 68), ] %>% 
  mutate(mess = paste(primary_disease, lineage, Simple_Cancer_Type, sep = "_"))

#what ID's are they? 

questionable_disease <- disease_crossvalidate %>% 
  mutate(mess = paste(primary_disease, lineage, Simple_Cancer_Type, sep = "_")) %>% 
  semi_join(x = ., problem_children, by = "mess")
  
# Here are all the CCLs with different Disease specifications


problem_CCLs_disease <- c("CVCL_1194", "CVCL_0993", "CVCL_0825", "CVCL_0863", "CVCL_1740", "CVCL_0715", "CVCL_0660", 
"CVCL_0959", "CVCL_3806", "CVCL_0698", "CVCL_0871", "CVCL_0711", "CVCL_1038", "CVCL_0628", 
"CVCL_0979", "CVCL_M155", "CVCL_0891", "CVCL_3386", "CVCL_1743", "CVCL_0941", "CVCL_0726", 
"CVCL_0878", "CVCL_1031", "CVCL_0707", "CVCL_1058", "CVCL_0836", "CVCL_0928", "CVCL_0933", 
"CVCL_0888", "CVCL_0814", "CVCL_0938", "CVCL_0942", "CVCL_0846", "CVCL_0966", "CVCL_1221",
"CVCL_0882", "CVCL_1404", "CVCL_6950", "CVCL_3156", "CVCL_0932", "CVCL_3605", "CVCL_2182", 
"CVCL_0827", "CVCL_0819", "CVCL_3007", "CVCL_2019", "CVCL_2255", "CVCL_2526", "CVCL_0855", 
"CVCL_0533", "CVCL_6573", "CVCL_M156", "CVCL_X981", "CVCL_6583", "CVCL_0816", "CVCL_2522", 
"CVCL_1703", "CVCL_7151", "CVCL_V617", "CVCL_0037", "CVCL_3775", "CVCL_1732", "CVCL_0360", 
"CVCL_0363", "CVCL_1451", "CVCL_1109", "CVCL_1225", "CVCL_1398", "CVCL_1733", "CVCL_1180", 
"CVCL_0761", "CVCL_1604", "CVCL_3407")


# I spot checked a few, and they look like the DepMap Disease classifications are the most accurate ones,
# so I'm actually just going to leave this data for now and not bother with any further cross checking

############ DRUG SENSITIVITY FILE ##################### 

#Columns: Drug, GDSC1_IC50_Published, GDSC1_AUC_Published, GDSC2_IC50_Published,.... 

GDSC1 <- GDSC1_fitted_dose_response_25Feb20 %>% 
  select(COSMIC_ID, Sanger_Model_ID = SANGER_MODEL_ID, DRUG_NAME, DRUG_ID,
         LN_IC50_GDSC1_Published = LN_IC50, AUC_GDSC1_Published = AUC) %>% 
  mutate(IC50_GDSC1_Published = exp(LN_IC50_GDSC1_Published)) %>% 
  mutate(DRUG_ID = paste(DRUG_NAME, DRUG_ID, sep = "_"))

GDSC1 <- CCL_Meta %>% 
  select(DepMap_ID, COSMIC_ID) %>% 
  left_join(x = GDSC1, ., by = "COSMIC_ID")

GDSC1 <- CCL_Meta %>% 
  select(DepMap_ID_2 = DepMap_ID, Sanger_Model_ID) %>% 
  left_join(x = GDSC1, ., by = "Sanger_Model_ID")

GDSC1 <- GDSC1 %>% mutate(DepMap_ID = ifelse(is.na(DepMap_ID), DepMap_ID_2, DepMap_ID)) %>% 
  select(-DepMap_ID_2)

problem_children <- GDSC1 %>% filter(is.na(DepMap_ID))

#okay, you have to be kidding me,
#the problem is actually with GDSC dataset, they have the wrong SANGER_ID for SC-1 in their dataset. 

#just join by names from before you numbskull 

# GDSC1 <- GDSC1_fitted_dose_response_25Feb20 %>% 
#   select(GDSC_Name = CELL_LINE_NAME, COSMIC_ID, Sanger_Model_ID = SANGER_MODEL_ID, DRUG_NAME, DRUG_ID,
#          LN_IC50_GDSC1_Published = LN_IC50, AUC_GDSC1_Published = AUC) %>% 
#   mutate(IC50_GDSC1_Published = exp(LN_IC50_GDSC1_Published)) %>% 
#   mutate(DRUG_ID = paste(DRUG_NAME, DRUG_ID, sep = "_"))
# 
# GDSC_name_map <- CCL_Meta %>% 
#   select(DepMap_ID, GDSC_Name) %>%
#   drop_na(GDSC_Name)
# 
# GDSC1 <- CCL_Meta %>% 
#   select(DepMap_ID, GDSC_Name) %>%
#   drop_na(GDSC_Name) %>% 
#   left_join(x = GDSC1, ., by = c("GDSC_Name"))

problem_child <- CCL_Meta %>% filter(GDSC_Name == "KOSC-2")

# there is a problem with KOSC-2 cell line, specifically, ACH-002260 and not ACH-001543
#for some reason it is duplicated several times over in what should otherwise only have one row per cell line
#"ACH-002260" has been discontinued 

CCL_Meta <- CCL_Meta %>% 
  filter(!DepMap_ID == "ACH-002260") %>% 
  distinct()

#now ask if there are any duplicates 
CCL_Meta %>% 
  filter(duplicated(RRID)) %>% 
  drop_na(RRID) %$%
  nrow(.) == 0

CCL_Meta %>% 
  filter(duplicated(COSMIC_ID)) %>% 
  drop_na(COSMIC_ID)%$%
  nrow(.) == 0

CCL_Meta %>% 
  filter(duplicated(Sanger_Model_ID)) %>% 
  drop_na(Sanger_Model_ID) %$%
  nrow(.) == 0

# Much better

#now try making a map again

GDSC1 <- GDSC1_fitted_dose_response_25Feb20 %>%
  select(GDSC_Name = CELL_LINE_NAME, COSMIC_ID, Sanger_Model_ID = SANGER_MODEL_ID, DRUG_NAME, DRUG_ID,
         LN_IC50_GDSC1_Published = LN_IC50, AUC_GDSC1_Published = AUC) %>%
  mutate(IC50_GDSC1_Published = exp(LN_IC50_GDSC1_Published)) %>%
  mutate(DRUG_ID = paste(DRUG_NAME, DRUG_ID, sep = "_"))

GDSC_name_map <- CCL_Meta %>% 
  select(DepMap_ID, GDSC_Name) %>%
  drop_na(GDSC_Name)

GDSC1_Screen <- left_join(x = GDSC1, GDSC_name_map, by = c("GDSC_Name"))

table(is.na(GDSC1_Screen$DepMap_ID))

#FINALLY

GDSC1_Screen <- GDSC1_Screen %>% 
  select(DepMap_ID, Drug_Name = DRUG_NAME, Drug_ID = DRUG_ID, IC50_GDSC1_Published, AUC_GDSC1_Published)

##### GDSC2_Screen ############### 

GDSC2 <- GDSC2_fitted_dose_response_25Feb20 %>%
  select(GDSC_Name = CELL_LINE_NAME, COSMIC_ID, Sanger_Model_ID = SANGER_MODEL_ID, DRUG_NAME, DRUG_ID,
         LN_IC50_GDSC2_Published = LN_IC50, AUC_GDSC2_Published = AUC) %>%
  mutate(IC50_GDSC2_Published = exp(LN_IC50_GDSC2_Published)) %>%
  mutate(DRUG_ID = paste(DRUG_NAME, DRUG_ID, sep = "_"))

GDSC_name_map <- CCL_Meta %>% 
  select(DepMap_ID, GDSC_Name) %>%
  drop_na(GDSC_Name)

GDSC2_Screen <- left_join(x = GDSC2, GDSC_name_map, by = c("GDSC_Name"))

table(is.na(GDSC2_Screen$DepMap_ID))

GDSC2_Screen <- GDSC2_Screen %>% 
  select(DepMap_ID, Drug_Name = DRUG_NAME, Drug_ID = DRUG_ID, IC50_GDSC2_Published, AUC_GDSC2_Published)

temp <- GDSC2_Screen %>% 
  select(Drug_Name, Drug_ID) %>% 
  distinct() %>% 
  filter(Drug_Name %in% .$Drug_Name[duplicated(Drug_Name)])

dir.create("./Processed_Data")
save(CCL_Meta, GDSC1_Screen, GDSC2_Screen, file = "./Processed_Data/CCL_Meta_And_GDSCscreens.Rdata")
saveRDS(CCL_Meta, file = "./Processed_Data/CCL_Meta.rds")


#### CTRP Original ####################



#### CTRP DepMap ######################




