#libraries
require(XML)
require(progress)
require(tidyverse)
require(here)



cellosaurus <- xmlParse("./Source_Data/Cellosaurus/cellosaurus.xml") #load in data
xmltop <- xmlRoot(cellosaurus) #parse data

xmlName(xmltop) #name of dataset
xmlSize(xmltop) #number of nodes
names.XMLNode(xmltop) #name of nodes

xmlName(xmltop[[2]]) #want the 2nd node, "cell-line-list"
xmltop[[2]][[2]] #example of what the data looks like, choose the tags that are most important
xmltop[[2]][[504]] #through trial and error I found an entry that is a little more informative (i.e. has a DepMap ID)

size <- xmlSize(xmltop[[2]])  #get the number of cell lines or how long the dataframe needs to be
data <- as.data.frame(matrix(NA, nrow = size, ncol = 6)) #make an empty dataframe
xref_tibble_list <- list() #getting a list to store the xref_list ATTRIBUTES


colnames(data) <- c("Accession", "Species", "Sex", "Category", "Diseases", "Names")


#NB: progress_bar (pb) broke on me after 136200 or so entries so I had to run the for loop in two segments
# You may want to remove it from here and the for loop or change it so that you don't get this error: 
#Error in pb_tick(self, private, len, tokens) : !self$finished is not TRUE

###pb <- progress_bar$new(format = "[:bar] Cell Lines Assessed: :current of :total", total = size)


#On my computer, this took about 5 hours to run, again progress_bar broke close to the end
for(i in 1:size){
  
  try(data$Accession[i] <- paste(xmlSApply(xmltop[['cell-line-list']][[i]][['accession-list']][['accession']], xmlValue), collapse = ":|:")) 
    #get the unique accension number, the paste is entirely unnecessary
  
  try(data$Names[i] <- paste(xmlSApply(xmltop[['cell-line-list']][[i]][['name-list']], xmlValue), collapse = ":|:"))
    #get the names, the paste will paste all the names together in the dataset
  
  try(data$Species[i] <- paste(xmlSApply(xmltop[['cell-line-list']][[i]][['species-list']], xmlValue), collapse = ":|:"))
    #get the species, again the paste is entirely unnecessary
  
  try(data$Sex[i] <- xmlAttrs(xmltop[['cell-line-list']][[i]])[['sex']], silent = T)
    #get the cell line's sex
  
  try(data$Category[i] <- xmlAttrs(xmltop[['cell-line-list']][[i]])[['category']], silent = T)
    #get the cell line category: example "cancer cell line" or hybridoma, etc.  
  
  try(data$Diseases[i] <- paste(xmlSApply(xmltop[['cell-line-list']][[i]][['disease-list']], xmlValue), collapse = ":|:"), silent = T)
    #get the disease if applicable, again the paste is likely unnecessary
  
  try(xref_tibble_list[[i]] <- XML:::xmlAttrsToDataFrame(xmltop[['cell-line-list']][[i]][['xref-list']]), silent = T)
    #this hidden function gets the XML attributes and puts it into a dataframe, which is perfect for what I want
    #this will take the external databases and their accession numbers and put them into one place, it's beautiful 
    #thank you stack overflow: https://stackoverflow.com/questions/57612515/retrieve-value-of-xml-tag-in-r (second answer)
  
  #pb$tick()
}

#check to make sure all the entries have an accession: 

table(is.na(data$Accession))




# okay make a nested tibble 

parsed_cellosaurus <- as_tibble(data) %>% 
  mutate(xref_list = xref_tibble_list) %>% 
  unnest(xref_list)

#there are 96 different external reference databases, so that's probably too many to include in the CCL_meta sheet

#here is a look at the databases by their category
look <- parsed_cellosaurus %>% 
  select(database, category) %>% 
  distinct() %>% filter(category == "Cell line collections") %>% 
  group_by(category) %>% 
  summarize(databases = paste(unique(database), collapse = ", "))

look
   
#lets save the full parsed dataset for future use

write_rds(x = parsed_cellosaurus, file = here("./Prepped_Data/Meta/CCL_meta/Extra/full_parsed_cellosuarus_2025_original-formatted.rds"))
save(parsed_cellosaurus, xmltop, file = here("./Prepped_Data/Meta/CCL_meta/Extra/full_parsed_cellosuarus_2025_original-formatted.Rdata"))

#now lets filter for the databases of interest only

datasets <- c("GDSC","PharmacoDB", "DepMap", "Cell_Model_Passport", "Cosmic-CLP", "LINCS_HMS", "LINCS_LDP") # could include? "Wikidata"


#ugh, errors come in a bit for some of the databases have IDs
#sometimes there are old ones listed which are now deprecated, but sometimes they actually literally have two values 
#here is one entry data[117716, ] (CVCL_0041) if you want to look into an example more


#I can probably work around this using URLS

problem_children <- parsed_cellosaurus %>% 
  filter(database %in% datasets) %>% 
  select(-category) %>% 
  dplyr::group_by(Accession, database) %>%
  dplyr::summarise(n = dplyr::n(), .groups = "drop") %>%
  dplyr::filter(n > 1L) 

RRID_problems <- problem_children$Accession

urls_solve_problems <- character()
for(i in 1:length(RRID_problems)){

urls_solve_problems[i] <- xpathSApply(xmltop, 
            path = paste0('//cell-line-list/cell-line[accession-list/accession="', RRID_problems[i], '"]/xref-list'), 
            xmlValue)
}

good_children <- tibble(RRID_problems, urls_solve_problems)

#https://depmap.org/portal/cell_line/ACH-000833
#it turns out, some datasets still have two functioning URLs for the same cell line. i.e. the old one is not yet deprecated 
#I can at least fix the DepMap issues

#NOTE: there is one cell line (CVCL_2574) that has a discontinued DepMap ID (ACH-001546), but never got a new one
### this could mean others that mapped with only 1 DepMap ID, but the DepMap ID listed is deprecated

#gsub(pattern = "(.*)(ACH-[[:digit:]]*)(http.*)", replacement = "\\2" , x = urls_solve_problems[1])

good_children <- good_children %>% 
  mutate(DepMap_ID = gsub(pattern = "(.*)(ACH-[[:digit:]]*)(http.*)", replacement = "\\2" , x = .$urls_solve_problems)) %>% 
  select(-urls_solve_problems)  %>% 
  mutate(DepMap_ID = replace(x = DepMap_ID, list = grep(pattern = "https", x = DepMap_ID), values = NA))



fix_pivot_problem_children <- parsed_cellosaurus %>% 
  filter(database %in% datasets) %>% 
  filter(Accession %in% RRID_problems) %>% 
  select(-category) %>% 
  pivot_wider(names_from = database, values_from = accession, names_glue = "{database}_ID", 
              values_fn = ~paste(., collapse = ";")) %>% 
  select(-DepMap_ID) %>% 
  left_join(., good_children, by = c("Accession" = "RRID_problems"))


pivot_cellosaurus <- parsed_cellosaurus %>% 
  filter(database %in% datasets) %>% 
  filter(!Accession %in% RRID_problems) %>% 
  select(-category) %>% 
  pivot_wider(names_from = database, values_from = accession, names_glue = "{database}_ID", 
              values_fn = ~paste(., collapse = ";"))

cellosaurus_metadata <- bind_rows(pivot_cellosaurus, fix_pivot_problem_children) %>% 
  distinct() #I'm not sure why, but there are a few rows that are completely identical (MDAMB157) for example

#check if duplicated acceessions?
table(duplicated(cellosaurus_metadata$Accession))

cellosaurus_metadata <- cellosaurus_metadata %>% 
  rename(RRID = Accession, Cosmic_ID = `Cosmic-CLP_ID`)

####### Manual Curation ########## 
table(duplicated(cellosaurus_metadata %>% drop_na(DepMap_ID) %>% pull(DepMap_ID)))
#lol, looks like cellosaurus is not quite infallible 
# CVCL_VU86 and CVCL_B4KU do not have depmap IDs nor are then really in any other dataset, remove!
cellosaurus_metadata <- cellosaurus_metadata %>% 
  filter(!RRID %in% c("CVCL_VU86", "CVCL_B4KU"))


# could look for duplicates, but if there were any they should have been pasted together? 

#final edits to get a primary name and to remove the html junk

sum(grepl(pattern = ":\\|:", cellosaurus_metadata$Diseases)) #there are a lot with more than one, I'm just going to pick the fist one

cellosaurus_metadata$Primary_Disease <- gsub(pattern = "http.*", replacement = "", x = cellosaurus_metadata$Diseases)
cellosaurus_metadata$Simple_Name <- gsub(pattern = ":\\|:.*", replacement = "", x = cellosaurus_metadata$Names)
cellosaurus_metadata$Simple_Name <- gsub(pattern = "[[:punct:]]| ", replacement = "", x = cellosaurus_metadata$Simple_Name)


cellosaurus_metadata$CCL_ID <- paste(cellosaurus_metadata$Simple_Name, gsub("_", "", cellosaurus_metadata$RRID), sep = "_")


final_cellosaurus_metadata <- cellosaurus_metadata %>% select(CCL_ID, Simple_Name, RRID, DepMap_ID, Cell_Model_Passport_ID, Cosmic_ID, contains("_ID"), Names, Primary_Disease, Diseases, everything())
final_cellosaurus_metadata$Species <- NULL #don't need Species since it is always human

#lets add the DepMap meta data since there are some non-overlapping 
depmap_CCL_meta <- read_csv(file = here("Source_Data/DepMap/CCL_MetaData/Model.csv"))

IDs_depmap_check <- sort(paste(depmap_CCL_meta$ModelID, depmap_CCL_meta$RRID, sep = "_"))
IDs_cellosaurus_check <- sort(paste(final_cellosaurus_metadata$DepMap_ID, final_cellosaurus_metadata$RRID, sep = "_"))

table(IDs_depmap_check %in% IDs_cellosaurus_check)
table(IDs_cellosaurus_check %in% IDs_depmap_check)
#1842 overlap, though some are in DepMap but not in cellosuarus and vice-versa 

#taking some DepMap data and appending "DepMap" at the end
useful_depmap_meta <- depmap_CCL_meta %>% select(ModelID, CellLineName, DepmapModelType, OncotreePrimaryDisease, OncotreeSubtype, OncotreeCode, 
                                                 Age, Sex, PatientRace, PrimaryOrMetastasis, GrowthPattern, 
                                                 CCLEName, WTSIMasterCellID, SangerModelID, COSMICID) %>% 
  rename_with(.fn = ~ paste0(., "_DepMap"))


final_CCL_metadata <- left_join(final_cellosaurus_metadata, useful_depmap_meta, by = c("DepMap_ID" = "ModelID_DepMap"))


write_rds(x = final_CCL_metadata, file = "./Prepped_Data/Meta/CCL_meta/CCLmeta_2025_prepped_RFG.rds")


### Here is some manual curation, which you may want to validate before running

meta_CCL <- read_rds(file = here("./Prepped_Data/Meta/CCL_meta/CCLmeta_2025_prepped_RFG.rds"))


meta_CCL[meta_CCL$CCL_ID == "SR_CVCL_1711", "DepMap_ID"] <- "ACH-000338"
meta_CCL[meta_CCL$CCL_ID == "MDAMB157_CVCL_0618", "DepMap_ID"] <- "ACH-000621"


write_rds(x = meta_CCL, file = "./Prepped_Data/Meta/CCL_meta/CCLmeta_2025_prepped_RFG.rds")
write_csv(x = meta_CCL, file = "./Prepped_Data/Meta/CCL_meta/CCLmeta_2025_prepped_RFG.csv")
