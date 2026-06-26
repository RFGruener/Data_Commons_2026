#GDSC and CTRP data prep.
#This script prepares the GDSC and CTRP expression and response matrices.

#GDSC
#____________________________________________________________________________________________________
#First, read in GDSC data.
expression<-as.matrix(read.table('GDSC_2016expression_clean.txt', header=TRUE, sep='\t', row.names=1))
dim(expression) #17419 968

#Read in GDSC's Cell_Lines_Details.xlsx from their webpage and store it in the variable 'annotations'.
#Column 1 contains cell lines and column 2 contains cosmic ids.
#This will allow you to convert cell lines in GDSC_2016_Expression_Data to cosmic ids.
annotations<-as.data.frame(read_excel(path = "Cell_Lines_Details.xlsx"))

#Store the cosmid ids that correspond to the cell lines in GDSC_2016_Expression_Data into 'cosmic_ids'
#Then, replace cell lines with their cosmic ids.
indices<-match(colnames(expression),annotations[,1])
cosmic_ids<-annotations[,2][indices]
colnames(expression)<-cosmic_ids #Replaces the colnames with their COSMIC ID characters, better to match by COSMIC ID than actual names because of formatting issues

#Read in and prepare drug data. Prepare for drug predictions.
library(readxl)
drugData2020 <- read_excel(path = "GDSC_IC50_Feb2020.xlsx") #From Download....Rmd
drugData2020$Drug.Name_ID<-paste(drugData2020$DRUG_NAME, drugData2020$DRUG_ID, sep = "_") #create this because it is unique and uses both
drugData2020$COSMIC_ID<-as.character(drugData2020$COSMIC_ID) #Do this because otherwise bad things happen
possibleDrugs<-unique(drugData2020$Drug.Name_ID)
#______________________________________________________________________________________________________
#Second, prepare GDSC expression matrix.

#Hm some columns are NA so they weren't able to be mapped to cosmic ids. Remove them.
#If we don't remove them, what purpose do they serve if they can't be mapped to response data?
dim(expression) #17419 968 
NonNAindex<-!is.na(colnames(expression))
expression<-expression[,NonNAindex]
dim(expression) #17419 257 

rownames(expression) #genes
colnames(expression) #cell line cosmic ids. 
View(expression)
#Genes vs. cell lines/cosmic ids
write.table(expression, file='C:/Users/danie/OneDrive/Desktop/train data/GDSC_Expression_Matrix.txt')
#____________________________________________________________________________________________________
#Lastly, prepare GDSC response matrix.

matrix<-matrix('NA', nrow=ncol(expression), ncol=length(possibleDrugs))
dim(matrix) #257 198
rownames(matrix)<-colnames(expression)
colnames(matrix)<-possibleDrugs

for (i in 1:length(possibleDrugs)){ #For each drug...each column of the matrix...
  drug<-possibleDrugs[i]
  ic50s<-drugData2020$LN_IC50[drugData2020$Drug.Name_ID == drug] #Get all the ic50's for that drug...The response to the drug from each cell line.
  cosmic_ids<-drugData2020$COSMIC_ID[drugData2020$Drug.Name_ID == drug] #Get all the cell lines/cosmic ids that were screened for that drug (that have a response for that drug).
  intersected_cellLines<-intersect(colnames(expression), cosmic_ids) #Obtain cell lines in which you have both expression and ic50 data for.
  indices<-match(intersected_cellLines, cosmic_ids) #Obtain indices in which the intersected cell line (the cell line that has both expression and response data) shows up in the cosmic id list.
  #intersected_cellLines == cosmic_ids[indices]
  ic50s<-ic50s[indices] #Obtain the ic50s of those cell lines that intersect.
  matrix[intersected_cellLines,i]<-ic50s
}

View(matrix)
write.table(matrix, file='C:/Users/danie/OneDrive/Desktop/train data/GDSC_Response_Matrix.txt')







#CTRP
#____________________________________________________________________________________________________
#First, Prepare CTRPv2 expression matrix.

ExprData <- as.matrix(read.delim("CTRPv2_RNAseq_RPKM_clean.txt",row.names=1))
dim(ExprData) #54356 1076
colnames(ExprData) #Cell lines
rownames(ExprData) #Genes
write.table(ExprData, file='C:/Users/danie/OneDrive/Desktop/train data/CTRP_Expression_Matrix.txt')
#____________________________________________________________________________________________________
#Prepare CTRPv2 AUC data:

#This data contains a bunch of different things (the last column is 'Avg AUC')
CTRPv2_AUC <- read.delim("CTRPv2_AUC_clean.txt", sep = "\t")

#Alter cell line names in the AUC data that start with a number to start with an X to match the expression data.
start.with.number <- grep("^[[:digit:]]", CTRPv2_AUC$CCL_Name) #These are the indices of cell lines that start with a number.
CTRPv2_AUC$CCL_Name[start.with.number] <- paste("X", CTRPv2_AUC$CCL_Name[start.with.number], sep = "")

possibleDrugs<-unique(CTRPv2_AUC$cpd_name)

matrix<-matrix('NA', nrow=ncol(ExprData), ncol=length(possibleDrugs))
dim(matrix) #1076 545
rownames(matrix)<-colnames(ExprData)
colnames(matrix)<-possibleDrugs

for (i in 1:length(possibleDrugs)){ #For each drug...each column of the matrix...
  drug<-possibleDrugs[i]
  aucs<-CTRPv2_AUC$Avg_AUC[CTRPv2_AUC$cpd_name == drug] #Get all the ic50's for that drug...The response to the drug from each cell line.
  cell_lines<-CTRPv2_AUC$CCL_Name[CTRPv2_AUC$cpd_name == drug] #Get all the cell lines/cosmic ids that were screened for that drug (that have a response for that drug).

  intersected_cellLines<-intersect(colnames(ExprData), cell_lines) #Obtain cell lines in which you have both expression and ic50 data for.
  indices<-match(intersected_cellLines, cell_lines) #Obtain indices in which the intersected cell line (the cell line that has both expression and response data) shows up in the cosmic id list.
  aucs<-aucs[indices] #Obtain the aucs of those cell lines that intersect.
  matrix[intersected_cellLines,i]<-aucs
}
View(matrix)
write.table(matrix, file='C:/Users/danie/OneDrive/Desktop/train data/CTRP_Response_Matrix.txt')
