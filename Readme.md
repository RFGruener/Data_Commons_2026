---
title: Downloading, preparing, and documenting data for Huang Lab
author: Robert F. Gruener
editor_options: 
  markdown: 
    wrap: 72
---

# Begin

This document goes over where to get the Cellosaurus, DepMap (CTRP,
CCLE), Sanger (GDSC, Cell Model Passport), and Simplicity Data .

[**Please Read:**]{.underline}

- [**The goal of this is to better document where files come from and
  how they were processed for the Huang Lab. So the files are taken from
  the Source, Prepped (minimal formatting and identifier harmonization),
  and then when warranted Filtered (additional inclusion/exclusion
  criteria, removal of outliers, user-specific modeling preferences,
  etc).**]{.underline}

- **Files in the source folder should just be named with the name that
  came from the database.**

  - This is to aid in being able to determine where it came from

  - Note: *Most files were downloaded manually instead of
    programmatically.* There were issues otherwise.

- Files in the prepped data will be named as such:
  type-of-data_original-source_release-date_prepped-or-filtered_user.ext

  - Type of data: should be informative for what the dataset contains

  - Original source: describes where it was downloaded from originally

  - Release Date: when data was released (if known) or simply when the
    data was obtained

  - Prepped-or-filtered: either "prepped" or "filtered"

    - Prepped indicates the data was minimally altered for reuse

    - Filtered indicates the data was filtered based on additional
      inclusion/exclusion criteria

  - User: The user who did the formatting or filtering

    - For example: CTRP-AUC-Matrix_DepMap_24Q4_prepped_RFG.Rdata
    - Or GDSC-AUC_from-Simplicity_24Q4_original.csv

- The goal of Data Prep is to format data appropriately, with metadata
  formatted in a Tidy Format and perturbation or omics data formatted as
  a matrix.

- Note CCL_ID is always the name from Cellosaurus with no punctuation +
  cellosaurus ID (MDAMB231_CVCL

# Source Data

Source data are raw/source files as downloaded from external resources.
Usually, the source data just has the name that would be obtained if the
file was downloaded directly from the online source. There is already
one exception for DepMap expression where I needed to append the release
for clarity.

## Depmap

DepMap uses FigShare and the DepMap Portal. I **would NOT** recommend
trying to programmatically download the data from there. First, you have
to try it from FigShare, and then even if you do you have to work around
certain restrictions and time-out things. They have some forum posts
about it and apparently you can use a shell script and `wget` but I
didn't think it was worth it. It doesn't work with the DepMap links and
not all the files have obvious figshare links. There are not necessarily
stable links to the most up-to-date data anyway, so you would have to
find the links already, and by then you might as well just download it
yourself.

Below are links to both the file source on DepMap and the figshare, when
available.

[Available_Files.csv](https://depmap.org/portal/api/download/files)

- Use this link to get stable links to all the available files in
  DepMap. This could be useful for downloading more programatically, but
  the change in file names in releases makes that too difficult

[Model.csv](https://depmap.org/portal/data_page/?tab=allData&releasename=DepMap%20Public%2024Q4&filename=Model.csv)

- Dataset. <https://doi.org/10.25452/figshare.plus.27993248.v1>

- File name is directly from DepMap - Contains the metadata for only the
  Depmap/CCLE cell lines. - Important information includes DepMap IDs
  (ACH-XXXXX), Cellosaurus IDs (), Cancer Type, etc.

#### Omics

[OmicsSomaticMutationsMatrixDamaging.csv](https://depmap.org/portal/data_page/?tab=allData&releasename=DepMap%20Public%2024Q4&filename=OmicsSomaticMutationsMatrixDamaging.csv)

- Dataset: <https://doi.org/10.25452/figshare.plus.27993248.v1>

[OmicsExpressionProteinCodingGenesTPMLogp1Stranded.csv](https://depmap.org/portal/data_page/?tab=allData&releasename=DepMap%20Public%2025Q2&filename=OmicsExpressionProteinCodingGenesTPMLogp1Stranded.csv)

Model level TPMs derived from Salmon in a strand-aware manner where
applicable Rows are model IDs Columns are gene names

[OmicsExpressionGenesExpectedCountProfile_24Q4.csv](https://depmap.org/portal/data_page/?tab=allData&releasename=DepMap%20Public%2024Q4&filename=OmicsExpressionGenesExpectedCountProfile.csv)

- Dataset. <https://doi.org/10.25452/figshare.plus.27993248.v1>

- Contains expected counts from RSEM. Note, this is before the
  expression data was subset into the "stranded" and "unstranded" - They
  mention there being batches between the two methods and it looks like
  they want to avoid this. Which I appreciate, but they also made it
  more confusing in the 2025 update, so it might be good to use the 24Q4
  data if you want completeness.

[OmicsExpressionExpectedCountHumanAllGenes_25Q2.csv](https://depmap.org/portal/data_page/?tab=allData&releasename=DepMap%20Public%2025Q2&filename=OmicsExpressionExpectedCountHumanAllGenes.csv)

- Contains the Expected Counts information from when DepMap splite the
  reads from "unstranded" and "stranded" - still don't know which one is
  better to use, but just looking at the names, I assume this one is
  more the default.

[OmicsExpressionGeneSetEnrichmentProfile.csv](https://depmap.org/portal/data_page/?tab=allData&releasename=DepMap%20Public%2024Q4&filename=OmicsExpressionGeneSetEnrichmentProfile.csv)

- Dataset. <https://doi.org/10.25452/figshare.plus.27993248.v1>

- ssGSEA was performed on the expression data by DepMap, this quantifies
  pathway activity for each .

- Can be impossible to find in the actual file list, instead download it
  from the "Custom Downloads" Page

#### Perturbation

Are available from DepMap's website. Usually it is best to download them
from the "Custom" portal, but you can also find similar files if you go
to "All Files" and in the drop down menu that defaults to "DepMap
Public" (it is right under the search box and the text saying "Select a
file set to view"

RNAi\_(Achilles+DRIVE+Marcotte,\_DEMETER2)\_subsetted.csv

- Contains the DEMETER2 results from the RNAi screen. This is from the
  "custom" download page. It was preferable to the one below because the
  one below doesn't use DepMap IDs. However, it is not identical to the
  one below either. The one below actually contains a bit more
  information for reasons that are beyond me.

[D2_combined_gene_dep_scores.csv](https://depmap.org/portal/data_page/?tab=allData&releasename=DEMETER2%20Data%20v6&filename=D2_combined_gene_dep_scores.csv)

- Also contains the

[sanger_dose_response.csv](https://depmap.org/portal/data_page/?tab=allData&releasename=Sanger%20GDSC1%20and%20GDSC2&filename=sanger-dose-response.csv)

- Contains IC50 and AUC values as published by GDSC and the sanger
  institute as well as recalculated values down by the broad Institute

For the following files, it was easier to download them from the "Custom
Downloads" tab because they are in a better format there than from the
actual

[Drug_sensitivity_AUC\_(CTD\^2)\_subsetted.csv](%22./Source%20Data/DepMapDrug_sensitivity_AUC_(CTD%5E2).csv%22)

- From: <https://depmap.org/portal/download/custom/> and checking the
  box for "Drug sensitivity AUC (CTD\^2)" -Contains the AUC values for
  all CTRPv2 cells.

Drug_sensitivity_AUC\_(PRISM_Repurposing_Secondary_Screen)\_subsetted.csv

- From: <https://depmap.org/portal/download/custom/> and checking the
  box for "Drug sensitivity AUC (PRISM Repurposing Secondary Screen)"
  -Contains the AUC values for all CTRPv2 cells.

[CTRPv2.0_2025_ctd2_ExpandedDataset.zip](https://depmap.org/portal/data_page/?tab=allData&releasename=CTRP%20CTD%5E2&filename=CTRPv2.0_2015_ctd2_ExpandedDataset.zip)

- Contains the raw CTRP data that would be needed if we run the
  Simplicity dose response curve stuff again

## Sanger

### GDSC

[GDSC1_fitted_dose_response_27Oct23.xlsx](https://www.cancerrxgene.org/downloads/bulk_download)

[GDSC2_fitted_dose_response_27Oct23.xlsx](https://www.cancerrxgene.org/downloads/bulk_download)

GDSC is a bit messed up. If you want the latest release, you actually
can't get it from the FTP. As of writing, they are on 8.5 Release (the
links above). It's weird, but the FTP link only has release-8.4. So use
the links above.

For reference, here are the FTP instructions if you want them though: If
you want to get the GDSC data directly from Sanger you now need an FTP
client (download FileZilla for instance). Then you can go to the
following link:
<ftp://ftp.sanger.ac.uk/pub/project/cancerrxgene/releases/current_release/>

Note: The navigation can be tricky since sometimes it will take you to a
folder that is just <ftp://ftp.sanger.ac.uk/> and you need to continue
through the folders in the FTP client to go \> pub \> project \>
cancerrxgene \> releases \> current_release and then find the data in
there.

### Cell Model Passports

Cell model passports has gene expression data as well as other omics,
such as gene expression and mutation information. However, for some
reason, for some of the cell lines they also rely on DepMap. Meaning it
isn't necessarily a completely independent source. They only have gene
expression for 462 cell lines

- [For all their data, this is the downloads
  page](https://cellmodelpassports.sanger.ac.uk/downloads)

  - rnaseq_fpkm_20191101.csv and rnaseq_read_count_20191101.csv

    - For just the 462 cell lines, you can use the "all versions" and
      download the data from 2019

  - mutations_all_20250318.csv

    - *A list of all mutations present in all sequenced models.*

  - mutations_summary_20250318.csv

    - *A list of cancer driver mutations present in all sequenced
      models.*

- [They also have a nice documentation
  page](https://depmap.sanger.ac.uk/documentation/datasets/)

## Simplicity

This data was obtained from our website for
[Simplicity](%22https://oncotherapyinformatics.org/simplicity/%22)
Follow the link, click on the far right tab for "Bulk Downloads" and
then download both files under "Harmonized_Tables"

- Harmonized_CCL_Data_v1.0.xlsx
- Harmonized_Compound_Data_v1.0.xlsx

This is just used as a supplemental data to DepMap's own "Sample_info"
file for CCLs but is useful for compounds metadata

The Reprocessed Perturbation Data is from the Dataset Summary Results

- CTRPv2_Results_v1.0.tsv

- GDSC1_Results_v1.0.tsv

- GDSC2_Results_v1.0.tsv

- PRISM_Repurposing_Results_v1.0.tsv

## Cellosaurus

The data from Cellosaurus was taken obtained from their website:
<https://web.expasy.org/cellosaurus/>

They offer an FTP client to allow the download their entire database.
Using FileZilla (or another FTP client), you can download the most
up-to-date version of Cellosaurus database in xml format using this FTP:
<ftp://ftp.expasy.org/databases/cellosaurus>

Really need **the xml format**, the text format isn't in a table format
and would be annoying to work with otherwise.

## HGNC

### hgnc_complete_set.txt

- Local path: `Source_Data/HGNC/hgnc_complete_set.txt`
- Source: HUGO Gene Nomenclature Committee (HGNC)
- Download page: <https://hgnc.genenames.org/download/>
- Direct TSV pattern:
  <https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt>

The HGNC complete set is the canonical source for approved human gene
symbols, HGNC IDs, gene names, locus type/group, chromosomal location,
alias symbols, previous symbols, Entrez IDs, Ensembl gene IDs, RefSeq
accessions, UniProt IDs, and other cross-references. This file is used
for gene-symbol and identifier harmonization in the gene metadata
workflow. HGNC updates the file regularly, so analyses should record the
download date.

## Human Protein Atlas

### proteinatlas.tsv

- Local path: `Source_Data/Human_Protein_Atlas/proteinatlas.tsv`
- Source: Human Protein Atlas downloadable data
- Download page: <https://www.proteinatlas.org/about/download>

This file likely came from the `proteinatlas.tsv.zip` file listed near
the bottom of the Human Protein Atlas downloads page. It is a broad
gene-level HPA table with gene identifiers, protein class annotations,
biological process, molecular function, disease involvement,
RNA/protein tissue specificity summaries, cell type specificity
summaries, subcellular localization, antibody information, cancer
prognostic annotations, and tissue marker features.

For this project, the `Protein class` column can be used to derive HPA
gene-level annotations including `Cancer-related genes`, `FDA approved
drug targets`, and `Potential drug targets`. The tissue and cell-type
specificity columns can also support tissue marker or cell-composition
annotations, but these should be treated as annotations or sensitivity
analysis candidates unless a downstream filtering rule is explicitly
defined.

## OncoKB

### cancerGeneList.tsv

- Local path: `Source_Data/OncoKB/cancerGeneList.tsv`
- Source: OncoKB Cancer Gene List
- Web page: <https://www.oncokb.org/cancer-genes>
- API/documentation: <https://www.oncokb.org/swagger-ui/index.html>

The OncoKB cancer gene list contains Hugo symbols, Entrez IDs,
genome-build-specific isoform/RefSeq fields, oncogene/tumor suppressor
classifications, OncoKB annotation status, inclusion in clinical
sequencing panels/resources, COSMIC Cancer Gene Census membership,
Vogelstein membership, occurrence counts across sources, and gene
aliases. This file supports cancer-related gene annotation and protected
gene lists. Check OncoKB terms of use and record the listed update
date/version when downloading.

## UniProt

These files were downloaded from the UniProt website by searching
UniProtKB keyword annotations for cancer-related keywords. Relevant
keywords can be found through the UniProt keyword search page:
<https://www.uniprot.org/keywords?query=*>

The files can be regenerated by entering keyword queries in the UniProt
search bar, for example `(keyword:KW-0656)`, and exporting the search
results as TSV. UniProt programmatic access is documented here:
<https://www.uniprot.org/help/api_queries>

### uniprotkb_keyword_KW_0043_AND_model_org_2025_03_17.tsv

- Local path:
  `Source_Data/Uniprot/uniprotkb_keyword_KW_0043_AND_model_org_2025_03_17.tsv`
- Keyword: `KW-0043` (`Tumor suppressor`)
- Keyword page: <https://www.uniprot.org/keywords/KW-0043>

This file is a UniProtKB TSV export of human protein entries annotated
with the `Tumor suppressor` keyword. Local columns include UniProt
accession, reviewed status, entry name, protein names, gene names,
organism, and protein length. It supports tumor-suppressor and
cancer-related gene annotation.

### uniprotkb_keyword_KW_0656_OR_keyword_KW_2025_03_17.tsv

- Local path:
  `Source_Data/Uniprot/uniprotkb_keyword_KW_0656_OR_keyword_KW_2025_03_17.tsv`
- Keywords: `KW-0656` (`Proto-oncogene`) and `KW-0553` (`Oncogene`)

This file is a UniProtKB TSV export of human protein entries annotated
with cancer-related oncogene/proto-oncogene keywords. Local columns
include UniProt accession, reviewed status, entry name, protein names,
gene names, organism, and protein length. It supports oncogene and
cancer-related gene annotation. The exact search query should be
recorded when regenerating this file.

## CellMarker 2.0

### Cell_marker_Human.xlsx

- Local path: `Source_Data/Other/Cell_marker_Human.xlsx`
- Source: CellMarker 2.0
- Website: <http://bio-bigdata.hrbmu.edu.cn/CellMarker/>
- Alternative site reported by publication:
  <http://117.50.127.228/CellMarker/>
- Citation: Hu et al., Nucleic Acids Research, 2023, CellMarker 2.0

CellMarker 2.0 provides manually curated human cell-marker records from
literature and single-cell studies. The local workbook contains a
`human` sheet with tissue class/type, UBERON ontology ID, cancer type,
cell type/name, Cell Ontology ID, marker name, gene symbol, GeneID,
gene type/name, UniProt ID, sequencing technology/source, PubMed ID,
publication title, journal, and year.

For this project, only records labeled `Normal` in `cancer_type` and
`Normal cell` in `cell_type` are candidates for composition or lineage
annotation. Cancer-context records and ambiguous marker or cell labels
require additional review before gene-level flags are created.

## DepMap Mutation-Derived Matrices

### CCLDamagingMutations.csv

- Local path: `Source_Data/DepMap/Omics/Mutation/CCLDamagingMutations.csv`
- Source: likely derived from DepMap/CCLE mutation annotations, but the
  exact source needs confirmation
- Possible source page: <https://depmap.org/portal/data_page/>

This is a wide cell-line-by-feature matrix of damaging mutation calls.
The local columns are cell-line identifiers with lineage suffixes, which
suggests this file may already be a processed matrix rather than a raw
DepMap download. It should be treated as source-like only if the exact
upstream download and transformation steps are documented. Confirm
whether it was downloaded directly, generated from
`OmicsSomaticMutationsMatrixDamaging.csv`, or exported from another
analysis.

## CTRPv2 Raw Archive

### CTRPv2.0_2015_ctd2_ExpandedDataset/

- Local path:
  `Source_Data/DepMap/Perturbations/CTRPv2.0_2015_ctd2_ExpandedDataset/`
- Source: CTRPv2 / CTD2 expanded dataset, accessed through the DepMap
  Portal
- DepMap data page: <https://depmap.org/portal/data_page/>

This directory contains the extracted CTRPv2 archive, including raw and
post-QC compound response tables, per-compound summaries, per-well data,
and accompanying metadata files for compounds, cell lines, assay plates,
experiments, and media composition. The extracted files do not need to
be documented individually if this directory is treated as the extracted
contents of the CTRPv2 source archive.

# Prepped Data

Prepped data are minimally altered versions of source data that have
been formatted for reuse. Typical changes include identifier
harmonization, row/column orientation, conversion to matrix or tidy
format, and preservation of relevant metadata.

Filtered data are derived from prepped data after additional
inclusion/exclusion criteria are applied. These filters may reflect user
preferences, modeling goals, missingness thresholds, variance
thresholds, signal-to-noise criteria, or dataset-overlap requirements.

Because filtered datasets can depend on user-specific analysis choices,
filtered data files and their corresponding filtering scripts should
include the user initials. Currently, RFG is the only user-specific
suffix in this project. In general, 04-level scripts are filtering
scripts and should include the user initials.

## Meta Data

### CCL

### Omics

### Perturbations

## Omics

## Perturbations

# Code

01/02 scripts = metadata setup

03 scripts = prep source data into matrix/tidy format

04 scripts = filter prepped data using user-specific criteria; filenames
should include user initials, currently RFG

Archive = reference only, not part of current workflow

# Misc. Notes

Issues:

- Issue 1: Name changes. They do change the name of files, usually this
  is done when it makes sense, but also, sometimes it is just seeming to
  make me annoyed/to prevent one from being able to easily
  programmatically download the files

- Issue 2: There are time-out issues when downloading
