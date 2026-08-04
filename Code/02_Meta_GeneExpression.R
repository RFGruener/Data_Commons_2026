# Gene-level metadata for the DepMap expression modeling pipeline.
#
# This script annotates genes with biologically and technically relevant flags
# that can be used later for filtering, sensitivity analyses, or protected
# keep-lists. It does not modify any expression matrix and does not remove genes.

suppressPackageStartupMessages({
  library(here)
  library(tidyverse)
  library(readxl)
})

# ---- Paths ------------------------------------------------------------------

expression_source_file <- here(
  "Source_Data/DepMap/Omics/Gene-Expression",
  "OmicsExpressionProteinCodingGenesTPMLogp1Stranded.csv"
)

output_dir <- here(
  "Prepped_Data", "Meta", "Gene_meta"
)
gene_metadata_file <- file.path(output_dir, "gene_metadata.csv")
gene_metadata_summary_file <- file.path(output_dir, "gene_metadata_summary.csv")
hgnc_alias_file <- file.path(output_dir, "hgnc_gene_aliases.csv")
drug_target_mapping_file <- file.path(output_dir, "drug_target_hgnc_mapping.csv")

hgnc_annotation_file <- here("Source_Data/HGNC/hgnc_complete_set.txt")

oncokb_gene_file <- here(
  "Source_Data/OncoKB/cancerGeneList.tsv"
)
hpa_proteinatlas_file <- here(
  "Source_Data/Human_Protein_Atlas",
  "proteinatlas.tsv"
)
uniprot_cancer_gene_file <- here(
  "Source_Data/Uniprot",
  "uniprotkb_keyword_KW_0043_AND_model_org_2025_03_17.tsv"
)

drug_target_file <- here(
  "Source_Data/Simplicity/MetaData/Harmonized_Compound_Data_v1.0.xlsx"
)
drug_target_sheet <- "Harmonized_Compound_Data"

# ---- Helper functions -------------------------------------------------------

standardize_gene_symbols <- function(gene_symbols) {
  gene_symbols %>%
    as.character() %>%
    str_trim() %>%
    str_replace("\\s*\\([^\\)]*\\)\\s*$", "") %>%
    str_replace("_HUMAN$", "") %>%
    str_to_upper()
}

read_gene_list_if_exists <- function(file_path, gene_column, read_function) {
  if (is.na(file_path) || !file.exists(file_path)) {
    message("Skipping missing gene-list file: ", file_path)
    return(character())
  }

  gene_table <- read_function(file_path)

  if (!gene_column %in% names(gene_table)) {
    warning(
      "Column `", gene_column, "` was not found in ", file_path,
      ". Available columns: ", paste(names(gene_table), collapse = ", ")
    )
    return(character())
  }

  gene_table %>%
    pull(all_of(gene_column)) %>%
    standardize_gene_symbols() %>%
    discard(~ is.na(.x) || .x == "") %>%
    unique()
}

read_hgnc_annotation <- function(file_path) {
  if (!file.exists(file_path)) {
    stop("Required HGNC annotation file was not found: ", file_path)
  }

  hgnc_table <- read_tsv(
    file_path,
    show_col_types = FALSE,
    col_types = cols(.default = col_character())
  )

  required_columns <- c(
    "hgnc_id", "symbol", "name", "status", "location", "alias_symbol",
    "prev_symbol", "entrez_id"
  )
  missing_columns <- setdiff(required_columns, names(hgnc_table))

  if (length(missing_columns) > 0) {
    stop(
      "HGNC annotation is missing required column(s): ",
      paste(missing_columns, collapse = ", ")
    )
  }

  hgnc_table %>%
    transmute(
      hgnc_id,
      approved_symbol = standardize_gene_symbols(symbol),
      hgnc_gene_name = name,
      hgnc_status = status,
      hgnc_location = location,
      hgnc_alias_symbols = alias_symbol,
      hgnc_previous_symbols = prev_symbol,
      hgnc_entrez_id = entrez_id
    ) %>%
    filter(hgnc_status == "Approved", approved_symbol != "") %>%
    distinct(approved_symbol, .keep_all = TRUE)
}

build_hgnc_alias_table <- function(hgnc_table) {
  approved_symbols <- hgnc_table %>%
    transmute(
      lookup_symbol = approved_symbol,
      approved_symbol,
      hgnc_id,
      mapping_type = "approved_symbol",
      mapping_priority = 1L
    )

  previous_symbols <- hgnc_table %>%
    select(approved_symbol, hgnc_id, hgnc_previous_symbols) %>%
    separate_rows(hgnc_previous_symbols, sep = "\\|") %>%
    transmute(
      lookup_symbol = standardize_gene_symbols(hgnc_previous_symbols),
      approved_symbol,
      hgnc_id,
      mapping_type = "previous_symbol",
      mapping_priority = 2L
    )

  alias_symbols <- hgnc_table %>%
    select(approved_symbol, hgnc_id, hgnc_alias_symbols) %>%
    separate_rows(hgnc_alias_symbols, sep = "\\|") %>%
    transmute(
      lookup_symbol = standardize_gene_symbols(hgnc_alias_symbols),
      approved_symbol,
      hgnc_id,
      mapping_type = "alias_symbol",
      mapping_priority = 3L
    )

  bind_rows(approved_symbols, previous_symbols, alias_symbols) %>%
    filter(!is.na(lookup_symbol), lookup_symbol != "") %>%
    distinct(
      lookup_symbol, approved_symbol, hgnc_id, mapping_type,
      mapping_priority
    ) %>%
    group_by(lookup_symbol) %>%
    mutate(
      n_approved_matches = n_distinct(approved_symbol),
      has_multiple_approved_matches = n_approved_matches > 1,
      preferred_mapping_priority = min(mapping_priority),
      is_preferred_mapping = mapping_priority == preferred_mapping_priority,
      n_preferred_approved_matches = n_distinct(
        approved_symbol[is_preferred_mapping]
      ),
      is_ambiguous_preferred_mapping = n_preferred_approved_matches > 1
    ) %>%
    ungroup() %>%
    arrange(lookup_symbol, mapping_priority, approved_symbol)
}

build_hgnc_resolution <- function(hgnc_alias_table) {
  hgnc_alias_table %>%
    filter(is_preferred_mapping, !is_ambiguous_preferred_mapping) %>%
    distinct(lookup_symbol, approved_symbol, mapping_type)
}

resolve_hgnc_symbols <- function(gene_symbols, hgnc_resolution) {
  standardized_symbols <- standardize_gene_symbols(gene_symbols)
  hgnc_resolution$approved_symbol[
    match(standardized_symbols, hgnc_resolution$lookup_symbol)
  ]
}

canonicalize_gene_symbols <- function(gene_symbols, hgnc_resolution) {
  standardized_symbols <- standardize_gene_symbols(gene_symbols)
  coalesce(
    resolve_hgnc_symbols(standardized_symbols, hgnc_resolution),
    standardized_symbols
  )
}

map_gene_symbols_to_hgnc <- function(gene_symbols, hgnc_resolution) {
  input_symbols <- standardize_gene_symbols(gene_symbols)
  resolution_index <- match(
    input_symbols,
    hgnc_resolution$lookup_symbol
  )

  tibble(
    input_symbol = input_symbols,
    approved_symbol = hgnc_resolution$approved_symbol[resolution_index],
    mapping_type = hgnc_resolution$mapping_type[resolution_index],
    is_hgnc_resolved = !is.na(approved_symbol)
  ) %>%
    distinct()
}

flag_genes <- function(gene_symbols, marker_genes, hgnc_resolution) {
  gene_symbols %in% canonicalize_gene_symbols(marker_genes, hgnc_resolution)
}

read_drug_targets_if_exists <- function(file_path, sheet) {
  if (is.na(file_path) || !file.exists(file_path)) {
    message("Skipping missing drug-target file: ", file_path)
    return(character())
  }

  compound_table <- read_excel(file_path, sheet = sheet)

  if (!"Compound_Molecular_Targets" %in% names(compound_table)) {
    warning(
      "Column `Compound_Molecular_Targets` was not found in ", file_path,
      ". Drug-target flags will remain FALSE."
    )
    return(character())
  }

  compound_table %>%
    pull(Compound_Molecular_Targets) %>%
    discard(~ is.na(.x) || .x == "") %>%
    str_split(":\\|:") %>%
    unlist(use.names = FALSE) %>%
    standardize_gene_symbols() %>%
    discard(~ is.na(.x) || .x == "") %>%
    unique()
}

# ---- Marker lists -----------------------------------------------------------

# Preliminary composition markers. These are starter lists only and should be
# reviewed before any downstream filtering decision.
immune_marker_genes <- c(
  "PTPRC", "CD3D", "CD3E", "CD2", "CD4", "CD8A", "CD8B", "MS4A1",
  "CD79A", "NKG7", "GNLY", "LST1", "C1QA", "C1QB", "C1QC", "FCGR3A",
  "FCER1G", "TYROBP"
)

# Preliminary stromal/fibroblast markers for possible composition sensitivity
# analyses; not a filtering rule.
stromal_marker_genes <- c(
  "COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "ACTA2", "PDGFRA",
  "PDGFRB", "FAP", "TAGLN", "THY1"
)

# Preliminary endothelial markers for possible composition sensitivity analyses.
endothelial_marker_genes <- c(
  "PECAM1", "VWF", "KDR", "FLT1", "EMCN", "ENG", "CDH5", "ESAM", "RAMP2"
)

# Preliminary lineage and tissue/cell identity markers. This list needs manual
# review because some lineage-associated genes may also be mechanistically
# relevant for cancer biology or drug response.
lineage_marker_genes <- c(
  "EPCAM", "KRT5", "KRT7", "KRT8", "KRT14", "KRT17", "KRT18", "KRT19",
  "MSLN", "ALB", "AFP", "NKX2-1", "PAX8", "SOX10", "MITF",
  "MLANA", "PMEL", "TYR", "PTPRC", "CDH1", "VIM"
)

# Hemoglobin genes are flagged as possible blood/RBC contamination or lineage
# composition markers. Prefixes catch HBA1/HBA2 and HBB-family symbols.
hemoglobin_genes <- c("HBD", "HBE1", "HBG1", "HBG2", "HBQ1", "HBZ")

# ---- HGNC symbol and alias annotation ---------------------------------------

# The long-form alias table is also written as an output for harmonizing gene
# symbols across expression matrices. Only unambiguous preferred mappings are
# used automatically: approved symbols take precedence over previous symbols,
# which take precedence over aliases.
hgnc_annotation <- read_hgnc_annotation(hgnc_annotation_file)
hgnc_alias_table <- build_hgnc_alias_table(hgnc_annotation)
hgnc_resolution <- build_hgnc_resolution(hgnc_alias_table)

# ---- Gene universe ----------------------------------------------------------

expression_header <- read_csv(
  expression_source_file,
  n_max = 0,
  name_repair = "minimal",
  show_col_types = FALSE
)

expression_gene_ids <- names(expression_header)[-1]

gene_metadata <- tibble(
  expression_gene_id = expression_gene_ids,
  expression_gene_symbol = standardize_gene_symbols(expression_gene_ids),
  entrez_id = str_match(expression_gene_ids, "\\(([^\\)]*)\\)\\s*$")[, 2]
) %>%
  mutate(
    entrez_hgnc_symbol = hgnc_annotation$approved_symbol[
      match(entrez_id, hgnc_annotation$hgnc_entrez_id)
    ],
    symbol_hgnc_symbol = resolve_hgnc_symbols(
      expression_gene_symbol, hgnc_resolution
    ),
    symbol_resolution_index = match(
      expression_gene_symbol,
      hgnc_resolution$lookup_symbol
    ),
    symbol_hgnc_mapping_type = hgnc_resolution$mapping_type[
      symbol_resolution_index
    ],
    gene_symbol = coalesce(
      entrez_hgnc_symbol,
      symbol_hgnc_symbol,
      expression_gene_symbol
    ),
    hgnc_mapping_method = case_when(
      !is.na(entrez_hgnc_symbol) ~ "entrez_id",
      !is.na(symbol_hgnc_symbol) &
        symbol_hgnc_symbol == expression_gene_symbol ~ "approved_symbol",
      !is.na(symbol_hgnc_symbol) ~ symbol_hgnc_mapping_type,
      TRUE ~ "unmatched"
    )
  )

symbol_entrez_disagreements <- gene_metadata %>%
  filter(
    !is.na(entrez_hgnc_symbol),
    !is.na(symbol_hgnc_symbol),
    entrez_hgnc_symbol != symbol_hgnc_symbol
  )

if (nrow(symbol_entrez_disagreements) > 0) {
  warning(
    nrow(symbol_entrez_disagreements),
    " expression genes had conflicting HGNC symbol and Entrez ID mappings; ",
    "the Entrez ID mapping was used."
  )
}

gene_metadata <- gene_metadata %>%
  select(
    -entrez_hgnc_symbol, -symbol_hgnc_symbol, -symbol_resolution_index,
    -symbol_hgnc_mapping_type
  ) %>%
  left_join(
    hgnc_annotation,
    by = c("gene_symbol" = "approved_symbol")
  )

if (anyDuplicated(gene_metadata$gene_symbol) > 0) {
  warning(
    "Duplicate HGNC-approved gene symbols were found after mapping. ",
    "The output still keeps one row per expression-matrix gene column."
  )
}

if (any(is.na(gene_metadata$entrez_id))) {
  warning("One or more expression genes are missing an Entrez ID.")
}

if (any(gene_metadata$hgnc_mapping_method == "unmatched")) {
  warning(
    sum(gene_metadata$hgnc_mapping_method == "unmatched"),
    " expression genes could not be matched to an HGNC-approved gene."
  )
}

if (nrow(gene_metadata) != length(expression_gene_ids)) {
  stop("HGNC annotation changed the number of expression gene rows.")
}

# ---- Cancer-related genes ---------------------------------------------------

oncokb_genes <- read_gene_list_if_exists(
  oncokb_gene_file,
  "Hugo Symbol",
  function(x) read_tsv(x, show_col_types = FALSE)
) %>%
  canonicalize_gene_symbols(hgnc_resolution)

hpa_proteinatlas <- read_tsv(hpa_proteinatlas_file, show_col_types = FALSE)

if (!all(c("Gene", "Protein class") %in% names(hpa_proteinatlas))) {
  stop("HPA proteinatlas.tsv must contain `Gene` and `Protein class` columns.")
}

hpa_cancer_genes <- hpa_proteinatlas %>%
  filter(str_detect(`Protein class`, fixed("Cancer-related genes"))) %>%
  pull(Gene) %>%
  standardize_gene_symbols() %>%
  discard(~ is.na(.x) || .x == "") %>%
  unique() %>%
  canonicalize_gene_symbols(hgnc_resolution)

uniprot_cancer_genes <- read_gene_list_if_exists(
  uniprot_cancer_gene_file,
  "Entry Name",
  function(x) read_tsv(x, show_col_types = FALSE)
) %>%
  canonicalize_gene_symbols(hgnc_resolution)

cancer_related_genes <- unique(c(
  oncokb_genes,
  hpa_cancer_genes,
  uniprot_cancer_genes
))

# ---- Drug targets -----------------------------------------------------------

drug_target_input_symbols <- read_drug_targets_if_exists(
  drug_target_file,
  drug_target_sheet
)

drug_target_mapping <- map_gene_symbols_to_hgnc(
  drug_target_input_symbols,
  hgnc_resolution
) %>%
  mutate(
    gene_symbol = coalesce(approved_symbol, input_symbol),
    is_in_expression_matrix = gene_symbol %in% gene_metadata$gene_symbol
  ) %>%
  select(
    input_symbol, approved_symbol, mapping_type, is_hgnc_resolved,
    is_in_expression_matrix
  )

drug_target_genes <- drug_target_mapping %>%
  filter(is_hgnc_resolved) %>%
  pull(approved_symbol) %>%
  unique()

# ---- Build metadata ---------------------------------------------------------

gene_metadata <- gene_metadata %>%
  mutate(
    has_chr_x_location = replace_na(
      str_detect(str_to_upper(hgnc_location), "(^|\\s)X(?=P|Q|\\s|$)"),
      FALSE
    ),
    has_chr_y_location = replace_na(
      str_detect(str_to_upper(hgnc_location), "(^|\\s)Y(?=P|Q|\\s|$)"),
      FALSE
    ),
    chromosome = case_when(
      has_chr_x_location & has_chr_y_location ~ "X/Y",
      has_chr_x_location ~ "X",
      has_chr_y_location ~ "Y",
      str_to_lower(hgnc_location) == "mitochondrial" ~ "MT",
      TRUE ~ str_extract(hgnc_location, "^[0-9]+")
    ),

    # Technical/composition candidates.
    is_mt_gene = str_detect(gene_symbol, "^MT-"),
    is_chrY_gene = has_chr_y_location,
    is_chrX_gene = has_chr_x_location,
    is_hemoglobin_gene = str_detect(gene_symbol, "^(HBA|HBB)") |
      gene_symbol %in% hemoglobin_genes,
    is_immune_marker = flag_genes(
      gene_symbol, immune_marker_genes, hgnc_resolution
    ),
    is_stromal_marker = flag_genes(
      gene_symbol, stromal_marker_genes, hgnc_resolution
    ),
    is_endothelial_marker = flag_genes(
      gene_symbol, endothelial_marker_genes, hgnc_resolution
    ),
    is_lineage_marker = flag_genes(
      gene_symbol, lineage_marker_genes, hgnc_resolution
    ),

    # Source-specific cancer relevance flags.
    is_oncokb_gene = gene_symbol %in% oncokb_genes,
    is_hpa_cancer_gene = gene_symbol %in% hpa_cancer_genes,
    is_uniprot_cancer_gene = gene_symbol %in% uniprot_cancer_genes,
    is_cancer_related_gene = is_oncokb_gene |
      is_hpa_cancer_gene |
      is_uniprot_cancer_gene,

    # Drug-target flags from Simplicity compound metadata.
    is_drug_target = gene_symbol %in% drug_target_genes,

    # Protected genes should be preserved by default in later filtering, but
    # they may still be removed if technically unusable or manually classified
    # as unwanted composition/lineage markers.
    is_protected_gene = is_cancer_related_gene | is_drug_target,

    # Exclusion candidates are genes that may be removed or sensitivity-tested
    # later. This script only flags them; it does not remove them, and protected
    # overlaps remain visible in the metadata table.
    is_exclusion_candidate = is_mt_gene |
      is_chrY_gene |
      is_hemoglobin_gene |
      is_immune_marker |
      is_stromal_marker |
      is_endothelial_marker |
      is_lineage_marker
  ) %>%
  select(-has_chr_x_location, -has_chr_y_location)

annotation_columns <- gene_metadata %>%
  select(where(is.logical)) %>%
  names()

logical_na_counts <- gene_metadata %>%
  summarise(across(all_of(annotation_columns), ~ sum(is.na(.x)))) %>%
  unlist()

if (any(logical_na_counts > 0)) {
  stop(
    "Logical annotation columns contain missing values: ",
    paste(names(logical_na_counts)[logical_na_counts > 0], collapse = ", ")
  )
}

gene_metadata_summary <- gene_metadata %>%
  summarise(across(all_of(annotation_columns), ~ sum(.x, na.rm = TRUE))) %>%
  pivot_longer(
    cols = everything(),
    names_to = "annotation",
    values_to = "n_genes"
  ) %>%
  mutate(
    total_genes = nrow(gene_metadata),
    pct_genes = n_genes / total_genes
  )

# ---- Save outputs -----------------------------------------------------------

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

write_csv(gene_metadata, gene_metadata_file)
write_csv(gene_metadata_summary, gene_metadata_summary_file)
write_csv(hgnc_alias_table, hgnc_alias_file)
write_csv(drug_target_mapping, drug_target_mapping_file)

# ---- Summary messages -------------------------------------------------------

summary_count <- function(column_name) {
  sum(gene_metadata[[column_name]], na.rm = TRUE)
}

message("Gene metadata written to: ", gene_metadata_file)
message("Gene metadata summary written to: ", gene_metadata_summary_file)
message("HGNC alias table written to: ", hgnc_alias_file)
message("Drug-target HGNC mapping written to: ", drug_target_mapping_file)
message("Total genes: ", nrow(gene_metadata))
message(
  "Genes mapped to HGNC: ",
  sum(gene_metadata$hgnc_mapping_method != "unmatched")
)
message(
  "Drug-target labels resolved by HGNC: ",
  sum(drug_target_mapping$is_hgnc_resolved),
  " of ",
  nrow(drug_target_mapping)
)
message("MT genes: ", summary_count("is_mt_gene"))
message("chrY genes: ", summary_count("is_chrY_gene"))
message("chrX genes: ", summary_count("is_chrX_gene"))
message("Hemoglobin genes: ", summary_count("is_hemoglobin_gene"))
message("Immune markers: ", summary_count("is_immune_marker"))
message("Stromal markers: ", summary_count("is_stromal_marker"))
message("Endothelial markers: ", summary_count("is_endothelial_marker"))
message("Lineage markers: ", summary_count("is_lineage_marker"))
message("Cancer-related genes: ", summary_count("is_cancer_related_gene"))
message("Drug targets: ", summary_count("is_drug_target"))
message("Protected genes: ", summary_count("is_protected_gene"))
message("Exclusion candidates: ", summary_count("is_exclusion_candidate"))
message(
  "Protected exclusion candidates: ",
  sum(gene_metadata$is_protected_gene & gene_metadata$is_exclusion_candidate,
      na.rm = TRUE)
)
