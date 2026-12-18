# GenBank inventory for the 350 taxa in Taxonomy.xlsx
# Uses NCBI E-utilities via rentrez. Run in R/RStudio with internet access.
# Output: GenBank_inventory_all_records.csv and GenBank_species_summary.csv


# install.packages
library(rentrez) # this package alows performing automatic search through E-utilities. This tool is makes to extract information from GenBank using R.

?rentrez
#more info in https://github.com/ropensci/rentrez/

library(readxl)
library(dplyr)
library(stringr) # clean and search text patterns
library(purrr)
library(tibble)
library(readr)
library(tidyr)
library(rentrez)

?entrez_search
getwd()
list.files()

input_file <- "Taxonomy.xlsx"
tax <- read_excel(input_file) |>
  rename_with(~str_trim(.x)) |> # clean names of the columns
  mutate(Species = str_squish(as.character(Species)),
         Genus = str_squish(as.character(Genus))) |> #clean columns Species and Genus #str_squish() remove additional spaces
 
distinct(Genus, Species, .keep_all = TRUE)

tax <- tax %>%
  mutate(scientific_name = paste(Genus, Species))

nrow(tax)
n_distinct(tax$scientific_name)

# NCBI asks users to limit request frequency. NCBI sets limits on the frequency of automated queries. The pause is intended to prevent us from sending too many requests in a short period of time (4 seconds)
Sys.sleep(0.4)

# Marker normalization from GenBank feature labels/titles. Keep the original
# gene/feature text as well; marker assignment is an assisted annotation. Its objective is to identify which molecular marker corresponds to a GenBank record, using terms found in its description or annotations.
#We consider COI/CO1, 28S, 18S, 16S, EF-1α, CAD, ArgK, COII/CO2, COIII/CO3, Cytb, ND1, ND2, ND4 y ND5 #ITS markers.

marker_from_text <- function(x) {
  z <- str_to_lower(paste(x, collapse = " "))  #First, convert all the text to lowercase, then we set the patterns and then we look for these patterns
  rules <- c(
    "COI/CO1" = "cox1|coi|co1|cytochrome c oxidase subunit.?i|cytochrome oxidase.?i",
    "28S" = "28s|large subunit ribosomal",
    "18S" = "18s|small subunit ribosomal",
    "16S" = "16s rrna|16s ribosomal",
    "EF-1a" = "ef.?1.?alpha|elongation factor.?1",
    "CAD" = "\\bcad\\b|carbamoyl.?phosphate synthetase",
    "ArgK" = "argk|arginine kinase",
    "COII/CO2" = "cox2|coii|co2|cytochrome c oxidase subunit.?ii",
    "COIII/CO3" = "cox3|coiii|co3|cytochrome c oxidase subunit.?iii",
    "Cytb" = "cytb|cytochrome b",
    "ND1" = "\\bnd1\\b|nad.?h dehydrogenase subunit.?1",
    "ND2" = "\\bnd2\\b|nad.?h dehydrogenase subunit.?2",
    "ND4" = "\\bnd4\\b|nad.?h dehydrogenase subunit.?4",
    "ND5" = "\\bnd5\\b|nad.?h dehydrogenase subunit.?5",
    "ITS" = "\\bits[12]?\\b|internal transcribed spacer",
    "18S-28S" = "18s.*28s|ribosomal.*rrna"
  )
  found <- names(rules)[vapply(rules, function(p) str_detect(z, p), logical(1))]
  if (length(found)) paste(found, collapse = ";") else "Unclassified/other"
} # if any of the patterns are found, they are pasted, if not, we got an Unclassified

  

 # Search a species by exact NCBI organism field; if no records, retry a phrase
# query without [Organism] to catch records stored under synonyms/complexes.
query_one_species <- function(sp) {         
  
  query <- paste0('"', sp, '"[Organism]')
  search <- tryCatch(
    entrez_search(db = "nuccore", term = query, retmax = 10000, use_history = FALSE),
    error = function(e) { message("  ERROR (", sp, "): ", conditionMessage(e)); NULL }
  )
  Sys.sleep(0.4)
  ids <- if (!is.null(search)) search$ids else character()
  query_used <- query
  
  if (is.null(search)) {                      # distinguir error de "0 hits reales"
    return(tibble(input_species = sp, query = query_used, record_status = "Search error",
                  accession = NA_character_, title = NA_character_, length_bp = NA_integer_,
                  organism = NA_character_, marker_guess = NA_character_, feature_text = NA_character_))
  }
  
  # Fetch records in batches. GenBank flatfile contains accession, definition,
  # sequence length, source organism, gene/CDS qualifiers and product annotations.
  chunks <- split(ids, ceiling(seq_along(ids) / 200))
  out <- map_dfr(chunks, function(id_chunk) {
    Sys.sleep(0.4)
    sm <- tryCatch(entrez_summary(db = "nuccore", id = id_chunk),
                   error = function(e) { message("  fetch error: ", conditionMessage(e)); NULL })
    if (is.null(sm)) return(tibble())
    if (!is.null(sm$uid)) sm <- list(sm)      # caso de un solo registro
    map_dfr(sm, function(r) {
      tibble(input_species = sp, query = query_used, record_status = "Retrieved",
             accession = as.character(r$caption),
             title = as.character(r$title),
             length_bp = as.integer(r$slen),
             organism = as.character(r$organism),
             marker_guess = marker_from_text(r$title),
             feature_text = NA_character_)
    })
  })
  out
}
  
# Query sequentially to respect NCBI rate limits and reduce transient errors.
inventory <- map_dfr(tax$Species, function(sp) {
  message("Searching: ", sp)
  query_one_species(sp)
})

# Add taxonomy from input workbook; each accession remains a separate record.
inventory <- inventory |>
  left_join(tax |> select(Species, Genus, any_of(c("Subfamily", "Tribe", "Tribe (actualizada)"))),
            by=c("input_species"="Species")) |>
  arrange(input_species, marker_guess, accession)

write_csv(inventory, "GenBank_inventory_all_records2.csv", na="")
summary <- inventory |>
  group_by(input_species, Genus, .data[["Subfamily"]]) |>
  summarise(n_records=sum(!is.na(accession)),
            n_markers=n_distinct(marker_guess[!is.na(accession)]),
            markers=paste(sort(unique(marker_guess[!is.na(accession)])),collapse="; "),
            .groups="drop") |>
  arrange(desc(n_records), input_species)
write_csv(summary, "GenBank_species_summary2.csv", na="")

# Coverage table: number of target species represented by each inferred marker.
coverage <- inventory |>
  filter(!is.na(accession)) |>
  separate_rows(marker_guess, sep=";") |>
  filter(marker_guess != "Unclassified/other") |>
  distinct(input_species, marker_guess) |>
  count(marker_guess, name="species_coverage") |>
  arrange(desc(species_coverage))
write_csv(coverage, "GenBank_marker_coverage.csv", na="")



