#pool the SAB COI (Leray) eDNA data for 2023-2025

#load libraries
library(tidyverse)
library(readxl)

#openxlsx only needed for the Excel file (Windows has blocked it before)
have_openxlsx <- suppressWarnings(requireNamespace("openxlsx", quietly = TRUE))

#settings
min_reads <- 0 #drop ASVs with <= min_reads reads in a replicate (0 = off), TBD with Nick

#BLAST "group" names kept as marine invertebrates
invert_groups <- c(
  "segmented worms", "ribbon worms", "arrow worms", "peanut worms", "priapulids",
  "flatworms", "nematodes", "rotifers", "goblet worms", "gastrotrichs", "xenacoelomorphs",
  "crustaceans", "amphipods", "isopods", "arthropods",
  "brittle stars", "starfish", "sea stars", "sea cucumbers", "sea urchins", "crinoids", "echinoderms",
  "hydrozoans", "jellyfishes", "sea anemones", "soft corals", "sea pens", "stony corals",
  "blue corals", "mat anemones", "cnidarians", "comb jellies",
  "gastropods", "bivalves", "cephalopods", "chitons", "tusk shells", "molluscs",
  "bryozoans", "brachiopods", "sponges", "tunicates")

#sample information (same as the 12S script)
coords <- read.csv("data/All_eDNA_coordiantes_2019-2026.csv") %>%
  filter(MCA == "SAB", !is.na(materialSampleID)) %>%
  mutate(sample = case_when(
    str_detect(materialSampleID, "^SAB24_EDNA_") ~ str_replace_all(materialSampleID, "_", "-"),
    str_detect(materialSampleID, "^SAB24_AZMP_") ~
      sprintf("AZMP2024-EDNA-%03d", 51 + as.integer(str_extract(materialSampleID, "\\d+$"))),
    TRUE ~ materialSampleID)) %>%
  mutate(year = case_when(str_detect(sample, "^2023")             ~ 2023,
                          str_detect(sample, "^SAB24|^AZMP2024")  ~ 2024,
                          str_detect(sample, "^PER25")            ~ 2025)) %>%
  transmute(sample, year, station = samplingStation, date = eventDate)

habitat <- read_excel("eDNA_grped_by_habitat_with_summary_table.xlsx",
                      sheet = "sab_edna_meta_processed") %>%
  transmute(year, station = samplingStation, lat, lon, benthoscape = class, bank) %>%
  distinct(year, station, .keep_all = TRUE) %>%
  mutate(benthoscape = if_else(is.na(benthoscape) | benthoscape == "NA", "Not mapped", benthoscape),
         bank        = if_else(is.na(bank) | bank == "NA", NA_character_, bank))

field_blanks <- c(coords$sample[coords$station == "BLANK"], "SAB24-EDNA-030")
wilderlab    <- sprintf("SAB24-EDNA-%03d", 96:112)

#helpers
read_asv_table <- function(file) {
  first <- readLines(file, n = 1)
  skip  <- if (startsWith(first, "# Constructed")) 1 else 0
  tab   <- read.delim(file, skip = skip, check.names = FALSE)
  names(tab)[1] <- "ASV"
  tab
}

#strip GenBank codes, cf./aff. and "sp. ..." from a BLAST name
#e.g. "Ophelina acuminata CMC01" -> "Ophelina acuminata"
clean_name <- function(t) {
  w <- str_split(str_remove(t, " \\(in: .*\\)"), " ")[[1]]
  if (length(w) == 1 || w[2] %in% c("sp.", "environmental")) return(w[1])
  if (w[2] %in% c("cf.", "aff.")) return(paste(w[1], w[3]))
  out <- paste(w[1], w[2])
  if (length(w) >= 3 && str_detect(w[3], "^[a-z]+$") && !w[3] %in% c("complex", "clade", "prey", "sp"))
    out <- paste(out, w[3])
  out
}

#one name per ASV from the hits tied with the top hit (same % and e-value):
#placeholders and non-inverts ignored; 1 species -> that species,
#2+ species in one genus -> "Genus sp.", otherwise the top hit (see name_rule)
read_blast <- function(file) {
  read.delim(file, header = FALSE, quote = "") %>%
    transmute(ASV = V1, percentID = V3, evalue = V4, align_length = V5,
              hit_name = V6, group = V7) %>%
    group_by(ASV) %>%
    filter(percentID == first(percentID), evalue == first(evalue)) %>% #tied with the top hit
    mutate(clean = map_chr(hit_name, clean_name),
           species_level = str_detect(clean, " ") & group %in% invert_groups) %>%
    summarise(percentID    = first(percentID),
              align_length = first(align_length),
              blast_species = first(hit_name),
              top_group    = first(group),
              sp_groups    = list(set_names(group[species_level], word(clean[species_level], 1, 2))),
              tied_with    = if (n_distinct(hit_name) > 1) paste(unique(hit_name), collapse = " | ") else "",
              species      = list(unique(word(clean[species_level], 1, 2))), #subspecies dropped
              .groups = "drop") %>%
    mutate(n_species = lengths(species),
           n_genera  = map_int(species, ~ n_distinct(word(.x, 1))),
           taxon = case_when(
             n_species == 1 ~ map_chr(species, ~ c(.x, NA)[1]),
             n_species >  1 & n_genera == 1 ~ paste(map_chr(species, ~ word(c(.x, NA)[1], 1)), "sp."),
             TRUE ~ blast_species),
           name_rule = case_when(
             n_species == 1 & taxon == blast_species ~ "top hit",
             n_species == 1 ~ "species from top/tied hits",
             n_species >  1 & n_genera == 1 ~ "genus: tied species",
             n_species >  1 ~ "top hit (tied across genera - check)",
             TRUE ~ "top hit (no species-level name)"),
           #group of the hit the name came from
           group = map2_chr(sp_groups, word(taxon, 1, 2), ~ if (.y %in% names(.x)) .x[[.y]] else NA_character_),
           group = case_when(n_species >= 1 & !is.na(group) ~ group,
                             n_species >= 1 ~ map_chr(sp_groups, ~ unname(.x[1])),
                             TRUE ~ top_group),
           group = recode(group, starfish = "sea stars")) %>%
    select(-species, -n_species, -n_genera, -sp_groups, -top_group)
}

read_fasta <- function(file) {
  lines <- readLines(file)
  hdr   <- which(startsWith(lines, ">"))
  ends  <- c(hdr[-1] - 1, length(lines))
  seqs  <- mapply(function(a, b) paste(lines[a:b], collapse = ""), hdr + 1, ends)
  setNames(toupper(seqs), sub("^>(\\S+).*", "\\1", lines[hdr]))
}

#cleaning (same for every year)
process_year <- function(yr, asv_file, blast_file, fasta_file) {

  asv   <- read_asv_table(asv_file)
  blast <- read_blast(blast_file)

  lab_blanks   <- grep("ENEG", names(asv), value = TRUE)
  run_samples  <- setdiff(names(asv)[-1], lab_blanks)
  sab_in_run   <- intersect(coords$sample[coords$year == yr], run_samples)
  field_in_run <- intersect(field_blanks, sab_in_run)
  other_in_run <- intersect(wilderlab, sab_in_run)
  kept         <- setdiff(sab_in_run, c(field_in_run, other_in_run))
  cat(yr, ": ", length(kept), " SAB samples kept, ", length(lab_blanks), " lab blanks\n", sep = "")
  if (length(kept) == 0) stop("No ", yr, " samples matched the coordinates file.")

  #blank subtraction (He et al. 2022), skipped if no lab blanks
  blank_max <- if (length(lab_blanks) > 0) apply(asv[, lab_blanks, drop = FALSE], 1, max) else 0
  reads     <- pmax(as.matrix(asv[, kept]) - blank_max, 0)
  low_reads <- sum(reads > 0 & reads <= min_reads)
  reads[reads <= min_reads] <- 0 #low-read filter

  taxa <- tibble(ASV = asv$ASV) %>% left_join(blast, by = "ASV")
  good <- !is.na(taxa$percentID) & taxa$percentID >= 95 & taxa$align_length > 100 &
          taxa$group %in% invert_groups

  asv_long <- as_tibble(reads[good, , drop = FALSE]) %>%
    mutate(ASV = asv$ASV[good]) %>%
    pivot_longer(-ASV, names_to = "sample", values_to = "reads") %>%
    filter(reads > 0) %>%
    left_join(blast, by = "ASV") %>%
    mutate(year = yr, .before = 1)

  seqs <- read_fasta(fasta_file)
  asv_info <- asv_long %>%
    group_by(year, ASV, taxon, blast_species, name_rule, tied_with, group, percentID) %>%
    summarise(n_samples = n(), total_reads = sum(reads), .groups = "drop") %>%
    mutate(sequence = unname(seqs[ASV]), length = nchar(sequence))

  long <- asv_long %>%
    group_by(year, sample, taxon) %>%
    summarise(group = first(group), reads = sum(reads),
              n_ASVs = n(), .groups = "drop")

  summary <- tibble(
    year                     = yr,
    samples_in_run           = length(run_samples),
    removed_not_SAB          = length(run_samples) - length(sab_in_run),
    removed_field_blanks     = length(field_in_run),
    removed_wilderlab        = length(other_in_run),
    SAB_samples_kept         = length(kept),
    lab_blanks_used          = length(lab_blanks),
    ASVs_in_run              = nrow(asv),
    ASVs_with_blast_hit      = sum(!is.na(taxa$percentID)),
    invert_ASVs_95_or_more   = sum(good),
    min_reads                = min_reads,
    ASV_detections_low_reads_removed = low_reads,
    invert_ASVs_after_blanks = sum(good & rowSums(reads) > 0),
    taxa                     = n_distinct(long$taxon),
    detections               = nrow(long),
    reads_kept               = sum(long$reads))

  list(long = long, kept = kept, summary = summary,
       asv_long = asv_long %>% select(year, sample, ASV, taxon, group, percentID, reads),
       asv_info = asv_info)
}

#run each year
#some BLAST files have the year in the name, some don't
first_found <- function(...) {
  f <- c(...)
  hit <- f[file.exists(f)]
  if (length(hit) == 0) NA_character_ else hit[1]
}

years <- list(
  list(2023, "data/2023Perley/SAB/Leray/SAB2023_COI_feature_table_export.tsv",
             first_found("data/2023Perley/SAB/Leray/2023COIblast_5results.tsv",
                         "data/2023Perley/SAB/Leray/COIblast_5results.tsv"),
             "data/2023Perley/SAB/Leray/dna-sequences.fasta"),
  list(2024, "data/2024Perley/COI/SAB2024_COI_feature_table_export.tsv",
             first_found("data/2024Perley/COI/COIblast_5results.tsv",
                         "data/2024Perley/COI/2024COIblast_5results.tsv"),
             "data/2024Perley/COI/dna-sequences.fasta"),
  list(2025, "data/2025Perley/Leray/SAB2025_COI_feature_table_export.tsv",
             first_found("data/2025Perley/Leray/2025COIblast_5results.tsv",
                         "data/2025Perley/Leray/COIblast_5results.tsv"),
             "data/2025Perley/Leray/dna-sequences.fasta"))

#use the re-BLAST (all years, one GenBank) if it exists
blast_rerun <- "data/BLAST_rerun/COIblast_5results_rerun.tsv"
use_rerun   <- file.exists(blast_rerun)
if (use_rerun) {
  years <- lapply(years, function(y) { y[[3]] <- blast_rerun; y })
  cat("Using the re-BLAST file for ALL years:", blast_rerun, "\n")
} else cat("No re-BLAST file yet - using each year's own BLAST file\n")

all_years <- list()
for (y in years) {
  if (is.na(y[[3]])) {
    cat(y[[1]], ": no BLAST file found - skipped\n", sep = "")
    next
  }
  all_years[[as.character(y[[1]])]] <- process_year(y[[1]], y[[2]], y[[3]], y[[4]])
}

#same ASV = same name in every year
#2024 used an older GenBank, so identical ASVs sometimes got different names.
#species name at >= 97.5 % first, otherwise highest % match.
asv_all <- bind_rows(lapply(all_years, function(r) r$asv_long))
one_name <- asv_all %>%
  distinct(year, ASV, taxon, group, percentID) %>%
  mutate(good_species = str_detect(map_chr(taxon, clean_name), " ") &
                        !str_detect(taxon, " sp\\.$") & percentID >= 97.5) %>%
  group_by(ASV) %>%
  arrange(desc(good_species), desc(percentID), .by_group = TRUE) %>%
  summarise(taxon_all = first(taxon), group_all = first(group),
            renamed_years = n_distinct(taxon) > 1, .groups = "drop")
cat("\nASVs in 2+ years named differently by year (now one name):",
    sum(one_name$renamed_years), "\n")

for (y in names(all_years)) {
  r <- all_years[[y]]
  r$asv_long <- r$asv_long %>% left_join(one_name, by = "ASV") %>%
    mutate(taxon = taxon_all, group = group_all) %>% select(-taxon_all, -group_all, -renamed_years)
  r$asv_info <- r$asv_info %>% rename(taxon_this_year = taxon) %>%
    left_join(one_name %>% select(ASV, taxon = taxon_all), by = "ASV") %>%
    relocate(taxon, .after = ASV)
  r$long <- r$asv_long %>%
    group_by(year, sample, taxon) %>%
    summarise(group = first(group), reads = sum(reads), n_ASVs = n(), .groups = "drop")
  r$summary <- r$summary %>%
    mutate(ASVs_renamed_to_match_other_years = sum(one_name$renamed_years & one_name$ASV %in% r$asv_long$ASV),
           taxa = n_distinct(r$long$taxon), detections = nrow(r$long), reads_kept = sum(r$long$reads))
  all_years[[y]] <- r
}

#WoRMS taxonomy
#WoRMS files use the cleaned names (clean_name)
ranks      <- c("phylum", "class", "order", "family", "genus")
worms_files <- list.files("data/WoRMS", pattern = "_matched\\.xlsx$", full.names = TRUE)
if (length(worms_files) == 0) stop("Put the WoRMS match file(s) in data/WoRMS/ (names ending _matched.xlsx)")
cat("\nWoRMS files:", paste(basename(worms_files), collapse = ", "), "\n")

worms <- bind_rows(lapply(worms_files, function(f) {
  w <- read_excel(f, .name_repair = "minimal")
  names(w)[1] <- "name_for_worms"
  w <- w[, names(w) != ""]
  w %>% mutate(across(everything(), as.character))
})) %>% type_convert(col_types = cols()) %>%
  distinct(name_for_worms, .keep_all = TRUE)
worms <- worms %>%
  transmute(name_for_worms, AphiaID, worms_match = `Match type`, worms_status = `Taxon status`,
            accepted_name = ScientificName_accepted, AphiaID_accepted,
            phylum = Phylum, class = Class, order = Order, family = Family, genus = Genus,
            isMarine, isBrackish, isFresh, isTerrestrial)

#4 names with two WoRMS records (homonyms), marine invert one filled by hand
by_hand <- tribble(
  ~name_for_worms,    ~accepted_name,     ~phylum,      ~class,         ~order,            ~family,            ~genus,
  "Cancer irroratus", "Cancer irroratus", "Arthropoda", "Malacostraca", "Decapoda",        "Cancridae",        "Cancer",
  "Chaetoderma",      "Chaetoderma",      "Mollusca",   "Caudofoveata", "Chaetodermatida", "Chaetodermatidae", "Chaetoderma",
  "Chlamys",          "Chlamys",          "Mollusca",   "Bivalvia",     "Pectinida",       "Pectinidae",       "Chlamys",
  "Obelia",           "Obelia",           "Cnidaria",   "Hydrozoa",     "Leptothecata",    "Campanulariidae",  "Obelia") %>%
  mutate(worms_match = "ambiguous - filled by hand", isMarine = 1)
worms <- worms %>% rows_update(by_hand %>% filter(name_for_worms %in% worms$name_for_worms),
                               by = "name_for_worms", unmatched = "ignore")

all_names <- bind_rows(lapply(all_years, function(r) r$long)) %>% distinct(taxon, .keep_all = TRUE) %>%
  select(taxon, group) %>%
  mutate(name_for_worms = map_chr(taxon, clean_name))
strip_subgenus <- function(x) str_squish(str_remove_all(x, "\\(.*?\\)"))
#names not in the WoRMS files yet get taxonomy from their genus
by_genus <- worms %>% filter(!is.na(genus)) %>% distinct(genus, .keep_all = TRUE) %>%
  select(g = genus, phylum, class, order, family)
to_match <- setdiff(unique(all_names$name_for_worms), worms$name_for_worms)
taxonomy <- all_names %>%
  left_join(worms, by = "name_for_worms") %>%
  mutate(g = word(name_for_worms, 1)) %>%
  left_join(by_genus, by = "g", suffix = c("", "_g")) %>%
  mutate(from_genus = is.na(phylum) & !is.na(phylum_g),
         phylum = coalesce(phylum, phylum_g), class  = coalesce(class, class_g),
         order  = coalesce(order, order_g),   family = coalesce(family, family_g),
         genus  = if_else(from_genus, g, genus)) %>%
  select(-ends_with("_g"), -g) %>%
  mutate(accepted_name = strip_subgenus(accepted_name),
         check = pmap_chr(list(name_for_worms, accepted_name, worms_status, worms_match,
                               isMarine, isBrackish, isFresh), function(n, a, st, mt, mar, bra, fre) {
           notes <- c(
             if (is.na(a) && n %in% worms$name_for_worms) "no match in WoRMS",
             if (is.na(a) && !n %in% worms$name_for_worms) "not in WoRMS file yet (see SAB_COI_names_for_WoRMS_round2.txt)",
             if (!is.na(mt) && mt == "ambiguous - filled by hand") "ambiguous in WoRMS, filled by hand",
             if (!is.na(a) && a != n) paste("WoRMS name:", a),
             if (!is.na(st) && st == "taxon inquirendum") "doubtful species (taxon inquirendum)",
             if (isTRUE(mar == 0) && isTRUE(fre == 1) && !isTRUE(bra == 1)) "FRESHWATER species",
             if (isTRUE(mar == 0) && isTRUE(bra == 1)) "brackish/fresh, not marine")
           if (length(notes) == 0) "" else paste(notes, collapse = "; ")
         }))
#names WoRMS treats as the same species
same <- taxonomy %>% filter(str_detect(accepted_name, " ")) %>%
  group_by(accepted_name) %>% filter(n_distinct(taxon) > 1) %>%
  summarise(same_species_as = paste(taxon, collapse = " | "), .groups = "drop")
taxonomy <- taxonomy %>% left_join(same, by = "accepted_name") %>%
  mutate(level = case_when(str_detect(name_for_worms, " ") ~ "species",
                           !is.na(genus) ~ "genus", !is.na(family) ~ "family",
                           !is.na(order) ~ "order", !is.na(class) ~ "class",
                           !is.na(phylum) ~ "phylum")) %>%
  select(taxon, level, name_for_worms, accepted_name, AphiaID_accepted, worms_status,
         all_of(ranks), isMarine, isBrackish, isFresh, isTerrestrial, check, same_species_as)
dir.create("output/COI", recursive = TRUE, showWarnings = FALSE)
writeLines(c("ScientificName", sort(to_match)), "output/COI/SAB_COI_names_for_WoRMS_round2.txt")
cat(length(to_match), "names are not in the WoRMS file(s) yet -> output/COI/SAB_COI_names_for_WoRMS_round2.txt\n")
cat("\nWoRMS: ", sum(!is.na(taxonomy$accepted_name)), " of ", nrow(taxonomy), " names matched; ",
    sum(str_detect(taxonomy$check, "FRESHWATER")), " freshwater; ",
    sum(!is.na(taxonomy$same_species_as)), " names share a species with another name\n", sep = "")

#combine years
samples <- tibble(year   = rep(as.numeric(names(all_years)), sapply(all_years, function(r) length(r$kept))),
                  sample = unname(unlist(lapply(all_years, function(r) r$kept)))) %>%
  left_join(coords, by = c("sample", "year")) %>%
  left_join(habitat, by = c("year", "station")) %>%
  mutate(benthoscape = if_else(is.na(benthoscape), "Not mapped", benthoscape))

pooled_long <- bind_rows(lapply(all_years, function(r) r$long)) %>%
  left_join(taxonomy %>% select(taxon, level, all_of(ranks)), by = "taxon") %>%
  left_join(samples %>% select(sample, station, benthoscape, bank), by = "sample")

samples <- samples %>%
  left_join(pooled_long %>% count(sample, name = "n_taxa"), by = "sample") %>%
  mutate(n_taxa = replace_na(n_taxa, 0))

taxa_by_year <- pooled_long %>%
  count(taxon, year) %>%
  arrange(year) %>%
  pivot_wider(names_from = year, values_from = n, values_fill = 0, names_prefix = "n_samples_") %>%
  left_join(pooled_long %>% distinct(taxon, .keep_all = TRUE) %>% select(taxon, group),
            by = "taxon") %>%
  left_join(taxonomy, by = "taxon") %>%
  relocate(group, level, all_of(ranks), .after = taxon) %>%
  relocate(name_for_worms, accepted_name, AphiaID_accepted, worms_status, isMarine, isBrackish,
           isFresh, isTerrestrial, check, same_species_as, .after = last_col()) %>%
  mutate(n_samples_total = rowSums(across(starts_with("n_samples_"))),
         n_years = rowSums(across(starts_with("n_samples_20")) > 0)) %>%
  relocate(starts_with("n_samples_"), n_years, .after = genus) %>%
  arrange(phylum, class, order, family, taxon)

asv_info <- bind_rows(lapply(all_years, function(r) r$asv_info)) %>%
  left_join(taxonomy %>% select(taxon, all_of(ranks)), by = "taxon") %>%
  relocate(all_of(ranks), .after = taxon) %>%
  arrange(year, phylum, class, order, family, taxon, desc(total_reads))
asv_long <- bind_rows(lapply(all_years, function(r) r$asv_long))

cleaning_summary <- bind_rows(lapply(all_years, function(r) r$summary))
cleaning_summary <- bind_rows(cleaning_summary,
  tibble(year = NA, SAB_samples_kept = nrow(samples),
         taxa = n_distinct(pooled_long$taxon),
         detections = nrow(pooled_long), reads_kept = sum(pooled_long$reads))) #last row = all years

#print and save
cat("\n===== Cleaning summary (last row = all years pooled) =====\n")
print(as.data.frame(cleaning_summary), row.names = FALSE)

cat("\n===== Taxa per phylum =====\n")
print(taxa_by_year %>% count(phylum, name = "taxa") %>% arrange(desc(taxa)), n = 50)

out_dir <- "output/COI"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(pooled_long,      file.path(out_dir, "SAB_COI_pooled_long.csv"),      row.names = FALSE)
write.csv(samples,          file.path(out_dir, "SAB_COI_pooled_samples.csv"),   row.names = FALSE)
write.csv(taxa_by_year,     file.path(out_dir, "SAB_COI_taxa_by_year.csv"),     row.names = FALSE)
write.csv(cleaning_summary, file.path(out_dir, "SAB_COI_cleaning_summary.csv"), row.names = FALSE)
write.csv(asv_info,         file.path(out_dir, "SAB_COI_ASVs.csv"),             row.names = FALSE)
write.csv(asv_long,         file.path(out_dir, "SAB_COI_ASV_long.csv"),         row.names = FALSE)
cat("\nCSVs saved in", out_dir, "\n")

#Excel file
if (!have_openxlsx) {
  cat("\nopenxlsx could not load (Windows may be blocking it), so no Excel file.\n",
      "All tables are saved as CSVs in output/COI/.\n", sep = "")
} else {
  library(openxlsx)
  sample_order <- unname(samples$sample[order(samples$year, str_rank(samples$sample, numeric = TRUE))])
  wide <- pooled_long %>%
    select(taxon, sample, reads) %>%
    pivot_wider(names_from = sample, values_from = reads, values_fill = 0)
  wide[setdiff(sample_order, names(wide))] <- 0
  wide <- wide %>%
    left_join(taxa_by_year %>% select(taxon, group, all_of(ranks)), by = "taxon") %>%
    select(all_of(ranks), taxon, group, all_of(sample_order)) %>%
    arrange(phylum, class, order, family, taxon)

  #for check A in the README
  n_tied_diff <- sum(map_lgl(str_split(asv_info$tied_with, fixed(" | ")),
                             ~ length(.x) > 1 && n_distinct(map_chr(.x, clean_name)) > 1))
  readme <- c(
    "SAB COI (Leray) eDNA: marine invertebrates, all years pooled",
    paste("Made", format(Sys.Date()), "with pool_SAB_COI_v7.R; years included:",
          paste(names(all_years), collapse = ", ")),
    "",
    "CLEANING (same for every year)",
    "1. SAB samples only (other projects in the same runs removed)",
    "2. Field blanks and the 2024 Wilderlab pod filters (SAB24-EDNA-096 to 112) removed",
    "3. Blank subtraction (He et al. 2022): highest lab-blank read count per ASV subtracted from each sample",
    "4. BLAST hits kept if 95 % match or more and alignment over 100 bp",
    "5. Tied BLAST hits: one species = that species, 2+ species in one genus = Genus sp., 2+ genera = top hit (flagged in name_rule, ASVs sheet)",
    "   Placeholder hits (sp., environmental sample) ignored. GenBank codes, cf./aff. and subspecies removed from names",
    "6. Marine invertebrates only (vertebrates are in 12S; algae, fungi, insects, spiders, mites and humans dropped)",
    "7. Same ASV = same name in every year (species name at 97.5 % or more first, otherwise highest % match)",
    "8. ASVs with the same name summed, years pooled by name",
    paste0("9. Low-read filter: ", if (min_reads > 0) paste("ASVs with", min_reads, "reads or fewer per replicate removed") else "none"),
    "",
    "NOTES",
    paste0("- BLAST: ", if (use_rerun) paste0("all years re-BLASTed together (", blast_rerun, ")") else "each year's own BLAST file (2024 used an older GenBank, see check B)"),
    "- 2022 not used (different filters, less water, NovaSeq)",
    "- 2023 has no lab blanks in the COI table, so no blank subtraction for 2023",
    "- Wrong-ocean names (e.g. Antarctic species) not fixed yet, that's for the fix table",
    "- Only compare ASVs within a year (each run was processed differently)",
    "- Taxonomy, accepted names and marine/fresh flags from WoRMS. WoRMS names aren't applied yet (fix table)",
    "- check column: renamed, freshwater or doubtful names",
    "- same_species_as column: names WoRMS treats as one species",
    "- level column: how far each name is identified (species, genus, family ...)",
    "",
    "CHECKS DONE (verification steps)",
    paste0("A. Tied BLAST hits: ", n_tied_diff, " ASVs had tied hits with different names, named with the rule in step 5 ",
           "(e.g. Mollusca sp. tied with Yoldiella frigida -> Yoldiella frigida). ",
           sum(asv_info$name_rule == "top hit (tied across genera - check)"), " are tied across genera and need checking (name_rule, ASVs sheet)"),
    paste0("B. GenBank version: 2024 was BLASTed against an older GenBank (0 of 122,662 hits to entries added 2024-2025, vs ~10% in 2023 and 2025, see check_COI_genbank_versions.R). ",
           if (use_rerun) "All years now re-BLASTed together." else
             paste(sum(one_name$renamed_years), "identical ASVs had a different name in 2024 and now get one name (step 7). Re-BLAST still to do.")),
    paste0("C. WoRMS: ", sum(!is.na(taxa_by_year$accepted_name)), " of ", nrow(taxa_by_year), " names matched. ",
           sum(str_detect(taxa_by_year$check, "FRESHWATER")), " freshwater names flagged (check column), ",
           sum(!is.na(taxa_by_year$same_species_as)), " names share a species with another name (same_species_as)"),
    paste0("D. ", sum(taxa_by_year$level %in% c("phylum", "class", "order")),
           " names are only identified to phylum, class or order (e.g. Annelida sp.), leave these out of species-level analyses"),
    paste0("E. Low reads: no cutoff used yet (min_reads = ", min_reads, "). A 10-read cutoff would remove ",
           round(100 * mean(asv_long$reads <= 10), 1), "% of ASV detections (7.7% for 12S), since COI has ~8x fewer reads per sample"),
    "F. 2023 COI has no lab blanks (the 13 ENEG blanks are only in the 12S table), so no blank subtraction for 2023",
    "",
    "SHEETS",
    "Cleaning summary - what was kept/removed at each step, per year (last row = all years)",
    "Samples - one row per sample (year, station, date, coordinates, benthoscape, bank, number of taxa)",
    "Taxa by year - each taxon with phylum to genus and number of samples per year",
    "Taxon x sample - reads of each taxon in each sample",
    "All detections - one row per sample x taxon",
    "ASVs - one row per ASV (taxon, top BLAST hit, name_rule, tied hits, % match, samples, reads, sequence)",
    "ASV detections - one row per sample x ASV"
  )

  wb <- createWorkbook()
  header_style <- createStyle(textDecoration = "bold", fgFill = "#DDEBF7", border = "bottom")

  addWorksheet(wb, "README")
  writeData(wb, "README", readme)
  addStyle(wb, "README", createStyle(textDecoration = "bold", fontSize = 14), rows = 1, cols = 1)
  addStyle(wb, "README", createStyle(textDecoration = "bold"),
           rows = which(readme %in% c("CLEANING (same for every year)", "NOTES", "CHECKS DONE (verification steps)", "SHEETS")), cols = 1, gridExpand = TRUE)
  setColWidths(wb, "README", cols = 1, widths = 130)

  add_sheet <- function(name, data, freeze_cols = 1) {
    addWorksheet(wb, name)
    writeData(wb, name, data, headerStyle = header_style)
    freezePane(wb, name, firstActiveRow = 2, firstActiveCol = freeze_cols + 1)
    setColWidths(wb, name, cols = seq_len(ncol(data)), widths = "auto")
    long_text <- which(names(data) == "sequence")
    if (length(long_text) > 0) setColWidths(wb, name, cols = long_text, widths = 60)
  }

  add_sheet("Cleaning summary", cleaning_summary)
  add_sheet("Samples",          samples, freeze_cols = 2)
  add_sheet("Taxa by year",     taxa_by_year, freeze_cols = 1)
  add_sheet("Taxon x sample",   wide, freeze_cols = 7)
  add_sheet("All detections",   pooled_long, freeze_cols = 3)
  add_sheet("ASVs",             asv_info, freeze_cols = 3)
  add_sheet("ASV detections",   asv_long, freeze_cols = 3)

  saveWorkbook(wb, file.path(out_dir, "SAB_COI_pooled_2023-2025.xlsx"), overwrite = TRUE)
  cat("\nSaved:", file.path(out_dir, "SAB_COI_pooled_2023-2025.xlsx"), "\n")
}
