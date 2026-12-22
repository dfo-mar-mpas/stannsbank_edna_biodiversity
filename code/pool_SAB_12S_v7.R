#pool the SAB 12S (MiFish) eDNA data for 2022-2026

#load libraries
library(tidyverse)
library(readxl)

#settings
min_reads <- 9 #drop ASVs with <10 reads in a replicate (Nick, Dec 21)

#2026 BLAST calls bony fishes "ray-finned fishes"
fish_groups <- c("bony fishes", "ray-finned fishes", "whales & dolphins", "sharks & rays", "chimaeras")

#sample information for all years

#station, date and coordinates for every SAB sample
coords <- read.csv("data/SAB_eDNA_AllSamplesCoordinates_2022-2026.csv") %>%
  filter(!is.na(materialSampleID)) %>%
  mutate(sample = case_when(
    #2024 names in this file use "_" instead of "-"
    str_detect(materialSampleID, "^SAB24_EDNA_") ~ str_replace_all(materialSampleID, "_", "-"),
    #STAB: SAB24_AZMP_01-12 = AZMP2024-EDNA-052-063
    str_detect(materialSampleID, "^SAB24_AZMP_") ~
      sprintf("AZMP2024-EDNA-%03d", 51 + as.integer(str_extract(materialSampleID, "\\d+$"))),
    TRUE ~ materialSampleID)) %>%
  #year from the sample name
  mutate(year = case_when(str_detect(sample, "^Sample-")          ~ 2022,
                          str_detect(sample, "^2023")             ~ 2023,
                          str_detect(sample, "^SAB24|^AZMP2024")  ~ 2024,
                          str_detect(sample, "^PER25")            ~ 2025,
                          str_detect(sample, "^SAB26")            ~ 2026)) %>%
  transmute(sample, year, station = samplingStation, date = eventDate)
#(coordinates come from the habitat file; 2023 lat/lon are merged in this one)

#2022 metadata: bottom, surface or blank
meta22 <- read.delim("data/2022/2022-sample-metadata_SABonly.tsv", check.names = FALSE) %>%
  filter(!startsWith(`sample-id`, "#")) %>%
  transmute(sample = `sample-id`, layer = surface)
#"BLANK" = field blank, "Blank" = extraction/PCR blanks (Sample-80 to 83)

#2026 sampling sheet: some casts were at 2 m (surface)
meta26 <- read.csv("data/2026/OSW_eDNA_Sampling_2026.csv", fileEncoding = "latin1") %>%
  filter(startsWith(filterTube, "SAB26"), Station != "BLANK") %>%
  transmute(sample = filterTube,
            layer = if_else(suppressWarnings(as.numeric(Target.Depth)) <= 5, "Surface", "Bottom", "Bottom"))

#coordinates, benthoscape class and bank for each station (from sab_benthoscape.R)
habitat <- read.csv("output/sab_edna_meta_processed.csv") %>%
  transmute(year, station = samplingStation, lat, lon, benthoscape = class, bank) %>%
  distinct(year, station, .keep_all = TRUE) %>%
  mutate(benthoscape = if_else(is.na(benthoscape) | benthoscape == "NA", "Not mapped", benthoscape),
         bank  = if_else(is.na(bank)  | bank  == "NA", NA_character_, bank))

#field blanks (SAB24-EDNA-030 is a field blank in the 2024 GOTeDNA metadata)
field_blanks <- c(coords$sample[coords$station == "BLANK"],
                  meta22$sample[meta22$layer == "BLANK"],
                  "SAB24-EDNA-030")

#Wilderlab pod filters on the 2024 drift camera (different method)
wilderlab <- sprintf("SAB24-EDNA-%03d", 96:112)

#helpers
#(some QIIME2 tables start with a "# Constructed from biom file" line,
#the 2026 one is comma separated)
read_asv_table <- function(file) {
  first <- readLines(file, n = 1)
  skip  <- if (startsWith(first, "# Constructed")) 1 else 0
  sep   <- if (grepl("\t", readLines(file, n = skip + 1)[skip + 1])) "\t" else ","
  tab   <- read.delim(file, skip = skip, sep = sep, check.names = FALSE)
  names(tab)[1] <- "ASV"
  tab
}

#fasta -> named vector of sequences
read_fasta <- function(file) {
  lines <- readLines(file)
  hdr   <- which(startsWith(lines, ">"))
  ends  <- c(hdr[-1] - 1, length(lines))
  seqs  <- mapply(function(a, b) paste(lines[a:b], collapse = ""), hdr + 1, ends)
  setNames(toupper(seqs), sub("^>(\\S+).*", "\\1", lines[hdr]))
}

#cleaning (same for every year)
process_year <- function(yr, asv_file, blast_file, fasta_file, lab_blanks) {

  asv   <- read_asv_table(asv_file)
  blast <- read.delim(blast_file, header = FALSE, quote = "") %>%
    distinct(V1, .keep_all = TRUE) %>% #top hit only
    transmute(ASV = V1, percentID = V3, species = V6, group = V7, commonname = V8)

  #samples in this run
  run_samples  <- setdiff(names(asv)[-1], lab_blanks)
  sab_in_run   <- intersect(coords$sample[coords$year == yr], run_samples)
  field_in_run <- intersect(field_blanks, sab_in_run)
  other_in_run <- intersect(wilderlab, sab_in_run)
  kept         <- setdiff(sab_in_run, c(field_in_run, other_in_run))
  cat(yr, ": ", length(kept), " SAB samples kept\n", sep = "")
  if (length(kept) == 0)
    stop("No ", yr, " samples matched data/SAB_eDNA_AllSamplesCoordinates_2022-2026.csv.")

  #blank subtraction (He et al. 2022)
  blank_max <- apply(asv[, lab_blanks, drop = FALSE], 1, max)
  reads     <- pmax(as.matrix(asv[, kept]) - blank_max, 0)
  low_reads <- reads > 0 & reads <= min_reads
  reads[low_reads] <- 0 #low-read filter

  #good fish matches
  taxa <- tibble(ASV = asv$ASV) %>% left_join(blast, by = "ASV")
  good <- !is.na(taxa$percentID) & taxa$percentID > 97.9 & taxa$group %in% fish_groups

  #sample x ASV
  asv_long <- as_tibble(reads[good, , drop = FALSE]) %>%
    mutate(ASV = asv$ASV[good]) %>%
    pivot_longer(-ASV, names_to = "sample", values_to = "reads") %>%
    filter(reads > 0) %>%
    left_join(blast, by = "ASV") %>%
    mutate(year = yr, .before = 1)

  #one row per ASV
  seqs <- read_fasta(fasta_file)
  asv_info <- asv_long %>%
    group_by(year, ASV, species, commonname, percentID) %>%
    summarise(n_samples = n(), total_reads = sum(reads), .groups = "drop") %>%
    mutate(sequence = unname(seqs[ASV]), length = nchar(sequence))

  #sample x species (ASVs summed)
  long <- asv_long %>%
    group_by(year, sample, species) %>%
    summarise(commonname = first(commonname), reads = sum(reads),
              n_ASVs = n(), .groups = "drop")

  summary <- tibble(
    year                        = yr,
    samples_in_run              = length(run_samples),
    removed_not_SAB             = length(run_samples) - length(sab_in_run),
    removed_field_blanks        = length(field_in_run),
    removed_wilderlab           = length(other_in_run),
    SAB_samples_kept            = length(kept),
    lab_blanks_used             = length(lab_blanks),
    ASVs_in_run                 = nrow(asv),
    fish_ASVs_over_97.9         = sum(good),
    min_reads                   = min_reads,
    low_read_detections_removed = sum(low_reads[good, ]),
    fish_ASVs_left_after_blanks = sum(good & rowSums(reads) > 0),
    species                     = n_distinct(long$species),
    detections                  = nrow(long),
    fish_reads_kept             = sum(long$reads))

  list(long = long, kept = kept, summary = summary,
       asv_long = asv_long %>% select(year, sample, ASV, species, percentID, reads),
       asv_info = asv_info)
}

#run each year
eneg <- function(file) grep("ENEG", names(read_asv_table(file)), value = TRUE)

f22 <- "data/2022/MiFishU/SAB2022_12S_feature_table_export.tsv"
f23 <- "data/2023/MiFishU/SAB2023_12S_feature_table_export.tsv"
f24 <- "data/2024/12S/denoised/SAB2024_12S_feature_table_export.tsv"
f25 <- "data/2025/12S/ShorterTruncation/SAB2025_12S_feature_table_export.tsv"
f26 <- "data/2026/12S/SABOSW2026_12S_feature_table_export.tsv"

r22 <- process_year(2022, f22, "data/2022/MiFishU/12Sblast_1results.tsv",
                    "data/2022/MiFishU/dna-sequences.fasta",
                    lab_blanks = meta22$sample[meta22$layer == "Blank"])
r23 <- process_year(2023, f23, "data/2023/MiFishU/12Sblast_results.tsv",
                    "data/2023/MiFishU/dna-sequences.fasta",
                    lab_blanks = eneg(f23))
r24 <- process_year(2024, f24, "data/2024/12S/denoised/12Sblast_1results.tsv",
                    "data/2024/12S/denoised/dna-sequences.fasta",
                    lab_blanks = eneg(f24))
r25 <- process_year(2025, f25, "data/2025/12S/ShorterTruncation/12Sblast_results.tsv",
                    "data/2025/12S/ShorterTruncation/dna-sequences.fasta",
                    lab_blanks = eneg(f25))
r26 <- process_year(2026, f26, "data/2026/12S/12Sblast_5results.tsv",
                    "data/2026/12S/dna-sequences.fasta",
                    lab_blanks = eneg(f26))

all_years <- list(r22, r23, r24, r25, r26)

#combine years

#one row per sample
samples <- tibble(year   = rep(c(2022, 2023, 2024, 2025, 2026), sapply(all_years, function(r) length(r$kept))),
                  sample = unlist(lapply(all_years, function(r) r$kept))) %>%
  left_join(coords, by = c("sample", "year")) %>%
  left_join(bind_rows(meta22 %>% filter(layer %in% c("Bottom", "Surface")), meta26), by = "sample") %>%
  mutate(layer = if_else(is.na(layer), "Bottom", layer)) %>%
  left_join(habitat, by = c("year", "station")) %>%
  mutate(benthoscape = if_else(is.na(benthoscape), "Not mapped", benthoscape))

pooled_long <- bind_rows(lapply(all_years, function(r) r$long)) %>%
  left_join(samples %>% select(sample, station, layer, benthoscape, bank), by = "sample")

samples <- samples %>%
  left_join(pooled_long %>% count(sample, name = "n_species"), by = "sample") %>%
  mutate(n_species = replace_na(n_species, 0))

#number of samples per species and year
species_by_year <- pooled_long %>%
  count(species, year) %>%
  arrange(year) %>%
  pivot_wider(names_from = year, values_from = n, values_fill = 0, names_prefix = "n_samples_") %>%
  left_join(pooled_long %>% distinct(species, .keep_all = TRUE) %>% select(species, commonname),
            by = "species") %>%
  relocate(commonname, .after = species) %>%
  mutate(n_samples_total = rowSums(across(starts_with("n_samples_"))),
         n_years = rowSums(across(starts_with("n_samples_20")) > 0))

#WoRMS taxonomy (Tim's match, Nov 17)
worms <- read_excel("data/taxonomy/12s_species_matched.xls")
names(worms)[1] <- "species" #names sent to WoRMS
worms <- worms %>%
  transmute(species, worms_match = `Match type`, AphiaID = AphiaID_accepted,
            worms_accepted_name = ScientificName_accepted,
            phylum = Phylum, class = Class, order = Order, family = Family) %>%
  #unmatched names get taxonomy from the same genus
  mutate(genus_name = word(species, 1)) %>%
  group_by(genus_name) %>%
  fill(phylum, class, order, family, .direction = "downup") %>%
  ungroup() %>%
  select(-genus_name) %>%
  #two more filled by hand
  rows_update(tribble(
    ~species,                           ~phylum,    ~class,      ~order,          ~family,
    "Paralepididae sp.",                "Chordata", "Teleostei", "Aulopiformes",  "Paralepididae",
    "Salvelinus leucomaenis japonicus", "Chordata", "Teleostei", "Salmoniformes", "Salmonidae"),
    by = "species")

#species-fix table (draft) - shown, not applied
fixes <- read.csv("data/taxonomy/SAB_12S_species_fixes_DRAFT_v2.csv")

species_by_year <- species_by_year %>%
  left_join(worms %>% select(species, class, order, family, worms_accepted_name), by = "species") %>%
  left_join(fixes %>% select(species = species_original, suggested_action, species_new, reason),
            by = "species") %>%
  relocate(class, order, family, .after = commonname) %>%
  arrange(class, order, family, species)

pooled_long <- pooled_long %>%
  left_join(worms %>% select(species, class, order, family), by = "species")

#ASV-level data (compare ASVs within a year only)
asv_info <- bind_rows(lapply(all_years, function(r) r$asv_info)) %>%
  left_join(worms %>% select(species, order, family), by = "species") %>%
  relocate(order, family, .after = commonname) %>%
  arrange(year, order, family, species, desc(total_reads))
asv_long <- bind_rows(lapply(all_years, function(r) r$asv_long))

cleaning_summary <- bind_rows(lapply(all_years, function(r) r$summary))
cleaning_summary <- bind_rows(cleaning_summary,
  tibble(year = NA, SAB_samples_kept = nrow(samples),
         species = n_distinct(pooled_long$species),
         detections = nrow(pooled_long),
         fish_reads_kept = sum(pooled_long$reads))) #last row = all years

#print and save
cat("\n===== Cleaning summary (last row = all years pooled) =====\n")
print(as.data.frame(cleaning_summary), row.names = FALSE)

cat("\n===== Samples per year and layer =====\n")
print(count(samples, year, layer))

cat("\n===== STATIONS per benthoscape and year (compare with proposal Table 1) =====\n")
print(samples %>% distinct(year, station, benthoscape) %>% count(benthoscape, year) %>%
        pivot_wider(names_from = year, values_from = n, values_fill = 0))

cat("\n===== Species in all five years:", sum(species_by_year$n_years == 5),
    "| in only one year:", sum(species_by_year$n_years == 1), "=====\n")

cat("\nSpecies with no entry in the species-fix table (should be none):\n")
print(species_by_year %>% filter(is.na(suggested_action)) %>% pull(species))

cat("\nSpecies with no taxonomy (not in the WoRMS match, most are new in 2026):\n")
print(species_by_year %>% filter(is.na(class)) %>% pull(species))

cat("\nASVs kept per year:\n")
print(count(asv_info, year))

#save the outputs
out_dir <- "output/12S"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(pooled_long,      file.path(out_dir, "SAB_12S_pooled_long.csv"),      row.names = FALSE)
write.csv(samples,          file.path(out_dir, "SAB_12S_pooled_samples.csv"),   row.names = FALSE)
write.csv(species_by_year,  file.path(out_dir, "SAB_12S_species_by_year.csv"),  row.names = FALSE)
write.csv(cleaning_summary, file.path(out_dir, "SAB_12S_cleaning_summary.csv"), row.names = FALSE)
write.csv(asv_info,         file.path(out_dir, "SAB_12S_ASVs.csv"),             row.names = FALSE)
write.csv(asv_long,         file.path(out_dir, "SAB_12S_ASV_long.csv"),         row.names = FALSE)

#Excel file
library(openxlsx)

#species x sample table (samples with no fish kept as 0 columns)
sample_order <- samples$sample[order(samples$year, str_rank(samples$sample, numeric = TRUE))] #natural sort
wide <- pooled_long %>%
  select(species, sample, reads) %>%
  pivot_wider(names_from = sample, values_from = reads, values_fill = 0)
wide[setdiff(sample_order, names(wide))] <- 0
wide <- wide %>%
  left_join(species_by_year %>% select(species, commonname), by = "species") %>%
  select(species, commonname, all_of(sample_order)) %>%
  arrange(species)

readme <- c(
  "SAB 12S eDNA: all years pooled (2022-2026)",
  paste("Made", format(Sys.Date()), "with pool_SAB_12S_v7.R"),
  "",
  "CLEANING (same for every year)",
  "1. St. Anns Bank samples only; other projects in the same sequencing runs removed",
  "2. Field blanks removed, plus the 2024 Wilderlab pod filters (SAB24-EDNA-096 to 112)",
  "3. Blank subtraction (He et al. 2022): the highest lab-blank read count for each ASV is subtracted from every sample",
  paste0("4. ASVs with fewer than ", min_reads + 1, " reads in a replicate removed (after blank subtraction)"),
  "5. Top BLAST hit per ASV only; > 97.9 % match to bony fishes (2026: ray-finned fishes), whales & dolphins, sharks & rays or chimaeras",
  "6. ASVs with the same species name added together; years are pooled by species, not ASV (each run was cut to a different length)",
  "7. 2025 uses the ShorterTruncation version (see check_SAB2025_12S_truncation.R)",
  "",
  "NOTES",
  "- Species names are the BLAST names as they are. The suggested fixes (sheet 'Species name fixes') are NOT applied yet",
  "- Taxonomy (class, order, family) from WoRMS (Tim's match, Nov 17); 3 names WoRMS could not match were filled from the same genus or by hand. New 2026 species are not in this match yet",
  "- ASVs are kept in the sheets 'ASVs' and 'ASV detections'. Compare ASVs only WITHIN a year: each sequencing run was processed and cut differently",
  "- 2022 and 2026 have surface and bottom samples (column 'layer' in 'Samples'; 2026 surface = 2 m casts); 2023-2025 samples are near-bottom",
  "- Sample names show the year: Sample-x = 2022, 2023SAB/2023SCATARIE = 2023, SAB24/AZMP2024 = 2024, PER25 = 2025, SAB26 = 2026",
  "",
  "SHEETS",
  "Cleaning summary - samples and ASVs kept/removed at each step, per year (last row = all years)",
  "Samples - one row per sample: year, station, date, coordinates, layer, benthoscape, bank, number of species",
  "Species by year - each species with class/order/family and the number of samples it was found in per year, grouped systematically",
  "Species name fixes - DRAFT suggested fix for every name (keep, rename, swap, genus, family, remove, check) with the reason",
  "Species x sample - reads of each species in every sample, after cleaning",
  "All detections - one row per sample x species",
  "ASVs - one row per ASV: year, species, % match, number of samples, reads, DNA sequence",
  "ASV detections - one row per sample x ASV"
)

wb <- createWorkbook()
header_style <- createStyle(textDecoration = "bold", fgFill = "#DDEBF7", border = "bottom")

addWorksheet(wb, "README")
writeData(wb, "README", readme)
addStyle(wb, "README", createStyle(textDecoration = "bold", fontSize = 14), rows = 1, cols = 1)
addStyle(wb, "README", createStyle(textDecoration = "bold"),
         rows = which(readme %in% c("CLEANING (same for every year)", "NOTES", "SHEETS")), cols = 1, gridExpand = TRUE)
setColWidths(wb, "README", cols = 1, widths = 130)

add_sheet <- function(name, data, freeze_cols = 1) {
  addWorksheet(wb, name)
  writeData(wb, name, data, headerStyle = header_style)
  freezePane(wb, name, firstActiveRow = 2, firstActiveCol = freeze_cols + 1)
  setColWidths(wb, name, cols = seq_len(ncol(data)), widths = "auto")
  long_text <- which(names(data) %in% c("sequence", "reason")) #don't let these get too wide
  if (length(long_text) > 0) setColWidths(wb, name, cols = long_text, widths = 60)
}

#sort like 'Species by year'
wide <- wide %>%
  left_join(species_by_year %>% select(species, class, order, family), by = "species") %>%
  relocate(class, order, family, .after = commonname) %>%
  arrange(class, order, family, species)

add_sheet("Cleaning summary",   cleaning_summary)
add_sheet("Samples",            samples, freeze_cols = 2)
add_sheet("Species by year",    species_by_year, freeze_cols = 2)
add_sheet("Species name fixes", fixes, freeze_cols = 2)
add_sheet("Species x sample",   wide, freeze_cols = 2)
add_sheet("All detections",     pooled_long, freeze_cols = 3)
add_sheet("ASVs",               asv_info, freeze_cols = 3)
add_sheet("ASV detections",     asv_long, freeze_cols = 3)

saveWorkbook(wb, file.path(out_dir, "SAB_12S_pooled_2022-2026.xlsx"), overwrite = TRUE)
cat("\nSaved:", file.path(out_dir, "SAB_12S_pooled_2022-2026.xlsx"), "\n")
