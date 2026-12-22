#check if the 2024 COI was BLASTed against an older GenBank than 2023 and 2025

#load libraries
library(tidyverse)
options(width = 200)

first_found <- function(...) { f <- c(...); f[file.exists(f)][1] }
blast_files <- c(
  `2023` = first_found("data/2023Perley/SAB/Leray/2023COIblast_5results.tsv",
                       "data/2023Perley/SAB/Leray/COIblast_5results.tsv"),
  `2024` = first_found("data/2024Perley/COI/COIblast_5results.tsv",
                       "data/2024Perley/COI/2024COIblast_5results.tsv"),
  `2025` = first_found("data/2025Perley/Leray/2025COIblast_5results.tsv",
                       "data/2025Perley/Leray/COIblast_5results.tsv"))
out_dir <- "output/COI"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

#accession = 4th field of column 2 (gi|...|gb|HQ919186.1|)
read_hits <- function(file, yr) {
  read.delim(file, header = FALSE, quote = "") %>%
    transmute(year = as.integer(yr), ASV = V1,
              accession = map_chr(str_split(V2, fixed("|")), ~ if (length(.x) >= 4) .x[4] else .x[1]),
              percentID = V3, hit_name = V6) %>%
    mutate(prefix = str_sub(accession, 1, 2),
           newer  = str_detect(prefix, "^P[P-Z]")) #entries added 2024-2025
}
hits <- bind_rows(imap(blast_files, read_hits))

#hits to newer GenBank entries
by_year <- hits %>%
  group_by(year) %>%
  summarise(sequences_BLASTed  = n_distinct(ASV),
            hits               = n(),
            hits_to_2024_2025_entries = sum(newer),
            percent_of_hits    = round(100 * mean(newer), 1),
            newest_prefixes    = paste(tail(sort(unique(prefix[str_detect(prefix, "^[O-P][A-Z]$") &
                                                                   !prefix %in% c("OU","OV","OW","OX","OY","OZ")])), 3),
                                       collapse = ", "),
            .groups = "drop")
cat("\n===== 1. Hits to GenBank entries added in 2024-2025 (prefixes PP-PZ) =====\n")
print(as.data.frame(by_year), row.names = FALSE)
write.csv(by_year, file.path(out_dir, "GenBank_check_by_year.csv"), row.names = FALSE)

p <- ggplot(by_year, aes(factor(year), percent_of_hits)) +
  geom_col(fill = "grey40", width = 0.6) +
  geom_text(aes(label = paste0(percent_of_hits, "%\n(", scales::comma(hits_to_2024_2025_entries),
                               " of ", scales::comma(hits), " hits)")), vjust = -0.3, size = 3.5) +
  scale_y_continuous(limits = c(0, max(by_year$percent_of_hits) * 1.35)) +
  labs(x = "COI BLAST file", y = "% of hits to GenBank entries added 2024-2025",
       title = "2024 COI was BLASTed against an older GenBank",
       subtitle = "BLAST hits to GenBank entries added in 2024-2025 (prefixes PP-PZ)") +
  theme_bw(base_size = 11)
ggsave(file.path(out_dir, "GenBank_check_newer_entries.png"), p, width = 6, height = 4.5, dpi = 200)

#newer entry matched better than any 2024 hit
best_2024 <- hits %>% filter(year == 2024) %>%
  group_by(ASV) %>% summarise(best_pid_2024 = max(percentID), .groups = "drop")
acc_2024  <- unique(hits$accession[hits$year == 2024])

newer_better <- hits %>%
  filter(year != 2024, newer) %>%
  inner_join(best_2024, by = "ASV") %>% #same sequence BLASTed in 2024 too
  filter(percentID > best_pid_2024) %>% #better than anything 2024 listed
  mutate(in_2024_results = accession %in% acc_2024) %>%
  arrange(ASV, desc(percentID))

cat("\n===== 2. Identical sequences =====\n")
cat("Sequences BLASTed in 2024 AND in 2023/2025:",
    n_distinct(intersect(hits$ASV[hits$year == 2024], hits$ASV[hits$year != 2024])), "\n")
cat("...where a 2024-2025 GenBank entry matched BETTER than every hit 2024 listed:",
    n_distinct(newer_better$ASV), "\n")
cat("...and that entry appears anywhere in the 2024 results:",
    n_distinct(newer_better$ASV[newer_better$in_2024_results]), "\n")
write.csv(newer_better, file.path(out_dir, "GenBank_check_newer_better.csv"), row.names = FALSE)

#same ASV, different name in 2024
asv_file <- file.path(out_dir, "SAB_COI_ASVs.csv")
if (file.exists(asv_file)) {
  asvs <- read.csv(asv_file)
  name_diff <- asvs %>%
    group_by(ASV) %>%
    filter(any(year == 2024), any(year != 2024), n_distinct(taxon_this_year) > 1) %>%
    summarise(name_2024        = paste(unique(taxon_this_year[year == 2024]), collapse = " / "),
              pid_2024         = paste(unique(round(percentID[year == 2024], 1)), collapse = " / "),
              name_2023_2025   = paste(unique(taxon_this_year[year != 2024]), collapse = " / "),
              pid_2023_2025    = paste(unique(round(percentID[year != 2024], 1)), collapse = " / "),
              name_used_in_v6  = first(taxon),
              samples_all_years = sum(n_samples),
              .groups = "drop") %>%
    arrange(desc(samples_all_years))

  pairs <- name_diff %>%
    group_by(name_2024, name_2023_2025, name_used_in_v6) %>%
    summarise(ASVs = n(), samples = sum(samples_all_years), .groups = "drop") %>%
    arrange(desc(samples))

  cat("\n===== 3. Identical sequences named differently in 2024 =====\n")
  cat(nrow(name_diff), "sequences;", nrow(pairs), "different name pairs\n\n")
  print(as.data.frame(pairs), row.names = FALSE, right = FALSE)
  write.csv(name_diff, file.path(out_dir, "GenBank_check_name_differences.csv"), row.names = FALSE)

  #one row per name pair (to share)
  unnamed <- function(x) str_detect(x, " sp\\.|^[A-Z][a-z]+ sp|environmental|Annelida|Hydrozoa")
  simple <- name_diff %>%
    mutate(p24 = map_dbl(str_split(pid_2024, " / "), ~ max(as.numeric(.x))),
           pnew = map_dbl(str_split(pid_2023_2025, " / "), ~ max(as.numeric(.x)))) %>%
    group_by(name_2024, name_2023_2025) %>%
    summarise(`% match 2024` = max(p24), `% match 2023/2025` = max(pnew),
              `Name we use now` = paste(unique(name_used_in_v6), collapse = " / "),
              Samples = sum(samples_all_years), .groups = "drop") %>%
    mutate(closer = `% match 2023/2025` > `% match 2024` + 0.05,
           u24 = unnamed(name_2024), unew = unnamed(name_2023_2025),
           `Why they differ` = case_when(
             closer & unew & !u24 ~ "Newer GenBank had a closer match, but it has no species name",
             closer                ~ "Newer GenBank had a closer match",
             !u24 & unew           ~ "Same match; newer GenBank entry has no species name (2024 name more specific)",
             u24 & !unew           ~ "Same match; newer GenBank entry has a species name",
             u24 & unew            ~ "Same match; both unnamed, just different labels",
             TRUE                  ~ "Same match, different species name (old vs new name, or two species tie)")) %>%
    select(-closer, -u24, -unew) %>%
    rename(`Name in 2024` = name_2024, `Name in 2023 and 2025` = name_2023_2025) %>%
    relocate(`% match 2024`, .after = `Name in 2024`) %>%
    arrange(desc(Samples))
  write.csv(simple, file.path(out_dir, "GenBank_check_name_differences_SIMPLE.csv"), row.names = FALSE)
  cat("\nSimple version (one row per name pair):", nrow(simple), "rows ->",
      file.path(out_dir, "GenBank_check_name_differences_SIMPLE.csv"), "\n")
  print(count(simple, `Why they differ`, wt = Samples, name = "samples"))
} else {
  cat("\n(Part 3 skipped: run pool_SAB_COI_v6.R first to make", asv_file, ")\n")
}

cat("\nSaved in", out_dir, ": GenBank_check_*.csv and GenBank_check_newer_entries.png\n")
