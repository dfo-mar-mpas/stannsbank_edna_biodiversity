#12S analysis for 2023-2026 (stations, presence/absence, bottom samples only)

#load libraries
library(tidyverse)
library(vegan)

while (sink.number() > 0) sink() #close any old results file
out_dir <- "output/12S"
sink(file.path(out_dir, "SAB_12S_analysis_results.txt"), split = TRUE) #also save printed output

#data: drop 2022 and the 2026 surface samples, apply the species fixes
fixes <- read.csv("data/taxonomy/SAB_12S_species_fixes_DRAFT_v2.csv") %>%
  select(species = species_original, suggested_action, species_new)

apply_fixes <- function(d) {
  d %>%
    left_join(fixes, by = "species") %>%
    filter(is.na(suggested_action) | suggested_action != "remove") %>% #new 2026 names are kept as they are
    mutate(taxon = if_else(suggested_action %in% c("swap", "genus", "family", "rename") &
                             !is.na(species_new) & species_new != "",
                           species_new, species))
}

pooled <- read.csv(file.path(out_dir, "SAB_12S_pooled_long.csv"))

#2022: supplementary species list only
supp22 <- pooled %>%
  filter(year == 2022) %>%
  apply_fixes() %>%
  group_by(taxon) %>%
  summarise(n_samples_2022 = n_distinct(sample), .groups = "drop") %>%
  arrange(desc(n_samples_2022))
write.csv(supp22, file.path(out_dir, "SAB_12S_2022_supplementary_species.csv"), row.names = FALSE)

long <- pooled %>%
  filter(year != 2022, layer == "Bottom") %>%
  apply_fixes() %>%
  group_by(year, sample, taxon) %>%
  summarise(reads = sum(reads), .groups = "drop")

#sample depths
m23 <- read.delim("data/2023/2023SAB_metadata.tsv", check.names = FALSE) %>%
  filter(!startsWith(`sample-id`, "#"))
g24 <- read.csv("data/2024/GOTeDNA_SAB_Sampling_2024_Metadata.csv", fileEncoding = "latin1") %>%
  filter(!is.na(eDNA_Tube), eDNA_Tube != "")
s25 <- read.csv("data/2025/eDNA_Sampling_2025.csv", fileEncoding = "latin1") %>%
  filter(startsWith(eDNATube, "PER25"))
s26 <- read.csv("data/2026/OSW_eDNA_Sampling_2026.csv", fileEncoding = "latin1") %>%
  filter(startsWith(filterTube, "SAB26"))

depths <- bind_rows(
  tibble(sample = m23$`sample-id`, depth = suppressWarnings(as.numeric(m23$depth))),
  tibble(sample = gsub("_", "-", g24$eDNA_Tube), depth = suppressWarnings(as.numeric(g24$sampleDepth))),
  tibble(sample = sprintf("AZMP2024-EDNA-%03d", 52:63), #STAB, AZMP fall 2024 sheet
         depth  = rep(c(405, 370, 150, 84, 65, 50), each = 2)),
  tibble(sample = s25$eDNATube, #2025: target depth, else sounding
         depth  = coalesce(suppressWarnings(as.numeric(s25$Target.Depth)),
                           suppressWarnings(as.numeric(s25$Sounding)))),
  tibble(sample = s26$filterTube, #2026: same as 2025
         depth  = coalesce(suppressWarnings(as.numeric(s26$Target.Depth)),
                           suppressWarnings(as.numeric(s26$Sounding))))) %>%
  distinct(sample, .keep_all = TRUE)

samples <- read.csv(file.path(out_dir, "SAB_12S_pooled_samples.csv")) %>%
  filter(year != 2022, layer == "Bottom") %>%
  left_join(depths, by = "sample")

#one row per station (within year)
stations <- samples %>%
  group_by(year, station) %>%
  summarise(benthoscape = first(benthoscape), bank = first(bank),
            depth = mean(depth, na.rm = TRUE), n_samples = n(), .groups = "drop") %>%
  mutate(depth = if_else(is.nan(depth), NA_real_, depth),
         site  = paste(year, station, sep = "_"))

#station x taxon presence/absence matrix
st_long <- long %>%
  left_join(samples %>% select(sample, station), by = "sample") %>%
  distinct(year, station, taxon) %>%
  mutate(site = paste(year, station, sep = "_"))

mat <- st_long %>%
  mutate(present = 1) %>%
  pivot_wider(id_cols = site, names_from = taxon, values_from = present, values_fill = 0) %>%
  column_to_rownames("site") %>%
  as.matrix()

info <- stations[match(rownames(mat), stations$site), ] %>%
  mutate(richness = rowSums(mat), year = factor(year))

cat("\n===== DATA (2023-2026, bottom samples, fixes applied) =====\n")
cat("Samples:", nrow(samples), "| Stations:", nrow(mat), "| Taxa:", ncol(mat),
    "| Stations with depth:", sum(!is.na(info$depth)), "\n")
cat("2022 supplementary list:", nrow(supp22), "taxa\n")

#sampling coverage: stations per benthoscape and year
coverage <- info %>%
  count(benthoscape, year) %>%
  pivot_wider(names_from = year, values_from = n, values_fill = 0) %>%
  mutate(total = rowSums(across(where(is.numeric)))) %>%
  arrange(desc(total))

cat("\n===== 1. STATIONS per benthoscape and year =====\n")
print(as.data.frame(coverage), row.names = FALSE)
write.csv(coverage, file.path(out_dir, "SAB_12S_coverage_stations.csv"), row.names = FALSE)

#richness per station
cat("\n===== 2. RICHNESS (species per station) =====\n")
print(info %>% group_by(year) %>%
        summarise(stations = n(), mean = round(mean(richness), 1),
                  min = min(richness), max = max(richness)))

#richness ~ depth + year + benthoscape (quasipoisson GLM, each term tested last)
rich_dat <- info %>% filter(benthoscape != "Not mapped", !is.na(depth))
rich_glm <- glm(richness ~ depth + year + benthoscape, family = quasipoisson, data = rich_dat)
cat("\nRichness ~ depth + year + benthoscape (mapped stations:", nrow(rich_dat), ")\n")
print(drop1(rich_glm, test = "F"))

p_rich <- ggplot(info, aes(x = benthoscape, y = richness, fill = year)) +
  geom_boxplot(outlier.size = 1) +
  coord_flip() +
  labs(title = "SAB 12S eDNA - fish species per station",
       x = NULL, y = "Species per station", fill = "Year") +
  theme_bw()
ggsave(file.path(out_dir, "SAB_12S_richness_benthoscape.png"), p_rich, width = 8, height = 6, dpi = 300)

write.csv(info, file.path(out_dir, "SAB_12S_station_richness.csv"), row.names = FALSE)

#species accumulation per year
set.seed(1)
sac <- lapply(split(seq_len(nrow(mat)), info$year), function(i)
  specaccum(mat[i, , drop = FALSE], method = "random", permutations = 200))

sac_df <- bind_rows(lapply(names(sac), function(y)
  tibble(year = y, stations = sac[[y]]$sites, species = sac[[y]]$richness, sd = sac[[y]]$sd)))

p_sac <- ggplot(sac_df, aes(stations, species, colour = year, fill = year)) +
  geom_ribbon(aes(ymin = species - sd, ymax = species + sd), alpha = 0.2, colour = NA) +
  geom_line(linewidth = 1) +
  labs(title = "SAB 12S eDNA - species accumulation by year",
       x = "Stations sampled", y = "Species detected", colour = "Year", fill = "Year") +
  theme_bw()
ggsave(file.path(out_dir, "SAB_12S_species_accumulation.png"), p_sac, width = 7, height = 5, dpi = 300)

cat("\n===== 3. SPECIES FOUND vs ESTIMATED (specpool) =====\n")
print(specpool(mat, pool = info$year))
cat("All years together:\n")
print(specpool(mat))

#NMDS (Jaccard, presence/absence)
set.seed(1)
dist_all <- vegdist(mat, method = "jaccard", binary = TRUE)
stress_k <- sapply(2:6, function(k) metaMDS(dist_all, k = k, trymax = 30, trace = 0)$stress)
best_k   <- if (any(stress_k < 0.1)) (2:6)[which(stress_k < 0.1)[1]] else 6
nmds     <- metaMDS(dist_all, k = best_k, trymax = 100, trace = 0)

cat("\n===== 4. NMDS =====\n")
print(tibble(k = 2:6, stress = round(stress_k, 3)))
cat("Used k =", best_k, "| stress =", round(nmds$stress, 3), "\n")

pts <- as.data.frame(scores(nmds, display = "sites")) %>% bind_cols(info)
sub <- paste0("Jaccard, presence/absence. k = ", best_k, ", stress = ", round(nmds$stress, 3))

p_hab <- ggplot(pts, aes(NMDS1, NMDS2, colour = benthoscape, shape = year)) +
  geom_point(size = 2.5) +
  labs(title = "SAB 12S eDNA (fish), 2023-2026 - stations by benthoscape", subtitle = sub,
       colour = "Benthoscape", shape = "Year") +
  theme_bw()
ggsave(file.path(out_dir, "SAB_12S_NMDS_benthoscape.png"), p_hab, width = 9, height = 6, dpi = 300)

p_depth <- ggplot(pts, aes(NMDS1, NMDS2, colour = depth, shape = year)) +
  geom_point(size = 2.5) +
  scale_colour_viridis_c(direction = -1) +
  labs(title = "SAB 12S eDNA (fish), 2023-2026 - stations by depth", subtitle = sub,
       colour = "Depth (m)", shape = "Year") +
  theme_bw()
ggsave(file.path(out_dir, "SAB_12S_NMDS_depth.png"), p_depth, width = 8, height = 6, dpi = 300)

#PERMANOVA and PERMDISP (mapped stations with a depth)
ok      <- info$benthoscape != "Not mapped" & !is.na(info$depth)
dist_ok <- vegdist(mat[ok, ], method = "jaccard", binary = TRUE)
dat_ok  <- info[ok, ]

cat("\n===== 5. PERMANOVA (mapped stations:", sum(ok), ") =====\n")
cat("\nEach term after the others (by = 'margin'):\n")
set.seed(1)
print(adonis2(dist_ok ~ depth + year + benthoscape, data = dat_ok,
              by = "margin", permutations = 999))

cat("\nBenthoscape on its own (part of this may be depth, since they overlap):\n")
set.seed(1)
print(adonis2(dist_ok ~ benthoscape, data = dat_ok, permutations = 999))

cat("\nPERMDISP - do benthoscapes differ in spread?\n")
set.seed(1)
print(anova(betadisper(dist_ok, dat_ok$benthoscape)))

#species shared between years
cat("\n===== 6. SPECIES BY THE YEARS THEY WERE FOUND IN =====\n")
print(st_long %>%
        distinct(year, taxon) %>%
        group_by(taxon) %>%
        summarise(years = paste(sort(unique(year)), collapse = " + "), .groups = "drop") %>%
        count(years, name = "species") %>%
        arrange(desc(species)))

sink()
cat("\nSaved: 4 figures, 3 tables and SAB_12S_analysis_results.txt\n")
