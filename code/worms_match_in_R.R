#match the new COI names to WoRMS (round 3, after pool_SAB_COI_v8.R)

#load libraries
library(tidyverse)

names_file <- "output/COI/SAB_COI_names_for_WoRMS_round3.txt"
out_file   <- "data/WoRMS/round3_from_R_matched.xlsx"

to_match <- readLines(names_file, warn = FALSE)[-1] #skip header
to_match <- trimws(to_match[trimws(to_match) != ""])
cat(length(to_match), "names to match\n")

options(timeout = 20)
have_jsonlite <- suppressWarnings(requireNamespace("jsonlite", quietly = TRUE))
cat("Reading WoRMS answers with:", if (have_jsonlite) "jsonlite\n" else "stand-in reader (jsonlite blocked)\n")

#helpers
get_page <- function(u) {
  con <- url(u, encoding = "UTF-8")
  on.exit(close(con))
  paste(readLines(con, warn = FALSE), collapse = "")
}

#backup JSON parser in case jsonlite is blocked too
read_records_simple <- function(txt) {
  blocks <- regmatches(txt, gregexpr("\\{[^{}]*\\}", txt))[[1]]
  bind_rows(lapply(blocks, function(b) {
    kv   <- regmatches(b, gregexpr('"[^"]+":(null|true|false|-?[0-9.eE+-]+|"(\\\\.|[^"\\\\])*")', b))[[1]]
    keys <- sub('^"([^"]+)":.*$', "\\1", kv)
    vals <- sub('^"[^"]+":', "", kv)
    vals <- ifelse(vals == "null", NA, stringi::stri_unescape_unicode(gsub('^"|"$', "", vals)))
    as_tibble(as.list(setNames(vals, keys)))
  }))
}

read_records <- function(txt) {
  if (nchar(txt) == 0) return(tibble()) #empty = no match
  if (have_jsonlite) {
    x <- jsonlite::fromJSON(txt)
    if (!is.data.frame(x) && length(x) > 0) x <- x[[1]]
    if (NROW(x) == 0) return(tibble())
    as_tibble(x) %>% mutate(across(everything(), as.character))
  } else {
    read_records_simple(txt)
  }
}

#match
match_one <- function(nm) {
  u <- paste0("https://www.marinespecies.org/rest/AphiaRecordsByName/",
              URLencode(nm, reserved = TRUE), "?like=false&marine_only=false")
  Sys.sleep(0.5)
  res <- tryCatch(read_records(get_page(u)), error = function(e) e)
  if (inherits(res, "error"))
    return(tibble(input = nm, match_type = "ERROR", error = conditionMessage(res)))
  if (nrow(res) == 0) return(tibble(input = nm, match_type = "no match"))
  if (!"match_type" %in% names(res)) res$match_type <- "exact"
  res <- res %>% filter(kingdom == "Animalia")
  if (nrow(res) == 0) return(tibble(input = nm, match_type = "no match in Animalia"))
  n_found <- nrow(res)
  res <- res %>% arrange(status != "accepted") %>% slice(1) #accepted first
  res %>% mutate(input = nm,
                 match_type = if (n_found > 1) paste0(match_type, " (", n_found, " records, accepted one kept)") else match_type)
}

matched <- tibble()
for (nm in to_match) {
  r <- match_one(nm)
  cat(sprintf("  %-28s %s\n", nm, r$match_type[1]))
  matched <- bind_rows(matched, r)
  if (nrow(matched) >= 3 && all(tail(matched$match_type, 3) == "ERROR")) #WoRMS probably down
    stop("3 lookups in a row failed. Last error:\n  ", r$error,
         "\n(If it says timeout or can't connect, WoRMS is down - try again later.)")
}

#errors
if (!"error" %in% names(matched)) matched$error <- NA_character_
n_err <- sum(matched$match_type == "ERROR")
if (n_err == length(to_match))
  stop("Every lookup failed. First error:\n  ", matched$error[1],
       "\n(If it says it can't connect or timed out, WoRMS is down - try again later.)")
if (n_err > 0) cat("\n", n_err, "lookups failed - run the script again later for those\n")

#save (same columns as the web tool)
cols <- c("AphiaID", "status", "scientificname", "authority", "valid_AphiaID", "valid_name",
          "valid_authority", "kingdom", "phylum", "class", "order", "family", "genus",
          "isMarine", "isBrackish", "isFreshwater", "isTerrestrial")
for (cc in setdiff(cols, names(matched))) matched[[cc]] <- NA

out <- matched %>%
  filter(match_type != "ERROR") %>%
  transmute(ScientificName_input = input, AphiaID, `Match type` = match_type,
            `Taxon status` = status, ScientificName = scientificname, Authority = authority,
            AphiaID_accepted = valid_AphiaID, ScientificName_accepted = valid_name,
            Authority_accepted = valid_authority,
            Kingdom = kingdom, Phylum = phylum, Class = class, Order = order,
            Family = family, Genus = genus,
            isMarine, isBrackish, isFresh = isFreshwater, isTerrestrial) %>%
  type_convert(col_types = cols())

dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
openxlsx::write.xlsx(out, out_file)

cat("\nSaved", out_file, "\n")
print(count(out, `Match type`))
cat("\nNow run pool_SAB_COI_v7.R again.\n")
