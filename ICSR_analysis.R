# ==============================================================================
# ICSR Disproportionality Analysis Pipeline (ROR & ROR05)
# ==============================================================================
library(tidyverse)

# Load your ICSR data frame `df` before running this pipeline, e.g.:
# df <- read_csv("data/synthetic_icsr.csv")

# ------------------------------------------------------------------------------
# 1. Primary normalization and integration of suspected drug names
#    (Update `ref_mapping` as needed for your dataset/dictionary)
# ------------------------------------------------------------------------------
ref_mapping <- tribble(
  ~drug_norm,        ~suspect_drug_clean,
  "acetaminophen",   "acetaminophen",
  "paracetamol",     "acetaminophen",
  "tylenol",         "acetaminophen",
  "advil",           "ibuprofen",
  "ibuprofen",       "ibuprofen",
  "amoxicillin",     "amoxicillin",
  "amoxil",          "amoxicillin",
  "apixaban",        "apixaban",
  "eliquis",         "apixaban",
  "atorvastatin",    "atorvastatin",
  "lipitor",         "atorvastatin",
  "drug x mab",      "drugx mab",
  "drugx mab",       "drugx mab",
  "glucophage",      "metformin",
  "metformin",       "metformin",
  "levaquin",        "levofloxacin",
  "levofloxacin",    "levofloxacin",
  "lisinopril",      "lisinopril",
  "zestril",         "lisinopril",
  "omeprazole",      "omeprazole",
  "prilosec",        "omeprazole",
  "sertraline",      "sertraline",
  "zoloft",          "sertraline",
  "tramadol",        "tramadol",
  "ultram",          "tramadol",
  "xalimab",         "xalimab"
)

df_step1 <- df |>
  mutate(
    drug_norm = suspect_drug |>
      as.character() |>
      str_to_lower() |>
      str_replace_all("[-_/]+", " ") |>
      str_remove_all("\\b(hcl|hydrochloride|sodium|potassium|calcium|magnesium|mesylate|besylate|maleate|tartrate|sulfate|trihydrate|monohydrate|dihydrate)\\b") |> # Remove common salt forms
      str_squish() |>
      # Convert empty strings and placeholder words into NA
      na_if("") |>
      na_if("na") |>
      na_if("n/a") |>
      na_if("null") |>
      na_if("unknown")
  ) |>
  left_join(ref_mapping, by = "drug_norm") |>
  mutate(
    suspect_drug_clean = coalesce(suspect_drug_clean, drug_norm)
  )

# ------------------------------------------------------------------------------
# 2. Date standardization
# ------------------------------------------------------------------------------
clean_icsr_date <- function(x) {
  x_chr <- trimws(as.character(x))
  x_chr[x_chr %in% c("", "NA", "na", "N/A", "n/a", "NULL", "null")] <- NA_character_
  
  parsed <- suppressWarnings(
    lubridate::parse_date_time(
      x_chr,
      orders = c("Ymd", "ymd", "dmy", "mdy", "d-b-Y", "d/b/Y"),
      locale = "C"
    )
  )
  
  # Report any non-NA strings that still couldn't be parsed
  failed <- unique(x_chr[!is.na(x_chr) & is.na(parsed)])
  if (length(failed) > 0) {
    message("Unparsed date values: ", paste(head(failed, 15), collapse = ", "))
  }
  
  as.Date(parsed)
}

df_step2 <- df_step1 |>
  mutate(
    receive_date = clean_icsr_date(receive_date),
    event_onset_date = clean_icsr_date(event_onset_date),
    drug_start_date = clean_icsr_date(drug_start_date),
    drug_stop_date = clean_icsr_date(drug_stop_date)
  )

# ------------------------------------------------------------------------------
# 3. Deduplication & reaction cleaning
# ------------------------------------------------------------------------------
# Keep the highest version for each case_id
df_dedup_case <- df_step2 |>
  arrange(case_id, desc(version)) |>
  distinct(case_id, .keep_all = TRUE)

# Clean reaction_pt, drop rows missing drug or reaction, and remove content duplicates
df_clean_ready <- df_dedup_case |>
  mutate(
    reaction_clean = reaction_pt |>
      as.character() |>
      str_to_lower() |>
      str_squish() |>
      na_if("") |>
      na_if("na") |>
      na_if("n/a")
  ) |>
  filter(!is.na(suspect_drug_clean), !is.na(reaction_clean)) |>
  distinct(
    country, patient_age, patient_sex,
    suspect_drug_clean, reaction_clean, event_onset_date,
    .keep_all = TRUE
  )

# ------------------------------------------------------------------------------
# 4. Disproportionality analysis: ROR & ROR05 (with Haldane-Anscombe adjustment)
# ------------------------------------------------------------------------------
total_n <- nrow(df_clean_ready)

drug_totals <- df_clean_ready |>
  count(suspect_drug_clean, name = "n_drug")

reaction_totals <- df_clean_ready |>
  count(reaction_clean, name = "n_reaction")

ror_results <- df_clean_ready |>
  count(suspect_drug_clean, reaction_clean, name = "a") |>
  left_join(drug_totals, by = "suspect_drug_clean") |>
  left_join(reaction_totals, by = "reaction_clean") |>
  mutate(
    b = n_drug - a,
    c = n_reaction - a,
    d = total_n - (a + b + c),
    a_adj = ifelse(b == 0 | c == 0 | d == 0, a + 0.5, a),
    b_adj = ifelse(b == 0 | c == 0 | d == 0, b + 0.5, b),
    c_adj = ifelse(b == 0 | c == 0 | d == 0, c + 0.5, c),
    d_adj = ifelse(b == 0 | c == 0 | d == 0, d + 0.5, d),
    ROR = (a_adj * d_adj) / (b_adj * c_adj),
    se_log_ror = sqrt(1 / a_adj + 1 / b_adj + 1 / c_adj + 1 / d_adj),
    ROR05 = exp(log(ROR) - 1.96 * se_log_ror),
    ROR95 = exp(log(ROR) + 1.96 * se_log_ror),
    signal = (a >= 3 & ROR05 > 1)
  ) |>
  select(suspect_drug_clean, reaction_clean, a, b, c, d, ROR, ROR05, ROR95, signal) |>
  arrange(desc(signal), desc(ROR05))

print(ror_results)
