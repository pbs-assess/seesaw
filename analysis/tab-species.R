# Species fitted for each survey combination, as a LaTeX longtable body for the
# supplement. The longtable environment and caption live in the manuscript:
#
# \begin{longtable}{lll}
# \caption{...}\label{tab:species}\\
# \input{tables/species}
# \end{longtable}
#
# Species are read from the caches, so species that were dropped (e.g., GOA +
# BC trawl species too rarely caught in either region) are left out.

library(dplyr, warn.conflicts = FALSE)
library(purrr)
source(here::here("analysis/R/seesaw-metrics.R"))

cached_species <- function(...) {
  files <- here::here("data-generated", paste0(c(...), ".rds"))
  map(files, \(f) unique(readRDS(f)$indexes$species)) |>
    unlist() |>
    unique()
}

# As in fig-self-tests.R, so species dropped for too few converged replicates
# (e.g., Pacific Halibut in QCS + HS) are left out
self_test_species <- function(file) {
  results <- readRDS(here::here("data-generated", paste0(file, ".rds")))
  fit_status <- filter(results$fit_status, design %in% c("full", "alternating"))
  results$indexes |>
    semi_join(fit_status, by = c("design", "model")) |>
    common_replicates(fit_status) |>
    pull(species) |>
    unique()
}

# Order matches the case study figures, then the self-tests
survey_species <- list(
  "GOA + BC trawl" = cached_species("case-study-goa-bc-trawl"),
  "Norwegian gillnet--fyke net" = cached_species("case-study-norway"),
  "BC trawl" = cached_species("case-study-bc-trawl", "case-study-bc-trawl-all"),
  "BC longline" = cached_species("case-study-bc-longline"),
  "QCS--HS self-test" = self_test_species("self-test-qcs-hs"),
  "NWFSC Combo self-test" = self_test_species("self-test-nwfsc")
)

# Scientific names as in surveyjoin::get_species() where it has the species
ne_pacific_names <- tribble(
  ~species, ~common_name, ~scientific_name,
  "arrowtooth flounder", "Arrowtooth flounder", "Atheresthes stomias",
  "big skate", "Big skate", "Raja binoculata",
  "canary rockfish", "Canary rockfish", "Sebastes pinniger",
  "china rockfish", "China rockfish", "Sebastes nebulosus",
  "copper rockfish", "Copper rockfish", "Sebastes caurinus",
  "dover sole", "Dover sole", "Microstomus pacificus",
  "english sole", "English sole", "Parophrys vetulus",
  "flathead sole", "Flathead sole", "Hippoglossoides elassodon",
  "lingcod", "Lingcod", "Ophiodon elongatus",
  "longnose skate", "Longnose skate", "Raja rhina",
  "pacific cod", "Pacific cod", "Gadus macrocephalus",
  "pacific halibut", "Pacific halibut", "Hippoglossus stenolepis",
  "pacific ocean perch", "Pacific ocean perch", "Sebastes alutus",
  "pacific spiny dogfish", "Pacific spiny dogfish", "Squalus suckleyi",
  "petrale sole", "Petrale sole", "Eopsetta jordani",
  "quillback rockfish", "Quillback rockfish", "Sebastes maliger",
  "redbanded rockfish", "Redbanded rockfish", "Sebastes babcocki",
  "rex sole", "Rex sole", "Glyptocephalus zachirus",
  "rosethorn rockfish", "Rosethorn rockfish", "Sebastes helvomaculatus",
  "rougheye/blackspotted rockfish complex", "Rougheye/blackspotted rockfish", "Sebastes aleutianus/melanostictus",
  "sablefish", "Sablefish", "Anoplopoma fimbria",
  "shortspine thornyhead", "Shortspine thornyhead", "Sebastolobus alascanus",
  "silvergray rockfish", "Silvergray rockfish", "Sebastes brevispinis",
  "slender sole", "Slender sole", "Lyopsetta exilis",
  "southern rock sole", "Southern rock sole", "Lepidopsetta bilineata",
  "spotted ratfish", "Spotted ratfish", "Hydrolagus colliei",
  "tiger rockfish", "Tiger rockfish", "Sebastes nigrocinctus",
  "walleye pollock", "Walleye pollock", "Gadus chalcogrammus",
  "yelloweye rockfish", "Yelloweye rockfish", "Sebastes ruberrimus"
)

norway_names <- readxl::read_excel(here::here("data-raw/norway-catchsummary.xlsx")) |>
  transmute(species = englishname, common_name = englishname, scientific_name = latinname)

species_names <- bind_rows(ne_pacific_names, norway_names)

tab <- survey_species |>
  map(\(x) tibble(species = x)) |>
  bind_rows(.id = "survey") |>
  left_join(species_names, by = "species") |>
  mutate(common_name = stringr::str_to_title(common_name)) |>
  arrange(factor(survey, levels = names(survey_species)), common_name)

missing <- filter(tab, is.na(scientific_name))
if (nrow(missing) > 0) {
  cli::cli_abort("No scientific name for: {unique(missing$species)}")
}

# Name each survey combination only on its first row
rows <- tab |>
  mutate(
    survey_label = if_else(row_number() == 1, survey, ""),
    row = paste0(survey_label, " & ", common_name, " & \\emph{", scientific_name, "} \\\\"),
    .by = survey
  ) |>
  mutate(row = if_else(survey_label != "" & row_number() > 1, paste0("\\midrule\n", row), row))

header <- "Survey combination & Common name & Scientific name \\\\"
tex <- c(
  "\\toprule", header, "\\midrule", "\\endfirsthead",
  "\\toprule", header, "\\midrule", "\\endhead",
  "\\bottomrule", "\\endlastfoot",
  rows$row
)

dir.create(here::here("tables"), showWarnings = FALSE)
writeLines(tex, here::here("tables/species.tex"))
