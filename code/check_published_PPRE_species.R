# Are the published PPREs (Supplementary Table S5) really human?
# Every PPRE with a printed sequence is searched in the human gene (hg38) and in the mouse gene (mm39), with 10 kb on both sides.
# A human PPRE is found in the human gene with no or few mismatches. The sequences come from the papers (see the PMIDs).
# AP2A2 is found in the mouse gene only, but stays in the table: the probe is mouse, the promoter in the luciferase test is human (PMID 22160327).
# Input : data/tables/published_PPRE_species_check.csv
# Output: results/05_score_evaluation/published_PPRE_species_check.csv
# Needs internet: the gene sequences are downloaded from UCSC.
source(here::here("paths.R"))
library(jsonlite)

ppres <- read.csv(here("data", "tables", "published_PPRE_species_check.csv"))
extra <- 10000                                                            # bases on both sides of the gene

# DNA sequence of a region such as chr1:100-200
get_region <- function(region, genome) {
  parts <- strsplit(region, "[:-]")[[1]]
  address <- paste0("https://api.genome.ucsc.edu/getData/sequence?genome=", genome, ";chrom=", parts[1],
                    ";start=", as.integer(parts[2]) - 1 - extra, ";end=", as.integer(parts[3]) + extra)
  toupper(fromJSON(address)$dna)
}

reverse_complement <- function(dna) chartr("ACGT", "TGCA", paste(rev(strsplit(dna, "")[[1]]), collapse = ""))

# lowest number of mismatches of a sequence at any place in the region, on both strands
fewest_mismatches <- function(sequence, region_dna) {
  region_bases <- strsplit(region_dna, "")[[1]]
  lowest <- c()
  for (s in c(sequence, reverse_complement(sequence))) {
    bases <- strsplit(s, "")[[1]]
    n_places <- length(region_bases) - length(bases) + 1
    mismatches <- rep(0, n_places)
    for (i in 1:length(bases)) mismatches <- mismatches + (region_bases[i:(i + n_places - 1)] != bases[i])
    lowest <- c(lowest, min(mismatches))
  }
  min(lowest)
}

ppres$length <- nchar(ppres$published_sequence)
for (i in 1:nrow(ppres)) {
  ppres$mismatches_human[i] <- fewest_mismatches(ppres$published_sequence[i], get_region(ppres$human_region[i], "hg38"))
  ppres$mismatches_mouse[i] <- fewest_mismatches(ppres$published_sequence[i], get_region(ppres$mouse_region[i], "mm39"))
}

# a match has at most 1 mismatch per 20 bases, so a short sequence has to match exactly
human <- ppres$mismatches_human <= ppres$length / 20
mouse <- ppres$mismatches_mouse <= ppres$length / 20
ppres$found_in <- "neither gene"
ppres$found_in[human & !mouse] <- "human"
ppres$found_in[mouse & !human] <- "mouse"
ppres$found_in[human & mouse] <- "human and mouse"

print(ppres[, c("gene", "PMID", "in_table_S5", "length", "mismatches_human", "mismatches_mouse", "found_in")], row.names = FALSE)
write.csv(ppres, file.path(out_evaluation, "published_PPRE_species_check.csv"), row.names = FALSE)
