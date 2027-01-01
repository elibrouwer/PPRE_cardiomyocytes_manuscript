# Downloads the four Reactome pathways of Figure 3D and writes them to data/Reactome_99_gene_sets.gmt.
# The genes come from Reactome itself, by UniProt ID. The Enrichr file that was used before (Reactome_2022) had
# wrong genes, because old aliases were changed into another gene (MUSK for FADS1, LDLR for FH).
# Needs internet. Made with Reactome version 99 (1 January 2027); a later version can give other genes.
library(here)
library(jsonlite)
service <- "https://reactome.org/ContentService/data/"
pathways <- c("PPARA activates gene expression" = "R-HSA-1989781",
              "Mitochondrial Fatty Acid Beta-Oxidation" = "R-HSA-77289",
              "Citric acid cycle (TCA cycle)" = "R-HSA-71403",
              "Respiratory electron transport" = "R-HSA-611105")
version <- readLines(paste0(service, "database/version"), warn = FALSE)
if (version != "99") warning("Reactome is now at version ", version, ", the article used version 99")
score <- read.csv(here("results", "04_ppre_score", "PPRE_gene_scores_sitecount.csv"))

lines <- character(0)
for (name in names(pathways)) {
  members <- fromJSON(paste0(service, "participants/", pathways[[name]], "/referenceEntities"), simplifyVector = FALSE)
  members <- Filter(function(x) identical(x$databaseName, "UniProt"), members)
  genes <- sort(unique(sub("^UniProt:\\S+ ", "", sapply(members, function(x) x$displayName))))
  no_score <- setdiff(genes, score$SYMBOL)
  cat(name, ":", length(genes), "genes,", length(genes) - length(no_score), "with a score; no score:", no_score, "\n")
  lines <- c(lines, paste(c(paste(name, pathways[[name]]), paste("Reactome version", version), genes), collapse = "\t"))
}
writeLines(lines, here("data", "Reactome_99_gene_sets.gmt"))
