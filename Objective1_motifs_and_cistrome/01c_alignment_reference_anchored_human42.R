# Reference-anchored alignment of the 42 human-source motifs (exploratory alternative to DNAmotifAlignment).
# Every motif is compared with the fixed PPRE reference (18 columns, AAAT-CAGGTCA-A-AGGTCA style DR1) on BOTH strands at EVERY
# gapless offset; the offset/strand with the highest summed per-column Pearson correlation (>= min_overlap columns overlapping,
# the same PCC that universalmotif::compare_motifs uses) is taken. No dependence on input order, PPRE never flips.
# Output: <out>/reference_anchored_alignment_human42.csv (start, strand, score, margin to 2nd-best placement, comparison with the
# rule-based table), a stack PDF/PNG with RGGTCA half-site boxes (red = plus, blue = minus), and alignment metrics.
suppressMessages({library(motifStack); library(universalmotif); library(grid)})

motif_dir <- "C:/Users/brouw/OneDrive - Universiteit Utrecht/Master Bioinformatics/Minor internship/PPAR_RXR_motifs_Hocomoco_Jaspar/Motifs_update_2026-09-30"
output_directory <- file.path(motif_dir, "alignment_human42")
min_overlap <- 6   # minimum number of columns that must overlap the PPRE reference

inv <- read.csv(file.path(motif_dir, "motif_inventory_human_only.csv"), check.names = FALSE, fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE)
pfm_list <- importMatrix(file.path(motif_dir, "PPAR_RXR_human_only_combined.meme"))
names(pfm_list) <- sapply(pfm_list, function(m) m@name)
group_of <- ifelse(inv$category == "PPAR:RXR heterodimer", "BOTH", toupper(inv$name))   # same display order as the other figures
inv <- inv[order(match(group_of, c("BOTH","PPARA","PPARD","PPARG","RXRA","RXRB","RXRG")),
                 match(sub(" .*", "", inv$database), c("JASPAR","HOCOMOCO","CIS-BP")), inv$motif_id), ]
pfm_list <- pfm_list[inv$motif_id]
new_names <- inv$motif_id[inv$status == "NEW"]

PPRE_mat <- matrix(c(1,1,1,0,0,1,0,0,0,0,1,1,1,0,0,0,0,1, 0,0,0,0,1,0,0,0,0,1,0,0,0,0,0,0,1,0,
                     0,0,0,0,0,0,1,1,0,0,0,0,0,1,1,0,0,0, 0,0,0,1,0,0,0,0,1,0,0,0,0,0,0,1,0,0), nrow = 4, byrow = TRUE)
rownames(PPRE_mat) <- c("A","C","G","T")
normalize_matrix <- function(mat) { mat <- mat[c("A","C","G","T"), , drop = FALSE]; mat[is.na(mat)] <- 0
  tot <- colSums(mat); ok <- tot > 0; if (any(ok)) mat[, ok] <- sweep(mat[, ok, drop = FALSE], 2, tot[ok], "/"); mat }
rc_mat <- function(mat) { mat <- mat[c("T","G","C","A"), ncol(mat):1, drop = FALSE]; rownames(mat) <- c("A","C","G","T"); mat }
ref <- normalize_matrix(PPRE_mat); R <- ncol(ref)

col_pcc <- function(a, b) { if (sd(a) == 0 || sd(b) == 0) return(0); cor(a, b) }
# all placements of `mat` on the reference: start = reference column of the motif's first position (may be < 1)
placements <- function(mat) {
  w <- ncol(mat)
  do.call(rbind, lapply(c(FALSE, TRUE), function(rc) {
    m <- if (rc) rc_mat(mat) else mat
    starts <- (min_overlap - w + 1):(R - min_overlap + 1)
    data.frame(rc = rc, start = starts, score = vapply(starts, function(s) {
      j <- max(1, s):min(R, s + w - 1)
      sum(vapply(j, function(r) col_pcc(m[, r - s + 1], ref[, r]), 0))
    }, 0))
  }))
}
res <- do.call(rbind, lapply(names(pfm_list), function(id) {
  p <- placements(normalize_matrix(pfm_list[[id]]@mat)); p <- p[order(-p$score), ]
  # runner-up must be a genuinely different placement (not the neighbour offset on the same strand)
  other <- p[p$rc != p$rc[1] | abs(p$start - p$start[1]) > 1, ]
  data.frame(Motif_name = id, Start_on_ref = p$start[1], RC = p$rc[1], score = round(p$score[1], 3),
             margin_to_alt = round(p$score[1] - other$score[1], 3), alt_start = other$start[1], alt_RC = other$rc[1])
}))
res$Family <- inv$Family <- ifelse(grepl("::", inv$name), "BOTH", ifelse(grepl("^PPAR", toupper(inv$name)), "PPAR", "RXR"))
shift <- 1 - min(c(res$Start_on_ref, 1)); res$Start <- res$Start_on_ref + shift
canvas_width <- max(res$Start + vapply(res$Motif_name, function(n) ncol(pfm_list[[n]]@mat), 0L) - 1, 1 + shift + R - 1)
cat("canvas shift", shift, "columns; canvas width", canvas_width, "\n")

# compare with the rule-based table
rule <- read.csv(file.path(output_directory, "manual_alignment_human42.csv"))
cmp <- merge(res, rule[, c("Motif_name", "Start_unshifted", "Reverse_complement")], by = "Motif_name")
cmp <- cmp[match(res$Motif_name, cmp$Motif_name), ]
res$rule_start <- cmp$Start_unshifted; res$rule_RC <- cmp$Reverse_complement
res$agrees_with_rule <- res$rule_RC == res$RC   # orientation (start columns use different anchors: see note below)
cat("orientation agrees with the rule-based table for", sum(res$agrees_with_rule), "of", nrow(res), "motifs\n")
cat("motifs with a near-tie (margin < 0.5):", sum(res$margin_to_alt < 0.5), "\n")
write.csv(res, file.path(output_directory, "reference_anchored_alignment_human42.csv"), row.names = FALSE)
print(res[, c("Motif_name","Start_on_ref","RC","score","margin_to_alt","alt_start","alt_RC","rule_start","rule_RC")], row.names = FALSE)

# ---- aligned canvas + metrics (uniform 0.25 where a motif has no column, as DNAmotifAlignment pads) -------------------------
place <- function(mat, start) { cv <- matrix(0.25, 4, canvas_width, dimnames = list(c("A","C","G","T"), NULL)); cv[, start:(start + ncol(mat) - 1)] <- mat; cv }
rows <- lapply(seq_len(nrow(res)), function(i) {
  mat <- normalize_matrix(pfm_list[[res$Motif_name[i]]]@mat); if (res$RC[i]) mat <- rc_mat(mat)
  place(mat, res$Start[i])
})
names(rows) <- res$Motif_name
allowed <- rbind(c(1,0,1,0), c(0,0,1,0), c(0,0,1,0), c(0,0,0,1), c(0,1,0,0), c(1,0,0,0))
hs_scores <- function(mat) { w <- ncol(mat); if (w < 6) return(numeric(0))
  vapply(seq_len(w - 5), function(i) mean(vapply(1:6, function(k) sum(mat[, i + k - 1] * allowed[k, ]), 0)), 0) }
call_hs <- function(mat, cutoff = 0.6) { s <- hs_scores(mat); cand <- which(s >= cutoff); cand <- cand[order(-s[cand])]
  kept <- integer(0); for (p in cand) if (all(abs(p - kept) >= 6)) kept <- c(kept, p); sort(kept) }
ic_total <- function(m) sum(apply(m, 2, function(p) { p <- p[p > 0]; 2 + sum(p * log2(p)) }))
plus_sites <- lapply(rows, call_hs)
minus_sites <- lapply(rows, function(m) sort(canvas_width - call_hs(rc_mat(m)) - 4))
all_sites <- c(unlist(plus_sites), unlist(minus_sites)); tb <- sort(table(all_sites), decreasing = TRUE)
cons <- Reduce(`+`, rows) / length(rows)
met <- data.frame(method = "reference-anchored (PCC)", width = canvas_width, frac_hs_top3 = round(sum(head(tb, 3)) / sum(tb), 3),
                  consensus_IC = round(ic_total(cons), 2), n_rc = sum(res$RC))
cat("\nmetrics (same definitions as param_sweep_minimalConsensus.csv; DNAmotifAlignment mc5 pre-oriented: top3 0.853, IC 5.27):\n"); print(met, row.names = FALSE)
write.csv(met, file.path(output_directory, "reference_anchored_alignment_metrics.csv"), row.names = FALSE)

# ---- figure ----------------------------------------------------------------------------------------------------------------
pfms <- c(list(new("pfm", mat = place(ref, 1 + shift), name = "PPRE motif")),
          lapply(seq_along(rows), function(i) new("pfm", mat = rows[[i]],
            name = paste0(res$Motif_name[i], if (res$Motif_name[i] %in% new_names) " *" else "", if (res$RC[i]) " (RC)" else ""))))
sites_by_row <- c(list(list(plus = c(6, 13) + shift - 1 + 0, minus = integer(0))), lapply(seq_along(rows), function(i) list(plus = plus_sites[[i]], minus = minus_sites[[i]])))
sites_by_row[[1]]$plus <- integer(0); sites_by_row[[1]]$minus <- integer(0)
pfms <- rev(pfms); sites_by_row <- rev(sites_by_row)
stack_with_sites <- function(pfms, ...) {
  n <- length(pfms); ht <- 1 / n; y0 <- 0.5 * ht; plot <- gList()
  for (i in seq_len(n)) {
    m <- pfms[[i]]
    logo <- plotMotifLogo(pfm = m, motifName = m@name, p = m@background, colset = m@color, xlab = NA, newpage = FALSE, draw = FALSE,
                          margins = c(1.5, 4.1, 1.1, 0.1), ...)
    inner <- viewport(x = unit(4.1, "lines"), y = unit(1.5, "lines"), just = c("left", "bottom"),
                      width = unit(1, "npc") - unit(4.2, "lines"), height = unit(1, "npc") - unit(2.6, "lines"))
    box <- function(s, col) rectGrob(x = unit((s - 1) / canvas_width, "npc"), width = unit(6 / canvas_width, "npc"), just = "left",
                                     gp = gpar(col = col, fill = NA, lwd = 1.2), vp = inner)
    kids <- gList(logo)
    if (grepl("\\*( \\(RC\\))?$", m@name))
      kids <- gList(rectGrob(y = unit(1, "npc") - unit(0.6, "lines"), height = unit(1.2, "lines"), width = unit(0.98, "npc"),
                             gp = gpar(fill = "#fff59d", col = NA, alpha = 0.8)), kids)
    for (s in sites_by_row[[i]]$plus)  kids <- gList(kids, box(s, "#d62728"))
    for (s in sites_by_row[[i]]$minus) kids <- gList(kids, box(s, "#1f77b4"))
    plot <- gList(plot, gTree(children = kids, vp = viewport(y = y0, height = ht)))
    y0 <- y0 + ht
  }
  plot
}
out <- file.path(output_directory, "aligned_motifs_human42_reference_anchored.pdf")
pdf(out, height = 26); grid.newpage(); grid.draw(stack_with_sites(pfms, fontsize = 2, yaxis = FALSE, ylab = "", font = "Arial")); dev.off()
png(sub("\\.pdf$", ".png", out), width = 900, height = 3000, res = 100)
grid.newpage(); grid.draw(stack_with_sites(pfms, fontsize = 2, yaxis = FALSE, ylab = "", font = "Arial")); dev.off()
cat("wrote", out, "\n")
if (interactive()) { grid.newpage(); grid.draw(stack_with_sites(pfms, fontsize = 4, yaxis = FALSE, ylab = "", font = "Arial")) }
