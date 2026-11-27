# PPRE project ledger (single place to see what exists, what it used, what changed)

Created 2026-11-27. Update this file whenever something changes; do not keep this information anywhere else.
Status tags: **[VERIFIED]** checked in a file, **[REPORTED]** from a review agent, not yet checked by hand, **[DECISION]** your decision, not yet implemented, **[OPEN]** needs a decision.

## 0. Working rules (so we do not lose track)

1. **One change = one commit** on a branch, with a message that says what and why. Nothing goes to `main` (which MyDRE pulls) until you say so.
2. **Pipeline changes are separate from bug fixes.** Bug fixes are on branch `review-fixes` (section 4). Pipeline changes (score definition, strand rule, gene list) are not started; section 3 first.
3. **Every number in the paper gets a row in section 3** with its file. A number without a row is not final.
4. **Two kinds of results are never mixed:** v1 (old score, old rank p) and v2 (benchmarked score, adjusted). v1 numbers are only for the record.

## 1. Decisions you made (not yet in the pipeline)

| # | Decision | Status | What it affects |
|---|---|---|---|
| D1 | `sameStrand = FALSE` for annotating hits to promoters | [DECISION] | See 2.2: current code is mixed. Older scripts and the validation scripts use TRUE (drops 45% of promoter-window hits, per `13_make_report.R`). Newest scripts use FALSE. |
| D2 | The score is made from hits at p <= 1e-4 (chosen 2026-11-27: "rebuild") | [DECISION; rebuild of the site-count table started: `results/PPRE_score_v4/export_sitecount_scores_gate.py 1e-4` -> `PPRE_gene_scores_sitecount_p0.0001.csv`; the p <= 1e-5 file is untouched] | The benchmarked table `PPRE_gene_scores_sitecount.csv` and the hepatocyte benchmarks use p <= 1e-5 (merged within 10 bp). Tables S3, S4 and the notebook05 bed use p <= 1e-4. The Methods text says 1e-5. See 2.1. |
| D3 | Route 1 framing: resource paper, descriptive snRNA-seq, honest validation | [DECISION] | Text only; not applied to the docx yet. |
| D4 | 42 human motifs (not 71); human-only reporting | [DECISION] | From memory notes. |

## 2. What the pipeline did (inventory)

### 2.1 Two different scores exist [REPORTED, one check done: D2 conflict is real]

| | Score A: "benchmarked" | Score B: "S3/S4 / bed" |
|---|---|---|
| File | `PPRE_gene_scores_sitecount.csv` (19,332 genes) | `Table_S3_42motifs.csv`, `Table_S4_42motifs.csv`, `v3_gene_lists/PPRE_sitecount_ranked_notebook05.bed` (14,759 genes) |
| Hit threshold | p <= 1e-5, sites merged within 10 bp (median 10 sites per gene) | p <= 1e-4, no merging (median 46 to 51 sites) |
| Built by | `results/PPRE_score_v4/pipeline42_part1.R` (`sameStrand = FALSE`, line 37) | older `Objective1_chipseeker_fimo_analysis*.Rmd` (`sameStrand = TRUE`) [inferred; S3 total 1.17 M is close to the 1,179,213 strand-matched hits reported by the liver ChIP scripts] |
| Used by | Methods text, hepatocyte benchmark, Fig. 3B/C, snRNA-seq v2 | Table S3/S4, Fig. 3A, module score, snRNA-seq v1, abstract counts |
| Agreement | Spearman 0.52 (S4) to 0.58 (bed) between the two | |

Design note from `results/PPRE_score_v4/DESIGN_V4.md`: changing the gate from 1e-5 to 1e-4 gave Spearman 0.68 with the default and a hepatocyte AUROC change of up to 0.043; the file says none of the five robustness changes was stable under its own rule. **D2 therefore changes the score, not only the label.** It needs a rebuild and a rerun of the benchmarks before any number is final.

How Score A is actually built [VERIFIED in `v4robust.py` and `export_sitecount_scores.py`]: it does **not** use ChIPseeker. It reads all hits at p <= 1e-4 from `human42/hits.parquet`, assigns every hit to **every** gene whose TSS lies within -3000..+1000 (strand-agnostic distance, signed by the gene strand), merges sites within 10 bp, counts sites per gene, and ranks the count within promoter-length decile x GC tertile. So Score A is effectively "sameStrand = FALSE" and "any TSS in window", whereas ChIPseeker (used for S3/S4) assigns each hit only to its nearest TSS. The hit gate is the only argument that differs between the 1e-5 file and the 1e-4 rebuild.

### 2.2 `sameStrand` per script [VERIFIED by search]

| Setting | Files |
|---|---|
| FALSE | `github_release/.../03_chipseeker_fimo_analysis_human42.Rmd` (line 94), `results/PPRE_score_v4/pipeline42_part1.R` (line 37) |
| TRUE | `chipseeker_fimo_analysis.Rmd`, `Objective1_chipseeker_fimo_analysis*.Rmd` (five versions), `Objective1_UCSC_tracks_and_TSS_metaplot.Rmd`, and the liver ChIP / PPARA validation scripts (`annot.py`, `01_prepare_human_ppre.py`, `15_report.py`, `01_prepare_inputs.py`) |

So D1 is already true for the newest scripts, but the validation scripts and S3/S4 still follow TRUE.

### 2.3 Where each number in the paper comes from [REPORTED]

| In text | Value | Actual source |
|---|---|---|
| Abstract, Results, Discussion | 19,418 genes with a promoter PPRE | No file gives it. `PPRE_genes_protein_coding_42.csv` has 19,394 |
| Results, Fig. 3B/C | 19,332 scored, 231 with no site | Score A table |
| Results, Fig. 3A, Table S4 | 15,734 expressed in CMs | No file. Table S4 has 15,713 rows |
| Results (module score) | 15,704 genes, 15,647 detected | Old v3 bed files |
| snRNA-seq v1 tests, "top 2,000" | 14,759 genes | notebook05 bed (Score B) |
| Supp. Fig. 3C | top 5,000 | `PPRE_sitecount_ranked.bed`, 14,718 genes |
| snRNA-seq v2 | 19,332 scored, atlas-expressed subset | Score A table |

Why the bed lacks RXRB: the GTEx expression file was joined by gene symbol, and one symbol maps to several Ensembl IDs. About 1,000 genes (6%) lost their expression value. Dropping those gives 14,721 genes. [REPORTED]

### 2.4 snRNA-seq analysis chain

| Step | Script / file | Input | Output | Status |
|---|---|---|---|---|
| Module score and cluster 5 | `Results_*` notebooks, `run_*.py` | Score B list | Fig. 3D, depth and cluster numbers | Old; numbers in text differ between runs |
| Gene-level tests v1 | `02_atlas_gene_level_tests.py` | Score B bed | `Results_gene_level/` (on main) | Done on MyDRE |
| Controls v1 | `03_controls_atlas_mydre.py` | v1 effects + 10 permuted PWM sets | `Results_gene_level_controls/` | Done; **rank p was wrong (Fix 1)** |
| Random-motif scan | `random_motif_null/` (WSL) | 20 sets x 30 motifs, p <= 1e-4, unmerged | `random_motif_gene_counts.csv` | Done, but **not like-for-like with Score A** |
| Gene-level tests v2 | same 02, `--score-csv` | Score A table | `Results_gene_level_v2/` | **Not run / not pushed yet** |
| Controls v2 | 03 with control CSVs | v2 effects | `Results_gene_level_v2_controls_*` | Waiting for v2 |

## 3. Open issues, in the order I would decide them [OPEN]

1. **Which score is "the" score** (D2 vs Methods vs benchmarks). Everything else depends on this.
2. **Which strand rule** is used when that score is rebuilt (D1), and rerun of the liver/PPARA validation scripts if they should follow it.
3. **One gene list** from one score; regenerate S3, S4, Fig. 3A, the module-score list; fix the symbol-to-Ensembl mapping of the GTEx file.
4. **Controls built exactly like the chosen score** (same threshold, merging, 42 motifs), 200-500 random sets. Analysis as deviation from the control mean (Fix 1) with an empirical z.
5. Text: Route 1 deletions, contradictions (GO terms; module score in CMs vs adipocytes), cluster 5 p-values, "RXR-only" wording (28 of 42 models), remove legacy paragraphs.
6. Resource usability (track hub / bigBed, lookup, Zenodo DOI) or retarget the journal type.
7. Optional new validation: site-level ChIP enrichment with per-hit matched controls.

## 4. Change log

### Bug fixes: branch `review-fixes` in the MyDRE repo clone (not on main, not pushed)

| # | Commit | Change | Effect on numbers |
|---|---|---|---|
| 1 | 034d146 | Control rank p uses the deviation from the control mean; adds z vs controls | Old v1 control p values are invalid |
| 2 | 21149c7 | Notebook cell 15 f-string had a raw newline (SyntaxError) | None |
| 3 | 4f9a663 | `03_control_scores_from_saved_effects.py` accepts `n_rand*` columns | None for results already produced |
| 4 | 77fee9c | Part B (receptors) recomputes the top list among expressed genes | Receptor top-list statistics change |
| 5 | 80d6b24 | Stop if atlas gene IDs do not match the score IDs | None; guards a silent failure |

Tested: self-tests of 02 and 03 pass after the changes.

### Pipeline changes (2026-11-27, D2 = gate 1e-4)

| # | What | Where | Result |
|---|---|---|---|
| P1 | Hit cache `C:/ppre_cache/human42/hits.parquet` was truncated (a rebuild on 2026-11-12 died while writing). Broken file kept as `hits.parquet.corrupt_truncated`; rebuilt with `C:/ppre_cache/build_human42_hits.py` (log `rebuild_human42_2026-11-27.log`) | `C:/ppre_cache/human42/` | 4,739,745 promoter hits, 42 motifs, max p 1.00e-04 (matches the 45.7 M scanned hits) |
| P2 | New standalone script `results/PPRE_score_v4/export_sitecount_scores_gate.py [gate]` (needs only `PPRE_CACHE_DIR=C:/ppre_cache`; no mouse cache, no models, no peaks) | `results/PPRE_score_v4/` | **Check passed:** gate 1e-5 reproduces `PPRE_gene_scores_sitecount.csv` exactly (19,332 genes, n_sites identical, percentiles identical) |
| P3 | New table at gate 1e-4: `PPRE_gene_scores_sitecount_p0.0001.csv` | `results/PPRE_score_v4/` | see below |

New p <= 1e-4 table against the p <= 1e-5 table: 19,332 genes, median sites 44 (was 10), mean 59 (was 13.7), zero-site genes 0 (was 231), distinct counts 359 (was 115). Spearman of n_sites 0.93, of the score percentile 0.68. Table S4 n_sites correlates 0.99 with the new n_sites (S4 median 51, new 49), so S3/S4 counts are close to the new score; the S4 percentile correlates 0.75 with the new percentile (0.52 with the old), so S4's percentile is defined somewhat differently and still needs to be regenerated.
Selected genes (percentile 1e-5 -> 1e-4): PPARA 12 -> 7, PPARD 79 -> 84, PPARG 89 -> 84, RXRA 87 -> 87, RXRB 87 -> 84, RXRG 23 -> 14, CPT1A 57 -> 42, ACADVL 60 -> 61, FABP3 97 -> 94, PDK4 33 -> 14, HADHA 91 -> 95.

**Benchmark of the 1e-4 score (P4, no rerun needed):** `results/PPRE_score_v4/v4final_robustness.tsv` (run 2026-10-08, `v4final.py`) already evaluated this exact definition as the "gate 1e-4" row; its Spearman with the 1e-5 score (0.679) matches the new table (0.679). Hepatocyte AUROC at 1e-4 vs 1e-5: GSE17251 top 5% 0.526 vs 0.531, top 1% 0.548 vs 0.592; GSE53399 top 5% 0.519 vs 0.530, top 1% 0.531 vs 0.557; literature 0.598 vs 0.585. Adjusted ChIP odds ratios at 1e-4 vs 1e-5: PPARG adipocyte 1.02 vs 1.04, PPARG digestive tract 1.10 vs 1.14, PPARG liver 1.03 vs 1.11, RXRA liver 0.91 vs 0.95, RXRA breast 1.03 vs 1.09, RXRA other cells 1.00 vs 1.07. By the design's own rule (Spearman >= 0.8 and AUROC change <= 0.02) the gate change is "not stable" (max AUROC change 0.043). **The 1e-4 score is somewhat weaker than the 1e-5 score in every hepatocyte contrast; the abstract's "AUROC 0.53-0.6" does not hold for it (hepatocyte AUROC 0.52-0.55).** The cardiomyocyte perturbation set (GSE160987) and the other GSE262419 contrasts were not part of this evaluation and have not been run for 1e-4.

**P5: thresholds 1e-6 and 1e-7 for comparison (2026-11-27; 1e-4 stays primary, no threshold choice to defend beyond "site density of the released hits").** Tables `results/PPRE_score_v4/PPRE_gene_scores_sitecount_p1e-06.csv` and `_p1e-07.csv` (same script, gate argument); comparison `gate_comparison_hepatocyte_literature.csv` in the same folder. The AUROC code was re-implemented and reproduces the 2026-10-08 values for 1e-4, 1e-5 and 1e-6 to three decimals.

| | 1e-4 | 1e-5 | 1e-6 | 1e-7 |
|---|---|---|---|---|
| Hepatocyte GSE17251 top 5% / top 1% | 0.526 / 0.548 | 0.531 / 0.592 | 0.539 / 0.571 | 0.510 / 0.501 |
| Hepatocyte GSE53399 top 5% / top 1% | 0.519 / 0.531 | 0.530 / 0.557 | 0.526 / 0.551 | 0.495 / 0.511 |
| Literature PPREs | 0.598 | 0.585 | 0.551 | 0.564 |
| Genes with 0 sites | 0 | 231 | 5,370 | 13,805 |
| Median sites per gene | 44 | 10 | 1 | 0 |
| Distinct count values | 359 | 115 | 35 | 15 |
| Spearman of percentile with 1e-4 | 1 | 0.68 | 0.38 | 0.19 |

Reading: the hepatocyte AUROC is 0.50-0.59 at every threshold, best at 1e-5 and 1e-6, chance at 1e-7. Stricter thresholds leave most genes without a site (71% at 1e-7), so the score loses meaning. ChIP odds ratios were not recomputed (1e-6 exists in `v4final_robustness.tsv`; 1e-7 not run).

**P6: gene lists rebuilt from the 1e-4 score (2026-11-27)**, folder `Claude outputs/lists_p1e-4/`: `Table_S4_p1e-4_all_scored_genes.csv` (19,332 genes: ENSEMBL, SYMBOL, n_sites, promoter length and GC, length decile, GC tertile, percentile, GTEx CM expression, expressed flags, rank) and `PPRE_sitecount_p1e-4_ranked_CM_protein_coding.bed` (15,691 genes, ranked by percentile then n_sites; the list for module scores and the atlas top-2,000). The cardiomyocyte-expressed flag matches GTEx by Ensembl ID first and by gene symbol second (the symbol-only join had put the expression value on one of several IDs per symbol; RXRB is now included). Top-2,000 overlap with the current Table S4 top 2,000: 1,332. Not done: Table S3 (ChIPseeker nearest-TSS hit table), Table S4 interval columns (bootstrap), Fig. 3, the module-score runs.

**P7: manuscript, tracked changes (2026-11-27)** `Claude outputs/PPRE_manuscript_NAR_updated_42motifs_v3_tracked.docx` (author "Claude"; base file `..._with_figures_v2.docx` is unchanged): new title ("critical evaluation"), new abstract (p <= 1e-4, hepatocyte AUROC 0.52-0.55, the "specific to the motifs" sentence removed, score called a site-density annotation), Route 1 last Introduction paragraph, Methods (p <= 1e-4 and the assignment rule; sameStrand FALSE; the 71-motif sentence deleted), Results (19,332 / 15,691 genes, known-gene sites and percentiles at 1e-4, hepatocyte and ChIP numbers at 1e-4, the specificity sentence replaced by the two control results), Discussion (new opening, "known genes did not stand out", unsupported claims about novelty, therapy, master regulator and enrichment removed, can/cannot-use paragraph, RXR-only caveat). 43 edits, none failed; document structure unchanged (320 paragraphs); the 76 duplicate bookmark ids reported by the validator already exist in the base file. Inline `[CHECK]` and `[PENDING]` notes mark every number that needs a rerun: ChIPseeker hit counts (sameStrand FALSE), Fig. 3B and Fig. 8, the repeat-excluded AUROC and the 95% interval at 1e-4, the module-score and cluster 5 numbers (still the earlier 15,704-gene list), and the gene-level atlas section. Not changed: Supplement, figure legends, the internal "Are N_counts" notes at the end of the file, Data availability.

**P8: like-for-like controls, in progress (2026-11-27 21:28 start).** Design: 500 random sets of 42 non-NR HOCOMOCO motifs (`random_motif_null/make_random_motif_sets_42.py`; matched per real motif on width +-2, IC +-20%, GC +-0.08; pool 692 motifs, 289 of them used). To save time each pool motif is scanned ONCE (49 FIMO batches of 6 motifs, `wsl_run_pool_queue.sh`, WSL `~/ctrl42/hits_pool/`, same unmasked `promoter_union.fa`, same background and `--thresh 1e-4` as the real 42-motif scan) and the sets are assembled from the stored hits (`score_scan_hits.py sets`). This replaces 500 x 42 = 21,000 motif scans by 289. Validation: the real 42-motif scan on the same FASTA reproduces the 1e-4 table with Spearman 0.99994 (2,545 of 19,332 genes differ by at most 4 sites: hits that straddle the window edges are lost in a window scan). Timing: FIMO text mode takes about 2.7 min per motif (210 Mb); the queue needs about 1.5 h with 18 parallel jobs. After the scan: `score_scan_hits.py sets` writes `random_motif42_gene_counts.csv` (copy it to the repo root for MyDRE); `ctrl42/v4ctrl42_pool.py` runs the hit-level test (real 42 motifs vs the 289 pool motifs, within-GC-band AUC against the six ChIP sets). Nothing from this has been used in the paper yet; the earlier "random-motif" result (20 sets of 30 motifs) is withdrawn.

**P9: like-for-like control results (2026-11-27, finished 22:56).** Scan: all 49 pool batches finished at 22:37 (about 1 h 10 min, faster than the 1.5 h estimate). `random_motif42_gene_counts.csv` (500 sets, 19,332 genes; control sets have a median of 121 sites per gene against 44 for the PPRE score, which does not matter for the percentile score) is in the repo root for MyDRE.
(a) Gene-level quick look, v1 saved effects (12 contrasts, 11,878 genes each) with the NEW 1e-4 score and the 500 controls (`quick_partA_v1effects_newscore_rand42.csv`; the t values do not depend on the score, so this is valid for a first look; the final numbers come from the MyDRE rerun): the PPRE slope lies within the control spread in 11 of 12 contrasts (|z| at most 1.9 before and 1.8 after length/GC adjustment). One exception: vCM3.1, PPRE +0.105 against a control mean of +0.078 (SD 0.008), z = 3.2 unadjusted and 3.0 adjusted, rank p 0.004 (0.002 is the minimum with 500 sets; Bonferroni over 12 contrasts gives about 0.05); the control slopes have the same sign, so this is a small shift on top of the same composition axis, not a different effect. Primary contrast vCM1.3: PPRE -0.060 (adjusted +0.253), controls -0.144 +- 0.108, z 0.8 (1.1 adjusted), rank p 0.45 (0.29). Controls reproduce the large state-dependent slopes (vCM1.1 +0.53, vCM1.2 -0.34), so these slopes are a property of any promoter motif-count score, as found before.
(b) Hit level (`random_motif_null/hit_level/`, `v4ctrl42_pool.py`): within-GC-band AUC of hit strength against six ChIP-Atlas sets (PPARG adipocyte/digestive tract/liver, RXRA liver/breast/other; peak files rebuilt from `chip_atlas_peak_sets.rds`, 88,666 to 33,430 peaks per set after keeping standard chromosomes). 42 real PPAR/RXR motifs: median AUC 0.561; 289 non-NR HOCOMOCO motifs scanned on the same promoter FASTA: median 0.507 (IQR 0.494-0.534, maximum 0.733); 13.5% of the pool reach the real median; Mann-Whitney real > pool p = 1.4e-8. So hit strength of the real motifs is more informative about ChIP peaks than that of a typical other motif, but not unique: some unrelated motifs (probably GC-rich or promoter-associated factors) do as well. The earlier permuted/reversed comparison (0.58 against 0.50/0.49) was run with other peak files and is flagged [CHECK] in the manuscript.
Caveats: control motifs are drawn from a pool of 289 motifs, so the 500 sets are not independent; the real scan reproduces the genome scan only to Spearman 0.99994 (edge hits); the v1 effects were computed on the earlier gene list (14,759 genes in the module analysis, 11,878 genes with scores here).

**Speed-ups tried (2026-11-27):** pool-motif scan instead of full sets (about 70x fewer motif scans for 500 sets); control scoring in a process pool; atlas run with 2,000 instead of 10,000 permutations for a first look (about 4x faster); the permuted-PWM control now only runs Part A (about 1 min) and is marked provisional; running the permutation loops in threads gave no measurable gain (about 8% on the self-test with the CPU busy) and was dropped.

Not yet done after P3: replace `PPRE_gene_scores_sitecount.csv` as "the" table in the manuscript pipeline; rerun the hepatocyte and ChIP benchmarks with the 1e-4 score; regenerate S3/S4/Fig. 3; rebuild controls like-for-like (the control scans are already at p <= 1e-4, so what differs is merging within 10 bp and 30 vs 42 motifs); rerun snRNA-seq v2 with the new table.

## 5. Not changed, deliberately

- `main` on GitHub and the MyDRE runner (your running job is unaffected).
- The manuscript docx, Tables S1-S4, figures, and all hit and score files.
