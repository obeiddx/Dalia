# =============================================================================
# K=2 Pairwise Mutation Co-occurrence on Phylogenetic Trees
# =============================================================================
#
# PURPOSE:
#   For each clade, count how often pairs of mutations co-occur on the tree,
#   compute expected co-occurrence under a neutral model, and derive a pairwise
#   fitness effect (delta) for each pair.
#
# MATHEMATICAL FRAMEWORK:
#   Under neutrality, mutations arise independently on tree branches as a
#   Poisson process. For mutation m with rate ρ_m per branch-length unit,
#   the probability of m occurring on a branch of length t is ≈ ρ_m · t
#   (rare-event approximation).
#
#   For a pair (A, B), the combined state AB can form via two paths:
#     1. B arises on an A-carrying lineage (exposure time = T_A)
#     2. A arises on a B-carrying lineage (exposure time = T_B)
#
#   Expected formations under independence:
#     E(AB) = ρ_B · T_A + ρ_A · T_B
#
#   where T_A = total branch-length where A is present WITHOUT B,
#         T_B = total branch-length where B is present WITHOUT A.
#
#   Epistatic fitness effect:
#     EC = log((N_actual + ψ) / (E(AB) + ψ))
#
#   EC > 0 → synergistic (pair favored beyond neutral expectation)
#   EC < 0 → antagonistic (pair disfavored)
#   EC ≈ 0 → independent (consistent with neutral co-occurrence)
#
# RATE COMPUTATION (4-fold degenerate neutral model):
#   Synonymous mutations at 4-fold degenerate (4FD) sites provide the
#   neutral mutation rate because all nucleotide substitutions at 4FD
#   third-codon positions are synonymous — selection is minimal.
#
#   Rates use PRE-BFS mutation counts (all UShER-inferred substitution events)
#   On UShER parsimony trees, every mutation placed
#   on a branch is a real event — convergent placements reflect genuine
#   substitutions (with intervening reversions). BFS convergent removal is
#   only for genotype tracking, not rate estimation.
#
#   r_{x→y} = M_{x→y} / S_x     (rate per site per tree)
#   λ_{x→y} = T_factor · r_{x→y} (expected count per site, normalized)
#   ρ_{x→y} = λ_{x→y} / L        (rate per branch-length unit)
#
#   Division by L is ESSENTIAL: T_A and T_B are measured in branch-length
#   units (number of mutations), so ρ must be in the same units for
#   E(AB) = ρ · T to be dimensionally correct (yielding a count).
#   All quantities (M_xy, L_total, T_A, T_B) use pre-BFS branch lengths —
#   fully consistent with no alignment gap. BFS setdiff is only for
#   genotype tracking (active_set, inherited_set, formation events).
#
# REVERSION HANDLING:
#   Reversion mutations (to reference or to clade founder) are REMOVED from
#   pair_muts before BFS genotype reconstruction. They do not appear in any
#   output pair. L_total and branch lengths also exclude reversions, keeping
#   rho, T_A, T_B, and E(AB) internally consistent.
#
#   Reversions are still counted toward rate_muts (4FD synonymous) for M_xy
#   if they pass the synonymous + 4FD + !excluded filters — they are real
#   UShER-inferred substitution events relevant to neutral rate estimation.
#
# MEMORY OPTIMIZATION:
#   Pair assembly is chunked: instead of building all n*(n-1)/2 pairs at
#   once, pairs are processed in blocks of chunk_size mutations. Each chunk
#   is written to a temp file, then BH-corrected p_adj is applied across
#   all chunks and the final output is assembled. Memory is O(chunk * n)
#   instead of O(n^2).
#
# SECTION ORDER:
#   1. Parameters
#   2. Sequences & exclusion criteria
#   3. 4-fold degenerate site identification
#   4. Filter functions (including reversion detection)
#   5. Load mutations (coding from translated_mat)
#   6. Add noncoding mutations (from sample_paths via setdiff)
#   7. Parse tree & BFS order
#   8. BFS genotype reconstruction → convergent tracking (branch lengths unchanged)
#   9. Collect rate_muts pre-BFS
#   10. Compute rates (all pre-BFS: M_xy, L_total fully aligned)
#   11. Main pass: formation events
#   12. Chunked pair assembly & statistics
#   13. BH correction & final output
#   14. Validation (inline per chunk + final)
#
# COEXISTENCE CONVENTION:
#   When mutation G is gained on a branch where I is inherited, the entire
#   subtree rooted at that node (including the formation branch itself) is
#   counted as coexistence time. This means:
#     - The formation branch contributes to coexist, NOT to T_A or T_B
#     - A mutation gained only at a leaf has T_alone = 0 for that pair
#   This is internally consistent: T_A + coexist = active_len[A] always
#   holds. The convention treats the formation branch as "pair already
#   formed" rather than "exposure time for the second mutation to arise."
#
# INPUTS:
#   - Phylogenetic tree (Newick)
#   - Reference and clade founder FASTA sequences
#   - Translated mutation table (matUtils summary -t) — coding mutations only
#   - Nucleotide mutation CSV (sample_paths) — all mutations (coding + noncoding)
#   - Site masks, exclusion lists, UShER masked sites
#
# OUTPUTS:
#   - CSV with one row per mutation pair: T_A, T_B, E_AB, N_actual, delta, etc.
#     Includes ALL N=0 pairs where both mutations are active on the tree.
#     Reversion mutations are excluded — no pair contains a reversion.
#     pair_flag column marks pairs requiring special treatment:
#       "same_site"        — same genomic position, structurally unreliable
#                            (p_adj = NA; cannot co-exist in haploid genome)
#       "none"             — clean pair, no known artifacts
#     Sequential substitutions at the same site (e.g., A100G then G100T) may
#     produce spurious N>0 formation events from the BFS, which tracks
#     mutations by string identity rather than per-site allele state.
#
# FILTERING CRITERIA (matched to single-mutation fitness pipeline):
#   ┌─────────────────────────────────────┬─────────────────────────────────────┐
#   │ MUTATION-LEVEL (is_excluded)        │ BRANCH-LEVEL (branch_excluded)      │
#   ├─────────────────────────────────────┼─────────────────────────────────────┤
#   │ 1. Site in sites_to_exclude         │ 1. Ambiguous parsimony (comma in    │
#   │    (params + site_mask + UShER)     │    translated_mat nt_mutations)     │
#   │ 2. Site out of site_include_range   │ 2. n_coding_muts > max_nt_mutations │
#   │ 3. In muts_to_exclude (conditional  │ 3. n_rev_to_ref > threshold         │
#   │    on exclude_ref_to_founder flag)  │ 4. n_rev_to_founder > threshold     │
#   │ 4. Is a reversion mutation (to ref  │                                     │
#   │    or to clade founder)             │ Branch thresholds counted on CODING │
#   │                                     │ mutations only (from translated_mat)│
#   │ Identical to count_mutations.R's    │ matching single-mutation pipeline.  │
#   │ exclude flag + reversion removal.   │                                     │
#   └─────────────────────────────────────┴─────────────────────────────────────┘
#
# KNOWN LIMITATIONS (BFS string-identity tracking):
#   The BFS tracks mutations by their full string (e.g., "A100G"), not by
#   per-site allele state. This causes two related artifacts at multi-hit sites:
#   1. Same-site pairs: Sequential substitutions (A100G → G100T) are recorded
#      as co-occurring mutations when they actually replace each other.
#      Flagged via pair_flag column; p_adj = NA for these pairs.
#   2. Back-mutation masking: A→G→A→G at one site causes the BFS setdiff to
#      drop the re-emergence as "convergent" when it is a true independent
#      event. This undercounts N_actual and inflates active_len for the
#      affected mutation. Requires ≥3 hits at one site on one root-to-tip
#      path — negligible under the rare-event assumption (probability ∝ (ρL)³).
#   Both arise from the same root cause and would be resolved by per-site
#   allele tracking in the BFS (not implemented; see Section 8 comments).
# =============================================================================
library(Biostrings)
library(tidyverse)
library(data.table)
library(ape)
library(yaml)
cat("=== K=2 Pair Counting ===\n")
# =============================================================================
# SECTION 1: Parameter loading
# =============================================================================
get_param <- function(name, default = NULL) {
  val <- snakemake@params[[name]]
  if (is.null(val) || length(val) == 0) return(default)
  return(val)
}
null_model              <- get_param("null_model", "node")  # NOTE: reserved for future use (not used in K=2)
fitness_pseudocount     <- get_param("fitness_pseudocount", 0.5)
sites_to_exclude_param  <- snakemake@params[["sites_to_exclude"]]
site_include_range      <- snakemake@params[["site_include_range"]]
exclude_ref_to_founder  <- snakemake@params[["exclude_ref_to_founder_muts"]]
max_nt_mutations        <- snakemake@params[["max_nt_mutations"]]
max_reversions_to_ref   <- snakemake@params[["max_reversions_to_ref"]]
max_reversions_to_founder <- snakemake@params[["max_reversions_to_clade_founder"]]
min_clade_samples       <- snakemake@params[["min_clade_samples"]]
pair_chunk_size         <- as.integer(get_param("pair_chunk_size", 500L))
# --- Input files ---
nt_mut_csv              <- snakemake@input[["nt_mut_csv"]]
translated_tsv          <- snakemake@input[["translated_tsv"]]
ref_fasta               <- snakemake@input[["ref_fasta"]]
clade_founder_fasta     <- snakemake@input[["clade_founder_fasta"]]
clade_founder_muts_csv  <- snakemake@input[["clade_founder_muts"]]
site_mask_csv           <- snakemake@input[["site_mask"]]
nwk_file                <- snakemake@input[["nwk"]]
usher_masked_sites_yaml <- snakemake@input[["usher_masked_sites"]]
ref_to_founder_muts_csv <- snakemake@input[["ref_to_founder_muts"]]
clade_founder_nts_csv  <- snakemake@input[["clade_founder_nts_csv"]]
if (is.null(ref_to_founder_muts_csv)) {
  ref_to_founder_muts_csv <- snakemake@input[["clade_founder_muts"]]
}
output_csv              <- snakemake@output[["csv"]]
clade                   <- snakemake@wildcards[["clade"]]
# --- Safe defaults for NULL params ---
# CRITICAL: as.integer(Inf) returns NA_integer_ in R, which silently
# disables comparisons (x > NA → NA → FALSE). Use .Machine$integer.max
# as the "no limit" sentinel instead.
if (is.null(max_nt_mutations))          { cat("WARNING: max_nt_mutations is NULL, using no limit\n");          max_nt_mutations <- .Machine$integer.max }
if (is.null(max_reversions_to_ref))     { cat("WARNING: max_reversions_to_ref is NULL, using no limit\n");     max_reversions_to_ref <- .Machine$integer.max }
if (is.null(max_reversions_to_founder)) { cat("WARNING: max_reversions_to_clade_founder is NULL, using no limit\n"); max_reversions_to_founder <- .Machine$integer.max }
if (is.null(min_clade_samples))         { cat("WARNING: min_clade_samples is NULL, using 0\n");           min_clade_samples <- 0 }
max_nt_mutations        <- if (is.infinite(max_nt_mutations)) .Machine$integer.max else as.integer(max_nt_mutations)
max_reversions_to_ref   <- if (is.infinite(max_reversions_to_ref)) .Machine$integer.max else as.integer(max_reversions_to_ref)
max_reversions_to_founder <- if (is.infinite(max_reversions_to_founder)) .Machine$integer.max else as.integer(max_reversions_to_founder)
min_clade_samples       <- as.integer(min_clade_samples)
cat(sprintf("Clade: %s\n", clade))
cat(sprintf("Branch cutoffs: max_nt_mutations=%s, max_rev_to_ref=%s, max_rev_to_founder=%s\n",
            max_nt_mutations, max_reversions_to_ref, max_reversions_to_founder))
cat(sprintf("Min clade samples: %d\n", min_clade_samples))
cat(sprintf("Pair chunk size: %d\n", pair_chunk_size))
# =============================================================================
# SECTION 2: Load sequences & build exclusion criteria
# =============================================================================
ref     <- as.character(readDNAStringSet(ref_fasta)[[1]])
founder <- as.character(readDNAStringSet(clade_founder_fasta)[[1]])
ref_len <- nchar(ref)
ref_alleles     <- strsplit(ref, "")[[1]]
founder_alleles <- strsplit(founder, "")[[1]]
cat("\n=== Building exclusion criteria ===\n")
# --- Site exclusions (three sources, unioned) ---
sites_to_exclude <- if (!is.null(sites_to_exclude_param) && length(sites_to_exclude_param) > 0) {
  as.integer(sites_to_exclude_param)
} else { integer(0) }
masked_sites <- as.integer(read_csv(site_mask_csv, show_col_types = FALSE)$site)
sites_to_exclude <- union(sites_to_exclude, masked_sites)
usher_masked_sites <- read_yaml(usher_masked_sites_yaml)
for (mask_name in names(usher_masked_sites)) {
  mask_dict <- usher_masked_sites[[mask_name]]
  if (clade %in% mask_dict$clades) {
    sites_to_exclude <- union(sites_to_exclude, mask_dict$sites)
  }
}
cat(sprintf("Total sites to exclude: %d\n", length(sites_to_exclude)))
# --- Mutation exclusions (conditional) ---
muts_to_exclude <- if (exclude_ref_to_founder) {
  read_csv(ref_to_founder_muts_csv, show_col_types = FALSE)$mutation
} else { character(0) }
range_start <- as.integer(site_include_range$start)
range_end   <- as.integer(site_include_range$end)
# --- Identify founder-divergent sites (vectorized) ---
valid_nt <- ref_alleles %in% c("A","C","G","T") & founder_alleles %in% c("A","C","G","T")
is_founder_site <- valid_nt & (ref_alleles != founder_alleles)
cat(sprintf("Founder-divergent sites: %d\n", sum(is_founder_site)))
# =============================================================================
# SECTION 3: 4-fold degenerate sites — from clade_founder_nts_csv
# =============================================================================
# S_x and is_4fold_site are derived from clade_founder_nts_csv using the
#   filter(four_fold_degenerate == TRUE)   ← NO site exclusions on S_x
#   n_distinct(site) per founder nt        ← deduplicate overlapping ORF rows
# Site exclusions are applied to M_xy (via is_valid_for_rates) not to S_x.
# =============================================================================
cat("\n=== Loading 4FD sites from clade_founder_nts_csv ===\n")
founder_nts_df <- read_csv(clade_founder_nts_csv, show_col_types = FALSE)
# S_x: n_distinct(site) per founder nt for 4FD sites, NO exclusions
fourfold_df <- founder_nts_df %>%
  filter(clade == !!clade, four_fold_degenerate == TRUE)
S_x_df <- fourfold_df %>%
  group_by(nt) %>%
  summarise(S_x = n_distinct(site), .groups = "drop")
S_x_named <- setNames(S_x_df$S_x, S_x_df$nt)
S_x_named <- S_x_named[c("A","C","G","T")]   # enforce order
# Guard: if founder has zero 4FD sites for a nucleotide, S_x = NA after subsetting.
# Set to 0 — mutations FROM that nucleotide will get rho = 0 (no neutral baseline).
S_x_named[is.na(S_x_named)] <- 0L
if (any(S_x_named == 0)) {
  missing_nts <- names(S_x_named)[S_x_named == 0]
  cat(sprintf("WARNING: Zero 4FD sites for founder nt(s): %s — rho for these will be 0\n",
              paste(missing_nts, collapse = ", ")))
}
sum_S      <- sum(S_x_named)
# CRITICAL: If no 4FD sites exist, parent_nt_frac = NaN and all rates become NaN.
if (sum_S == 0) {
  stop(sprintf("Clade %s: no 4-fold degenerate sites found — cannot compute neutral rates. Check clade_founder_nts_csv.", clade))
}
parent_nt_frac <- S_x_named / sum_S
# is_4fold_site: logical vector for M_xy filtering downstream
# Covers ALL 4FD sites (no exclusions) — exclusions applied in is_valid_for_rates
is_4fold_site <- logical(ref_len)
is_4fold_site[unique(fourfold_df$site)] <- TRUE
cat(sprintf("4FD sites (n_distinct): %d  |  sum_S=%d\n", sum(is_4fold_site), sum_S))
cat("S_x per founder nt:\n"); print(S_x_named)
# =============================================================================
# SECTION 4: Mutation-level filter functions
# =============================================================================
# --- Shared site extraction helper ---
parse_mutations <- function(mutations) {
  from_al <- substr(mutations, 1, 1)
  sites   <- as.integer(substr(mutations, 2, nchar(mutations) - 1))
  new_al  <- substr(mutations, nchar(mutations), nchar(mutations))
  valid   <- !is.na(sites) & sites > 0 & sites <= ref_len
  list(from_al = from_al, sites = sites, new_al = new_al, valid = valid)
}
#   exclude = (nt_site %in% sites_to_exclude) |
#             (nt_mutation %in% muts_to_exclude) |
#             (nt_site < site_include_range$start) |
#             (nt_site > site_include_range$end)
is_excluded <- function(mutations) {
  if (length(mutations) == 0) return(logical(0))
  p <- parse_mutations(mutations)
  result <- rep(TRUE, length(mutations))   # default: exclude invalid
  result[p$valid] <- (p$sites[p$valid] %in% sites_to_exclude) |
    (p$sites[p$valid] < range_start) |
    (p$sites[p$valid] > range_end) |
    (mutations[p$valid] %in% muts_to_exclude)
  return(result)
}
# --- Reversion detection ---
# Identifies mutations that revert to reference or clade founder allele.
# Two types:
#   1. Reversion to reference: new_al == ref_allele at a founder-divergent site
#      (founder ≠ ref, so mutating back to ref is a reversion)
#   2. Reversion to founder: from_al ≠ founder AND new_al == founder_allele
#      (e.g., after A100G on founder=A, a G100A reverting back to founder)
# These are real UShER events but are removed from pair_muts and branch
# lengths to focus pairing on novel forward substitutions.
is_reversion_mut <- function(mutations) {
  if (length(mutations) == 0) return(logical(0))
  p <- parse_mutations(mutations)
  result <- logical(length(mutations))
  v <- p$valid
  if (!any(v)) return(result)
  s <- p$sites[v]
  # Rev to ref: new_al == ref at founder-divergent site
  rev_ref <- p$new_al[v] == ref_alleles[s] &
    founder_alleles[s] != ref_alleles[s]
  # Rev to founder: from_al != founder AND new_al == founder
  rev_fdr <- p$from_al[v] != founder_alleles[s] &
    p$new_al[v] == founder_alleles[s]
  result[v] <- rev_ref | rev_fdr
  return(result)
}

is_valid_for_rates <- function(mutations) {
  # synonymous + 4FD + !excluded
  if (length(mutations) == 0) return(logical(0))
  p <- parse_mutations(mutations)
  # Batch synonymous lookup (faster than per-element vapply + exists)
  is_syno <- !vapply(
    mget(mutations, envir = synonymous_env, ifnotfound = list(NULL)),
    is.null, logical(1))
  result <- logical(length(mutations))
  result[p$valid] <- is_4fold_site[p$sites[p$valid]] &
    !is_excluded(mutations)[p$valid] &
    is_syno[p$valid]
  return(result)
}
# =============================================================================
# SECTION 5: Load CODING mutations from translated_mat
# =============================================================================
count_reversions <- function(mutations, alleles) {
  if (length(mutations) == 0) return(0L)
  p <- parse_mutations(mutations)
  sum(p$new_al[p$valid] == alleles[p$sites[p$valid]], na.rm = TRUE)
}
cat("\n=== Loading mutations (translated_mat as coding source) ===\n")
translated_mat <- read_tsv(translated_tsv, show_col_types = FALSE)
# --- Comma filter: ambiguous parsimony nodes ---
ambiguous_nodes <- translated_mat %>%
  filter(str_detect(nt_mutations, ",")) %>%
  pull(node_id) %>%
  as.character()
cat(sprintf("Ambiguous parsimony nodes (comma filter): %d\n", length(ambiguous_nodes)))
translated_clean <- translated_mat %>% filter(!str_detect(nt_mutations, ","))
# --- Build synonymous mutation set from translated_clean ---
cat("\n=== Building synonymous mutations set ===\n")
syno_rows <- vector("list", nrow(translated_clean))
for (.i in seq_len(nrow(translated_clean))) {
  .nt_s <- translated_clean$nt_mutations[.i]
  .aa_s <- translated_clean$aa_mutations[.i]
  if (is.na(.nt_s) || .nt_s == "") next
  .nts  <- trimws(strsplit(.nt_s, ";")[[1]])
  .aas  <- if (is.na(.aa_s) || .aa_s == "") rep("", length(.nts)) else
    trimws(strsplit(.aa_s, ";")[[1]])
  .n    <- min(length(.nts), length(.aas))
  if (.n == 0L) next
  .nts  <- .nts[seq_len(.n)]
  .aas  <- .aas[seq_len(.n)]
  .valid <- grepl("^[ACGT][0-9]+[ACGT]$", .nts)
  if (!any(.valid)) next
  .aa_part <- vapply(.aas, function(.a) {
    if (grepl(":", .a, fixed = TRUE)) strsplit(.a, ":", fixed = TRUE)[[1]][2] else .a
  }, character(1))
  .syno <- nchar(.aa_part) >= 2L &
    substr(.aa_part, 1L, 1L) == substr(.aa_part, nchar(.aa_part), nchar(.aa_part))
  syno_rows[[.i]] <- data.frame(
    nt_mutation = .nts[.valid],
    synonymous  = .syno[.valid],
    stringsAsFactors = FALSE
  )
}
.syno_df <- rbindlist(syno_rows[!vapply(syno_rows, is.null, logical(1))])
.syno_muts <- .syno_df %>%
  group_by(nt_mutation) %>%
  summarise(synonymous = all(synonymous), .groups = "drop") %>%
  filter(synonymous) %>%
  pull(nt_mutation)
synonymous_env <- new.env(hash = TRUE, parent = emptyenv(),
                          size = length(.syno_muts) + 1L)
for (.m in .syno_muts) assign(.m, TRUE, envir = synonymous_env)
rm(syno_rows, .syno_df, .syno_muts)
cat(sprintf("Synonymous mutations identified: %d\n",
            length(ls(synonymous_env))))
# --- Build per-node CODING mutation sets ---
# pair_muts now excludes BOTH is_excluded AND is_reversion_mut.
# This removes reversion mutations from pairing AND from branch lengths.
node_mutations_all <- translated_clean %>%
  mutate(
    node_label = as.character(node_id),
    is_ambiguous = FALSE,
    coding_list = map(nt_mutations, function(s) {
      if (is.na(s) || s == "") return(character(0))
      r <- str_trim(str_split(s, ";")[[1]])
      unique(r[grepl("^[ACGT]\\d+[ACGT]$", r)])
    }),
    pair_muts = map(coding_list, function(ms) {
      if (length(ms) == 0) return(character(0))
      ms[!is_excluded(ms) & !is_reversion_mut(ms)]
    }),
    n_pair_muts = map_int(pair_muts, length),
    rate_muts = map(coding_list, function(ms) {
      if (length(ms) == 0L) return(character(0))
      ms[is_valid_for_rates(ms)]   # synonymous + 4FD + !excluded
    }),
    n_rate_muts   = map_int(rate_muts, length),
    n_coding_muts = map_int(coding_list, length),
    n_rev_to_ref     = map_int(coding_list, ~count_reversions(.x, ref_alleles)),
    n_rev_to_founder = map_int(coding_list, ~count_reversions(.x, founder_alleles)),
    branch_excluded  =
      (n_coding_muts    > max_nt_mutations) |
      (n_rev_to_ref     > max_reversions_to_ref) |
      (n_rev_to_founder > max_reversions_to_founder)
  )
# --- Log reversion removal stats ---
cat("\n=== Reversion removal from pair_muts ===\n")
n_rev_removed <- sum(sapply(translated_clean$nt_mutations, function(s) {
  if (is.na(s) || s == "") return(0L)
  ms <- trimws(strsplit(s, ";")[[1]])
  ms <- unique(ms[grepl("^[ACGT]\\d+[ACGT]$", ms)])
  if (length(ms) == 0) return(0L)
  sum(!is_excluded(ms) & is_reversion_mut(ms))
}))
cat(sprintf("Reversion mutations removed from pair_muts: %d\n", n_rev_removed))
# --- Branch-level filtering ---
cat("\n=== Branch-level filtering ===\n")
n_excluded <- sum(node_mutations_all$branch_excluded)
cat(sprintf("Branches excluded: %d / %d (%.1f%%)\n",
            n_excluded, nrow(node_mutations_all),
            100 * n_excluded / max(1, nrow(node_mutations_all))))
excl_debug <- node_mutations_all %>%
  summarise(
    by_max_nt      = sum(n_coding_muts    > max_nt_mutations),
    by_rev_to_ref  = sum(n_rev_to_ref     > max_reversions_to_ref),
    by_rev_to_fdr  = sum(n_rev_to_founder > max_reversions_to_founder),
    by_any         = sum(branch_excluded),
    by_multiple    = sum(
      (n_coding_muts > max_nt_mutations) +
        (n_rev_to_ref  > max_reversions_to_ref) +
        (n_rev_to_founder > max_reversions_to_founder) > 1L
    )
  )
cat(sprintf("  by max_nt_mutations (%d):          %d\n", max_nt_mutations,         excl_debug$by_max_nt))
cat(sprintf("  by max_rev_to_ref (%d):            %d\n", max_reversions_to_ref,    excl_debug$by_rev_to_ref))
cat(sprintf("  by max_rev_to_founder (%d):        %d\n", max_reversions_to_founder,excl_debug$by_rev_to_fdr))
# Branch exclusion applies to BOTH pair counting AND rate estimation.
node_mutations_all <- node_mutations_all %>%
  mutate(
    pair_muts   = ifelse(branch_excluded, list(character(0)), pair_muts),
    n_pair_muts = map_int(pair_muts, length),
    rate_muts   = ifelse(branch_excluded, list(character(0)), rate_muts),
    n_rate_muts = map_int(rate_muts, length)
  )
# =============================================================================
# SECTION 6: Add NONCODING mutations from sample_paths (via setdiff)
# =============================================================================
if (!is.null(nt_mut_csv) && file.exists(nt_mut_csv)) {
  cat("\n=== Adding noncoding mutations (setdiff method) ===\n")

  nt_mutations_csv <- read_csv(nt_mut_csv, show_col_types = FALSE)
  node_id_col <- setdiff(names(nt_mutations_csv), "nt_mutations")[1]

  sample_rows <- nt_mutations_csv$nt_mutations[!is.na(nt_mutations_csv$nt_mutations) &
                                                 nchar(nt_mutations_csv$nt_mutations) > 10]
  delimiter_nt <- if (length(sample_rows) > 0 &&
                      any(grepl(";", sample_rows[1:min(50, length(sample_rows))]))) ";" else ","

  coding_set_per_node <- setNames(
    node_mutations_all$coding_list,
    node_mutations_all$node_label
  )

  excluded_node_set <- node_mutations_all$node_label[node_mutations_all$branch_excluded]
  excluded_node_set <- union(excluded_node_set, ambiguous_nodes)

  noncoding_per_node <- nt_mutations_csv %>%
    mutate(node_label = as.character(.data[[node_id_col]])) %>%
    filter(node_label %in% node_mutations_all$node_label) %>%
    filter(!(node_label %in% excluded_node_set)) %>%
    mutate(
      all_muts = map(nt_mutations, function(s) {
        if (is.na(s) || s == "") return(character(0))
        r <- str_trim(str_split(s, fixed(delimiter_nt))[[1]])
        unique(r[grepl("^[ACGT]\\d+[ACGT]$", r)])
      }),
      coding_from_mat = map(node_label, function(nid) {
        m <- coding_set_per_node[[nid]]
        if (is.null(m)) character(0) else m
      }),
      noncoding_muts = map2(all_muts, coding_from_mat, setdiff),
      noncoding_filtered = map(noncoding_muts, function(ms) {
        if (length(ms) == 0) return(character(0))
        ms[!is_excluded(ms) & !is_reversion_mut(ms)]
      })
    )

  noncoding_lookup <- setNames(
    noncoding_per_node$noncoding_filtered,
    noncoding_per_node$node_label
  )

  node_mutations_all <- node_mutations_all %>%
    mutate(
      pair_muts = map2(pair_muts, node_label, function(pm, nid) {
        nc <- noncoding_lookup[[nid]]
        if (is.null(nc) || length(nc) == 0) return(pm)
        union(pm, nc)
      }),
      n_pair_muts = map_int(pair_muts, length)
    )

  n_noncoding_added <- sum(sapply(noncoding_per_node$noncoding_filtered, length))
  cat(sprintf("Noncoding mutations added to pairing: %d\n", n_noncoding_added))
} else {
  cat("\n=== No nt_mut_csv provided — coding pairs only ===\n")
}
# --- Extract named vectors for tree traversal ---
node_labels_all     <- node_mutations_all$node_label
branch_muts_pair    <- setNames(node_mutations_all$pair_muts, node_labels_all)
branch_clean_counts <- setNames(node_mutations_all$n_pair_muts, node_labels_all)
all_pair_muts <- unlist(branch_muts_pair)
all_pair_muts <- all_pair_muts[grepl("^[ACGT]\\d+[ACGT]$", all_pair_muts)]
cat(sprintf("Total pair mutations (coding+noncoding, no reversions): %d\n", length(all_pair_muts)))
# =============================================================================
# SECTION 7: Parse tree & min_clade_samples check
# =============================================================================
tree <- read.tree(nwk_file)
n_tips <- length(tree$tip.label); n_internal <- tree$Nnode; n_nodes <- n_internal + n_tips
cat(sprintf("\nTree: %d tips, %d internal nodes\n", n_tips, n_internal))
# --- min_clade_samples gate ---
if (n_tips < min_clade_samples) {
  cat(sprintf("WARNING: Clade has %d tips < min_clade_samples (%d) — skipping.\n",
              n_tips, min_clade_samples))
  empty_cols <- c("pair_id", "mutation1", "mutation2", "T_A", "T_B",
                  "rho_A", "rho_B", "E_AB", "N_A_to_AB", "N_B_to_AB", "N_actual",
                  "delta_fitness_c", "p_value", "p_adj", "epistasis_direction",
                  "n_emergences_A", "n_emergences_B", "min_emergences",
                  "site1", "site2", "distance", "same_site", "pair_flag",
                  "frac_A", "frac_B", "min_frac", "pair_quality")
  fwrite(setNames(data.table(matrix(nrow = 0, ncol = length(empty_cols))), empty_cols), output_csv)
  cat(sprintf("Written empty results: %s\n", output_csv))
  cat("=== DONE (below min_clade_samples) ===\n")
  quit(save = "no", status = 0)
}
node_names <- character(n_nodes)
node_names[(n_internal + 1):n_nodes] <- tree$tip.label
if (!is.null(tree$node.label) && length(tree$node.label) == n_internal) {
  node_names[1:n_internal] <- tree$node.label
} else {
  node_names[1:n_internal] <- paste0("internal_", seq_len(n_internal))
}
parent_of <- rep(NA_integer_, n_nodes)
parent_of[tree$edge[, 2]] <- tree$edge[, 1]
children_of <- vector("list", n_nodes)
for (i in seq_len(nrow(tree$edge))) {
  p <- tree$edge[i, 1]; ch <- tree$edge[i, 2]
  children_of[[p]] <- c(children_of[[p]], ch)
}
root_idx <- which(is.na(parent_of))[1]
# branch_pair_counts: number of non-excluded, non-reversion pair mutations
# per branch (pre-BFS). This serves as the branch length in mutation-count units.
branch_pair_counts <- setNames(numeric(n_nodes), node_names)
for (i in seq_len(nrow(tree$edge))) {
  ci <- tree$edge[i, 2]; nn <- node_names[ci]
  branch_pair_counts[nn] <- if (nn %in% names(branch_clean_counts)) branch_clean_counts[[nn]] else 0
}
# BFS order (root → tips)
bfs_order <- integer(n_nodes); bfs_order[1] <- root_idx
head_ptr <- 1L; tail_ptr <- 1L
while (head_ptr <= tail_ptr) {
  nd <- bfs_order[head_ptr]; head_ptr <- head_ptr + 1L
  kids <- children_of[[nd]]
  if (!is.null(kids)) for (k in kids) { tail_ptr <- tail_ptr + 1L; bfs_order[tail_ptr] <- k }
}
# =============================================================================
# SECTION 8: BFS genotype reconstruction (BEFORE rate computation)
# =============================================================================
cat("\n=== BFS genotype reconstruction ===\n")
inherited_set <- vector("list", n_nodes)
active_set    <- vector("list", n_nodes)
inherited_set[[root_idx]] <- character(0)
active_set[[root_idx]]    <- character(0)
# BFS genotype reconstruction: root→tips
if (tail_ptr >= 2L) {
  for (idx in seq.int(2L, tail_ptr)) {
    node <- bfs_order[idx]; p <- parent_of[node]; nname <- node_names[node]
    raw_gains <- if (nname %in% names(branch_muts_pair)) branch_muts_pair[[nname]] else character(0)
    inherited_set[[node]] <- active_set[[p]]
    gains <- setdiff(raw_gains, active_set[[p]])
    branch_muts_pair[[nname]] <- gains
    active_set[[node]] <- union(active_set[[p]], gains)
  }
}
# --- Branch lengths: use PRE-BFS (original UShER branch lengths, excluding reversions) ---
# BFS setdiff is for GENOTYPE TRACKING only (active_set, inherited_set, gains).
# branch_len_clean = branch_pair_counts (pre-BFS, reversions already excluded).
branch_len_clean <- branch_pair_counts
# Count convergent removals for logging (genotype tracking only)
n_convergent_removed <- 0L
for (i in seq_len(nrow(tree$edge))) {
  ci <- tree$edge[i, 2]; nn <- node_names[ci]
  post_bfs_len <- if (nn %in% names(branch_muts_pair)) length(branch_muts_pair[[nn]]) else 0
  pre_bfs_len  <- branch_pair_counts[nn]
  if (post_bfs_len < pre_bfs_len) {
    n_convergent_removed <- n_convergent_removed + as.integer(pre_bfs_len - post_bfs_len)
  }
}
subtree_len <- numeric(n_nodes)
if (tail_ptr >= 1L) {
  for (idx in seq.int(tail_ptr, 1L)) {
    node <- bfs_order[idx]; nname <- node_names[node]
    kids <- children_of[[node]]
    subtree_len[node] <- branch_len_clean[nname] +
      if (!is.null(kids)) sum(subtree_len[kids]) else 0
  }
}
L_total <- sum(branch_len_clean, na.rm = TRUE)
cat(sprintf("Convergent mutations (genotype tracking only): %d\n", n_convergent_removed))
cat(sprintf("L_total (pre-BFS, reversions excluded): %.0f\n", L_total))
# =============================================================================
# SECTION 9: Collect rate_muts — PRE-BFS
# =============================================================================
cat("\n=== Collecting rate mutations (pre-BFS) ===\n")
all_rate_muts <- unlist(node_mutations_all$rate_muts)
all_rate_muts <- all_rate_muts[grepl("^[ACGT][0-9]+[ACGT]$", all_rate_muts)]
cat(sprintf("4FD synonymous rate mutations (pre-BFS): %d\n", length(all_rate_muts)))
cat(sprintf("M_xy and L_total both pre-BFS — fully aligned, no gap.\n"))
all_types <- as.vector(outer(c("A","C","G","T"), c("A","C","G","T"), paste0))
all_types <- all_types[substr(all_types,1,1) != substr(all_types,2,2)]
# =============================================================================
# SECTION 10: Mutation spectrum & rates (pre-BFS)
# =============================================================================
cat("\n=== Mutation spectrum & rates (pre-BFS) ===\n")
if (length(all_rate_muts) > 0L) {
  cls_rate <- paste0(substr(all_rate_muts, 1L, 1L),
                     substr(all_rate_muts, nchar(all_rate_muts), nchar(all_rate_muts)))
} else { cls_rate <- character(0) }
M_xy <- table(factor(cls_rate, levels = all_types))
total_count <- sum(M_xy)
r_xy <- setNames(numeric(length(M_xy)), names(M_xy))
for (.cls in names(M_xy)) {
  .anc <- substr(.cls, 1L, 1L)
  r_xy[.cls] <- if (parent_nt_frac[.anc] > 0 && total_count > 0)
    (M_xy[.cls] / total_count) / parent_nt_frac[.anc] else 0
}
expected_counts <- sum(sapply(c("A","C","G","T"), function(.n)
  S_x_named[.n] * sum(r_xy[substr(names(r_xy),1,1) == .n])))
T_factor <- if (expected_counts > 0) total_count / expected_counts else 1.0
cat(sprintf("total_count=%d  sum_S=%d  T_factor=%.6f\n",
            total_count, sum_S, T_factor))
rho_xy <- if (L_total > 0) r_xy * T_factor / L_total else r_xy * 0
cat("rho_xy (per branch-unit):\n"); print(rho_xy)
# --- Integer mappings for speed ---
all_distinct_pair <- unique(unlist(active_set))
mut_to_int <- setNames(seq_along(all_distinct_pair), all_distinct_pair)
n_distinct_muts <- length(all_distinct_pair)
cat(sprintf("Distinct mutations on tree (no reversions): %d\n", n_distinct_muts))
# Early exit: need at least 2 mutations to form any pair
if (n_distinct_muts < 2) {
  cat("WARNING: Fewer than 2 distinct mutations on tree — no pairs to compute.\n")
  empty_results <- data.table(
    pair_id = character(0), mutation1 = character(0), mutation2 = character(0),
    T_A = numeric(0), T_B = numeric(0), rho_A = numeric(0), rho_B = numeric(0),
    E_AB = numeric(0), N_A_to_AB = numeric(0), N_B_to_AB = numeric(0),
    N_actual = numeric(0), delta_fitness_c = numeric(0),
    p_value = numeric(0), p_adj = numeric(0), epistasis_direction = character(0),
    n_emergences_A = integer(0), n_emergences_B = integer(0), min_emergences = integer(0),
    site1 = integer(0), site2 = integer(0), distance = integer(0), same_site = logical(0),
    pair_flag = character(0),
    frac_A = numeric(0), frac_B = numeric(0), min_frac = numeric(0),
    pair_quality = character(0)
  )
  fwrite(empty_results, output_csv)
  cat(sprintf("Written empty results: %s\n", output_csv))
  cat("=== DONE (no pairs) ===\n")
  quit(save = "no", status = 0)
}
rho_lookup <- setNames(sapply(all_distinct_pair, function(m) {
  rho_xy[paste0(substr(m, 1, 1), substr(m, nchar(m), nchar(m)))]
}), all_distinct_pair)
inherited_int <- lapply(inherited_set, function(ms) {
  if (length(ms) == 0) integer(0) else mut_to_int[ms]
})
active_int <- lapply(active_set, function(ms) {
  if (length(ms) == 0) integer(0) else mut_to_int[ms]
})
branch_muts_int <- lapply(branch_muts_pair, function(ms) {
  if (length(ms) == 0) integer(0)
  else { i <- match(ms, all_distinct_pair); i[!is.na(i)] }
})
# =============================================================================
# RATE CHECK
# =============================================================================
cat("\n=== RATE CHECK (rates_by_clade.csv) ===\n")
rate_check <- data.frame(
  mut_type    = names(r_xy),
  S_x         = as.integer(S_x_named[substr(names(r_xy),1,1)]),
  M_xy        = as.integer(M_xy),
  r_xy        = round(as.numeric(r_xy), 6),
  rho_xy      = signif(as.numeric(rho_xy), 6),
  stringsAsFactors = FALSE
)
print(rate_check, row.names = FALSE)
cat(sprintf("L_total=%.0f  |  4FD syno muts=%d  |  T_factor=%.6f\n",
            L_total, length(all_rate_muts), T_factor))
cat("=== END RATE CHECK ===\n")
# =============================================================================
# SECTION 11: Main pass — active_len, coexist, formation events
# =============================================================================
cat("\n=== Main pass ===\n")
active_len <- numeric(n_distinct_muts)
est_pairs <- as.integer(min(n_distinct_muts * (n_distinct_muts - 1) / 2, 5e6))
coexist_env   <- new.env(hash = TRUE, parent = emptyenv(), size = est_pairs)
env_N_A_to_AB <- new.env(hash = TRUE, parent = emptyenv(), size = est_pairs)
env_N_B_to_AB <- new.env(hash = TRUE, parent = emptyenv(), size = est_pairs)
get0_num <- function(env, key) { v <- get0(key, envir = env); if (is.null(v)) 0 else v }
add_to_env <- function(env, key, val) { assign(key, get0_num(env, key) + val, envir = env) }
total_formation_events <- 0
pb_interval <- max(1L, tail_ptr %/% 10L)
for (idx in seq_len(tail_ptr)) {
  node <- bfs_order[idx]; nname <- node_names[node]
  tb <- branch_len_clean[nname]; st <- subtree_len[node]
  act <- active_int[[node]]; inh <- inherited_int[[node]]
  gained <- if (nname %in% names(branch_muts_int)) branch_muts_int[[nname]] else integer(0)

  if (length(act) > 0 && tb > 0) active_len[act] <- active_len[act] + tb

  if (length(gained) > 0 && length(inh) > 0 && st > 0) {
    for (G in gained) {
      for (I in inh) {
        if (I == G) next
        a <- min(I, G); b <- max(I, G)
        key <- paste0(a, ";", b)
        if (I < G) add_to_env(env_N_A_to_AB, key, 1L) else add_to_env(env_N_B_to_AB, key, 1L)
        total_formation_events <- total_formation_events + 1
        add_to_env(coexist_env, key, st)
      }
    }
  }
  if (idx %% pb_interval == 0) cat(sprintf("  Progress: %d / %d nodes\n", idx, tail_ptr))
}
# --- Pre-compute emergence counts (needed per chunk) ---
emergence_counts <- integer(n_distinct_muts)
for (i in seq_len(nrow(tree$edge))) {
  ci <- tree$edge[i, 2]; nn <- node_names[ci]
  gains <- if (nn %in% names(branch_muts_int)) branch_muts_int[[nn]] else integer(0)
  if (length(gains) > 0) {
    for (g in gains) emergence_counts[g] <- emergence_counts[g] + 1L
  }
}
# --- Pre-extract populated hash keys for join-based lookups ---
cat("\n=== Pre-extracting hash env keys for chunked assembly ===\n")
coexist_keys <- ls(coexist_env)
if (length(coexist_keys) > 0) {
  coexist_dt <- data.table(
    pair_key = coexist_keys,
    coexist  = vapply(coexist_keys, function(k) get(k, envir = coexist_env),
                      numeric(1), USE.NAMES = FALSE)
  )
  setkey(coexist_dt, pair_key)
} else {
  coexist_dt <- data.table(pair_key = character(0), coexist = numeric(0))
  setkey(coexist_dt, pair_key)
}
n_a_keys <- ls(env_N_A_to_AB)
if (length(n_a_keys) > 0) {
  n_a_dt <- data.table(
    pair_key  = n_a_keys,
    N_A_to_AB = vapply(n_a_keys, function(k) get(k, envir = env_N_A_to_AB),
                       numeric(1), USE.NAMES = FALSE)
  )
  setkey(n_a_dt, pair_key)
} else {
  n_a_dt <- data.table(pair_key = character(0), N_A_to_AB = numeric(0))
  setkey(n_a_dt, pair_key)
}
n_b_keys <- ls(env_N_B_to_AB)
if (length(n_b_keys) > 0) {
  n_b_dt <- data.table(
    pair_key  = n_b_keys,
    N_B_to_AB = vapply(n_b_keys, function(k) get(k, envir = env_N_B_to_AB),
                       numeric(1), USE.NAMES = FALSE)
  )
  setkey(n_b_dt, pair_key)
} else {
  n_b_dt <- data.table(pair_key = character(0), N_B_to_AB = numeric(0))
  setkey(n_b_dt, pair_key)
}
# Free hash envs — no longer needed after extraction
rm(coexist_env, env_N_A_to_AB, env_N_B_to_AB, coexist_keys, n_a_keys, n_b_keys)
gc()
# =============================================================================
# SECTION 12: Chunked pair assembly & statistics
# =============================================================================
# Instead of building ALL n*(n-1)/2 pairs at once, process in chunks of
# pair_chunk_size mutations (by the first index). Each chunk generates pairs
# for mutations i in [chunk_start, chunk_end] with all j > i.
# Memory is O(chunk_size * n_distinct_muts) instead of O(n_distinct_muts^2).
#
# Per chunk: compute T_A, T_B, E_AB, N_actual, delta, p_value, pair_flag,
# pair_quality. Write to temp file. Collect p_values for BH correction.
# =============================================================================
cat("\n=== Chunked pair assembly ===\n")
n_total_pairs <- as.numeric(n_distinct_muts) * (n_distinct_muts - 1) / 2
cat(sprintf("Distinct mutations: %d  ->  all pairs: %.0f\n", n_distinct_muts, n_total_pairs))
cat(sprintf("Processing in chunks of %d mutations\n", pair_chunk_size))
# Collectors for BH correction across all chunks
all_p_values  <- numeric(0)
all_same_site <- logical(0)
chunk_files   <- character(0)
tmp_dir       <- tempdir()
total_formation_check <- 0
n_chunk <- 0L
for (chunk_start in seq(1L, n_distinct_muts - 1L, by = pair_chunk_size)) {
  chunk_end <- min(chunk_start + pair_chunk_size - 1L, n_distinct_muts - 1L)
  n_chunk <- n_chunk + 1L

  # Build index pairs for this chunk: i in [chunk_start, chunk_end], j > i
  i_range <- chunk_start:chunk_end
  ii <- rep(i_range, times = n_distinct_muts - i_range)
  jj <- unlist(lapply(i_range, function(x) seq.int(x + 1L, n_distinct_muts)))

  chunk_keys <- paste0(ii, ";", jj)

  chunk_dt <- data.table(
    pair_key  = chunk_keys,
    mutation1 = all_distinct_pair[ii],
    mutation2 = all_distinct_pair[jj],
    m1_idx    = ii,
    m2_idx    = jj
  )
  rm(ii, jj, chunk_keys)

  # Merge coexist
  chunk_dt <- merge(chunk_dt, coexist_dt, by = "pair_key", all.x = TRUE)
  chunk_dt[is.na(coexist), coexist := 0]

  # T_A, T_B, rho, E_AB
  chunk_dt[, T_A  := pmax(0, active_len[m1_idx] - coexist)]
  chunk_dt[, T_B  := pmax(0, active_len[m2_idx] - coexist)]
  chunk_dt[, rho_A := rho_lookup[mutation1]]
  chunk_dt[, rho_B := rho_lookup[mutation2]]
  chunk_dt[, E_AB  := rho_B * T_A + rho_A * T_B]

  # N counts
  chunk_dt <- merge(chunk_dt, n_a_dt, by = "pair_key", all.x = TRUE)
  chunk_dt <- merge(chunk_dt, n_b_dt, by = "pair_key", all.x = TRUE)
  chunk_dt[is.na(N_A_to_AB), N_A_to_AB := 0]
  chunk_dt[is.na(N_B_to_AB), N_B_to_AB := 0]
  chunk_dt[, N_actual := N_A_to_AB + N_B_to_AB]
  total_formation_check <- total_formation_check + sum(chunk_dt$N_actual)

  # Delta fitness
  chunk_dt[, delta_fitness_c := log((N_actual + fitness_pseudocount) / (E_AB + fitness_pseudocount))]

  # Site info
  chunk_dt[, site1     := as.integer(substr(mutation1, 2, nchar(mutation1) - 1))]
  chunk_dt[, site2     := as.integer(substr(mutation2, 2, nchar(mutation2) - 1))]
  chunk_dt[, distance  := abs(site2 - site1)]
  chunk_dt[, pair_id   := paste0(mutation1, ";", mutation2)]
  chunk_dt[, same_site := (site1 == site2)]

  # pair_flag: only "same_site" or "none" (reversions already removed)
  chunk_dt[, pair_flag := fifelse(same_site, "same_site", "none")]

  # Emergence counts
  chunk_dt[, n_emergences_A := emergence_counts[m1_idx]]
  chunk_dt[, n_emergences_B := emergence_counts[m2_idx]]
  chunk_dt[, min_emergences := pmin(n_emergences_A, n_emergences_B)]

  # Poisson test
  chunk_dt[, p_upper := ifelse(E_AB > 0,
                               ppois(N_actual - 1L, E_AB, lower.tail = FALSE),
                               ifelse(N_actual > 0, 0, 1))]
  chunk_dt[, p_lower := ifelse(E_AB > 0,
                               ppois(N_actual, E_AB, lower.tail = TRUE),
                               1)]
  chunk_dt[, p_value := pmin(1, 2 * pmin(p_upper, p_lower))]
  chunk_dt[, epistasis_direction := fcase(
    p_upper < p_lower, "synergistic",
    p_lower < p_upper, "antagonistic",
    default = "neutral"
  )]
  chunk_dt[, c("p_upper", "p_lower") := NULL]

  # Tree-fraction quality
  chunk_dt[, frac_A := T_A / L_total]
  chunk_dt[, frac_B := T_B / L_total]
  chunk_dt[, min_frac := pmin(frac_A, frac_B)]
  chunk_dt[, pair_quality := fcase(
    min_frac >= 0.01,  "major",
    min_frac >= 0.001, "minor",
    default           = "trivial"
  )]

  # Collect p_values for BH correction
  all_p_values  <- c(all_p_values, chunk_dt$p_value)
  all_same_site <- c(all_same_site, chunk_dt$same_site)

  # Select output columns and write to temp file
  chunk_out <- chunk_dt[, .(
    pair_id, mutation1, mutation2, T_A, T_B,
    rho_A, rho_B, E_AB, N_A_to_AB, N_B_to_AB, N_actual,
    delta_fitness_c, p_value, epistasis_direction,
    n_emergences_A, n_emergences_B, min_emergences,
    site1, site2, distance, same_site, pair_flag,
    frac_A, frac_B, min_frac, pair_quality
  )]

  tmp_file <- file.path(tmp_dir, sprintf("k2_chunk_%06d.csv", chunk_start))
  fwrite(chunk_out, tmp_file)
  chunk_files <- c(chunk_files, tmp_file)

  rm(chunk_dt, chunk_out)
  if (n_chunk %% 10L == 0L) gc()

  if (n_chunk %% 5L == 0L || chunk_start + pair_chunk_size > n_distinct_muts) {
    cat(sprintf("  Chunk %d: mutations %d-%d done (%.1f%%)\n",
                n_chunk, chunk_start, chunk_end,
                100 * min(chunk_end + 1, n_distinct_muts) / n_distinct_muts))
  }
}
cat(sprintf("Wrote %d chunk files\n", length(chunk_files)))
# =============================================================================
# SECTION 13: BH correction & final output
# =============================================================================
cat("\n=== BH correction across all chunks ===\n")
n_all_pairs <- length(all_p_values)
cat(sprintf("Total pairs across chunks: %d\n", n_all_pairs))
# BH correction on non-same-site pairs only
p_adj_all <- rep(NA_real_, n_all_pairs)
non_ss_idx <- which(!all_same_site)
if (length(non_ss_idx) > 0) {
  p_adj_all[non_ss_idx] <- p.adjust(all_p_values[non_ss_idx], method = "BH")
}
rm(all_p_values, all_same_site)
# --- Assemble final output from chunks ---
cat("Assembling final output...\n")
offset <- 0L
first_chunk <- TRUE
for (cf in chunk_files) {
  chunk <- fread(cf)
  n_rows <- nrow(chunk)
  chunk[, p_adj := p_adj_all[(offset + 1L):(offset + n_rows)]]
  # Sort by descending N_actual within chunk
  setorder(chunk, -N_actual)
  fwrite(chunk, output_csv, append = !first_chunk, col.names = first_chunk)
  first_chunk <- FALSE
  offset <- offset + n_rows
  rm(chunk)
  file.remove(cf)
}
gc()
cat(sprintf("Written: %s\n", output_csv))
# =============================================================================
# SECTION 14: Validation
# =============================================================================
cat("\n=== Validation ===\n")
# Check 1: Sum(N_actual) == total_formation_events
cat(sprintf("Check 1: Sum(N_actual) = %d, formation_events = %d  %s\n",
            total_formation_check, total_formation_events,
            if (total_formation_check == total_formation_events) "OK" else "MISMATCH!"))
# Check 2: No mutation active longer than entire tree
max_active <- if (length(active_len) > 0) max(active_len) else 0
cat(sprintf("Check 2: Max active_len = %.0f, L_total = %.0f  %s\n",
            max_active, L_total,
            if (max_active <= L_total + 1e-6) "OK" else "EXCEEDS!"))
# Check 3: Verify chunk count matches expected
cat(sprintf("Check 3: Total pairs written = %d, expected = %.0f  %s\n",
            offset, n_total_pairs,
            if (offset == n_total_pairs) "OK" else "MISMATCH!"))
# Check 4: pair_flag — only same_site and none exist
cat(sprintf("Check 4: same_site pairs in BH = %d, non-same-site = %d, total = %d  %s\n",
            n_all_pairs - length(non_ss_idx), length(non_ss_idx), n_all_pairs,
            if (n_all_pairs == offset) "OK" else "MISMATCH"))
# Check 5: Rate consistency
cat(sprintf("Check 5: T_factor = %.6f\n", T_factor))
# =============================================================================
# Summary
# =============================================================================
# Re-read a small sample for summary stats (avoid loading entire file)
cat("\n=== Summary ===\n")
cat(sprintf("L_total:              %.0f (reversions excluded)\n", L_total))
cat(sprintf("Distinct mutations:   %d (no reversions)\n", n_distinct_muts))
cat(sprintf("Reversion mutations removed: %d\n", n_rev_removed))
cat(sprintf("Total pairs:          %.0f\n", n_total_pairs))
cat(sprintf("Formation events:     %d\n", total_formation_events))
cat(sprintf("Chunks processed:     %d (chunk_size=%d)\n", n_chunk, pair_chunk_size))
cat(sprintf("p_adj < 0.05 (BH, non-same-site): %d\n",
            sum(p_adj_all < 0.05, na.rm = TRUE)))
cat(sprintf("Emergence count distribution (per mutation):\n"))
cat(sprintf("  1 emergence:   %d mutations (%.1f%%)\n",
            sum(emergence_counts == 1),
            100 * sum(emergence_counts == 1) / max(1, n_distinct_muts)))
cat(sprintf("  2 emergences:  %d mutations (%.1f%%)\n",
            sum(emergence_counts == 2),
            100 * sum(emergence_counts == 2) / max(1, n_distinct_muts)))
cat(sprintf("  >=3 emergences: %d mutations (%.1f%%)\n",
            sum(emergence_counts >= 3),
            100 * sum(emergence_counts >= 3) / max(1, n_distinct_muts)))
rm(p_adj_all, non_ss_idx)
cat("=== DONE ===\n")
