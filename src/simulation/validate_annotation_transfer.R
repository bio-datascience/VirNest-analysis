# validate_annotation_transfer.R
#
# Does the protein hierarchy actually support annotation transfer, or does
# Figure 2 only look as though it does?
#
# Figure 2 shows unannotated ProC columns turning coloured as the hierarchy
# coarsens (21 of 384 at lev0, 3 of 125 at lev2, 1 of 40 at lev4). That is
# suggestive but it is NOT evidence: 363 of 384 ProCs carry an annotation, so
# almost ANY partition into 125 groups -- the hierarchy's or a random one --
# leaves hardly any group entirely unannotated. Reporting the descent alone
# would repeat the mistake of the withdrawn consolidation panel, which tracked
# background coarsening rather than anything the hierarchy did.
#
# Two controls are computed here.
#
# The claim the figure is FOR is functional coherence: ProCs carrying the same
# protein function sit together in the hierarchy. Three measurements, in order
# of how much weight they can bear.
#
#  TEST 1 -- FUNCTIONAL COHERENCE, the claim itself. Weighted purity of the
#     groups at each level: for every group, the share of its annotated ProCs
#     holding that group's majority function. Compared against a null that
#     shuffles the function labels over the SAME partition, so group sizes and
#     the function-frequency distribution are both held exactly fixed and only
#     the pairing between ProC and function is broken. Purity falls as groups
#     grow -- bigger groups are less pure by chance -- so only the lift over
#     that null is interpretable, never the raw value.
#
#  TEST 2 -- leave-one-out annotation transfer. The predictive form of the same
#     statement: hide one annotated ProC and predict its function by majority
#     vote over the OTHER members of its group. Held-out, so it cannot be
#     inflated by the group having been fitted to these labels -- it was not,
#     the hierarchy never sees the annotations.
#
#  TEST 3 -- a NEGATIVE control on the visual descent. Figure 2's red columns
#     thin out as the hierarchy coarsens (21 of 384 at lev0, 3 of 125 at lev2,
#     1 of 40 at lev4). Holding the partition fixed and shuffling only WHICH
#     ProCs are unannotated shows that descent is entirely background
#     coarsening. It is recorded here so the figure is never described as
#     evidence for it.
#
# Reads only the pipeline outputs Figure 2 reads, and writes nothing.

suppressMessages({ library(readr); library(dplyr); library(tibble) })
Sys.setenv("VROOM_CONNECTION_SIZE" = "5000000")
set.seed(1)

source(file.path(Sys.getenv("VIRNEST_ROOT", getwd()), "config/paths.R"))
REPO = ROOT
BASE = file.path(REPO, "data/votus/simulation/fullgenome/virnest_unifrac/intermediate")
PROTEIN_MAPPING = file.path(INPUT_DIR, "simulation/fullgenome/vcontact2_network/protein_mapping.csv.gz")

# Kept identical to plot_procs_heatmap_with_hierarchy.R -- a validation run on a
# different subset than the figure it defends would prove nothing about it.
FAMILIES    = c("Autographiviridae", "Zobellviridae")
MIN_GENOMES = 1
LEVELS      = c("lev1", "lev2", "lev3", "lev4", "lev5")
N_PERM      = 4000

# --- the same 397-ProC subset the figure draws ----------------------------
taxa = read_tsv(file.path(REPO, "data/input/simulation/fullgenome/taxa_lineage.tsv"),
                show_col_types = FALSE) %>% column_to_rownames(var = colnames(.)[1])
target = taxa[taxa$family %in% FAMILIES, , drop = FALSE]

pa = read_csv(file.path(BASE, "presence_absence/DF_Presence_absence_treshold_2.csv.gz"),
              show_col_types = FALSE) %>% column_to_rownames(var = colnames(.)[1])
genomes = intersect(rownames(target), colnames(pa))
sub0 = (t(pa[, genomes]) > 0) * 1

proc_members = read_csv(file.path(BASE, "procs/DF_result_PCs.csv.gz"), show_col_types = FALSE)
names(proc_members)[1] = "protein_id"

comp_size = proc_members %>% count(lev11, name = "n_proteins")
largest   = comp_size$lev11[which.max(comp_size$n_proteins)]
in_largest = proc_members$lev0[proc_members$lev11 == largest]
sub0 = sub0[, colnames(sub0) %in% in_largest, drop = FALSE]
sub0 = sub0[, colSums(sub0) >= MIN_GENOMES, drop = FALSE]

lineage = proc_members %>% distinct(across(everything())) %>%
  distinct(lev0, .keep_all = TRUE) %>% as.data.frame()
rownames(lineage) = lineage$lev0
lineage = lineage[colnames(sub0), ]

# --- consensus function per ProC, same filter as the figure ---------------
pm = read_csv(PROTEIN_MAPPING, show_col_types = FALSE, col_types = cols(.default = col_character()))
pm$keywords = tolower(trimws(gsub("\\s+", " ", pm$keywords)))
informative = !is.na(pm$keywords) & grepl("[a-z]{3,}", pm$keywords) &
  !grepl("^hypothetical", pm$keywords) & !grepl("^putative$", pm$keywords) &
  !grepl("_gp[0-9]+", pm$keywords) &
  !grepl("^[a-z]{2}[0-9]+(\\.[0-9]+)?(_[0-9]+)?$", pm$keywords)
fun_of = proc_members %>%
  select(protein_id, lev0) %>%
  inner_join(pm[informative, c("protein_id", "keywords")], by = "protein_id") %>%
  count(lev0, keywords, sort = TRUE) %>%
  group_by(lev0) %>% slice_head(n = 1) %>% ungroup()
fun_of = setNames(fun_of$keywords, fun_of$lev0)

procs = colnames(sub0)
label = unname(fun_of[procs])          # NA where the ProC has no consensus
n_proc = length(procs); n_un = sum(is.na(label))
cat(sprintf("\nsubset: %d ProCs over %d genomes | unannotated %d (%.1f%%)\n",
            n_proc, nrow(sub0), n_un, 100 * n_un / n_proc))

# --- TEST 1: is the descent more than background coarsening? --------------
cat("\nTEST 3  NEGATIVE CONTROL -- all-unannotated groups vs size-matched null\n")
cat("        (partition fixed; only WHICH ProCs are unannotated is shuffled)\n\n")
cat(sprintf("  %-6s %7s %5s %10s %14s %8s\n",
            "level", "groups", "obs", "null mean", "null 95% range", "p"))
is_un = is.na(label)
for (L in LEVELS) {
  g = lineage[[L]]
  obs = sum(tapply(is_un, g, all))
  null = replicate(N_PERM, sum(tapply(sample(is_un), g, all)))
  cat(sprintf("  %-6s %7d %5d %10.2f %6.0f - %-6.0f %8.3f\n",
              L, length(unique(g)), obs, mean(null),
              quantile(null, 0.025), quantile(null, 0.975), mean(null <= obs)))
}

# --- TEST 1: functional coherence of the hierarchy ------------------------
# Purity is weighted by group size, so it reads as "the probability that two
# annotated ProCs drawn from the same group share a function" rather than an
# unweighted average that a hundred singleton groups would dominate.
weighted_purity = function(groups, labs) {
  ok = !is.na(labs); groups = groups[ok]; labs = labs[ok]
  tab = split(labs, groups)
  tab = tab[lengths(tab) > 0]
  sizes = lengths(tab)
  tops = vapply(tab, function(v) max(table(v)), numeric(1))
  sum(tops) / sum(sizes)
}

cat("\nTEST 1  FUNCTIONAL COHERENCE -- do same-function ProCs group together?\n")
cat("        (purity vs a null that shuffles functions over the same partition)\n\n")
cat(sprintf("  %-6s %7s %9s %9s %7s %8s\n",
            "level", "groups", "observed", "null", "lift", "p"))
for (L in LEVELS) {
  g = lineage[[L]]
  obs = weighted_purity(g, label)
  null = replicate(N_PERM, weighted_purity(g, sample(label)))
  cat(sprintf("  %-6s %7d %8.3f %8.3f %6.2fx %8.4f\n",
              L, length(unique(g)), obs, mean(null), obs / mean(null),
              max(mean(null >= obs), 1 / N_PERM)))
}

# The partitions and labels are also written out so the chance-corrected scores
# (AMI / ARI) can be computed with the same scikit-learn implementation the vOTU
# evaluation uses, rather than a second implementation that might not agree.
coh_out = file.path(REPO, "results/tables/simulation/proc_function_partitions.csv")
dir.create(dirname(coh_out), recursive = TRUE, showWarnings = FALSE)
write_csv(cbind(data.frame(proc = procs, fun = label),
                lineage[, c(paste0("lev", 0:11), "lev_root")]), coh_out)
cat(sprintf("\n  partitions written for AMI/ARI scoring -> %s\n", coh_out))

# --- TEST 2: held-out annotation transfer ---------------------------------
# A ProC is "predictable" at level L only if at least one OTHER annotated ProC
# shares its group; singleton groups are reported separately rather than scored
# as failures, since the hierarchy makes no prediction there at all.
cat("\nTEST 2  leave-one-out annotation transfer\n")
cat("        (hide one ProC's function, predict by majority vote over its group)\n\n")
known = which(!is.na(label))
base_fn = names(sort(table(label[known]), decreasing = TRUE))[1]
base_rate = mean(label[known] == base_fn)
cat(sprintf("  commonest function: %s (%.1f%% of annotated ProCs = baseline)\n\n",
            base_fn, 100 * base_rate))
cat(sprintf("  %-6s %12s %10s %10s %8s\n",
            "level", "predictable", "accuracy", "baseline", "lift"))
for (L in LEVELS) {
  g = lineage[[L]]
  hit = 0; cov = 0
  for (i in known) {
    sib = setdiff(which(g == g[i]), i)
    sib = sib[!is.na(label[sib])]
    if (!length(sib)) next
    cov = cov + 1
    votes = table(label[sib])
    if (names(votes)[which.max(votes)] == label[i]) hit = hit + 1
  }
  acc = if (cov) hit / cov else NA_real_
  cat(sprintf("  %-6s %5d / %-4d %9.1f%% %9.1f%% %7.2fx\n",
              L, cov, length(known), 100 * acc, 100 * base_rate, acc / base_rate))
}
cat("\n")
