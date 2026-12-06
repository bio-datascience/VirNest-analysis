# run_vcontact3_prediction_ibd.R  (EXPLORATORY)
#
# Sparse log-contrast (LC) and trac prediction on vConTACT3's own taxonomy,
# for IBD, on the SAME samples / order / CV seed as the vConTACT2 and VirNest
# runs -- so the AUCs are directly comparable to
#   data/downstream/ibd/prediction/{log_contrast_vcontact2,trac_virnest}_ibd.rds
#
# vConTACT3 does not emit a discrete "VC" column; it predicts a full Linnaean
# lineage (realm..genus) per contig. We therefore treat:
#   - the finest rank (genus_prediction) as the vOTU (lev0, the LC/trac leaf), and
#   - the realm->..->genus lineage as the aggregation TREE for trac.
#
# To guarantee a strictly-nested, always-valid tree AND identical leaf ids
# between the abundance matrix and the tree tips, every rank label is made
# CUMULATIVE (its full ancestor path), so a genus can never appear under two
# parents. Leaf/vOTU id = the genus path string.
#
# Everything downstream (abundance aggregation, min_samples filter, metadata
# case/control definition, nested-CV lambda selection, AUC) reuses the shared
# code verbatim -- we only swap in a vConTACT3-derived vOTU_DF + tree.
#
# Exploratory: writes only into this folder, never into paper_code/results.

suppressMessages({
  library(dplyr); library(readr); library(tibble); library(ape)
})

source(file.path(Sys.getenv("VIRNEST_ROOT", getwd()), "config/paths.R"))
PAPER_CODE = ROOT
SHARED     = file.path(PAPER_CODE, "src/prediction")
VC3_DIR    = file.path(VOTUS_DIR, "ibd/vcontact3")
OUT        = file.path(DOWNSTREAM_DIR, "ibd/prediction")
dir.create(VC3_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

source(file.path(SHARED, "utils_load_vOTU_data.R"))       # loader + get_clean_metadata_ibd + aggregate
source(file.path(SHARED, "utils_r_trac_log_contrast.R"))  # log_contrast_analysis_1_cv, Trac_analysis_1_cv

RANKS   = c("realm","kingdom","phylum","class","order","family","subfamily","genus")
SEP     = "."           # path separator; kept Newick-safe
sanitize = function(x) gsub("[^A-Za-z0-9_]", "_", x)

# ---------------------------------------------------------------------------
# 1. vConTACT3 final_assignments.csv -> vOTU_DF (lev0..lev7) + taxonomy tree
# ---------------------------------------------------------------------------
message("[vConTACT3/ibd] building vOTU_DF + taxonomy tree from final_assignments.csv ...")
fa = read_csv(file.path(VC3_DIR, "final_assignments.csv"), show_col_types = FALSE)
fa = fa %>% filter(Reference == FALSE)          # user (IBD) contigs only
message(sprintf("  user contigs with a prediction: %d", nrow(fa)))

tax = fa %>% select(Genome, all_of(paste0(RANKS, "_prediction")))
colnames(tax) = c("Genome", RANKS)

# take first token if a rank is pipe-ambiguous, then fill NA hierarchically
for (r in RANKS) tax[[r]] = vapply(strsplit(as.character(tax[[r]]), "\\|"), `[`, character(1), 1)
for (i in seq_along(RANKS)) {
  r  = RANKS[i]
  na = is.na(tax[[r]]) | tax[[r]] %in% c("", "nan", "NA")
  if (any(na)) {
    parent = if (i > 1) tax[[RANKS[i-1]]][na] else "root"
    tax[[r]][na] = paste0("unassigned_", r, "_of_", parent)
  }
  tax[[r]] = sanitize(tax[[r]])
}

# vOTU_DF: rownames = contig id; lev0 = genus (raw, finest) .. lev7 = realm.
# RAW (short) labels -- cumulative full-path labels overflow ape's Newick
# parser on a tree this size (read.tree SET_STRING_ELT crash).
fine_to_coarse = rev(RANKS)
votu_df = data.frame(row.names = tax$Genome, check.names = FALSE)
for (i in seq_along(fine_to_coarse)) votu_df[[paste0("lev", i-1)]] = tax[[ fine_to_coarse[i] ]]

votu_df_path = file.path(VC3_DIR, "vOTU_DF_vcontact3_ibd.csv.gz")
votu_df %>% rownames_to_column("contig") %>% write_csv(gzfile(votu_df_path))
message(sprintf("  wrote %s  (%d contigs x %d levels; %d genus-vOTUs)",
                basename(votu_df_path), nrow(votu_df), ncol(votu_df),
                length(unique(votu_df$lev0))))

# taxonomy tree built DIRECTLY as a phylo edge matrix (no Newick parsing --
# read.tree / as.phylo.formula crash on this many long labels, data.tree is
# O(n^2)). Node IDENTITY uses a private cumulative path key (so like-named
# 'unassigned_*' nodes under different parents stay distinct); the DISPLAY
# label is the short raw rank token, and tip labels == vOTU_DF lev0 (raw genus).
SEPK = ""
keyl = list(); cum = rep("", nrow(tax))
for (r in RANKS) { cum = ifelse(cum == "", tax[[r]], paste(cum, tax[[r]], sep = SEPK)); keyl[[r]] = cum }
keydf = as.data.frame(keyl, stringsAsFactors = FALSE)          # path keys, cols realm..genus
keep  = !duplicated(tax$genus)                                 # one tip per raw genus (== lev0)
keydf = keydf[keep, , drop = FALSE]
labdf = tax[keep, RANKS, drop = FALSE]                          # matching raw labels

tip_key = keydf$genus; tip_lab = labdf$genus; ntip = length(tip_key)
int_key = "__root__"; int_lab = "root"
for (i in 1:(length(RANKS) - 1)) {
  u = !duplicated(keydf[[RANKS[i]]])
  int_key = c(int_key, keydf[[RANKS[i]]][u]); int_lab = c(int_lab, labdf[[RANKS[i]]][u])
}
id = c(setNames(seq_len(ntip), tip_key), setNames(ntip + seq_along(int_key), int_key))

edges = list(cbind(id[keydf$subfamily], id[tip_key]))          # subfamily -> genus (tip)
for (i in 1:(length(RANKS) - 1)) {
  u  = !duplicated(keydf[[RANKS[i]]]); ck = keydf[[RANKS[i]]][u]
  pk = if (i == 1) rep("__root__", length(ck)) else keydf[[RANKS[i-1]]][u]
  edges[[i + 1]] = cbind(id[pk], id[ck])
}
edge = do.call(rbind, edges)
tree = structure(list(edge = matrix(as.integer(edge), ncol = 2),
                      tip.label = tip_lab, Nnode = length(int_key),
                      node.label = int_lab, edge.length = rep(1, nrow(edge))),
                 class = "phylo")
tree = reorder(tree)
tree_path = file.path(VC3_DIR, "vOTU_Tree_vcontact3_ibd.nwk")
write.tree(tree, tree_path)
message(sprintf("  wrote %s  (%d tips, %d internal nodes)",
                basename(tree_path), length(tree$tip.label), tree$Nnode))

# ---------------------------------------------------------------------------
# 2. Load (same metadata / abundance / filter as vConTACT2 & VirNest IBD)
# ---------------------------------------------------------------------------
RAW_ABUNDANCE = file.path(PAPER_CODE, "data/input/ibd/abundance_contigs.tsv.gz")
METADATA      = file.path(PAPER_CODE, "data/input/ibd/metadata.csv")
POS = c("Crohn's_disease", "Ulcerative_colitis"); NEG = "Healthy"
# The feature filter is the loader's 5% prevalence rule (IBD n=113 -> >=6);
# it is not set here. A min_samples constant passed from a caller is
# overridden by that rule, which is why this script no longer defines one.

clean_metadata = get_clean_metadata_ibd(METADATA)

data = load_votu_prediction_data(
  votu_hierarchy_path = votu_df_path,
  raw_abundance_path  = RAW_ABUNDANCE,
  clean_metadata      = clean_metadata,
  positive_labels     = POS, negative_labels = NEG,
  level               = "lev0",
  newick_path         = tree_path
)
message(sprintf("[vConTACT3/ibd] %d samples, %d genus-vOTUs, tree %d tips",
                data$n_samples, data$n_votus, length(data$tree$tip.label)))

df = as.data.frame(data$X); df$disease = data$label

# ---------------------------------------------------------------------------
# 3. LC + trac (identical CV: repetition=50, set.seed(j), split=2/3)
# ---------------------------------------------------------------------------
message("[vConTACT3/ibd] log-contrast (SLC) ...")
lc = log_contrast_analysis_1_cv(df)
saveRDS(lc, file.path(OUT, "log_contrast_vcontact3_ibd.rds"))
message(sprintf("  LC mean test AUC = %.3f", mean(lc$Out_lambda$AUC_result, na.rm = TRUE)))

message("[vConTACT3/ibd] trac (tree-guided aggregation) ...")
tr = Trac_analysis_1_cv(df, data$tree)
saveRDS(tr, file.path(OUT, "trac_vcontact3_ibd.rds"))
message(sprintf("  trac mean test AUC = %.3f", mean(tr$Out_lambda$AUC_result, na.rm = TRUE)))

# ---------------------------------------------------------------------------
# 4. Side-by-side with the existing vConTACT2 / VirNest IBD results
# ---------------------------------------------------------------------------
existing = file.path(PAPER_CODE, "data/downstream/ibd/prediction")
auc_of = function(p) if (file.exists(p)) sprintf("%.3f", mean(readRDS(p)$Out_lambda$AUC_result, na.rm = TRUE)) else "NA"
summ = data.frame(
  method_analysis = c("vConTACT3 / LC", "vConTACT3 / trac",
                      "vConTACT2 / LC", "VirNest / LC", "VirNest / trac", "VirNestMG / trac"),
  mean_test_AUC = c(
    sprintf("%.3f", mean(lc$Out_lambda$AUC_result, na.rm = TRUE)),
    sprintf("%.3f", mean(tr$Out_lambda$AUC_result, na.rm = TRUE)),
    auc_of(file.path(existing, "log_contrast_vcontact2_ibd.rds")),
    auc_of(file.path(existing, "log_contrast_virnest_ibd.rds")),
    auc_of(file.path(existing, "trac_virnest_ibd.rds")),
    auc_of(file.path(existing, "trac_virnestmg_ibd.rds"))
  )
)
write_csv(summ, file.path(OUT, "auc_comparison_ibd.csv"))
message("\n[vConTACT3/ibd] AUC comparison (same IBD samples & CV split):")
print(summ, row.names = FALSE)
message("\nDone. Outputs in ", OUT)
