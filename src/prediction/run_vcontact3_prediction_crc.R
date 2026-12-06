# run_vcontact3_prediction_crc.R  (EXPLORATORY)
#
# CRC counterpart of run_vcontact3_prediction_ibd.R: LC + trac prediction on
# vConTACT3's genus-level vOTUs, on the SAME CRC samples / CV split as the
# vConTACT2 and VirNest CRC runs. Only the study config differs (Cancer vs
# Healthy, min_samples=4, CRC abundance/metadata). See the IBD script for the
# method rationale (finest rank = vOTU; realm->genus lineage = trac tree; tree
# built directly as an ape edge matrix with short raw labels).
#
# Exploratory: writes only into this folder.

suppressMessages({ library(dplyr); library(readr); library(tibble); library(ape) })

source(file.path(Sys.getenv("VIRNEST_ROOT", getwd()), "config/paths.R"))
PAPER_CODE = ROOT
SHARED     = file.path(PAPER_CODE, "src/prediction")
VC3_DIR    = file.path(VOTUS_DIR, "crc/vcontact3")
OUT        = file.path(DOWNSTREAM_DIR, "crc/prediction")
dir.create(VC3_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

source(file.path(SHARED, "utils_load_vOTU_data.R"))
source(file.path(SHARED, "utils_r_trac_log_contrast.R"))

RANKS = c("realm","kingdom","phylum","class","order","family","subfamily","genus")
sanitize = function(x) gsub("[^A-Za-z0-9_]", "_", x)

# ---- 1. final_assignments.csv -> vOTU_DF (lev0..lev7) + taxonomy tree --------
message("[vConTACT3/crc] building vOTU_DF + taxonomy tree ...")
fa = read_csv(file.path(VC3_DIR, "final_assignments.csv"), show_col_types = FALSE)
fa = fa %>% filter(Reference == FALSE)
message(sprintf("  user contigs with a prediction: %d", nrow(fa)))

tax = fa %>% select(Genome, all_of(paste0(RANKS, "_prediction")))
colnames(tax) = c("Genome", RANKS)
for (r in RANKS) tax[[r]] = vapply(strsplit(as.character(tax[[r]]), "\\|"), `[`, character(1), 1)
for (i in seq_along(RANKS)) {
  r = RANKS[i]; na = is.na(tax[[r]]) | tax[[r]] %in% c("", "nan", "NA")
  if (any(na)) {
    parent = if (i > 1) tax[[RANKS[i-1]]][na] else "root"
    tax[[r]][na] = paste0("unassigned_", r, "_of_", parent)
  }
  tax[[r]] = sanitize(tax[[r]])
}

fine_to_coarse = rev(RANKS)
votu_df = data.frame(row.names = tax$Genome, check.names = FALSE)
for (i in seq_along(fine_to_coarse)) votu_df[[paste0("lev", i-1)]] = tax[[ fine_to_coarse[i] ]]
votu_df_path = file.path(VC3_DIR, "vOTU_DF_vcontact3_crc.csv.gz")
votu_df %>% rownames_to_column("contig") %>% write_csv(gzfile(votu_df_path))
message(sprintf("  wrote %s  (%d contigs; %d genus-vOTUs)",
                basename(votu_df_path), nrow(votu_df), length(unique(votu_df$lev0))))

# taxonomy tree built directly as a phylo edge matrix (short raw labels; path
# key for node identity). Same builder as the IBD script.
SEPK = ""
keyl = list(); cum = rep("", nrow(tax))
for (r in RANKS) { cum = ifelse(cum == "", tax[[r]], paste(cum, tax[[r]], sep = SEPK)); keyl[[r]] = cum }
keydf = as.data.frame(keyl, stringsAsFactors = FALSE)
keep  = !duplicated(tax$genus)
keydf = keydf[keep, , drop = FALSE]; labdf = tax[keep, RANKS, drop = FALSE]
tip_key = keydf$genus; tip_lab = labdf$genus; ntip = length(tip_key)
int_key = "__root__"; int_lab = "root"
for (i in 1:(length(RANKS) - 1)) {
  u = !duplicated(keydf[[RANKS[i]]])
  int_key = c(int_key, keydf[[RANKS[i]]][u]); int_lab = c(int_lab, labdf[[RANKS[i]]][u])
}
id = c(setNames(seq_len(ntip), tip_key), setNames(ntip + seq_along(int_key), int_key))
edges = list(cbind(id[keydf$subfamily], id[tip_key]))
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
tree_path = file.path(VC3_DIR, "vOTU_Tree_vcontact3_crc.nwk")
write.tree(tree, tree_path)
message(sprintf("  wrote %s  (%d tips, %d internal nodes)",
                basename(tree_path), length(tree$tip.label), tree$Nnode))

# ---- 2. Load (CRC config: Cancer vs Healthy, min_samples=4) ------------------
RAW_ABUNDANCE = file.path(PAPER_CODE, "data/input/crc/abundance_contigs.tsv")
METADATA      = file.path(PAPER_CODE, "data/input/crc/metadata.xlsx")
POS = "Cancer"; NEG = "Healthy"
# Feature filter = the loader's 5% prevalence rule (CRC n=57 -> >=3).

clean_metadata = get_clean_metadata_crc(METADATA)
data = load_votu_prediction_data(
  votu_hierarchy_path = votu_df_path, raw_abundance_path = RAW_ABUNDANCE,
  clean_metadata = clean_metadata, positive_labels = POS, negative_labels = NEG,
  level = "lev0", newick_path = tree_path)
message(sprintf("[vConTACT3/crc] %d samples, %d genus-vOTUs, tree %d tips",
                data$n_samples, data$n_votus, length(data$tree$tip.label)))

df = as.data.frame(data$X); df$disease = data$label

# ---- 3. LC + trac (identical CV) --------------------------------------------
message("[vConTACT3/crc] log-contrast (SLC) ...")
lc = log_contrast_analysis_1_cv(df)
saveRDS(lc, file.path(OUT, "log_contrast_vcontact3_crc.rds"))
message(sprintf("  LC mean test AUC = %.3f", mean(lc$Out_lambda$AUC_result, na.rm = TRUE)))

message("[vConTACT3/crc] trac ...")
tr = Trac_analysis_1_cv(df, data$tree)
saveRDS(tr, file.path(OUT, "trac_vcontact3_crc.rds"))
message(sprintf("  trac mean test AUC = %.3f", mean(tr$Out_lambda$AUC_result, na.rm = TRUE)))

# ---- 4. Side-by-side with existing vConTACT2 / VirNest CRC results -----------
existing = file.path(PAPER_CODE, "data/downstream/crc/prediction")
auc_of = function(p) if (file.exists(p)) mean(readRDS(p)$Out_lambda$AUC_result, na.rm = TRUE) else NA_real_
summ = data.frame(
  method_analysis = c("vConTACT3 / LC","vConTACT3 / trac","vConTACT2 / LC",
                      "VirNest / LC","VirNestMG / LC","VirNest / trac","VirNestMG / trac"),
  mean_test_AUC = round(c(
    mean(lc$Out_lambda$AUC_result, na.rm = TRUE), mean(tr$Out_lambda$AUC_result, na.rm = TRUE),
    auc_of(file.path(existing, "log_contrast_vcontact2_crc.rds")),
    auc_of(file.path(existing, "log_contrast_virnest_crc.rds")),
    auc_of(file.path(existing, "log_contrast_virnestmg_crc.rds")),
    auc_of(file.path(existing, "trac_virnest_crc.rds")),
    auc_of(file.path(existing, "trac_virnestmg_crc.rds"))), 3))
summ = summ[order(-summ$mean_test_AUC), ]
write_csv(summ, file.path(OUT, "auc_comparison_crc.csv"))
message("\n[vConTACT3/crc] AUC comparison (same CRC samples & CV split):")
print(summ, row.names = FALSE)
message("\nDone. Outputs in ", OUT)
