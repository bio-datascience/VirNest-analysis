# trac_by_level.R
#
# Per-VN-Rank trac AUC, reproducing the paper's multiple-level prediction
# (37_IBD_multiple_level_prediction.Rmd / 09_CRC_multiple_level_prediction.Rmd,
# predictions_virnest_mg_multiple_level in Plot_virnest_paper_functions.R):
# for each base hierarchy level k, aggregate the vOTU abundance to level k, build
# the sub-tree spanning level k -> root, and run trac on it. This is the trac
# counterpart of log_contrast_*_by_level.R (SLC), the two together give the four
# lines of the manuscript's multi_scale figure. trac at base level k still
# aggregates further above k (the paper's "multiple level" sensitivity); matched
# here with the corrected trac (Z/A column-alignment fix).
#
# Output (per method,study): trac_<method>_by_level_<study>.rds -- a list
# lev0..levN, each element the Trac_analysis_1_cv result (Out_lambda$AUC_result),
# same shape as log_contrast_*_by_level.R so plot_multi_scale reads both uniformly.

suppressMessages({ library(dplyr); library(readr); library(tibble); library(ape) })

PREVALENCE = 0.05   # single prevalence rule -- same as the loader's min_prevalence default

source(file.path(Sys.getenv("VIRNEST_ROOT", getwd()), "config/paths.R"))
PAPER_CODE = ROOT
SHARED = file.path(PAPER_CODE, "src/prediction")
setwd(SHARED)
source("utils_load_vOTU_data.R")
source("utils_r_trac_log_contrast.R")

# Build a phylo whose TIPS are the base-level clusters and internal nodes are the
# coarser levels (base..root). Node identity is namespaced by level ("lev::val")
# so equal cluster ids at different levels stay distinct; tip labels are the raw
# base-level cluster ids (== aggregated-abundance column names).
build_level_subtree = function(votu_df, use_levs) {
  key = function(lev, val) paste0(lev, "::", val)
  base = use_levs[1]
  tips = unique(as.character(votu_df[[base]]))
  tip_key = key(base, tips); ntip = length(tips)
  int_key = "__root__"; int_lab = "root"
  for (lev in use_levs[-1]) {
    u = unique(as.character(votu_df[[lev]]))
    int_key = c(int_key, key(lev, u)); int_lab = c(int_lab, u)
  }
  id = c(setNames(seq_len(ntip), tip_key), setNames(ntip + seq_along(int_key), int_key))
  edges = list()
  add = function(parent_keys, child_keys) edges[[length(edges) + 1]] <<- cbind(id[parent_keys], id[child_keys])
  if (length(use_levs) == 1) {
    add(rep("__root__", ntip), tip_key)
  } else {
    for (j in seq_len(length(use_levs) - 1)) {
      childlev = use_levs[j]; parentlev = use_levs[j + 1]
      m = unique(data.frame(c = as.character(votu_df[[childlev]]), p = as.character(votu_df[[parentlev]])))
      add(key(parentlev, m$p), key(childlev, m$c))
    }
    toplev = use_levs[length(use_levs)]
    tu = unique(as.character(votu_df[[toplev]]))
    add(rep("__root__", length(tu)), key(toplev, tu))
  }
  edge = do.call(rbind, edges)
  tree = structure(list(edge = matrix(as.integer(edge), ncol = 2), tip.label = tips,
                        Nnode = length(int_key), node.label = int_lab,
                        edge.length = rep(1, nrow(edge))), class = "phylo")
  reorder(tree)
}

run_method_study = function(hier_path, raw_abundance_path, get_metadata, metadata_path,
                            positive_labels, negative_labels, min_samples, out_path, tag) {
  votu_df = read_csv(hier_path, show_col_types = FALSE) %>% column_to_rownames(var = colnames(.)[1])
  raw = if (grepl("\\.tsv", raw_abundance_path))
    read_tsv(raw_abundance_path, show_col_types = FALSE) %>% column_to_rownames(var = colnames(.)[1])
  else read_csv(raw_abundance_path, show_col_types = FALSE) %>% column_to_rownames(var = colnames(.)[1])
  cm = get_metadata(metadata_path) %>% filter(label %in% c(positive_labels, negative_labels))

  agg = aggregate_votu_abundance(votu_df, raw)              # list: level -> samples x clusters
  levs = names(agg)[order(as.integer(sub("lev", "", names(agg))))]
  # NO LEVEL IS DROPPED. This line used to be `levs = head(levs, -1)`, justified
  # as removing "the coarsest (root-like, degenerate)" level. That justification
  # was false for every method: aggregate_votu_abundance() has ALREADY stripped
  # lev_root, so the coarsest surviving level is a real partition -- 6 clusters
  # for IBD VirNest, 48 for IBD VirNest-MG, 53 for CRC VirNest-MG, and for
  # vConTACT3 the ICTV realm rank (Duplodnaviria / Monodnaviria / default).
  #
  # Two consequences of the old behaviour, both visible in the multi-scale
  # figure. First, the SLC by-level scripts never dropped anything -- they
  # select levels with grep("^lev[0-9]+$"), which excludes lev_root and keeps
  # the rest -- so the trac curve was drawn one point shorter than the SLC curve
  # beside it, for VirNest and VirNest-MG, in both cohorts. Second, vConTACT3
  # lost its realm level entirely, and because trac spans levs[k:end] that
  # corrupted its tree at EVERY level, not just the last (IBD -0.0041,
  # CRC -0.0206 against the main model; 43 of 50 folds differing).
  #
  # Known trade-off, accepted deliberately: the by-level tree at lev0 now spans
  # one level more than the exported Newick (vOTU_Tree_treshold_*.nwk), which
  # stops below the coarsest aggregated level, so by-level lev0 no longer
  # reproduces the main trac model exactly for VirNest / VirNest-MG. The main
  # path is unchanged; the residual difference is a property of how the
  # hierarchy is exported upstream, and is documented rather than hidden.

  out = list()
  # NOTHING IS CUT: every level in the ladder is also evaluated, so the trac
  # sweep spans exactly the same levels as the SLC sweep, for every method and
  # both cohorts. One rule, no per-method special cases, no level silently
  # absent from one curve but present in the other.
  #
  # At the coarsest level there is nothing above to aggregate into, so
  # build_level_subtree() receives a single level and attaches every tip
  # straight to __root__ (its length(use_levs) == 1 branch): a star, whose only
  # columns are the leaves. That point therefore measures no aggregation and
  # sits within ~0.004 of the SLC value at the same level on three of four
  # method-cohort pairs. It is kept deliberately -- it is a visible property of
  # the hierarchy rather than a hidden editorial choice, and the alternative
  # (dropping it) is the kind of silent truncation that removed vConTACT3's
  # realm rank in the first place.
  #
  # The same caveat applies one level lower for VirNest and VirNest-MG, whose
  # top level is a DUPLICATE of the one below (IBD lev7 == lev6, CRC lev6 ==
  # lev5, VirNest-MG lev8 == lev7), so their last two curve points carry little
  # extra information. That is a property of the exported hierarchies, not of
  # this sweep, and belongs in the figure caption.
  for (k in seq_along(levs)) {
    lev = levs[k]
    X = agg[[lev]]
    common = intersect(rownames(X), cm$sample_id)
    Xc = X[common, , drop = FALSE]
    md = cm[match(common, cm$sample_id), ]
    # THE 5% PREVALENCE RULE, derived from this cohort's sample count, matching
    # every other analysis in the paper. This filter used to apply the caller's
    # raw `min_samples` constant (5 for IBD, 4 for CRC) because it never passes
    # through load_votu_prediction_data(), whose min_prevalence = 0.05 default
    # supersedes those constants everywhere else. The SLC curves in this same
    # figure were therefore filtered at 6 and 3 while the trac curves used 5 and
    # 4, which made the two families incomparable within one panel.
    #
    # Filtering happens AFTER aggregation, deliberately: rescuing vOTUs too
    # sparse to survive on their own is the point of aggregating, so the filter
    # is applied at each level to that level's own features.
    min_samples = round(PREVALENCE * nrow(Xc))
    keep = colSums(Xc > 0) >= min_samples
    Xc = Xc[, keep, drop = FALSE]
    if (ncol(Xc) < 3) { message(sprintf("[%s] %s: <3 vOTUs, skip", tag, lev)); next }
    subtree = build_level_subtree(votu_df, levs[k:length(levs)])
    df = as.data.frame(Xc); df$disease = md$label
    res = tryCatch(Trac_analysis_1_cv(df, subtree),
                   error = function(e) { message(sprintf("[%s] %s trac error: %s", tag, lev, conditionMessage(e))); NULL })
    if (!is.null(res)) {
      out[[lev]] = res
      message(sprintf("[%s] %s: %d samples, %d vOTUs -> trac mean AUC %.3f",
                      tag, lev, nrow(Xc), ncol(Xc), mean(res$Out_lambda$AUC_result, na.rm = TRUE)))
    }
  }
  dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(out, out_path)
  message(sprintf("[%s] saved -> %s (%d levels)", tag, out_path, length(out)))
}

studies = list(
  crc = list(raw = file.path(PAPER_CODE, "data/input/crc/abundance_contigs.tsv"),
             meta = file.path(PAPER_CODE, "data/input/crc/metadata.xlsx"),
             get = get_clean_metadata_crc, pos = "Cancer", neg = "Healthy", min = 4,
             outdir = file.path(PAPER_CODE, "data/downstream/crc/prediction")),
  ibd = list(raw = file.path(PAPER_CODE, "data/input/ibd/abundance_contigs.tsv.gz"),
             meta = file.path(PAPER_CODE, "data/input/ibd/metadata.csv"),
             get = get_clean_metadata_ibd, pos = c("Crohn's_disease", "Ulcerative_colitis"), neg = "Healthy", min = 5,
             outdir = file.path(PAPER_CODE, "data/downstream/ibd/prediction"))
)
methods = list(
  virnest   = function(s) file.path(PAPER_CODE, sprintf("data/votus/%s/vcontact2_pronet_reuse_full/VirNest/vOTU/hierarchy/vOTU_DF_treshold_0.8.csv.gz", s)),
  virnestmg = function(s) file.path(PAPER_CODE, sprintf("data/votus/%s/vcontact2_pronet_reuse_full/VirNestMG/vOTU/hierarchy/vOTU_DF_treshold_0.1.csv.gz", s)),
  # vConTACT3 carries its own rank ladder -- lev0 = genus up to lev7 = realm,
  # written by build_vc3_votu_df() in the same lev0..levN shape as the VirNest
  # hierarchies, so it drops straight into this sweep. Including it answers the
  # question the figure otherwise leaves open: whether aggregating along a FIXED
  # taxonomic ladder does as much as aggregating along a data-driven one.
  vcontact3 = function(s) file.path(PAPER_CODE, sprintf("data/votus/%s/vcontact3/vOTU_DF_vcontact3_%s.csv.gz", s, s))
)

if (sys.nframe() == 0) {
  for (sname in names(studies)) for (mname in names(methods)) {
    cfg = studies[[sname]]
    run_method_study(methods[[mname]](sname), cfg$raw, cfg$get, cfg$meta, cfg$pos, cfg$neg, cfg$min,
                     file.path(cfg$outdir, sprintf("trac_%s_by_level_%s.rds", mname, sname)),
                     sprintf("%s/%s", mname, sname))
  }
}
