# study_method_config.R
#
# Single source of the per-study inputs and per-method vOTU sources shared by
# ALL downstream generators (prediction SLC/trac + differential abundance).
# Replaces the `studies = list(crc=..., ibd=...)` block that was copy-pasted
# into ~17 generator scripts.
#
# Source this AFTER utils_load_vOTU_data.R -- it references the
# get_clean_metadata_* and load_*_prediction_data functions defined there.
#
# The effective vOTU filter is the loader's 5% prevalence default
# (min_prevalence -> IBD 6 / CRC 3); the per-study `min_samples` below is the
# documented fallback only (superseded whenever min_prevalence is set).

source(file.path(Sys.getenv("VIRNEST_ROOT", getwd()), "config/paths.R"))
.ROOT = ROOT

# Per-study inputs -- identical for every method and every analysis.
STUDY_BASE = list(
  crc = list(
    raw_abundance   = file.path(.ROOT, "data/input/crc/abundance_contigs.tsv"),
    metadata_path   = file.path(.ROOT, "data/input/crc/metadata.xlsx"),
    get_metadata    = get_clean_metadata_crc,
    positive_labels = "Cancer",
    negative_labels = "Healthy",
    min_samples     = 4          # fallback only; 5% rule round(0.05*57)=3 governs
  ),
  ibd = list(
    raw_abundance   = file.path(.ROOT, "data/input/ibd/abundance_contigs.tsv.gz"),
    metadata_path   = file.path(.ROOT, "data/input/ibd/metadata.csv"),
    get_metadata    = get_clean_metadata_ibd,
    positive_labels = c("Crohn's_disease", "Ulcerative_colitis"),
    negative_labels = "Healthy",
    min_samples     = 5          # fallback only; 5% rule round(0.05*113)=6 governs
  )
)

# Per-method vOTU source. "hierarchy" methods load a VirNest vOTU_DF (+ optional
# pruned tree, for trac); "overview" (vConTACT2) loads its genome_by_genome VC
# assignment and has no nested tree.
METHOD_REG = list(
  virnest   = list(source = "hierarchy", dir = "VirNest",   thr = "0.8"),
  virnestmg = list(source = "hierarchy", dir = "VirNestMG", thr = "0.1"),
  vcontact2 = list(source = "overview"),
  vcontact3 = list(source = "vcontact3")
)

study_output_dir = function(study, analysis)
  file.path(.ROOT, sprintf("data/downstream/%s/%s", study, analysis))

.hier_path = function(study, m)
  file.path(.ROOT, sprintf("data/votus/%s/vcontact2_pronet_reuse_full/%s/vOTU/hierarchy/vOTU_DF_treshold_%s.csv.gz", study, m$dir, m$thr))
.tree_path = function(study, m)
  file.path(.ROOT, sprintf("data/votus/%s/vcontact2_pronet_reuse_full/%s/vOTU/virus_tree/vOTU_Tree_treshold_%s.nwk", study, m$dir, m$thr))
.overview_path = function(study)
  file.path(.ROOT, sprintf("data/input/%s/vcontact2_network/genome_by_genome_overview.csv", study))
.vc3_assign_path  = function(study) file.path(.ROOT, sprintf("data/votus/%s/vcontact3/final_assignments.csv", study))
.vc3_votu_df_path = function(study) file.path(.ROOT, sprintf("data/votus/%s/vcontact3/vOTU_DF_vcontact3_%s.csv.gz", study, study))
.vc3_tree_path    = function(study) file.path(.ROOT, sprintf("data/votus/%s/vcontact3/vOTU_Tree_vcontact3_%s.nwk", study, study))

# Load the (samples x features) matrix + labels for one study x method, exactly
# as the per-method generators did. need_tree = TRUE additionally returns the
# pruned vOTU tree (trac only; hierarchy methods only -- vConTACT2 has none).
load_method_data = function(study, method_key, level = "lev0", need_tree = FALSE) {
  base = STUDY_BASE[[study]]
  m    = METHOD_REG[[method_key]]
  if (is.null(m)) stop("unknown method: ", method_key)
  md   = base$get_metadata(base$metadata_path)
  if (m$source == "overview") {
    if (need_tree) stop(method_key, " has no nested tree (trac not applicable)")
    return(load_vcontact2_prediction_data(
      overview_path      = .overview_path(study),
      raw_abundance_path = base$raw_abundance,
      clean_metadata     = md,
      positive_labels    = base$positive_labels,
      negative_labels    = base$negative_labels,
      min_samples        = base$min_samples))
  }
  if (m$source == "vcontact3") {
    vdf = build_vc3_votu_df(.vc3_assign_path(study), .vc3_votu_df_path(study))
    nwk = if (need_tree) build_vc3_tree(.vc3_assign_path(study), .vc3_tree_path(study)) else NULL
    return(load_votu_prediction_data(
      votu_hierarchy_path = vdf,
      raw_abundance_path  = base$raw_abundance,
      clean_metadata      = md,
      positive_labels     = base$positive_labels,
      negative_labels     = base$negative_labels,
      min_samples         = base$min_samples,
      level               = level,
      newick_path         = nwk))
  }
  load_votu_prediction_data(
    votu_hierarchy_path = .hier_path(study, m),
    raw_abundance_path  = base$raw_abundance,
    clean_metadata      = md,
    positive_labels     = base$positive_labels,
    negative_labels     = base$negative_labels,
    min_samples         = base$min_samples,
    level               = level,
    newick_path         = if (need_tree) .tree_path(study, m) else NULL)
}
