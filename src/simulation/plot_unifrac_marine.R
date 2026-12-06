# plot_unifrac_marine.R
#
# ONE 2x2 PANEL over the same 273 genomes in the same order, so every cell is
# comparable across all four:
#
#            UniFrac                          Jaccard
#   VirNest     (a) global distance on the      (b) global distance on the same
#                   protein tree                    ProC presence/absence table
#   VirNest-MG  (c) edges: components linking   (d) edges: components linking a
#                   a pair below threshold,         pair below threshold, using
#                   using per-component UniFrac     per-component Jaccard
#
# Rows (a)(b) are distances and share one colour scale. Rows (c)(d) are counts
# and share a different one -- a count is not a distance and the two must not be
# read off the same mental scale. Columns say what the underlying measure is, so
# the grid isolates two questions at once: what the protein tree adds (left vs
# right) and what the multigraph adds (top vs bottom).
#
# Two annotation strips per panel: family and host class. Host comes from
# Virus-Host DB (genome.jp), joined on the virus taxid that taxa_lineage.tsv
# already carries -- that table has no host field of its own. Habitat and the two
# hierarchies' grouping calls are still computed and written to
# results/tables/simulation/genome_host_habitat.csv, they are just not drawn.
#
# THE ONE TRAP IN THESE FILES: the pipeline writes each pair's distance once, in
# one triangle, and pads the mirror cell with 1.0. Since 1.0 is also a valid
# distance ("share nothing"), padding is indistinguishable from a result -- in
# the global matrix exactly 50.2% of off-diagonal cells are padding. Padding is
# the maximum, so pmin() recovers the computed value; pmax() looks like the safe
# choice and is the exact opposite.

suppressMessages({ library(readr); library(dplyr); library(tibble) })
Sys.setenv("VROOM_CONNECTION_SIZE" = "50000000")

source(file.path(Sys.getenv("VIRNEST_ROOT", getwd()), "config/paths.R"))
REPO = ROOT
# The VirNest UniFrac matrix of the complete-genome run is in the data deposit (data/README.md).
UNIFRAC_FULLGENOME = file.path(VOTUS_DIR, "simulation/fullgenome/virnest_unifrac/unifrac_unweighted_results",
                               "Unifrac_DF_Presence_absence_treshold_2.csv.gz")
# The per-component VirNest-MG files of that run (about 2,700) are needed only to recount the
# cached edge tables in results/tables/simulation (FORCE_RECOUNT=1); point VIRNEST_FULLGENOME_RUN
# at the run directory for that.
RUN  = Sys.getenv("VIRNEST_FULLGENOME_RUN", unset = NA)

FAMILIES     = c("Autographiviridae", "Zobellviridae", "Kyanoviridae")
MG_THRESHOLD = 0.1
VN_THRESHOLD = 0.8
HOST_LEVELS  = c("cyanobacterial", "other named host", "no identifiable host")
CYANO_HOSTS  = c("Synechococcus", "Prochlorococcus", "Cyanophage", "Cyanobacteria")
NO_HOST      = c("uncultured", "Phage", "Podophage", "Bacteriophage")

MARINE_HOST_RE = paste0("\\b(", paste(c(
  "Synechococcus", "Prochlorococcus", "Parasynechococcus", "Cyanobium",
  "Pelagibacter", "Pseudoalteromonas", "Marinomonas", "Alteromonas",
  "Lentibacter", "Celeribacter", "Roseobacter", "Salinivibrio", "Vibrio"
), collapse = "|"), ")\\b")

# Family colours taken VERBATIM from the sankey figure so the two agree; verified
# with scratchpad/probe_sankey_colors.R. Kyanoviridae is grey there, so host must
# not be grey.
COL_FAM  = c(Autographiviridae = "#0072B2", Zobellviridae = "#D55E00",
             Kyanoviridae = "#B4B3B1")
COL_HOST = c(cyanobacterial = "#1B7837", `other named host` = "#A6DBA0",
             `no identifiable host` = "#E4EFE2")
RAMP_D = colorRampPalette(c("#0B3D4F", "#2E7C8F", "#8FC0C8", "#E3DFD4", "#FFFFFF"))(128)
BINS   = c(0, 1, 3, 8, 20, 50, Inf)
BLABS  = c("0", "1-2", "3-7", "8-19", "20-50", ">50")
BFILLS = c("#FFFFFF", "#DADAEB", "#BCBDDC", "#9E9AC8", "#6A51A3", "#3F007D")

symmetrise = function(A) { B = pmin(A, t(A)); diag(B) = NA_real_; B }

# --- inputs ----------------------------------------------------------------
taxa = read_tsv(file.path(REPO, "data/input/simulation/fullgenome/taxa_lineage.tsv"),
                show_col_types = FALSE) %>% column_to_rownames(var = colnames(.)[1])

message("reading the VirNest UniFrac matrix...")
U_all = read_csv(UNIFRAC_FULLGENOME,
                 show_col_types = FALSE) %>% column_to_rownames(var = colnames(.)[1])
U_all = as.matrix(U_all)

genomes = intersect(rownames(taxa)[taxa$family %in% FAMILIES], rownames(U_all))
family  = setNames(taxa[genomes, "family"], genomes)

# --- host from Virus-Host DB ------------------------------------------------
vh = read_tsv(file.path(REPO, "data/reference/virushostdb.tsv.gz"),
              show_col_types = FALSE, progress = FALSE)
names(vh) = trimws(names(vh))
vh = vh[!is.na(vh$`virus tax id`), ]
collapse = function(x) paste(sort(unique(x[!is.na(x) & nzchar(x)])), collapse = "; ")
vha = vh %>%
  group_by(tax = as.integer(`virus tax id`)) %>%
  summarise(host = collapse(`host name`), lineage = collapse(`host lineage`),
            sample = collapse(`sample type`), .groups = "drop")

mi      = match(suppressWarnings(as.integer(taxa[genomes, "taxid"])), vha$tax)
db_host = vha$host[mi]; db_lin = vha$lineage[mi]; db_samp = vha$sample[mi]
names(db_host) = names(db_lin) = names(db_samp) = genomes

# "root" is Virus-Host DB's placeholder for an unresolved host: present but
# carrying no information, so it must not count as a named host.
informative = !is.na(db_host) & nzchar(db_host) & db_host != "root"
message(sprintf("Virus-Host DB: %d/%d matched on taxid, %d informative",
                sum(!is.na(mi)), length(genomes), sum(informative)))

name_first = local({
  s = taxa[genomes, "subspecies"]; s[is.na(s)] = taxa[genomes, "species"][is.na(s)]
  h = sub(" (phage|virus|bacteriophage).*$", "", s, ignore.case = TRUE)
  setNames(vapply(strsplit(trimws(h), " "), `[`, character(1), 1), genomes)
})
name_class = ifelse(name_first %in% CYANO_HOSTS, "cyanobacterial",
             ifelse(name_first %in% NO_HOST | is.na(name_first),
                    "no identifiable host", "other named host"))
db_cyano = !is.na(db_lin) & grepl("Cyanobacteri|Cyanophyceae", db_lin)
host = ifelse(db_cyano, "cyanobacterial",
       ifelse(informative, "other named host", "no identifiable host"))
host[!informative] = name_class[!informative]
host = setNames(host, genomes)
host_src = ifelse(informative, "database", "name (db uninformative)")
message(sprintf("  host class: %s",
                paste(sprintf("%s %d", names(table(host)), table(host)), collapse = ", ")))

marine_sample = !is.na(db_samp) & grepl("^Marine", db_samp)
marine_host   = informative & grepl(MARINE_HOST_RE, db_host)
marine = setNames(ifelse(marine_sample | marine_host, "marine",
                  ifelse(informative | marine_sample, "not marine", "unknown")), genomes)

U = symmetrise(U_all[genomes, genomes]); rm(U_all); invisible(gc())

# --- global Jaccard on the same ProC table ---------------------------------
jaccard_from = function(X) {                       # X: genomes x ProCs, logical
  inter = X %*% t(X)
  szv   = rowSums(X)
  D = 1 - inter / (outer(szv, szv, "+") - inter)
  D[!is.finite(D)] = 1                             # both genomes empty: share nothing
  D
}
paf = file.path(REPO, "data/votus/simulation/fullgenome/virnest_unifrac/intermediate/presence_absence/DF_Presence_absence_treshold_2.csv.gz")
hdr = names(suppressMessages(read_csv(paf, n_max = 0, show_col_types = FALSE)))
idx = c(1L, match(genomes, hdr))
stopifnot(!anyNA(idx))
pa = suppressMessages(read_csv(paf, col_select = all_of(idx), show_col_types = FALSE))
Xg = t(as.matrix(pa[, -1]) > 0)[genomes, , drop = FALSE]
J = jaccard_from(Xg); diag(J) = NA_real_
rm(pa); invisible(gc())

ok = !is.na(U) & !is.na(J)
message(sprintf("  Spearman(UniFrac, Jaccard) over %s pairs = %.3f",
                format(sum(ok) / 2, big.mark = ","),
                cor(U[ok], J[ok], method = "spearman")))

# --- one shared genome order ------------------------------------------------
o = order(factor(family, levels = FAMILIES), factor(host, levels = HOST_LEVELS))
kk     = paste(family[o], host[o])
blocks = split(genomes[o], factor(kk, levels = unique(kk)))
ord = unlist(lapply(blocks, function(b)
  if (length(b) > 2) b[hclust(as.dist(U[b, b]))$order] else b), use.names = FALSE)
fam_o = family[ord]; host_o = host[ord]; mar_o = marine[ord]; n = length(ord)
rl  = rle(paste(fam_o, host_o)); brk = cumsum(rl$lengths)

# The blocks are still separated by white rules inside each matrix (brk, rl), but
# they are no longer labelled: the family and host strips carry that information
# and the legend names both, so the right-hand text was redundant.
REF_Z = ord[fam_o == "Zobellviridae"]; REF_K = ord[fam_o == "Kyanoviridae"]

figdir = file.path(REPO, "results/figures/simulation")
tabdir = file.path(REPO, "results/tables/simulation")
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)
dir.create(tabdir, recursive = TRUE, showWarnings = FALSE)

# --- VirNest-MG edge counts, once per measure -------------------------------
# UniFrac counts come from the stored per-component distance matrices. Jaccard
# counts are computed here from the stored per-component presence/absence tables,
# so the two differ only in the measure and nothing else.
count_edges = function(cache, dir_name, from_pa) {
  if (file.exists(cache) && !nzchar(Sys.getenv("FORCE_RECOUNT"))) {
    cw = read_csv(cache, show_col_types = FALSE, comment = "#") %>%
      column_to_rownames(var = colnames(.)[1])
    hdrW = grep("^# n_used=", readLines(cache, n = 1), value = TRUE)
    # anchored capture: sub(".*=", ...) would run past n_used into the threshold
    nu = if (length(hdrW)) as.integer(sub("^# n_used=([0-9]+).*$", "\\1", hdrW)) else NA_integer_
    message("loaded cached edge counts <- ", basename(cache))
    return(list(W = as.matrix(cw)[ord, ord], n_used = nu))
  }
  if (is.na(RUN)) stop("recounting edges needs the run directory: set VIRNEST_FULLGENOME_RUN")
  fs = list.files(file.path(RUN, dir_name), pattern = "\\.csv\\.gz$", full.names = TRUE)
  message(sprintf("counting edges over %d files in %s (threshold %.2f)...",
                  length(fs), dir_name, MG_THRESHOLD))
  Wm = matrix(0L, n, n, dimnames = list(genomes, genomes)); nu = 0L
  for (i in seq_along(fs)) {
    # suppressWarnings alone leaves readr's "New names" MESSAGE, which fires once
    # per file and would bury the progress output under ~2700 lines.
    m2 = suppressMessages(suppressWarnings(
      try(read_csv(fs[i], show_col_types = FALSE, progress = FALSE), silent = TRUE)))
    if (inherits(m2, "try-error") || !nrow(m2)) next
    m2 = column_to_rownames(m2, var = colnames(m2)[1])
    if (from_pa) {
      keep = intersect(colnames(m2), genomes)       # PA files are ProCs x genomes
      if (length(keep) < 2) next
      Xc = t(as.matrix(m2[, keep, drop = FALSE]) > 0)
      d  = jaccard_from(Xc); diag(d) = NA_real_
    } else {
      keep = intersect(rownames(m2), genomes)       # distance files are genome x genome
      if (length(keep) < 2) next
      d = symmetrise(as.matrix(m2[keep, keep, drop = FALSE]))
    }
    Wm[keep, keep] = Wm[keep, keep] + ((d < MG_THRESHOLD) & !is.na(d))
    nu = nu + 1L
    if (i %% 250 == 0) message(sprintf("  %d/%d", i, length(fs)))
  }
  gz = gzfile(cache, "w")
  writeLines(sprintf("# n_used=%d threshold=%.2f", nu, MG_THRESHOLD), gz)
  suppressWarnings(write.table(cbind(genome = rownames(Wm), as.data.frame(Wm)), gz,
                               sep = ",", row.names = FALSE, qmethod = "double"))
  close(gz)
  message("  cached -> ", basename(cache))
  list(W = Wm[ord, ord], n_used = nu)
}

resU = count_edges(file.path(tabdir, "mg_edge_counts_genomes.csv.gz"),
                   "VirNestMG/unifrac_unweighted_results", FALSE)
resJ = count_edges(file.path(tabdir, "mg_edge_counts_jaccard.csv.gz"),
                   "VirNestMG/presence_absence_matrices", TRUE)
WU = resU$W; diag(WU) = NA; n_used = resU$n_used
WJ = resJ$W; diag(WJ) = NA
for (tag in c("UniFrac", "Jaccard")) {
  Wm = if (tag == "UniFrac") WU else WJ
  z = Wm[!is.na(Wm) & Wm > 0]
  message(sprintf("  MG (%s): %s of %s pairs linked; max %d", tag,
                  format(length(z) / 2, big.mark = ","),
                  format(sum(!is.na(Wm)) / 2, big.mark = ","), max(z)))
}

# --- the 2x2 panel ----------------------------------------------------------
SW = 5.0; SGAP = 1.2; GAP = 2.5
PAD = GAP + 2 * SW + SGAP

# One scale for the two DISTANCE panels, anchored on the lower of their 2nd
# percentiles so neither clips.
ZLO = min(quantile(U[ord, ord], 0.02, na.rm = TRUE),
          quantile(J[ord, ord], 0.02, na.rm = TRUE))
message(sprintf("shared distance scale: [%.3f, 1]", ZLO))

dist_cols = function(M) {
  Mo = M[ord, ord]
  out = RAMP_D[ceiling(pmin(pmax((Mo - ZLO) / (1 - ZLO), 0), 1) * 127) + 1]
  out[is.na(Mo)] = "#FFFFFF"; out
}
edge_cols = function(Wm) { out = BFILLS[findInterval(Wm, BINS)]; out[is.na(Wm)] = "#FFFFFF"; out }

mat_panel = function(cols, title, tag = "") {
  # asp = 1 makes one genome the same size on both axes, so each matrix is square
  # whatever shape its layout cell happens to be.
  par(mar = c(0.7, 1.4, 2.8, 1.4), xaxs = "i", yaxs = "i")
  plot(NA, xlim = c(-PAD, n + 0.5), ylim = c(0.5, n + 0.5),
       axes = FALSE, xlab = "", ylab = "", asp = 1)
  rasterImage(as.raster(matrix(cols, n, n)), 0.5, 0.5, n + 0.5, n + 0.5,
              interpolate = FALSE)
  segments(head(brk, -1) + 0.5, 0.5, head(brk, -1) + 0.5, n + 0.5, col = "white", lwd = 1.3)
  segments(0.5, n - head(brk, -1) + 0.5, n + 0.5, n - head(brk, -1) + 0.5,
           col = "white", lwd = 1.3)
  rect(0.5, 0.5, n + 0.5, n + 0.5, border = "grey55", lwd = 0.6)
  yl = n - seq_len(n) + 0.5
  rect(-PAD, yl, -PAD + SW, yl + 1, col = COL_FAM[fam_o], border = NA)
  rect(-GAP - SW, yl, -GAP, yl + 1, col = COL_HOST[host_o], border = NA)
  mtext(title, side = 3, line = 0.9, adj = 0.5, font = 2, cex = 1.02)
  # panel letter, as cited in the caption (a-d)
  if (nzchar(tag)) mtext(tag, side = 3, line = 0.9, adj = 0, font = 2, cex = 1.35)
}

key_block = function(x, ttl, cols) {
  text(x + 0.075, 0.93, ttl, adj = 0.5, cex = 1.14, font = 2)
  for (i in seq_along(cols)) {
    yy = 0.80 - (i - 1) * 0.26
    rect(x, yy - 0.16, x + 0.022, yy, col = cols[i], border = "grey60", lwd = 0.4)
    text(x + 0.034, yy - 0.08, names(cols)[i], adj = 0, cex = 1.02)
  }
}

out_panel = file.path(figdir, "three_distances_panel.pdf")
pdf(out_panel, width = 13.0, height = 14.8, bg = "white")
layout(matrix(c(1, 2, 3, 3, 4, 5, 6, 6), nrow = 4, byrow = TRUE),
       widths = c(1, 1), heights = c(1, 0.21, 1, 0.15))

mat_panel(dist_cols(U), "VirNest (UniFrac)", "a")
mat_panel(dist_cols(J), "VirNest (Jaccard)", "b")

# legend row 1: the distance scale, then the two categorical keys beside it
par(mar = c(0.2, 1.4, 0.2, 1.4))
plot(NA, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "")
bx0 = 0.06; bx1 = 0.30
rasterImage(as.raster(matrix(RAMP_D, nrow = 1)), bx0, 0.52, bx1, 0.82)
rect(bx0, 0.52, bx1, 0.82, border = "grey55", lwd = 0.5)
text((bx0 + bx1) / 2, 0.93, "Distance", adj = 0.5, cex = 1.14, font = 2)
text(c(bx0, bx1), 0.40, c(sprintf("%.2f or less", ZLO), "1.00"),
     cex = 1.04, col = "grey25", adj = 0.5)
key_block(0.42, "Family", COL_FAM)
key_block(0.70, "Host class", COL_HOST)

mat_panel(edge_cols(WU), "VirNest-MG (UniFrac)", "c")
mat_panel(edge_cols(WJ), "VirNest-MG (Jaccard)", "d")

# legend row 2: the edge-count scale, centred under the pair of panels
par(mar = c(0.2, 1.4, 0.2, 1.4))
plot(NA, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "")
ex0 = 0.36; ex1 = 0.64
text((ex0 + ex1) / 2, 0.93, "Edges per genome pair", adj = 0.5, cex = 1.14, font = 2)
bw = (ex1 - ex0) / length(BFILLS)
for (i in seq_along(BFILLS)) {
  x0 = ex0 + (i - 1) * bw
  rect(x0, 0.52, x0 + bw, 0.82, col = BFILLS[i], border = "grey60", lwd = 0.4)
  text(x0 + bw / 2, 0.40, BLABS[i], cex = 1.04, col = "grey25")
}
dev.off()
message("saved -> ", out_panel)

# --- reach counts -----------------------------------------------------------
autg = ord[fam_o == "Autographiviridae"]
minz = apply(U[autg, REF_Z, drop = FALSE], 1, min, na.rm = TRUE)
mink = apply(U[autg, REF_K, drop = FALSE], 1, min, na.rm = TRUE)
message(sprintf("  VirNest: Autographiviridae under %.2f to Zobellviridae %d, to Kyanoviridae %d (best %.4f / %.4f)",
                VN_THRESHOLD, sum(minz < VN_THRESHOLD), sum(mink < VN_THRESHOLD),
                min(minz), min(mink)))
for (tag in c("UniFrac", "Jaccard")) {
  Wm = if (tag == "UniFrac") WU else WJ
  message(sprintf("  MG (%s): Autographiviridae with >=1 edge to Zobellviridae %d, to Kyanoviridae %d",
                  tag, sum(rowSums(Wm[autg, REF_Z, drop = FALSE], na.rm = TRUE) > 0),
                  sum(rowSums(Wm[autg, REF_K, drop = FALSE], na.rm = TRUE) > 0)))
}

# --- the group aggregate (UniFrac edges) ------------------------------------
grp = ifelse(fam_o != "Autographiviridae", fam_o,
             ifelse(host_o == "cyanobacterial", "Autographiviridae (cyano host)",
                    ifelse(host_o == "no identifiable host",
                           "Autographiviridae (no host id)", "Autographiviridae (other host)")))
LV = c("Autographiviridae (cyano host)", "Autographiviridae (no host id)",
       "Autographiviridae (other host)", "Zobellviridae", "Kyanoviridae")
LV = LV[LV %in% grp]
g  = factor(grp, levels = LV)
Wz = WU; Wz[is.na(Wz)] = 0
E  = rowsum(t(rowsum(Wz, g)), g)[LV, LV, drop = FALSE]
diag(E) = diag(E) / 2                     # within-group pairs counted twice
sz = table(g)
P  = outer(as.numeric(sz), as.numeric(sz))
diag(P) = as.numeric(sz) * (as.numeric(sz) - 1) / 2
dens = E / P

outD = file.path(figdir, "family_edges_mg.pdf")
pdf(outD, width = 10.2, height = 7.6, bg = "white")
par(mar = c(7.0, 13.5, 4.2, 1.2), xaxs = "i", yaxs = "i")
k = length(LV); sc = dens; sc[sc == 0] = NA
image(1:k, 1:k, t(log10(sc)[k:1, ]), axes = FALSE, xlab = "", ylab = "",
      col = colorRampPalette(c("#F2F0F7", "#BCBDDC", "#6A51A3", "#3F007D"))(64))
rng = range(log10(sc), na.rm = TRUE)
SHORT = sub("^Autographiviridae \\((.*)\\)$", "Auto: \\1", LV)
axis(1, 1:k, sprintf("%s (%d)", SHORT, as.integer(sz)), las = 2, tick = FALSE,
     cex.axis = 0.80, line = -0.4)
axis(2, k:1, sprintf("%s  (n=%d)", LV, as.integer(sz)), las = 1, tick = FALSE,
     cex.axis = 0.80, line = -0.4)
for (i in 1:k) for (j in 1:k) {
  hot = !is.na(sc[i, j]) && (log10(sc[i, j]) - rng[1]) / diff(rng) > 0.62
  text(j, k - i + 1 + 0.13, if (dens[i, j] == 0) "0" else sprintf("%.3f", dens[i, j]),
       cex = 0.90, font = 2, col = if (hot) "white" else "grey12")
  text(j, k - i + 1 - 0.20, sprintf("(%s edges)", format(round(E[i, j]), big.mark = ",")),
       cex = 0.66, col = if (hot) "grey85" else "grey40")
}
mtext("VirNest-MG (UniFrac): edges per possible genome pair", side = 3, line = 2.7,
      cex = 1.02, font = 2, adj = 0)
mtext(sprintf("an edge = one pair with D_U < %.2f inside one protein component, summed over %s components",
              MG_THRESHOLD, format(n_used)), side = 3, line = 1.5, cex = 0.74,
      col = "grey35", adj = 0)
dev.off()
message("saved -> ", outD)

cacheE = file.path(tabdir, "family_edges_mg.csv")
writeLines(sprintf("# n_used=%d threshold=%.2f", n_used, MG_THRESHOLD), cacheE)
suppressWarnings(write.table(cbind(group = rownames(E), as.data.frame(E)), cacheE,
                             append = TRUE, sep = ",", row.names = FALSE, qmethod = "double"))

# --- per-genome audit table -------------------------------------------------
VN_LEVEL = "lev4"; MG_LEVEL = "lev2"
load_h = function(p) read_csv(p, show_col_types = FALSE) %>%
  column_to_rownames(var = colnames(.)[1])
h_vn = load_h(file.path(REPO, "data/votus/simulation/fullgenome/virnest_unifrac/hierarchy/vOTU_DF_treshold_0.8.csv.gz"))
h_mg = load_h(file.path(REPO, "data/votus/simulation/fullgenome/virnestmg_unifrac/hierarchy/vOTU_DF_treshold_0.1.csv.gz"))
join_class = function(h, lev) {
  gg = intersect(ord, rownames(h))
  grpv = setNames(h[gg, lev], gg); famv = setNames(fam_o[match(gg, ord)], gg)
  gz2 = unique(grpv[famv == "Zobellviridae"]); gk2 = unique(grpv[famv == "Kyanoviridae"])
  out = setNames(rep("not in this run", length(ord)), ord)
  wz = grpv %in% gz2 & famv != "Zobellviridae"
  wk = grpv %in% gk2 & famv != "Kyanoviridae"
  out[gg] = ifelse(wz & wk, "with both",
             ifelse(wz, "with Zobellviridae",
             ifelse(wk, "with Kyanoviridae", "own family only")))
  out
}
join_vn = join_class(h_vn, VN_LEVEL); join_mg = join_class(h_mg, MG_LEVEL)
message(sprintf("  VirNest %s: %s", VN_LEVEL,
                paste(sprintf("%s %d", names(table(join_vn)), table(join_vn)), collapse = ", ")))
message(sprintf("  VirNest-MG %s: %s", MG_LEVEL,
                paste(sprintf("%s %d", names(table(join_mg)), table(join_mg)), collapse = ", ")))

ann = data.frame(genome = ord, family = fam_o, host_class = host_o, habitat = mar_o,
                 db_host = db_host[ord], db_sample = db_samp[ord],
                 host_source = host_src[match(ord, genomes)],
                 virnest_group = join_vn[ord], virnestmg_group = join_mg[ord],
                 min_unifrac_to_zobell = apply(U[ord, REF_Z, drop = FALSE], 1,
                   function(r) suppressWarnings(min(r, na.rm = TRUE))),
                 min_unifrac_to_kyano = apply(U[ord, REF_K, drop = FALSE], 1,
                   function(r) suppressWarnings(min(r, na.rm = TRUE))),
                 mg_unifrac_edges_to_zobell = rowSums(WU[, REF_Z, drop = FALSE], na.rm = TRUE),
                 mg_unifrac_edges_to_kyano  = rowSums(WU[, REF_K, drop = FALSE], na.rm = TRUE),
                 mg_jaccard_edges_to_zobell = rowSums(WJ[, REF_Z, drop = FALSE], na.rm = TRUE),
                 mg_jaccard_edges_to_kyano  = rowSums(WJ[, REF_K, drop = FALSE], na.rm = TRUE),
                 row.names = NULL)
write_csv(ann, file.path(tabdir, "genome_host_habitat.csv"))
message("saved -> ", file.path(tabdir, "genome_host_habitat.csv"))

cat("\nedges per possible pair (UniFrac):\n"); print(round(dens, 4))
