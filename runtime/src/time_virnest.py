"""Time VirNest and VirNest-MG, without reference genomes, step by step, sharing one
protein nSBM fit.

    python src/time_virnest.py --contigs X.fasta --output-dir W --results-dir R [--random-seed 42]

In the package (virnest 0.1.0), VirNest and VirNest-MG fit the SAME protein nSBM (same
filtered network, same seed) and differ only in the trees built from it. Run separately,
the package fits it twice. Here it is fitted once and both methods build their own trees
from it, so the session does the expensive step once and each method's time is still
complete (it includes the shared steps once). Steps, in run_virnest() order:

    shared   prodigal, mmseqs2 (study proteins only), protein_mapping, protein_nsbm_fit
    VirNest  protein_trees (consensus tree), presence_absence, distance, votu   (t = 0.8)
    -MG      protein_trees (per-component trees), presence_absence, distance, votu (t = 0.1)

protein_nsbm_fit and protein_trees are virnest.run_virnest.compute_protein_clusters split
in two, its code copied unchanged. The fitted tables are hashed before and after each
method's trees; the run stops if building one method's trees changed the shared fit.
Per step: wall-clock seconds and peak RSS of the process tree. Also recorded: proteins,
raw MMseqs2 hits, and hits passing the network filter. Writes VirNest.json, VirNest-MG.json;
with --progress-jsonl every step is also appended there the moment it finishes.
"""
import argparse
import hashlib
import json
import os
import shutil
import threading
import time
from io import StringIO
from pathlib import Path

import psutil

METHODS = (("VirNest", False, 0.8), ("VirNest-MG", True, 0.1))
SAMPLE_EVERY_S = 0.5


def append_progress(path, record):
    """Append one finished step to the progress file (JSON lines), at once."""
    if not path:
        return
    import datetime
    line = dict(record, finished_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"))
    with open(path, "a") as fh:
        fh.write(json.dumps(line) + "\n")


class Steps:
    """Wall time and peak RSS of this process tree, per labelled step."""

    def __init__(self, progress=None):
        self.proc, self.label, self.peaks, self.walls = psutil.Process(), None, {}, {}
        self.progress = progress
        self.done = threading.Event()
        threading.Thread(target=self._sample, daemon=True).start()

    def _rss(self):
        total = 0
        for p in [self.proc] + self.proc.children(recursive=True):
            try:
                total += p.memory_info().rss
            except (psutil.NoSuchProcess, psutil.AccessDenied):
                pass
        return total

    def _sample(self):
        while not self.done.wait(SAMPLE_EVERY_S):
            if self.label:
                self.peaks[self.label] = max(self.peaks.get(self.label, 0), self._rss())

    def run(self, label, func, *a):
        self.label, start = label, time.perf_counter()
        result = func(*a)
        self.walls[label] = time.perf_counter() - start
        print(f"[time_virnest] {label}: {self.walls[label]:.1f} s", flush=True)
        tool, _, step = label.rpartition(":")
        append_progress(self.progress, {"tool": tool or "shared", "step": step,
                                        "wall_s": round(self.walls[label], 2),
                                        "peak_rss_gb": round(self.peaks.get(label, 0) / 1e9, 3)})
        return result

    def record(self, label, shared=False):
        return {"step": label.split(":", 1)[-1], "wall_s": round(self.walls[label], 2),
                "peak_rss_gb": round(self.peaks.get(label, 0) / 1e9, 3), "shared": shared}


def fit_hash(analyzer):
    """Hash every DataFrame on the fitted object, to detect changes."""
    import pandas as pd
    h = hashlib.sha256()
    for name, value in sorted(vars(analyzer).items()):
        if isinstance(value, pd.DataFrame):
            h.update(name.encode() + pd.util.hash_pandas_object(value, index=True).values.tobytes())
    return h.hexdigest()


def protein_nsbm_fit(protein_network, e_value, bit_score, min_component_size, random_seed):
    """compute_protein_clusters, up to and including the nSBM fit (code unchanged)."""
    import pandas as pd
    from virnest import VirNest
    from virnest.utils.config import get_global_config
    config = get_global_config()
    pro_pro_net = pd.read_csv(protein_network, sep="\t", header=None)
    if len(pro_pro_net.columns) == 13:
        pro_pro_net.set_index(0, inplace=True)
    pro_pro_net.columns = ["Query accession", "Target accession", "Sequence identity", "Length",
                           "Mismatches", "Gap openings", "Query start", "Query end", "Target start",
                           "Target end", "E-value", "Bit score"]
    protein_eval = pro_pro_net[pro_pro_net["E-value"] <= e_value]
    protein_filtered = protein_eval[protein_eval["Bit score"] >= bit_score]
    network_constructor = VirNest.Construct_Network(
        protein_filtered, treshold=min_component_size, min_prot_per_component=min_component_size)
    network_constructor.create_Protein_network()
    analyzer = VirNest.Network_clustering(
        network_constructor, seed_=random_seed, distribution_type="real-exponential",
        unweighted=not config.params.weighted_proteins)
    analyzer.get_hierarchy()
    return analyzer


def protein_trees(analyzer, multigraph, distance_type):
    """compute_protein_clusters, after the fit (code unchanged; UniFrac branch)."""
    from Bio import Phylo
    from virnest import VirNest
    from virnest.utils.config import get_global_config
    assert distance_type.startswith("unifrac")
    config = get_global_config()
    df_dir, tree_dir = Path(config.output_paths.PCS_DF_DIR), Path(config.output_paths.PCS_TREE_DIR)
    df_dir.mkdir(parents=True, exist_ok=True)
    tree_dir.mkdir(parents=True, exist_ok=True)
    tree_builder = VirNest.Contruct_tree(analyzer)
    if multigraph:
        tree_builder.store_DFs_hierarchy(analyzer, df_dir)
        tree_builder.Construct_tree_consensus_MG(store_path_trees=tree_dir, store_path_dfs=df_dir)
    else:
        tree_builder.tree_df = tree_builder.construct_tree_df(
            tree_builder.output_nSBM_GT_res_hierarchy.Consensus_t_df, is_protein_clustering=True)
        tree_builder.tree_nwk = tree_builder.Construct_tree_consensus(
            tree_builder.tree_df, lev_conTree=tree_builder.lev_conTree, dir_t=tree_builder.dir_t,
            name=tree_builder.name, weighted_tree=tree_builder.weighted_tree)
        tree_fin = Phylo.read(StringIO(str(tree_builder.tree_nwk[0])), "newick")
        Phylo.write(tree_fin, tree_dir / "Tree_result_PCs.nwk", "newick")
        tree_builder.tree_df.to_csv(df_dir / "DF_result_PCs.csv.gz", compression="gzip")
    return str(df_dir), str(tree_dir)


def network_counts(proteins_faa, hits_m8, e_value, bit_score):
    with open(proteins_faa) as fh:
        n_proteins = sum(1 for line in fh if line.startswith(">"))
    n_hits = n_kept = 0
    with open(hits_m8) as fh:                  # BLAST tab: e-value col 11, bit score col 12
        for line in fh:
            f = line.split("\t")
            n_hits += 1
            if f[0] != f[1] and float(f[10]) <= e_value and float(f[11]) >= bit_score:
                n_kept += 1
    return {"n_proteins": n_proteins, "n_mmseqs2_hits": n_hits, "n_filtered_hits": n_kept}


def configure(out_dir, contigs, multigraph, threshold, seed):
    from virnest.utils.config import get_global_config, set_output_dir
    set_output_dir(out_dir)
    config = get_global_config()
    config.input_paths.GENOME_FILE = Path(contigs).resolve()
    config.update_parameters(   # run_virnest() defaults, no reference genomes
        vOTU_thresholds=[threshold], distance_type="unifrac_unweighted", multigraph=multigraph,
        protein_network_threshold=2, e_value=1e-5, bit_score=50, seed_=seed, weighted_proteins=True,
        min_prot_in_procs=[2], min_protein_component_size=60, min_votu_size=0, weighted_vOTU=False,
        weighted_tree=True, use_reference=False, reference_prefix="REFSEQ|")
    config.create_output_directories(config.params.distance_type)
    return config


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--contigs", required=True)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--results-dir", required=True)
    p.add_argument("--random-seed", type=int, default=42)
    p.add_argument("--progress-jsonl", default=None, help="append each finished step here (e.g. on Drive)")
    a = p.parse_args()
    out = Path(a.output_dir)
    if out.exists():
        shutil.rmtree(out)                      # the package globs its output folders: start clean
    (out / "no_reference").mkdir(parents=True)  # the package builds reference paths; none are used
    os.environ["VIRNEST_REFERENCE_DIR"] = str((out / "no_reference").resolve())
    os.environ.setdefault("MPLBACKEND", "Agg")

    from virnest.preprocessing.compute_protein_similarity import main as run_mmseqs2
    from virnest.preprocessing.generate_genome_matrix import run_generate_genome_matrix
    from virnest.preprocessing.predict_genes import run_prodigal
    from virnest.run_virnest import compute_distance, compute_presence_absence, compute_votu
    from virnest.utils.virnest_shared_utils import should_use_count_matrix, should_use_weighted_unifrac

    config = configure(out / "VirNest", a.contigs, False, 0.8, a.random_seed)
    ip, prm = config.intermediate_paths, config.params
    hits, mapping, faa = ip.MMSEQS2_OUTPUT, ip.PA_MATRIX, ip.PRODIGAL_PROTEINS   # absolute; kept for both methods
    st = Steps(a.progress_jsonl)
    shared = ["prodigal", "mmseqs2", "protein_mapping", "protein_nsbm_fit"]
    st.run("prodigal", run_prodigal)
    st.run("mmseqs2", run_mmseqs2)
    st.run("protein_mapping", run_generate_genome_matrix)
    analyzer = st.run("protein_nsbm_fit", protein_nsbm_fit, str(hits), prm.e_value, prm.bit_score,
                      prm.min_protein_component_size, prm.seed_)
    before = fit_hash(analyzer)
    counts = network_counts(faa, hits, prm.e_value, prm.bit_score)

    results_dir = Path(a.results_dir)
    results_dir.mkdir(parents=True, exist_ok=True)
    for name, multigraph, threshold in METHODS:
        c = configure(out / name, a.contigs, multigraph, threshold, a.random_seed)
        dt = c.params.distance_type
        pc_df, pc_tree = st.run(f"{name}:protein_trees", protein_trees, analyzer, multigraph, dt)
        if fit_hash(analyzer) != before:
            raise RuntimeError(f"building the {name} trees changed the shared nSBM fit")
        pa = st.run(f"{name}:presence_absence", compute_presence_absence, str(mapping), multigraph, pc_df,
                    c.params.protein_network_threshold, dt, c.params.min_prot_in_procs)
        dist = st.run(f"{name}:distance", compute_distance, str(mapping), multigraph, pa, pc_tree,
                      c.params.protein_network_threshold, dt, should_use_weighted_unifrac(dt),
                      should_use_count_matrix(dt))
        st.run(f"{name}:votu", compute_votu, c.params.vOTU_thresholds, multigraph, dist, dt)
        result = {"tool": name, "contigs_file": Path(a.contigs).name, "references": "none",
                  "multigraph": multigraph, "threshold": threshold, "random_seed": a.random_seed,
                  "shared_fit_unchanged": True, **counts,
                  "steps": [st.record(s, shared=True) for s in shared]
                  + [st.record(f"{name}:{s}") for s in ("protein_trees", "presence_absence", "distance", "votu")]}
        (results_dir / f"{name}.json").write_text(json.dumps(result, indent=2))
        print(json.dumps(result, indent=2), flush=True)
    st.done.set()


if __name__ == "__main__":
    main()
