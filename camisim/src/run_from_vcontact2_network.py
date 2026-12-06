"""
Run VirNest starting from an existing vConTACT2 protein-protein network,
instead of recomputing it via Prodigal + MMseqs2.

Chains the same lower-level pipeline functions the package's own CLI
(`virnest run-pipeline`) calls internally, but takes the protein network
and protein-to-contig mapping directly as arguments instead of deriving
them from a genome FASTA. Validated locally on IBD, CRC, and both CAMISIM
simulation datasets (see paper_code/results/*/vcontact2_pronet_reuse_test/).

Usage:
    python run_from_vcontact2_network.py \
        --protein-network  path/to/merged.self-diamond.tab \
        --protein-mapping  path/to/vConTACT_proteins.csv \
        --output-dir       path/to/output \
        [--multigraph / --no-multigraph]      (default: multigraph)
        [--threshold-values 0.1 0.2 0.3 ...]  (default: 0.1)
        [--min-component-size 60]             (default: 60, production value)
        [--distance-type unifrac_unweighted]  (default)
"""
import argparse
import sys
import time

from virnest.run_virnest import (
    compute_protein_clusters, compute_presence_absence,
    compute_distance, compute_votu,
)
from virnest.utils.config import set_output_dir, get_global_config
from virnest.utils.virnest_shared_utils import should_use_weighted_unifrac, should_use_count_matrix


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--protein-network", required=True, help="Path to the protein-protein similarity file (.m8/.tab/.tsv/.csv, optionally gzipped)")
    parser.add_argument("--protein-mapping", required=True, help="Path to the protein-to-contig mapping file (protein_id, contig_id, ...)")
    parser.add_argument("--output-dir", required=True, help="Where pipeline output gets written")
    parser.add_argument("--multigraph", dest="multigraph", action="store_true", default=True)
    parser.add_argument("--no-multigraph", dest="multigraph", action="store_false")
    parser.add_argument("--threshold-values", nargs="+", type=float, default=[0.1])
    parser.add_argument("--use-reference", action="store_true", default=False,
                        help="Annotate vOTUs against the RefSeq taxonomy CSV. Off by default: "
                             "compute_votu would otherwise require reference_viral_genome/ and "
                             "fail at the LAST step if it is absent.")
    parser.add_argument("--min-component-size", type=int, default=60)
    parser.add_argument("--protein-network-threshold", type=int, default=2)
    parser.add_argument("--e-value", type=float, default=1e-5)
    parser.add_argument("--bit-score", type=int, default=50)
    parser.add_argument("--random-seed", type=int, default=42)
    parser.add_argument("--distance-type", default="unifrac_unweighted")
    parser.add_argument("--label", default="run", help="Label used in log lines")
    args = parser.parse_args()

    def log(msg):
        print(f"[{args.label}] {msg}", flush=True)

    t0 = time.time()
    try:
        set_output_dir(args.output_dir)
        get_global_config().params.use_reference = args.use_reference
        log(f"output_dir set to {args.output_dir}")

        log("STEP 1: compute_protein_clusters starting...")
        pc_df_dir, pc_tree_dir = compute_protein_clusters(
            protein_network=args.protein_network, multigraph=args.multigraph,
            e_value=args.e_value, bit_score=args.bit_score,
            protein_network_threshold=args.protein_network_threshold,
            min_component_size=args.min_component_size, random_seed=args.random_seed,
            distance_type=args.distance_type,
        )
        log(f"STEP 1 done in {time.time()-t0:.1f}s -> pc_df_dir={pc_df_dir} pc_tree_dir={pc_tree_dir}")

        t1 = time.time()
        log("STEP 2: compute_presence_absence starting...")
        pa_dir = compute_presence_absence(
            protein_mapping=args.protein_mapping, multigraph=args.multigraph, pc_path=pc_df_dir,
            protein_network_threshold=args.protein_network_threshold, distance_type=args.distance_type,
            min_protein_thresholds=[args.protein_network_threshold],
        )
        log(f"STEP 2 done in {time.time()-t1:.1f}s -> pa_dir={pa_dir}")

        t2 = time.time()
        log("STEP 3: compute_distance starting...")
        distance_dir = compute_distance(
            protein_mapping=args.protein_mapping, multigraph=args.multigraph, pa_path=pa_dir,
            tree_path=pc_tree_dir, protein_network_threshold=args.protein_network_threshold,
            distance_type=args.distance_type,
            weighted_unifrac=should_use_weighted_unifrac(args.distance_type),
            use_count=should_use_count_matrix(args.distance_type),
        )
        log(f"STEP 3 done in {time.time()-t2:.1f}s -> distance_dir={distance_dir}")

        t3 = time.time()
        log("STEP 4: compute_votu starting...")
        compute_votu(args.threshold_values, args.multigraph, distance_dir, args.distance_type)
        log(f"STEP 4 done in {time.time()-t3:.1f}s")

        log(f"SUCCESS — full chain completed in {time.time()-t0:.1f}s. Output under: {args.output_dir}")
    except Exception as e:
        log(f"FAILED after {time.time()-t0:.1f}s: {type(e).__name__}: {e}")
        raise


if __name__ == "__main__":
    main()
