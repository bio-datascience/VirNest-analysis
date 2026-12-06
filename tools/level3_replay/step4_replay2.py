"""Exact replay of the VirNest (single-graph) vOTU step of 0.1.0.

In 0.1.0 the vertex order of each gene-sharing component, which the nSBM result depends on, is a
Python set order (hash-seed dependent): nodes enter the graph from set(virus), and
networkx 3.4 iterates a subgraph view of a small component in the order of the component set.
The saved vOTU table records that order (state_to_df writes vertices in order), component by
component. This replay builds each component's graph with the vertices in the recorded order and
the edges in the order networkx's edge view would yield them (node by node, neighbours in the
parent graph's insertion order, which is deterministic). Usage:
  step4_replay2.py <dist_dir> <out_dir> <threshold> <saved_hierarchy.csv.gz>"""
import sys
import networkx as nx
import pandas as pd
from virnest import VirNest
from virnest.run_virnest import compute_votu
from virnest.utils.config import set_output_dir

dist_dir, out_dir, thr, saved = sys.argv[1:5]
rank = {c: i for i, c in enumerate(pd.read_csv(saved, index_col=0).index)}

def component_graph(parent, nodes):
    order = sorted(nodes, key=rank.__getitem__)
    H = nx.Graph()
    H.add_nodes_from(order)
    done = set()
    for n in order:                                   # networkx EdgeView order
        for nbr, data in parent._adj[n].items():
            if nbr in nodes and nbr not in done:
                H.add_edge(n, nbr, **data)
        done.add(n)
    return H

def get_networks(self, out_res_net_protein, Net_nx, align_same_level=True, unweighted=True):
    trees, res = [], None
    for comp in out_res_net_protein["greater_1000"]:
        comp = set(comp)
        missing = [n for n in comp if n not in rank]
        if missing:
            raise SystemExit(f"{len(missing)} contigs of a component are not in the saved table")
        res = self.nSBM_GT_res_hierarchy(self.create_GT(component_graph(Net_nx, comp)), unweighted=unweighted)
        trees.append(res["hierarchy_unweighted" if unweighted else "hierarchy_weighted"])
    return {"Res_nSBM": res, "trees": trees}

VirNest.Network_clustering.get_networks = get_networks
set_output_dir(out_dir)
compute_votu([float(thr)], False, dist_dir, "unifrac_unweighted")
