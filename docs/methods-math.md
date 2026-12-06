# VirNest — mathematical methods (linked to code)

Each section: the method, its equation(s), the implementing code (repo-relative), and key
parameters. Notation: `X` is a samples × features abundance matrix, entries $x_{sv}$;
$n$ = samples, $D$ = features. The nested-SBM fit itself is performed by the **`virnest`
package** (`VirNest.py`, its own repo); paths below point there where relevant.

---

## 1. Protein-content similarity and graph

### 1a · Protein–protein network
Prodigal ORFs → MMseqs2 all-vs-all; undirected graph with **bit score as edge weight**:
$$\text{keep }(p,q)\iff (E\text{-val}\le 10^{-5})\wedge(\text{bit}\ge 50),\quad w_{pq}=\text{bit}_{pq},\ p\ne q$$
Code: `pipeline/00_prodigal_mmseqs2_protein_extraction_network_construction.ipynb`, `pipeline/01_VirNest_virus_cluster_estimation.ipynb`; `virnest:VirNest.Construct_Network`. Params: E≤1e-5, bit≥50, min component size 2.

### 1b · Protein-cluster (ProC) presence/absence per contig
$$\text{PA}_{ck}=\mathbf 1[\exists\text{ protein}\in c\text{ in cluster }k]\quad(\text{or count if }\texttt{use\_count})$$
Drop clusters with < `i` proteins; drop all-zero contigs. Code: `virnest:Distance_calculation.calculate_PA`. Params: `i ∈ {2,3,4,5}` → the `vOTU_DF_treshold_{2..5}` files.

### 1c · Jaccard contig distance
$$d_J(a,b)=1-\frac{|P_a\cap P_b|}{|P_a\cup P_b|}$$
($P_a$ = ProC set of contig $a$; `scipy.pdist('jaccard')`). Code: `virnest:Distance_calculation.calculate_Jaccard_or_Cosine`; sim variants `src/simulation/evaluate_virnest_jaccard.py`, `evaluate_virnestmg_jaccard.py`.

### 1d · UniFrac contig distance (primary)
Contigs = communities, ProCs = features, ProC hierarchy tree $T$ with **branch lengths $b_e\equiv 1$**:
$$d_{\text{unw}}(a,b)=\frac{\sum_e b_e\,|\mathbf 1[e\in a]-\mathbf 1[e\in b]|}{\sum_e b_e\,\mathbf 1[e\in a\ \text{or}\ b]},\qquad
d_{\text{w,norm}}(a,b)=\frac{\sum_e b_e\,\big|\frac{m^a_e}{M^a}-\frac{m^b_e}{M^b}\big|}{\sum_e b_e\,\big(\frac{m^a_e}{M^a}+\frac{m^b_e}{M^b}\big)}$$
Backend `unifrac.*_fp32`. Code: `virnest:Distance_calculation.calculate_Unifrac / prepare_Unifrac / set_ALL_equal_length_one`. Param: $b_e\equiv1$ (`weight_type2`).

### 1e · vOTU graph from distance + threshold $t$
$$(a,b)\in E\iff d(a,b)<t,\quad w_{ab}=1-d(a,b)$$
Optional auto-threshold by target sparsity: $t^\star=\max\{t:\ \text{sparsity}(t)\ge s\}$, $s=0.99$. Code: `virnest:Construct_Network.create_network_from_unifrac_distance`, `Construct_VC.construct_virus_clusters`. Params: sweep $t\in\{0.2,\dots,0.8\}$; **selected VirNest $t=0.8$, VirNest-MG $t=0.1$**.

---

## 2. Nested Stochastic Block Model (VN-Ranks)
Degree-corrected **nested SBM** fit by minimizing description length (MDL, Peixoto 2014) — chooses #blocks and hierarchy depth automatically:
$$\hat{\boldsymbol b}=\arg\min_{\boldsymbol b}\ \Sigma,\qquad \Sigma=\underbrace{-\log P(\mathbf A\mid\boldsymbol b)}_{\text{SBM likelihood}}\ \underbrace{-\log P(\boldsymbol b)}_{\text{complexity penalty}}$$
Recursive (nested) prior → the rank hierarchy `lev0 … levN` (finest = vOTU). Weighted edges use a real-exponential covariate. Fit = graph-tool `minimize_nested_blockmodel_dl` (external); VirNest sets options + reads out the hierarchy. Code: `virnest:Network_clustering.nSBM_GT_res_hierarchy`, `Contruct_tree.get_Tree`. Params: `deg_corr=True`, `real-exponential`, seed 42.

---

## 3. Abundance aggregation up the hierarchy
$$X^{\text{lev}}_{s,g}=\sum_{c:\ \text{group}(c)=g} a_{s,c}$$
Code: `src/prediction/utils_load_vOTU_data.R` → `aggregate_votu_abundance` (`group_by(.votu) |> summarise(across(everything(), sum))`); vConTACT2 analogue `aggregate_vcontact2_vc_abundance` (unclustered → singleton). Default level `lev0`.

---

## 4. Prevalence (occurrence) filter
$$\text{min\_samples}=\operatorname{round}(p\cdot n),\qquad \text{keep }v\iff \sum_{s=1}^{n}\mathbf 1[x_{sv}>0]\ \ge\ \text{min\_samples}$$
Code: `src/prediction/utils_load_vOTU_data.R`, `load_votu_prediction_data` / `load_vcontact2_prediction_data`. **Param: $p=0.05$** → IBD $n{=}113\Rightarrow 6$, CRC $n{=}57\Rightarrow 3$. Shared by prediction and DA.

---

## 5. Sparse log-contrast (SLC) classifier
Zero-sum (log-contrast) sparse linear classifier on log-abundances; `trac::sparse_log_contrast`, `method="classif"`.
$$Z_{sv}=\log(x_{sv}+1),\quad y_s\in\{-1,+1\};\qquad
\hat\beta(\lambda)=\arg\min_{\beta}\frac1n\sum_s\ell(y_s,Z_{s\cdot}\beta)+\lambda\lVert\beta\rVert_1\ \text{ s.t. } \mathbf 1^\top\beta=0$$
CV: 50 Monte-Carlo splits (2/3 train), λ by inner CV, test AUC via `pROC` (`direction="<"`); selection frequency = folds selecting $v$ / 50. Code: `src/prediction/utils_r_trac_log_contrast.R` → `log_contrast_analysis_1_cv`. Params: 50×(2/3), nlam 50, pseudocount **1**, min_frac 5e-3, min_number 5.

---

## 6. trac (tree-aggregated log-contrast)
Same problem, coefficients reparametrized through the vOTU tree ($\beta=A\alpha$, $A\in\{0,1\}^{D\times\#\text{nodes}}$ from `phylo_to_A`) so whole clades can be selected:
$$\hat\alpha(\lambda)=\arg\min_{\alpha}\frac1n\sum_s\ell(y_s,Z_{s\cdot}A\alpha)+\lambda\lVert\alpha\rVert_1\ \text{ s.t. } \mathbf 1^\top A\alpha=0$$
A non-zero $\alpha_k$ aggregates the subtree under node $k$. CV as §5; aggregation frequency per node = folds with $\alpha_k\ne0$ / 50. Code: `src/prediction/utils_r_trac_log_contrast.R` → `Trac_analysis_1_cv` (`trac::trac`). Params: pseudocount 1, nlam 50, min_frac 5e-3 (as for SLC; Additional file 1: Table S1).

---

## 7. DESeq2 DA — `poscounts` size factors
NB-GLM disease(1) vs control(0). **`poscounts`** size factor (geometric mean over positive counts only) tolerates zero-heavy data where the default estimator collapses:
$$\tilde g_v=\exp\!\Big(\tfrac1{|S_v^+|}\sum_{s\in S_v^+}\log x_{sv}\Big),\ S_v^+=\{s:x_{sv}>0\};\quad \hat s_s=\operatorname*{median}_{v:\tilde g_v>0}\frac{x_{sv}}{\tilde g_v}$$
$$\log\mu_{sv}=\log\hat s_s+\beta_{0v}+\beta_{1v}\,\text{disease}_s,\quad x_{sv}\sim\text{NB}(\mu_{sv},\phi_v)$$
Counts prepped: values in $(0,1)\to 1$, then `round()`. Wald test on $\beta_{1v}$ (=log2FC), BH `padj`. Code: `src/differential_abundance/utils_differential_abundance.R` → `run_deseq2` (`sfType="poscounts"`). Param α=0.05.
> **Why poscounts:** on VirNest IBD, 291/292 features carry a zero → default size factors use only 1 feature and correlate ~0 with poscounts (degenerate). poscounts is the defensible choice.

---

## 8. LinDA
Linear model on log-ratio (CLR-type) transformed abundances, then mode-corrects the fold-change distribution to remove compositional bias:
$$W_{sv}=\log(x_{sv}+\text{pseudo})-\tfrac1D\sum_j\log(x_{sj}+\text{pseudo}),\qquad W_{\cdot v}\sim\beta_{0v}+\beta_{1v}\,\text{disease}$$
Code: `src/differential_abundance/utils_differential_abundance.R` → `run_linda` (`MicrobiomeStat::linda`). Params: pseudocount 0.25, α=0.05. **The robust, compositionally-aware method** (drives the reported DA counts).

---

## 9. Wilcoxon on CLR
$$\text{clr}(x)_{sv}=\log_2(x_{sv}+\text{pseudo})-\tfrac1D\sum_j\log_2(x_{sj}+\text{pseudo});\quad p_v=\text{Wilcoxon}(\text{clr}^{(1)}_v,\text{clr}^{(0)}_v)$$
BH/FDR across features. Code: `src/differential_abundance/utils_differential_abundance.R` → `run_wilcoxon_clr`. Param: pseudocount 0.5.
> Kept as an **agreement annotation only** — its "significance" is inflated by the CLR-closure artifact (e.g. vConTACT2/IBD 58–96 hits with LinDA ~0); reported DA = **DESeq2 ∪ LinDA**.

**Multi-method combine (DA panel d):** $p^{\min}_v=\min(p^{\text{DESeq2}}_v,p^{\text{LinDA}}_v,p^{\text{Wilcox}}_v)$ — `run_da_all_methods_min_padj`.

---

## 10. ARI / AMI — simulation clustering accuracy
Predicted partition $U$ vs true $V$, contingency $n_{ij}$, $a_i=\sum_j n_{ij}$, $b_j=\sum_i n_{ij}$:
$$\text{ARI}=\frac{\sum_{ij}\binom{n_{ij}}2-\big[\sum_i\binom{a_i}2\sum_j\binom{b_j}2\big]/\binom n2}{\tfrac12\big[\sum_i\binom{a_i}2+\sum_j\binom{b_j}2\big]-\big[\sum_i\binom{a_i}2\sum_j\binom{b_j}2\big]/\binom n2},\qquad
\text{AMI}=\frac{\text{MI}-\mathbb E[\text{MI}]}{\tfrac12[H(U)+H(V)]-\mathbb E[\text{MI}]}$$
**Scoring modes:** *remove unclassified* (score only clustered genomes) vs ***substitute unclassified*** (each unclustered genome → own singleton, so non-coverage is penalized). Ground truth with `unclassified/unassigned` labels dropped; scored on the **same set** (vConTACT2-processed ∩ ground truth) across all methods. Code: `src/simulation/utils_ari_ami_evaluation.py` → `evaluate_one_level` / `evaluate_all_thresholds_and_levels`. Param: `lev_true ∈ {genus, family}`.

---

## Parameter summary
| Parameter | Value | § |
|---|---|---|
| Protein hit filter | E ≤ 1e-5, bit ≥ 50 | 1a |
| ProC protein threshold | i ∈ {2,3,4,5} | 1b |
| UniFrac branch length | ≡ 1 | 1d |
| vOTU graph threshold $t$ | selected VirNest 0.8 / VirNest-MG 0.1 (sweep 0.2–0.8; auto sparsity ≥0.99) | 1e |
| nSBM | degree-corrected, MDL, real-exponential, seed 42 | 2 |
| Prevalence filter | $p=0.05$ → round(0.05·n) (IBD 6, CRC 3) | 4 |
| SLC/trac CV | 50 × (2/3 train), nlam 50 | 5–6 |
| Pseudocounts | SLC/trac **1**, LinDA **0.25**, Wilcoxon-CLR **0.5** | 5,8,9 |
| DESeq2 | sfType `poscounts`, (0,1)→1 then round | 7 |
| DA significance α | 0.05 (harmonized IBD & CRC) | 7–9 |
| Reported DA set | DESeq2 ∪ LinDA (Wilcoxon = annotation) | 8–9 |
