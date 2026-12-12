# Supplementary Methods — Improved Score

## Scope and rationale

The Improved Score is a study-specific heuristic network propagation score for exploratory prioritisation of potentially affected downstream proteins and kinases. It draws on established principles of biological network propagation [1], topology-aware perturbation analysis [2], signed and directed network contextualisation [3] and distance-dependent attenuation [4]. The equations and numerical settings below describe the implementation. The implementation combines established principles of biological network propagation, signed regulatory interactions and distance-dependent attenuation within a study-specific framework for exploratory network analysis.

## Regulatory reference network

The accompanying kinase-substrate database integrates data from OmniPath, HPRD, PhosphoSitePlus, Phospho.ELM, Reactome and DEPOP. The script takes the prepared regulatory evidence table as input. For each directed protein pair $(u,v)$, entries with reliability below 0.5 are discarded. Reliability values retained are clipped to [0,1] and raised to exponent 1.0. Stimulation-only entries receive $\sigma_i=+1$ and inhibition-only entries $\sigma_i=-1$. Entries annotated with both or neither are excluded, as are self-edges and undirected entries. Neither phosphorylation nor dephosphorylation automatically determines regulatory polarity. For retained entries, with reliability weight $r_i$:

$$R_{uv}=\sum_i r_i,\qquad P_{uv}=\frac{\sum_i\sigma_i r_i}{R_{uv}}.$$

Edges with absolute signed evidence sum below $10^{-12}$ are excluded. The confidence term is a bounded, monotonic transformation of accumulated evidence:

$$C_{uv}=1-\exp(-1.9 R_{uv}).$$

This limits the marginal contribution of additional evidence. 


## Structural support

BioGRID-derived candidate PPIs predicted using AlphaFold-Multimer and ColabFold, with five models per pair. For model $m$, the interface PAE (in Å) is transformed to $f_m=\max(0,\min(1,(15-\mathrm{iPAE}_m)/10))$. The manuscript's combined confidence is the mean of equally weighted actifpTM and transformed iPAE across five models:

$$q^{(1)}_{uv}=\frac{1}{5}\sum_{m=1}^5\frac{\mathrm{actifpTM}_m+f_m}{2}.$$

The propagation script reads the resulting `combined_score` (not the individual prediction metrics), retaining scores ≥0.4 on a 0–1 scale. Duplicate undirected pairs are combined by maximum. For indirect support, the ten strongest PPI neighbours of each endpoint are retained, then filtered at ≥0.6. For their shared eligible neighbours $X_{uv}$:

$$q^{(2)}_{uv}=\max_{x\in X_{uv}}\min(q_{ux},q_{vx}),$$

where the maximum is zero for no eligible neighbour. Direct support need not pass the top-ten or 0.6 indirect-expansion criteria. Effective PPI support and its amplification are

$$Q_{uv}=\min(1,q^{(1)}_{uv}+0.3q^{(2)}_{uv}),\qquad B_{uv}=1+2\min(Q_{uv},0.5).$$

The final regulatory edge weight is

$$W_{uv}=P_{uv}C_{uv}B_{uv}.$$

The booster is between 1 and 2. PPI support is optional, supplies no regulatory sign and creates no new causal edges. Indirect support is network proximity, not a prediction of direct binding. Physical compatibility alone does not establish productive kinase–substrate regulation [6]. 


## Improved propagation

Let $a_s$ be the signed assay-derived activity change for seed $s$. The script accepts finite measured values, including zero, without an additional magnitude threshold or kinase-class filter. Seed selection and statistical filtering, if performed, occur upstream. Unmapped seeds cannot propagate.

For each seed, initialise $A_s(s,0)=1$ and other amplitudes to zero. At each depth $d$, extend the previous frontier along outgoing regulatory edges; admit only arrivals at most one step beyond the earliest eligible arrival depth $d_s^*(v)$ for each target $v$. The earliest arrival is recorded for a nonzero individual extension **before** same-layer signed aggregation. Thus it is an algorithmic earliest arrival and need not equal a shortest path in the unweighted graph. For eligible extensions:

$$A_s(v,d)=\sum_{u\in\mathcal U_s(v,d)} A_s(u,d-1)W_{uv}.$$

The contribution at depth $d$ is

$$I_{s,v,d}=a_s\,0.7^d\,0.6^{d-d_s^*(v)}A_s(v,d).$$

The attenuation and additional-hop penalty affect the accumulated contribution at the current depth, not the unattenuated amplitude carried into the next frontier. Contributions into measured seed nodes are suppressed in the primary score, but those nodes may serve as intermediates. The cumulative protein score is

$$S_v^{(D)}=\sum_s\sum_{d=1}^{D}I_{s,v,d},$$

with the seed-score suppression applied. Same-depth paths are summed with their signs, so opposing influences may cancel. Self-edges are excluded; finite depth and the near-shortest allowance constrain cycles but do not enforce simple paths. No degree normalisation is applied: scores reflect cumulative network connectivity, not connectivity-independent intrinsic importance. Highly connected or extensively annotated proteins may be preferentially prioritised [5].


## Protein and kinase horizons

The configuration uses three steps for primary protein-level scores to emphasise relatively local regulatory relationships. The cumulative protein depth series covers steps 1–10. The seedwise kinase summary extends to ten steps to explore broader downstream influence. The geometric term decreases to 34.3% at depth 3 and approximately 2.82% at depth 10. These are pragmatic finite horizons, not calibrated biological distances. Edge weights and converging routes can offset attenuation; the decay term alone does not bound total signal or guarantee convergence.

For the kinase-specific analysis, the code first removes all incoming edges to **all** measured seeds (including measured zeros), then evaluates each nonzero mapped seed separately. Let $T_{s,v}^{(d)}$ be its cumulative score at depth $d$ on this modified graph, with $T^{(0)}=0$. Define

$$J_{s,v,d}=T_{s,v}^{(d)}-T_{s,v}^{(d-1)}.$$

$$K_s^{\mathrm{signed}}=\sum_v\sum_{d=1}^{10}J_{s,v,d},\qquad K_s^{\mathrm{abs}}=\sum_v\sum_{d=1}^{10}|J_{s,v,d}|.$$

The absolute depth-specific contribution is $K_{s,d}^{\mathrm{abs}}=\sum_v|J_{s,v,d}|$. Signed totals allow cancellation; absolute totals sum the magnitude of increments (not the absolute value of the cumulative total). No division by the number of targets is performed. Kinases with no nonzero contributions are omitted from the seedwise summary. For kinase-specific contribution scores, propagation through other seed kinases was excluded to characterise the downstream regulatory influence of each seed separately.

## Normalisation and descriptive thresholds

For each input dataset and each cumulative depth, maximum-absolute scaling is applied across graph proteins:

$$\widehat S_v^{(D)}=S_v^{(D)}/\max_j|S_j^{(D)}|.$$

Signed and absolute kinase totals are normalised separately across contributing seeds:

$$\widehat K_s^{\mathrm{signed}}=K_s^{\mathrm{signed}}/\max_j|K_j^{\mathrm{signed}}|,\qquad \widehat K_s^{\mathrm{abs}}=K_s^{\mathrm{abs}}/\max_j K_j^{\mathrm{abs}}.$$

Each absolute depth-specific kinase column is scaled by its own maximum across seeds. If a denominator is zero, the corresponding scores are zero. Signed scaling preserves zero, polarity and ordering; signed scores range from −1 to +1 and absolute kinase scores from 0 to 1. Normalisation is per invocation, not explicitly grouped by sex or kinase class. Separately normalised datasets cannot establish absolute between-group differences. Historical `signed_mean` and `abs_mean` columns contain sums, not means.

Raw protein depth increments are differences of successive cumulative raw scores, with the first depth unchanged. The normalised depth increments subtract independently normalised cumulative scores, and therefore reflect changes in relative influence, not just new raw signal. The normalised increments are not themselves constrained to [−1,1].



## Default parameters

| Parameter | Value |
|---|---:|
| Regulatory reliability minimum / exponent | 0.5 / 1.0 |
| Directed only / neutral excluded | True / True |
| Regulatory evidence aggregation | signed sum |
| Confidence coefficient | 1.9 |
| PPI score minimum / scale | 0.4 / 1.0 |
| PPI required | False |
| PPI maximum hops | 2 |
| Direct / indirect PPI weights | 1.0 / 0.3 |
| PPI length decay | 1.0 |
| Indirect PPI minimum / top neighbours | 0.6 / 10 |
| Indirect path aggregation | maximum bottleneck |
| PPI amplification coefficient / cap | 2.0 / 0.5 |
| Seed minimum absolute activity | 0.0 |
| Decay | 0.7 |
| Near-shortest allowance / extra-hop penalty | 1 / 0.6 |
| Primary depth / series maximum | 3 / 10 |
| Primary / seedwise seed transit | allowed / blocked |
| Normalisation | max-abs per dataset and depth |

All numerical settings are heuristic. The script also retains dormant optional three-hop PPI settings (weight 0.15), which are not used at the configured two-hop horizon.

## Sensitivity and interpretation

Depth series provides descriptive Pearson and Spearman correlations of raw scores against the maximum evaluated depth, over all graph nodes. The optional `--sensitivity` mode adds one-factor comparisons for decay, near-shortest allowance and penalty, confidence coefficient, PPI amplification and cap, and seed transit. 

Given the incomplete and context-dependent nature of available regulatory interaction data, the network-derived contribution scores provide an exploratory overview of potential regulatory effects rather than a quantitative representation of cellular signalling. No formal pathway-level activity score is computed. 


## References

1. Cowen L, Ideker T, Raphael BJ, Sharan R. Network propagation: a universal amplifier of genetic associations. *Nat Rev Genet.* 2017;18:551–562. https://doi.org/10.1038/nrg.2017.38
2. Tarca AL et al. A novel signaling pathway impact analysis. *Bioinformatics.* 2009;25:75–82. https://doi.org/10.1093/bioinformatics/btn577
3. Liu A et al. From expression footprints to causal pathways: contextualizing large signaling networks with CARNIVAL. *npj Syst Biol Appl.* 2019;5:40. https://doi.org/10.1038/s41540-019-0118-z
4. Katz L. A new status index derived from sociometric analysis. *Psychometrika.* 1953;18:39–43. https://doi.org/10.1007/BF02289026
5. Erten S, Bebek G, Ewing RM, Koyutürk M. DADA: Degree-Aware Algorithms for Network-Based Disease Gene Prioritization. *BioData Min.* 2011;4:19. https://doi.org/10.1186/1756-0381-4-19
6. Ubersax JA, Ferrell JE Jr. Mechanisms of specificity in protein phosphorylation. *Nat Rev Mol Cell Biol.* 2007;8:530–541. https://doi.org/10.1038/nrm2203
