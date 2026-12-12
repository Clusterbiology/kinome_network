# Score validation

The validation assesses whether the Score recovers established regulatory relationships in RAF–MEK–ERK and AKT signalling using synthetic single-kinase perturbations.

## Settings

- Synthetic activity changes: BRAF (+1 and −1) and AKT1 (+1).
- Full regulatory reference network: 7,089 proteins and 58,715 directed edges.
- Maximum propagation depth: 3; decay factor: 0.7.
- Seed freezing and kinome expansion disabled.
- Maximum-absolute normalisation per perturbation; absolute score cutoff ≥ 0.10.

## Results

| Perturbation | Expected directions recovered | Correct direction and cutoff ≥ 0.10 |
|---|---:|---:|
| BRAF (+1) | 8/8 | 6/8 |
| BRAF (−1) | 8/8 | 6/8 |
| AKT1 (+1) | 5/6 | 3/6 |

Across the two activation scenarios, 13 of 14 selected targets showed the expected regulatory direction, and nine also met the cutoff. GSK3B showed an opposite sign below the cutoff. BRAF inhibition reversed all network scores exactly.

These results support biological plausibility for exploratory protein-level propagation, not independent experimental validation or network-wide predictive accuracy.

## Reproduction

Run from the repository root with `improved_score_v03.py`, `KS_PS_OMNIPATH_merged_inferred_with_genes_04.csv` and `E_main_Av.txt` available:


Synthetic activity inputs are in `inputs/`; target scores, summary statistics are in `results/`. 



