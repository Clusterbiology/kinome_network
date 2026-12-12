#!/usr/bin/env python3
"""Improved signed kinase network propagation.

Run: python improved_score.py
The raw activity table is expanded against Kinome.txt before propagation (step 33).
Direct upstream/downstream targets use the raw input (step 31).
Both transit variants are exported separately for cumulative and seedwise scores.
Use --activity-is-full --raw-activity RAW.tsv for an already expanded input.
Use --all-outputs for intermediate tables and --sensitivity for parameter checks.
Primary depth: 3; cumulative and seedwise depth series: 1–10.
"""
from __future__ import annotations

import argparse
import json
from io import StringIO
import math
from pathlib import Path
from typing import Dict, List

import networkx as nx
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

# Original configuration defaults.
KS_FILE = "KS_PS_OMNIPATH_merged_inferred_with_genes_04.csv"
KS_SRC_COL = "Source_GeneName"
KS_TGT_COL = "Target_GeneName"
KS_DIRECTED_COL = "is_directed"
KS_STIM_COL = "consensus_stimulation"
KS_INHIB_COL = "consensus_inhibition"
KS_CLASS_COL = "kinase_phosphatase_other"
KS_SCORE_COL = "reliability_score"
KS_MIN_SCORE = 0.5
KS_SCORE_GAMMA = 1.0
KS_COMBINE_POLICY = "signed_sum"
KS_DIRECTED_ONLY = True
KINOME_FILE = "Kinome.txt"
EXPR_FILE = "Kinome_A01_164_STK_Network_D_vs_B.txt"
ACTIVITY_IS_FULL = False
# None derives the result folder from the activity filename (without extension).
OUTDIR = None
OUT_PREFIX = "activity_PROP"  # appended to the contrast tag from the input filename
WRITE_ALL_OUTPUTS = False

# Default output switches (independent of the propagation parameters).
WRITE_UPSTREAM_DOWNSTREAM = True
WRITE_PER_NODE_IMPROVED = True
WRITE_IMPROVED_FREEZE_SEEDS = True
WRITE_DEPTH_SERIES = True
WRITE_DEPTH_SERIES_FREEZE = True
WRITE_SEEDWISE = True
WRITE_SEEDWISE_FREEZE = True

# Step 31: independent direct-interaction filters.
TARGETS_KS_MIN_SCORE = 0.0
TARGETS_REQUIRE_KS_DIRECTION = True
TARGETS_ACTIVITY_THRESHOLD = 0.0
EXPR_GENE_COL = "gene"
EXPR_VALUE_COL = "expression"
PPI_FILE = "E_main_Av.txt"
PPI_GENE1_COL = "Gene Name 1"
PPI_GENE2_COL = "Gene Name 2"
PPI_SCORE_COL = "combined_score"
PPI_MIN_SCORE = 0.4
PPI_NORM_MAX = 1.0
PPI_BETA = 2.0
PPI_HOPS = 2
PPI_TWOHOP_TAU = 0.6
PPI_TWOHOP_TOPK = 10
PPI_LAMBDA_1HOP = 1.0
PPI_LAMBDA_2HOP = 0.3
PPI_LAMBDA_3HOP = 0.15
PPI_TWOHOP_POLICY = "max_min"
PPI_THREEHOP_POLICY = "max_min"
PPI_GAMMA = 1.0
PPI_USE_EFFECTIVE_FOR_GATING = False
REQUIRE_PPI_SUPPORT = False
SOURCES_MIN_ABS_EXPR = 0.00
SOURCES_ONLY_KINASES = False
UPPERCASE_IDS = True
MAX_DEPTH = 3
DECAY = 0.7
SKIP_NEUTRAL_EDGES = True
FREEZE_SEEDS_AS_SOURCES = True
DEPTH_SERIES_TO = 10
NEAR_SHORTEST_DELTA    = 1
NEAR_SHORTEST_PENALTY  = 0.6
CONFIDENCE_LAMBDA      = 1.9
PPI_CAP                = 0.5

def _read_table_auto(path: str | Path) -> pd.DataFrame:
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"File not found: {path}")
    suf = p.suffix.lower()
    if suf in [".tsv", ".txt"]:
        return pd.read_csv(p, sep="\t", low_memory=False)
    if suf in [".csv"]:
        return pd.read_csv(p, low_memory=False)
    if suf in [".xlsx", ".xls"]:
        return pd.read_excel(p)
    return pd.read_csv(p, low_memory=False)

def read_kinome_table(path: str) -> pd.DataFrame:
    """Read a table by auto-detecting separator (tab or comma)."""
    p = Path(path)
    if not p.exists():
        raise SystemExit(f"ERROR: file does not exist: {p}")
    # try tab first, then comma
    for sep in ("\t", ","):
        try:
            df = pd.read_csv(p, sep=sep)
            # if only one column and it contains separators, try the other
            if df.shape[1] == 1 and any(other in df.columns[0] for other in ("\t", ",") if other != sep):
                continue
            return df
        except Exception:
            continue
    # fallback: let pandas guess
    return pd.read_csv(p, sep=None, engine="python")


def detect_gene_col(df: pd.DataFrame) -> str:
    """Guess the gene column name."""
    cols = [c.lower() for c in df.columns]
    for cand in ("gene", "genes", "symbol", "gene_name", "GeneSymbol".lower()):
        if cand in cols:
            return df.columns[cols.index(cand)]
    # fallback: if there is a column literally named 'gene'
    if "gene" in df.columns:
        return "gene"
    raise SystemExit(
        f"ERROR: could not detect gene column in columns: {list(df.columns)}"
    )


def coerce_numeric_series(s: pd.Series) -> pd.Series:
    """Try to coerce a series to numeric, preserving NaN for non-numeric."""
    return pd.to_numeric(s, errors="coerce")


def expand_kinome_activity(kinome_path: str | Path, activity_path: str | Path) -> pd.DataFrame:
    """Expand activity to the reference kinome."""
    kinome_p = Path(kinome_path)
    a01_p = Path(activity_path)
    df_k = read_kinome_table(str(kinome_p))
    df_e = read_kinome_table(str(a01_p))

    k_gene = detect_gene_col(df_k)
    e_gene = detect_gene_col(df_e)

    df_k = df_k.rename(columns={k_gene: "gene"})
    df_e = df_e.rename(columns={e_gene: "gene"})

    # strip and normalize gene keys for join
    df_k["gene"] = df_k["gene"].astype(str).str.strip()
    df_e["gene"] = df_e["gene"].astype(str).str.strip()

    # choose expression/value columns (everything except gene)
    value_cols = [c for c in df_e.columns if c != "gene"]
    if not value_cols:
        raise SystemExit("ERROR: expression file has no value columns (only gene column).")

    # 1) original behavior: all master genes (kinome), expression left-joined
    df_join = df_k[["gene"]].merge(df_e, on="gene", how="left")

    # 2) add all genes that are present in expression but missing in master
    extra = df_e.loc[~df_e["gene"].isin(df_k["gene"])]
    if not extra.empty:
        df_join = pd.concat([df_join, extra], ignore_index=True)

    # 3) remove duplicates by gene name (master rows win because they come first)
    df_join = df_join.drop_duplicates(subset=["gene"], keep="first")

    # fill: numeric -> 0 ; non-numeric -> ""
    for c in value_cols:
        num = coerce_numeric_series(df_join[c])
        # if at least one numeric value exists, treat column as numeric
        if num.notna().any():
            df_join[c] = num.fillna(0.0)
        else:
            df_join[c] = df_join[c].fillna("")
    return df_join


def _edge_sign_from_row(row: pd.Series) -> int:
    stim = row.get(KS_STIM_COL, np.nan)
    inhib = row.get(KS_INHIB_COL, np.nan)
    try: s = int(stim) if pd.notna(stim) else 0
    except Exception: s = 0
    try: i = int(inhib) if pd.notna(inhib) else 0
    except Exception: i = 0
    if s == 1 and i == 0: return +1
    if i == 1 and s == 0: return -1
    return 0

def load_ppi_graph() -> tuple[Dict[frozenset, float], Dict[str, List[tuple[str, float]]]]:
    """
    Returns:
      pair2w: direct PPI weight in [0,1] for frozenset({u,v})
      adj_sorted: dict u -> list[(v, w)] sorted by w desc, τ-filtered and top-k cropped
    """
    df = _read_table_auto(PPI_FILE)
    for c in [PPI_GENE1_COL, PPI_GENE2_COL]:
        df[c] = df[c].astype(str).str.strip()
        if UPPERCASE_IDS: df[c] = df[c].str.upper()
    df[PPI_SCORE_COL] = pd.to_numeric(df[PPI_SCORE_COL], errors="coerce")
    df = df.dropna(subset=[PPI_GENE1_COL, PPI_GENE2_COL, PPI_SCORE_COL])
    # Never silently clip 0..1000 STRING scores to 1 under a 0..1 setup.
    if PPI_NORM_MAX and PPI_NORM_MAX > 0 and not df.empty:
        if df[PPI_SCORE_COL].max() > PPI_NORM_MAX + 1e-8:
            raise ValueError(f"PPI scores exceed PPI_NORM_MAX={PPI_NORM_MAX}. Check score scale before analysis")
    df = df[df[PPI_SCORE_COL] >= PPI_MIN_SCORE].copy()

    w = df[PPI_SCORE_COL].clip(lower=0)
    if PPI_NORM_MAX and PPI_NORM_MAX > 0:
        w = (w / float(PPI_NORM_MAX)).clip(0, 1)
    else:
        m = w.max()
        w = (w / m).clip(0, 1) if m > 0 else (w * 0.0)

    pair2w: Dict[frozenset, float] = {}
    from collections import defaultdict
    adj = defaultdict(dict)

    for u, v, wn in zip(df[PPI_GENE1_COL], df[PPI_GENE2_COL], w):
        if not u or not v or u == v:
            continue
        fs = frozenset([u, v])
        pair2w[fs] = max(pair2w.get(fs, 0.0), float(wn))
        # undirected adjacency
        adj[u][v] = max(adj[u].get(v, 0.0), float(wn))
        adj[v][u] = max(adj[v].get(u, 0.0), float(wn))

    # Sort neighbors, apply top-k and tau
    adj_sorted: Dict[str, List[tuple[str, float]]] = {}
    for u, nbrs in adj.items():
        items = sorted(nbrs.items(), key=lambda t: t[1], reverse=True)
        if PPI_TWOHOP_TOPK and PPI_TWOHOP_TOPK > 0:
            items = items[:PPI_TWOHOP_TOPK]
        items = [(v, wv) for v, wv in items if wv >= PPI_TWOHOP_TAU]
        adj_sorted[u] = items

    return pair2w, adj_sorted

def _twohop_scores(u: str, v: str, adj: Dict[str, List[tuple[str, float]]]) -> List[float]:
    """Yield min-edge scores in [0,1] for all u-w-v two-hop candidates using filtered adj."""
    Nu = adj.get(u, [])
    Nv_map = dict(adj.get(v, []))
    out = []
    if not Nu or not Nv_map:
        return out
    for w, puw in Nu:
        pwv = Nv_map.get(w)
        if pwv is None:
            continue
        out.append(min(puw, pwv))  # path score is min-edge
    return out

def _threehop_scores(u: str, v: str, adj: Dict[str, List[tuple[str, float]]]) -> List[float]:
    """
    Yield min-edge scores in [0,1] for all 3-hop candidates u-x-y-v
    using the already τ-filtered and top-k-cropped adjacency.
    """
    Nu = adj.get(u, [])
    Nv_map = dict(adj.get(v, []))  # neighbor->w(y,v)
    out: List[float] = []
    if not Nu or not Nv_map:
        return out
    # Build quick access dict for each intermediate's neighbors when needed
    adj_dict_cache: Dict[str, Dict[str, float]] = {}
    for x, pux in Nu:
        Nx = adj.get(x, [])
        if not Nx:
            continue
        # cache dict for x neighbors
        if x not in adj_dict_cache:
            adj_dict_cache[x] = dict(Nx)
        Nx_dict = adj_dict_cache[x]
        # iterate y from x's filtered neighbors
        for y, pxy in Nx:
            pyv = Nv_map.get(y)
            if pyv is None:
                continue
            out.append(min(pux, pxy, pyv))
    return out

def _aggregate_paths(scores: List[float], policy: str) -> float:
    if not scores:
        return 0.0
    if policy == "noisy_or":
        prod = 1.0
        for s in scores:
            prod *= (1.0 - s)
        return 1.0 - prod
    # default: "max_min"
    return max(scores)

def ppi_effective_for_ks_edges(
    ks_edges: List[tuple[str, str]],
    pair2w: Dict[frozenset, float],
    adj: Dict[str, List[tuple[str, float]]],
    hops: int = PPI_HOPS,
    lam1: float = PPI_LAMBDA_1HOP,
    lam2: float = PPI_LAMBDA_2HOP,
    lam3: float = PPI_LAMBDA_3HOP,
    gamma: float = PPI_GAMMA,
    policy2: str = PPI_TWOHOP_POLICY,
    policy3: str = PPI_THREEHOP_POLICY,
) -> Dict[tuple[str, str], float]:
    """
    Compute effective PPI support p_eff(u,v) in [0,1] for each KS edge (u,v):
      p_eff = clip01( λ1 p1 + λ2 γ^(2-1) p2 + λ3 γ^(3-1) p3 )
    with p1 = direct(u,v); p2 aggregates over u–w–v; p3 over u–x–y–v using
    bottleneck (min-edge) per path and hop-specific aggregation policy.
    """
    eff: Dict[tuple[str, str], float] = {}
    for (u, v) in ks_edges:
        p1 = pair2w.get(frozenset([u, v]), 0.0)
        if hops <= 1:
            eff[(u, v)] = min(1.0, lam1 * p1)
            continue

        # 2-hop
        p2_scores = _twohop_scores(u, v, adj)
        p2 = _aggregate_paths(p2_scores, policy2)
        peff = lam1 * p1 + lam2 * (gamma ** 1) * p2

        # 3-hop (optional)
        if hops >= 3:
            p3_scores = _threehop_scores(u, v, adj)
            p3 = _aggregate_paths(p3_scores, policy3)
            peff += lam3 * (gamma ** 2) * p3

        eff[(u, v)] = min(1.0, max(0.0, peff))
    return eff

def load_signed_KS_graph(
    ppi_pair2w: Dict[frozenset, float] | None = None,
    ppi_adj: Dict[str, List[tuple[str, float]]] | None = None
) -> tuple[nx.DiGraph, pd.DataFrame, Dict[str, str], dict]:
    df = _read_table_auto(KS_FILE)
    for c in [KS_SRC_COL, KS_TGT_COL]:
        df[c] = df[c].astype(str).str.strip()
        if UPPERCASE_IDS: df[c] = df[c].str.upper()
    df["_sign_"] = df.apply(_edge_sign_from_row, axis=1)

    # The class column describes the SOURCE ACTOR. A substrate must NEVER inherit it.
    # Keep multi-character PRO distinct from phosphatase P.
    role_map: Dict[str, str] = {}
    if KS_CLASS_COL in df.columns:
        classes = df[KS_CLASS_COL].astype(str).str.strip().str.upper()
        df[KS_CLASS_COL] = np.where(classes.str.startswith("PRO"), "PRO", classes.str[:1])
        role_priority = {"": 0, "O": 1, "PRO": 2, "P": 3, "K": 4}
        for source, cls in zip(df[KS_SRC_COL], df[KS_CLASS_COL]):
            if source in ("", "NAN", "NONE", "NULL"):
                continue
            if cls not in role_priority:
                continue
            if role_priority[cls] > role_priority.get(role_map.get(source, ""), 0):
                role_map[source] = cls

    raw_rows_total = len(df)

    if KS_SCORE_COL and KS_SCORE_COL in df.columns:
        df[KS_SCORE_COL] = pd.to_numeric(df[KS_SCORE_COL], errors="coerce").fillna(0.0)
        if KS_MIN_SCORE > 0:
            df = df[df[KS_SCORE_COL] >= KS_MIN_SCORE].copy()
    else:
        df[KS_SCORE_COL] = 1.0

    has_directed = KS_DIRECTED_COL in df.columns
    stats = {"raw_rows": int(raw_rows_total), "rows_after_filter": int(len(df)), "kept_edges": 0, "kept_edges_after_gating": 0, "nodes": 0}

    from collections import defaultdict
    agg_signed = defaultdict(float)
    agg_abs    = defaultdict(float)

    # How to combine multiple KS evidence rows for the same directed edge
    combine_policy = str(KS_COMBINE_POLICY).strip().lower()
    if combine_policy not in ("signed_sum", "max_abs"):
        combine_policy = "signed_sum"

    for _, r in df.iterrows():
        u = r[KS_SRC_COL]; v = r[KS_TGT_COL]
        if not u or not v or u == v: continue
        sign = int(r["_sign_"])
        if SKIP_NEUTRAL_EDGES and sign == 0: continue
        w = float(r[KS_SCORE_COL]); w = max(0.0, min(1.0, w)) ** float(KS_SCORE_GAMMA)
        if has_directed:
            try:
                is_dir = int(r[KS_DIRECTED_COL]) == 1 if pd.notna(r[KS_DIRECTED_COL]) else False
            except Exception:
                is_dir = False
        else:
            # Missing direction annotation does not justify a causal edge.
            if KS_DIRECTED_ONLY:
                raise ValueError(f"KS input missing required direction column {KS_DIRECTED_COL!r}")
            is_dir = False
        if KS_DIRECTED_ONLY and not is_dir:
            continue
        if combine_policy == "signed_sum":
            agg_signed[(u, v)] += sign * w
            agg_abs[(u, v)]    += w
            if not is_dir:
                agg_signed[(v, u)] += sign * w
                agg_abs[(v, u)]    += w
        else:  # combine_policy == "max_abs"
            # Keep only the single strongest evidence row (by weight) per directed edge.
            if w > agg_abs[(u, v)]:
                agg_abs[(u, v)] = w
                agg_signed[(u, v)] = sign * w
            if not is_dir and (w > agg_abs[(v, u)]):
                agg_abs[(v, u)] = w
                agg_signed[(v, u)] = sign * w

    # Prepare list of candidate edges that survive neutrality check to score PPI proximity
    candidate_edges: List[tuple[str, str]] = []
    edges_info: Dict[tuple[str, str], dict] = {}
    for (u, v), ssum in agg_signed.items():
        sumw = agg_abs[(u, v)]
        final_sign = 0 if abs(ssum) < 1e-12 else (1 if ssum > 0 else -1)
        if SKIP_NEUTRAL_EDGES and final_sign == 0:
            continue
        polarity = (ssum / sumw) if sumw > 0 else 0.0
        edges_info[(u, v)] = {
            "sign": int(final_sign),
            "ks_w": float(min(1.0, sumw)),
            "ks_sumw": float(sumw),
            "polarity": float(polarity),
        }
        candidate_edges.append((u, v))

    # Compute effective PPI support for candidate KS edges
    ppi_pair2w = ppi_pair2w or {}
    ppi_adj = ppi_adj or {}
    ppi_eff_map = ppi_effective_for_ks_edges(
        candidate_edges, ppi_pair2w, ppi_adj,
        hops=PPI_HOPS, lam1=PPI_LAMBDA_1HOP, lam2=PPI_LAMBDA_2HOP, lam3=PPI_LAMBDA_3HOP,
        gamma=PPI_GAMMA, policy2=PPI_TWOHOP_POLICY, policy3=PPI_THREEHOP_POLICY
    )

    # Build graph with gating
    G = nx.DiGraph()
    kept_edges = 0; kept_after_gate = 0
    for (u, v) in candidate_edges:
        info = edges_info[(u, v)]
        kept_edges += 1

        ppi_direct = float(ppi_pair2w.get(frozenset([u, v]), 0.0))
        ppi_eff = float(ppi_eff_map.get((u, v), ppi_direct))
        ppi_for_gate = ppi_eff if PPI_USE_EFFECTIVE_FOR_GATING else ppi_direct
        if REQUIRE_PPI_SUPPORT and ppi_for_gate <= 0.0:
            continue
        kept_after_gate += 1

        G.add_edge(
            u, v,
            sign=info["sign"],
            ks_w=info["ks_w"],
            ks_sumw=info["ks_sumw"],
            polarity=info["polarity"],
            ppi_w=ppi_eff,             # effective (1–3 hop) support in [0,1]
            ppi_w_direct=ppi_direct
        )
        if u not in G: G.add_node(u)
        if v not in G: G.add_node(v)

    for n in G.nodes():
        G.nodes[n]["role"] = role_map.get(n, "")

    stats.update({
        "kept_edges": kept_edges,
        "kept_edges_after_gating": kept_after_gate,
        "nodes": G.number_of_nodes()
    })
    return G, df, role_map, stats

def load_expression(expanded: pd.DataFrame | None = None) -> Dict[str, float]:
    """Load signed kinase activity changes, including zero-filled anchors."""
    # TSV write/read without persisting an intermediate file.
    df = (_read_table_auto(EXPR_FILE) if expanded is None else
          pd.read_csv(StringIO(expanded.to_csv(sep="\t", index=False)), sep="\t", low_memory=False))
    required = {EXPR_GENE_COL, EXPR_VALUE_COL}
    if not required.issubset(df.columns):
        raise ValueError(f"Kinase activity input missing columns: {sorted(required-set(df.columns))}")
    df = df.dropna(subset=[EXPR_GENE_COL]).copy()
    df[EXPR_GENE_COL] = df[EXPR_GENE_COL].astype(str).str.strip()
    if UPPERCASE_IDS: df[EXPR_GENE_COL] = df[EXPR_GENE_COL].str.upper()
    df = df[~df[EXPR_GENE_COL].isin(["", "NAN", "NONE", "NULL"])]
    df[EXPR_VALUE_COL] = pd.to_numeric(df[EXPR_VALUE_COL], errors="coerce")
    df = df.replace([np.inf, -np.inf], np.nan).dropna(subset=[EXPR_VALUE_COL])
    dup = df.groupby(EXPR_GENE_COL)[EXPR_VALUE_COL].nunique()
    conflict = dup[dup > 1]
    if not conflict.empty:
        raise ValueError(f"Conflicting assay values for repeated kinase IDs: {list(conflict.index[:10])}. Aggregate assay replicates upstream.")
    df = df.drop_duplicates(EXPR_GENE_COL)
    return dict(zip(df[EXPR_GENE_COL], df[EXPR_VALUE_COL].astype(float)))

def pick_seeds(expr: Dict[str, float], role_map: Dict[str, str]) -> Dict[str, float]:
    """Keep supplied and imputed zeros as fixed zero anchors; exclude nonfinite values.

    The expanded activity input establishes the seed set; KS source-class is node annotation only.
    """
    seeds: Dict[str, float] = {}
    for gene, val in expr.items():
        if not np.isfinite(val):
            continue
        # Zero-valued seeds act as fixed boundary conditions, including imputed zeros.
        # For nonzero measurements, the optional significance cutoff still applies.
        if val != 0.0 and abs(val) < SOURCES_MIN_ABS_EXPR:
            continue
        if SOURCES_ONLY_KINASES and (role_map.get(gene, "") != "K"):
            continue
        seeds[gene] = float(val)
    return seeds

def propagate_activity_improved(
    G: nx.DiGraph,
    seeds: Dict[str, float],
    max_depth: int = MAX_DEPTH,
    decay: float = DECAY,
    delta_near: int = NEAR_SHORTEST_DELTA,
    penalty_near: float = NEAR_SHORTEST_PENALTY,
    lambda_conf: float = CONFIDENCE_LAMBDA,
    ppi_cap: float = PPI_CAP,
    block_seed_transit: bool = False,
) -> tuple[Dict[str, float], Dict[str, int], Dict[str, set]]:
    """
    Improved propagation using a continuous edge polarity ([-1, +1]) and a bounded confidence transform
    from KS evidence, with optional soft allowance for near-shortest paths.

    Semantics:
      - Default block_seed_transit=False,
        while FREEZE_SEEDS_AS_SOURCES still suppresses scores on seed nodes.
      - block_seed_transit=True additionally prevents transit through other seeds
        (including 0.0 anchors).
      - Propagates an accumulated signed path amplitude multiplicatively along edges.
      - Applies decay by depth to the seed-scaled contribution aggregated at each (node, depth).
      - Optionally discounts contributions arriving on paths longer than the current best depth via
        penalty_near ** extra_hops, where extra_hops = depth - best_depth(node).
    """
    if not seeds:
        return {}, {}, {}

    total: Dict[str, float] = {n: 0.0 for n in G.nodes()}
    min_depth: Dict[str, int] = {n: math.inf for n in G.nodes()}
    reach_sources: Dict[str, set] = {n: set() for n in G.nodes()}
    seed_set = set(seeds.keys())

    for s, sval in seeds.items():
        # Zero seeds still protect scores and act as transit barriers when requested.
        # They cannot generate a nonzero contribution of their own.
        if s not in G or sval == 0.0:
            continue

        # For each seed, propagate a path amplitude that starts at 1.0 (seed activity is applied at contribution time).
        frontier: list[tuple[str, int, float]] = [(s, 0, 1.0)]
        best_depth: Dict[str, int] = {s: 0}
        contrib_vs: Dict[str, float] = {}

        while frontier:
            next_raw: list[tuple[str, int, float]] = []

            for u, d, amp_u in frontier:
                if d >= max_depth:
                    continue

                # Expand outgoing edges
                for v, data in G[u].items():
                    # Optional ADDITIONAL sensitivity analysis: block paths entering
                    # another seed. 
                    # Improved semantics: suppress contributions TO seeds but allow
                    # their network transit. This is separate from zero seed signal.
                    if block_seed_transit and v in seed_set:
                        continue
                    # Continuous polarity preferred; fall back to discrete sign if missing
                    p = float(data.get("polarity", float(int(data.get("sign", 0)))))

                    sumw = float(data.get("ks_sumw", data.get("ks_w", 0.0)))
                    if sumw <= 0.0:
                        continue

                    # Bounded confidence in [0,1)
                    c = 1.0 - math.exp(-lambda_conf * max(0.0, sumw))

                    # Soft PPI support, capped
                    ppi_w = float(data.get("ppi_w", 0.0))
                    b = 1.0 + float(PPI_BETA) * min(max(0.0, ppi_w), ppi_cap)

                    w = p * c * b
                    if w == 0.0:
                        continue

                    d2 = d + 1
                    if d2 > max_depth:
                        continue

                    allow = (v not in best_depth) or (d2 <= best_depth[v] + delta_near)
                    if not allow:
                        continue

                    amp_v = amp_u * w
                    if amp_v == 0.0:
                        continue

                    next_raw.append((v, d2, amp_v))
                    if (v not in best_depth) or (d2 < best_depth[v]):
                        best_depth[v] = d2

            if not next_raw:
                break

            # Aggregate amplitudes per (node, depth)
            tmp: Dict[tuple[str, int], float] = {}
            for v, d2, amp_v in next_raw:
                tmp[(v, d2)] = tmp.get((v, d2), 0.0) + amp_v

            # Apply near-shortest penalty and depth decay; also prepare next frontier.
            frontier = []
            for (v, d2), amp_sum in tmp.items():
                d_star = best_depth.get(v, d2)
                extra = max(0, d2 - d_star)
                pen = (penalty_near ** extra) if extra > 0 else 1.0

                contrib = sval * (decay ** d2) * pen * amp_sum

                if not (FREEZE_SEEDS_AS_SOURCES and (v in seed_set)):
                    if contrib != 0.0:
                        contrib_vs[v] = contrib_vs.get(v, 0.0) + contrib
                        reach_sources[v].add(s)
                        if d2 < min_depth[v]:
                            min_depth[v] = d2

                frontier.append((v, d2, amp_sum))

        for v, cval in contrib_vs.items():
            total[v] += cval

    for n in list(min_depth.keys()):
        if min_depth[n] == math.inf:
            min_depth[n] = np.nan

    return total, min_depth, reach_sources


def max_abs(values):
    """Signed maximum-absolute normalization; zero denominator gives zero."""
    m = values.abs().max()
    return values / m if pd.notna(m) and m > 0 else values * 0.0


def depth_series(G, seeds, depth, **kwargs):
    """Primary all-seed calculation, preserving seed transit semantics."""
    return pd.DataFrame({
        f"d{d}": pd.Series(propagate_activity_improved(
            G, seeds, max_depth=d, **kwargs)[0], dtype=float)
        for d in range(1, depth + 1)
    }).reindex(sorted(G.nodes())).fillna(0.0).rename_axis("node")


def increments(cumulative):
    result = cumulative.diff(axis=1)
    result.iloc[:, 0] = cumulative.iloc[:, 0]
    return result


def seedwise(G, seeds, depth, block_seed_transit=True):
    """Single-seed scores, with optional removal of incoming edges to all seeds.

    False: retain the full graph and suppress only the focal seed's own score.
    True: remove incoming edges to every supplied seed, including imputed zeros. Other settings are unchanged.
    """
    graph = G
    if block_seed_transit:
        graph = G.copy()
        graph.remove_edges_from([(u, v) for u, v in graph.edges if v in seeds])
    detail, summary = [], []
    depth_cols = [str(d) for d in range(1, depth + 1)]
    abs_cols = [f"abs_contrib_depth_{d}" for d in range(1, depth + 1)]
    for seed, activity in seeds.items():
        if seed not in graph or activity == 0.0:
            continue
        inc = increments(depth_series(graph, {seed: activity}, depth))
        inc.columns = depth_cols
        inc = inc.loc[inc.ne(0).any(axis=1)]
        if inc.empty:
            continue
        detail.append(inc.rename_axis("target_node").reset_index().assign(source_node=seed))
        abs_depth = inc.abs().sum(axis=0)
        summary.append({"seed": seed, "total_signed_contrib": inc.sum().sum(),
                        "total_abs_contrib": abs_depth.sum(),
                        **dict(zip(abs_cols, abs_depth))})
    all_rows = (pd.concat(detail, ignore_index=True) if detail else pd.DataFrame())
    all_rows = all_rows.reindex(columns=["source_node", "target_node"] + depth_cols)
    sums = pd.DataFrame(summary, columns=["seed", "total_signed_contrib", "total_abs_contrib"] + abs_cols)
    sums = sums.sort_values(["total_abs_contrib", "seed"], ascending=[False, True])
    norm = sums.copy()
    for name in ("signed", "abs"):
        # Original column names retained; these are SUMS, not means.
        norm[f"{name}_mean"] = norm[f"total_{name}_contrib"]
        norm[f"{name}_mean_norm"] = max_abs(norm[f"{name}_mean"])
    for col in abs_cols:
        norm[col + "_norm"] = max_abs(norm[col])
    order = ["seed", "total_signed_contrib", "signed_mean_norm", "total_abs_contrib",
             "abs_mean_norm", "signed_mean", "abs_mean"] + abs_cols + [c + "_norm" for c in abs_cols]
    return all_rows, sums, norm[order]


def correlations(a, b):
    a, b = np.asarray(a), np.asarray(b)
    if len(a) < 2 or np.ptp(a) == 0 or np.ptp(b) == 0:
        return dict(pearson_r=np.nan, pearson_p=np.nan, spearman_r=np.nan, spearman_p=np.nan)
    pr, pp = pearsonr(a, b)
    sr, sp = spearmanr(a, b)
    return dict(pearson_r=pr, pearson_p=pp, spearman_r=sr, spearman_p=sp)


def sensitivity(G, seeds, reference, depth):
    """Optional one-factor parameter sensitivity analysis."""
    global PPI_BETA
    base_beta = PPI_BETA
    cases = [("baseline", {}, base_beta)]
    cases += [(f"decay_{x}", {"decay": x}, base_beta) for x in (0.5, 0.9)]
    cases += [(f"delta_{x}", {"delta_near": x}, base_beta) for x in (0, 2)]
    cases += [(f"penalty_{x}", {"penalty_near": x}, base_beta) for x in (0.3, 0.9)]
    cases += [(f"confidence_{x}", {"lambda_conf": x}, base_beta) for x in (1.0, 3.0)]
    cases += [(f"ppi_beta_{x}", {}, x) for x in (0.0, 1.0)]
    cases += [(f"ppi_cap_{x}", {"ppi_cap": x}, base_beta) for x in (0.25, 1.0)]
    cases += [("blocked_seed_transit", {"block_seed_transit": True}, base_beta)]
    # Compare all graph nodes, plus top 50 nonzero absolute-score nodes.
    ref = reference.sort_index()
    def top(x):
        return set(x.abs().loc[x.ne(0)].sort_values(ascending=False, kind="stable").head(50).index)
    top_ref = top(ref)
    rows = []
    try:
        for name, kw, beta in cases:
            PPI_BETA = beta
            val = pd.Series(propagate_activity_improved(G, seeds, max_depth=depth, **kw)[0]).reindex(ref.index).fillna(0)
            both = ref.ne(0) & val.ne(0)
            t = top(val)
            rows.append({"case": name, "depth": depth, **correlations(ref, val),
                         "spearman_abs_r": correlations(ref.abs(), val.abs())["spearman_r"],
                         "top50_jaccard": len(t & top_ref) / len(t | top_ref) if t | top_ref else np.nan,
                         "sign_agreement_nonzero": (np.sign(ref[both]) == np.sign(val[both])).mean(),
                         "n_nonzero": int(val.ne(0).sum())})
    finally:
        PPI_BETA = base_beta
    return pd.DataFrame(rows)


def uniprot_mapping(path):
    """Script 35 majority-vote mapping; equal frequencies use first occurrence."""
    df = _read_table_auto(path)
    src = df[["Source_GeneName", "source_UniprotID"]].dropna().copy()
    tgt = df[["Target_GeneName", "target_UniprotID"]].dropna().copy()
    src.columns = tgt.columns = ["gene", "uniprot"]
    pairs = pd.concat([src, tgt], ignore_index=True)
    pairs["gene"] = pairs.gene.astype(str).str.strip().str.upper()
    pairs["uniprot"] = pairs.uniprot.astype(str).str.strip()
    pairs["first_order"] = np.arange(len(pairs))
    counts = pairs.groupby(["gene", "uniprot"], sort=False).first_order.agg(n="size", first_order="min").reset_index()
    counts = counts.sort_values(["gene", "n", "first_order"], ascending=[True, False, True])
    best = counts.drop_duplicates("gene").set_index("gene").uniprot
    choices = counts.groupby("gene").uniprot.agg(lambda x: ";".join(x))
    ambiguous = counts.groupby("gene").size().gt(1)
    report = pd.DataFrame({"choices": choices, "selected": best}).loc[ambiguous]
    return best, report


def safe_int(x):
    """Convert safely to int (returns 0 if NaN or invalid)."""
    try:
        if pd.isna(x):
            return 0
        return int(float(x))
    except Exception:
        return 0

def targets_edge_sign(row):
    """Returns +1 for stimulated, -1 for inhibited, 0 for neutral."""
    stim = safe_int(row.get(KS_STIM_COL, 0))
    inhib = safe_int(row.get(KS_INHIB_COL, 0))
    if stim == 1 and inhib == 0:
        return +1
    if inhib == 1 and stim == 0:
        return -1
    return 0

def annotate_targets(targets, expr_dict):
    """Format targets as NAME(value) if expression is available."""
    annotated = []
    for t in sorted(set(targets)):
        val = expr_dict.get(t)
        if pd.notna(val):
            annotated.append(f"{t}({val:.3f})")
        else:
            annotated.append(t)
    return ",".join(annotated)

def upstream_downstream_targets(ks_path, raw_activity_path):
    """Step 31: direct signed neighbours from original, non-expanded activity input."""
    ks = _read_table_auto(ks_path)
    required_ks = [KS_SRC_COL, KS_TGT_COL, KS_STIM_COL, KS_INHIB_COL]
    missing = [c for c in required_ks if c not in ks]
    if missing: raise ValueError(f"KS file lacks required fields: {missing}")
    ks = ks.dropna(subset=[KS_SRC_COL, KS_TGT_COL]).copy()
    for col in (KS_SRC_COL, KS_TGT_COL):
        ks[col] = ks[col].astype(str).str.strip()
        if UPPERCASE_IDS: ks[col] = ks[col].str.upper()
        ks = ks[~ks[col].isin(["", "NAN", "NONE", "NULL"])]
    if TARGETS_REQUIRE_KS_DIRECTION:
        if KS_DIRECTED_COL not in ks:
            raise ValueError(f"KS input lacks {KS_DIRECTED_COL!r}; upstream/downstream direction cannot be established")
        ks = ks[pd.to_numeric(ks[KS_DIRECTED_COL], errors="coerce").fillna(0) == 1].copy()
    if KS_SCORE_COL in ks:
        ks[KS_SCORE_COL] = pd.to_numeric(ks[KS_SCORE_COL], errors="coerce")
        ks = ks[ks[KS_SCORE_COL] >= TARGETS_KS_MIN_SCORE].copy()
    elif TARGETS_KS_MIN_SCORE > 0:
        raise ValueError("TARGETS_KS_MIN_SCORE was set but KS reliability score column is missing")
    ks["sign"] = ks.apply(targets_edge_sign, axis=1)
    ks = ks[ks["sign"] != 0].copy()

    expr = _read_table_auto(raw_activity_path)
    if EXPR_GENE_COL not in expr or EXPR_VALUE_COL not in expr:
        raise ValueError("Expression file lacks required gene/value column")
    expr = expr.dropna(subset=[EXPR_GENE_COL, EXPR_VALUE_COL]).copy()
    expr[EXPR_GENE_COL] = expr[EXPR_GENE_COL].astype(str).str.strip()
    if UPPERCASE_IDS: expr[EXPR_GENE_COL] = expr[EXPR_GENE_COL].str.upper()
    expr[EXPR_VALUE_COL] = pd.to_numeric(expr[EXPR_VALUE_COL], errors="coerce")
    expr = expr.replace([np.inf, -np.inf], np.nan).dropna(subset=[EXPR_VALUE_COL])
    expr = expr[~expr[EXPR_GENE_COL].isin(["", "NAN", "NONE", "NULL"])]
    dup = expr.groupby(EXPR_GENE_COL)[EXPR_VALUE_COL].nunique()
    dup_conflicts = dup[dup > 1]
    if not dup_conflicts.empty:
        raise ValueError(f"Conflicting expression measurements for duplicated genes: {list(dup_conflicts.index[:10])}. Aggregate upstream, with a justified method.")
    expr = expr.drop_duplicates(EXPR_GENE_COL).set_index(EXPR_GENE_COL)[EXPR_VALUE_COL].astype(float)
    expr_dict = expr.to_dict()
    expressed = expr[expr.abs() > TARGETS_ACTIVITY_THRESHOLD]
    print(f"Genes above threshold {TARGETS_ACTIVITY_THRESHOLD}: {len(expressed)}")

    rows = []
    for g, val in expressed.items():
        pos_down = ks.loc[(ks[KS_SRC_COL] == g) & (ks["sign"] == 1), KS_TGT_COL]
        neg_down = ks.loc[(ks[KS_SRC_COL] == g) & (ks["sign"] == -1), KS_TGT_COL]
        pos_up = ks.loc[(ks[KS_TGT_COL] == g) & (ks["sign"] == 1), KS_SRC_COL]
        neg_up = ks.loc[(ks[KS_TGT_COL] == g) & (ks["sign"] == -1), KS_SRC_COL]
        rows.append({
            "gene": g, "expr_value": float(val),
            "n_positive_downstream": len(set(pos_down)),
            "n_negative_downstream": len(set(neg_down)),
            "positive_downstream_with_expr": annotate_targets(pos_down, expr_dict),
            "negative_downstream_with_expr": annotate_targets(neg_down, expr_dict),
            "n_positive_upstream": len(set(pos_up)),
            "n_negative_upstream": len(set(neg_up)),
            "positive_upstream_with_expr": annotate_targets(pos_up, expr_dict),
            "negative_upstream_with_expr": annotate_targets(neg_up, expr_dict),
        })
    columns = ["gene", "expr_value", "n_positive_downstream", "n_negative_downstream",
               "positive_downstream_with_expr", "negative_downstream_with_expr",
               "n_positive_upstream", "n_negative_upstream",
               "positive_upstream_with_expr", "negative_upstream_with_expr"]
    return pd.DataFrame(rows, columns=columns)

def contrast_names(activity_path):
    """Full input stem for the folder."""
    stem = Path(activity_path).stem
    for suffix in ("_full__generated_by_33", "_full"):
        if stem.endswith(suffix):
            stem = stem[:-len(suffix)]
            break
    tag = stem[len("Kinome_A01"):] if stem.startswith("Kinome_A01_") else stem
    return stem, tag


def main():
    global KS_FILE, PPI_FILE, EXPR_FILE
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ks", default=KS_FILE, help="Directed signed regulatory evidence CSV")
    parser.add_argument("--ppi", default=PPI_FILE, help="PPI confidence table")
    parser.add_argument("--activity", default=EXPR_FILE, help="Signed kinase activity table")
    parser.add_argument("--kinome", default=KINOME_FILE, help="Reference kinome gene list")
    parser.add_argument("--activity-is-full", action="store_true", default=ACTIVITY_IS_FULL,
                        help="Skip kinome expansion for an already expanded activity table")
    parser.add_argument("--raw-activity", default=None, help="--activity-is-full is used")
    parser.add_argument("--outdir", default=OUTDIR, type=Path, help="Override input-derived result folder")
    parser.add_argument("--prefix", default=None, help="Override complete input-derived output prefix")
    parser.add_argument("--primary-depth", type=int, default=MAX_DEPTH)
    parser.add_argument("--series-depth", type=int, default=DEPTH_SERIES_TO)
    parser.add_argument("--all-outputs", action="store_true", default=WRITE_ALL_OUTPUTS,
                        help="Export all results, intermediate tables and configuration")
    parser.add_argument("--sensitivity", action="store_true", help="Run additional parameter sensitivity analysis")
    args = parser.parse_args()
    if min(args.primary_depth, args.series_depth) < 1:
        parser.error("Depth must be at least one")
    KS_FILE, PPI_FILE, EXPR_FILE = args.ks, args.ppi, args.activity
    raw_activity = args.raw_activity if args.activity_is_full else args.activity
    if not args.activity_is_full and args.raw_activity is not None:
        parser.error("--raw-activity is only needed with --activity-is-full")
    if (WRITE_UPSTREAM_DOWNSTREAM or args.all_outputs) and raw_activity is None:
        parser.error("raw input: supply --raw-activity or disable WRITE_UPSTREAM_DOWNSTREAM")
    folder, tag = contrast_names(raw_activity or args.activity)
    args.outdir = Path(args.outdir) if args.outdir is not None else Path(folder)
    args.prefix = args.prefix if args.prefix is not None else f"{tag}_{OUT_PREFIX}"
    expanded = None if args.activity_is_full else expand_kinome_activity(args.kinome, EXPR_FILE)
    activity = load_expression(expanded)
    print(f"Activity input: {EXPR_FILE} ({len(activity):,} entries; "
          f"{sum(v == 0.0 for v in activity.values()):,} zero-valued entries)")
    if expanded is not None:
        print(f"Reference kinome: {args.kinome}")
    args.outdir.mkdir(parents=True, exist_ok=True)
    def write(df, suffix, index=False):
        path = args.outdir / f"{args.prefix}_{suffix}.tsv"
        df.to_csv(path, sep="\t", index=index)
        print(f"Wrote {path.name}", flush=True)

    if WRITE_UPSTREAM_DOWNSTREAM or args.all_outputs:
        # No propagation or seed-transit setting is used in this direct-neighbour analysis.
        write(upstream_downstream_targets(KS_FILE, raw_activity), "Upstream_Downstream_Targets_with_Expr")
    if args.all_outputs and expanded is not None:
        write(expanded, "expanded_activity")
    ppi, adj = load_ppi_graph()
    G, _, roles, stats = load_signed_KS_graph(ppi, adj)
    if not G:
        raise ValueError("No eligible regulatory edges")
    seeds = pick_seeds(activity, roles)
    if not seeds:
        raise ValueError("No valid kinase seeds")
    if not set(seeds).intersection(G):
        raise ValueError("No kinase seeds map to the network")
    print(f"Graph: {G.number_of_nodes():,} nodes; {G.number_of_edges():,} edges; "
          f"{len(seeds):,} seeds ({sum(v != 0.0 for v in seeds.values()):,} nonzero)", flush=True)
    if args.all_outputs:
        write(pd.DataFrame([{"source": u, "target": v, **d} for u, v, d in G.edges(data=True)]), "signed_edges")
        write(pd.DataFrame({"seed": list(seeds), "activity": list(seeds.values())}), "seeds")
        config = {k: v for k, v in globals().items() if k.isupper() and isinstance(v, (str, int, float, bool))}
        config.update(primary_depth=args.primary_depth, series_depth=args.series_depth, network_stats=stats,
                      kinome_file=None if args.activity_is_full else args.kinome,
                      activity_is_full=args.activity_is_full, raw_activity=raw_activity,
                      output_prefix=args.prefix, output_folder=str(args.outdir), all_outputs=args.all_outputs,
                      sensitivity=args.sensitivity)
        (args.outdir / f"{args.prefix}_config.json").write_text(json.dumps(config, indent=2), encoding="utf-8")

    if WRITE_PER_NODE_IMPROVED or WRITE_IMPROVED_FREEZE_SEEDS or args.all_outputs:
        score, distance, reach = propagate_activity_improved(G, seeds, max_depth=args.primary_depth)
        node = pd.DataFrame({"node": list(G), "role": [roles.get(n, "") for n in G],
                             "expr": [activity.get(n, np.nan) for n in G], "is_seed": [n in seeds for n in G],
                             "min_depth_improved": [distance[n] for n in G],
                             "n_sources_improved": [len(reach[n]) for n in G],
                             "score_signed_improved": [score[n] for n in G]})
        node["signed_improved_norm_maxabs"] = max_abs(node.score_signed_improved)
        node["score_abs_improved"] = node.score_signed_improved.abs()
        if WRITE_PER_NODE_IMPROVED or args.all_outputs:
            write(node.sort_values("node"), "per_node_improved")
        if args.all_outputs:
            write(node.sort_values(["score_abs_improved", "n_sources_improved", "node"], ascending=[False, False, True]), "rank_improved")
        if WRITE_IMPROVED_FREEZE_SEEDS or args.all_outputs:
            frozen, frozen_depth, frozen_reach = propagate_activity_improved(G, seeds, max_depth=args.primary_depth, block_seed_transit=True)
            compare = node[["node", "is_seed", "expr"]].rename(columns={"expr": "assay_activity_change"}).copy()
            compare["score_original_transit"] = compare.node.map(score)
            compare["score_freeze_seed_transit"] = compare.node.map(frozen)
            compare["delta_freeze_minus_original"] = compare.score_freeze_seed_transit - compare.score_original_transit
            compare["min_depth_freeze_seed_transit"] = compare.node.map(frozen_depth)
            compare["n_sources_freeze_seed_transit"] = compare.node.map(lambda n: len(frozen_reach[n]))
            compare["abs_score_freeze_seed_transit"] = compare.score_freeze_seed_transit.abs()
            write(compare.sort_values(["abs_score_freeze_seed_transit", "node"], ascending=[False, True]), "improved_freeze_seeds")

    mapping = None
    if WRITE_DEPTH_SERIES or WRITE_DEPTH_SERIES_FREEZE or args.all_outputs:
        mapping_cols = {"Source_GeneName", "Target_GeneName", "source_UniprotID", "target_UniprotID"}
        if not mapping_cols.issubset(_read_table_auto(KS_FILE).columns):
            raise ValueError(f"Regulatory network must contain UniProt mapping columns: {sorted(mapping_cols)}")
        mapping, ambiguity = uniprot_mapping(KS_FILE)
        if args.all_outputs:
            write(ambiguity.rename_axis("gene_key"), "uniprot_ambiguities", index=True)

    for blocked, enabled in ((False, WRITE_DEPTH_SERIES), (True, WRITE_DEPTH_SERIES_FREEZE)):
        if not (enabled or args.all_outputs or (args.sensitivity and not blocked)):
            continue
        print(f"Cumulative depth series: seed transit {'blocked' if blocked else 'allowed'}", flush=True)
        raw = depth_series(G, seeds, args.series_depth, block_seed_transit=blocked)
        norm = raw.apply(max_abs)
        raw_delta, norm_delta = increments(raw), increments(norm)
        stem = "depth_series_improved_" + ("freeze_" if blocked else "")
        if args.all_outputs:
            for suffix, data in [("raw_wide", raw), ("norm_abs_wide", norm), ("raw_delta_wide", raw_delta), ("norm_abs_delta_wide", norm_delta)]:
                write(data, stem + suffix, index=True)
            corr = [{"depth": d, **correlations(raw[f"d{d}"], raw.iloc[:, -1])} for d in range(1, args.series_depth + 1)]
            write(pd.DataFrame(corr), stem + "corr_to_final")
        keep = norm.ne(0).any(axis=1) | norm_delta.ne(0).any(axis=1)
        if enabled or args.all_outputs:
            name = "improved_score_depth_series" + ("_freeze" if blocked else "")
            filtered = norm.loc[keep].reset_index()
            if args.all_outputs:
                write(filtered, name)
            filtered.insert(1, "UniProtID", filtered.node.map(mapping))
            write(filtered, name + "_with_uniprot")
            if args.all_outputs:
                delta = norm_delta.loc[keep].reset_index()
                write(delta, name + "_delta")
                delta.insert(1, "UniProtID", delta.node.map(mapping))
                write(delta, name + "_delta_with_uniprot")
        if args.sensitivity and not blocked:
            write(sensitivity(G, seeds, raw.iloc[:, -1], args.series_depth), "improved_sensitivity")

    for blocked, enabled in ((False, WRITE_SEEDWISE), (True, WRITE_SEEDWISE_FREEZE)):
        if not (enabled or args.all_outputs):
            continue
        print(f"Kinase contributions: seed transit {'blocked' if blocked else 'allowed'}", flush=True)
        detail, summary, summary_norm = seedwise(G, seeds, args.series_depth, block_seed_transit=blocked)
        stem = "depth_series_improved_seedwise_" + ("freeze_" if blocked else "")
        if args.all_outputs:
            write(detail, stem + "all")
            write(summary, stem + "summary")
        write(summary_norm, stem + "summary_norm")
    print(f"Improved score outputs: {args.outdir}")


if __name__ == "__main__":
    main()
