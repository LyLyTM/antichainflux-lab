"""Benchmark / findings tables for antichainflux-lab.

Run:  python3 -m benchmarks.bench
All counts exact; ratios shown as floats are display only.
"""

import math
import time
from fractions import Fraction

from antichainflux.core import (
    Poset,
    alpha_memo,
    alpha_table,
    census,
    chain_flow_weights,
    max_edge_weight_by_rank,
    normalized_matching_flow,
    outflow_census,
    symmetrize_flow,
)


def table_alpha_grid():
    print("== 1. alpha([t]^n), ell, log2(alpha)/ell ==")
    cases = [(2, 2), (2, 3), (2, 4), (2, 5), (2, 6),
             (3, 3), (3, 4), (4, 2), (4, 3), (5, 3), (6, 3), (7, 3),
             (10, 2), (20, 2)]
    for t, n, alpha, e, ratio in alpha_table(cases):
        print(f"  [{t}]^{n}: alpha={alpha} ell={e} ratio={ratio:.4f}")


def table_census_sizes():
    print("== 2. census: typical antichain size ==")
    for t, n in [(2, 4), (2, 5), (3, 2), (4, 2), (6, 2), (3, 3), (4, 3)]:
        c = census(t, n)
        mode = max(c["size_dist"], key=c["size_dist"].get)
        print(f"  [{t}]^{n}: alpha={c['alpha']} ell={c['ell']} "
              f"mean_size={float(c['mean_size']):.3f} "
              f"({float(c['mean_size'] / c['ell']):.3f} ell) mode={mode} "
              f"dist={c['size_dist']}")


def table_boundary():
    print("== 3. census: unweighted boundary of down-sets ==")
    for t, n in [(2, 4), (2, 5), (3, 3), (4, 3)]:
        c = census(t, n)
        alpha, e = c["alpha"], c["ell"]
        frac_le = sum(v for k, v in c["bound_dist"].items() if k <= e) / alpha
        print(f"  [{t}]^{n}: ell={e} mean_bound={float(c['mean_bound']):.2f} "
              f"({float(c['mean_bound'] / e):.2f} ell) "
              f"max={max(c['bound_dist'])} frac(bound<=ell)={frac_le:.4f}")


def table_rank_profile():
    print("== 4. census: average maximal elements per rank ==")
    for t, n in [(2, 5), (3, 3), (4, 3)]:
        c = census(t, n)
        prof = [round(float(x), 3) for x in c["rank_profile"]]
        print(f"  [{t}]^{n}: profile={prof} rank_sizes={c['rank_sizes']}")


def table_inside_max_rank():
    print("== 5. antichains inside a largest rank vs 2^ell/alpha ==")
    for t, n in [(2, 4), (2, 5), (3, 3), (4, 3)]:
        c = census(t, n)
        print(f"  [{t}]^{n}: inside={c['inside_max_rank']}/{c['alpha']} "
              f"={c['inside_max_rank'] / c['alpha']:.4f} "
              f"2^ell/alpha={2 ** c['ell'] / c['alpha']:.4f}")


def table_chain_flow():
    print("== 6. maximal-chain flow: outflow and middle weights ==")
    for t, n in [(2, 4), (2, 6), (2, 8), (2, 10), (3, 3), (3, 4), (3, 6),
                 (4, 4), (8, 3)]:
        poset = Poset(t, n)
        weights, total = chain_flow_weights(poset)
        mw = max_edge_weight_by_rank(poset, weights)
        mid = mw[len(mw) // 2]
        print(f"  [{t}]^{n}: ell={poset.ell} chains={total} "
              f"max_middle_edge(scaled)={mid}={float(mid):.4f}")
    for t, n in [(2, 5), (3, 3)]:
        poset = Poset(t, n)
        weights, _ = chain_flow_weights(poset)
        _, mn, mx = outflow_census(poset, weights)
        print(f"  outflow census [{t}]^{n}: proper nonempty min={mn} max={mx}")


def table_nm_flow():
    print("== 7. normalized-matching flow (exact transportation) ==")
    for t, n in [(2, 5), (3, 3), (3, 4), (4, 3)]:
        poset = Poset(t, n)
        weights, pair_flows = normalized_matching_flow(poset)
        mw = max_edge_weight_by_rank(poset, weights)
        print(f"  [{t}]^{n}: ell={poset.ell} pair_flows_all_ell="
              f"{all(f == poset.ell for f in pair_flows)} "
              f"max_middle_edge(arbitrary solution)={mw[len(mw) // 2]}")
    for t, n in [(2, 5), (3, 3)]:
        poset = Poset(t, n)
        weights, _ = normalized_matching_flow(poset)
        _, mn, mx = outflow_census(poset, weights)
        print(f"  outflow census [{t}]^{n}: proper nonempty min={mn} max={mx}")


def table_symmetrized():
    print("== 8. symmetrised NM flow vs chain flow, middle edge ==")
    for t, n in [(2, 5), (2, 6), (3, 3), (3, 4), (3, 5), (3, 6), (4, 3),
                 (4, 4)]:
        poset = Poset(t, n)
        weights, _ = normalized_matching_flow(poset)
        sym = symmetrize_flow(poset, weights)
        chain, _ = chain_flow_weights(poset)
        mw_sym = max_edge_weight_by_rank(poset, sym)
        mw_chain = max_edge_weight_by_rank(poset, chain)
        mid = len(mw_sym) // 2
        print(f"  [{t}]^{n}: symNM_mid={mw_sym[mid]}={float(mw_sym[mid]):.4f} "
              f"chain_mid={mw_chain[mid]}={float(mw_chain[mid]):.4f} "
              f"2/n={2 / n:.4f} equal_flows={sym == chain}")


def table_memo_cost():
    print("== 9. alpha_memo cost (states reached) ==")
    for t, n in [(2, 5), (2, 6), (3, 3), (3, 4), (4, 3)]:
        start = time.time()
        alpha, states = alpha_memo(t, n)
        print(f"  [{t}]^{n}: alpha={alpha} states={states} "
              f"time={time.time() - start:.2f}s")


def table_ablation():
    print("== 10. ablation: which parameter drives the ratio ==")
    print("  n=2, t->large: ratio -> 2 (alpha=C(2t,t), ell=t)")
    for t in (5, 10, 20, 40):
        alpha = math.comb(2 * t, t)
        print(f"    [{t}]^2 ratio={math.log2(alpha) / t:.4f}")
    print("  n=3, t->large: ratio stays ~1.49 (MacMahon vs ell~3t^2/4)")
    for t, n, alpha, e, ratio in alpha_table([(t, 3) for t in (4, 6, 8, 10)]):
        print(f"    [{t}]^3 ratio={ratio:.4f}")
    print("  t=2, n growing: ratio falls toward 1 (Dedekind vs C(n,n/2))")
    for t, n, alpha, e, ratio in alpha_table([(2, n) for n in range(3, 7)]):
        print(f"    [2]^{n} ratio={ratio:.4f}")


if __name__ == "__main__":
    start = time.time()
    table_alpha_grid()
    table_census_sizes()
    table_boundary()
    table_rank_profile()
    table_inside_max_rank()
    table_chain_flow()
    table_nm_flow()
    table_symmetrized()
    table_memo_cost()
    table_ablation()
    print(f"total {time.time() - start:.1f}s")
