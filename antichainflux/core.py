"""Exact laboratory for antichains in [t]^n and flux through down-sets.

Inspired by Rotem Ashkenazi, "Counting antichains in [t]^n by flux, for
large t" (arXiv:2612.40703, submitted 24 Dec 2026).  Only the abstract
was read.  It defines alpha([t]^n) as the number of antichains in
[t]^n = {0, ..., t-1}^n under the coordinatewise order and ell as the
size of a largest antichain, and claims log2 alpha = (1 + 2^{-Theta(n)})
ell for t >= e^{theta n}, via a flow on [t]^n for which at most ell
units leave any down-set, with normalized-matching weights near the
middle of size O(1/n) uniformly in t.  This lab does not reproduce the
proof or the flow construction of the paper (that needs the full text);
it computes alpha and ell exactly at small sizes, censuses all
down-sets (equivalently antichains) where feasible, and measures two
explicit flows of its own: the maximal-chain flow and a
normalized-matching flow built rank by rank with an exact rational
max-flow.

Everything is exact: counts are Python integers, flow weights and
averages are fractions.Fraction.  Standard library only.
"""

from collections import Counter, deque
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import comb


# ---------------------------------------------------------------- poset

def elements(t, n):
    """All elements of [t]^n as tuples, in lexicographic order."""
    return list(product(range(t), repeat=n))


def rank_of(e):
    return sum(e)


def rank_sizes(t, n):
    """List L where L[r] = number of elements of rank r (coordinate sum)."""
    counts = Counter(rank_of(e) for e in elements(t, n))
    return [counts[r] for r in range(n * (t - 1) + 1)]


def ell(t, n):
    """Size of a largest antichain = largest rank size ([t]^n is Peck)."""
    return max(rank_sizes(t, n))


class Poset:
    """[t]^n with bitmask down/up sets and cover relations."""

    def __init__(self, t, n):
        self.t, self.n = t, n
        self.elems = elements(t, n)
        self.N = len(self.elems)
        self.index = {e: i for i, e in enumerate(self.elems)}
        self.ranks = [rank_of(e) for e in self.elems]
        self.down = [0] * self.N   # down[i]: bitmask of {j : j <= i}
        self.up = [0] * self.N     # up[i]:   bitmask of {j : j >= i}
        for i, a in enumerate(self.elems):
            for j, b in enumerate(self.elems):
                if all(x <= y for x, y in zip(b, a)):
                    self.down[i] |= 1 << j
                if all(x <= y for x, y in zip(a, b)):
                    self.up[i] |= 1 << j
        self.covers = []           # (i, j) with j covering i
        for i, a in enumerate(self.elems):
            for c in range(n):
                if a[c] + 1 < t:
                    b = list(a)
                    b[c] += 1
                    self.covers.append((i, self.index[tuple(b)]))
        self.succ = [0] * self.N
        for i, j in self.covers:
            self.succ[i] |= 1 << j
        self.rank_sizes = rank_sizes(t, n)
        self.ell = max(self.rank_sizes)


# ------------------------------------------------------- counting alpha

def alpha_memo(t, n):
    """alpha([t]^n) exactly, by memoised branching on a maximal element.

    count(mask) = number of down-sets of the induced subposet on mask.
    Pick a maximal element v of mask: down-sets either contain v (then
    they contain down(v) cap mask, and the rest is a down-set of
    mask \\ down(v)) or exclude v (down-set of mask \\ {v}).  Maximality
    is load-bearing for the second branch: an excluded element can
    never sit below a remaining one, so no later "include" branch is
    forced to contain an already-excluded element.

    Feasible while the number of distinct induced subposets reached is
    moderate: (t, n) = (2, <=6), (3, <=4), (4, 3) are fast; (2, 7) and
    (4, 4) explode.  Returns (alpha, number of memo states).
    """
    poset = Poset(t, n)
    down, up = poset.down, poset.up

    @lru_cache(maxsize=None)
    def count(mask):
        if mask == 0:
            return 1
        m = mask
        v = None
        while m:
            lsb = m & -m
            i = lsb.bit_length() - 1
            m -= lsb
            if up[i] & mask == lsb:      # maximal in mask
                v = i
                break
        return count(mask & ~down[v]) + count(mask & ~(1 << v))

    alpha = count((1 << poset.N) - 1)
    return alpha, count.cache_info().currsize


def alpha_n2(t):
    """alpha([t]^2) = C(2t, t): down-sets are lattice paths."""
    return comb(2 * t, t)


def alpha_n3(t):
    """alpha([t]^3) by MacMahon's plane-partition product formula.

    Down-sets of [t]^3 are plane partitions fitting in a t x t x t box.
    The product is evaluated with exact integer arithmetic; the lab
    cross-checks it against alpha_memo for t <= 4.
    """
    num = den = 1
    for i in range(1, t + 1):
        for j in range(1, t + 1):
            for k in range(1, t + 1):
                num *= i + j + k - 1
                den *= i + j + k - 2
    assert num % den == 0
    return num // den


def alpha_table(cases):
    """Rows (t, n, alpha, ell, log2(alpha)/ell) for the given cases.

    alpha comes from alpha_memo, except n == 2 (binomial) and n == 3
    (MacMahon), which are cross-checked against alpha_memo in tests.
    The ratio is a float for display; alpha and ell are exact.
    """
    import math

    rows = []
    for t, n in cases:
        if n == 2:
            alpha = alpha_n2(t)
        elif n == 3:
            alpha = alpha_n3(t)
        else:
            alpha, _ = alpha_memo(t, n)
        e = ell(t, n)
        rows.append((t, n, alpha, e, math.log2(alpha) / e))
    return rows


# ------------------------------------------------------------ census

def enumerate_ideals(poset):
    """All down-sets of the poset as bitmasks (same branching as
    alpha_memo, but collecting the chosen set)."""
    down, up = poset.down, poset.up
    ideals = []

    def rec(mask, chosen):
        if mask == 0:
            ideals.append(chosen)
            return
        m = mask
        v = None
        while m:
            lsb = m & -m
            i = lsb.bit_length() - 1
            m -= lsb
            if up[i] & mask == lsb:
                v = i
                break
        rec(mask & ~down[v], chosen | (down[v] & mask))   # v in
        rec(mask & ~(1 << v), chosen)                     # v out

    rec((1 << poset.N) - 1, 0)
    return ideals


def maximal_elements(poset, ideal):
    """Indices of maximal elements of a down-set = its antichain."""
    out = []
    m = ideal
    while m:
        lsb = m & -m
        i = lsb.bit_length() - 1
        m -= lsb
        if not poset.succ[i] & ideal:
            out.append(i)
    return out


def boundary_edges(poset, ideal):
    """Cover edges (i, j) with i in the down-set and j outside it."""
    return [(i, j) for (i, j) in poset.covers
            if (ideal >> i) & 1 and not (ideal >> j) & 1]


def census(t, n):
    """Full census of down-sets of [t]^n with exact statistics.

    Returns a dict with alpha, ell, the size distribution of the
    antichain (maximal elements), the boundary-size distribution, mean
    antichain size and mean boundary (Fractions), the average number
    of maximal elements per rank, and how many antichains lie inside
    a largest rank.
    """
    poset = Poset(t, n)
    ideals = enumerate_ideals(poset)
    alpha = len(ideals)
    max_ranks = {r for r, c in enumerate(poset.rank_sizes) if c == poset.ell}
    sizes, bounds, vols = Counter(), Counter(), Counter()
    rank_profile = Counter()
    inside_max_rank = 0
    size_sum = bound_sum = 0
    for ideal in ideals:
        maxels = maximal_elements(poset, ideal)
        sizes[len(maxels)] += 1
        size_sum += len(maxels)
        b = len(boundary_edges(poset, ideal))
        bounds[b] += 1
        bound_sum += b
        vols[bin(ideal).count("1")] += 1
        for i in maxels:
            rank_profile[poset.ranks[i]] += 1
        if maxels and all(poset.ranks[i] in max_ranks for i in maxels):
            inside_max_rank += 1
    return {
        "t": t, "n": n, "alpha": alpha, "ell": poset.ell,
        "rank_sizes": poset.rank_sizes,
        "size_dist": dict(sorted(sizes.items())),
        "bound_dist": dict(sorted(bounds.items())),
        "vol_dist": dict(sorted(vols.items())),
        "mean_size": Fraction(size_sum, alpha),
        "mean_bound": Fraction(bound_sum, alpha),
        "rank_profile": [Fraction(rank_profile[r], alpha)
                         for r in range(len(poset.rank_sizes))],
        "inside_max_rank": inside_max_rank,
    }


# ------------------------------------------------ maximal-chain flow

def chain_counts(poset):
    """Number of saturated chains from the minimum to each element and
    from each element to the maximum (exact integers)."""
    order = sorted(range(poset.N), key=lambda i: poset.ranks[i])
    from_min = [0] * poset.N
    to_max = [0] * poset.N
    from_min[poset.index[(0,) * poset.n]] = 1
    to_max[poset.index[(poset.t - 1,) * poset.n]] = 1
    succ = {}
    pred = {}
    for i, j in poset.covers:
        succ.setdefault(i, []).append(j)
        pred.setdefault(j, []).append(i)
    for i in order:
        for j in succ.get(i, []):
            from_min[j] += from_min[i]
    for i in reversed(order):
        for j in pred.get(i, []):
            to_max[j] += to_max[i]
    total = from_min[poset.index[(poset.t - 1,) * poset.n]]
    return from_min, to_max, total


def chain_flow_weights(poset):
    """Maximal-chain flow scaled by ell: edge (i, j) carries
    ell * (#maximal chains through it) / (#maximal chains).

    Every maximal chain leaves a proper nonempty down-set exactly
    once, so the outflow of every proper nonempty down-set is exactly
    ell -- this flow trivialises the flux bound, which is the point of
    the ablation: the content is in the choice of flow.  Returns
    (weights dict, total number of maximal chains).
    """
    from_min, to_max, total = chain_counts(poset)
    weights = {(i, j): Fraction(poset.ell * from_min[i] * to_max[j], total)
               for (i, j) in poset.covers}
    return weights, total


def outflow(poset, ideal, weights):
    return sum((weights[e] for e in boundary_edges(poset, ideal)),
               Fraction(0))


# ------------------------------------------- normalized-matching flow

class _Dinic:
    """Max-flow with Fraction capacities (small graphs only)."""

    def __init__(self, n):
        self.graph = [[] for _ in range(n)]

    def add_edge(self, u, v, cap):
        self.graph[u].append([v, cap, len(self.graph[v])])
        self.graph[v].append([u, Fraction(0), len(self.graph[u]) - 1])

    def max_flow(self, s, t):
        flow = Fraction(0)
        n = len(self.graph)
        while True:
            level = [-1] * n
            level[s] = 0
            queue = deque([s])
            while queue:
                u = queue.popleft()
                for v, cap, _ in self.graph[u]:
                    if cap > 0 and level[v] < 0:
                        level[v] = level[u] + 1
                        queue.append(v)
            if level[t] < 0:
                return flow
            it = [0] * n

            def dfs(u, f):
                if u == t:
                    return f
                while it[u] < len(self.graph[u]):
                    edge = self.graph[u][it[u]]
                    v, cap, rev = edge
                    if cap > 0 and level[v] == level[u] + 1:
                        pushed = dfs(v, min(f, cap))
                        if pushed > 0:
                            edge[1] -= pushed
                            self.graph[v][rev][1] += pushed
                            return pushed
                    it[u] += 1
                return Fraction(0)

            while True:
                pushed = dfs(s, Fraction(10 ** 9))
                if pushed == 0:
                    break
                flow += pushed


def normalized_matching_flow(poset):
    """Flow scaled by ell whose restriction to each rank pair is a
    normalized matching: every vertex v of rank r has total incident
    weight ell / |L_r| on each side (in-flow from rank r-1 and
    out-flow to rank r+1), except at the extreme ranks.

    Built rank pair by rank pair as an exact rational transportation
    problem (source supplies ell/|L_r| per vertex of rank r, sink
    demands ell/|L_{r+1}| per vertex of rank r+1, cover edges
    uncapacitated).  Feasibility is the Peck / normalized-matching
    property of [t]^n; the lab verifies the saturated value instead of
    assuming it.  Returns (weights dict, list of per-rank-pair flows).
    """
    weights = {}
    pair_flows = []
    by_rank = {}
    for i in range(poset.N):
        by_rank.setdefault(poset.ranks[i], []).append(i)
    for r in range(len(poset.rank_sizes) - 1):
        lower, upper = by_rank[r], by_rank[r + 1]
        li = {v: 1 + k for k, v in enumerate(lower)}
        ui = {v: 1 + len(lower) + k for k, v in enumerate(upper)}
        sink = 1 + len(lower) + len(upper)
        dinic = _Dinic(sink + 1)
        supply = Fraction(poset.ell, len(lower))
        demand = Fraction(poset.ell, len(upper))
        for v in lower:
            dinic.add_edge(0, li[v], supply)
        for v in upper:
            dinic.add_edge(ui[v], sink, demand)
        edge_refs = []
        for (i, j) in poset.covers:
            if poset.ranks[i] == r:
                dinic.add_edge(li[i], ui[j], Fraction(poset.ell))
                edge_refs.append((i, j, li[i], len(dinic.graph[li[i]]) - 1))
        flow = dinic.max_flow(0, sink)
        pair_flows.append(flow)
        for (i, j, node, k) in edge_refs:
            residual = dinic.graph[node][k][1]
            weights[(i, j)] = Fraction(poset.ell) - residual
    return weights, pair_flows


def outflow_census(poset, weights):
    """Distribution (Counter of Fractions) of outflow over all
    down-sets, plus min/max over proper nonempty down-sets."""
    ideals = enumerate_ideals(poset)
    full = (1 << poset.N) - 1
    dist = Counter()
    proper = []
    for ideal in ideals:
        out = outflow(poset, ideal, weights)
        dist[out] += 1
        if ideal not in (0, full):
            proper.append(out)
    return dist, min(proper), max(proper)


def max_edge_weight_by_rank(poset, weights):
    """Largest edge weight among cover edges leaving each rank."""
    best = {}
    for (i, j), w in weights.items():
        r = poset.ranks[i]
        if r not in best or w > best[r]:
            best[r] = w
    return [best[r] for r in sorted(best)]


def symmetrize_flow(poset, weights):
    """Average a flow over all coordinate permutations (automorphisms
    of [t]^n).  The result is still a normalized-matching flow if the
    input is (throughputs are permutation-invariant), but its weights
    are spread evenly over each orbit of cover edges instead of being
    concentrated by an arbitrary max-flow solution.  Cost is n! times
    the number of cover edges; intended for n <= 7.
    """
    from itertools import permutations

    perms = list(permutations(range(poset.n)))
    out = {}
    for (i, j) in poset.covers:
        a, b = poset.elems[i], poset.elems[j]
        total = Fraction(0)
        for perm in perms:
            ai = poset.index[tuple(a[perm[k]] for k in range(poset.n))]
            bj = poset.index[tuple(b[perm[k]] for k in range(poset.n))]
            total += weights[(ai, bj)]
        out[(i, j)] = total / len(perms)
    return out
