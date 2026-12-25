import unittest
from fractions import Fraction

from antichainflux.core import (
    Poset,
    alpha_memo,
    alpha_n2,
    alpha_n3,
    boundary_edges,
    census,
    chain_flow_weights,
    ell,
    enumerate_ideals,
    maximal_elements,
    max_edge_weight_by_rank,
    normalized_matching_flow,
    outflow,
    outflow_census,
    rank_sizes,
    symmetrize_flow,
)


class TestAlpha(unittest.TestCase):
    def test_rank_sizes_and_ell(self):
        self.assertEqual(rank_sizes(3, 3), [1, 3, 6, 7, 6, 3, 1])
        self.assertEqual(ell(3, 3), 7)
        self.assertEqual(ell(2, 6), 20)
        self.assertEqual(ell(4, 3), 12)

    def test_alpha_memo_small(self):
        # Dedekind numbers for [2]^n, n = 2..6
        for n, expected in [(2, 6), (3, 20), (4, 168), (5, 7581),
                            (6, 7828354)]:
            alpha, _ = alpha_memo(2, n)
            self.assertEqual(alpha, expected)

    def test_alpha_memo_3_4(self):
        alpha, states = alpha_memo(3, 4)
        self.assertEqual(alpha, 17792748)
        self.assertLess(states, 100000)

    def test_formulas_cross_check_memo(self):
        for t in range(2, 7):
            self.assertEqual(alpha_n2(t), alpha_memo(t, 2)[0])
        for t in range(2, 5):
            self.assertEqual(alpha_n3(t), alpha_memo(t, 3)[0])

    def test_alpha_n3_values(self):
        self.assertEqual([alpha_n3(t) for t in range(2, 7)],
                         [20, 980, 232848, 267227532, 1478619421136])


class TestCensus(unittest.TestCase):
    def test_ideals_are_down_sets_and_distinct(self):
        for t, n in [(2, 4), (3, 3), (4, 2)]:
            poset = Poset(t, n)
            ideals = enumerate_ideals(poset)
            self.assertEqual(len(ideals), len(set(ideals)))
            self.assertEqual(len(ideals), alpha_memo(t, n)[0])
            for ideal in ideals:
                m = ideal
                while m:
                    lsb = m & -m
                    i = lsb.bit_length() - 1
                    m -= lsb
                    self.assertEqual(poset.down[i] & ~ideal, 0)

    def test_antichain_of_ideal(self):
        poset = Poset(3, 3)
        for ideal in enumerate_ideals(poset):
            maxels = maximal_elements(poset, ideal)
            # pairwise incomparable
            for a in maxels:
                for b in maxels:
                    if a != b:
                        self.assertFalse((poset.up[a] >> b) & 1)
            # every element of the ideal is below a maximal element
            m = ideal
            while m:
                lsb = m & -m
                i = lsb.bit_length() - 1
                m -= lsb
                self.assertTrue(any((poset.up[i] >> a) & 1 for a in maxels))

    def test_census_3_3(self):
        c = census(3, 3)
        self.assertEqual(c["alpha"], 980)
        self.assertEqual(c["ell"], 7)
        self.assertEqual(c["size_dist"],
                         {0: 1, 1: 27, 2: 162, 3: 350, 4: 310, 5: 114,
                          6: 15, 7: 1})
        self.assertEqual(c["inside_max_rank"], 127)   # 2^7 - 1 nonempty
        self.assertLess(c["mean_size"], Fraction(7, 2))

    def test_census_2_5(self):
        c = census(2, 5)
        self.assertEqual(c["alpha"], 7581)
        self.assertEqual(c["inside_max_rank"], 6211)
        # unweighted boundary exceeds ell on average
        self.assertGreater(c["mean_bound"], c["ell"])
        self.assertEqual(max(c["bound_dist"]), 30)

    def test_volume_mean_is_half(self):
        for t, n in [(2, 4), (3, 3)]:
            c = census(t, n)
            alpha = c["alpha"]
            mean_vol = Fraction(
                sum(k * v for k, v in c["vol_dist"].items()), alpha)
            self.assertEqual(mean_vol, Fraction(t ** n, 2))


class TestFlows(unittest.TestCase):
    def test_chain_flow_outflow_is_exactly_ell(self):
        for t, n in [(2, 4), (2, 5), (3, 3), (4, 2)]:
            poset = Poset(t, n)
            weights, _ = chain_flow_weights(poset)
            _, mn, mx = outflow_census(poset, weights)
            self.assertEqual(mn, poset.ell)
            self.assertEqual(mx, poset.ell)

    def test_normalized_matching_saturates(self):
        for t, n in [(2, 5), (3, 3), (3, 4), (4, 3)]:
            poset = Poset(t, n)
            weights, pair_flows = normalized_matching_flow(poset)
            self.assertTrue(all(f == poset.ell for f in pair_flows))
            # per-vertex throughput ell / |L_r| on each side
            for r in range(len(poset.rank_sizes)):
                for i in range(poset.N):
                    if poset.ranks[i] != r:
                        continue
                    out_w = sum((weights[(i, j)] for (a, j) in poset.covers
                                 if a == i), Fraction(0))
                    in_w = sum((weights[(j, i)] for (j, b) in poset.covers
                                if b == i), Fraction(0))
                    if r < len(poset.rank_sizes) - 1:
                        self.assertEqual(
                            out_w, Fraction(poset.ell, poset.rank_sizes[r]))
                    if r > 0:
                        self.assertEqual(
                            in_w, Fraction(poset.ell, poset.rank_sizes[r]))

    def test_nm_outflow_is_exactly_ell(self):
        # Telescoping: boundary weight at rank pair r is
        # ell * (|I cap L_r|/|L_r| - |I cap L_{r+1}|/|L_{r+1}|).
        for t, n in [(2, 5), (3, 3)]:
            poset = Poset(t, n)
            weights, _ = normalized_matching_flow(poset)
            _, mn, mx = outflow_census(poset, weights)
            self.assertEqual((mn, mx), (poset.ell, poset.ell))

    def test_symmetrized_nm_equals_chain_flow_for_boolean(self):
        for n in (4, 5, 6):
            poset = Poset(2, n)
            weights, _ = normalized_matching_flow(poset)
            sym = symmetrize_flow(poset, weights)
            chain, _ = chain_flow_weights(poset)
            self.assertEqual(sym, chain)

    def test_symmetrized_nm_middle_weight_at_most_2_over_n(self):
        for t, n in [(3, 3), (3, 4), (3, 5), (3, 6), (4, 3), (4, 4),
                     (2, 6)]:
            poset = Poset(t, n)
            weights, _ = normalized_matching_flow(poset)
            sym = symmetrize_flow(poset, weights)
            mw = max_edge_weight_by_rank(poset, sym)
            mid = mw[len(mw) // 2]
            self.assertLessEqual(mid, Fraction(2, n), (t, n, mid))

    def test_chain_flow_middle_weight_exceeds_1_for_t3(self):
        # The maximal-chain flow does NOT have O(1/n) middle weights
        # (scaled by ell) once t >= 3 and n >= 4.
        for t, n in [(3, 4), (3, 6), (4, 4)]:
            poset = Poset(t, n)
            weights, _ = chain_flow_weights(poset)
            mw = max_edge_weight_by_rank(poset, weights)
            self.assertGreater(mw[len(mw) // 2], 1)

    def test_arbitrary_nm_solution_concentrates(self):
        # An arbitrary transportation solution can put weight 1 on a
        # middle edge; symmetrisation is what spreads it.
        poset = Poset(3, 4)
        weights, _ = normalized_matching_flow(poset)
        mw = max_edge_weight_by_rank(poset, weights)
        self.assertEqual(mw[len(mw) // 2], 1)
        sym = symmetrize_flow(poset, weights)
        mw_sym = max_edge_weight_by_rank(poset, sym)
        self.assertEqual(mw_sym[len(mw_sym) // 2], Fraction(1, 2))

    def test_boundary_of_rank_initial_segment(self):
        # Down-set = ranks < r: boundary = all cover edges r-1 -> r.
        poset = Poset(3, 3)
        ideal = sum(1 << i for i in range(poset.N) if poset.ranks[i] < 3)
        expected = sum(1 for (i, j) in poset.covers if poset.ranks[i] == 2)
        self.assertEqual(len(boundary_edges(poset, ideal)), expected)
        weights, _ = chain_flow_weights(poset)
        self.assertEqual(outflow(poset, ideal, weights), poset.ell)


if __name__ == "__main__":
    unittest.main()
