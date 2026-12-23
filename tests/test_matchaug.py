import random
import unittest
from fractions import Fraction
from itertools import combinations

from matchaug.core import (
    all_links, alternating_cycle, alternating_ring, binding_cuts,
    bridges, components, cut_lp, defect, ear_greedy, gap_hunt,
    greedy_bridge, integrality_gap, is_half_integral,
    is_two_edge_connected, is_two_edge_connected_oracle, lp_threshold,
    optimum, optimum_oracle, pairs_of, petersen_links, prune,
    random_links, randomised_rounding, two_cycles, two_rings, validate,
)


class TestGraphChecks(unittest.TestCase):
    def test_ring_is_two_edge_connected(self):
        for n in (4, 6, 8, 10):
            self.assertTrue(is_two_edge_connected(n, alternating_ring(n)))
            self.assertTrue(is_two_edge_connected_oracle(n, alternating_ring(n)))

    def test_matching_alone_is_all_bridges(self):
        edges = pairs_of(8)
        self.assertEqual(len(bridges(8, edges)), 4)
        self.assertEqual(components(8, edges), 4)
        self.assertEqual(defect(8, []), 3 + 4)

    def test_checkers_agree_on_random_subsets(self):
        rng = random.Random(11)
        for _ in range(60):
            links = random_links(rng, 8, rng.randint(4, 11))
            self.assertEqual(is_two_edge_connected(8, links),
                             is_two_edge_connected_oracle(8, links))

    def test_validate_rejects_matching_link_and_duplicates(self):
        with self.assertRaises(ValueError):
            validate(6, [(0, 1)])
        with self.assertRaises(ValueError):
            validate(6, [(0, 2), (0, 2)])
        with self.assertRaises(ValueError):
            validate(6, [(2, 0)])


class TestOptimum(unittest.TestCase):
    def test_ring_and_complete(self):
        for n in (4, 6, 8, 10):
            self.assertEqual(optimum(n, alternating_ring(n))[0], n // 2)
            self.assertEqual(optimum(n, all_links(n))[0], n // 2)

    def test_optimum_matches_oracle_random(self):
        rng = random.Random(12)
        for _ in range(25):
            links = random_links(rng, 8, 11)
            self.assertEqual(optimum(8, links)[0], optimum_oracle(8, links))

    def test_infeasible(self):
        # vertex 5 has no link: its matching edge stays a bridge
        links = [(0, 2), (1, 3), (0, 4), (1, 2)]
        self.assertEqual(optimum(6, links), (None, None))
        self.assertIsNone(cut_lp(6, links)[0])
        self.assertEqual(integrality_gap(6, links), (None, None, None))

    def test_two_rings_forces_both_cross_links(self):
        n, links = two_rings(3, 3)
        ip, chosen = optimum(n, links)
        self.assertEqual(ip, 8)
        self.assertIn((0, 6), chosen)
        self.assertIn((1, 7), chosen)


class TestCutLP(unittest.TestCase):
    def test_binding_cuts_count(self):
        # k pairs: unions of pairs (2^(k-1)-1 cuts with rhs 2) plus
        # split-exactly-one-pair cuts (k * 2^(k-1) with rhs 1)
        for n, expected in ((4, 5), (6, 15), (8, 39), (10, 95), (12, 223)):
            self.assertEqual(len(binding_cuts(n)), expected)

    def test_lp_at_least_k_and_certificate(self):
        rng = random.Random(13)
        for _ in range(20):
            links = random_links(rng, 10, 15)
            lp, x, y, cuts, _ = cut_lp(10, links)
            if lp is None:
                continue
            self.assertGreaterEqual(lp, 5)  # singleton cuts sum to 2*LP >= n
            self.assertEqual(sum(x), lp)
            for mask, rhs in cuts:
                crossing = sum(x[i] for i, (u, v) in enumerate(links)
                               if bool(mask >> u & 1) != bool(mask >> v & 1))
                self.assertGreaterEqual(crossing, rhs)

    def test_lp_ring_and_complete_equal_k(self):
        for n in (6, 8, 10):
            self.assertEqual(cut_lp(n, alternating_ring(n))[0], Fraction(n // 2))
            self.assertEqual(cut_lp(n, all_links(n))[0], Fraction(n // 2))

    def test_gap_never_below_one_random(self):
        rng = random.Random(14)
        for _ in range(30):
            ip, lp, gap = integrality_gap(8, random_links(rng, 8, 12))
            if ip is not None:
                self.assertGreaterEqual(gap, 1)
                self.assertLessEqual(lp, ip)


class TestConstructions(unittest.TestCase):
    def test_two_cycles_parity(self):
        for k in range(3, 9):
            n, links = two_cycles(k)
            ip, lp, gap = integrality_gap(n, links)
            self.assertEqual(lp, Fraction(k))
            if k % 2:
                self.assertEqual((ip, gap), (k + 1, Fraction(k + 1, k)))
            else:
                self.assertEqual((ip, gap), (k, Fraction(1)))

    def test_two_triangles_gap_four_thirds_half_integral(self):
        n, links = two_cycles(3)
        lp, x, _, _, _ = cut_lp(n, links)
        self.assertTrue(is_half_integral(x))
        self.assertEqual(integrality_gap(n, links)[2], Fraction(4, 3))

    def test_petersen_gap(self):
        n, links = petersen_links()
        self.assertEqual(integrality_gap(n, links),
                         (6, Fraction(5), Fraction(6, 5)))

    def test_n6_census_m6_max_gap(self):
        # all 6-link instances on 6 vertices: max gap exactly 4/3
        best = Fraction(0)
        feas = 0
        for links in combinations(all_links(6), 6):
            ip, lp, gap = integrality_gap(6, list(links))
            if ip is None:
                continue
            feas += 1
            best = max(best, gap)
        self.assertGreater(feas, 0)
        self.assertEqual(best, Fraction(4, 3))


class TestHeuristics(unittest.TestCase):
    def test_heuristics_feasible_and_pruned(self):
        rng = random.Random(15)
        for _ in range(15):
            links = random_links(rng, 10, 15)
            if optimum(10, links)[0] is None:
                continue
            for chosen in (greedy_bridge(10, links),
                           lp_threshold(10, links),
                           randomised_rounding(10, links, 20, 1),
                           ear_greedy(10, links)[0]):
                self.assertTrue(is_two_edge_connected(10, chosen))
                # pruned: removing any link breaks it (ear_greedy may
                # return an unpruned ear decomposition, so only check
                # the first three via prune idempotence below)
            self.assertEqual(prune(10, greedy_bridge(10, links)),
                             greedy_bridge(10, links))

    def test_ear_identity_total_equals_k_plus_ears(self):
        # when ear growth completes without fallback, every ear adds
        # exactly one extra link over the pairs it covers
        rng = random.Random(16)
        checked = 0
        for _ in range(40):
            links = random_links(rng, 10, 16)
            if optimum(10, links)[0] is None:
                continue
            chosen, ears = ear_greedy(10, links)
            if ears:
                # initial cycle covers k - sum(ears) pairs with that
                # many links; each ear of t pairs costs t+1
                self.assertEqual(len(chosen), 5 + len(ears))
                checked += 1
        self.assertGreater(checked, 0)

    def test_ear_greedy_can_break_three_halves(self):
        # two pentagons: ear greedy takes 8 links vs LP 5 (ratio 8/5)
        n, links = two_cycles(5)
        chosen, ears = ear_greedy(n, links)
        lp = cut_lp(n, links)[0]
        self.assertEqual(len(chosen), 8)
        self.assertGreater(Fraction(len(chosen)) / lp, Fraction(3, 2))

    def test_alternating_cycle_finds_ring(self):
        cyc = alternating_cycle(8, alternating_ring(8))
        self.assertEqual(len(cyc), 4)
        # two triangles have no alternating cycle covering all pairs,
        # but a 2-pair alternating cycle exists
        n, links = two_cycles(3)
        self.assertEqual(len(alternating_cycle(n, links)), 2)

    def test_gap_hunt_improves(self):
        gap, links, evals = gap_hunt(8, 11, 120, 3)
        self.assertGreaterEqual(gap, Fraction(10, 9))
        self.assertEqual(integrality_gap(8, links)[2], gap)


if __name__ == "__main__":
    unittest.main()
