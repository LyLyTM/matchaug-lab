"""Benchmark tables for matchaug-lab.  Run: python3 -m benchmarks.bench"""

import random
import time
from collections import Counter
from fractions import Fraction
from itertools import combinations

from matchaug.core import (
    all_links, alternating_ring, binding_cuts, cut_lp, ear_greedy,
    gap_hunt, greedy_bridge, integrality_gap, is_half_integral,
    lp_threshold, optimum, petersen_links, random_links,
    randomised_rounding, two_cycles, two_rings,
)


def table1_census_n6():
    print("== 1. Exhaustive census n=6 (all link subsets, m=6..12) ==")
    best = Fraction(0)
    feas = 0
    denoms = Counter()
    gap_hist = Counter()
    for m in range(6, 13):
        for links in combinations(all_links(6), m):
            links = list(links)
            ip, _ = optimum(6, links)
            if ip is None:
                continue
            lp, x, _, _, _ = cut_lp(6, links)
            feas += 1
            gap = Fraction(ip) / lp
            gap_hist[gap] += 1
            best = max(best, gap)
            denoms[max(v.denominator for v in x)] += 1
    print(f"feasible instances: {feas}")
    print(f"max integrality gap: {best} = {float(best):.4f}")
    print("gap histogram:", {str(g): c for g, c in sorted(gap_hist.items())})
    print("max denominator in tableau LP optimum x:", dict(sorted(denoms.items())))


def table2_constructions():
    print("\n== 2. Explicit constructions ==")
    print(f"{'instance':<22}{'k':>3}{'IP':>4}{'LP':>7}{'gap':>8}{'ear':>5}{'greedy':>7}")
    rows = []
    for k in range(3, 9):
        rows.append((f"two_cycles k={k}",) + two_cycles(k))
    rows.append(("petersen",) + petersen_links())
    rows.append(("two_rings 3+3",) + two_rings(3, 3))
    rows.append(("ring n=10", 10, alternating_ring(10)))
    rows.append(("complete n=8", 8, all_links(8)))
    for name, n, links in rows:
        ip, lp, gap = integrality_gap(n, links)
        ear = len(ear_greedy(n, links)[0])
        greedy = len(greedy_bridge(n, links))
        print(f"{name:<22}{n//2:>3}{ip:>4}{str(lp):>7}{float(gap):>8.3f}"
              f"{ear:>5}{greedy:>7}")


def table3_random_gaps():
    print("\n== 3. Random sparse instances: gap distribution ==")
    rng = random.Random(101)
    for n, m, trials in ((8, 11, 60), (10, 14, 50), (12, 17, 30)):
        gaps, excess_ip, excess_lp, half, feas = [], [], [], 0, 0
        for _ in range(trials):
            links = random_links(rng, n, m)
            ip, _ = optimum(n, links)
            if ip is None:
                continue
            lp, x, _, _, _ = cut_lp(n, links)
            feas += 1
            gaps.append(Fraction(ip) / lp)
            excess_ip.append(ip - n // 2)
            excess_lp.append(lp - n // 2)
            half += is_half_integral(x)
        print(f"n={n} m={m}: feasible {feas}/{trials}, gap mean "
              f"{float(sum(gaps)/len(gaps)):.3f} max {max(gaps)}="
              f"{float(max(gaps)):.3f}, IP-k hist {dict(sorted(Counter(excess_ip).items()))}, "
              f"LP=k in {sum(1 for e in excess_lp if e == 0)}/{feas}, "
              f"tableau x half-integral {half}/{feas}")


def table4_gap_hunt():
    print("\n== 4. Local-search gap hunt (swap one link) ==")
    for n, m, steps, seed in ((8, 11, 400, 3), (10, 13, 200, 4)):
        t0 = time.time()
        gap, links, evals = gap_hunt(n, m, steps, seed)
        ip, lp, _ = integrality_gap(n, links)
        print(f"n={n} m={m}: best gap {gap} = {float(gap):.3f} "
              f"(IP={ip}, LP={lp}) after {evals} evaluations "
              f"in {time.time()-t0:.1f}s; links={links}")


def table5_heuristics():
    print("\n== 5. Heuristic ratios vs cut LP (random instances) ==")
    rng = random.Random(202)
    for n, m, trials in ((10, 15, 40), (12, 18, 25)):
        ratios = {k: [] for k in ("greedy", "ear", "threshold", "rand30")}
        ear_over = 0
        feas = 0
        for t in range(trials):
            links = random_links(rng, n, m)
            ip, _ = optimum(n, links)
            if ip is None:
                continue
            lp = cut_lp(n, links)[0]
            feas += 1
            ratios["greedy"].append(Fraction(len(greedy_bridge(n, links))) / lp)
            ear_len = len(ear_greedy(n, links)[0])
            ratios["ear"].append(Fraction(ear_len) / lp)
            ear_over += Fraction(ear_len) / lp > Fraction(3, 2)
            ratios["threshold"].append(Fraction(len(lp_threshold(n, links))) / lp)
            ratios["rand30"].append(
                Fraction(len(randomised_rounding(n, links, 30, t))) / lp)
        print(f"n={n} m={m} feasible {feas}: " + ", ".join(
            f"{k} mean {float(sum(v)/len(v)):.3f} worst {float(max(v)):.3f}"
            for k, v in ratios.items())
            + f"; ear > 3/2 in {ear_over}/{feas}")


def table6_ear_anatomy():
    print("\n== 6. Ear anatomy (pure ear growth, no fallback) ==")
    rng = random.Random(303)
    for n, m, trials in ((10, 16, 50), (12, 20, 35)):
        ears_hist, t_hist, pure, fallback, total_ratio = Counter(), Counter(), 0, 0, []
        for _ in range(trials):
            links = random_links(rng, n, m)
            if optimum(n, links)[0] is None:
                continue
            chosen, ears = ear_greedy(n, links)
            if ears is None:
                fallback += 1
                continue
            pure += 1
            assert len(chosen) == n // 2 + len(ears)
            ears_hist[len(ears)] += 1
            t_hist.update(ears)
            total_ratio.append(Fraction(len(chosen), n // 2))
        print(f"n={n} m={m}: pure {pure}, fallback {fallback}, "
              f"#ears hist {dict(sorted(ears_hist.items()))}, "
              f"ear size t hist {dict(sorted(t_hist.items()))}, "
              f"mean total/k {float(sum(total_ratio)/len(total_ratio)):.3f}")


def table7_lp_structure():
    print("\n== 7. Cut-LP structure ==")
    for n in (6, 8, 10, 12, 14):
        cuts = binding_cuts(n)
        rhs = Counter(r for _, r in cuts)
        print(f"n={n}: binding cuts {len(cuts)} (rhs2: {rhs[2]}, rhs1: {rhs[1]})")
    rng = random.Random(404)
    for n, m in ((10, 13), (10, 20), (12, 18)):
        pivots, support, tight_single = [], [], []
        for _ in range(20):
            links = random_links(rng, n, m)
            lp, x, _, _, pv = cut_lp(n, links)
            if lp is None:
                continue
            pivots.append(pv)
            support.append(sum(1 for v in x if v > 0))
            tight_single.append(sum(
                1 for v in range(n)
                if sum(x[i] for i, (a, b) in enumerate(links) if v in (a, b)) == 1))
        if pivots:
            print(f"n={n} m={m}: simplex pivots mean {sum(pivots)/len(pivots):.1f} "
                  f"max {max(pivots)}, support mean {sum(support)/len(support):.1f}, "
                  f"tight singleton cuts mean {sum(tight_single)/len(tight_single):.1f}/{n}")


def table8_density_sweep():
    print("\n== 8. Density sweep n=10 (feasibility and gap vs m) ==")
    rng = random.Random(505)
    for m in (10, 12, 14, 17, 21, 28):
        feas, gaps = 0, []
        trials = 30
        for _ in range(trials):
            links = random_links(rng, 10, m)
            ip, lp, gap = integrality_gap(10, links)
            if ip is not None:
                feas += 1
                gaps.append(gap)
        mean = float(sum(gaps) / len(gaps)) if gaps else float("nan")
        print(f"m={m}: feasible {feas}/{trials}, gap mean {mean:.3f} "
              f"max {float(max(gaps)):.3f}" if gaps else f"m={m}: feasible 0/{trials}")


if __name__ == "__main__":
    t0 = time.time()
    for fn in (table1_census_n6, table2_constructions, table3_random_gaps,
               table4_gap_hunt, table5_heuristics, table6_ear_anatomy,
               table7_lp_structure, table8_density_sweep):
        fn()
    print(f"\ntotal {time.time()-t0:.1f}s")
