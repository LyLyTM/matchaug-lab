"""Matching augmentation vs the cut LP: exact small-scale reconstruction.

Model (reconstructed from the abstract of arXiv:2612.37593 only):
vertices 0..n-1 (n even) carry a fixed perfect matching M = pairs
(2i, 2i+1), free of charge.  A set of links (non-matching pairs) is
given; choose the minimum number of links whose addition to M makes
the graph 2-edge-connected (connected and bridgeless).  The standard
cut LP is

    min sum_l x_l
    s.t. x(delta_L(S)) >= 2 - |delta_M(S)|   for every S subset of V,
         x >= 0,

so only cuts crossed by at most one matching edge bind: unions of
pairs need two links across, and a set splitting exactly one pair
needs one.  The abstract reports a deterministic 3/2-approximation
relative to this LP (alternating ears), an integrality-gap lower
bound of 42/31 even for simple graphs with a perfect free matching,
and gap exactly 4/3 on instances admitting a half-integral LP
optimum.  None of that is reproduced here; this lab rebuilds the
objects explicitly at small scale and measures them exactly:

* integral optimum by enumerating link subsets in increasing size,
  cross-checked by an independent edge-removal oracle;
* the cut LP exactly, through its dual and a Fraction simplex with
  Bland's rule, with a two-sided feasibility certificate (primal x
  recovered from the dual tableau's slack reduced costs);
* alternating-ear growth (an ear through t new pairs costs t+1
  links, so the total is k + number_of_ears for k pairs), greedy
  bridge covering, LP threshold / randomised rounding with repair.
"""

from fractions import Fraction
from itertools import combinations
import random


def pairs_of(n):
    if n % 2 or n < 2:
        raise ValueError("n must be even and >= 2")
    return [(2 * i, 2 * i + 1) for i in range(n // 2)]


def mate(v):
    return v ^ 1


def validate(n, links):
    pairs = set(pairs_of(n))
    seen = set()
    for (u, v) in links:
        if not (0 <= u < v < n):
            raise ValueError("links must satisfy 0 <= u < v < n")
        if (u, v) in pairs:
            raise ValueError("a link may not be a matching edge")
        if (u, v) in seen:
            raise ValueError("duplicate link")
        seen.add((u, v))
    return list(links)


def all_links(n):
    pairs = set(pairs_of(n))
    return [(u, v) for u in range(n) for v in range(u + 1, n)
            if (u, v) not in pairs]


# ------------------------------------------------------------- graph checks

def _adjacency(n, edges):
    adj = [[] for _ in range(n)]
    for idx, (u, v) in enumerate(edges):
        adj[u].append((v, idx))
        adj[v].append((u, idx))
    return adj


def bridges(n, edges):
    """Set of edge indices that are bridges (iterative DFS lowlink)."""
    adj = _adjacency(n, edges)
    disc = [-1] * n
    low = [0] * n
    out = set()
    timer = 0
    for root in range(n):
        if disc[root] >= 0:
            continue
        # stack entries: (vertex, parent edge, iterator index)
        stack = [(root, -1, 0)]
        disc[root] = low[root] = timer
        timer += 1
        parent = [-1] * n
        while stack:
            v, pe, i = stack[-1]
            if i < len(adj[v]):
                w, ei = adj[v][i]
                stack[-1] = (v, pe, i + 1)
                if ei == pe:
                    continue
                if disc[w] >= 0:
                    low[v] = min(low[v], disc[w])
                else:
                    disc[w] = low[w] = timer
                    timer += 1
                    parent[w] = v
                    stack.append((w, ei, 0))
            else:
                stack.pop()
                if pe >= 0:
                    p = parent[v]
                    low[p] = min(low[p], low[v])
                    if low[v] > disc[p]:
                        out.add(pe)
    return out


def components(n, edges):
    adj = _adjacency(n, edges)
    seen = [False] * n
    comp = 0
    for s in range(n):
        if seen[s]:
            continue
        comp += 1
        stack = [s]
        seen[s] = True
        while stack:
            v = stack.pop()
            for w, _ in adj[v]:
                if not seen[w]:
                    seen[w] = True
                    stack.append(w)
    return comp


def is_two_edge_connected(n, chosen_links):
    edges = pairs_of(n) + list(chosen_links)
    return components(n, edges) == 1 and not bridges(n, edges)


def is_two_edge_connected_oracle(n, chosen_links):
    """Independent checker: connected, and removing any single edge
    (matching or link) keeps it connected."""
    edges = pairs_of(n) + list(chosen_links)
    if components(n, edges) != 1:
        return False
    for i in range(len(edges)):
        if components(n, edges[:i] + edges[i + 1:]) != 1:
            return False
    return True


def defect(n, chosen_links):
    """(components - 1) + bridges: zero iff 2-edge-connected."""
    edges = pairs_of(n) + list(chosen_links)
    return (components(n, edges) - 1) + len(bridges(n, edges))


# ------------------------------------------------------------------- optima

def optimum(n, links):
    """Exact integral optimum: (size, tuple of links) or (None, None)."""
    links = validate(n, links)
    if not is_two_edge_connected(n, links):
        return None, None
    for size in range(len(links) + 1):
        for combo in combinations(links, size):
            if is_two_edge_connected(n, combo):
                return size, combo
    raise AssertionError("unreachable: full set is feasible")


def optimum_oracle(n, links):
    """Same optimum via the edge-removal oracle (slow, independent)."""
    links = validate(n, links)
    for size in range(len(links) + 1):
        for combo in combinations(links, size):
            if is_two_edge_connected_oracle(n, combo):
                return size
    return None


# ------------------------------------------------------------------ cut LP

def binding_cuts(n):
    """All subsets S (as bitmasks, one per complementary pair, S != 0, V)
    with |delta_M(S)| <= 1, with rhs = 2 - |delta_M(S)|.

    Only these cuts can bind in the cut LP.  Returns [(mask, rhs)]."""
    out = []
    for mask in range(1, (1 << n) - 1):
        if mask & 1 == 0:
            continue  # keep the side containing vertex 0 only
        crossing = sum(1 for i in range(n // 2)
                       if bool(mask >> (2 * i) & 1) != bool(mask >> (2 * i + 1) & 1))
        if crossing <= 1:
            out.append((mask, 2 - crossing))
    return out


def _simplex_max(c, A, b):
    """max c.x s.t. A x <= b, x >= 0, exact Fraction, Bland's rule.

    Assumes b >= 0.  Returns (value, x, slack_reduced_costs) where the
    last is the optimal dual solution of the dual problem
    min b.z s.t. A^T z >= c, z >= 0 (the negated objective-row entries
    under the slack columns)."""
    m, nv = len(A), len(c)
    tab = []
    for i in range(m):
        row = [Fraction(A[i][j]) for j in range(nv)]
        row += [Fraction(1) if j == i else Fraction(0) for j in range(m)]
        row.append(Fraction(b[i]))
        tab.append(row)
    obj = [Fraction(-c[j]) for j in range(nv)] + [Fraction(0)] * m + [Fraction(0)]
    basis = [nv + i for i in range(m)]
    width = nv + m
    pivots = 0
    while True:
        enter = next((j for j in range(width) if obj[j] < 0), None)
        if enter is None:
            break
        leave, best_ratio = None, None
        for i in range(m):
            if tab[i][enter] > 0:
                ratio = tab[i][width] / tab[i][enter]
                if (best_ratio is None or ratio < best_ratio
                        or (ratio == best_ratio and basis[i] < basis[leave])):
                    leave, best_ratio = i, ratio
        if leave is None:
            raise ValueError("LP unbounded")
        piv = tab[leave][enter]
        tab[leave] = [v / piv for v in tab[leave]]
        for i in range(m):
            if i != leave and tab[i][enter] != 0:
                f = tab[i][enter]
                tab[i] = [a - f * bb for a, bb in zip(tab[i], tab[leave])]
        if obj[enter] != 0:
            f = obj[enter]
            obj = [a - f * bb for a, bb in zip(obj, tab[leave])]
        basis[leave] = enter
        pivots += 1
    x = [Fraction(0)] * nv
    for i in range(m):
        if basis[i] < nv:
            x[basis[i]] = tab[i][width]
    dual = [obj[nv + i] for i in range(m)]
    return obj[width], x, dual, pivots


def cut_lp(n, links):
    """Exact cut-LP optimum via the dual

        max sum_S rhs_S y_S
        s.t. for each link l: sum_{S : l crosses S} y_S <= 1, y >= 0,

    over binding cuts only.  Returns (value, x, y, cuts, pivots) with
    x the primal link weights recovered from the tableau, or
    (None, ...) when the LP is infeasible (some binding cut has no
    crossing link).  Both sides are verified feasible and the values
    are checked equal: a two-sided certificate."""
    links = validate(n, links)
    cuts = binding_cuts(n)
    cross = []  # cross[j] = list of link indices crossing cut j
    for mask, rhs in cuts:
        idx = [i for i, (u, v) in enumerate(links)
               if bool(mask >> u & 1) != bool(mask >> v & 1)]
        if not idx:
            return None, None, None, cuts, 0
        cross.append(idx)
    # dual: variables y_j, one constraint per link
    c = [rhs for _, rhs in cuts]
    A = [[0] * len(cuts) for _ in links]
    for j, idx in enumerate(cross):
        for i in idx:
            A[i][j] = 1
    value, y, x, pivots = _simplex_max(c, A, [1] * len(links))
    # certificate: primal feasible, dual feasible, values equal
    assert all(v >= 0 for v in x) and all(v >= 0 for v in y)
    for j, idx in enumerate(cross):
        assert sum(x[i] for i in idx) >= cuts[j][1]
    for i in range(len(links)):
        assert sum(y[j] for j in range(len(cuts)) if A[i][j]) <= 1
    assert sum(x) == value
    assert sum(c[j] * y[j] for j in range(len(cuts))) == value
    return value, x, y, cuts, pivots


def is_half_integral(x):
    return all(v.denominator <= 2 for v in x)


def integrality_gap(n, links):
    """(ip, lp, gap Fraction) or (None, None, None) if infeasible."""
    ip, _ = optimum(n, links)
    if ip is None:
        return None, None, None
    lp, _, _, _, _ = cut_lp(n, links)
    assert lp is not None and lp > 0
    return ip, lp, Fraction(ip) / lp


# --------------------------------------------------------------- heuristics

def prune(n, chosen):
    """Drop redundant links (largest index order first) keeping
    2-edge-connectivity.  Input must be feasible."""
    chosen = list(chosen)
    for link in reversed(list(chosen)):
        trial = [l for l in chosen if l != link]
        if is_two_edge_connected(n, trial):
            chosen = trial
    return chosen


def greedy_bridge(n, links):
    """Repeatedly add the link minimising (components, bridges) of
    M + chosen; then prune.  Returns chosen list or None."""
    links = validate(n, links)
    if not is_two_edge_connected(n, links):
        return None
    chosen = []
    rest = list(links)
    while not is_two_edge_connected(n, chosen):
        best, best_key = None, None
        for link in rest:
            edges = pairs_of(n) + chosen + [link]
            key = (components(n, edges), len(bridges(n, edges)))
            if best_key is None or key < best_key:
                best, best_key = link, key
        chosen.append(best)
        rest.remove(best)
    return prune(n, chosen)


def lp_threshold(n, links, threshold=Fraction(1, 2)):
    """Take links with x >= threshold, repair greedily, prune."""
    links = validate(n, links)
    lp, x, _, _, _ = cut_lp(n, links)
    if lp is None:
        return None
    chosen = [links[i] for i in range(len(links)) if x[i] >= threshold]
    rest = [l for l in links if l not in chosen]
    while not is_two_edge_connected(n, chosen):
        if not rest:
            return None
        best, best_key = None, None
        for link in rest:
            edges = pairs_of(n) + chosen + [link]
            key = (components(n, edges), len(bridges(n, edges)))
            if best_key is None or key < best_key:
                best, best_key = link, key
        chosen.append(best)
        rest.remove(best)
    return prune(n, chosen)


def randomised_rounding(n, links, trials, seed, scale=Fraction(3, 2)):
    """Sample each link independently with prob. min(1, scale * x_l),
    repair greedily, prune; keep the best of `trials` (seeded)."""
    links = validate(n, links)
    lp, x, _, _, _ = cut_lp(n, links)
    if lp is None:
        return None
    rng = random.Random(seed)
    best = None
    for _ in range(trials):
        chosen = [links[i] for i in range(len(links))
                   if rng.random() < min(1.0, float(scale * x[i]))]
        rest = [l for l in links if l not in chosen]
        ok = True
        while not is_two_edge_connected(n, chosen):
            if not rest:
                ok = False
                break
            cand = min(rest, key=lambda l: defect(n, chosen + [l]))
            chosen.append(cand)
            rest.remove(cand)
        if not ok:
            continue
        chosen = prune(n, chosen)
        if best is None or len(chosen) < len(best):
            best = chosen
    return best


def _link_adjacency(n, links):
    adj = [[] for _ in range(n)]
    for (u, v) in links:
        adj[u].append(v)
        adj[v].append(u)
    return adj


def alternating_cycle(n, links):
    """Shortest cycle alternating link/matching edges, as a list of
    links, or None.  BFS over vertices where steps alternate
    link (free) then matching (forced)."""
    adj = _link_adjacency(n, links)
    best = None
    for s in range(n):
        # state: vertex reached just after a matching edge (start: s,
        # having "arrived" via its matching edge from mate(s)); we look
        # for a path s -link- ... -link- mate(s) alternating.
        from collections import deque
        prev = {s: None}
        dq = deque([s])
        found = None
        while dq and found is None:
            v = dq.popleft()
            for w in adj[v]:
                if w == mate(s) and v != s:
                    found = (v, w)
                    break
                mw = mate(w)
                if mw not in prev and mw != s:
                    prev[mw] = (v, w)  # link v-w then matching w-mw
                    dq.append(mw)
        if found is None:
            continue
        # rebuild links from found back to s
        chain = [found]
        v = found[0]
        while prev[v] is not None:
            pv, pw = prev[v]
            chain.append((pv, pw))
            v = pv
        cyc = [tuple(sorted(e)) for e in chain]
        if best is None or len(cyc) < len(best):
            best = cyc
    return best


def ear_greedy(n, links):
    """Alternating-ear growth mirroring the abstract's description:
    start from a shortest alternating cycle (t0 pairs, t0 links);
    repeatedly add the ear through the most new pairs per extra link
    (an ear through t new pairs costs t+1 links, i.e. exactly one
    extra link), preferring larger t, then shorter ears.  Falls back
    to greedy repair if no ear exists.  Returns (chosen, ears) where
    ears is the list of t values (None when the greedy fallback was
    used, so the identity len(chosen) == k + len(ears) is only
    claimed for pure ear growth), or (None, None) if infeasible."""
    links = validate(n, links)
    if not is_two_edge_connected(n, links):
        return None, None
    adj = _link_adjacency(n, links)
    cyc = alternating_cycle(n, links)
    if cyc is None:
        chosen = greedy_bridge(n, links)
        return chosen, None
    chosen = list(cyc)
    inside = set()
    for (u, v) in cyc:
        inside.add(u // 2)
        inside.add(v // 2)
    ears = []
    from collections import deque
    while len(inside) < n // 2:
        # BFS for ears: states are vertices outside whose pair is new,
        # reached after a matching step; sources are links from inside
        # vertices to outside vertices.
        prev = {}
        dq = deque()
        for v in range(n):
            if v // 2 not in inside:
                continue
            for w in adj[v]:
                if w // 2 in inside:
                    continue
                mw = mate(w)
                if mw not in prev:
                    prev[mw] = (v, w, 1)  # first link v-w, pairs so far 1
                    dq.append(mw)
        best = None  # (t, -links, end_state, closing_link)
        while dq:
            v = dq.popleft()
            _, _, t = prev[v]
            for w in adj[v]:
                if w // 2 in inside:
                    cand = (t, (v, w), v)
                    if best is None or cand[0] > best[0]:
                        best = cand
                else:
                    mw = mate(w)
                    if mw not in prev:
                        prev[mw] = (v, w, t + 1)
                        dq.append(mw)
        if best is None:
            # no ear: repair greedily from here
            rest = [l for l in links if l not in chosen]
            while not is_two_edge_connected(n, chosen):
                cand = min(rest, key=lambda l: defect(n, chosen + [l]))
                chosen.append(cand)
                rest.remove(cand)
            return prune(n, chosen), None
        t, closing, v = best
        chain = [closing]
        while prev[v][0] // 2 in inside and prev[v][2] == 1:
            chain.append((prev[v][0], prev[v][1]))
            break
        while prev[v][2] > 1:
            pv, pw, _ = prev[v]
            chain.append((pv, pw))
            v = pv
            if prev[v][2] == 1:
                chain.append((prev[v][0], prev[v][1]))
                break
        ear_links = [tuple(sorted(e)) for e in chain]
        assert len(ear_links) == t + 1, (ear_links, t)
        for e in ear_links:
            if e not in chosen:
                chosen.append(e)
            inside.add(e[0] // 2)
            inside.add(e[1] // 2)
        ears.append(t)
    assert is_two_edge_connected(n, chosen)
    return chosen, ears


# --------------------------------------------------------------- generators

def random_links(rng, n, m):
    """m uniformly random non-matching links."""
    pool = all_links(n)
    return sorted(rng.sample(pool, m))


def alternating_ring(n):
    """Links (1,2), (3,4), ..., (n-1, 0): one alternating cycle."""
    return [tuple(sorted((2 * i + 1, (2 * i + 2) % n))) for i in range(n // 2)]


def two_rings(k1, k2):
    """Two alternating rings on k1 and k2 pairs sharing no links, plus
    exactly two cross links: feasible, but the union-of-pairs cut
    forces both cross links."""
    n = 2 * (k1 + k2)
    links = []
    for base, k in ((0, k1), (2 * k1, k2)):
        for i in range(k):
            links.append(tuple(sorted((base + 2 * i + 1,
                                       base + (2 * i + 2) % (2 * k)))))
    links.append(tuple(sorted((0, 2 * k1))))
    links.append(tuple(sorted((1, 2 * k1 + 1))))
    return n, sorted(set(links))


def two_cycles(k):
    """Links = cycle on even vertices + cycle on odd vertices (k pairs).
    x = 1/2 on every link is LP-feasible with value k; no alternating
    cycle exists because every link joins equal parities, so IP = k+1
    and the gap is (k+1)/k -- exactly 4/3 at k = 3."""
    n = 2 * k
    links = []
    for parity in (0, 1):
        vs = [2 * i + parity for i in range(k)]
        for i in range(k):
            links.append(tuple(sorted((vs[i], vs[(i + 1) % k]))))
    return n, sorted(set(links))


def petersen_links():
    """Petersen graph with a perfect matching removed (relabeled so the
    matching is (0,1),(2,3),...,(8,9)); the remaining 10 edges are the
    links.  Non-Hamiltonian, so IP >= 6 while LP = 5."""
    return 10, [(0, 4), (0, 8), (1, 2), (1, 6), (2, 5),
                (3, 7), (3, 8), (4, 7), (5, 9), (6, 9)]


def gap_hunt(n, m, steps, seed):
    """Seeded local search over m-link sets maximising the integrality
    gap: swap one link at a time, accept non-worsening moves (and a
    2% random walk).  Returns (best_gap, best_links, evaluations)."""
    rng = random.Random(seed)
    pool = all_links(n)
    cur = random_links(rng, n, m)

    def score(links):
        ip, lp, gap = integrality_gap(n, links)
        return gap if ip is not None else Fraction(0)

    cur_s = score(cur)
    best = (cur_s, list(cur))
    evals = 1
    for _ in range(steps):
        cand = list(cur)
        cand.remove(rng.choice(cand))
        cand = sorted(cand + [rng.choice([l for l in pool if l not in cand])])
        s = score(cand)
        evals += 1
        if s >= cur_s or rng.random() < 0.02:
            cur, cur_s = cand, s
            if s > best[0]:
                best = (s, list(cand))
    return best[0], best[1], evals
