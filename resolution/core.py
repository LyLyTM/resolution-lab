"""Exact small-scale study of resolutions of regular hypergraphs.

A resolution partitions the edge set into perfect matchings (parallel
classes).  Everything here is exact enumeration / backtracking with the
standard library only; random models use fixed seeds and are labelled
as samples, never as censuses.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations
import math
import random


# ---------------------------------------------------------------- basics
def mask(edge):
    m = 0
    for v in edge:
        m |= 1 << v
    return m


def degrees(edges, n):
    d = [0] * n
    for e in edges:
        for v in e:
            d[v] += 1
    return d


def is_regular(edges, n):
    d = degrees(edges, n)
    return len(set(d)) == 1


def count_resolutions(edges, n, k=3):
    """Number of resolutions (unlabelled parallel classes), exact.

    Requires n divisible by k and a regular edge set whose size is a
    multiple of n/k; otherwise returns 0.  Backtracking assigns edges
    in the given order to classes, breaking class symmetry.
    """
    if n % k:
        return 0
    per_class = n // k
    if len(edges) % per_class:
        return 0
    n_classes = len(edges) // per_class
    masks = [mask(e) for e in edges]
    classes = [0] * n_classes
    counts = [0] * n_classes
    total = 0

    def rec(i):
        nonlocal total
        if i == len(edges):
            total += 1
            return
        m = masks[i]
        seen = set()
        for c in range(n_classes):
            if counts[c] == per_class or classes[c] & m:
                continue
            if classes[c] in seen:
                continue
            seen.add(classes[c])
            classes[c] |= m
            counts[c] += 1
            rec(i + 1)
            counts[c] -= 1
            classes[c] &= ~m
            if counts[c] == 0:
                break

    rec(0)
    return total


def find_resolution(edges, n, k=3):
    """One resolution as a list of classes (lists of edges), or None.
    MRV edge selection: always branch on the unassigned edge with the
    fewest feasible classes, which proves non-existence far faster
    than fixed order on dense instances."""
    if n % k:
        return None
    per_class = n // k
    if len(edges) % per_class:
        return None
    n_classes = len(edges) // per_class
    masks = [mask(e) for e in edges]
    classes = [0] * n_classes
    counts = [0] * n_classes
    assign = [-1] * len(edges)

    def rec(done):
        if done == len(edges):
            return True
        best, best_opts = -1, None
        for i, m in enumerate(masks):
            if assign[i] >= 0:
                continue
            opts = [c for c in range(n_classes)
                    if counts[c] < per_class and not classes[c] & m]
            if best_opts is None or len(opts) < len(best_opts):
                best, best_opts = i, opts
                if len(opts) <= 1:
                    break
        if not best_opts:
            return False
        m = masks[best]
        seen = set()
        for c in best_opts:
            if classes[c] in seen:
                continue
            seen.add(classes[c])
            classes[c] |= m
            counts[c] += 1
            assign[best] = c
            if rec(done + 1):
                return True
            counts[c] -= 1
            classes[c] &= ~m
            assign[best] = -1
        return False

    if not rec(0):
        return None
    out = [[] for _ in range(n_classes)]
    for e, c in zip(edges, assign):
        out[c].append(e)
    return out


def parallel_classes(edges, n, k=3):
    """All perfect matchings contained in the edge set."""
    if n % k:
        return []
    out = []
    for combo in combinations(edges, n // k):
        used = []
        for e in combo:
            used.extend(e)
        if len(set(used)) == n:
            out.append(combo)
    return out


def partition_upper_bound(m, per_class):
    """Number of ways to split m labelled edges into unlabelled groups
    of size per_class: a trivial entropy-style upper bound on the
    number of resolutions."""
    if m % per_class:
        return 0
    g = m // per_class
    return math.factorial(m) // (math.factorial(per_class) ** g * math.factorial(g))


# ------------------------------------------------------- Steiner systems
def steiner_triple_systems(n):
    """All labelled Steiner triple systems of order n (exact cover)."""
    pairs = list(combinations(range(n), 2))
    pi = {p: i for i, p in enumerate(pairs)}
    sols = []

    def rec(cov, chosen):
        if len(chosen) == n * (n - 1) // 6:
            sols.append(tuple(chosen))
            return
        for i, p in enumerate(pairs):
            if not (cov >> i) & 1:
                break
        a, b = p
        for c in range(n):
            if c in (a, b):
                continue
            t = tuple(sorted((a, b, c)))
            idx = [pi[tuple(sorted(x))] for x in combinations(t, 2)]
            if any((cov >> j) & 1 for j in idx):
                continue
            m = cov
            for j in idx:
                m |= 1 << j
            chosen.append(t)
            rec(m, chosen)
            chosen.pop()

    rec(0, [])
    return sols


def affine_plane_3():
    """STS(9) = lines of AG(2,3); points are (x, y) flattened as 3x+y."""
    pts = [(x, y) for x in range(3) for y in range(3)]
    lines = []
    for a, b in combinations(range(9), 2):
        (x1, y1), (x2, y2) = pts[a], pts[b]
        x3, y3 = (-x1 - x2) % 3, (-y1 - y2) % 3
        t = tuple(sorted((a, b, 3 * x3 + y3)))
        if t not in lines:
            lines.append(t)
    return tuple(lines)


def fano_plane():
    return tuple(tuple(sorted((i, (i + 1) % 7, (i + 3) % 7))) for i in range(7))


def find_kirkman(seed, node_cap=200_000):
    """Randomised backtracking search for a resolvable STS(15).

    The first parallel class is fixed by symmetry; blocks are built
    class by class so a found system is resolvable by construction.
    Returns (blocks or None, nodes visited).
    """
    rng = random.Random(seed)
    n = 15
    pairs = list(combinations(range(n), 2))
    pi = {p: i for i, p in enumerate(pairs)}
    chosen = [(0, 1, 2), (3, 4, 5), (6, 7, 8), (9, 10, 11), (12, 13, 14)]
    cov = 0
    for t in chosen:
        for x in combinations(t, 2):
            cov |= 1 << pi[x]
    nodes = 0

    def rec(cov, chosen):
        nonlocal nodes
        nodes += 1
        if nodes > node_cap:
            return None
        if len(chosen) == 35:
            return tuple(chosen)
        cur = chosen[len(chosen) // 5 * 5:] if len(chosen) % 5 else []
        used = set(v for t in cur for v in t)
        unused = [v for v in range(n) if v not in used]
        v = unused[0]
        cand = unused[1:]
        rng.shuffle(cand)
        for x, y in combinations(cand, 2):
            t = tuple(sorted((v, x, y)))
            idx = [pi[tuple(sorted(z))] for z in combinations(t, 2)]
            if any((cov >> j) & 1 for j in idx):
                continue
            m = cov
            for j in idx:
                m |= 1 << j
            chosen.append(t)
            r = rec(m, chosen)
            if r is not None:
                return r
            chosen.pop()
        return None

    return rec(cov, chosen), nodes


# ------------------------------------------------------------ Latin squares
def latin_squares(q):
    """All labelled Latin squares of order q (rows are permutations)."""
    perms = list(permutations(range(q)))
    sols = []

    def rec(rows, cols):
        if len(rows) == q:
            sols.append(tuple(rows))
            return
        for p in perms:
            if all(not (cols[c] >> p[c]) & 1 for c in range(q)):
                rec(rows + [p], [cols[c] | (1 << p[c]) for c in range(q)])

    rec([], [0] * q)
    return sols


def latin_cells(square):
    """Cells as triples (row, col, symbol) on 3q labelled vertices:
    rows 0..q-1, cols q..2q-1, symbols 2q..3q-1.  A transversal is a
    perfect matching of this balanced 3-partite 3-uniform hypergraph,
    and a resolution is a transversal decomposition."""
    q = len(square)
    return [(r, q + c, 2 * q + square[r][c]) for r in range(q) for c in range(q)]


# ------------------------------------------------- random regular models
def planted_regular(n, r, seed, k=3):
    """Union of r random parallel classes; None if a triple repeats.
    Resolvable by construction (the planted classes)."""
    rng = random.Random(seed)
    edges, seen = [], set()
    for _ in range(r):
        p = list(range(n))
        rng.shuffle(p)
        cls = [tuple(sorted(p[i:i + k])) for i in range(0, n, k)]
        if any(c in seen for c in cls):
            return None
        edges.extend(cls)
        seen.update(cls)
    return edges


def swap_mix(edges, swaps, seed):
    """Degree-preserving swaps: pick two edges, exchange one vertex
    each.  Regularity is preserved exactly; the planted resolution is
    gradually destroyed.  Duplicate triples are rejected."""
    rng = random.Random(seed)
    edges = list(edges)
    eset = set(edges)
    done, tries = 0, 0
    while done < swaps and tries < swaps * 100 + 500:
        tries += 1
        i, j = rng.sample(range(len(edges)), 2)
        a, b = list(edges[i]), list(edges[j])
        x, y = rng.randrange(len(a)), rng.randrange(len(b))
        if a[x] == b[y] or b[y] in a or a[x] in b:
            continue
        a[x], b[y] = b[y], a[x]
        na, nb = tuple(sorted(a)), tuple(sorted(b))
        if na == nb:
            continue
        if (na in eset and na not in (edges[i], edges[j])) or (
            nb in eset and nb not in (edges[i], edges[j])
        ):
            continue
        eset.discard(edges[i])
        eset.discard(edges[j])
        eset.add(na)
        eset.add(nb)
        edges[i], edges[j] = na, nb
        done += 1
    return edges


def pair_degrees(edges, n):
    cnt = Counter()
    for e in edges:
        for p in combinations(e, 2):
            cnt[p] += 1
    return [cnt.get(p, 0) for p in combinations(range(n), 2)]


def greedy_resolution(edges, n, seed, k=3, restarts=20):
    """Greedy: repeatedly extract a random perfect matching from the
    remaining edges (randomised matching search, no backtracking
    across classes).  Returns True if some restart succeeds."""
    rng = random.Random(seed)
    per_class = n // k
    for _ in range(restarts):
        remaining = list(edges)
        ok = True
        while remaining:
            order = remaining[:]
            rng.shuffle(order)
            chosen, used = [], 0
            for e in order:
                m = mask(e)
                if not used & m:
                    chosen.append(e)
                    used |= m
                    if len(chosen) == per_class:
                        break
            if len(chosen) < per_class:
                ok = False
                break
            for e in chosen:
                remaining.remove(e)
        if ok:
            return True
    return False


def first_fit_resolution(edges, n, k=3):
    """Deterministic first-fit edge colouring in the given edge order."""
    per_class = n // k
    if len(edges) % per_class:
        return False
    n_classes = len(edges) // per_class
    classes = [0] * n_classes
    counts = [0] * n_classes
    for e in edges:
        m = mask(e)
        for c in range(n_classes):
            if counts[c] < per_class and not classes[c] & m:
                classes[c] |= m
                counts[c] += 1
                break
        else:
            return False
    return True


# ------------------------------------------------------- 3-partite model
def planted_3partite(q, r, seed):
    """Balanced 3-partite 3-uniform hypergraph on parts of size q:
    union of r random transversals classes (each class = q disjoint
    triples).  Vertices: part A 0..q-1, B q..2q-1, C 2q..3q-1."""
    rng = random.Random(seed)
    edges, seen = [], set()
    for _ in range(r):
        pb = list(range(q))
        pc = list(range(q))
        rng.shuffle(pb)
        rng.shuffle(pc)
        cls = [(a, q + pb[a], 2 * q + pc[a]) for a in range(q)]
        if any(c in seen for c in cls):
            return None
        edges.extend(cls)
        seen.update(cls)
    return edges


def swap_mix_3partite(edges, q, swaps, seed):
    """Swaps preserving the 3-partite structure and all degrees:
    exchange the part-B (or part-C) coordinates of two edges."""
    rng = random.Random(seed)
    edges = list(edges)
    eset = set(edges)
    done, tries = 0, 0
    while done < swaps and tries < swaps * 100 + 500:
        tries += 1
        i, j = rng.sample(range(len(edges)), 2)
        part = rng.choice((1, 2))
        a, b = list(edges[i]), list(edges[j])
        if a[part] == b[part]:
            continue
        a[part], b[part] = b[part], a[part]
        na, nb = tuple(a), tuple(b)
        if na == nb:
            continue
        if (na in eset and na not in (edges[i], edges[j])) or (
            nb in eset and nb not in (edges[i], edges[j])
        ):
            continue
        eset.discard(edges[i])
        eset.discard(edges[j])
        eset.add(na)
        eset.add(nb)
        edges[i], edges[j] = na, nb
        done += 1
    return edges


def fraction_str(fr):
    return f"{fr.numerator}/{fr.denominator} = {float(fr):.4f}"
