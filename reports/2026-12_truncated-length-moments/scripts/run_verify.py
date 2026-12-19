"""Finite verification for the truncated length-moment laws.

Run python3 -I -B evidence/run_verify.py with Python 3.9 or newer.
Deterministic (fixed-seed PRNGs Random(431) and Random(814) in two stress
checks; all other checks are exhaustive or exact rational/integer).
No files, external packages or network resources are used.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache, reduce
from itertools import combinations, product
from math import ceil
from operator import xor
from random import Random

F = Fraction


def wt(x):
    return bin(x).count('1')


def rank(rows):
    return len(basis(rows))


def pivots(rows):
    return {v.bit_length()-1: v for v in basis(rows)}


# Branch maps, subsystem algebra and the station array

def parity(x):
    return wt(x) & 1


def basis(rows):
    piv = {}
    for x in rows:
        while x:
            p = x.bit_length() - 1
            if p not in piv:
                piv[p] = x
                break
            x ^= piv[p]
    return [piv[i] for i in sorted(piv)]


def mod(x, b):
    for y in reversed(b):
        if x >> (y.bit_length()-1) & 1:
            x ^= y
    return x


def null(n, rows):
    b = basis(rows)
    ps = {v.bit_length()-1 for v in b}
    for i in range(n):
        if i not in ps:
            v = 1 << i
            for r in b:
                if parity(r & v):
                    v ^= 1 << (r.bit_length()-1)
            yield v


def meet(n, x, y):
    return basis(null(n, list(null(n, x)) + list(null(n, y))))


def span(b):
    out = [0]
    for v in b:
        out += [u ^ v for u in out]
    return out


def pairsum(mask, rows):
    return reduce(xor, (r for j, r in enumerate(rows) if mask >> j & 1), 0)


def cols(rows, n):
    return [sum((r >> i & 1) << j for j, r in enumerate(rows)) for i in range(n)]


def css(n, gs):
    g = [basis(a) for a in gs]
    s = [meet(n, g[t], list(null(n, g[1-t]))) for t in range(2)]
    k = n - len(g[0]) - len(s[1])
    assert k == n - len(g[1]) - len(s[0])
    return k, g, s


def min_errors(columns, bound):
    """Columns (constraints, action). Exact minimum when found within bound."""
    pool = sorted(set(columns) - {(0, 0)})
    for w in range(1, bound + 1):
        for group in combinations(pool, w):
            if not reduce(xor, (v for v, _ in group)) and reduce(xor, (v for _, v in group)):
                return w
    raise AssertionError("no witness within bound")


def css_dist(n, gs, bound):
    k, g, s = css(n, gs)
    return (k, *(min_errors(zip(cols(s[1-t], n), (mod(1 << j, g[t]) for j in range(n))),
                            bound) for t in range(2)))


# Exact Gaussian integers. No floating point, no renormalization.
Z, O = (0, 0), (1, 0)


def add(a, b):
    return a[0]+b[0], a[1]+b[1]


def rot(a, e):
    x, y = a
    return ((x, y), (-y, x), (-x, -y), (y, -x))[e & 3]


def mul(a, b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def rank4(A):
    rows = [A[i:i+4] for i in range(0, 16, 4)]
    r = 0
    for j in range(4):
        i = next((i for i in range(r, 4) if rows[i][j] != Z), None)
        if i is None:
            continue
        rows[i], rows[r] = rows[r], rows[i]
        a = rows[r]
        for i in range(r+1, 4):
            b = rows[i]
            rows[i] = [add(mul(a[j], v), rot(mul(b[j], u), 2)) for u, v in zip(a, b)]
        r += 1
    return r


@lru_cache(maxsize=32768)
def canonical(A):
    x, y = next((z for z in A if z != Z), Z)
    if (x, y) == Z:
        return A
    e = next(e for e in range(4) if rot((x, y), e)[0] > 0 and rot((x, y), e)[1] >= 0)
    return tuple(rot(a, e) for a in A)


I4 = tuple(O if i % 5 == 0 else Z for i in range(16))


def left(p, A):
    x, z = p & 3, p >> 2
    return tuple(rot(A[i ^ (x << 2)], 2*parity(((i >> 2) ^ x) & z)) for i in range(16))


def right(p, A):
    x, z = p & 3, p >> 2
    return tuple(rot(A[i ^ x], 2*parity(i & z)) for i in range(16))


def apply(layer, A):
    if layer == "I":
        return A
    if layer == "H0":
        return tuple(add(A[i & ~4], rot(A[i | 4], 2*bool(i & 4))) for i in range(16))
    if layer == "S1":
        return tuple(rot(a, bool(i & 8)) for i, a in enumerate(A))
    if layer == "CZ":
        return tuple(rot(a, 2*(i >= 12)) for i, a in enumerate(A))
    if layer == "CX":
        return tuple(A[i ^ ((i & 4) << 1)] for i in range(16))
    for p, sign in layer:
        e = wt(((p & 3) & (p >> 2))) + 2*sign
        A = tuple(add(a, rot(b, e)) for a, b in zip(A, left(p, A)))
    return A


def dual(v):
    return ((v & 3) << 2) | (v >> 2)


def slab_center(g, slices):
    def flip(v):
        return sum(dual((v >> (4*t)) & 15) << (4*t) for t in range(slices))
    bare = list(null(4*slices, map(flip, g)))
    return bare, meet(4*slices, g, bare)


CLIFF = {"I": (1, 2, 4, 8), "H0": (4, 2, 1, 8), "S1": (1, 10, 4, 8),
         "CZ": (9, 6, 4, 8), "CX": (3, 2, 4, 12)}


def edgegens(layer):
    if layer in CLIFF:
        return [(1 << i) | (u << 4) for i, u in enumerate(CLIFF[layer])]
    M = [p for p, _ in layer]
    return M + [p << 4 for p in M] + [v*17 for v in null(4, map(dual, M))]


def odd_check():
    layers = list(CLIFF) + [((v, s),) for v in range(1, 16) for s in range(2)]
    layers += [((v, s), (u, t)) for v, u, s, t in product((1, 4, 5), (2, 8, 10), range(2), range(2))]
    counts = Counter()
    total = 0
    for l, r in product(layers, repeat=2):
        L = apply(l, I4)
        K = apply(r, L)
        rank = rank4(K)
        if not rank:
            continue
        g = basis(edgegens(l) + [v << 4 for v in edgegens(r)])
        b, s = slab_center(g, 3)
        k = (len(b)-len(s))//2
        assert len(b)-len(s) == 2*k and 1 << k == rank
        counts[k] += 1
        if not k:
            continue
        # Output-only stabilizers from the left Pauli orbit, independently of slab.
        orbit = {canonical(left(p, K)): p for p in range(16)}
        stab = basis(p for p in range(16) if canonical(left(p, K)) == canonical(K))
        logical = {p for p in span(null(4, map(dual, stab))) if mod(p, stab)}
        assert len(stab) == 2-k
        lifts = {mod(v, g): v >> 8 for v in span(b) if mod(v, g)}
        assert len(lifts) == 4**k-1
        gs = span(g)
        predicted = {c ^ a: mod(u, stab) for c, u in lifts.items() for a in gs}
        # Exhaust all slice insertions. Left multiplication by the final
        # insertion translates the orbit index by XOR.
        actual = {}
        for m in range(16):
            mid = apply(r, left(m, L))
            for i in range(16):
                p = orbit.get(canonical(right(i, mid)))
                if p is not None:
                    for u in logical:
                        actual[i | (m << 4) | ((p ^ u) << 8)] = mod(u, stab)
        assert actual == predicted
        assert min(wt(((e | (e >> 2)) & 0x333)) for e in actual) == 1
        total += len(actual)
    even, ec = slab_center(basis(edgegens("I")), 2)
    assert len(even) == len(ec) and counts == {0: 3564, 1: 810, 2: 25}
    print(f"odd windows={len(layers)**2} reachable={sum(counts.values())} k[0,1,2]={tuple(counts[i] for i in range(3))}")
    assert total == 706560
    print(f"odd dressed/Pauli-action matches={total} min=1 on every k>0 branch, idle k(even,odd)=(0,2)")


def bits(v):
    while v:
        yield (v & -v).bit_length()-1
        v &= v-1


def edge_colors(rows, n):
    """Optimal bipartite edge coloring by switching alternating paths."""
    edges = []
    for i, row in enumerate(rows):
        assert 0 <= row < 1 << n
        edges.extend((n+i, j) for j in bits(row))
    degree = Counter(v for edge in edges for v in edge)
    delta = max(degree.values(), default=0)
    used = defaultdict(dict)
    for u, v in edges:
        # Free color a at v by switching the alternating component of v
        # if necessary. It cannot reach u. The first edge has color a
        # and any last edge at u must have color b, forcing even length.
        a = next((i for i in range(delta) if i not in used[u] and i not in used[v]), None)
        if a is None:
            a = next(i for i in range(delta) if i not in used[u])
            b = next(i for i in range(delta) if i not in used[v])
            path, x, color = [], v, a
            while color in used[x]:
                y = used[x].pop(color)
                back = used[y].pop(color)
                assert back == x and y != u
                color = a+b-color
                path.append((x, y, color))
                x = y
            for x, y, color in path:
                assert color not in used[x] and color not in used[y]
                used[x][color], used[y][color] = y, x
        assert a not in used[u] and a not in used[v]
        used[u][a], used[v][a] = v, u
    layers = [[] for _ in range(delta)]
    for u in range(n, n+len(rows)):
        for color, v in used[u].items():
            assert used[v][color] == u
            layers[color].append((u-n, v))
    return layers


def schedule(n, checks):
    """One probe per row. Execute every directed incidence exactly once."""
    proj, layers, expected = [], [], Counter()
    for t, rows in enumerate(checks):
        assert t in (0, 1)
        a = n + len(proj)
        for i, row in enumerate(rows):
            proj.append((t, a+i))
            for j in range(n):
                if row >> j & 1:
                    expected[(j, a+i) if t else (a+i, j)] += 1
        for color in edge_colors(rows, n):
            gates = [(a+i, j)[::1-2*t] for i, j in color]
            ports = [wire for gate in gates for wire in gate]
            assert gates and len(ports) == len(set(ports))
            layers.append(([], gates))
    actual = Counter(g for _, layer in layers for g in layer)
    assert actual == expected and all(v == 1 for v in actual.values())
    return [(proj, [])] + layers + [(proj, [])]


def coloring_test():
    example = schedule(4, ([1, 6], [8]))
    assert Counter(g for _, gs in example for g in gs) == Counter([(4,0),(5,1),(5,2),(3,6)])
    count = 0
    for n, m in ((3, 3), (4, 3), (3, 4)):
        for rows in product(range(1 << n), repeat=m):
            delta = max(map(wt, rows + tuple(cols(rows, n))))
            assert len(schedule(n, (rows, rows))) == 2*delta+2
            count += 1
    assert len(schedule(3, ([], []))) == 2
    print("bipartite schedules", count, "two types, unequal-row regression 4/4 incidences")


def cx(v, t, gates):
    for pair in gates:
        i, j = pair[::1-2*t]
        v ^= (v >> i & 1) << j
    return v


def css_slab(w, layers):
    assert len(layers) % 2 == 0
    g = [[], []]
    for a, (measure, gates) in enumerate(layers):
        for t in range(2):
            blocked = {i for u, i in measure if u != t}
            for i in range(w):
                if i not in blocked:
                    g[t].append(((1 << i) | (cx(1 << i, t, gates) << w)) << (w*a))
            for u, i in measure:
                if u == t:
                    g[t].extend(1 << (w*j+i) for j in (a, a+1))
    return w*(len(layers)+1), g


def joint_check():
    # [[4,2,2]]. Compute the data block <b|U|a> entrywise, in the
    # X,Z bases of the two probes. Suppress a common factor of 1/2.
    layers = schedule(4, ([15], [15]))
    for x, z, y, w in product(range(2), repeat=4):
        for data in range(16):
            got = [0]*16
            for u in range(2):
                v = data | (u << 4) | (z << 5)
                for _, gates in layers:
                    v = cx(v, 0, gates)
                if v >> 5 == w:
                    got[v & 15] += (-1)**(x*u+y*((v >> 4) & 1))
            expected = [0]*16
            if parity(data) == z ^ w:
                expected[data] = 1
                expected[data ^ 15] = (-1)**(x ^ y)
            assert got == expected
    n, gs = css_slab(6, layers)
    par = css_dist(n, gs, 2)
    # A single mid-check probe error can act on two data wires.
    assert par == (2, 1, 1)
    print(f"joint signed branches=16 slab n={n} (k,dX,dZ)={par}")


def orbit_rank(w, layers, reset):
    """Mixed input on the actual A,B array. Both physical SWAP layers are explicit."""
    h = len(layers)
    m = w*h
    s = [[], []]
    path = []
    diag = [m + (j+w) % m for j in range(m)] + [(j-w) % m for j in range(m)]
    onsite = [m+j for j in range(m)] + list(range(m))
    for _ in range(2*h):
        gates = [(i*w+a, i*w+b) for i, (_, pairs) in enumerate(layers) for a, b in pairs]
        proj = [(t, i*w+a) for i, (meas, _) in enumerate(layers) for t, a in meas]
        if reset:
            proj += [(1, j+m) for j in range(m)]
        for t in range(2):
            s[t] = [cx(v, t, gates) for v in s[t]]
        for t, i in proj:
            p = next((v for v in s[1-t] if v >> i & 1), 0)
            if p:
                s[1-t] = [v ^ p if v >> i & 1 else v for v in s[1-t] if v != p]
            s[t].append(1 << i)
        # Conditional X on each buffer changes signs only.
        for t in range(2):
            for perm in (diag, onsite):
                s[t] = [sum(1 << perm[i] for i in bits(v)) for v in s[t]]
            s[t] = basis(s[t])
        path.append(2*m-sum(map(len, s)))
    return path


def sign_step(rows, v, flip, tests):
    # Is v already a stabilizer? If yes the difference is a detector.
    piv = {}
    for r, e in rows:
        while r and r.bit_length() in piv:
            a, b = piv[r.bit_length()]
            r, e = r ^ a, e ^ b
        assert r
        piv[r.bit_length()] = r, e
    u, delta = v, flip
    while u and u.bit_length() in piv:
        a, b = piv[u.bit_length()]
        u, delta = u ^ a, delta ^ b
    if u:
        rows.append((v, flip))
    else:
        tests.append(delta)


def path_distance(w, layers, err):
    """Exact Choi sign propagation for a single work path.
    Reference wires are the high w bits. Every sign is a linear form on
    formal fault variables. X errors change Z rows and conversely.
    """
    t = 1-err
    rows = [(1 << i | 1 << (w+i), 0) for i in range(w)]
    tests, locs = [], []

    def location(count):
        masks = [1 << sum(map(len, locs)) << j for j in range(count)]
        locs.append(masks)
        return masks

    def inject(support, variables):
        mask = {i: v for i, v in zip(support, variables)}
        for j, (r, e) in enumerate(rows):
            rows[j] = (r, e ^ reduce(xor, (v for i, v in mask.items() if r >> i & 1), 0))

    def singles():
        for i in range(w):
            inject([i], location(1))

    singles()
    for measure, gates in layers:
        rows = [(cx(v, t, gates), e) for v, e in rows]
        for a, b in gates:
            inject([a, b], location(2))
        for u, i in measure:
            if u == t:
                flip, post = location(2)
                sign_step(rows, 1 << i, flip, tests)
            else:
                pivot = next(((v, e) for v, e in rows if v >> i & 1), None)
                if pivot:
                    p, q = pivot
                    rows = [(v ^ p, e ^ q) if v >> i & 1 else (v, e)
                            for v, e in rows if v != p]
                post, = location(1)
            inject([i], [post])
        # SWAP motion through B and idle slots only add singles on this path.
        singles()
    vs, signs = zip(*rows)
    halves = []
    for shift in (0, w):
        kernel = list(null(len(rows), cols(vs, 2*w)[shift:shift+w]))
        halves.append(len(kernel))
        tests.extend(pairsum(c, signs) for c in kernel)
    action = []
    for loc in locs:
        for v in span(loc)[1:]:
            action.append(tuple(sum(parity(r & v) << i for i, r in enumerate(rs))
                                for rs in (tests, signs)))
    return tuple(halves), min_errors(action, 3)


def conveyor():
    rows = [85, 102, 120]
    assert css_dist(7, (rows, rows), 3) == (1, 3, 3)
    layers = schedule(7, (rows, rows))
    h, w = len(layers), 13
    assert h == 10
    fixed = orbit_rank(w, layers, True)
    leaking = orbit_rank(w, layers, False)
    assert all(y-x == w*h for x, y in zip(fixed, leaking))
    assert fixed[-1] == h
    dist = []
    for a in range(h):
        path = (layers[a:]+layers[:a])*2
        (hx, dx), (hz, dz) = [path_distance(w, path, i) for i in range(2)]
        assert tuple(x+y for x, y in zip(hx, hz)) == (w-1, w-1)
        dist.append((dx, dz))
    assert set(dist) == {(2, 2)}
    slab = css_dist(*css_slab(w, layers), 3)
    assert slab == (1, 2, 2)
    print("Steane extraction slab (k,dX,dZ)=", slab)
    print(f"conveyor [[7,1,3]] stations={h} width={w} n={2*w*h} ticks={2*h}")
    print("recorded reset k_W by tick", fixed)
    print(f"no reset (k_W,d_W)=({leaking[-1]},1) extra={w*h}")
    print("work-path (dX,dZ) by start", dist)
    print(f"protected k={h} work-only d_W={min(map(min, dist))}")


def buffer_check():
    # Each Z projection with bit m and conditional X^m is |0><m|.
    # Verify both Kraus matrices. Check actual path labels and projected
    # error alphabets at every SWAP, including simultaneous A,B faults.
    for m in (0, 1):
        assert [[int(i == (j ^ m) and j == m) for j in range(2)] for i in range(2)] == [
            [int(j == m) for j in range(2)], [0, 0]]
    w, h = 13, 10
    n = h*w
    A, B = list(range(n)), list(range(n, 2*n))
    hit = set()
    pairs = 0
    for tick in range(2*h):
        assert A == [(j-w*tick) % n for j in range(n)]
        assert B == [n+(j+w*tick) % n for j in range(n)]
        hit.update(B)
        for delta in (w, 0):
            for j in range(n):
                k = (j+delta) % n
                assert (A[j] < n) != (B[k] < n)
                A[j], B[k] = B[k], A[j]
                proj = {(p if A[j] < n else q, q if A[j] < n else p)
                        for p, q in product(range(4), repeat=2)}
                assert {p for p, q in proj} == {p for p, q in proj if q == 0} == set(range(4))
                pairs += 1
    assert hit == set(range(n, 2*n))
    print(f"buffer paths={len(hit)} reset events={n*2*h} transport SWAP locations={pairs}")


def union_check():
    gs = [[(1 << (3*i+j)) | (1 << (3*i+j+1)) for i in range(3) for j in range(2)],
          [(1 << (3*i+j)) | (1 << (3*i+j+3)) for i in range(2) for j in range(3)]]
    n = 9
    k, g, s = css(n, gs)
    assert css_dist(n, gs, 3) == (1, 3, 3)
    good, contact = [], []
    edges = sum(gs, [])
    for a in range(1 << n):
        outside = [1 << j for j in range(n) if not (a >> j & 1)]
        good.append(all(not mod(p, s[t]) for t in range(2) for p in null(n, g[1-t]+outside)))
        contact.append(reduce(int.__or__, (e & a for e in edges if e & ~a), 0))
    passed = fails = 0
    for a, b in combinations(range(1, 1 << n), 2):
        if a & b or not (good[a] and good[b]):
            continue
        if wt((contact[a] | contact[b])) < 3:
            assert good[a | b]
            passed += 1
        if not good[a | b]:
            internal = reduce(int.__or__, (e for e in edges if e & a and e & b), 0)
            fails += wt(internal) < 3
    assert (passed, fails) == (36, 436)
    print(f"exterior lemma valid splits={passed} internal-only counterexamples={fails}")


def witnesses():
    for D in (2, 3, 4, 5):
        q = D-1
        for u in (2, 8, 32):
            L = u**(2*q*q)
            s, mid, far = L**2, u**(3*q*q), u**(4*q*q+2*q)
            K = s**D
            n = K*u**(2*D*q)
            assert far**D == n and F(L, s)**D == F(K, n)**q
            assert 1 < L < mid < s < far
            Q = U = 0
            high = 0
            for length, count, exponent in [(1, n, -4*q*D), (mid, K*u, -q*D),
                                             (far, K*u//u**(2*D), 2*D)]:
                cost = F(u)**exponent
                assert cost**q == F(length, s)**D
                Q += count*min(1, cost)
                U += count*cost
                if length > L:
                    high += count
            assert Q/K == F(u)**(-2*D*q)+F(u)**(1-D*q)+F(u)**(1-2*D)
            assert U/K > u and high >= u*K
            assert n*F(u)**(-q*D) >= u*K  # coarse test at lambda=mid and above
            if D == 2 or u == 8:
                print(f"witness D={D} u={u} above-L/K>={u} uncapped/K>{u} capped/K={Q/K}")


def full_choi(layers, reset, err):
    """Full A+B+reference tableau. Distinct primitive fault variables by layer.
    Return number of half-local rows, distance (when <=2), and #locations.
    """
    h, w = len(layers), 13
    m, n = h*w, 2*h*w
    mask = (1 << n)-1
    rows = [(1 << i | 1 << (i+n), 0) for i in range(n)]
    t = 1-err
    tests = []
    sites = []
    count = 0

    def post(pairs=(), flips=None):
        # All output ports. Group both ports of each physical gate, or
        # the reported sign and output Pauli of each measured wire.
        nonlocal count, rows
        assigned = set()
        for a, b in pairs:
            sites.append((count+a, count+b))
            assigned.update((a, b))
        for a in range(n):
            if a not in assigned:
                group = (count+a,)
                if flips is not None and a in flips:
                    group += (flips[a],)
                sites.append(group)
        rows = [(r, e ^ ((r & mask) << count)) for r, e in rows]
        count += n

    def measured(ops, gates):
        nonlocal rows, count
        rows = [(cx(r, t, gates), e) for r, e in rows]
        flips = {}
        for typ, a in ops:
            if typ == t:
                flips[a] = count
                count += 1
                sign_step(rows, 1 << a, 1 << flips[a], tests)
            else:
                pivot = next(((r, e) for r, e in rows if r >> a & 1), None)
                if pivot:
                    p, q = pivot
                    rows = [(r ^ p, e ^ q) if r >> a & 1 else (r, e)
                            for r, e in rows if r != p]
        post(gates, flips)

    post()  # entering boundary
    swaps = [[(j, m+(j+delta) % m) for j in range(m)] for delta in (w, 0)]
    for _ in range(2*h):
        measured([(typ, i*w+a) for i, (proj, _) in enumerate(layers) for typ, a in proj],
                 [(i*w+a, i*w+b) for i, (_, gates) in enumerate(layers) for a, b in gates])
        if reset:
            measured([(1, a) for a in range(m, n)], [])
            # Same reports imply same conditional X on ideal and faulty paths.
            post()
        for pairs in swaps:
            perm = {a: b for a, b in pairs}
            perm.update({b: a for a, b in pairs})
            rows = [(sum(1 << perm.get(i, i) for i in bits(r)), e) for r, e in rows]
            post(pairs)

    vs, signs = zip(*rows)
    halves = []
    for shift in (0, n):
        kernel = list(null(len(rows), cols(vs, 2*n)[shift:shift+n]))
        halves.append(len(kernel))
        tests.extend(pairsum(c, signs) for c in kernel)
    # Transpose the GF(2) matrix without dense enumeration.
    def transpose(rs):
        cs = [0]*count
        for i, r in enumerate(rs):
            for j in bits(r):
                cs[j] |= 1 << i
        return cs

    synd, act = transpose(tests), transpose(signs)
    seen = {}
    distance = 3
    for loc in sites:
        for sub in range(1, 1 << len(loc)):
            s, a = (reduce(xor, (v[loc[j]] for j in bits(sub))) for v in (synd, act))
            if not s and a:
                distance = 1
            elif seen.setdefault(s, a) != a:
                distance = min(2, distance)
    assert distance <= 2
    return tuple(halves), distance, len(sites)


def global_test():
    layers = schedule(7, ([85, 102, 120],)*2)
    for reset in (False, True):
        (hx, dx, sx), (hz, dz, sz) = [full_choi(layers, reset, i) for i in range(2)]
        ks = tuple(260-x-y for x, y in zip(hx, hz))
        assert sx == sz and ks[0] == ks[1]
        assert (ks[0], dx, dz) == ((10, 2, 2) if reset else (140, 1, 1))
        print(f"full Choi reset={int(reset)} locations={sx} k(in,out)={ks} (dX,dZ)={(dx,dz)}")


def bell_check():
    # U = S_1 CX. Resource amplitudes on (B,C) are (U P_r)[C,B]/2.
    # Contract with conjugate Bell amplitudes on A,B, suppressing 1/4.
    def unitary(A):
        return apply("S1", apply("CX", A))

    images = {}
    for r, b in product(range(16), repeat=2):
        V, B = unitary(left(r, I4)), left(b, I4)
        out = tuple(reduce(add, (mul(V[4*i+j], B[4*j+k])
                                 for j in range(4)), Z)
                    for i, k in product(range(4), repeat=2))
        assert out == unitary(left(r, left(b, I4)))  # P_b is real here
        images[r, b] = canonical(out)
    pauliorbit = {canonical(left(v, unitary(I4))) for v in range(16)}
    assert len(pauliorbit) == 16 and set(images.values()) == pauliorbit
    print("teleportation U=S1*CX labels=256 output Pauli classes=16")


# Static cleaning, subdivision and folded layout

def mask(indices):
    ans = 0
    for i in indices:
        ans |= 1 << i
    return ans


def css_k(n, x, z):
    assert all(not (wt((a & b)) % 2) for a in x for b in z)
    assert all(0 < a < (1 << n) for a in x + z)
    return n - rank(x) - rank(z)


def local_dim(n, x, z, r):
    # Dimension of the space of logical Paulis supported on r.
    def proj(rows, m):
        return rank(v & m for v in rows)
    return (2*wt(r) - proj(x, r) - proj(z, r)
            - rank(x) - rank(z) + proj(x, ~r) + proj(z, ~r))


def planar(l):
    main = lambda i, j: 1 << (j*l+i)
    def center(i, j):
        if 0 <= i < l-1 and 0 <= j < l-1:
            return 1 << (l*l+j*(l-1)+i)
        return 0
    x = [main(i,j) | main(i,j+1) | center(i,j) | center(i-1,j)
         for i in range(l) for j in range(l-1)]
    z = [main(i,j) | main(i+1,j) | center(i,j) | center(i,j-1)
         for j in range(l) for i in range(l-1)]
    return l*l+(l-1)**2, x, z


def wall_test():
    l = 8
    n, x, z = planar(l)
    assert css_k(n, x, z) == 1
    row = mask(4*l+i for i in range(l))
    col = mask(l*i for i in range(l))
    def check(parts):
        assert all(local_dim(n,x,z,p)==0 for p in parts)
        crossing = [e for e in x+z if sum(bool(e & p) for p in parts)>1]
        full = 0
        for p in parts:
            for e in x+z:
                if e & ~p:
                    full |= e & p
        cost = sum(wt(e) for e in crossing)
        assert cost < l <= wt(full)
        return cost, wt(full), local_dim(n,x,z,sum(parts))
    lo = (1 << 32)-1
    left = row & ((1 << 36)-1)
    pair = check([left, row ^ left])
    tee = check([col & lo, col & ~lo, row & ~col])
    assert pair == (4,8,1) and tee == (7,15,2)
    assert local_dim(n,x,z, ((1 << n)-1) ^ (row|col)) == 0
    print("planar [[113,1,8]] (crossing cost, full inside boundary, logical dim)",
          "halves", pair, "T", tee)


def five_qubit_test():
    # Five-qubit non-CSS code, direct stabilizer-span membership.
    def codeword(word):
        return mask(i for i,c in enumerate(word) if c in "XY") | (
            mask(5+i for i,c in enumerate(word) if c in "ZY"))
    rows = [codeword(s) for s in ("XZZXI","IXZZX","XIXZZ","ZXIXZ")]
    span = {0}
    for e in rows:
        span |= {v^e for v in span}
    def symp(v):
        return (v >> 5) | ((v & 31) << 5)
    def supp(v):
        return (v | (v >> 5)) & 31
    logical = [v for v in range(1024) if v not in span and
               all(wt((symp(v) & e))%2 == 0 for e in rows)]
    assert len(logical)==48 and min(wt(supp(v)) for v in logical)==3
    good = [r for r in range(32) if all(supp(v)&~r for v in logical)]
    for r in good:
        assert all(any(not (supp(v^e)&r) for e in span) for v in logical)
    valid = 0
    for a,b in product(good, repeat=2):
        assert wt((31 ^ (a|b))) >= 1
        if a & b:
            continue
        boundary = 0
        for u in (a,b):
            for e in rows:
                if supp(e)&~u:
                    boundary |= u & supp(e)
        if wt(boundary)<3:
            assert (a|b) in good
            valid += 1
    assert len(good) == 16 and valid == 51
    print("non-CSS [[5,1,3]] correctable sets",len(good),
          "ABC pairs",len(good)**2,"boundary-qualified pairs",valid)


def subdivide(seed, a, reverse=False, planar_l=0):
    """Build odd grids by gluing old incidence edges, not by a rank formula."""
    n,x,z = seed
    m = 2*a+1
    ids = {('q',q):q for q in range(n)}
    edges = defaultdict(set)
    corners = {}
    cells = 0
    for i,r in enumerate(x):
        for j,s in enumerate(z):
            shared = list(bits(r&s))
            assert len(shared)%2 == 0
            if reverse and i==j and shared:
                shared = shared[1:]+shared[:1]
            for q,p in zip(shared[::2], shared[1::2]):
                cells += 1
                corners[cells] = (q,i,j)
                def node(u,v):
                    if (u,v)==(m,0): return ('x',i)
                    if (u,v)==(0,m): return ('z',j)
                    if (u,v)==(0,0): return ('q',q)
                    if (u,v)==(m,m): return ('q',p)
                    if v==0: return ('qx',q,i,u)
                    if u==m: return ('qx',p,i,m-v)
                    if u==0: return ('qz',q,j,v)
                    if v==m: return ('qz',p,j,m-u)
                    return ('inside',cells,u,v)
                for u,v in product(range(m+1), repeat=2):
                    if (u+v)%2==0:
                        continue
                    row = (u%2, node(u,v))
                    for f,h in ((1,0),(-1,0),(0,-1),(0,1)):
                        if 0<=u+f<=m and 0<=v+h<=m:
                            key = node(u+f,v+h)
                            edges[row].add(ids.setdefault(key,len(ids)))
    new = {key:mask(values) for key,values in edges.items()}
    xx = [value for (b,_),value in new.items() if b==1]
    zz = [value for (b,_),value in new.items() if b==0]
    nn = len(ids)
    assert nn == n+a*sum(wt(r) for r in x+z)+2*a*a*cells
    assert css_k(nn,xx,zz)==css_k(*seed)
    for old,other,rows,opp,tag in ((x,z,xx,zz,'qx'),(z,x,zz,xx,'qz')):
        pr, lift = [1 << i for i in range(n)], [1 << i for i in range(n)]
        for key,v in ids.items():
            if key[0] in ('qx','qz'):
                (pr if key[0]==tag else lift)[key[1]] |= 1 << v
        assert all(wt((pr[i]&lift[j]))%2 == (i==j)
                   for i,j in product(range(n),repeat=2))
        # Projected stabilizers and pushed-forward syndrome equations.
        projected = [mask(i for i,p in enumerate(pr) if wt((p&r))%2)
                     for r in rows]
        assert rank(projected+old)==rank(old)==rank(projected)
        pulled = [sum(pr[i] for i in bits(r)) for r in other]
        assert rank(pulled+opp)==rank(opp)
        restricted = [mask(i for i,p in enumerate(lift) if wt((p&r))%2)
                      for r in opp]
        assert rank(restricted+other)==rank(other)
    if planar_l:
        # Independently identify the subdivided code with a larger planar patch.
        l = planar_l
        fine = (l-1)*m+1
        def qcoord(q):
            if q < l*l:
                return 2*(q%l),2*(q//l)
            k = q-l*l
            return 2*(k%(l-1))+1,2*(k//(l-1))+1
        def xcoord(i):
            return 2*(i//(l-1)),2*(i%(l-1))+1
        def zcoord(i):
            return 2*(i%(l-1))+1,2*(i//(l-1))
        def fine_id(key):
            typ = key[0]
            if typ=="inside":
                _,face,u,v = key
                q,i,j = corners[face]
                origin,xpos,zpos = qcoord(q),xcoord(i),zcoord(j)
                pos = [m*p+u*(r-p)+v*(s-p) for p,r,s in zip(origin,xpos,zpos)]
            elif typ=="q":
                pos = [m*p for p in qcoord(key[1])]
            else:
                _,q,i,u = key
                target = xcoord(i) if typ=="qx" else zcoord(i)
                pos = [m*p+u*(r-p) for p,r in zip(qcoord(q),target)]
            f,h = pos
            assert f%2==h%2
            return (h//2)*fine+f//2 if f%2==0 else fine*fine+(h//2)*(fine-1)+f//2
        perm = {v:fine_id(key) for key,v in ids.items()}
        assert sorted(perm.values())==list(range(nn))
        nf,xf,zf = planar(fine)
        assert nf==nn
        for actual,wanted in ((xx,xf),(zz,zf)):
            assert {mask(perm[i] for i in bits(r)) for r in actual}==set(wanted)
        print("planar check-for-check equality l",l,"a",a,"new l=d",fine,"n",nn)
    return nn,xx,zz


def css_distance(code):
    n,x,z = code
    # Minimum Hamming weight for each syndrome + logical commutator.
    def sector(rows,opposite):
        ker = []
        base = pivots(rows)
        for i in range(n):
            if i in base:
                continue
            v = 1 << i
            for j,r in sorted(base.items()):
                if wt((r&v))%2:
                    v |= 1 << j
            ker.append(v)
        assert all(wt((v&r))%2==0 for v in ker for r in rows)
        tests = basis(opposite)
        offset = len(tests)
        for v in ker:
            if rank(tests+[v])>len(tests):
                tests.append(v)
        assert len(tests)==len(ker)
        best = {0:0}
        for i in range(n):
            col = mask(j for j,v in enumerate(tests) if (v>>i)&1)
            update = best.copy()
            for w,c in best.items():
                if c+1<update.get(w^col,n+1):
                    update[w^col]=c+1
            best = update
        return min(v for key,v in best.items() if key and key%(1<<offset)==0)
    return sector(x,z),sector(z,x)


def subdivision_test():
    four = (4,[15],[15])
    steane = (7,[15,51,85],[15,51,85])
    count = 0
    for seed in (four,steane,planar(3)):
        for a in (1,2,4):
            for rev in (False,True):
                subdivide(seed,a,rev)
                count += 1
    assert count == 18
    print("subdivision rank, projection and lift tests",count)
    # Two disjoint planar patches with a redundant row of each type
    # joining the copies. Each redundant row is the sum of two boundary
    # checks. The redundant X and Z have four common data in total.
    n, x, z = planar(7)
    def doubled(rows):
        return [rows[0] | (rows[0] << n)] + rows + [r << n for r in rows]
    joined = (2*n, doubled(x), doubled(z))
    assert css_k(*joined) == 2 and wt(joined[1][0] & joined[2][0]) == 4
    assert max(map(wt, joined[1]+joined[2])) == 6
    for a in (1, 2):
        for rev in (False, True):
            subdivide(joined, a, rev)
    print("redundant cross-patch checks on 170 data, four glued subdivisions passed")
    for a in (1,2):
        sub = subdivide(four,a)
        distances = css_distance(sub)
        print("small seed [[4,2,2]], a",a,"n",sub[0],"exact dX,dZ",distances)
        assert distances==(2,2)
    for a in (1,2):
        subdivide(planar(5),a,planar_l=5)


def collateral_cut_test():
    # Count the sufficient inner-cut events in the Bell-pair example.
    # Other shifts may also put the distinguished unit pair into W.
    counts = []
    for u in (4,8,16,32):
        a,d = 2*u,16*u*u
        hits = 0
        for ox,oy in product(range(a),repeat=2):
            if (1+ox)%a != u:
                continue
            # The box containing (0,0) spans [1-u,u] horizontally.
            ylo = -oy
            nrows = sum(ylo <= y < ylo+a and y!=0 for y in range(1-u,u))
            assert 4*u*nrows*512 >= d
            hits += 1
        assert hits*a==a*a
        counts.append(str(Fraction(hits,a*a)))
    assert counts == ["1/8", "1/16", "1/32", "1/64"]
    print("unit-pair inner-cut fractions",counts)


def ledger_test():
    """Pure geometry only. A toy matching of supports, not a claimed code."""
    rng = Random(431)
    s,u,d = 128,32,16384
    threshold,limit = d//512,d//32
    # Every vertex below has degree one. Two dense long-end clusters,
    # packets of intermediate checks, and an isolated short check.
    edges = [((i,j),(i+1100,j)) for i,j in product(range(35),repeat=2)]
    edges += [((35,j),(125,j)) for j in range(8)]
    edges += [((240,i),(295,i)) for i in range(44)]
    edges += [((370,i),(382,i)) for i in range(48)]
    edges += [((263,50),(264,50))]
    edges += [((510+3*i, 95),(510+3*i,195)) for i in range(30)]
    assert len(set(v for e in edges for v in e))==2*len(edges)
    length = [max(abs(i-j) for i,j in zip(*e)) for e in edges]
    ordinary = [e for e,l in enumerate(length) if l<=s]
    first = ordinary[0]
    assert ordinary==list(range(first,len(edges)))
    def ordinary_exterior(P):
        return 2*sum(
            (2*i in P) != (2*i+1 in P) for i in ordinary)
    M = 2*first
    totals = Counter()
    hits = Counter()
    events = Counter()
    trials = 96
    for turn in range(trials):
        # Sample uniform offsets conditional on fitting in the top box.
        ox,oy = rng.randrange(8192-1134),rng.randrange(8192-195)
        coords = [(x+ox,y+oy) for e in edges for x,y in e]
        groups = defaultdict(set)
        for v,(x,y) in enumerate(coords):
            groups[x//u,y//u].add(v)
        sealed = []
        W = set(range(first))
        prev = {}
        # Exact weighted sums with h_a = (s/a)^2 / 64.
        accounts = [Counter(),Counter()]
        a = u
        while a<=8192:
            if a==u:
                boxes = {key:[] for key in groups}
            else:
                boxes = defaultdict(list)
                for key in prev:
                    boxes[key[0]//2,key[1]//2].append(key)
            crossing = defaultdict(set)
            if a>u:
                for i in ordinary:
                    (x,y),(p,q) = coords[2*i:2*i+2]
                    if (2*x//a,2*y//a)!=(2*p//a,2*q//a):
                        crossing[x//a,y//a].add(i)
                        crossing[p//a,q//a].add(i)
            now = {}
            h = Fraction(s*s,64*a*a)
            cut_at_scale = set()
            for key,children in boxes.items():
                c = 2*len(crossing[key])
                if a>u:
                    assert 2*sum(length[i]<=a*h for i in crossing[key]) <= threshold//2
                kids = [prev[y] for y in children]
                live = [(r,z) for stopped,r,z in kids if not stopped]
                mark = c>=threshold
                receive = not mark and any(stopped for stopped,_,_ in kids)
                if mark or receive:
                    cut_at_scale |= crossing[key]
                excess = False
                if mark:
                    sealed.extend(r for r,z in live if r)
                    now[key] = True,set(),0
                else:
                    if a==u:
                        r = groups[key]
                        z = sum(v//2<first for v in r)
                    else:
                        r = set().union(*(r0 for r0,z0 in live))
                        old = sum(z0 for r0,z0 in live)
                        assert old+c+d//4<d
                        z = old + (c if receive else 0)
                        # All actual inside contacts, including old holes.
                        inside = sum(v//2<first or (v^1) not in r0
                                     for r0,_ in live for v in r0)
                        assert inside <= old+c
                    P = {v for v,(x,y) in enumerate(coords)
                         if (x//a,y//a)==key} - r
                    long_in_r = sum(v//2<first for v in r)
                    assert z >= long_in_r + ordinary_exterior(P)
                    excess = z>limit
                    if excess and r:
                        sealed.append(r)
                    if P and not r and not excess:
                        totals["empty"] += 1
                    now[key] = (True,set(),0) if excess else (False,r,z)
                for acc,weight in zip(accounts,(1,h)):
                    acc["A"] += weight*mark
                    acc["F"] += weight*c*mark
                    acc["Rcost"] += weight*c*receive
                    acc["J"] += weight*excess
                totals["A"] += mark
                totals["R"] += receive
                totals["J"] += excess
            events.update((i,a) for i in cut_at_scale)
            W |= cut_at_scale
            prev = now
            a *= 2
        [(stop,rem,_)] = prev.values()
        if rem:
            sealed.append(rem)
        block = {v:j for j,r in enumerate(sealed) for v in r}
        assert len(block)==sum(map(len,sealed))==len(coords)
        assert all(i in W or block[2*i]==block[2*i+1] for i in ordinary)
        for z,leaf in zip(accounts,(1,Fraction(s*s,64*u*u))):
            assert threshold*z["A"]<=z["F"]
            assert z["Rcost"]<=threshold*(z["J"]+z["A"])
            assert limit*z["J"]<=leaf*M+z["Rcost"]
            assert (limit-threshold)*z["J"] <= leaf*M+z["F"]
            lhs = d*(z["J"]+z["A"])+z["Rcost"]+z["F"]
            rhs = (d+threshold)*(F(leaf*M+z["F"],limit-threshold)+F(z["F"],threshold))+z["F"]
            assert lhs <= rhs
        hits.update(W)
    assert min(totals[key] for key in ("J","R","A","empty"))>0
    for i in ordinary:
        assert hits[i]<=sum(count for (e,a),count in events.items() if e==i)
    assert any(length[i]*64*a<=s*s for i,a in events)  # triggered short term
    assert hits[length.index(1)] > 0
    print("geometry trials",trials,"stops/receivers/empty",dict(totals),
          "short edge ever cut",hits[length.index(1)]>0)


def square_sum_test():
    # Exhaust every 5-level sequence in a discretized envelope y_a<=h_a.
    for D in (2,3,4):
        h = [2**(D*j) for j in reversed(range(5))]
        for factors in product(range(5),repeat=5):
            y = [a*b for a,b in zip(h,factors)]  # h scaled by 4
            assert (2**D-1)*sum(y)**2 <= (2*2**D)*sum(4*a*b for a,b in zip(h,y))
    print("dyadic cross-term envelopes checked",3*5**5)


def address_test():
    rng = Random(814)
    # Exercise the prefix-replacement assignment on lists with shared keys.
    for h,a in ((1,48),(2,16),(3,8),(4,5)):
        alphabet = list(range(a+1,2*a+1))
        addresses = list(product(alphabet, repeat=h))
        objs = []
        for rep in range(3):
            rng.shuffle(addresses)
            objs.extend([addresses[i:i+4] for i in range(0,len(addresses),4)])
        bound = 3
        loads = []
        for j in range(h):
            counts = Counter()
            actual = Counter()
            nex = []
            for group in objs:
                keys = [word[:j]+word[j+1:] for word in group]
                pick = min(alphabet,key=lambda v:max(counts[key,v] for key in keys))
                assert all(counts[key,pick]<8*bound for key in keys)
                for key in keys:
                    counts[key,pick] += 1
                updated = [word[:j]+(pick,)+word[j+1:] for word in group]
                actual.update(updated)
                nex.append(updated)
            loads.append(max(actual.values()))
            assert loads[-1]<=8*bound+4
            bound = loads[-1]
            objs = nex
        assert all(len(set(g))==1 for g in objs)
        print("D",h+2,"prefix loads",loads)


def patch_test():
    # Integer target-space vertices. Check nondegenerate pieces and
    # reconstruction of a full address from constant target coordinates.
    def add(p,q):
        return tuple(x+y for x,y in zip(p,q))
    def diff(p,q):
        return tuple(x-y for x,y in zip(p,q))
    def dot(p,q):
        return sum(x*y for x,y in zip(p,q))
    def tri(p,q,r,reads):
        u,v = diff(q,p),diff(r,p)
        assert dot(u,u)*dot(v,v)-dot(u,v)**2>=a**4
        for axes,values in reads:
            assert any(p[i]==q[i]==r[i] and p[i] in values for i in axes)
    def axis(i,v):
        return tuple(v if j==i else 0 for j in range(3))
    def corner(p,q,r):
        mid = add(add(p,q),r)
        for f,g,h in ((p,q,r),(q,r,p),(r,p,q)):
            allowed = [(range(3),set(p+q+r)-{0})]
            tri(f,add(f,g),mid,allowed)
            tri(f,mid,add(f,h),allowed)
    def bend(u,v,w):
        return [(u,0),(u,w),(0,w),(v,w),(v,0)]
    a = 4
    alphabet = list(range(a+1,2*a+1))
    cnt = Counter()
    # Same address coordinate, all possible bottom, top and buffer values.
    for u,v,t in product(alphabet,repeat=3):
        for w in (u,v):
            axes = [0,1,0,2,0,1,0,2]
            cycle = [axis(j,k) for j,k in zip(axes,(u,w,v,t,t,t,t,t))]
            outline = []
            for i,p in enumerate(cycle):
                outline.extend([p,add(p,cycle[(i+1)%8])])
            def path(f,g,buf,idx):
                return [add(axis(0,x),axis(idx,y)) for x,y in bend(f,g,buf)]
            expected = (path(u,v,w,1)[:-1]+path(v,t,t,2)[:-1]+
                        path(t,t,t,1)[:-1]+path(t,u,t,2)[:-1])
            assert outline==expected
            for i in range(0,8,2):
                p,q,r = cycle[i-1],cycle[i],cycle[i+1]
                corner(p,q,r)
                corner(p,axis(0,t),r)
            cnt["same"] += 1
    for u,v,p,q in product(alphabet,repeat=4):
        for w in (u,v):
            x,y = bend(u,v,w),bend(p,q,q)
            reads = [((0,1),(u,v)),((2,3),(p,q))]
            for i,j in product(range(4),repeat=2):
                tri(x[i]+y[j],x[i+1]+y[j],x[i]+y[j+1],reads)
                tri(x[i+1]+y[j+1],x[i+1]+y[j],x[i]+y[j+1],reads)
            cnt["different"] += 1
    for u in alphabet:
        O,P,Q,R,T = (u,0,0),(u,u,0),(0,u,0),(u,u,a),(u,0,a)
        for p,q,r in ((P,Q,R),(O,P,R),(O,R,T)):
            tri(p,q,r,[((0,1),(u,))])
        cnt["cap"] += 1
    assert cnt == {"same": 128, "different": 512, "cap": 4}
    print("local layout templates",dict(cnt))


# Hardware and resource comparisons

def instruments_and_clocks():
    # Pauli X,Z,Y eigenbras, unnormalized. A is Z,X,Z respectively.
    for bras, A in [(((1, 1), (1, -1)), (1, 0, 0, -1)),
                    (((1, 0), (0, 1)), (0, 1, 1, 0)),
                    (((1, -1j), (1, 1j)), (1, 0, 0, -1))]:
        for i, (x, y) in enumerate(bras):
            a, b, c, d = A
            flip = (x*a+y*c, x*b+y*d)
            assert flip == bras[1-i]
            P = [v.conjugate()*w for v in (x, y) for w in (x, y)]
            APA = [sum(A[2*j+u]*P[2*u+v]*A[2*v+k] for u, v in product(range(2), repeat=2))
                   for j, k in product(range(2), repeat=2)]
            assert APA == [v.conjugate()*w for v in bras[1-i] for w in bras[1-i]]
        norm = sum(x.conjugate()*x for x in bras[0])
        assert [sum(row[i].conjugate()*row[j] for row in bras)
                for i, j in product(range(2), repeat=2)] == [norm, 0, 0, norm]
    for h in (4, 6, 10):
        for reset in (False, True):
            work, buf = [(1, 1)]*h, [(1, 1)]*h  # 1 = unknown factor
            for t in range(1, 2*h+1):
                work[0] = (1, 0)
                for j in range(h):
                    u = (j+1) % h
                    work[j], buf[u] = buf[u], work[j]
                work, buf = buf, work
                if reset:
                    buf = [(0, 0)]*h
                assert sum(map(sum, work+buf)) == h+max(h-t, 0)+2*h*(not reset)
    for rounds in ((1,), (2, 1, 4), (3, 1, 1, 5)):
        q, P = len(rounds), sum(rounds)
        for j, mu in product(range(q), range(1, 19)):
            a, b = divmod(mu, q)
            depth = sum(rounds[(j-i) % q] for i in range(mu))
            assert depth == a*P+sum(rounds[(j-i) % q] for i in range(b))
            assert (ceil(F(mu, q))-1)*P < depth <= ceil(F(mu, q))*P


def capacity():
    # Exhaust the scalar replacement problem, including zero gain and overload.
    count = 0
    for D, q, r, B in product((2, 3, 4), (1, 4, 7), (1, 2, 4), (2, 3, 4, 8)):
        if B < r:
            continue
        # r,B here are (D-1)st roots of lengths. Set s = 4**(D-1).
        def w(x):
            return min(F(1), F(x, 4)**D)

        base, gain = q*w(r), w(B)-w(r)
        for j in range(0, 4*q+2):
            need = F(j, 4)
            exact = next((i for i in range(q+1) if base+i*gain >= need), None)
            pred = None if need > q*w(B) else (
                0 if need <= base else ceil((need-base)/gain))
            assert pred == exact
            count += 1
    return count


def bicycle(L):
    mask = (1 << L)-1
    def shift(x, t):
        return ((x << t) | (x >> (L-t))) & mask
    kernel = [x for x in range(1 << L) if not (x ^ shift(x, 1) ^ shift(x, 2))]
    assert len(kernel) == 4 and {bin(x).count("1") for x in kernel[1:]} == {2*L//3}
    n = L*L
    def line(i, j, dx, dy):
        return sum(1 << (((i+t*dx) % L)*L+(j+t*dy) % L) for t in range(3))
    hx, hz = [], []
    for i, j in product(range(L), repeat=2):
        hx.append(line(i, j, 1, 0) | (line(i, j, 0, 1) << n))
        hz.append(line(i, j, 0, -1) | (line(i, j, -1, 0) << n))
    assert all(bin(x & z).count("1") % 2 == 0 for x in hx for z in hz)
    assert 2*n-rank(hx)-rank(hz) == 8
    for checks, trivial, stride in ((hx, hz, L), (hz, hx, 1)):
        # Test a minimum logical and exhaust lighter supports at L = 3, 6.
        logical = sum(1 << (i*stride) for i in range(L) if i % 3 != 2)
        assert all(bin(x & logical).count("1") % 2 == 0 for x in checks)
        old_rank = rank(trivial)
        assert rank(trivial+[logical]) == old_rank+1
        if L <= 6:
            columns = [sum(((x >> j) & 1) << i for i, x in enumerate(checks))
                       for j in range(2*n)]
            for w in range(1, 2*L//3):
                for supp in combinations(range(2*n), w):
                    syn = 0
                    for j in supp:
                        syn ^= columns[j]
                    if not syn:
                        assert rank(trivial+[sum(1 << j for j in supp)]) == old_rank
    folded = list(range(0, L, 2))+list(range(1, L, 2))[::-1]
    assert max(abs(x-y) for x, y in zip(folded, folded[1:]+folded[:1])) <= 2


def scales(D):
    p, g = F(D, D-1), F(1, D-1)
    # Each quantity below is an exponent of the size parameter.
    cases = [(1, 1, 1, p), (1, F(1, 2), F(1, 2), 1+g/2),
             (0, F(1, 2), F(2-D, 2), p/2), (F(3, 4), F(1, 3),
              F(1, 3)-F(D-1, 4), F(3, 4)+g/3)]
    for k, d, E, numer in cases:
        K = max(k, d)
        assert (K+d*g-1)/p == F(E, D)
        for t, B in product((0, F(1, 8), F(2, 3)), repeat=2):
            s = F(d-t, D)
            assert K-t+p*max(0, s-B) == max(K-t, numer-p*(t+B))
            if D == 2:
                assert K-t+max(0, d-t-2*B) == max(K-t, numer-p*(t+B))
            for ref in (d, 1):
                ref_m, our_m = k+F(ref, D)-t, K+d*g-p*t
                assert our_m-ref_m == K-k+(d-D*t)*g/D+F(d-ref, D)
                dt = F(K-1, p)+F(d, D)-(k-1+F(ref, D))
                assert dt == (K-k)/p+F(1-k, D)+F(d-ref, D)
    for a, t, B in product((0, 1, 3), repeat=3):  # matching family
        N = (D-1)*a+D*(t+B)
        m = D*(a+t+B)
        assert N+p*F(N-t, D)-p*B == m+t
        assert N+g*N == m+p*(t+B)
        assert p*(F(N-t, D)-B) == a+t
    for alpha in (F(1), p, F(D), p+1):
        beta = min(alpha, p)
        t = beta/(D+beta)
        assert t-beta*(1-t)/D == 0
        if alpha == 1:
            assert t == F(1, D+1)
        if alpha == D:
            assert t == F(1, D) and (alpha == p) == (D == 2)
        if alpha == p:
            assert 1/(1+alpha/D) == F(D, D+alpha)
        for J, u in product(range(7), (1, D-1, 2*(D-1))):
            # u means log2(s/r). Compare each term's rational base-2 exponent.
            actual = [-i*alpha+min(0, p*(i-u)) for i in range(J+1)]
            split = [(p-alpha)*i-p*u for i in range(min(J, u)+1)]
            split += [-i*alpha for i in range(u+1, J+1)]
            assert actual == split and max(actual) <= -u*beta
            if J >= u:
                assert max(actual) == -u*beta
    # Thickness: m(Tr)^p h^(1/(D-1)) at the threshold h.
    for K, m, d, tr in [(2, 3, 7, 1), (3, 3, 5, 2)]:
        h = d-D*tr+(D-1)*(K-m)
        assert m+tr*p+h*g == K+d*g


def witness(D, base):
    # L is a (D-1)st power, so every truncated contribution is rational.
    L = base**(D-1)
    s = L**(4*D)
    N, R, H = s**D, s//L, s*L**2
    m, side = N*L**(4*D), s*L**4
    assert side**D == m and all(side % (2*x) == 0 for x in (R, H))
    assert max(N*L, N//L) <= m//4 and N % L == 0
    assert N**D == m**(D-1)*(L**4)**D
    assert N**(D+1) == m**(D-1)*(L**(2*D+2))**(2*D)
    assert R == L**(2*D+2)*L**(2*D-3) and 1 < R < s < H
    q = F(0)
    for x, count, root in [(1, m, base**(4*D)), (R, N*L, base), (H, N//L, 1)]:
        assert x*root**(D-1) == max(s, x)
        q += F(count, N*root**D)
    assert q == F(1, base**(4*D))+F(1, base)+F(1, L)
    assert q <= F(3, base)
    grid = D*(side-1)*side**(D-1)
    assert grid < D*m
    connected = q+F(grid, N*base**(4*D*D))
    assert connected < q+F(D, base**(4*D)) < 1
    for z in (1, 2, 3, 5):
        assert F(N*L*R**z+N//L*H**z, N*s**z) == F(1, L**(z-1))+L**(2*z-1)
        total = m+N*L*R**z+N//L*H**z
        per_site = 1+L**(4*D*(z-1))*(F(1, L**(z-1))+L**(2*z-1))
        assert F(total, m) == per_site
        assert F(total, m+N*L+N//L) == per_site/(
            1+F(1, L**(4*D-1))+F(1, L**(4*D+1)))
    z = F(2, 3)  # intersection of decreasing and increasing exponents
    assert 1-z == 2*z-1 == F(1, 3)
    assert F(1, 2*D)*F(D, D-1)-F(1, D-1) == -F(1, 2*(D-1))
    assert N*s == m and N**D == m**(D-1)*L**(4*D)  # local depth comparison
    assert F(4*D*D, D-1)-4*D == F(4*D, D-1)
    return q


def branch_checks():
    # Postselect Z=-1 on qubit 0. Encoding in its +1 sector has zero overlap.
    plus, minus = [apply(((4, s),), I4) for s in (0, 1)]
    assert rank4(minus) == 2 and rank4(apply(((4, 1),), plus)) == 0
    # In a three-cut identity window e has a trivial last slice.
    g = basis(edgegens("I") + [p << 4 for p in edgegens("I")])
    b, center = slab_center(g, 3)
    e, lift = 1, 0x111
    assert not center and not mod(lift, b) and mod(e, g) == mod(lift, g) != 0
    assert e >> 8 == 0 and lift >> 8 == 1
    # Fresh |0>, followed by a destructive Z readout. Five gauge
    # generators on the middle cut and its neighboring one-wire cuts.
    # Order the four one-qubit slots as input, middle data, fresh, output.
    def swap_xz(v):
        return ((v & 85) << 1) | ((v & 170) >> 1)
    gauges = [5, 10, 32, 68, 136]
    trajectories = list(null(8, map(swap_xz, gauges)))
    rad = meet(8, gauges, trajectories)
    assert len(trajectories)-len(rad) == 2
    assert {v >> 6 for v in span(trajectories)} == set(range(4))
    for v, w in product(span(trajectories), repeat=2):
        assert parity(swap_xz(v) & w) == parity((swap_xz(v) & w) >> 6)
    print("protected reachability, last-slice representative and variable width passed")


def two_sample_checks():
    # Five-qubit code. Omit the complement of up to two positions.
    full = 31
    sets = [full ^ i for i in range(32) if wt(i) <= 2]
    def marginals(samples):
        return [F(sum((a >> j) & 1 for a in samples), len(samples)) for j in range(5)]
    def dot(p, q):
        return sum(a*b for a, b in zip(p, q))
    for first, second in ((sets, sets), (sets[:7], sets[7:]), ([30], [29])):
        p, q = map(marginals, (first, second))
        overlap = F(sum(wt(x & y) for x, y in product(first, second)), len(first)*len(second))
        assert 1 <= overlap == dot(p, q)
        assert overlap**2 <= dot(p, p)*dot(q, q)
        if first == second:
            assert overlap == dot(p, p)
    assert overlap == 3 and dot(p, p) == 4
    # Exhaust the closed-neighborhood identity
    # by enumerating every L contained in its closed neighborhood on 4 bits.
    trials = 0
    for L, hood, w1, w2 in product(range(16), repeat=4):
        if L & ~hood:
            continue
        U = 15 & ~(w1 | L)
        V = L | (15 & ~(w2 | hood))
        assert 15 & ~(U | V) == ((hood & ~L & w1) | (w1 & w2 & ~hood))
        trials += 1
    print("i.i.d. and unequal marginals passed, closed-neighborhood identities", trials)


def clock_and_ceiling():
    inf = float("inf")
    cases = 0
    for cycle in ((1,), (1, 3), (2, 1, 4), (3, 1, 1, 5)):
        q, P = len(cycle), sum(cycle)
        history = (cycle*20)[:20]
        for j in range(21):
            for mu in list(range(1, j+1)) + [inf]:
                fastest = min((sum(history[j-i:j]) for i in range(1, j+1) if i >= mu),
                              default=inf)
                whole = min((sum(history[j-i:j]) for i in range(q, j+1, q) if i >= mu),
                            default=inf)
                if mu == inf:
                    assert fastest == whole == inf
                else:
                    a, b = divmod(mu, q)
                    assert fastest == a*P+sum(history[j-b:j])
                    count = ceil(F(mu, q))
                    assert whole == (P*count if count*q <= j else inf)
                    if q == 2 and j == mu == 1:
                        assert fastest == 1 and whole == inf
                cases += 1
    # D=2, alpha=3, s^2=m, J=m. The rounded layers above the
    # nominal cutoff contribute at least m-log2(s) saturated slots.
    for t in range(2, 6):
        m = 4**t
        raw = rounded = correction = 0
        for i in range(m+1):
            cap = F(m, 8**i)
            w = min(1, F(4**i, m))
            raw += cap*w
            rounded += ceil(cap)*w
            correction += w
        assert raw < 2 and m-t <= rounded <= raw+correction
    print("startup and infinite suffix cases", cases, "rounded stacked tails through J =", m)


def accounting_checks():
    # A single four-site ordinary check can be counted at many receivers.
    # Realize a chain of 40 receivers by attaching one stopped child
    # at each level. This tests the account identities abstractly.
    eps_d, alpha_d = 8, 128
    issued, consumed, live = {}, set(), {}
    for i in range(40):
        # The sibling's separate long-endpoint balance is closed first.
        sibling = ("leaf", i)
        issued[sibling] = alpha_d+1
        consumed.add(sibling)
        key = ("receiver", i)
        issued[key] = live[key] = 4
        if sum(live.values()) > alpha_d:
            assert not (consumed & live.keys())
            consumed.update(live)
            live.clear()
    assert len(issued) == 80 and len(consumed) == 73 and sum(live.values()) == 28
    assert max(v for (name, _), v in issued.items() if name == "receiver") < eps_d
    for D in range(2, 10):
        b = 2**D
        alpha, eps = F(1, 8*b), F(1, 32*b*b)
        assert F(1, 4)+b*alpha+eps < 1 and alpha >= 2*eps
        for a, r in product((1, 2, 8, 64), (1, 3, 9)):
            N, n, d = a**(D-2)*r**D, (a*r)**D, a**(D-1)*r**D
            assert n == N*a*a and d == N*a
            assert F(r**D, d) == F(d, n)**(D-1)
            assert F(r**D, d)**2 == F(N, n)**(D-1)
    print("repeated check, distinct account consumption and static exponents passed")


def truncation_checks():
    """Three representations of the same truncated cost, on finite lists."""
    total = 0
    # Lengths are (D-1)st powers. All moment calculations stay rational.
    for D, j in product(range(2, 10), (1, 2)):
        for roots in combinations(range(1, 9), 4):
            z = j*D
            lengths = roots + (roots[0],)
            weights = [F(x, 5)**z for x in lengths]
            cost = sum(min(1, q) for q in weights)
            optimum = min(sum(1 if b else q for b, q in zip(choice, weights))
                          for choice in product((0, 1), repeat=len(weights)))
            grid = sorted({0, 5} | {x for x in lengths if x < 5})
            integral = sum((F(y, 5)**z - F(x, 5)**z)*sum(t > x for t in lengths)
                           for x, y in zip(grid, grid[1:]))
            assert optimum == cost == integral
            total += 1
    print("truncated sums, sublist minima and integrated tails", total)


def exception_removal_witness_test():
    """Verify the §6.1 eq. (8) separation witness and explicit integer layout."""
    ratios = []
    for u in (2, 3, 4):
        t = u**4
        n, d, k, s = t**8, t**4, t**2, t**2
        r_med, r_long = u**3, t**2
        assert r_long == s
        w_unit = min(F(1), F(1, s)**2)
        w_med = min(F(1), F(r_med, s)**2)
        w_long = min(F(1), F(r_long, s)**2)
        q1 = n * w_unit + (t**5) * w_med + (t**3) * w_long
        q2 = n * w_unit**2 + (t**5) * w_med**2 + (t**3) * w_long**2
        assert q1 == t**4 + t**3 + u**10 >= d
        assert q2 == t**3 + 2 > k
        r_star = u**2  # t^(1/2)
        assert F(r_star, s)**2 == F(1, t**3)
        assert F(1, t**3)**2 == F(k, n) > F(d, n)**2
        assert r_med > r_star and t**5 + t**3 > max(k, d)
        L_size = 2 * t**3
        assert L_size < F(d, 4)
        theta = w_med
        assert n * theta**2 == t**3 > k
        q2_F = n * w_unit**2 + (t**5) * w_med**2
        assert q2_F == 2
        ratios.append(str(F(L_size * q2_F, k**2)))
    # Explicit disjoint integer horizontal-matching layout at u=2 (t=16).
    t, side, r_med, r_long = 16, 16**4, 8, 256
    for R in (r_med, r_long):
        assert t**3 % R == 0 and 2 * t**3 <= side
        pts = set()
        count = 0
        for j in range(t**3 // R):
            for i in range(R):
                a, b = 2 * R * j + i, 2 * R * j + i + R
                assert 0 <= a < b < side and b - a == R
                assert a not in pts and b not in pts
                pts.add(a)
                pts.add(b)
                count += 1
        assert count == t**3 and len(pts) == 2 * t**3
    assert t**2 < side
    assert ratios == ["1/4", "4/81", "1/64"]
    print("exception-removal witness (8) verified, |L|Q2(F)/k^2 ratios", ratios)


def dcut_equals_dslab_test():
    """Verify K[e] ~= P(ell)K <=> e + iota_h(ell) in G and d_cut = d_slab
    for all 35 odd T=1 branches (padded to h=2), all 835 T=2 branches ({e:K[e]~=K}=G),
    and 6 variable-width odd T=3 circuits (padded to h=4).
    """
    # Part A: all 71 two-qubit single-layer primitives (odd T=1, padded to h=2).
    layers = list(CLIFF) + [((v, s),) for v in range(1, 16) for s in range(2)]
    layers += [((v, s), (u, t)) for v, u, s, t in product((1, 4, 5), (2, 8, 10), range(2), range(2))]
    checked_odd1 = 0
    for lay in layers:
        K = apply(lay, I4)
        rk = rank4(K)
        if rk <= 1:
            continue
        k = rk.bit_length() - 1
        g = basis(edgegens(lay) + [v << 4 for v in edgegens("I")])
        b, s = slab_center(g, 3)
        assert len(b) - len(s) == 2 * k
        stab = basis(p for p in range(16) if canonical(left(p, K)) == canonical(K))
        stab_span = set(span(stab))
        logical = {p for p in span(null(4, map(dual, stab))) if mod(p, stab)}
        orbit = {canonical(left(p, K)): p for p in range(16)}
        gs = set(span(g))
        lifts = {mod(v, g) for v in span(b) if mod(v, g)}
        s_perp_minus_g = {c ^ a for c in lifts for a in gs}
        # Exact bidirectional criterion on all 4096 padded 3-slice patterns and all 16 output labels.
        found_log = set()
        found_id = set()
        for e0 in range(16):
            r0 = right(e0, K)
            for e1 in range(16):
                mid = left(e1, r0)
                p = orbit.get(canonical(mid))
                for e2 in range(16):
                    e = e0 | (e1 << 4) | (e2 << 8)
                    valid_ells = {e2 ^ p ^ st for st in stab_span} if p is not None else set()
                    for ell in range(16):
                        assert (mod(e ^ (ell << 8), g) == 0) == (ell in valid_ells)
                    if 0 in valid_ells:
                        found_id.add(e)
                    if p is not None and (e2 ^ p) in logical:
                        found_log.add(e)
        assert found_id == gs and found_log == s_perp_minus_g
        d_slab = min(wt((e | (e >> 2)) & 0x333) for e in s_perp_minus_g)
        # Original 2-cut distance (odd T=1 without padding).
        orig_w = []
        for e0 in range(16):
            r0 = right(e0, K)
            p = orbit.get(canonical(r0))
            if p is not None:
                for e1 in range(16):
                    if (e1 ^ p) in logical:
                        orig_w.append(wt(((e0 | (e0 >> 2)) & 3)) + wt(((e1 | (e1 >> 2)) & 3)))
        assert min(orig_w) == d_slab
        checked_odd1 += 1
    assert checked_odd1 == 35  # 5 Cliffords (k=2) + 30 single-Pauli projections (k=1)

    # Part A2: verify exact {e : K[e] ~= K} == G across all 835 positive-k_W T=2 branches
    # (which by final-cut translation is equivalent to K[e] ~= P(ell)K <=> e + iota_h(ell) in G).
    checked_t2 = 0
    for l1, l2 in product(layers, repeat=2):
        L = apply(l1, I4)
        K = apply(l2, L)
        if rank4(K) <= 1:
            continue
        g = basis(edgegens(l1) + [v << 4 for v in edgegens(l2)])
        gs = set(span(g))
        orbit = {canonical(left(p, K)): p for p in range(16)}
        stab_span = span(basis(p for p in range(16) if canonical(left(p, K)) == canonical(K)))
        found_id = set()
        for m in range(16):
            mid = apply(l2, left(m, L))
            for i in range(16):
                p = orbit.get(canonical(right(i, mid)))
                if p is not None:
                    for st in stab_span:
                        found_id.add(i | (m << 4) | ((p ^ st) << 8))
        assert found_id == gs
        checked_t2 += 1
    assert checked_t2 == 835

    # Part B: variable-width odd T=3 circuits (widths 1->2->2->1, padded to 1->2->2->1->1).
    # Basis ordering matches apply(): 2-qubit index = q0 + 2*q1 (q0 low bit, q1 high bit).
    # Layer 1: prepare fresh |+> on wire 1 (wire 0 idle).
    # Layer 2: mid_op in {(+YY), (-YY), CX, CZ, S1, H0}.
    # Layer 3: destructive <0| on wire 1 (wire 0 idle).
    def matmul(A, B, ra, ca, cb):
        out = [Z] * (ra * cb)
        for i in range(ra):
            for j in range(cb):
                acc = Z
                for k_idx in range(ca):
                    acc = add(acc, mul(A[i * ca + k_idx], B[k_idx * cb + j]))
                out[i * cb + j] = acc
        return tuple(out)

    def p1_mat(p):
        # Single-qubit Pauli p in {0:I, 1:X, 2:Z, 3:Y} (bit 0=X, bit 1=Z).
        if p == 0:
            return (O, Z, Z, O)
        if p == 1:
            return (Z, O, O, Z)
        if p == 2:
            return (O, Z, Z, (-1, 0))
        return (Z, (0, -1), (0, 1), Z)

    def p2_mat(p):
        # Two-qubit Pauli p = x0 + 2*x1 + 4*z0 + 8*z1 -> 4x4 matrix with index = q0 + 2*q1.
        m0 = p1_mat((p & 1) | ((p >> 1) & 2))
        m1 = p1_mat(((p >> 1) & 1) | ((p >> 2) & 2))
        out = []
        for i in range(4):
            for j in range(4):
                out.append(mul(m0[(i & 1) * 2 + (j & 1)], m1[(i >> 1) * 2 + (j >> 1)]))
        return tuple(out)

    # Fresh |+> on wire 1 (q1 high bit): |q0> -> |q0,0> + |q0,1> (indices q0 and q0+2).
    M_prep = (O, Z, Z, O, O, Z, Z, O)
    # Destructive <0| on wire 1 (q1=0 -> indices 0, 1):
    M_meas = (O, Z, Z, Z, Z, O, Z, Z)

    def flip14(v):
        def f1(u):
            return ((u & 1) << 1) | ((u >> 1) & 1)
        return (f1(v & 3) | (dual((v >> 2) & 15) << 2) | (dual((v >> 6) & 15) << 6)
                | (f1((v >> 10) & 3) << 10) | (f1((v >> 12) & 3) << 12))

    def wt14(v):
        return (wt((v | (v >> 1)) & 1)
                + wt(((v >> 2) | (v >> 4)) & 3)
                + wt(((v >> 6) | (v >> 8)) & 3)
                + wt(((v >> 10) | (v >> 11)) & 1)
                + wt(((v >> 12) | (v >> 13)) & 1))

    g_prep = [1 | (1 << 2), 2 | (4 << 2), 2 << 2]
    g_meas = [(1 << 6) | (1 << 10), (4 << 6) | (2 << 10), 8 << 6]
    g_idle1 = [(1 << 10) | (1 << 12), (2 << 10) | (2 << 12)]

    var_checked = 0
    for mid_op in (((15, 0),), ((15, 1),), "CX", "CZ", "H0", "S1"):
        M_mid = apply(mid_op, I4)
        K = matmul(M_meas, matmul(M_mid, M_prep, 4, 4, 2), 2, 4, 2)
        det = add(mul(K[0], K[3]), rot(mul(K[1], K[2]), 2))
        assert det != Z
        g_mid = [((v & 15) << 2) | ((v >> 4) << 6) for v in edgegens(mid_op)]
        g = basis(g_prep + g_mid + g_meas + g_idle1)
        b = list(null(14, map(flip14, g)))
        s = meet(14, g, b)
        assert len(b) - len(s) == 2
        gs = set(span(g))
        lifts = {mod(v, g) for v in span(b) if mod(v, g)}
        s_perp_minus_g = {c ^ a for c in lifts for a in gs}
        orbit = {canonical(matmul(p1_mat(ell), K, 2, 2, 2)): ell for ell in range(4)}
        assert len(orbit) == 4
        found_log = set()
        found_id = set()
        orig_w = []
        M1_all = [matmul(p2_mat(e1), M_prep, 4, 4, 2) for e1 in range(16)]
        M2_all = [matmul(p2_mat(e2), M_mid, 4, 4, 4) for e2 in range(16)]
        for e0 in range(4):
            P0 = p1_mat(e0)
            for e1 in range(16):
                A1 = matmul(M1_all[e1], P0, 4, 2, 2)
                for e2 in range(16):
                    A2 = matmul(M_meas, matmul(M2_all[e2], A1, 4, 4, 2), 2, 4, 2)
                    p = orbit.get(canonical(A2))
                    for e3 in range(4):
                        if p is not None and (e3 ^ p) in (1, 2, 3):
                            orig_w.append(wt14(e0 | (e1 << 2) | (e2 << 6) | (e3 << 10)))
                        for e4 in range(4):
                            e = e0 | (e1 << 2) | (e2 << 6) | (e3 << 10) | (e4 << 12)
                            expected_ell = (e4 ^ e3 ^ p) if p is not None else None
                            for ell in range(4):
                                assert (mod(e ^ (ell << 12), g) == 0) == (ell == expected_ell)
                            if expected_ell == 0:
                                found_id.add(e)
                            elif expected_ell in (1, 2, 3):
                                found_log.add(e)
        assert found_id == gs and found_log == s_perp_minus_g
        d_slab = min(wt14(e) for e in s_perp_minus_g)
        assert min(orig_w) == d_slab == 1
        var_checked += 1
    print(f"exact cut-insertion d_cut=d_slab verified: odd-T1={checked_odd1}, T2-gauge-eq={checked_t2}, var-width odd-T3={var_checked} (incl. +YY/-YY)")


def separator_and_decay_checks():
    """Verify §14.3 strengthened separator exponents & valid-parameter Stage-2/3 overlap graph,
    §13.2 exact finite-sum split across D=2..4 & varying-alpha counterexample, and §7.4 two-branch E[T]/E[d_W].
    """
    # 1. Exact rational §14.3 exponents across D = 2..9.
    for D in range(2, 10):
        c = F(D - 1, D)
        sub_exp = (1 - c) / c
        bgkl_exp = (1 - c * c) / c
        bpt_exp = F(2, D - 1)
        assert sub_exp == F(1, D - 1)
        assert bgkl_exp == F(2 * D - 1, D * (D - 1))
        assert bpt_exp - bgkl_exp == F(1, D * (D - 1))
    # Stage-2/3 constant identities (exact rationals with c=1/2, xi^c in {1/2, 3/4}).
    for w, delta in product((2, 3, 4, 6), (2, 3, 4, 6)):
        for xi_c in (F(1, 2), F(3, 4)):
            eta0 = (1 - xi_c) / (8 * w * delta)
            assert 4 * eta0 * (w - 1) * delta / (1 - xi_c) == F(w - 1, 2 * w) < F(1, 2)
            assert F(1, 2) + w * delta * eta0 / (1 - xi_c) == F(5, 8) < 1
    # Genuine valid-parameter adjacency-graph Stage-2/3 overlap instance:
    # c = 1/4, xi = (7/8)^4 (so xi^c = 7/8), A = 1, w = 2, Delta = 4, d = 4096.
    # Then eta0 = (1 - 7/8)/(8*2*4) = 1/512, A*t0^c = eta0*d = 8, t0 = 8^4 = 4096.
    xi_c, xi = F(7, 8), F(7, 8)**4
    w_g, delta_g, d_g = 2, 4, 4096
    eta0_g = (1 - xi_c) / (8 * w_g * delta_g)
    assert eta0_g == F(1, 512) and eta0_g * d_g == 8
    t0_g = 8**4
    assert t0_g == 4096
    # Build explicit adjacency graph: a 4096-vertex path U0 with every vertex adjacent to a distinct vertex in W1.
    adj = defaultdict(set)
    W1 = {("w1", i) for i in range(t0_g)}
    U0 = {("u", i) for i in range(t0_g)}
    for i in range(t0_g):
        u, wv = ("u", i), ("w1", i)
        adj[u].add(wv)
        adj[wv].add(u)
        if i + 1 < t0_g:
            u2 = ("u", i + 1)
            adj[u].add(u2)
            adj[u2].add(u)
    assert max(len(nb) for nb in adj.values()) <= (w_g - 1) * delta_g
    # Compute exterior boundary directly from graph adjacency.
    B0 = {v for v in U0 if adj[v] & W1}
    assert len(B0) == 4096 > d_g // 2
    S_U0 = {("u", 2048)}  # valid xi-balanced separator of size 1 <= A*|U0|^c = 8
    assert len(S_U0) <= 8 and (B0 & S_U0)  # nonempty overlap B_i cap S_{U_i}
    ch1 = {("u", i) for i in range(2048)}
    ch2 = {("u", i) for i in range(2049, t0_g)}
    assert len(ch1) <= xi * len(U0) and len(ch2) <= xi * len(U0)
    assert not any(adj[u] & ch2 for u in ch1)  # separated components
    W_all = W1 | S_U0
    # Recompute B_ext from adjacency for both children against W_all: both <= d/2 = 2048 (good!).
    B_ch1 = {v for v in ch1 if adj[v] & W_all}
    B_ch2 = {v for v in ch2 if adj[v] & W_all}
    assert len(B_ch1) == 2048 <= d_g // 2 and len(B_ch2) == 2047 <= d_g // 2
    nbr_union = set().union(*(adj[x] for x in W_all))
    assert B0 <= nbr_union and len(B0) <= len(nbr_union) <= (w_g - 1) * delta_g * len(W_all)
    assert len(S_U0) <= len(W1) and len(W_all) <= 2 * len(W1)
    # Stage-3 recursive contact cover on ch1: bisect down to singletons, verifying |I_R| <= 5d/8 = 2560 < d.
    def check_stage3(lo, hi, anc_seps):
        if hi - lo <= 1:
            return
        mid = (lo + hi) // 2
        S_R = {("u", mid)}
        T_R = anc_seps | S_R
        R = {("u", i) for i in range(lo, hi)}
        T_nbrs = set().union(*(adj[x] for x in T_R))
        I_R = S_R | (R & (B_ch1 | T_nbrs))
        assert len(I_R) <= F(5, 8) * d_g < d_g
        check_stage3(lo, mid, T_R)
        check_stage3(mid + 1, hi, T_R)
    check_stage3(0, 2048, set())

    # 2. §13.2 exact finite-sum split on RHS of (29) across D=2,3,4 (exact rationals via step = 2^(D-1)).
    for D in (2, 3, 4):
        step = 2**(D - 1)  # so step^p = 2^D is an exact integer!
        for alpha_num in (1, 2, 3, 4):  # decay step^(-alpha) = 2^(-alpha_num)
            for u_exp in (1, 2, 3):
                u_pow = step**u_exp  # u = step^u_exp, so u^p = 2^(D * u_exp)
                for J in (0, 2, 4, 6):
                    j = min(J, u_exp)
                    lhs = sum(F(1, 2**(alpha_num * i)) * min(F(1), F(2**(D * i), 2**(D * u_exp)))
                              for i in range(J + 1))
                    rhs = F(1, 2**(D * u_exp)) * sum(F(2**(D * i), 2**(alpha_num * i)) for i in range(j + 1))
                    rhs += sum(F(1, 2**(alpha_num * i)) for i in range(j + 1, J + 1))
                    assert lhs == rhs
    # Explicit varying-alpha counterexample (D=2, p=2, u=2^J, m=4^J, b_0=3m, b_i=m/(2*4^i) for 1<=i<J):
    # satisfies b_i <= C_b m 2^(-alpha i) with C_b=3, alpha=2+1/J (since 3*2^(-i/J) >= 3/2 > 1/2),
    # yet normalized cost u^(-2)*(3 + (J-1)/2) grows linearly in J relative to u^(-2).
    for J in (4, 8, 16, 32):
        u = 2**J
        m_ex = 4**J
        cost_over_m = F(3, u**2) + sum(F(1, 2 * 4**i) * F(4**i, u**2) for i in range(1, J))
        assert cost_over_m == F(6 + J - 1, 2 * u**2)
        assert cost_over_m * (u**2) == F(J + 5, 2) > F(J, 2)
        assert m_ex == u**2

    # 3. §7.4 two-branch E[T] and E[d_W] counterexample across D = 2..5 and growing scales.
    for D in range(2, 6):
        prev_df_ratio = 0
        prev_dw_ratio = 0
        for k_exp in (2, 4, 6):
            side = 1 << k_exp  # N^(1/D) = 2^k_exp
            N = side**D
            q = k_exp
            beta = F(1, 1 << q)
            assert beta == F(1, side)
            T_short, T_long = 2, 2 + 2 * side
            E_T = (1 - beta) * T_short + beta * T_long
            assert E_T == 4 and E_T >= beta * T_long
            # With k = d_F = N, m = N + q: d_F violation grows as N^(1/(D-1)), E[d_W] violation grows as N^(1/D).
            E_dW = (1 - beta) * 1 + beta * N
            assert E_dW > F(N, 2 * side)
            # Compare integer (D-1)th powers to avoid floats: (k/m)^(D-1) * d_F / E_T^D vs (k/m)^(D-1) * E_dW / E_T^D.
            df_ratio = F(N, N + q)**(D - 1) * F(N, E_T**D)
            dw_ratio = F(N, N + q)**(D - 1) * F(E_dW, E_T**D)
            assert df_ratio > prev_df_ratio and dw_ratio > prev_dw_ratio
            prev_df_ratio, prev_dw_ratio = df_ratio, dw_ratio
        assert prev_df_ratio > 100 and prev_dw_ratio > 1
    print("strengthened separator (14.3), finite-sum/varying-alpha (13.2) and two-branch E[T]/E[d_W] (7.4) passed")


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are active")
    branch_checks()
    coloring_test()
    two_sample_checks()
    clock_and_ceiling()
    accounting_checks()
    truncation_checks()
    odd_check()
    joint_check()
    bell_check()
    buffer_check()
    conveyor()
    global_test()
    union_check()
    witnesses()
    wall_test()
    five_qubit_test()
    subdivision_test()
    collateral_cut_test()
    ledger_test()
    square_sum_test()
    address_test()
    patch_test()
    instruments_and_clocks()
    cases = capacity()
    assert cases == 1620
    print("Readout, buffer, clock checks passed. Capacity cases", cases)
    for size in (3, 6, 9, 12):
        bicycle(size)
    print("BB ranks, logicals, small support enumeration and folding passed")
    for dim in range(2, 10):
        scales(dim)
        ratios = [witness(dim, x) for x in (4, 8, 16, 32)]
        assert 1 > ratios[0] > ratios[1] > ratios[2] > ratios[3] > 0
        if dim <= 4:
            print("D =", dim, "Q/K at L = 8^(D-1)", ratios[1])
    print("Verified 32 layouts with and without the grid in D = 2 through 9")
    print("All scaling, packing and separation checks passed")
    exception_removal_witness_test()
    dcut_equals_dslab_test()
    separator_and_decay_checks()

    print("PASS")


if __name__ == "__main__":
    main()
