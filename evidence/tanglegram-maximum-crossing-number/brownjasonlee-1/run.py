# Tanglegrams at 224 leaves. Python 3.12, standard library, exact integers and fractions.
# Provenance, supporting arguments and limits of the assertions are in README.md.
import json
from collections import Counter
from fractions import Fraction
from functools import cache, lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import comb, gcd

if not __debug__:
    raise RuntimeError("Verification requires enabled assertions")


ROWS = (
    "012..34.56...789..ab.cd....",
    [
        "3a.0c.67...1b.48..2d.59....",
        "5b.0d.37...1a.49..2c.68....",
        "4c.0a.58...1d.67..2b.39....",
        "6d.0b.49...1c.58..2a.37....",
        "4a.1d.57...0c.38..2b.69....",
        "6b.2c.47...0d.39..1a.58....",
        "3d.1a.68...0b.57..2c.49....",
        "5c.1b.38...0a.69..2d.47....",
        "4a.1c.69...0b.38..2d.57....",
        "5b.1c.49...0a.68..2d.37....",
        "3d.1b.69...0c.48..2a.57....",
        "6d.2a.48...0c.59..1b.37....",
        "4b.2d.58...09.3a..17.6c....",
        "6b.28.3c...09.5a..17.4d....",
        "3d.29.5a...08.4c..17.6b....",
        "5c.29.3a...08.6d..17.4b....",
    ],
)
COLS = (
    "01.23..45.67...89.ab..cd.ef....",
    [
        "08.4c..2e.6a...19.7d..3f.5b....",
        "0b.4c..3f.78...1a.6d..2e.59....",
        "08.5e..3d.6b...19.7f..2c.4a....",
        "0b.4f..2d.69...1a.7e..3c.58....",
        "09.4d..3e.7a...18.6c..2f.5b....",
        "0b.5c..2e.79...1a.6d..3f.48....",
        "09.5f..3c.6a...18.7e..2d.4b....",
        "1a.4e..2c.68...0b.7f..3d.59....",
        "18.4c..3f.7b...09.6d..2e.5a....",
        "1b.5d..3e.68...0a.7c..2f.49....",
        "19.4f..2d.6b...08.7e..3c.5a....",
        "1a.4e..3d.79...0b.6f..2c.58....",
        "19.5c..2e.7b...0a.6d..3f.48....",
        "19.6f..3c.5a...0b.4e..2d.78....",
    ],
)


PAIRED = (
    "01.23.45...67.89..ab.cd....",
    [
        "c64..a2.80...d5.71..b93....",
        "c0.8.a5.63...d1.74..b2.9...",
        "c73..a1.84...d62..b5.90....",
        "c1.8.a2.75...d4.63..b90....",
        "c3.61..a94...d70..b2.85....",
        "c2.95..a61...d0.84..b3.7...",
        "c4.7.a0.92...d3.65..b81....",
        "c3.90..a5.7..d4.8.b2.61....",
        "c60..b4.82...d1.73..a95....",
        "c3.85..b0.6..d71..a4.92....",
        "c3.8.b1.74...d5.90..a2.6...",
        "c5.8.b1.72...d4.90..a63....",
        "c3.9.b1.64...d5.7.a2.80....",
        "c1.62..b5.9..d4.83..a70....",
        "c2.9.b0.74...d1.65..a3.8...",
        "c75..b3.90...d2.81..a64....",
    ],
)


# 1. Exact minimization for the explicit witness.


def parse(code, n):
    stack = []
    for c in code:
        if c == ".":
            t = stack.pop()
            stack.append((stack.pop(), t))
        else:
            stack.append(int(c, 16))
    (t,) = stack
    assert sorted(flat(t)) == list(range(n))
    return t


def flat(t):
    return [t] if isinstance(t, int) else flat(t[0]) + flat(t[1])


def substitute(t, labels):
    return labels[t] if isinstance(t, int) else tuple(substitute(c, labels) for c in t)


def newick(t):
    return (
        str(t) if isinstance(t, int) else "(" + newick(t[0]) + "," + newick(t[1]) + ")"
    )


def layouts(t):
    if isinstance(t, int):
        yield [t]
    else:
        for a, b in product(layouts(t[0]), layouts(t[1])):
            yield a + b
            yield b + a


def cuts(t):
    if not isinstance(t, int):
        a, b = t
        yield flat(a), flat(b)
        yield from cuts(a)
        yield from cuts(b)


def axis(top, grafts):
    """Minimize split costs over all top orders and recover attaining graft orders."""
    n = len(flat(top))
    # Repeated splits have the same cost, regardless of the rest of the graft.
    groups = [cuts(g) for g in grafts]
    indices = {}
    for pairs in groups:
        for a, b in pairs:
            q = tuple(i * n + j for i in a for j in b)
            indices[q] = indices.get(q, 0) + 1
    splits = list(indices.items())
    optimum = 10**10
    count = 0
    for order in layouts(top):
        count += 1
        k = [0] * n
        for j, i in enumerate(order):
            k[i] = j
        bits = [x > y for x in k for y in k]
        total = 0
        for q, mul in splits:
            cost = sum(map(bits.__getitem__, q))
            total += mul * min(cost, len(q) - cost)
        if total < optimum:
            optimum, best = total, order
    assert count == 2 ** (n - 1)

    def orient(t):
        if isinstance(t, int):
            return [t]
        a, b = map(orient, t)
        return (
            a + b
            if sum(pos[i] > pos[j] for i in a for j in b) * 2 <= len(a) * len(b)
            else b + a
        )

    pos = [best.index(i) for i in range(n)]
    sign = len(grafts) * comb(n, 2) - 2 * optimum
    print("top size, layouts, minimum, max signed score:", n, count, optimum, sign)
    return optimum, best, [orient(t) for t in grafts], sign


def grid():
    p, q = 14, 16
    R, C = parse(ROWS[0], p), parse(COLS[0], q)
    rows = [parse(g, q) for g in COLS[1]]
    cols = [parse(g, p) for g in ROWS[1]]
    assert len(rows) == p and len(cols) == q
    L = substitute(
        R, [substitute(t, [i * q + j for j in range(q)]) for i, t in enumerate(rows)]
    )
    H = substitute(
        C, [substitute(t, [i * q + j for i in range(p)]) for j, t in enumerate(cols)]
    )
    d, r, v, m = axis(R, cols)
    e, c, u, s = axis(C, rows)
    score = d + e + comb(p, 2) * comb(q, 2)
    assert 2 * score == comb(p * q, 2) - m - s
    left = [i * q + j for i in r for j in u[i]]
    right = [i * q + j for j in c for i in v[j]]
    for tree, layout in ((L, left), (H, right)):
        assert sorted(flat(tree)) == sorted(layout) == list(range(p * q))
        print(newick(tree) + ";")
        print("attaining order", *layout)
        rank = {x: i for i, x in enumerate(layout)}
        for a, b in cuts(tree):
            assert max(map(rank.get, a)) < min(map(rank.get, b)) or max(
                map(rank.get, b)
            ) < min(map(rank.get, a))
    print("matching by identical labels")
    assert score == sum(
        rank[x] > rank[y] for i, x in enumerate(left) for y in left[i + 1 :]
    )
    return score


# 2. Bounds for the 16-label axis.
def pc(x):
    return bin(x).count("1")


def walsh():
    for n, d, wanted in [(8, 2, 80), (4, 2, 8), (4, 4, -8)]:
        nu = sum(
            abs(n - 2 * pc(a)) * (-1) ** pc(a & ((1 << d) - 1)) for a in range(1 << n)
        )
        assert nu == wanted
    assert sum(abs(8 - 2 * pc(a)) for a in range(256)) == 560


def board14(g):
    """First g rows in the larger parity class. Row masks mark negatives."""
    count = [0] * 9
    masks = {
        w: [sum(1 << j for j in z) for z in combinations(range(14), w)] for w in (7, 8)
    }

    def extend(rows, cells):
        depth = len(rows)
        missing = 8 - depth
        means = [
            sum(comb(missing, j) * abs(8 - 2 * (i + j)) for j in range(missing + 1))
            for i in range(depth + 1)
        ]
        for x in range(1, 1 << depth, 2):
            if sum(pc(m) * means[pc(x ^ v)] for v, m in cells) > 32 << missing:
                return
        count[depth] += 1
        if depth == 8:
            raise ValueError(("surviving board", rows))
        distances = [8 if depth < g or j >= g else 7 for j in range(depth)]
        minimum = rows[-1] if depth != g else 0
        for new in masks[distances[0]]:
            if new <= minimum:
                continue
            if any(pc(new ^ rows[j]) != distances[j] for j in range(1, depth)):
                continue
            refined = []
            for prefix, cell in cells:
                ones, zeros = cell & new, cell & ~new
                if ones and zeros and ones.bit_length() > (zeros & -zeros).bit_length():
                    break
                if ones:
                    refined.append((prefix + (1 << depth), ones))
                if zeros:
                    refined.append((prefix, zeros))
            else:
                extend(rows + (new,), refined)

    extend((0,), [(0, (1 << 14) - 1)])
    print("board14", g, count[1:])


memo = lru_cache(None)


@memo
def mean(weights):
    masses = Counter({0: 1})
    for w in weights:
        out = Counter()
        for s, n in masses.items():
            out[s + w] += n
            out[s - w] += n
        masses = out
    return Fraction(sum(abs(s) * n for s, n in masses.items()), 1 << len(weights))


def universal():
    F = [0, 0]
    for n in range(2, 17):
        options = [
            F[a] + F[n - a] + mean((1,) * (n - gcd(a, n - a)))
            for a in range(1, n // 2 + 1)
        ]
        F.append(min(options))
        if n in (4, 8, 16):
            assert min(options[:-1]) >= F[n] + Fraction(1, 2)
            z = (1,) * (n // 2)
            assert mean(z + (2,)) >= mean(z) + Fraction(1, 2)
    assert F[8] == Fraction(15, 2) and F[16] == Fraction(275, 16)
    print("universal", F[4], F[8], F[16])


# A shape is a tuple. () is empty, (1,) is a leaf, (2,) is an original
# cherry, and unmarked binary nodes are pairs of nonempty shapes.
E, L, C = (), (1,), (2,)


def join(a, b, mark):
    if not a or not b:
        return a or b
    return C if mark else tuple(sorted((a, b), key=repr))


@memo
def splits(T):
    if T == L:
        return {(L, E, 1, 0, (), 0), (E, L, 0, 1, (), 0)}
    X, Y = (L, L) if T == C else T
    records = set()
    for (a, b, i, j, w, h), (c, d, k, l, v, g) in product(splits(X), splits(Y)):
        z = abs(i * l - j * k)
        mark = T == C
        upper = tuple(sorted(w + v + ((z,) if z and not mark else ())))
        records.add(
            (
                join(a, c, mark),
                join(b, d, mark),
                i + k,
                j + l,
                upper,
                h + g + int(mark and z),
            )
        )
    return records


def options(T):
    for a, b, i, j, w, h in splits(T):
        if i * j == 0:
            continue
        U, V = bound(a)
        P, Q = bound(b)
        yield h, U + P + mean(w + (1,) * h), V + Q + mean(w + (1,) * (h % 2))


@memo
def bound(T):
    if T == L:
        return 0, 0
    records = list(options(T))
    return min(u for h, u, v in records), min(v for h, u, v in records)


def exceptional():
    T = C
    for _ in range(3):
        T = T, T
    records = [(u, v) for h, u, v in options(T) if h != 8]
    U, V = map(min, zip(*records))
    print("ordered nontransversal records", len(records), "U", U, "V", V)
    assert U == Fraction(305, 16) and V == 18


def axis16proof():
    universal()
    walsh()
    exceptional()
    for g in range(4, 9):
        board14(g)
    assert 12 * Fraction(275, 16) + 2 * Fraction(305, 16) > 244
    assert 32 + 13 * 15 + 18 > 244
    assert 34 + 212 == 246
    print("B(16,14) lower bound 246")


# 3. Seven-cherry case. PAIRED is an auxiliary example.
@memo
def paired(n):
    if n == 1:
        return {C}
    return {
        join(a, b, False) for k in range(1, n) for a in paired(k) for b in paired(n - k)
    }


def seven_weighted():
    """Test the distribution from #1275 directly by subset minimization."""
    top = ((0, (1, 2)), ((3, 4), (5, 6)))
    field7 = []
    for order in layouts(top):
        if 0 not in order[:3]:
            continue
        rank = list(map(order.index, range(7)))
        field7.append((rank, 5 if order[0] == 0 else 4))
    assert sum(w for r, w in field7) == 144
    val = {}
    for s in range(1, 128):
        if s.bit_count() == 1:
            val[s] = 0
            continue
        best = 10**6
        a = (s - 1) & s
        while a:
            b = s ^ a
            pairs = [
                (i, j) for i in range(7) for j in range(7) if a >> i & 1 and b >> j & 1
            ]
            penalty = sum(
                w * abs(sum(1 if r[i] < r[j] else -1 for i, j in pairs))
                for r, w in field7
            )
            best = min(best, val[a] + val[b] + penalty)
            a = (a - 1) & s
        val[s] = best
    assert val[127] == 1056


def paired_bound():
    """Under a cap of 270 the seven-cherry top has just one possible shape."""
    pair = join(C, C, False)
    t = join(join(C, pair, False), join(pair, pair, False), False)
    opts = paired(7)
    assert len(opts) == 11 and {x for x in opts if bound(x)[0] * 16 <= 270} == {t}
    base = bound(t)[0]
    ordinary = bound(
        join(
            join(L, join(L, L, False), False),
            join(join(L, L, False), join(L, L, False), False),
            False,
        )
    )[0]
    uv = [(u, v) for h, u, v in options(t) if h != 7]
    U, V = map(min, zip(*uv))
    assert (base, ordinary, U, V) == (
        Fraction(267, 16),
        Fraction(29, 4),
        Fraction(297, 16),
        Fraction(37, 2),
    )
    assert base * 14 + 2 * U > 270
    fields = [abs(7 - 2 * x.bit_count()) for x in range(128)]
    assert sum(fields) == 280
    assert sum(w * (-1) ** ((i & 3).bit_count()) for i, w in enumerate(fields)) == 40
    assert 15 * 280 + 40 > 33 * 128
    assert 35 + 30 * ordinary + V > 270
    seven_weighted()
    assert 32 * 1056 > 234 * 144 and 36 + 236 == 272
    print("B(14,16) for seven-cherry tops: 272")


# 4. Bound for all 14-label tops.


P = 8192  # 2^13, sufficient for every mean


@cache
def field(c):
    # Distribution of a sum of independent weighted signs.
    h = {0: 1}
    for a in c:
        g = {}
        for x, n in h.items():
            for y in (x + a, x - a):
                g[y] = g.get(y, 0) + n
        h = g
    return h


@cache
def avg(c, d=0):
    return (P >> len(c)) * sum(abs(x + d) * n for x, n in field(c).items())


# Tree is None (empty), () (leaf), or (mark, left, right).
# At an unmarked fork the orientation sign is independent and uniform.
leaf = ()


def cost_join(a, b, mark=-1):
    if a is None or b is None:
        return b if a is None else a
    if mark < 0 and b < a:
        a, b = b, a
    return mark, a, b


@cache
def size(t):
    return int(t is not None) if not t else size(t[1]) + size(t[2])


@cache
def shapes(n):
    if n == 1:
        return {leaf}
    return {
        cost_join(a, b)
        for i in range(1, n // 2 + 1)
        for a in shapes(i)
        for b in shapes(n - i)
    }


zero = (0, 0, 0, 0)


@cache
def color(t):
    # Each record gives both induced tops, the unmarked coefficients
    # in absolute value and the four marked coefficients with signs.
    if not t:
        return {(leaf, None, (), zero), (None, leaf, (), zero)}
    m, l, r = t
    out = set()
    for a, b, u, v in color(l):
        for c, d, w, x in color(r):
            det = size(a) * size(d) - size(b) * size(c)
            h = u + w + ((abs(det),) if det and m < 0 else ())
            g = tuple(v[j] + x[j] + (det if j == m else 0) for j in range(4))
            out.add((cost_join(a, c, m), cost_join(b, d, m), tuple(sorted(h)), g))
    return out


@cache
def uniform(t):
    if not t:
        return 0
    return min(
        uniform(a) + uniform(b) + avg(h)
        for a, b, h, g in color(t)
        if a is not None and b is not None
    )


@cache
def pieces(t):
    # How the restriction of one color can split at an arbitrary top node.
    if t is None:
        return {(None, None)}
    out = {(t, None), (None, t)}
    if t:
        out |= {(t[1], t[2]), (t[2], t[1])}
    return out


@cache
def interleave(red, blue):
    # Construct the top by superimposing the two specified restricted shapes.
    if red is None or blue is None:
        return {(cost_join(red, blue), ())}
    out = set()
    for a, c in pieces(red):
        for b, d in pieces(blue):
            if a is b is None or c is d is None:
                continue
            k = abs(size(a) * size(d) - size(b) * size(c))
            if k * P > LIMIT:
                continue
            for l, u in interleave(a, b):
                for r, v in interleave(c, d):
                    h = tuple(sorted(u + v + ((k,) if k else ())))
                    if avg(h) <= LIMIT:
                        out.add((cost_join(l, r), h))
    return out


BOUND = 262 * P // 16
LIMIT = BOUND - 13 * P


def force():
    F = [0, 0]
    for n in range(2, 15):
        val = min(
            F[a] + F[n - a] + avg((1,) * (n - gcd(n, a))) for a in range(1, n // 2 + 1)
        )
        if n <= 8:
            val = min(map(uniform, shapes(n)))
        F.append(val)
    print("F/8192", F)
    parts = [
        a
        for a in range(1, 8)
        if F[a] + F[14 - a] + avg((1,) * (14 - gcd(a, 14))) <= BOUND
    ]
    assert parts == [6] and F[6] + F[8] == 13 * P
    pairs = [
        (r, b)
        for r in shapes(6)
        for b in shapes(8)
        if uniform(r) + uniform(b) + avg((1,) * 12) <= BOUND
    ]
    assert len(pairs) == 2
    outcomes = {
        (t, uniform(r) + uniform(b) + avg(h))
        for r, b in pairs
        for t, h in interleave(r, b)
    }
    print("interleavings, costs /8192", len(outcomes), sorted({v for _, v in outcomes}))
    cherry = cost_join(leaf, leaf)
    half = cost_join(cost_join(leaf, cherry), cost_join(cherry, cherry))
    assert {t for t, v in outcomes if v <= BOUND} == {cost_join(half, half)}


W = (122, 91, 91, 187, 91, 65, 0, 91)
Z = (0,) * 8


def price(v):
    return sum(a * b for a, b in zip(W, v))


@cache
def cost_options(t):
    out = set()
    for a, b, h, g in color(t):
        if a is None or b is None or b < a:
            continue
        value = tuple(
            avg(h, abs(sum(-s if m >> j & 1 else s for j, s in enumerate(g))))
            for m in range(8)
        )
        out.add((a, b, value, price(value)))
    return out


@cache
def minimum(t):
    if not t:
        return 0
    return min(minimum(a) + minimum(b) + c for a, b, v, c in cost_options(t))


@cache
def profiles(t, slack):
    if not t:
        return {Z}
    out = set()
    for a, b, v, c in cost_options(t):
        spare = minimum(t) + slack - c - minimum(a) - minimum(b)
        if spare < 0:
            continue
        for x in profiles(a, spare):
            for y in profiles(b, spare - price(x) + minimum(a)):
                out.add(tuple(i + j + k for i, j, k in zip(x, y, v)))
    return out


def marked():
    cherry = cost_join(leaf, leaf)

    def half(i):
        return cost_join(cost_join(leaf, cherry, i), cost_join(cherry, cherry), i + 1)

    t = cost_join(half(0), half(2))
    m = minimum(t)
    slack = 262 * P * sum(W) - 16 * m
    print("minimum, denominator, slack", m, P * sum(W), slack)
    assert m * 36 == 587 * P * sum(W)
    trials = profiles(t, slack)
    base = {x for x in trials if price(x) == m}
    exc = trials - base
    print("base, exceptional", len(base), len(exc))
    assert len(base) == 20 and len(exc) == 152
    assert 3 * min(price(x) - m for x in exc) > slack
    return base, exc, m, slack


def exclude(base, exc, m, slack):
    # One word per vector, 14 bits for each coordinate in sixteenths.
    # Adding 16 vectors leaves the highest bit of each coordinate zero.
    def pack(x):
        assert all(0 <= a < 32 * P and a % (P // 16) == 0 for a in x)
        return sum((a // (P // 16)) << (14 * j) for j, a in enumerate(x))

    B = {pack(x) for x in base}
    extra = [
        {0},
        {pack(x) for x in exc},
        {
            pack(x) + pack(y)
            for x, y in combinations_with_replacement(exc, 2)
            if price(x) + price(y) <= 2 * m + slack
        },
    ]
    assert list(map(len, extra)) == [1, 152, 498]
    guard = sum(8192 << (14 * j) for j in range(8))
    bound = sum((8192 + 262 * 16) << (14 * j) for j in range(8))
    s = {0}
    for k in range(1, 17):
        s = {x + y for x in s for y in B}
        if k >= 14:
            e = extra[16 - k]
            # Componentwise minimum for a cheap first test.
            lo = sum(
                min((x >> (14 * j)) & 8191 for x in e) << (14 * j) for j in range(8)
            )
            good = {x for x in s if (bound - x - lo) & guard == guard}
            print(
                "base count, base sums, extra sums, filtered",
                k,
                len(s),
                len(e),
                len(good),
            )
            assert all((bound - x - y) & guard != guard for x in good for y in e)


if __name__ == "__main__":
    result = grid()
    assert result == 12232
    axis16proof()
    top, gs = PAIRED
    assert axis(parse(top, 14), [parse(t, 14) for t in gs])[3] == 272
    paired_bound()
    force()
    exclude(*marked())
    print("All 14 by 16 grids have minimum at most", (comb(224, 2) - 264 - 246) // 2)
    print(json.dumps({"interval": [str(result), str(result)]}))
