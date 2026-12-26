"""Check local supports and incident exceptions. Python 3.10+, standard library."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product

F = frozenset

# Character = three blocks and an unordered pair of singleton labels.
# Use half units. A degree-zero carrier cannot give a weak obstruction.
@lru_cache(maxsize=60000)
def blocks(i, j):
    adj = [set() for _ in range(6)]
    for a, b in product(range(3), repeat=2):
        if i[a] & j[b]:
            adj[a].add(3+b)
            adj[3+b].add(a)
    comp = []
    for a in range(6):
        seen = {a}
        for _ in range(5):
            seen = seen.union(*(adj[x] for x in seen))
        if sum(len(adj[x]) for x in seen) > 2*(len(seen)-1):
            return None
        comp.append(seen)
    out = []
    for side, (x, y) in enumerate(((i, j), (j, i))):
        for gap in x[3]:
            for c in range(3):
                if gap not in y[c]:
                    continue
                u = c + 3*(1-side)
                hits = []
                for a in range(3):
                    v = a + 3*side
                    if v in adj[u]:
                        continue
                    if v in comp[u]:
                        hits.append((a, 2))
                    elif adj[u] and any(x[a] <= B for B in y[:3]):
                        hits.append((a, 1))
                if len(hits) > 1:
                    return None
                if hits:
                    out.append((side, gap, *hits[0]))
    return tuple(out)


def price(i, j):
    v = blocks(i, j)
    return -1 if v is None else sum(w for _, _, _, w in v)


def classify(i, j):
    if i[3] not in j[:3]:
        return None
    c = price(i, j)
    if c == 0 and j[3] in i[:3]:
        return 'D'
    if c == 1:
        return 'H'
    mono = sum(any(A <= B for B in j[:3]) for A in i[:3])
    if mono == 2 and any(j[3] < A for A in i[:3]):
        return {0: 'S', 2: 'F'}.get(c)
    return None


def supports():
    """Cell multiplicities never affect the tests, so use two labels per edge."""
    hist = Counter()
    for r, s in product(((0, 0), (0, 1)), repeat=2):
        for mask in range(512):
            I, J = [set() for _ in range(3)], [set() for _ in range(3)]
            for k in range(9):
                if mask & (1 << k):
                    I[k//3].update((2*k, 2*k+1))
                    J[k%3].update((2*k, 2*k+1))
            for k in range(2):
                I[r[k]].add(18+k)
                J[s[k]].add(20+k)
            if min(map(len, I+J)) < 2:
                continue
            i = (*map(F, I), F((20, 21)))
            j = (*map(F, J), F((18, 19)))
            c = price(i, j)
            if c < 0 or c >= 2:
                continue
            if i[3] in j[:3] or j[3] in i[:3]:
                a, b = (i, j) if i[3] in j[:3] else (j, i)
                t = classify(a, b)
                assert t in ('D', 'S', 'H')
                assert any(A <= B for A in a[:3] for B in b[:3])
                if t == 'D':
                    assert classify(b, a) == 'D'
                    assert any(B <= A for A in a[:3] for B in b[:3])
                if t == 'S':
                    C = next(A for A in a[:3] if b[3] < A)
                    U, V = [A for A in a[:3] if A != C]
                    assert all(any(A <= B for B in b[:3]) for A in (U, V))
                    assert all(B & C for B in b[:3] if B != a[3]) or any(
                        U | V <= B for B in b[:3])
                if t == 'H':
                    assert any(len(U & b[3]) == len(V & b[3]) == 1 and
                               {U-b[3], (V-b[3]) | W, a[3]} == set(b[:3])
                               for U, V, W in permutations(a[:3]))
            elif r == s == (0, 0):
                assert all(A <= j[0] for A in i[1:3])
                assert all(B <= i[0] for B in j[1:3])
                t = 'tip'
            else:
                assert r == s == (0, 1)
                assert mask == sum(1 << k for k in (2, 5, 6, 7))
                t = 'reciprocal'
            assert c == int(t == 'H')
            hist[t] += 1
    print("cheap supports", sorted(hist.items()))

def variants(i):
    """Generate D,H,S plus the auxiliary F from the support description."""
    out = {}

    def put(q, r, z, types):
        if min(len(q), len(r)) < 2:
            return
        if min(q) > min(r):
            q, r = r, q
        j = (i[3], q, r, z)
        t = classify(i, j)
        if t in types:
            out[j] = t

    for a, b, c in permutations(i[:3]):
        for u in combinations(a, 2):
            z = F(u)
            if a == z:
                for k in range(len(b)-1):
                    for piece in combinations(b, k):
                        w = F(piece)
                        put(c|w, b-w, z, ('D',))
            else:
                rem = a-z
                for k in range(len(rem)+1):
                    for piece in combinations(rem, k):
                        w = F(piece)
                        put(b|w, c|(rem-w), z, ('S', 'F'))
                        put(b|c|w, rem-w, z, ('S', 'F'))
        for x, y in product(a, b):
            z = F((x,y))
            put((a-z)|c, b-z, z, ('H',))
    return out


def possible(i, partners):
    """Necessary conditions only. Include the source in the slot tests."""
    used = {}
    for a, b in combinations((i,)+partners, 2):
        hits = blocks(a, b)
        if hits is None:
            return False
        for side, gap, target, cost in hits:
            key = ((a,b)[side], gap)
            prior = used.setdefault(key, {})
            if target in prior or sum(prior.values()) + cost > 2:
                return False
            prior[target] = cost
    # Every component lies off the path between the two gaps.
    comp = [F([a]) for a in F.union(*i[:3])]
    for d in partners:
        for A in d[1:3]:
            merged = F.union(*(c for c in comp if c & A))
            comp = [c for c in comp if not c & A] + [merged]
    return any(not any(A <= c for c in comp) for A in i[:3])


def canonical(i, d):
    # Sort labels within each source block in partner-state order.
    for A in i[:3]:
        names = [next(k for k, B in enumerate(d) if x in B) for x in sorted(A)]
        if names != sorted(names):
            return False
    return True


def audit(n):
    hist = Counter()
    for a in range(2,n):
        for b in range(a,n):
            if n-2-a-b < b:
                continue
            i = (F(range(a)), F(range(a,a+b)), F(range(a+b,n-2)), F((n-2,n-1)))
            types = variants(i)
            for d, t in types.items():
                if not canonical(i,d):
                    continue
                rest = [e for e in types if types[e] in ('D','H') and
                        e != d and possible(i,(d,e))]
                if t == 'S':
                    for e in rest:
                        cost = price(d,e)
                        common = len(d[3] & e[3])
                        hist['S'+types[e], cost, common] += 1
                        assert set(d[:3]) & set(e[:3]) == {i[3]}
                        if common or cost >= 4:
                            assert common <= 1 and cost >= (2 if common else 4)
                            continue
                        assert cost == 2 and types[e] == 'D'
                        assert classify(d,e) == 'F'
                for e, f in combinations(rest, 2):
                    if not possible(i, (d,e,f)):
                        continue
                    assert t == types[e] == types[f] == 'D'
                    assert d[3] == e[3] == f[3]
                    hist['DDD',0,2] += 1
            blocks.cache_clear()
    print('partner rows', n, sorted(hist.items()))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable Python assertions.')
    supports()
    audit(13)
    audit(14)
