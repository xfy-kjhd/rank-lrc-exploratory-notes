"""Build binary club representatives. Check point sets and projected equivalence.
Bit j represents the coefficient of X^j. Inputs are small on purpose.
"""
import json
from math import gcd
from pathlib import Path


def construct(n, poly, e, branch):
    """branch 0 has d=e, branch 1 has d=e-1. Yields all unit shifts."""
    assert n % e == 0 and branch in (0, 1) and e-branch >= 3
    N = 1 << n
    d = e-branch
    def mul(a, b):
        z = 0
        while b:
            if b & 1:
                z ^= a
            b >>= 1
            a <<= 1
            if a & N:
                a ^= poly
        return z

    def power(a, k):
        z = 1
        while k:
            if k & 1:
                z = mul(z, a)
            a = mul(a, a)
            k >>= 1
        return z

    def trace(a):
        z = 0
        for j in range(n//e):
            z ^= a
            a = power(a, 1 << e)
        return z

    E = [x for x in range(N) if power(x, 1 << e) == x]
    assert len(E) == 1 << e
    elements = {x: [] for x in E}
    for y in range(N):
        elements[trace(y)].append(y)
    assert all(len(v) == 1 << (n-e) for v in elements.values())
    inv = {x: power(x, N-2) for x in E if x}
    assert all(mul(x, inv[x]) == 1 for x in inv)

    def binary_basis(vectors):
        basis = []
        span = {0}
        for vector in vectors:
            if vector not in span:
                basis.append(vector)
                span.update([z ^ vector for z in span])
        assert span == set(vectors)
        return [[v >> n, v & (N-1)] for v in basis]

    for s in range(1, e):
        if gcd(e, s) != 1:
            continue
        B = [(x, power(x, 1 << s)) for x in E]
        if branch:
            B = [(x ^ y, x) for x, y in B]
        S = sorted((x << n) | y for x, t in B for y in elements[t])
        basis = binary_basis(S)
        assert len(basis) == n
        slopes = [mul(v & (N-1), inv[v >> n]) for v in S if v >> n]
        assert len(slopes) == len(set(slopes)) == N - (1 << (n-d))
        missing = set(range(N))-set(slopes)
        assert missing == set(elements[0]+(elements[1] if branch else []))
        yield s, basis, B, E, mul, missing


def audit(n, poly, e, branch):
    records = list(construct(n, poly, e, branch))
    E, mul, missing = records[0][3:]
    graph = {s: set(B) for s, _, B, *_ in records}
    equivalences = []
    # Each graph is itself Frobenius-stable. For the projected spaces, the
    # image of one nonvertical vector determines the shear for fixed a,b.
    for s, src in graph.items():
        x, y = min(v for v in src if v[0])
        proj = {p for p, _ in src}
        vert = {q for p, q in src if not p}
        first = [a for a in E if a and {mul(a, p) for p in proj} == proj]
        second = [a for a in E if a and {mul(a, p) for p in vert} == vert]
        for t, target in graph.items():
            found = None
            for a in first:
                goals = {q for p, q in target if p == mul(a, x)}
                by_value = {mul(c, x): c for c in E}
                for b in second:
                    for v in sorted(goals):
                        c = by_value[v ^ mul(b, y)]
                        if all((mul(a, p), mul(b, q) ^ mul(c, p)) in target for p, q in src):
                            found = [a, b, c]
                            break
                    if found:
                        break
                if found:
                    break
            assert bool(found) == (s == t or (branch and s+t == e))
            if found:
                equivalences.append([s, t, *found])
    return dict(n=n, d=e-branch, e=e, poly=poly, missing=len(missing),
                representatives={s: basis for s, basis, *_ in records},
                triangular_equivalences=equivalences)


if __name__ == '__main__':
    cases = [(6,0x43,3,0),(8,0x11d,4,0),(8,0x11d,4,1),
             (10,0x409,5,0),(10,0x409,5,1),
             (12,0x1053,3,0),(12,0x1053,4,1),(12,0x1053,4,0),
             (12,0x1053,6,0),(12,0x1053,6,1)]
    rows = [audit(*case) for case in cases]
    print([(r['n'], r['d'], r['e'], len(r['representatives'])) for r in rows])
    Path('data/normal_forms.json').write_text(json.dumps(rows, indent=1))
