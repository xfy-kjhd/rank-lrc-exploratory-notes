"""Check the binary obstruction independently by enumerating ratio-compatible spaces.
Integers encode polynomials, low bit first. A certificate lists nonzero product labels
whose parity equations xor to 0=1. No assumption about the form of the left row is used.
"""
from collections import Counter, defaultdict
from pathlib import Path
import json


def check(R, poly, degree=None):
    n = degree if degree else 3*R
    N = 1 << n

    def raw(a, b):
        c = 0
        while b:
            if b & 1:
                c ^= a
            a <<= 1
            if a >= N:
                a ^= poly
            b >>= 1
        return c

    # A full cycle also checks that the quotient is a field.
    for t in range(2, N):
        E = [1]
        for j in range(1, N-1):
            a = raw(E[-1], t)
            if a == 1:
                break
            E.append(a)
        if len(set(E)) == N-1 and raw(E[-1], t) == 1 and 0 not in E:
            break
    else:
        raise ValueError('missing generator')
    L = {v: i for i, v in enumerate(E)}
    E = E+E

    def mul(a, b):
        return E[L[a]+L[b]] if a and b else 0

    def div(a, b):
        return E[L[a]+N-1-L[b]] if a else 0

    D = E[:N-1:(N-1)//((1 << R)-1)] if R else []

    def norm(V):
        return min(tuple(sorted(div(x, y) for x in V)) for y in V)

    def trace(x):
        a = x
        for _ in range(n-1):
            a = x ^ mul(a, a)
        assert a in (0, 1)
        return a

    T = [trace(x) for x in range(N)]

    def dual(V):
        return [i for i in range(1, N) if all(not T[mul(i, x)] for x in V)]

    def candidates(U):
        # At the length threshold V=P^perp and U have identical ratio counts.
        # Normalize 1 in V, so V* is contained in H. Extend by the least
        # as-yet missing vector in the target V, which gives a unique path.
        H = {div(i, j) for i in U for j in U}

        def rec(S):
            if len(S) == len(U)+1:
                yield norm(S-{0})
                return
            for a in sorted(H-S):
                if a <= max(S):
                    continue
                X = {a ^ s for s in S}
                if min(X) < a or not X <= H:
                    continue
                if not all(div(x, y) in H for x in X for y in S | X if y):
                    continue
                yield from rec(S | X)

        return sorted(set(rec({0, 1})))

    def coords(P):
        c = {0: 0}
        for i in P:
            if i not in c:
                k = len(c)
                c.update({i ^ x: y | k for x, y in c.items()})
        assert set(c) == set(P) | {0}
        return c

    def certify(P, Q, alpha=None):
        a, b = coords(P), coords(Q)
        width = (len(b)-1).bit_length()
        blocks = {y: [b[y] << (i*width) for i in range(width)] for y in Q}
        bits = {x: [i for i in range(width) if a[x] >> i & 1] for x in P}
        rows, times = defaultdict(int), Counter()
        known = Counter()
        for x in P:
            for y in Q:
                z = mul(x, y)
                rows[z] ^= sum(blocks[y][i] for i in bits[x])
                times[z] += 1
                if alpha is not None:
                    known[z] += T[mul(y, mul(alpha, mul(x, x)))]
        equations = {z: (rows[z] << 1) | (((t+1)//2) & 1) for z, t in times.items()}
        if alpha is not None:
            assert all((known[z] & 1) == (f & 1) for z, f in equations.items())
        pivots = {}
        for z, f in equations.items():
            labels = {z}
            while f:
                i = f.bit_length()-1
                if i == 0:
                    total = 0
                    for label in labels:
                        total ^= equations[label]
                    assert total == 1
                    return sorted(labels)
                if i not in pivots:
                    pivots[i] = (f, labels)
                    break
                g, ids = pivots[i]
                f ^= g
                labels ^= ids
        return []

    if degree and R == 0:
        def direct_search(P, Q):
            """Try linear maps P -> K/U by disjoint slope cosets only.
            No product-parity, proportionality, or descent assumption.
            """
            U = dual(Q)+[0]
            reps = {}
            for x in range(N):
                if x not in reps:
                    for u in U:
                        reps[x ^ u] = x
            choices = sorted(set(reps.values()))
            # Pick basis starting with the two points having the largest
            # effective group of residual slope translations on row two.
            a = min(P)
            def shifts(x):
                return {reps[div(mul(u, x), a)] for u in U}
            b = max(P, key=lambda x: len(shifts(x)))
            residual = shifts(b)
            opt2 = [y for y in choices if y == min(reps[y ^ t] for t in residual)]
            basis = []
            points = [0]
            for y in [a, b]+list(P):
                if y not in points:
                    basis.append(y)
                    points += [z ^ y for z in points]
            assert set(points) == set(P) | {0}
            masks = []
            for x in points[1:]:
                masks.append({y: sum(1 << div(y ^ u, x) for u in U)
                              for y in choices})
            nodes = 0
            images = [0]*len(points)

            def extend(depth, occupied):
                nonlocal nodes
                if depth == len(basis):
                    assert occupied.bit_count() == N-len(U)
                    return [images[1 << i] for i in range(depth)]
                step = 1 << depth
                options = ([0] if depth == 0 else opt2 if depth == 1 else choices)
                for y in options:
                    nodes += 1
                    used = occupied
                    for j in range(step):
                        h = reps[images[j] ^ y]
                        mask = masks[step+j-1][h]
                        if used & mask:
                            break
                        images[step+j] = h
                        used |= mask
                    else:
                        found = extend(depth+1, used)
                        if found is not None:
                            return found
                return None
            witness = extend(0, 0)
            if witness is not None:
                slopes = {div(z ^ u, x) for x, z in zip(points[1:], images[1:]) for u in U}
                assert len(slopes) == N-len(U)
                return nodes, dict(basis=basis, images=witness, U=sorted(U), slopes=len(slopes))
            return nodes, None

        # Independent of the projection-rigidity and descent theorems.
        # Enumerate smaller sides up to scaling, separating by full ratio
        # counts. Passing the parity check is only a necessary condition.
        def through_one(S, target):
            if len(S) == target:
                yield norm(S-{0})
                return
            for a in range(1 << max(S).bit_length(), N):
                X = {a ^ s for s in S}
                if min(X) == a:
                    yield from through_one(S | X, target)

        cache = {}
        out = []
        for d in range(3, n-1):
            r = min(n-d, d)
            if r not in cache:
                groups = defaultdict(list)
                spaces = set(through_one({0, 1}, 1 << r))
                for S in sorted(spaces):
                    counts = Counter(div(x, y) for x in S for y in S)
                    groups[tuple(sorted(counts.items()))].append(S)
                cache[r] = groups
            groups = cache[r]
            keep = []
            total = 0
            direct = []
            nodes = 0
            for group in groups.values():
                sides = [dual(S) if r != d else S for S in group]
                for j, P in enumerate(sides):
                    for Q in sides[j:]:
                        total += 1
                        count, witness = direct_search(P, Q)
                        nodes += count
                        if witness is not None:
                            direct.append(witness)
                        labels = certify(P, Q)
                        assert not (labels and witness is not None)
                        if not labels:
                            keep.append(dict(P=norm(P), Q=norm(Q)))
            predicted = (n % d == 0 or n % (d+1) == 0)
            assert predicted == bool(direct)
            out.append(dict(n=n, d=d, classes=sum(map(len, groups.values())),
                            ratio_pairs=total, consistent=len(keep),
                            unequal=sum(a['P'] != a['Q'] for a in keep),
                            predicted=predicted, survivors=keep, nodes=nodes,
                            direct_solutions=direct))
        return out

    if degree:
        # For two-dimensional U,V with the same ratios, V is a scalar
        # multiple of U: any nontrivial ratio already gives a basis.
        # Check every such U up to scalars and field automorphisms.
        classes = set()
        for x in range(2, N):
            orbit = []
            for _ in range(n):
                orbit.append(norm([1, x, x ^ 1]))
                x = mul(x, x)
            classes.add(min(orbit))
        exclusions = []
        for U in sorted(classes):
            P = dual(U)
            labels = certify(P, P)
            assert labels
            exclusions.append(dict(U=U, labels=labels))
        return dict(n=n, poly=poly, classes=len(classes), exclusions=exclusions)

    orbit = set()
    audit = []
    for delta in range(1, N):
        if delta in D or delta in orbit:
            continue
        U = norm([x ^ mul(delta, mul(x, x)) for x in D])
        z = delta
        start = len(orbit)
        for _ in range(n):
            orbit.update(mul(x, z) for x in D)
            z = mul(z, z)
        Vs = candidates(U)
        assert U in Vs
        witnesses = []
        for V in Vs:
            witness = certify(dual(V), dual(U))
            assert witness
            witnesses.append(dict(V=V, labels=witness))
        audit.append(dict(delta=delta, orbit=len(orbit)-start, U=U, exclusions=witnesses))
    assert orbit == set(range(1, N))-set(D)

    control = None
    if n == 12:
        # A genuine six-club in a degree-two extension of GF(64).
        H = E[:N-1:(N-1)//63]
        alpha = next(i for i in range(1, N) if i not in H)
        slopes = {div(mul(alpha, mul(x, x)) ^ u, x) for x in H for u in H+[0]}
        assert len(slopes) == 4032 and set(range(N))-slopes == set(H) | {0}
        assert set(dual(H)) == set(H)
        assert not certify(H, H, alpha)
        # The second branch of the descent theorem uses d+1=6.
        # The trace of alpha is nonzero, which is enough after a scaling.
        columns = [(mul(x, x) ^ x, mul(alpha, x) ^ u)
                   for x in H+[0] for u in H+[0]]
        P = sorted({x for x, _ in columns if x})
        vertical = {y for x, y in columns if not x and y}
        slopes2 = {div(y, x) for x, y in columns if x}
        assert len(set(columns)) == 4096 and len(vertical) == 127
        assert len(slopes2) == 3968 and 0 not in slopes2
        assert norm(dual(vertical)) == norm(P)
        assert not certify(P, P)
        control = dict(alpha=alpha, slopes=len(slopes), missing=64, consistent=True,
                       trace_kernel_branch=dict(d=5, slopes=len(slopes2), missing=128))
    return dict(R=R, poly=poly, classes=len(audit), covered=len(orbit),
                candidates=sum(len(a['exclusions']) for a in audit),
                rows=audit, positive_control=control)


if __name__ == '__main__':
    results = [check(3, 0x211), check(4, 0x1053)]
    print([(r['R'], r['classes'], r['covered'], r['candidates']) for r in results])
    Path('data/incidence.json').write_text(json.dumps(results, indent=1))
    planes = [check(None, p, n) for n, p in
              [(5, 0x25), (6, 0x43), (7, 0x83), (8, 0x11d), (9, 0x211)]]
    print([(r['n'], r['classes']) for r in planes])
    Path('data/twoclubs.json').write_text(json.dumps(planes, indent=1))
    rows = [row for n, p in [(5, 0x25), (6, 0x43), (7, 0x83), (8, 0x11d)]
            for row in check(0, p, n)]
    print([(r['n'],r['d'],r['nodes'],len(r['direct_solutions'])) for r in rows])
    Path('data/clubscan.json').write_text(json.dumps(rows, indent=1))
