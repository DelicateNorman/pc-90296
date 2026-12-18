"""Integer checks for the appendix and direct finite diagnostics for Sections 2-4."""
from itertools import product
from math import sqrt
from cmath import sqrt as csqrt
from random import Random


def transp(a):
    return [list(row) for row in zip(*a)]


def multiply(a, b):
    cols = transp(b)
    return [[sum(s * t for s, t in zip(row, col)) for col in cols] for row in a]


def target(n):
    return [[n * int(i == j) for i in range(n)] for j in range(n)]


def letters():
    vecs = list(product((0, 1), repeat=4))
    mats = []
    for k, spec in enumerate(((8, 4, 2, 1), (3, 7, 12, 13), (11, 7, 14, 13))):
        def q(v):
            a, b, c, d = v
            return (0, b + a*b + b*d + c*d, a*b + a*c + b*d + c*d)[k]

        def sign(x, y):
            v = sum(t << j for j, t in enumerate(reversed(y)))
            power = q(x) + q(y) + sum(i*(m & v).bit_count() for i, m in zip(x, spec))
            return (-1)**power

        mat = [[sign(x, y) for y in vecs] for x in vecs]
        assert transp(mat) == mat and multiply(mat, mat) == target(16)
        mats.append(mat)
    e, f, g = mats
    for z in (f, g):
        assert multiply(e, z) == multiply(z, e)
    assert multiply(f, g) == [[-t for t in row] for row in multiply(g, f)]
    print("appendix: all integer products of E, F, G pass")


def intervals(v):
    """Build just the length-2v coefficient rows, without large tensor products."""
    n = 2*v
    x = (v-1)//2
    rows = [[int(i == j) for i in range(n)] for j in (0, v)]
    start = 1
    for bit in range(x.bit_length()):
        if not (x >> bit) & 1:
            continue
        u, w = [1], [1]
        for _ in range(bit):
            u, w = u+w, u+[-t for t in w]
        a, b = [0]*n, [0]*n
        for i, (s, t) in enumerate(zip(u, w), start):
            a[i], a[-i] = s, t
            b[v+i], b[v-i] = s, -t
        rows.extend((a, b))
        start += len(u)
    assert start == x+1
    sym, skew = [], []
    for r in rows:
        for sign, dst in ((1, sym), (-1, skew)):
            parts = [z+sign*r[-i] for i, z in enumerate(r)]
            assert all(z % 2 == 0 for z in parts)
            if any(parts):
                dst.append([z//2 for z in parts])
    all_parts = sym+skew
    assert all(sum(map(abs, col)) == 1 for col in zip(*all_parts))
    for shift in range(n):
        ac = sum(z*r[i-shift] for r in all_parts for i, z in enumerate(r))
        assert ac == n*int(shift == 0)
    p, b = len(sym), len(skew)
    h = p+b-2
    assert b and h <= 4*x.bit_count()
    words = ["G"*i+"F"+"E"*(p-i-2) for i in range(p-1)] + ["G"*(p-1)]
    more = ["G"*i+"F"+"E"*(b-i-2) for i in range(b-1)] + ["G"*(b-1)]
    labels = [w+"E"*(b-1) for w in words] + ["E"*(p-1)+w for w in more]
    for i, s in enumerate(labels):
        for j, t in enumerate(labels):
            anti = sum({x, y} == {"F", "G"} for x, y in zip(s, t))
            assert anti == int(i != j and (i < p) == (j < p))


def walsh(n):
    return [[(-1)**((i & j).bit_count()) for j in range(n)] for i in range(n)]


def skew_h(n):
    if n == 1:
        return [[1]]
    a = skew_h(n//2)
    b = transp(a)
    return [row+row for row in a] + [[-x for x in row]+row for row in b]


def profiles(d, skew):
    """Use a rationalized branch of the quadratic for g^2, not root finding."""
    if skew:
        a = sqrt(d+1-1/(d+1))
        c = sqrt(d/(d+1))
        g = sqrt(1/(d+1))
        w = skew_h(d+1)
        return [[a*(i == j)+c*(w[i][j]-(i == j))+1j*g
                 for j in range(1, d+1)] for i in range(1, d+1)]
    g = 1/sqrt(3*d-1+sqrt((3*d-1)**2-(d+1)*(d-3)))
    a, c = sqrt(d+g*g)-g, sqrt(1-g*g)
    assert abs(2*a*g+d*g*g-c*c) < 1.e-13
    w = walsh(d+1)
    return [[c*w[i][j]+1j*(g+a*(i == j)) for j in range(1, d+1)]
            for i in range(1, d+1)]


def residual(rows, diag):
    return max(abs(sum(a*b.conjugate() for a, b in zip(s, t))-diag*(i == j))
               for i, s in enumerate(rows) for j, t in enumerate(rows))


def check(d, skew):
    m = (d+1)//2
    h = walsh(m)
    assert multiply(h, transp(h)) == target(m)
    v = profiles(d, skew)
    assert residual(v, 2*d) < 1.e-11
    order = list(range(d))
    rng = Random(500+d)
    rng.shuffle(order)
    matrices = []
    for j in range(d):
        i = order[j]
        edges = [(order[(j+s) % d], order[(j-s) % d]) for s in range(1, m)]
        rng.shuffle(edges)
        z = [t/sqrt(d+1) for t in v[i]]
        for t in range(m):
            a = [[0j]*d for _ in range(d)]
            for k, c in enumerate(z):
                a[k][k] = c
            for row, (l, k) in enumerate(edges, 1):
                w = csqrt(-z[l]/z[k].conjugate())
                a[l][k] = a[k][l] = h[row][t]*sqrt(d/(d+1))*w
            assert a == transp(a)
            matrices.append(a)
    unit = max(residual(a, 1) for a in matrices)
    gram = residual([[z for row in a for z in row] for a in matrices], d)

    choi = [[0j]*(d*d) for _ in range(d*d)]
    for a in matrices:
        supp = [(i+d*j, z) for i, row in enumerate(a) for j, z in enumerate(row) if z]
        for i, z in supp:
            for j, w in supp:
                choi[i][j] += z*w.conjugate()
    err = max(abs(u/(m*d)-((i == j)+(i % d*d+i//d == j))/(d+1))
              for i, row in enumerate(choi) for j, u in enumerate(row))
    assert len(matrices) == d*m and max(unit, gram, err) < 1.e-11
    print(d, "skew" if skew else "sym", len(matrices),
          *(format(z, ".2e") for z in (unit, gram, err)))


if __name__ == "__main__":
    letters()
    for v in range(3, 64, 2):
        intervals(v)
    print("support, autocorrelations, commutation: odd v from 3 through 63 pass")
    print("d type branches max-entry-errors: unitary Gram Choi")
    for d in (3, 7, 15):
        for skew in (False, True):
            check(d, skew)
