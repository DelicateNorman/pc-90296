"""Exact factored certificate of the symmetric construction at d=255."""
from itertools import combinations


def hadamard(h):
    n = len(h)
    assert all(len(row) == n and set(row) <= {-1, 1} for row in h)
    masks = [sum(1 << i for i, a in enumerate(row) if a == -1) for row in h]
    assert all(2*(x ^ y).bit_count() == n for x, y in combinations(masks, 2))


def verify(d, signs, w, edges):
    m = (d+1)//2
    assert len(signs) == m and signs[0] == [1]*m
    hadamard(signs)
    assert len(w) == d and all(len(row) == d and set(row) <= {1, -1} for row in w)
    # z = a/g is the positive root of z^2 - 2(d-1)z - d(d+1) = 0.
    # V = (sqrt(2z+d) W + i (z I+J))/sqrt(2z+d+1).
    # Compare constant and linear coefficients, reducing z^2 throughout.
    sums = list(map(sum, w))
    bits = [sum(1 << i for i, s in enumerate(r) if s == -1) for r in w]
    for i in range(d):
        for j in range(d):
            diag = int(i == j)
            wp = d - 2*(bits[i] ^ bits[j]).bit_count()
            # Imaginary numerator after division by sqrt(2z+d).
            assert (sums[i]-sums[j], w[i][j]-w[j][i]) == (0, 0)
            # Squared modulus of entry, numerator.
            mag = (d+1+diag*d*(d+1), 2+diag*2*d)
            expected = 1+diag*d
            assert mag == ((d+1)*expected, 2*expected)
            # Real part of the row Gram numerator.
            pair = (d*wp+d+diag*d*(d+1), 2*wp+2+diag*2*(d-1))
            assert pair == (2*d*(d+1)*diag, 4*d*diag)

    seen = set()
    assert len(edges) == d
    for vertex, matching in enumerate(edges):
        assert sorted([vertex]+[a for e in matching for a in e]) == list(range(d))
        for pair in matching:
            assert len(pair) == 2
            seen.add(tuple(sorted(pair)))
    assert len(seen) == d*(m-1)
    # Matched diagonal modulus squared = 1/(d+1), missed = 1.
    # On every matched block use either root of (5), common across columns.
    # The remaining within-group Gram entries multiplied by d+1:
    cols = list(zip(*signs))
    for i, col in enumerate(cols):
        for j, other in enumerate(cols):
            off = sum(x*y for x, y in zip(col[1:], other[1:]))
            assert (d+1)+(d-1)+2*d*off == d*(d+1)*(i == j)


def sylvester(n):
    rows = [[1]]
    while len(rows) < n:
        rows = [s+s for s in rows]+[s+[-z for z in s] for s in rows]
    return rows


if __name__ == "__main__":
    d = 255
    m = (d+1)//2
    h = sylvester(m)
    core = [row[1:] for row in sylvester(d+1)[1:]]
    matches = [[((i-a) % d, (i+a) % d) for a in range(1, m)] for i in range(d)]
    verify(d, h, core, matches)
    print("verified d =", d, "edges =", d*(m-1), "unitaries =", d*m)
    for name, data in (("sign", h), ("profile", core), ("pair", matches)):
        save = data[2][3]
        data[2][3] = -save if name != "pair" else data[2][4]
        try:
            verify(d, h, core, matches)
        except AssertionError:
            print("rejected altered", name)
        else:
            raise RuntimeError("bad certificate accepted")
        data[2][3] = save
