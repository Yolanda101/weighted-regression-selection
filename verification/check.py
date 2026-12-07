"""Exact checks for the residual-plane construction. Python 3, no dependencies."""
from fractions import Fraction as F
from itertools import combinations, product
from random import Random


def dot(a, b):
    return sum((x*y for x, y in zip(a, b)), F(0))


def solve(a, b):
    rows = [list(map(F, row)) + [F(rhs)] for row, rhs in zip(a, b)]
    size = len(rows)
    for j in range(size):
        i = next(i for i in range(j, size) if rows[i][j])
        rows[j], rows[i] = rows[i], rows[j]
        divisor = rows[j][j]
        rows[j] = [u / divisor for u in rows[j]]
        for i in range(size):
            if i != j:
                z = rows[i][j]
                rows[i] = [u - z*v for u, v in zip(rows[i], rows[j])]
    return [row[-1] for row in rows]


def fitted(x, y, weights):
    cols = list(zip(*x))
    gram = [[dot(a, [w*t for w, t in zip(weights, b)]) for b in cols]
            for a in cols]
    rhs = [dot(a, [w*t for w, t in zip(weights, y)]) for a in cols]
    beta = solve(gram, rhs)
    return [dot(row, beta) for row in x]


def design_from_residual_plane(e, v):
    n = len(e)
    i, j = next((i, j) for i, j in combinations(range(n), 2)
                if e[i] * v[j] != e[j] * v[i])
    cols = []
    for k in range(n):
        if k not in (i, j):
            col = [F(0)]*n
            col[k] = F(1)
            col[i], col[j] = solve([[e[i], e[j]], [v[i], v[j]]], [-e[k], -v[k]])
            cols.append(col)
    return list(zip(*cols))


def verify_plane(e, slopes):
    e = list(map(F, e))
    n = len(e)
    d = n - 2
    energy = dot(e, e)
    mean = dot([a*a for a in e], slopes) / energy
    c = [u - mean for u in slopes]
    v = [a*b for a, b in zip(e, c)]
    x = design_from_residual_plane(e, v)
    target = [dot(row, range(1, d+1)) for row in x]
    y = [z+a for z, a in zip(target, e)]
    risks = []
    for extreme in (min(c), max(c)):
        group = [i for i in range(n) if c[i] == extreme]
        j = max(group, key=lambda i: abs(e[i]))
        weights = [1 - u / extreme for u in c]
        for i in group:
            weights[i] = F(i != j)
        prediction = fitted(x, y, weights)
        err = [yp - pred for yp, pred in zip(y, prediction)]
        cost = dot(err, err) - energy
        local_energy = sum(e[i]**2 for i in group)
        assert cost == local_energy * (local_energy/e[j]**2 - 1)
        risks.append(1 + cost/energy)
    assert min(risks) <= 1 + F(d*d//4, d)
    return min(risks)


def verify_exact_deletions():
    # The zero-residual index has a nonzero coordinate in the residual plane.
    e = list(map(F, [0, 1, 2, -1]))
    v = list(map(F, [1, 0, 0, 0]))
    # Mixing v with a component orthogonal to e makes the first feature nonzero.
    v[1], v[2] = F(2), F(-1)
    x = design_from_residual_plane(e, v)
    target = [dot(row, (1, -3)) for row in x]
    y = [p+r for p, r in zip(target, e)]
    assert any(x[0]) and fitted(x, y, [0, 1, 1, 1]) == target
    # A zero design row contributes residual loss but cannot affect the fit.
    x = [[0, 0], [1, 1], [1, 2], [1, 4], [1, 5]]
    y = [19, 4, 11, 3, 6]
    assert fitted(x, y, [1]*5) == fitted(x, y, [0, 1, 1, 1, 1])


def verify_deletions():
    x = [[F(1), F(i)] for i in range(7)]
    y = list(map(F, [2, -1, 4, 6, 1, 8, -2]))
    n = len(y)
    base = fitted(x, y, [1]*n)
    e = [u-z for u, z in zip(y, base)]
    losses = []
    for i in range(n):
        indicator = [F(k == i) for k in range(n)]
        hii = fitted(x, indicator, [1]*n)[i]
        z = fitted(x, y, [F(k != i) for k in range(n)])
        delta = [a-b for a, b in zip(z, base)]
        losses.append(dot(delta, delta))
        assert losses[-1] == e[i]**2 * hii/(1-hii)**2
    assert min(losses)/dot(e, e) <= F(2,(n-2)**2)


def main():
    checked = 0
    for pattern in product(range(3), repeat=5):
        if len(set(pattern)) > 1:
            verify_plane([1, -2, 3, -1, 2], pattern)
            checked += 1
    print(f"All {checked} nonconstant ternary slope patterns in dimension 3 passed.")
    rng = Random(21)
    for d in range(2, 10):
        for _ in range(10):
            slopes = [0, 1] + [rng.randrange(5) for _ in range(d)]
            e = [rng.choice([-3, -2, -1, 1, 2, 3]) for _ in slopes]
            verify_plane(e, slopes)
    print("80 rational full-rank designs in dimensions 2 through 9 passed.")
    for d in (2, 4, 6, 8):
        b = d//2+1
        ratio = verify_plane([1]*(d+2), [0]*b + [1]*b)
        assert ratio == 1 + F(d, 4)
        print(f"Balanced extreme groups, d={d}: attained constructed risk ratio {ratio}.")
    verify_exact_deletions()
    print("Exact deletion with a zero residual and exact deletion of a zero design row passed.")
    verify_deletions()
    print("All seven leave-one-out identities on a rank-two design passed.")


if __name__ == "__main__":
    main()
