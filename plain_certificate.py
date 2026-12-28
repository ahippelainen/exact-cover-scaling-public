"""Checker of the irreducibility certificates of Lemma B.3, the plain format (exact integers; python-flint only for ranks, nullspaces and the Smith normal form).

Statement certified: if Q = Q1 + Q2 with Q1, Q2 integer vectors that are nonnegative on all graph models, then Q1 = 0 or Q2 = 0.

Certificate (JSON): N; q = the vector of Q indexed by the sets 1..2^N-1 (bitmask over the parties); tight = graph models with Q.S(g) = 0; basis = a basis of the saturated lattice of integer vectors orthogonal to them; rows = graph models g with a divisor h of S(g), giving the integer rows R(X) = X.S(g)/h; v = the values R(Q); i0 = a row with value 1; chain = the steps (i_j, tree), each tree a leaf ['F', [(row, multiplier w_i), ...]], the relation of Lemma B.3 (iv), or a branch ['B', row, f, tree for R <= f, tree for R >= f+1]; all certificates here have leaves only. A graph model is either [b, w] (b bulk vertices, all of them joined to every boundary vertex 0..N and to each other, w the weights in that order) or ['G', number of vertices, edges (a, b, weight)] with boundary vertices 0..N first."""
import json
import sys

from flint import fmpz_mat


def check(d):
    N = d['N']
    Q = d['q']
    n = (1 << N) - 1

    def S(b, w):
        if isinstance(b, list):
            _, nn, E = b
            assert all(0 <= a < nn and 0 <= c < nn and isinstance(x, int) and x > 0 for a, c, x in E)
            b = nn - N - 1
            E = [tuple(e) for e in E]
            return cuts(b, E)
        ed = [(i, N + 1 + j) for i in range(N + 1) for j in range(b)] + [(N + 1 + i, N + 1 + j) for i in range(b) for j in range(i)]
        assert len(ed) == len(w) and all(isinstance(x, int) and x >= 0 for x in w)
        return cuts(b, [(a, c, x) for (a, c), x in zip(ed, w) if x])

    def cuts(b, E):
        out = []
        for T in range(1, n + 1):
            best = None
            for z in range(1 << b):
                m = T | (z << (N + 1))
                c = 0
                for a, e, x in E:
                    if ((m >> a) ^ (m >> e)) & 1:
                        c += x
                if best is None or c < best:
                    best = c
            out.append(best)
        return out

    dot = lambda a, b: sum(x * y for x, y in zip(a, b))
    tight = [S(b, w) for b, w, g in d['tight']]
    assert all(dot(s, Q) == 0 for s in tight)
    B = d['basis']
    k = len(B)
    assert all(dot(s, b) == 0 for s in tight for b in B)
    assert fmpz_mat(tight).rank() + k == n, 'tight graphs and basis are complementary'
    D = fmpz_mat(B).snf()
    assert all(abs(int(D[i, i])) == 1 for i in range(k)), 'basis saturated'
    R = []
    v = []
    for b, w, g in d['rows']:
        s = S(b, w)
        assert all(x % g == 0 for x in s)
        s = [x // g for x in s]
        R.append([dot(s, b_) for b_ in B])
        v.append(dot(s, Q))
    assert v == d['v'] and min(v) >= 0
    m = len(R)
    stats = {'leaves': 0, 'max multiplier': 0}

    def tree(T, lo, up):
        if T[0] == 'F':
            assert all(sum(y * R[i][j] for i, y in T[1]) == 0 for j in range(k))
            assert sum(max(y * lo[i], y * up[i]) for i, y in T[1]) < 0
            stats['leaves'] += 1
            stats['max multiplier'] = max([stats['max multiplier']] + [abs(y) for _, y in T[1]])
            return
        _, i, f, A, C = T
        u2 = list(up)
        u2[i] = min(f, up[i])
        l2 = list(lo)
        l2[i] = max(f + 1, lo[i])
        tree(A, lo, u2)
        tree(C, l2, up)

    i0 = d['i0']
    assert v[i0] == 1  # Q1.g + Q2.g = 1: one of them is 0 there; call it Q1
    lo = [0] * m
    up = list(v)
    Z = [i0]
    up[i0] = 0
    for i, T in d['chain']:
        # rows in the span of Z vanish too
        X, nl = fmpz_mat([R[j] for j in Z]).nullspace()
        assert nl == k - fmpz_mat([R[j] for j in Z]).rank()
        nul = [[int(X[a, c]) for a in range(k)] for c in range(nl)]
        for j in range(m):
            if all(dot(R[j], x) == 0 for x in nul):
                up[j] = 0
        l2 = list(lo)
        l2[i] = 1
        tree(T, l2, up)
        up[i] = 0
        Z.append(i)
    assert fmpz_mat([R[j] for j in Z]).rank() == k
    return dict(N=N, dim=k, tight=len(tight), rows=m, chain=len(d['chain']), leaves=stats['leaves'], max_multiplier=stats['max multiplier'])


if __name__ == '__main__':
    print('certificate accepted:', check(json.load(open(sys.argv[1]))))
