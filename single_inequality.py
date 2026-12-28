"""The construction of Section 4.1 for an l x (l+1) matrix B with entries +-1 and rank l: the parties (the l+1 columns with weight 1, the extras e_{t,1}, e_{t,2}, e_{t,3} of the levels t = 0..p-1 with weight 2^t, and the party g in no block with weight 2D), the blocks E_1..E_l, E', E_0, the swaps and the links, the combination lambda of Lemma 4.5, the point c = lambda - floor(lambda), the total s and the demands r of (4.7), and the block E_0, whose coordinate c_0 is the same at every point of the cover polytope (Lemma 4.8), with denominator at least xi(B)/2. All hypotheses and C(E,r) itself are checked exactly.

Usage: python single_inequality.py [rows of B as strings of + and -]; without arguments the example l = 5 of Appendix C.2 and Table 3."""
import sys
from fractions import Fraction as F
from math import floor, gcd, lcm

from hec import cover, cover_hypotheses, den, solve, star_system, star_value, superbalanced

EXAMPLE = ['+++++-', '+++--+', '++----', '+-++--', '+--+++']
# Table 3: block -> (columns, extras, lambda, c), with the two swaps and the link at level 0, whose lambda is nonzero
PRINTED = {
    'E1': ([6], ['e0,1', 'e1,1', 'e2,1'], F(-3, 5), F(2, 5)), 'E2': ([4, 5], ['e1,1', 'e2,1'], F(-3, 5), F(2, 5)),
    'E3': ([3, 4, 5, 6], ['e2,1'], F(2, 5), F(2, 5)), 'E4': ([2, 5, 6], ['e0,1', 'e2,1'], F(1, 5), F(1, 5)),
    'E5': ([2, 3], ['e1,1', 'e2,1'], F(-2, 5), F(3, 5)), "E'": ([1, 2, 3, 4, 5], ['e0,1', 'e1,1'], F(0), F(0)),
    'E0': ([2, 4, 6], ['e0,1', 'e2,1'], F(1, 5), F(1, 5)),
    'swap e0,1 -> e0,2': ([6], ['e0,2', 'e1,1', 'e2,1'], F(4, 5), F(4, 5)), 'swap e0,1 -> e0,3': ([6], ['e0,3', 'e1,1', 'e2,1'], F(4, 5), F(4, 5)),
    'link e1,1 -> e0,2 e0,3': ([6], ['e0,1', 'e0,2', 'e0,3', 'e2,1'], F(-4, 5), F(1, 5)),
}
PRINTED_R = {'1': 0, '2': 1, '3': 1, '4': 1, '5': 1, '6': 3, 'e0,1': 1, 'e0,2': 1, 'e0,3': 1, 'e1,1': 3, 'e2,1': 4}
# Appendix C.2: w, ||w||_1, xi(B), p, N, D, j0, the sign vector eps of w, w.1, w.r, s
PRINTED_NUMBERS = ((1, -2, 1, -3, 2, -1), 10, 3, 3, 16, 8, 6, '+-+-+-', -2, -5, 4)


def kernel(B):
    """the primitive integer vector spanning ker B, first nonzero entry positive"""
    n = len(B[0])
    M = [[F(x) for x in r] for r in B]
    piv = []
    r = 0
    for c in range(n):
        p = next((i for i in range(r, len(M)) if M[i][c]), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        pv = M[r][c]
        M[r] = [x / pv for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]:
                f = M[i][c]
                M[i] = [x - f * z for x, z in zip(M[i], M[r])]
        piv.append(c)
        r += 1
    assert r == len(B) == n - 1, 'B must be l x (l+1) of rank l'
    fr = [c for c in range(n) if c not in piv][0]
    w = [F(0)] * n
    w[fr] = F(1)
    for i, c in enumerate(piv):
        w[c] = -M[i][fr]
    L = lcm(*[x.denominator for x in w])
    w = [int(x * L) for x in w]
    g = gcd(*w)
    w = [x // g for x in w]
    s = 1 if next(x for x in w if x) > 0 else -1
    return [s * x for x in w]


def main():
    rows = sys.argv[1:] or EXAMPLE
    B = [[1 if ch == '+' else -1 for ch in row] for row in rows]
    l = len(B)
    assert l >= 2 and all(len(row) == l + 1 for row in B)
    w = kernel(B)
    norm1 = sum(map(abs, w))
    xi = F(max(map(abs, w)), min(abs(x) for x in w if x))
    p = (l + 1).bit_length()  # = ceil(log2(l + 2)), in integers
    nc = l + 1
    ex = lambda t, j: nc + 3 * t + j - 1  # extra e_{t,j}, j = 1, 2, 3
    gi = nc + 3 * p  # the party g, in no block
    N = gi + 1
    assert N == l + 3 * p + 2
    nm = lambda i: str(i + 1) if i < nc else ('g' if i == gi else 'e%d,%d' % ((i - nc) // 3, (i - nc) % 3 + 1))
    sign = lambda v: ''.join('+' if x > 0 else '-' for x in v)

    def pad(x):
        """x = sum_t m_t 2^t with m_t in {0,1,2,3}; the padding takes the extras e_{t,1}..e_{t,m_t}, which is the digit rule of Section 4.1 for the three integers sum_{t: m_t >= kappa} 2^t, kappa = 1, 2, 3"""
        m = []
        for t in range(p):
            m0 = x % 2
            if (x - m0) // 2 > 3 * (2 ** (p - t - 1) - 1):
                m0 += 2
            m.append(m0)
            x = (x - m0) // 2
        assert x == 0
        return m

    col = lambda v: [j for j in range(nc) if v[j] < 0]
    D = len(col(B[0])) + 2 ** p - 1
    full = lambda v: col(v) + [ex(t, j) for t in range(p) for j in range(1, pad(D - len(col(v)))[t] + 1)]
    eps = [1 if x >= 0 else -1 for x in w]
    neg1 = [-x for x in B[0]]
    E = [('E1', col(B[0]) + [ex(t, 1) for t in range(p)])] + [('E%d' % (i + 1), full(B[i])) for i in range(1, l)] + [("E'", full(neg1)), ('E0', full(eps))]
    sv = [sign(B[i]) for i in range(l)] + [sign(neg1), sign(eps)]
    for t in range(p):
        for j in (2, 3):
            E.append(('swap e%d,1 -> e%d,%d' % (t, t, j), col(B[0]) + [ex(u, 1 if u != t else j) for u in range(p)]))
    for j in range(p - 1):
        E.append(('link e%d,1 -> e%d,2 e%d,3' % (j + 1, j, j), col(B[0]) + [ex(j, 1), ex(j, 2), ex(j, 3)] + [ex(u, 1) for u in range(p) if u not in (j, j + 1)]))
    sv += [sign(B[0])] * (len(E) - len(sv))
    m = len(E)
    assert m == l + 3 * p + 1
    g = [1] * nc + [2 ** t for t in range(p) for _ in range(3)] + [2 * D]
    blocks = [e for _, e in E]
    assert cover_hypotheses(blocks, N, g) == D
    Gamma = sum(g)

    # Lemma 4.5: 1_{j0} - 1_{e0,1} = sum_E lambda_E 1_E on all parties, sum lambda = 0; any column with |w_j| minimal nonzero serves as j0, the script takes the last one
    j0 = max(j for j in range(nc) if w[j] and abs(w[j]) == min(abs(x) for x in w if x))
    x = ex(0, 1)
    A = [[int(i in e) for e in blocks] for i in range(N)] + [[1] * m]
    rhs = [int(i == j0) - int(i == x) for i in range(N)] + [0]
    rank, lam, cons = solve(A, rhs)
    assert cons and lam is not None, 'the combination of Lemma 4.5 is unique for this B'
    c = [t - floor(t) for t in lam]
    s = sum(c)
    r = [sum(ci for ci, e in zip(c, blocks) if i in e) for i in range(N)]
    assert s.denominator == 1 and all(t.denominator == 1 for t in r) and r[gi] == 0
    s = int(s)
    r = [int(t) for t in r]
    i0 = [n for n, _ in E].index('E0')

    # (4.4): w(v_E^-) = w.1/2 for E != E_0 and (w.1 - ||w||_1)/2 for E_0, so 2 w.r = (w.1) s - ||w||_1 c'_0 at every point c' of the cover polytope (4.9)
    wE = lambda e: sum(w[j] for j in e if j < nc)
    w1 = sum(w)
    assert all(2 * wE(e) == (w1 - norm1 if k == i0 else w1) for k, e in enumerate(blocks))
    wr = sum(w[j] * r[j] for j in range(nc))
    c0 = F(w1 * s - 2 * wr, norm1)
    assert c0 == c[i0] and (c0 - F(-2 * w[j0], norm1)).denominator == 1 and lam[i0] == F(-2 * w[j0], norm1)
    assert den([c0]) >= xi / 2

    q, _, _ = cover(blocks, r, s, N)
    y = g + [Gamma - 2 * D]
    assert superbalanced(q, N) and star_value(q, y) == 0
    _, coins, tied_lhs, _, _ = star_system(q, y, N)
    assert not tied_lhs and len(coins) == m and all(q[t] == -1 for t in coins)
    assert set(coins) == {((1 << N) - 1) ^ sum(1 << i for i in e) for e in blocks}

    print(f'B = {" ".join(rows)}; w = {tuple(w)}, ||w||_1 = {norm1}, xi(B) = {xi}, eps = {sign(eps)}, p = {p}, N = {N}, {m} blocks, D = {D}, Gamma = {Gamma}, gamma_g = {2 * D}; j0 = column {j0 + 1}; (H1)-(H3) hold')
    for (n, e), v, lm, cc in zip(E, sv, lam, c):
        print(f'  {n:24s} sign vector {v:{nc}s}  columns {",".join(nm(i) for i in e if i < nc):10s} extras {", ".join(nm(i) for i in e if i >= nc):28s} lambda {str(lm):6s} c {cc}')
    print(f'  s = {s}; r = ' + ', '.join(f'{nm(i)}: {r[i]}' for i in range(N)))
    print(f'  (4.4) holds on every block; w.1 = {w1}, w.r = {wr}, so by (4.9) c\'_0 = ((w.1) s - 2 w.r)/||w||_1 = {c0} at every point of the cover polytope; c_0 = -2 w_j0/||w||_1 mod 1; den(c_0) = {den([c0])} >= xi(B)/2 = {xi / 2}')
    print(f'  C(E,r): {sum(1 for v in q.values() if v > 0)} LHS terms, {sum(1 for v in q.values() if v < 0)} RHS terms, superbalanced, tight at the star of its weights (gamma, gamma_O = Gamma - 2D) with no tied LHS term; its coins are the {m} block terms S([N] minus E), each of coefficient 1')
    print(f'  least common denominator of c: {den(c)}')
    if rows == EXAMPLE:
        got = {n: ([i + 1 for i in e if i < nc], [nm(i) for i in e if i >= nc], lm, cc) for (n, e), lm, cc in zip(E, lam, c)}
        assert all(got[n] == v for n, v in PRINTED.items())
        assert all(got[n][2] == 0 for n in got if n not in PRINTED)
        assert s == 4 and {nm(i): r[i] for i in range(N) if r[i] or nm(i) in PRINTED_R} == PRINTED_R and den([c0]) == 5 and den(c) == 5
        assert (tuple(w), norm1, xi, p, N, D, j0 + 1, sign(eps), w1, wr, s) == PRINTED_NUMBERS
        print('  agrees with Table 3 and Appendix C.2 (the other five blocks of type (iv) have lambda = c = 0); spec = specA = {5, 10, 15, ...}')
    print(f'PASS: c_0 = {c0} at every point of the cover polytope, so every element of spec(C(E,r)) = specA(C(E,r)) is a multiple of den(c_0) = {den([c0])} >= xi(B)/2 = {xi / 2}')


if __name__ == '__main__':
    main()
