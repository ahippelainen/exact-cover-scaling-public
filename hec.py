"""Inequalities as integer vectors, the pieces T(W) and U_i of (3.5), cover inequalities C(E,r) of (3.4), stars, one-point polytopes and the realizable domain. Exact integers and Fractions throughout.

Conventions: parties are 0..N-1 and the purifier O is index N; a set is a bitmask over the parties, and a set containing O is replaced by its complement in V, so no stored set contains O. An inequality is a dict q: set -> integer coefficient of S(set) in LHS - RHS (positive: LHS term, negative: RHS term)."""
import re
from fractions import Fraction as F
from itertools import combinations
from math import gcd, lcm

LETTERS = 'ABCDEFGHIJKLMNPQRSTUVWXYZ'  # O is the purifier, so it is not a party name


def name(m):
    return ''.join(LETTERS[i] for i in range(len(LETTERS)) if m >> i & 1)


def mask(s):
    return sum(1 << LETTERS.index(x) for x in s)


def cl(m, N):
    """The set m of V (bit N = O) written without O."""
    f = (1 << (N + 1)) - 1
    return (f ^ m) if m >> N & 1 else m


def add(q, m, c):
    if m and c:
        q[m] = q.get(m, 0) + c
        if q[m] == 0:
            del q[m]


def comb(*ps):
    """sum of k*p over the pairs (k, p)"""
    q = {}
    for k, p in ps:
        for m, c in p.items():
            add(q, m, k * c)
    return q


def parse(text):
    """'AB + 2C + 3(AD + BE) >= ABC + 3D' (or with the sign ≥) -> q"""
    q = {}
    for side, sign in zip(text.replace('≥', '>=').split('>='), (1, -1)):
        for group in re.findall(r'(\d*)\s*\(([^)]*)\)|([^+()]+)', side.replace(' ', '')):
            factor, inner, single = group
            for t in (inner.split('+') if inner else [single]):
                if not t:
                    continue
                k = 0
                while t[k].isdigit():
                    k += 1
                add(q, mask(t[k:]), sign * (int(factor) if factor else 1) * (int(t[:k]) if k else 1))
    return q


def fmt(q):
    key = lambda m: (bin(m).count('1'), name(m))
    side = lambda s: ' + '.join((('' if abs(q[m]) == 1 else str(abs(q[m]))) + name(m)) for m in sorted(q, key=key) if (q[m] > 0) == s)
    return side(True) + ' >= ' + side(False)


def terms(q):
    """(number of LHS terms L, number of RHS terms R)"""
    return sum(1 for c in q.values() if c > 0), sum(1 for c in q.values() if c < 0)


def mmi(a, b, c, N):
    """MMI(X:Y:Z) = S(XY) + S(XZ) + S(YZ) - S(X) - S(Y) - S(Z) - S(XYZ) for disjoint masks over V"""
    q = {}
    for m in (a | b, a | c, b | c):
        add(q, cl(m, N), 1)
    for m in (a, b, c, a | b | c):
        add(q, cl(m, N), -1)
    return q


def piece_T(W, N):
    """T(W): sum of S(ww') over pairs of W >= (n-2) sum_w S(w) + S(W), W a list of elements of V"""
    q = {}
    n = len(W)
    M = sum(1 << w for w in W)
    for a, b in combinations(W, 2):
        add(q, cl(1 << a | 1 << b, N), 1)
    for w in W:
        add(q, cl(1 << w, N), -(n - 2))
    add(q, cl(M, N), -1)
    return q


def piece_U(i, N):
    """U_i: sum_j S(ij) >= (N-2) S(i) + sum_j S(j), j over V minus i"""
    q = {}
    for j in range(N + 1):
        if j != i:
            add(q, cl(1 << i | 1 << j, N), 1)
            add(q, cl(1 << j, N), -1)
    add(q, cl(1 << i, N), -(N - 2))
    return q


def superbalanced(q, N):
    """all Bell values Q.Bell_ij, i != j in V, vanish"""
    for i, j in combinations(range(N + 1), 2):
        if sum(c for m, c in q.items() if (m >> i & 1) != (m >> j & 1)):
            return False
    return True


def coefficient_gcd(q):
    g = 0
    for c in q.values():
        g = gcd(g, c)
    return g


def cover(E, r, s, N, beta=None):
    """C(E,r) of (3.4) with the coefficients (3.3), from cover data: blocks E (lists of parties), demands r, total s, bounds beta (default 1). Returns q, the pair coefficients a_ij and mu = (mu_1..mu_N, mu_O)."""
    beta = beta or [1] * len(E)
    Es = [set(e) for e in E]
    q = {}
    a = {}
    for i in range(N):
        add(q, cl(((1 << N) - 1) ^ (1 << i), N), r[i])
    for i, j in combinations(range(N), 2):
        a[i, j] = a[j, i] = r[i] + r[j] - s + sum(b for e, b in zip(Es, beta) if i not in e and j not in e)
        add(q, 1 << i | 1 << j, a[i, j])
    for e, b in zip(Es, beta):
        add(q, ((1 << N) - 1) ^ sum(1 << x for x in e), -b)
    mu = []
    for i in range(N):
        rho = sum(b for e, b in zip(Es, beta) if i not in e) + 2 * r[i] - s
        mu.append(r[i] + sum(a[i, j] for j in range(N) if j != i) - rho)
        add(q, 1 << i, -mu[i])
    add(q, (1 << N) - 1, -(sum(r) - s))
    mu.append(sum(r) - s)
    return q, a, mu


def identity_rhs(E, r, N, c):
    """right side of the identity (3.8): sum_b [(1 - c_b) T([N] minus E_b) + c_b T(E_b with O)] + sum_i sigma_i U_i, for beta = 1"""
    p = []
    for e, x in zip(E, c):
        p.append((1 - x, piece_T([i for i in range(N) if i not in e], N)))
        p.append((x, piece_T(list(e) + [N], N)))
    for i in range(N):
        p.append((r[i] - sum(x for e, x in zip(E, c) if i in e), piece_U(i, N)))
    return comb(*p)


def cover_hypotheses(E, N, g):
    """(H1)-(H3) of Definition 3.1, the size bounds and distinct blocks, for weights g on the parties; returns the block weight D"""
    G = sum(g)
    D = sum(g[i] for i in E[0])
    assert all(sum(g[i] for i in e) == D for e in E), '(H1)'
    assert G > 2 * D, '(H2)'
    assert all(x < G - D for x in g), '(H3)'
    assert all(2 <= len(e) <= N - 3 for e in E), 'block sizes'
    assert len({tuple(sorted(e)) for e in E}) == len(E), 'distinct blocks'
    return D


def solve(A, b):
    """exact Gauss: (rank, the unique solution or None, consistent)"""
    M = [[F(x) for x in r] + [F(t)] for r, t in zip(A, b)]
    n = len(A[0])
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
    cons = all(M[i][n] == 0 for i in range(r, len(M)))
    return r, ([M[i][n] for i in range(n)] if r == n and cons else None), cons


def cover_point(E, r, s, N):
    """the unique solution c of c(i) = r_i for all parties and sum_b c_b = s (the equations of the cover polytope (3.2) when all gamma_i > 0), or None"""
    A = [[int(i in e) for e in E] for i in range(N)] + [[1] * len(E)]
    return solve(A, list(r) + [s])[1]


def den(values):
    return lcm(*[F(x).denominator for x in values])


def wt(m, y):
    return sum(y[i] for i in range(len(y)) if m >> i & 1)


def star_value(q, y):
    """Q.S(y) for the star with leg weights y (last entry: O)"""
    Y = sum(y)
    return sum(c * min(wt(m, y), Y - wt(m, y)) for m, c in q.items())


def star_system(q, y, N):
    """At the star y (Definition 2.16): supp y, the coins (tied RHS terms, Definition 5.3), the tied LHS terms, the vectors v_J on supp y and b_y(Q) of (5.4)."""
    Y = sum(y)
    sup = [a for a in range(N + 1) if y[a]]
    tied = [m for m in q if 2 * wt(m, y) == Y]
    pos = [m for m in tied if q[m] > 0]
    v = lambda m, a: 1 - 2 * (m >> a & 1)
    b = []
    for a in sup:
        t = 0
        for m, c in q.items():
            x = m >> a & 1
            t += c * ((1 - x) if 2 * wt(m, y) > Y else x)
        b.append(t)
    coins = [m for m in tied if q[m] < 0]
    return sup, coins, pos, [[v(m, a) for m in coins] for a in sup], b


def star_word(q, y):
    """the star word z_y of Definition 5.3: the set of heavy LHS terms"""
    Y = sum(y)
    return {m for m, c in q.items() if c > 0 and 2 * wt(m, y) > Y}


def realizable(word, lhs):
    """(R1) and (R2) of Definition 2.8 for the word given as the set of LHS terms with bit 1"""
    return all(a & b for a, b in combinations(word, 2)) and all(b in word for a in word for b in lhs if a & b == a)


def realizable_words(lhs):
    """all words of the realizable domain, each as a frozenset of LHS terms; terms are visited from large to small, so (R2) is decided when a subset is reached"""
    I = sorted(lhs, key=lambda m: -bin(m).count('1'))
    out = []

    def rec(l, on, off):
        if l == len(I):
            out.append(frozenset(on))
            return
        rec(l + 1, on, off + [I[l]])
        if all(I[l] & x for x in on) and all((I[l] & x) != I[l] for x in off):
            rec(l + 1, on + [I[l]], off)

    rec(0, [], [])
    return out


def pin_rows(q, word, N):
    """The rows of the one-point polytope Pi_z(Q) of (2.14) at the word z (set of LHS terms with bit 1), in the coordinates c_r in [0, beta_r] of the RHS terms J_r: sum_r eps_ir c_r <= b_i for i in V, eps_ir = 1 - 2[i in J_r], b_i = d_alpha(z, x^i) - sum_r beta_r [i in J_r]."""
    I = [m for m, c in q.items() if c > 0]
    J = sorted(m for m, c in q.items() if c < 0)
    beta = [-q[m] for m in J]
    rows = []
    for i in range(N + 1):
        d = sum(q[m] for m in I if (m in word) != bool(m >> i & 1))
        eps = [1 - 2 * (m >> i & 1) for m in J]
        rows.append((eps, d - sum(b for m, b in zip(J, beta) if m >> i & 1)))
    return J, beta, rows


def forced_point(q, word, y, N):
    """The point forced at the word z by weights y >= 0 on V: returns the point p with Pi_z(Q) contained in {p}, and whether p lies in Pi_z(Q).

    Put delta_r = sum_i y_i eps_ir. For c in Pi_z the weighted sum of the rows gives sum_r delta_r c_r <= sum_i y_i b_i, and the box gives sum_r delta_r c_r >= -sum_r beta_r max(0, -delta_r). If f = sum_i y_i b_i + sum_r beta_r max(0, -delta_r) vanishes, both are equalities: every row with y_i > 0 holds with equality, c_r = 0 where delta_r > 0 and c_r = beta_r where delta_r < 0. The script requires f = 0 and a unique solution of the remaining equalities."""
    J, beta, rows = pin_rows(q, word, N)
    R = len(J)
    delta = [sum(y[i] * rows[i][0][r] for i in range(N + 1)) for r in range(R)]
    f = sum(y[i] * rows[i][1] for i in range(N + 1)) + sum(b * max(0, -d) for b, d in zip(beta, delta))
    assert f == 0, 'y is not tight at z'
    fixed = {r: (0 if delta[r] > 0 else beta[r]) for r in range(R) if delta[r]}
    free = [r for r in range(R) if not delta[r]]
    A = [[rows[i][0][r] for r in free] for i in range(N + 1) if y[i]]
    b = [rows[i][1] - sum(rows[i][0][r] * v for r, v in fixed.items()) for i in range(N + 1) if y[i]]
    p = dict(fixed)
    if free:
        x = solve(A, b)[1]
        assert x is not None, 'the equalities do not determine a unique point'
        p.update(zip(free, x))
    else:
        assert all(t == 0 for t in b)
    p = [F(p[r]) for r in range(R)]
    inside = all(0 <= p[r] <= beta[r] for r in range(R)) and all(sum(e * x for e, x in zip(eps, p)) <= bb for eps, bb in rows)
    return dict(zip(J, p)), inside
