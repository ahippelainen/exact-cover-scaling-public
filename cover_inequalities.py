"""Examples 3.15 and 3.17: the two-triangle cover inequality C_2 (N = 6) and the hexagon cover inequality C_3 (N = 7). C(E,r) is built from the cover data by (3.3) and (3.4) and compared with the printed (3.16) and (3.18); hypotheses (H1)-(H4); the identity (3.8) at the point of the cover polytope; superbalance; the pieces T(W) and U_i of (3.5) as sums of MMI (Lemma 3.6); the unique point of the cover polytope; the word zhat in the realizable domain and its one-point polytope (3.12), which is a single point."""
from fractions import Fraction as F

from hec import (comb, cover, cover_hypotheses, cover_point, den, fmt, forced_point, identity_rhs, mmi, name, piece_T, piece_U,
                 realizable, superbalanced, terms)
from inequalities import C2, C3


def multiples(d):
    return f'{{{d}, {2 * d}, {3 * d}, ...}}'


def pieces_are_mmi_sums():
    """T(W) = sum_{q=3..n} sum_{tau=1..q-2} MMI(A_tau : w_{tau+1} : w_q) with A_tau = {w_1..w_tau}, and the same telescoping for U_i (proof of Lemma 3.6)"""
    for n in range(3, 7):
        N = 8
        W = list(range(n))
        p = []
        for q in range(3, n + 1):
            for tau in range(1, q - 1):
                p.append((1, mmi((1 << tau) - 1, 1 << tau, 1 << (q - 1), N)))
        assert comb(*p) == piece_T(W, N)
    for N in range(5, 9):
        for i in (0, N):
            js = [j for j in range(N + 1) if j != i]
            p = []
            for tau in range(1, N - 1):
                p.append((1, mmi(sum(1 << j for j in js[:tau]), 1 << js[tau], 1 << i, N)))
            assert comb(*p) == piece_U(i, N)
    print('Lemma 3.6: T(W) for |W| = 3..6 and U_i for N = 5..8 (i a party and i = O) are sums of MMI')


def example(label, printed, E, r, s, N, LR, c_expected, k):
    g = [1] * N
    D = cover_hypotheses(E, N, g)
    Gamma = sum(g)
    w = Gamma - 2 * D
    print(f'{label}: N = {N}, blocks {" ".join(name(sum(1 << i for i in e)) for e in E)}, r = {r}, s = {s}, gamma_i = 1, D = {D}, Gamma = {Gamma}, gamma_O = Gamma - 2D = {w}; (H1)-(H3) hold')
    c = cover_point(E, r, s, N)
    assert c == [c_expected] * len(E), 'unique point of the cover polytope'
    assert all(0 <= x <= 1 for x in c), '(H4)'
    q, a, mu = cover(E, r, s, N)
    assert q == printed, 'C(E,r) equals the printed inequality'
    assert terms(q) == LR
    assert superbalanced(q, N)
    assert identity_rhs(E, r, N, c) == q, 'identity (3.8)'
    print(f'  C(E,r) = {fmt(q)}')
    print(f'  equals the printed inequality; L = {LR[0]}, R = {LR[1]}; superbalanced; mu_i = {mu[:N]}, mu_O = {mu[N]}')
    print(f'  cover polytope: the single point c = {c_expected} on every block, so (H4) holds and spec(Pi(E,r)) = {multiples(den(c))}, which by Theorem 3.7 is spec({label}) = specA({label}); the identity (3.8) holds at c')
    zhat = {m for m, v in q.items() if v > 0 and bin(m).count('1') == N - 1}
    assert zhat == {((1 << N) - 1) ^ (1 << i) for i in range(N) if r[i] > 0}
    assert realizable(zhat, [m for m, v in q.items() if v > 0])
    y = g + [w]
    p, inside = forced_point(q, zhat, y, N)
    assert inside
    blocks = {((1 << N) - 1) ^ sum(1 << x for x in e): x for e, x in zip(E, c)}
    for m, v in p.items():
        if m in blocks:
            assert v == blocks[m]
        elif bin(m).count('1') == 1:
            assert v == 0
        else:
            assert m == (1 << N) - 1 and v == mu[N]
    assert den(p.values()) == k
    print(f'  word zhat: bit 1 on the {len(zhat)} LHS terms S([N] minus i); it lies in the realizable domain; with the weights gamma_i on the rows of the parties and gamma_O = {w} on the row of O, its one-point polytope is the single point (3.12): count c_b = {c_expected} on the block terms S([N] minus E_b), 0 on the single parties and mu_O on S([N]); denominator {k}')
    return q


def main():
    pieces_are_mmi_sums()
    E2 = [(0, 1), (0, 2), (1, 2), (3, 4), (3, 5), (4, 5)]
    q2 = example('C_2', C2, E2, [1] * 6, 3, 6, (21, 13), F(1, 2), 2)
    assert comb((2, q2)) == comb(*[(1, piece_T([i for i in range(6) if i not in e], 6)) for e in E2], *[(1, piece_T(list(e) + [6], 6)) for e in E2])
    assert all(piece_T(list(e) + [6], 6) == mmi(1 << e[0], 1 << e[1], 1 << 6, 6) for e in E2)
    print('  2 C_2 = sum over the six edges ij of [T([N] minus {i,j}) + MMI(i:j:O)] (Example 3.15)')
    E3 = [tuple(sorted({i, (i + 1) % 6, (i + 3) % 6})) for i in range(6)]
    example('C_3', C3, E3, [1] * 6 + [0], 2, 7, (27, 14), F(1, 3), 3)
    print('PASS: C_2 and C_3 built from their cover data equal (3.16) and (3.18), are superbalanced and satisfy (3.8); their cover polytopes and the one-point polytopes at zhat are single points with denominators 2 and 3')


if __name__ == '__main__':
    main()
