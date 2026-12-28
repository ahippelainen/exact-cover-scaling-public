"""Table 4, the largest forced denominators d_N for N = 7..16. For the stored cover data in data/denominator_lists.json (blocks E, point c, weights y) everything is checked exactly: (H1)-(H3) with gamma = y on the parties, all gamma_i > 0, gamma_O = y_O = Gamma - 2D > 0, beta = 1, the integral demands r_i = c(i) and total s, blocks of the stated size, c in the box (H4) and the unique solution of the equations of the cover polytope, and its least common denominator d_N, attained by some coordinate. C(E,r) is built and checked: the identity (3.8), superbalance, tightness at the star y, no tied LHS term, and the coins at y are exactly the block terms S([N] minus E_b), all with coefficient 1. By Theorem 3.7, spec(C) = specA(C) = {d_N, 2d_N, ...}; the proof of Theorem 5.8, with a coordinate of denominator d_N in place of c*, gives an integrally irreducible summand with specA in d_N Z. The script also prints the cover data, which the paper does not print."""
import json
from fractions import Fraction as F

from hec import cover, cover_hypotheses, cover_point, den, identity_rhs, name, star_system, star_value, superbalanced

# Table 4: N -> (d_N, block size, s), and the number of blocks, which is N; the number of coordinates of c with denominator d_N is not in the table
PRINTED = {7: (4, 3, 4), 8: (6, 3, 3), 9: (19, 4, 5), 10: (40, 4, 6), 11: (126, 5, 5), 12: (318, 5, 5), 13: (861, 6, 5), 14: (2300, 6, 8), 15: (5836, 6, 7), 16: (22285, 7, 8)}


def main():
    data = json.load(open('data/denominator_lists.json'))
    print(' N   d_N  blocks  size  s  coordinates of c with denominator d_N')
    rows = []
    for n, (D0, dd, E, c, y) in sorted(data.items(), key=lambda t: int(t[0])):
        N = int(n)
        c = [F(t) for t in c]
        r = [sum(x for e, x in zip(E, c) if i in e) for i in range(N)]
        s = sum(c)
        assert all(t.denominator == 1 for t in r + [s])
        r = [int(t) for t in r]
        s = int(s)
        assert all(len(e) == dd for e in E)
        D = cover_hypotheses(E, N, y[:N])
        assert cover_point(E, r, s, N) == c, 'unique solution'
        assert all(0 <= t <= 1 for t in c), '(H4)'
        assert y[N] == sum(y[:N]) - 2 * D > 0 and min(y) > 0
        q, _, _ = cover(E, r, s, N)
        assert identity_rhs(E, r, N, c) == q and superbalanced(q, N) and star_value(q, y) == 0
        sup, coins, tied_lhs, _, _ = star_system(q, y, N)
        assert not tied_lhs and len(coins) == len(E) and all(q[m] == -1 for m in coins)
        assert set(coins) == {((1 << N) - 1) ^ sum(1 << i for i in e) for e in E}
        lcd = den(c)
        full = sum(t.denominator == D0 for t in c)
        assert lcd == D0 and full > 0 and (D0, dd, s) == PRINTED[N] and len(E) == N
        print(f'{N:2d} {D0:5d} {len(E):6d} {dd:5d} {s:2d} {full:4d}')
        rows.append((N, E, c, y, r))
    print('cover data (parties A, B, C, ... without O; all bounds 1):')
    for N, E, c, y, r in rows:
        d = den(c)
        print(f'  N = {N}: blocks {" ".join(name(sum(1 << i for i in e)) for e in E)}; c = ({",".join(str(x * d) for x in c)})/{d}; r = {r}; weights {y[:N]}, gamma_O = {y[N]}')
    print('PASS: all ten rows agree with Table 4; spec(C) = specA(C) = {d_N, 2d_N, 3d_N, ...} for each N = 7..16')


if __name__ == '__main__':
    main()
