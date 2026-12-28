"""Proposition 5.11 and Table 1: spec = specA = {d, 2d, 3d, ...} for the integrally irreducible examples R_2, R_3, R_4, with d = 2, 3, 4.

Lower side: all Bell values vanish; at the star y of Table 1 the inequality is tight, no LHS term is tied, the star word z_y lies in the realizable domain, and the one-point polytope at z_y is a single point whose coin counts are the point c of the table, of least common denominator d; so k in specA forces d | k (Lemma 5.5). Upper side: R_d is a sum of instances of MMI with positive rational weights (data/mmi_sum_R*.json), and d R_d a sum of instances of MMI with nonnegative integer coefficients; with the map of MMI at k = 1 and Lemma B.1 this gives d in spec. Also the relations C_2 = R_2 + MMI(A:B:C) + MMI(D:E:F) and R_3 = C_3 - MMI(A:D:G) - MMI(B:E:G) - MMI(C:F:G) of Section 5, and R_4 printed in full."""
import json
from fractions import Fraction as F
from itertools import combinations

from hec import comb, den, fmt, forced_point, mask, mmi, name, realizable, star_value, star_word, superbalanced, terms
from inequalities import C2, C3, R2, R3, R4

# Table 1: inequality, N, (L, R), star y (last entry O), the coins in the order of the table with the point c; d; and the numbers of distinct and of counted instances of MMI in R_d and d R_d (Proposition 5.11 and Appendix D)
TABLE = {
    'R_2': (R2, 6, (23, 13), [1] * 6 + [2], {'ABCD': F(1, 2), 'ABCE': F(1, 2), 'ABCF': F(1, 2), 'ADEF': F(1, 2), 'BDEF': F(1, 2), 'CDEF': F(1, 2)}, 2, (20, 20)),
    'R_3': (R3, 7, (30, 14), [1] * 8, {'CEFG': F(1, 3), 'ADFG': F(1, 3), 'ABEG': F(1, 3), 'BCFG': F(1, 3), 'ACDG': F(1, 3), 'BDEG': F(1, 3)}, 3, (35, 45)),
    'R_4': (R4, 7, (32, 15), [1] * 8, {'ABDF': F(1, 4), 'ABCF': F(1, 2), 'BEFG': F(1, 4), 'ABCE': F(3, 4), 'AEFG': F(1, 2), 'CDEF': F(1, 2), 'BCDG': F(1, 4)}, 4, (38, 68)),
}


def is_mmi(m, N):
    """m equals MMI(X:Y:Z) for disjoint X, Y, Z found among its negative terms up to complement in V"""
    f = (1 << (N + 1)) - 1
    neg = [k for k, c in m.items() if c < 0]
    for tr in combinations(neg, 3):
        for fl in range(8):
            s = [t if not fl >> i & 1 else f ^ t for i, t in enumerate(tr)]
            if s[0] & s[1] or s[0] & s[2] or s[1] & s[2]:
                continue
            if mmi(s[0], s[1], s[2], N) == m:
                return True
    return False


def main():
    assert C2 == comb((1, R2), (1, mmi(mask('A'), mask('B'), mask('C'), 6)), (1, mmi(mask('D'), mask('E'), mask('F'), 6)))
    assert R3 == comb((1, C3), (-1, mmi(mask('A'), mask('D'), mask('G'), 7)), (-1, mmi(mask('B'), mask('E'), mask('G'), 7)), (-1, mmi(mask('C'), mask('F'), mask('G'), 7)))
    print('C_2 = R_2 + MMI(A:B:C) + MMI(D:E:F) and R_3 = C_3 - MMI(A:D:G) - MMI(B:E:G) - MMI(C:F:G)')
    print(f'R_4 = {fmt(R4)}')
    for label, (q, N, LR, y, coins, d, counts) in TABLE.items():
        assert superbalanced(q, N) and terms(q) == LR and star_value(q, y) == 0
        lhs = [m for m, c in q.items() if c > 0]
        Y = sum(y)
        weight = lambda m: sum(y[i] for i in range(N) if m >> i & 1)
        assert not any(2 * weight(m) == Y for m in lhs), 'no tied LHS term'
        z = star_word(q, y)
        assert realizable(z, lhs)
        p, inside = forced_point(q, z, y, N)
        assert inside
        tied = {name(m): v for m, v in p.items() if 2 * weight(m) == Y}
        assert tied == coins and den(tied.values()) == d and den(p.values()) == d
        assert all(q[mask(k)] == -1 for k in coins), 'coins of coefficient 1'
        print(f'{label}: N = {N}, L = {LR[0]}, R = {LR[1]}, all Bell values 0; star y_i = 1, y_O = {y[N]}: tight, no tied LHS term, star word of {len(z)} terms in the realizable domain')
        print('  one-point polytope at the star word: a single point; coins (coefficient 1) with their counts ' + ', '.join(f'{k} {tied[k]}' for k in coins) + f'; least common denominator {d}, so specA({label}) is contained in {d}Z')
        data = json.load(open(f'data/mmi_sum_{label.replace("_", "")}.json'))
        parts = [(F(c), {int(a): b for a, b in m.items()}) for m, c in data]
        assert all(is_mmi(m, N) for _, m in parts) and all(c > 0 and (d * c).denominator == 1 for c, _ in parts)
        assert comb(*parts) == q
        assert (len(parts), sum(d * c for c, _ in parts)) == counts
        print(f'  {label} = sum of {len(parts)} distinct instances of MMI with weights {sorted({str(c) for c, _ in parts}, key=F)}; {d} {label} = sum of {sum(d * c for c, _ in parts)} instances of MMI counted with multiplicity')
        print(f'  so spec({label}) = specA({label}) = {{{d}, {2 * d}, {3 * d}, ...}}')
    print('PASS: spec = specA = {2, 4, 6, ...}, {3, 6, 9, ...}, {4, 8, 12, ...} for R_2, R_3, R_4, with the stars, coins and points c of Table 1')


if __name__ == '__main__':
    main()
