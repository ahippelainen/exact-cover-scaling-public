"""Appendix C.4: the sum C_2' + C_3' on N = 8 parties, equal to (C.3), and the sum Q_16 on N = 16 parties.

Each summand a lives on P_a = the shared parties and its private parties; the data files give its blocks, point c, demands r, total s and private parties. The shared parties carry weight 1 and the private parties weight D_a + 1 > D_a, the weights of Appendix C.4 (3 for G and 4 for H at N = 8, 6 for Q_16), which the data files do not store. Checked exactly for every summand: (H1)-(H3), the stored c in the box and the unique point of the cover polytope, the identity (3.8); for every pair a != a': the condition (6.2) of Theorem 6.1, gamma^a(P_a minus P_a') > D_a; for the sum Q: no set is an LHS term of one summand and an RHS term of another, superbalance, greatest common divisor 1, the numbers of terms; at each word zhat_a (in the realizable domain of Q) the one-point polytope of Q is a single point whose coordinates on the block terms S(P_a minus E^a_b) are the stored c, so k in specA(Q) forces den(c^a) | k for every a. With Theorem 6.1, spec(Q) = specA(Q) = {K, 2K, ...} with K the least common multiple of the den(c^a). The script also prints the cover data of Q_16, which the paper does not print."""
import json
from fractions import Fraction as F
from itertools import combinations
from math import lcm, prod

from hec import cover, cover_hypotheses, cover_point, comb, coefficient_gcd, den, fmt, forced_point, identity_rhs, name, realizable, superbalanced, terms
from inequalities import SUM8


def instance(path):
    d = json.load(open(path))
    N = d['N']
    summands = []
    for z in d['summands']:
        p = len(z['r'])
        P = list(range(p)) + list(z['H'])
        E = z['E']
        n = len(P)
        r = z['r'] + [0] * len(z['H'])
        g = [1] * p + [len(E[0]) + 1] * len(z['H'])
        D = cover_hypotheses(E, n, g)
        c = cover_point(E, r, z['s'], n)
        assert c == [F(t) for t in z['c']], 'stored point is the unique point'
        assert all(0 <= t <= 1 for t in c), '(H4)'
        assert z['v'] == den(c) and z['d'] == len(E[0])
        q, _, _ = cover(E, r, z['s'], n)
        assert identity_rhs(E, r, n, c) == q
        glob = lambda m, P=P, n=n: sum(1 << P[i] for i in range(n) if m >> i & 1)
        summands.append(dict(P=P, E=E, r=r, c=c, g=g, D=D, q={glob(m): v for m, v in q.items()}, glob=glob, n=n, private=z['H']))
    for a in summands:
        for b in summands:
            if a is not b:
                assert sum(a['g'][i] for i, u in enumerate(a['P']) if u not in b['P']) > a['D'], 'condition (6.2)'
    Q = comb(*[(1, s['q']) for s in summands])
    assert not any(s['q'].get(m, 0) > 0 and t['q'].get(m, 0) < 0 for s in summands for t in summands for m in Q), 'a set on both sides'
    assert superbalanced(Q, N) and coefficient_gcd(Q) == 1
    lhs = [m for m, v in Q.items() if v > 0]
    dens = []
    for s in summands:
        n = s['n']
        word = {s['glob'](((1 << n) - 1) ^ (1 << i)) for i in range(n) if s['r'][i] > 0}
        assert realizable(word, lhs)
        y = [0] * (N + 1)
        for i, u in enumerate(s['P']):
            y[u] = s['g'][i]
        y[N] = sum(s['g']) - 2 * s['D']
        pt, inside = forced_point(Q, word, y, N)
        assert inside
        blocks = [s['glob'](((1 << n) - 1) ^ sum(1 << i for i in e)) for e in s['E']]
        assert [pt[m] for m in blocks] == s['c']
        dens.append(den(pt.values()))
        assert dens[-1] == den(s['c'])
    assert int(d['lcm']) == lcm(*dens)
    return Q, N, summands, dens


def main():
    Q, N, S, dens = instance('data/sum_N8.json')
    assert Q == SUM8 and terms(Q) == (39, 22) and dens == [2, 3]
    assert [s['D'] for s in S] == [2, 3] and [s['g'][-1] for s in S] == [3, 4]
    print(f"N = 8: C_2' on A..F and G (D_1 = {S[0]['D']}, gamma_G = {S[0]['g'][-1]}), C_3' on A..F and H (D_2 = {S[1]['D']}, gamma_H = {S[1]['g'][-1]}); (6.2) holds; the sum equals (C.3), L = 39, R = 22, superbalanced, greatest common divisor 1, no set on both sides")
    print(f'  {fmt(Q)}')
    print(f'  words zhat_1, zhat_2: the one-point polytopes of the sum are single points with denominators {dens}; spec = specA = {{6, 12, 18, ...}}')
    Q, N, S, dens = instance('data/sum_N16.json')
    k = lcm(*dens)
    assert N == 16 and terms(Q) == (230, 136) and len(S) == 10 and dens == [71, 73, 79, 83, 85, 89, 91, 93, 101, 118]
    private = [frozenset(s['P'][11:]) for s in S]
    assert all(s['P'][:11] == list(range(11)) for s in S) and set(private) == {frozenset(t) for t in combinations(range(11, 16), 2)}
    assert all(len(s['E']) == 11 and all(len(e) == 5 and max(e) < 11 for e in s['E']) and s['D'] == 5 and s['g'][11:] == [6, 6] for s in S)
    assert k == prod(dens) == 25931225797363032510 and k > 16 ** 16
    print('Q_16: 11 shared parties A..K, five private parties L, M, N, P, Q, ten summands, one for each two-element set of private parties, each with eleven blocks of five shared parties, all bounds 1; weights 1 on the shared and 6 on the private parties, D_a = 5; (6.2) holds for all pairs')
    print('  L = 230, R = 136, superbalanced, greatest common divisor 1, no set on both sides')
    print(f'  denominators {dens}, pairwise coprime; at each of the ten words zhat_a the one-point polytope of the sum is a single point with that denominator')
    print(f'  k_min(Q_16) = k_min^A(Q_16) = {k} > 16^16 = {16 ** 16}')
    print('  cover data of Q_16 (shared parties A..K, numbered 0..10 in the data file):')
    for s in S:
        dd = den(s['c'])
        print(f'    private {"".join(name(1 << u) for u in s["private"])}: blocks {" ".join(name(sum(1 << i for i in e)) for e in s["E"])}; c = ({",".join(str(x * dd) for x in s["c"])})/{dd}; r = {s["r"][:11]}')
    print('PASS: C_2\' + C_3\' with spec = specA = {6, 12, 18, ...}; Q_16 with least scaling 25931225797363032510')


if __name__ == '__main__':
    main()
