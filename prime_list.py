"""Lemma 6.6 and Table 2: the list for l = 7 and q = 11. The slopes e of (6.5) of the blocks b_1..b_7 and b_*, the windows W_i, the five partitions of the set of blocks into parts (the parties) with F = {b_1, b_3, b_5, b_7}, the point c = (e mod 11)/11, the integral demands r and total s, the uniqueness of the solution, and C(E,r) with the blocks E_b = the parties that contain b. By Theorem 3.7, spec(C) = specA(C) = {11, 22, 33, ...}."""
from fractions import Fraction as F

from hec import cover, cover_hypotheses, cover_point, identity_rhs, superbalanced, terms

PRINTED_E = [1, -1, 1, -2, 3, -4, 6, -4]
PRINTED_11C = [1, 10, 1, 9, 3, 7, 6, 7]
# Table 2: for each partition its parties (blocks b_1..b_7 as 1..7, b_* as 8) with their demands
PRINTED_PARTITIONS = [
    [({1, 3, 4}, 1), ({2, 5, 6, 7, 8}, 3)],
    [({2, 4, 5}, 2), ({1, 3, 6, 7, 8}, 2)],
    [({3, 5, 6}, 1), ({1, 2}, 1), ({4, 7, 8}, 2)],
    [({4, 6, 7}, 2), ({2, 3}, 1), ({1, 5, 8}, 1)],
    [({1, 3, 5, 7}, 1), ({2, 4, 6, 8}, 3)],
]


def main():
    l, q = 7, 11
    e = [0, 1, -1, 1]
    for i in range(4, l + 1):
        e.append(-(e[i - 1] + e[i - 3]))
    e = e + [-sum(e)]  # index l + 1 is the block b_*
    assert e[1:] == PRINTED_E
    assert e[l] < q <= sum(x for x in e[1:l + 1] if x > 0)
    block = lambda i: 'b_*' if i == l + 1 else f'b_{i}'
    parts = []
    for j in range(4):
        ps = [[i, i - 1, i - 3] for i in range(4, l + 1) if i % 4 == j]  # the windows W_i
        ps += {2: [[1, 2]], 3: [[2, 3]]}.get(j, [])
        used = sum(ps, [])
        assert len(set(used)) == len(used)
        ps.append([i for i in range(1, l + 2) if i not in used])
        parts.append(ps)
    Fset = [i for i in range(1, l + 1) if e[i] > 0]
    assert sum(e[i] for i in Fset) == q
    parts.append([Fset, [i for i in range(1, l + 2) if i not in Fset]])
    c = [F(x % q, q) for x in e[1:]]
    assert [int(x * q) for x in c] == PRINTED_11C
    assert [[(set(p), sum(c[i - 1] for i in p)) for p in ps] for ps in parts] == PRINTED_PARTITIONS
    parties = [p for ps in parts for p in ps]
    N = len(parties)
    assert N == l + 5 == 12
    print(f'slopes e = {e[1:]} (b_1..b_7, b_*); 11c = {PRINTED_11C}; p = {N} parties')
    for j, ps in enumerate(parts):
        print(f'  partition {"fifth" if j == 4 else f"j = {j}"}: ' + '; '.join('{' + ','.join(block(i) for i in sorted(p)) + f'}} slope sum {sum(e[i] for i in p)}, r = {sum(c[i - 1] for i in p)}' for p in ps))
    E = [[k for k, p in enumerate(parties) if i in p] for i in range(1, l + 2)]
    r = [sum(c[i - 1] for i in p) for p in parties]
    s = sum(c)
    assert all(x.denominator == 1 for x in r + [s])
    r = [int(x) for x in r]
    s = int(s)
    assert s == 4
    D = cover_hypotheses(E, N, [1] * N)
    assert D == 5 and all(len(x) == D for x in E)
    assert cover_point(E, r, s, N) == c, 'unique solution'
    cq, _, _ = cover(E, r, s, N)
    assert superbalanced(cq, N) and identity_rhs(E, r, N, c) == cq
    L, R = terms(cq)
    print(f'  every block lies in exactly {D} parties; blocks distinct; (H1)-(H3) with gamma = 1, D = {D}, Gamma = {N}; total s = {s}; c is the unique solution of the equations of the cover polytope, with c_1 = 1/11')
    print(f'  C(E,r): N = {N}, L = {L}, R = {R}, superbalanced, the identity (3.8) holds; spec = specA = {{11, 22, 33, ...}}')
    print('PASS: the list for l = 7 and q = 11 agrees with Table 2 and gives spec = specA = {11, 22, 33, ...}')


if __name__ == '__main__':
    main()
