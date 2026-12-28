"""A second, independently written checker of the plain certificates of Lemma B.3 (format in plain_certificate.py): entropies by its own min cuts with numpy, ranks modulo a prime, its own Smith normal form, and the solution space of the vanishing rows by fraction-free column elimination instead of nullspaces. It accepts chains whose steps are leaves, which is the case for all certificates here."""
import json
import sys
from math import gcd

import numpy as np


def smith(M):
    """invariant factors (nonzero) of an integer matrix, plain elimination"""
    A = [list(map(int, r)) for r in M]
    out = []
    while A and A[0]:
        best = None
        for i, r in enumerate(A):
            for j, x in enumerate(r):
                if x and (best is None or abs(x) < best[0]):
                    best = (abs(x), i, j)
        if best is None:
            break
        while True:
            _, i, j = best
            A[0], A[i] = A[i], A[0]
            for r in A:
                r[0], r[j] = r[j], r[0]
            p = A[0][0]
            ok = True
            for r in A[1:]:
                q = r[0] // p
                if q:
                    for c in range(len(r)):
                        r[c] -= q * A[0][c]
                if r[0]:
                    ok = False
            for c in range(1, len(A[0])):
                q = A[0][c] // p
                if q:
                    for r in A:
                        r[c] -= q * r[0]
                if A[0][c]:
                    ok = False
            if ok:
                bad = [(abs(x), i, 0) for i, r in enumerate(A) if i for x in r if x % p]
                if not bad:
                    break
                i = bad[0][1]
                for c in range(len(A[0])):
                    A[0][c] += A[i][c]
            best = min((abs(x), i, j) for i, r in enumerate(A) for j, x in enumerate(r) if x and (i == 0 or j == 0))
        out.append(abs(p))
        A = [r[1:] for r in A[1:]]
    return out


def check(d):
    N = d['N']
    n = (1 << N) - 1
    q = d['q']

    def cut(nv, edges):
        nb = nv - N - 1
        st = np.arange(1 << nv, dtype=np.int64)
        c = np.zeros(1 << nv, dtype=np.int64)
        for a, b, w in edges:
            assert isinstance(w, int) and w >= 0 and 0 <= a < nv and 0 <= b < nv and a != b
            c += w * (((st >> a) ^ (st >> b)) & 1)
        c = c.reshape(1 << nb, 2, 1 << N)[:, 0, :].min(0)  # O (bit N) not in T
        assert c[0] == 0
        return c[1:]

    def vecof(g):
        b, w = g[0], g[1]
        if isinstance(b, list):
            assert b[0] == 'G'
            return cut(b[1], b[2])
        ed = [(i, N + 1 + j) for i in range(N + 1) for j in range(b)] + [(N + 1 + i, N + 1 + j) for i in range(b) for j in range(i)]
        assert len(ed) == len(w)
        return cut(N + 1 + b, [(a, c, int(x)) for (a, c), x in zip(ed, w)])

    T = np.array([vecof(g) for g in d['tight']])
    qn = np.array(q)
    assert (T @ qn == 0).all()
    B = np.array(d['basis'], dtype=object)
    k = len(B)
    assert not np.any(T.astype(object) @ B.T)

    def rankmod(M, p):
        A = np.array([[int(x) % p for x in r] for r in M], dtype=np.int64)
        r = 0
        for c in range(A.shape[1]):
            nz = np.nonzero(A[r:, c])[0]
            if len(nz) == 0:
                continue
            i = r + nz[0]
            A[[r, i]] = A[[i, r]]
            A[r] = A[r] * pow(int(A[r, c]), -1, p) % p
            o = np.nonzero(A[:, c])[0]
            o = o[o != r]
            A[o] = (A[o] - np.outer(A[o, c], A[r])) % p
            r += 1
            if r == len(A):
                break
        return r

    P = 1000003
    assert rankmod(T, P) + k == n and rankmod(B, P) == k  # rank over Q >= rank mod p, and rank + k <= n
    assert smith(B.tolist()) == [1] * k, 'saturated'
    Rv = []
    for g in d['rows']:
        s = vecof(g)
        gg = g[2]
        assert gg > 0 and not np.any(s % gg)
        Rv.append(s // gg)
    Rv = np.array(Rv)
    v = [int(x) for x in Rv @ qn]
    assert v == d['v'] and min(v) >= 0
    R = Rv.astype(object) @ B.T
    m = len(R)
    state = {'W': R.copy(), 'leaves': 0}

    def addzero(j):
        """restrict the remaining solution space to row j = 0 (fraction-free column elimination)"""
        W = state['W']
        r = W[j]
        nz = [c for c in range(W.shape[1]) if r[c]]
        if not nz:
            return
        p = min(nz, key=lambda c: abs(r[c]))
        pv = r[p]
        pc = W[:, p].copy()
        for c in nz:
            if c != p:
                g = gcd(int(pv), int(r[c]))
                W[:, c] = W[:, c] * (pv // g) - pc * (r[c] // g)
                h = 0
                for x in W[:, c]:
                    h = gcd(h, int(x))
                    if h == 1:
                        break
                if h > 1:
                    W[:, c] //= h
        state['W'] = np.delete(W, p, 1)

    def tree(t, lo, up):
        assert t[0] == 'F', 'this checker accepts leaves only'
        assert all(type(y) is int for _, y in t[1])
        comb = sum(y * R[i] for i, y in t[1])
        assert not np.any(comb)
        assert sum(max(y * lo[i], y * up[i]) for i, y in t[1]) < 0
        state['leaves'] += 1

    i0 = d['i0']
    assert v[i0] == 1
    up = list(v)
    lo = [0] * m
    up[i0] = 0
    addzero(i0)
    for i, t in d['chain']:
        W = state['W']
        z = ~np.any(W != 0, axis=1) if W.shape[1] else np.ones(m, bool)
        for j in np.nonzero(z)[0]:
            up[j] = 0
        l2 = list(lo)
        l2[i] = 1
        tree(t, l2, up)
        up[i] = 0
        addzero(i)
    assert state['W'].shape[1] == 0
    return dict(N=N, tight=len(T), dim=k, rows=m, leaves=state['leaves'])


if __name__ == '__main__':
    print('certificate accepted:', check(json.load(open(sys.argv[1]))))
