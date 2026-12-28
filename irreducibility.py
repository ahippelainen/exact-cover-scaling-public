"""Proposition 5.11, integral irreducibility of R_2, R_3, R_4: each has a certificate of Lemma B.3, checked by two separately written checkers after its vector has been compared with the inequality as transcribed in inequalities.py."""
import json

import plain_certificate
import plain_certificate_second
from spectra import TABLE

# Appendix D: rank of the lattice, rows in the chain
PRINTED = {'R_2': (32, 31), 'R_3': (54, 53), 'R_4': (62, 61)}


def main():
    for label, (q, N, *_) in TABLE.items():
        d = json.load(open(f"data/plain_{label.replace('_', '')}.json"))
        assert d['N'] == N and d['q'] == [q.get(T, 0) for T in range(1, 1 << N)], 'certificate is for the inequality of inequalities.py'
        first = plain_certificate.check(d)
        print(f'{label}, first checker: ', first, flush=True)
        second = plain_certificate_second.check(d)
        print(f'{label}, second checker:', second, flush=True)
        assert (first['dim'], first['chain']) == (second['dim'], second['leaves']) == PRINTED[label]
    print('PASS: all three certificates accepted by both checkers, with the lattice ranks and chain lengths of Appendix D; R_2, R_3, R_4 are integrally irreducible')


if __name__ == '__main__':
    main()
