# Exact covers and contraction scaling: code

Code and certificates for the computations in the paper *Exact covers and the least scaling of contraction proofs of holographic entropy inequalities*. Each script reproduces the numbers of the statements listed next to it; numbers refer to the paper, and Appendix D of the paper describes the computations.

Paper: [hexagon:2612.10273](https://hexagonmath.org/2612.10273)

| Script | Reproduces |
|---|---|
| `cover_inequalities.py` | Examples 3.15 and 3.17, (3.16) and (3.18): $C(E,r)$ built from the cover data by (3.3) and (3.4) and equal to the printed $C_2$ ($L=21$, $R=13$) and $C_3$ ($L=27$, $R=14$); (H1)–(H4) of Definition 3.1; the identity (3.8); superbalance; the pieces $T(W)$ and $U_i$ of (3.5) as sums of instances of MMI (Lemma 3.6); the single point $c=\frac12$, $c=\frac13$ of the cover polytope (Figure 1); the word $\hat z$ in the realizable domain and its one-point polytope (3.12), a single point with denominator $2$, $3$ |
| `single_inequality.py` | Appendix C.2 and Table 3: for a given $\pm1$ matrix $B$ (default: the example $\ell=5$, $N=16$) the construction of Section 4.1, with the blocks and their paddings, $\lambda$ of Lemma 4.5, the point $c$, $s=4$ and $r$ of (4.7); (H1)–(H3); (4.4) on every block and (4.9), with $c_0=\frac15$ and $\mathrm{den}(c_0)=5\ge\xi(B)/2$; superbalance, tightness at the star of the weights with no tied LHS term and the fifteen block terms as coins; every entry of Table 3 |
| `denominator_table.py` | Table 4: for the stored cover data with $N=7,\dots,16$, (H1)–(H4), integral demands, the unique point $c$ of the cover polytope, its least common denominator $d_N$, the block size, $s$ and the number $N$ of blocks; the identity (3.8), superbalance, tightness at the star of the weights with no tied LHS term and the block terms as coins; prints the cover data |
| `spectra.py` | Proposition 5.11 and Table 1, the spectra $\{2,4,6,\dots\}$, $\{3,6,9,\dots\}$, $\{4,8,12,\dots\}$ of $R_2$, $R_3$, $R_4$, with $R_2$, $R_3$, $R_4$ as in (5.10), (C.1), (C.2): Bell values, the stars, the star words and the point $c$ of the coin counts; $R_d$ as a sum of $20$, $35$, $38$ distinct instances of MMI and $dR_d$ as a sum of $20$, $45$, $68$ instances counted with multiplicity; the relations of $R_2$ to $C_2$ and of $R_3$ to $C_3$ |
| `irreducibility.py` | Proposition 5.11, integral irreducibility of $R_2$, $R_3$, $R_4$: the certificates of Lemma B.3 (chains of $31$, $53$, $61$ rows on lattices of rank $32$, $54$, $62$), each checked by two separately written checkers |
| `sums.py` | Appendix C.4 with Theorem 6.1: $C_2'+C_3'$ equal to (C.3), $L=39$, $R=22$, spectra $\{6,12,18,\dots\}$; $Q_{16}$ with the denominators $71,\dots,118$ and $k_{\min}=25931225797363032510>16^{16}$; the condition (6.2), superbalance, greatest common divisor $1$, and the single point of the one-point polytope at each word $\hat z_a$; prints the cover data of $Q_{16}$ |
| `prime_list.py` | Lemma 6.6 and Table 2, the list for $\ell=7$ and $q=11$: the slopes (6.5), the five partitions with their demands, the point $c=\frac1{11}(1,10,1,9,3,7,6,7)$ with $s=4$, uniqueness, (H1)–(H3), superbalance and (3.8) for the cover inequality on $12$ parties, whose spectra are $\{11,22,33,\dots\}$ |

`hec.py` holds the definitions the scripts share (inequalities as integer vectors, the pieces, $C(E,r)$, stars, one-point polytopes, the realizable domain), and `inequalities.py` the inequalities (3.16), (3.18), (5.10), (C.1), (C.2) and (C.3) as printed in the paper. `plain_certificate.py` and `plain_certificate_second.py` are two separately written checkers of the certificates of Lemma B.3; each can also be run on one certificate, for example `python plain_certificate.py data/plain_R2.json`. The format of the certificates is described at the top of `plain_certificate.py`. In the code, parties are named A, B, C, … with the letter O left out, since O is the purifier.

Each script prints the computed numbers and ends with a line `PASS: ...`, with exit status 0; a failed check stops it with an assertion error. Every check is exact, in integers and rational numbers. The cover data of Table 4 and of $Q_{16}$, the stars of Table 1, the decompositions into instances of MMI and the certificates were found by computer searches; the scripts check each of them directly against the definitions, so how they were found plays no role.

The paper and this code were produced by large language models; the paper's introduction states how, and what has and has not been checked.

## Data

`data/denominator_lists.json`: for each $N$ the list `[d_N, block size, blocks, point c, weights y]`, parties numbered from $0$, the last entry of `y` the weight of O. `data/sum_N8.json`, `data/sum_N16.json`: per summand the blocks `E`, the point `c`, its denominator `v`, the block size `d`, the demands `r` of the shared parties (numbered from $0$), the total `s` and the private parties `H`; `lcm` is the least common multiple of the denominators. `data/mmi_sum_R*.json`: $R_d$ as a list of instances of MMI with rational weights. `data/plain_R*.json`: the certificates.

## Running

Python 3.12 (tested with 3.12.3) with the versions in `requirements.txt`. From this folder:

```
pip install -r requirements.txt
python cover_inequalities.py
python single_inequality.py
python denominator_table.py
python spectra.py
python irreducibility.py
python sums.py
python prime_list.py
```

## License

MIT, see `LICENSE`.
