"""The inequalities C_2 (3.16), C_3 (3.18), R_2 (5.10), R_3 (C.1), R_4 (C.2) and the sum C_2' + C_3' (C.3), as printed in the paper; the scripts compare what they compute with these. Parties are A, B, C, ..., and a set of parties stands for its entropy, as in the paper."""
from hec import parse

C2 = parse('2(AB+AC+BC+DE+DF+EF) + (AD+AE+AF+BD+BE+BF+CD+CE+CF) + (ABCDE+ABCDF+ABCEF+ABDEF+ACDEF+BCDEF) >= ABCD+ABCE+ABCF+ADEF+BDEF+CDEF + 5(A+B+C+D+E+F) + 3ABCDEF')

C3 = parse('2(AD+BE+CF) + 2(AG+BG+CG+DG+EG+FG) + (AB+AC+AE+AF+BC+BD+BF+CD+CE+DE+DF+EF) + (ABCDEG+ABCDFG+ABCEFG+ABDEFG+ACDEFG+BCDEFG) >= CEFG+ADFG+ABEG+BCFG+ACDG+BDEG + 6(A+B+C+D+E+F) + 8G + 4ABCDEFG')

R2 = parse('(AB+AC+AD+AE+AF+BC+BD+BE+BF+CD+CE+CF+DE+DF+EF) + ABC + DEF + (ABCDE+ABCDF+ABCEF+ABDEF+ACDEF+BCDEF) >= 4(A+B+C+D+E+F) + ABCD+ABCE+ABCF+ADEF+BDEF+CDEF + 3ABCDEF')

R3 = parse('(AB+AC+AD+AE+AF+AG+BC+BD+BE+BF+BG+CD+CE+CF+CG+DE+DF+DG+EF+EG+FG) + ADG + BEG + CFG + (ABCDEG+ABCDFG+ABCEFG+ABDEFG+ACDEFG+BCDEFG) >= 5(A+B+C+D+E+F+G) + ABEG+ACDG+ADFG+BCFG+BDEG+CEFG + 4ABCDEFG')

R4 = parse('AB + AC + AD + AE + AF + AG + BC + BD + BE + BF + 2BG + CD + CE + CF + CG + DE + 2DF + DG + EF + EG + FG + ABF + BCD + EFG + ABCEF + ABCDEF + ABCDEG + ABCDFG + ABCEFG + ABDEFG + ACDEFG + BCDEFG >= 5A + 6B + 5C + 6D + 5E + 6F + 6G + ABCE + ABCF + ABDF + AEFG + BCDG + BEFG + CDEF + 5ABCDEFG')

# C_2' with the private party G and C_3' with the private party H (Appendix C.4)
SUM8 = parse('3(AB+AC+BC+DE+DF+EF+AD+BE+CF) + 2(AE+AF+BD+BF+CD+CE) + 2(AG+BG+CG+DG+EG+FG) + 2(AH+BH+CH+DH+EH+FH) + (ABCDEG+ABCDFG+ABCEFG+ABDEFG+ACDEFG+BCDEFG) + (ABCDEH+ABCDFH+ABCEFH+ABDEFH+ACDEFH+BCDEFH) >= ABCDG+ABCEG+ABCFG+ADEFG+BDEFG+CDEFG + 3ABCDEFG + ABEH+ACDH+ADFH+BCFH+BDEH+CEFH + 4ABCDEFH + 13(A+B+C+D+E+F) + 9G + 8H')
