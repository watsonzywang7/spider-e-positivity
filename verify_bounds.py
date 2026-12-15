"""Exact numerical checks for the revised paper. Run with Python 3.9+."""
from collections import defaultdict
from fractions import Fraction as F
from math import comb

if not __debug__:
    raise RuntimeError("Run without -O to enable assertions.")


def cost(s, x, p):
    assert x <= s <= F(2,5) and x <= F(1,3) and p <= F(4,5)
    return (F(5,4)*p + (2*x+s)*(1-p)/3 + F(3,4)*x*x + s*s/4
            + (s-x)**2/12 + (s-x)*x*x/12)


def Q_32(x, p):
    return (9*p + 3*x + 4*x*x)/(6+2*x)


def pos(q: F) -> F:
    return q if q > 0 else F(0)


def M_H(H: int, y: F) -> F:
    return (1 + y**4 / (1 + H * (1 - y))) / (1 + y)


def D_m(m: int, q: int) -> F:
    return F((m - 2 * q) ** 2 - m, m * (m - 1))


def P_diag_discrete(h: int, m_s: int, q: int, m_B: int) -> F:
    M = m_s + q
    assert M >= 7 and m_s >= 2 and q >= 2 and M + m_B == h
    P2 = (1 + max(D_m(M, q), F(1, M - 1))) / 2
    q2 = 1 - F(M * (M - 1), h * (h - 1))
    q34 = (
        F(
            4 * m_B * (m_B - 1) * (m_B - 2) * M
            + m_B * (m_B - 1) * (m_B - 2) * (m_B - 3),
            h * (h - 1) * (h - 2) * (h - 3),
        )
        if m_B >= 3
        else F(0)
    )
    return min(F(1), P2 + q2 * pos(F(q, M) - P2) + q34 * (1 - P2))


def verify_section_6():
    print("=== Section 6 (Lemma 6.3, Theorem 6.6, and Corollary 6.7) ===")
    # Lemma 6.3: m = 7, 8, 9 finite checks for (-S_3)_+ with 0 <= v <= m - 6, v = m (mod 2)
    for m, exp_S3 in [(7, F(3, 35)), (8, F(3, 28)), (9, F(2, 21))]:
        vals = [
            F((3 * m - 2) * v - v**3, m * (m - 1) * (m - 2))
            for v in range(m % 2, m - 5, 2)
        ]
        assert max(vals) == exp_S3 < F(1, m + 1)
    # Lemma 6.3: m = 10 threshold ((m-1)(m-2)/(m+1))^2 > 4 m
    assert F(9 * 8, 11) ** 2 > 4 * 10

    # Theorem 6.6: v = 1 endpoint constants at l = 2/7, M = 7
    l0 = F(2, 7)
    assert 2 * (1 - l0) * (F(1, 9) / l0 + F(7, 12)) == F(25, 18)
    assert (1 - l0) * F(25, 18) == F(125, 126) < 1

    # Corollary 6.7: a = 3, t >= 3
    E3 = {
        4: F(1, 2),
        5: F(1, 5),
        6: F(1, 5),
        7: F(1, 7),
        8: F(3, 28),
        9: F(2, 21),
        10: F(1, 15),
        11: F(1, 15),
        12: F(3, 55),
        13: F(7, 143),
    }
    for m, exp_E in E3.items():
        vals = [F((3 * m - 2) * v - v**3, m * (m - 1) * (m - 2)) for v in range(m % 2, m, 2)]
        assert max(vals) == exp_E

    # m >= 14 (t >= 13): 4 m (4m + 5)^2 < 9 (m - 1)^2 (m - 2)^2 at m = 14
    assert 4 * 14 * 61**2 == 208376 < 219024 == 9 * 13**2 * 12**2

    # t in {11, 12}: E(t + 1, 3) < 3 / (4t + 9)
    assert E3[12] == F(3, 55) < F(3, 53)
    assert E3[13] == F(7, 143) < F(3, 57)

    # 7 <= t <= 10: (9 E(t+3,3) + 6 E(t+2,3) + E(t+1,3)) / 16 < 3 / (4t + 9)
    for t, exp_bar in [
        (7, F(179, 2240)),
        (8, F(23, 336)),
        (9, F(79, 1320)),
        (10, F(179, 3432)),
    ]:
        bar_E = (9 * E3[t + 3] + 6 * E3[t + 2] + E3[t + 1]) / 16
        assert bar_E == exp_bar and bar_E < F(3, 4 * t + 9)

    A = F(3, 2)
    for t, h, exp_Q in [
        (3, 9, F(1599, 1600)),
        (4, 9, F(4311, 4340)),
        (5, 9, F(3555, 3584)),
        (6, 10, F(2987, 3024)),
    ]:
        y = F(t, 2 * h)
        P0 = (1 + E3[t + 3]) / 2
        P1 = (1 + E3[t + 2]) / 2
        P2 = (1 + E3[t + 1]) / 2
        Q = (A * A * P0 + 2 * A * y * P1 + F(t * (t - 1), 4 * h * (h - 1)) * P2) / (A + y)
        assert Q == exp_Q and Q < 1
    print("  Lemma 6.3, Theorem 6.6, and Corollary 6.7 exact bounds OK")


def verify_section_7():
    x = F(1, 6)
    assert Q_32(x, F(19, 30)) == F(284, 285) < 1
    assert cost(x, x, F(26, 35)) == F(1259, 1260) < 1
    join = F(2, 3)
    assert M_H(9, join) == (1+join**4/4)/(1+join) == F(17, 27)
    assert F(9, 16) < F(5, 8) < F(17, 27)
    g = lambda r: 1 - 2*r + 2*r*r
    assert max(g(F(2,5)), g(F(13,20))) < F(7,12)
    assert max(M_H(9, F(13,20)), F(17,27)) < F(19,30)
    assert F(7,12) + (F(3,5)-F(7,12))/2 + F(1,32) < F(19,30)
    for s, upper, expect in [(x, F(1661,2250), F(479,480)),
                              (F(2,5), F(739,1150), F(155891,162000))]:
        v = max(M_H(9, s + F(1,5)), F(17,27), g(s)+F(2,125),
                F(7,12)+F(2,5)*(F(5,12)-s)+F(2,125))
        p = F(97,120)-F(2,5)*s
        assert v == upper < p <= F(4,5)
        assert cost(s, x, p) == expect < 1
    f = F(7,20)
    assert (1 + f*F(9,14))/(2-f) == F(49,66) < F(26,35)
    assert max(M_H(9,f), F(17,27)) < F(26,35)
    assert f*(9*f-1)/8 == F(301,3200) > F(1,11)
    for y in [f, join]:
        assert 1+y**5-y**3*(1-y)/11 < F(26,35)*(1+y)
    assert F(3,4)*(F(9,8)**3-1) < F(1,3)
    for A, p, row in [
        (F(5,4), F(4,7), [F(11191,11340), F(65771,66528), F(55,56)]),
        (F(7,6), F(2,3), [F(4697,4860), F(41581,42768), F(35,36)]),
        (F(11,10), F(3,4), [F(7691,8100), F(3035,3168), F(77,80)])]:
        assert A*p > F(1,3)
        for y, answer in zip([join, F(5,6), F(1)], row):
            e = min((2-A)*(1-y), (F(3,2)-A)*(1-y)+F(1,12))
            assert (A+e+y**3*(A*p+e/3))/(1+y) == answer < 1
    print('Section 7: all thresholds and endpoint values passed.')


def block_check(s, X, q):
    # Multiply the transformed linear factors by convolution.
    def product(factors):
        coeff = {(0,0): F(1)}
        for a, c, d in factors:
            terms = {(0,0): 18*a+3*c+d, (1,0): 21*a+6*c+2*d,
                     (0,1): 6*a+c, (1,1): 7*a+2*c}
            new = defaultdict(F)
            for (i,j), v in coeff.items():
                for (k,l), w in terms.items():
                    new[i+k,j+l] += v*w
            coeff = new
        return coeff

    H = (1,0,0)
    b = [(1,-1,-i) for i in range(s)]
    D = product([H] + [(1,0,-i) for i in range(s+1)])
    full = product([(X,0,s*(F(7,4)-X)), (1,0,-s)] + b)
    earlier = product([H,(0,1,0),(0,1,-1)] + b[:-1])
    assert len(D) == (s+3)**2 and min(D.values()) > 0
    E = {ij: D[ij]-full[ij]-2*q*comb(s+1,2)*earlier[ij] for ij in D}
    return min(E[ij]/D[ij] for ij in D)


def verify_section_8_1():
    print("=== Section 8.1 (Theorem 8.1: t >= 3, x in (1/6, 2/7)) ===")
    # W-ratio upper bound: (2/7) * (1 + 3/3) = 4/7
    assert F(2, 7) * (1 + F(3, 3)) == F(4, 7)

    # Case 1: pair dominance at h >= 13, last-factor comparison, and endpoint bounds
    assert F(13 * 13 * 12, 11 * 3 * 2) == F(338, 11)
    assert F(338, 11) * F(1, 49) == F(338, 539) < 1 < F(9, 4)
    assert 27*(13-11) >= 11*(13-9)
    assert 3 * F(5, 6) ** 11 < F(125, 288) < F(1, 2)
    assert 3 * F(5, 7) ** 11 < F(81, 896) < F(1, 7)

    # Case 2: s = 1 bound and 2 <= s <= 4 bracket for 1/4 < x < 2/7
    assert (4 * F(2, 7) * F(5, 7)) / F(10, 11) == F(44, 49) < 1
    assert F(21, 23) * F(9, 11) ** 5 + F(2, 23) * F(9, 10) ** 5 < F(1, 2)


    # Earlier cuts, then the three uniform coefficient comparisons.
    assert F(2,3)+F(2,45) < F(3,4)
    assert F(3,4)+F(1,10)+F(1,50) < F(7,8)
    assert F(1,4)+F(1,5)+F(3,50) < F(7,8)
    for s,X,q,answer in [
        (2, F(37,28), F(1,2), F(13,2448)),
        (3, F(17,12), F(3,4), F(17,2592)),
        (4, F(35,24), F(7,8), F(479,31104))]:
        assert block_check(s,X,q) == answer > 0
        print("  Block length", s, "minimum ratio", answer)


def verify_section_8_2():
    print("=== Section 8.2 (t in {0, 1, 2}, 7 <= h <= 11) ===")
    # t = 0, (h, m) = (8, 3)
    for k, X, Y in [(2, F(37, 28), F(3, 2)), (3, F(17, 12), F(43, 33)), (4, F(3, 2), F(5, 4))]:
        th = F(k, 8)
        assert (X * Y) / (th * X + (1 - th) * Y) < F(11, 8)

    # t = 1, h in {7, 8}
    for h in (7, 8):
        r2 = h - 2
        assert F(r2, h * h) * (r2 * F(37, 28) + 3 + F(1, r2)) <= F(233, 224) < F(19, 18)
        assert F(3, 2) - F(9 * h - 3, 2 * h * h) < 1
        for k in range(2, h - 3):
            assert F(3 * k, 2 * h) + F(h - k, 2 * h * h) <= F(25, 32) < F(5, 6)

    # (h, t) = (7, 2)
    assert P_diag_discrete(7, 2, 5, 0) == F(7, 12)
    assert Q_32(F(2, 7), F(7, 12)) == F(1261, 1288) < 1
    assert F(2, 21) + F(2, 21) + F(1, 21) + F(1, 35) == F(4, 15)


    assert (2*F(12,11)+F(4,3)+3)/5 == F(43,33)
    for h in range(8,12):
        for k in range(2,h-2):
            if k == 2:
                bound = F(27,40) if h == 8 else F(7,10)
            elif k == 3:
                bound = F(16,25)
            elif k == 4 and h == 11:
                bound = F(5,8)
            else:
                bound = F(3,5)
            for q in range(2,h-k+1):
                P = F(h,2*(h-1)) if q == 2 else M_H(h,1-F(q,h))
                if k+q >= 7:
                    P = min(P,P_diag_discrete(h,k,q,h-k-q))
                assert P <= bound, (h,k,q,P,bound)
    assert cost(F(1,4), F(1,4), F(27,40)) == F(79,80) < 1
    assert cost(F(2,9), F(2,9), F(7,10)) == F(3211,3240) < 1
    assert cost(F(3,8), F(1,4), F(16,25)) == F(12659,12800) < 1
    assert cost(F(4,11), F(2,11), F(5,8)) == F(119249,127776) < 1
    assert Q_32(F(1,4), F(3,5)) == F(64,65) < 1
    print("  Section 8.2 (t in {0, 1}, (7, 2), and t = 2 on 8 <= h <= 11) OK")


if __name__ == "__main__":
    verify_section_6()
    verify_section_7()
    verify_section_8_1()
    verify_section_8_2()
    print("\nAll listed numerical checks passed.")

