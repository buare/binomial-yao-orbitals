"""規則三：電子互斥的整數係數，全部由二項式係數算出。

第 a 爻（a = 0..2l，由初爻起）對應 (x+y)^(2l) 的第 a 項。
R(a,b) = sum_t (-1)^t C(2l-k,t) C(k,a-t) C(k,b-t)
"""
from fractions import Fraction
from math import comb, gcd


def _c(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def R(l, k, a, b):
    return sum((-1) ** t * _c(2 * l - k, t) * _c(k, a - t) * _c(k, b - t) for t in range(2 * l - k + 1))


# 整體正負號沿用光譜學慣例；它在能量中會抵消，不影響結果。
_SIGN = {(1, 2): 1, (2, 2): -1, (2, 4): 1, (3, 2): -1, (3, 4): 1, (3, 6): -1}


def coefficients(l, k):
    """回傳 (w, s)：每爻的權重，以及同卦內每對陽爻的值。"""
    h = range(2 * l + 1)
    raw = [Fraction((-1) ** a * R(l, k, a, a), comb(2 * l, a)) for a in h]
    den = 1
    for r in raw:
        den = den * r.denominator // gcd(den, r.denominator)
    ints = [int(r * den) for r in raw]
    c = Fraction(den, gcd(*ints)) * _SIGN[l, k]
    w = [int(r * c) for r in raw]

    def exchange(a, b):
        if abs(a - b) > k:
            return 0
        return c * c * comb(2 * k, k) * Fraction(R(l, k, a, b) ** 2, comb(2 * k, k + a - b) * comb(2 * l, a) * comb(2 * l, b))

    s = [[0 if a == b else w[a] * w[b] - exchange(a, b) for b in h] for a in h]
    assert all(Fraction(v).denominator == 1 for row in s for v in row)
    return w, [[int(v) for v in row] for row in s]
