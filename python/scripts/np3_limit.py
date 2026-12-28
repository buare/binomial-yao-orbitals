"""np3 的 (2P-2D) : (2D-4S)，核電荷 Z 很大、不計相對論的極限。需要 numpy 與 sympy。

同一個 n 的 s、p、d 軌域在這個極限同能量，所以最外層五個電子的全部同宇稱狀態一起對角化。
內層填滿的電子以平均排斥列入。沒有可調參數。

    python np3_limit.py          # n = 2 得 0.4933，n = 3 得 0.5952
"""
import itertools
from functools import lru_cache
from math import comb, factorial, sqrt

import numpy as np
from sympy.physics.wigner import wigner_3j


def _radial(n, l):
    """類氫徑向函數（Z = 1）：多項式係數與指數。"""
    c = [0.0] * (n + 1)
    for k in range(n - l):
        c[l + k] = (-1) ** k * comb(n + l, n - l - 1 - k) / factorial(k) * (2 / n) ** (l + k)
    norm = sqrt((2 / n) ** 3 * factorial(n - l - 1) / (2 * n * factorial(n + l)))
    return [x * norm for x in c], 1 / n


@lru_cache(None)
def slater(k, a, b, c, d):
    """徑向積分 R^k(ab, cd)，逐項積分。"""
    (pa, xa), (pb, xb), (pc, xc), (pd, xd) = (_radial(*t) for t in (a, b, c, d))

    def half(f, A, g, B):
        total = 0.0
        for i, x in enumerate(f):
            for j, y in enumerate(g):
                if x * y == 0:
                    continue
                p, q = j + 2 + k, i + 1 - k
                s = factorial(q) / A ** (q + 1) - sum(
                    B ** m / factorial(m) * factorial(q + m) / (A + B) ** (q + m + 1) for m in range(p + 1))
                total += x * y * factorial(p) / B ** (p + 1) * s
        return total

    f, g = np.convolve(pa, pc), np.convolve(pb, pd)
    return half(f, xa + xc, g, xb + xd) + half(g, xb + xd, f, xa + xc)


@lru_cache(None)
def _c(k, l, m, lp, mp):
    if (l + lp + k) % 2 or abs(m - mp) > k or not abs(l - lp) <= k <= l + lp:
        return 0.0
    return (-1) ** m * sqrt((2 * l + 1) * (2 * lp + 1)) * float(
        wigner_3j(l, k, lp, 0, 0, 0) * wigner_3j(l, k, lp, -m, m - mp, mp))


def _two(a, b, c, d):
    if a[3] != c[3] or b[3] != d[3] or a[2] + b[2] != c[2] + d[2]:
        return 0.0
    total = 0.0
    for k in range(2 * max(a[1], b[1], c[1], d[1]) + 1):
        x = _c(k, a[1], a[2], c[1], c[2]) * _c(k, d[1], d[2], b[1], b[2])
        if x:
            total += x * slater(k, a[:2], b[:2], c[:2], d[:2])
    return total


def _orbitals(n):
    return [(n, l, m, s) for l in range(n) for m in range(-l, l + 1) for s in (1, -1)]


def levels(n):
    """回傳 (4S, 2D, 2P)，單位 Z Hartree，只含電子互斥。"""
    so = _orbitals(n)
    core = [o for m in range(1, n) for o in _orbitals(m)]
    N = len(so)
    h = [sum(_two(a, c, a, c) - _two(a, c, c, a) for c in core) for a in so]
    pairs = {}
    for k, l in itertools.permutations(range(N), 2):
        pairs[k, l] = [(i, j, v) for i, j in itertools.permutations(range(N), 2)
                       if abs(v := _two(so[i], so[j], so[k], so[l])) > 1e-14]
    # 總方向 0、總自旋 1/2、奇宇稱：4S、2D、2P 都在這一格
    codes = [d for d in itertools.combinations(range(N), 5)
             if sum(so[i][2] for i in d) == 0 and sum(so[i][3] for i in d) == 1 and sum(so[i][1] for i in d) % 2]
    index = {sum(1 << i for i in d): c for c, d in enumerate(codes)}

    def remove(w, p):
        return w ^ (1 << p), (-1) ** bin(w & ((1 << p) - 1)).count("1")

    H = np.zeros((len(codes),) * 2)
    for d in codes:
        w = sum(1 << i for i in d)
        c = index[w]
        H[c, c] += sum(h[i] for i in d)
        for k, l in itertools.permutations(d, 2):
            w1, s1 = remove(w, k)
            w2, s2 = remove(w1, l)
            for i, j, v in pairs[k, l]:
                if w2 >> i & 1 or w2 >> j & 1:
                    continue
                w3, s3 = remove(w2 | 1 << j, j)
                w4, s4 = remove(w2 | 1 << j | 1 << i, i)
                H[index[w2 | 1 << i | 1 << j], c] += 0.5 * v * s1 * s2 * s3 * s4
    e, v = np.linalg.eigh(H)
    ref = np.array([[so[i][1] for i in d].count(0) == 2 and [so[i][1] for i in d].count(1) == 3 for d in codes])
    out = [float(e[i]) for i in range(len(e)) if (v[ref, i] ** 2).sum() > 0.5]   # 以 s2p3 為主的三個能階
    assert len(out) == 3
    return out


def ratio(n):
    S, D, P = levels(n)
    return (P - D) / (D - S)


if __name__ == "__main__":
    for n in (2, 3):
        print(f"{n}p3", round(ratio(n), 4))
