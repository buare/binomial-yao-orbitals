"""118 個元素的第一游離能：先用展開的係數初估，再看偏差、加修正。單位 eV。

規則一 simple()：氫的電子雲，沒有任何實測值。
規則二 estimate()：同一組能量比 f，加上由 13 個元素定出來的尺。
修正   corrected()：每排自己的尺，加上三種由光譜或別的元素定出的數。

互斥的分數都以 512 為分母，由 cloud() 以精確分數算出。只有自旋軌道那一步需要 numpy。
"""
import json
from fractions import Fraction as F
from functools import lru_cache
from importlib.resources import files
from math import comb, factorial, sqrt

from .energy import energy
from .table import ELEMENTS

RY, HARTREE, CM = 13.605693, 27.211386, 1 / 8065.544      # eV；1 cm^-1 是多少 eV
MEASURED = {z: dict(name_zh=zh, ie=ie, kind=kind, source=src) for z, zh, ie, kind, src in
            json.loads(files(__package__).joinpath("ionization_energies.json").read_text(encoding="utf-8"))}
Z_OF = {e["symbol"]: e["Z"] for e in ELEMENTS}
PERIOD_ENDS = (2, 10, 18, 36, 54, 86, 118)
SCORE = [energy("1" * k + "0" * (6 - k))[0] for k in range(7)]   # 規則 4：0, 0, -5, -15, -15, -20, -30


def ie(symbol):
    return MEASURED[Z_OF[symbol]]["ie"]


def period(Z):
    return next(i for i, end in enumerate(PERIOD_ENDS, 1) if Z <= end)


# ---------------------------------------------------------------- 氫的電子雲，精確分數
def _radial(n, l):
    """u(r) 的多項式部分 {次方: 係數}，指數是 exp(-r/n)，有效電荷 1。係數就是比較係數得到的二項式形式。"""
    N = n - l - 1
    return {l + 1 + j: F((-2) ** j * comb(n + l, N - j), factorial(j) * n ** j) for j in range(N + 1)}


def _slater(k, f, g, n):
    """∫∫ f(r) g(s) exp(-2r/n) exp(-2s/n) r<^k / r>^(k+1)，f、g 是多項式。"""
    c, total = F(2, n), F(0)
    for one, two in ((f, g), (g, f)):
        for p, x in one.items():
            for q, y in two.items():
                a, b = p + k, q - k - 1
                total += x * y * factorial(a) / c ** (a + 1) * (
                    factorial(b) / c ** (b + 1)
                    - sum(c ** j * factorial(b + j) / factorial(j) / (2 * c) ** (b + j + 1) for j in range(a + 1)))
    return total


@lru_cache(None)
def cloud(n):
    """第 n 排氫的 s、p 電子雲，一對電子的互斥（有效電荷 1，Hartree）。

    回傳 ss、sp、pp：2s2s 一對、一顆 p 對一顆 s（已扣掉平均的交換）、p p 一對；score：一分的值。"""
    mul = lambda a, b: {i + j: sum(x * y for p, x in a.items() for q, y in b.items() if p + q == i + j)
                        for i in a for j in b}
    norm = lambda a: sum(x * F(factorial(p)) * F(n, 2) ** (p + 1) for p, x in a.items())
    s = _radial(n, 0)
    ss = mul(s, s)
    ns = norm(ss)
    out = {"ss": _slater(0, ss, ss, n) / ns ** 2}
    if n > 1:
        p = _radial(n, 1)
        pp, sp = mul(p, p), mul(s, p)
        np_ = norm(pp)
        out |= {"sp": (_slater(0, ss, pp, n) - _slater(1, sp, sp, n) / 6) / (ns * np_),
                "pp": _slater(0, pp, pp, n) / np_ ** 2, "score": _slater(2, pp, pp, n) / np_ ** 2 / 25}
    return out


# ---------------------------------------------------------------- 拿走哪一爻
def removed(Z):
    """(n, l, 這個殼層的陽爻數, 內層 d 的陽爻數, 內層 f 的陽爻數)。鈀先借一顆 4d 到 5s。"""
    if Z == 46:
        return 5, 0, 1, 9, 0
    shells = {(n, l): k for n, l, k in ELEMENTS[Z - 1]["actual"]}
    n = max(m for m, _ in shells)
    if (n, 1) in shells:
        return n, 1, shells[n, 1], 0, 0
    return n, 0, shells[n, 0], shells.get((n - 1, 2), 0), shells.get((n - 2, 3), 0)


# ---------------------------------------------------------------- 規則一
def simple(Z):
    """內層縮成一點，外層同一個 n 的 s、p 都借用氫的電子雲；拿走一顆時其他不動。"""
    n, l, k, _, _ = removed(Z)
    s = ELEMENTS[Z - 1]["actual"]
    s = k if l == 0 else next(c for m, b, c in s if (m, b) == (n, 0))
    c = cloud(n)

    def repulsion(s, p):
        w = c["ss"] * comb(s, 2)
        return w + s * p * c["sp"] + comb(p, 2) * c["pp"] + SCORE[p] * c["score"] if p else w
    p = k if l else 0
    m = s + p
    before = repulsion(s, p)
    after = repulsion(s, p - 1) if l else repulsion(s - 1, 0)
    eta = m - before * n * n / m
    return HARTREE * float(m * eta / F(n * n) - (before - after) * eta - eta ** 2 / F(2 * n * n))


# ---------------------------------------------------------------- 規則二
PAIR, POINT = 93, F(9, 5)                # 一對 2p 的互斥、一分的值，分母 512
RULER = {1: F(1), "s": F(7, 4), "2p": F(13, 10), "p": F(3, 2)}
LEAK = F(3, 100)                         # 每個 d 陽爻讓外層的 s 多感覺到的核電荷
RULER_ELEMENTS = tuple("Li Na K Rb Cs Fr B Al Ga In Tl Cu Ag".split())


def p_repulsion(k, t=1):
    """k 個 p 陽爻的互斥合計，分母 512；t 是一分的倍率。"""
    return F(PAIR * k * (k - 1), 2) + POINT * SCORE[k] * t if t == 1 else PAIR * k * (k - 1) / 2 + 1.8 * SCORE[k] * t


def p_ratio(k, t=1):
    """能量比 f：k η² 減去拿走一顆後重新配方的 (k-1) η'²。k = 1 時是 1。"""
    level = lambda m: m * (k - p_repulsion(m, t) / (128 * m)) ** 2 if m else 0
    return level(k) - level(k - 1)


def s_ratio(m, inner=0, pair=F(PAIR, 256)):
    """外層 m 顆 s，多看到 inner 個核電荷。"""
    level = lambda x: x * (m + inner - pair * (x - 1)) ** 2
    return level(m) - level(m - 1)


def ratio_and_ruler(Z):
    n, l, k, d, _ = removed(Z)
    if n == 1:
        return s_ratio(k, 0, F(5, 16)), RULER[1]
    if l == 0:
        return s_ratio(k, LEAK * d), RULER["s"]
    return p_ratio(k), RULER["2p" if n == 2 else "p"]


def estimate(Z):
    """I = 13.6057 f / n*²。"""
    f, r = ratio_and_ruler(Z)
    return RY * float(f / r ** 2)


# ---------------------------------------------------------------- 四個修正，每一個都是整排或整區共用
ALKALI = dict(zip(range(2, 8), ("Li", "Na", "K", "Rb", "Cs", "Fr")))
GROUP13 = dict(zip(range(2, 7), ("B", "Al", "Ga", "In", "Tl")))
# p³ 的 ²D3/2、²D5/2（相對於 ⁴S，cm^-1，NIST）；²D 比 ⁴S 高 9 分，所以除以 9 就是一分
D_LEVELS = {2: (19233.177, 19224.464), 3: (11361.02, 11376.63), 4: (10592.5, 10914.6), 5: (8512.125, 9854.018)}
SCORE_EV = {p: (4 * a + 6 * b) / 10 / 9 * CM for p, (a, b) in D_LEVELS.items()}
# 銦、鉈的 ²P 分裂是 3ζ/2
ZETA = {5: 2212.599 * 2 / 3 * CM, 6: 7792.7 * 2 / 3 * CM}
SD_SCORE = 0.298                         # eV；s 與 d 同向時的扣分，乘以 d 的總自旋。由第四排過渡金屬定
F_LEAK = 0.0065                          # 每個 f 陽爻漏出的核電荷。由鑭系定
FITTED_ON = {"SD_SCORE": range(21, 31), "F_LEAK": range(57, 71)}


def own_ruler(symbol):
    return sqrt(RY / ie(symbol))


def d_leak():
    """每排改用自己的鹼金屬當尺以後，由銅、銀重新定出 d 的漏。"""
    return sum((own_ruler(a) / own_ruler(b) - 1) / 10 for a, b in (("K", "Cu"), ("Rb", "Ag"))) / 2


@lru_cache(None)
def spin_orbit_shift(k, score, zeta):
    """p^k 最低能階因自旋軌道耦合改變多少：把 C(6,k) 個卦的互斥與 ζ l·s 一起對角化。"""
    import numpy as np
    from .pictures import P_PLACES, _p_repulsion, matrix
    if k == 0 or k == 6 or not zeta:
        return 0.0
    one = np.zeros((6, 6))
    for i, (m, s) in enumerate(P_PLACES):
        one[i, i] = zeta * m * (0.5 if s == 0 else -0.5)
        for j, (m2, s2) in enumerate(P_PLACES):
            if m2 - m == s2 - s != 0:                                  # 向上的 m 與向下的 m+1
                one[i, j] = zeta / sqrt(2)
    two = lambda *a: score * _p_repulsion(*a)
    low = lambda h: np.linalg.eigvalsh(matrix(6, k, two, h)[1])[0]
    return float(low(one) - low(None))


def corrected(Z, score=True, sd=None, f_leak=None, spin_orbit=True):
    """四個修正都用上的游離能。104 號以後沒有實測，不修正，回傳 None。鐒的 7p 借用鉈的尺。"""
    if Z > 103:
        return None
    n, l, k, d, f = removed(Z)
    p = period(Z)
    if n == 1:
        return estimate(Z)
    if l == 0:
        q = d_leak() * d + (F_LEAK if f_leak is None else f_leak) * f
        out = RY * s_ratio(k, q, PAIR / 256) / own_ruler(ALKALI[p]) ** 2
        if d and p in (4, 5):
            spin = min(d, 10 - d) / 2
            out += (SD_SCORE if sd is None else sd) * spin * (1 if k == 1 else -1)
        return out
    zeta = ZETA.get(p, 0) if spin_orbit else 0
    base = ie(GROUP13[min(p, 6)]) - zeta                                 # k = 1 時不含自旋軌道的值
    eta3 = float(3 - p_repulsion(3) / 384)
    point = 1.8 / 512 * eta3 * HARTREE * 4 * base / RY                # 原來的一分值多少 eV
    t = SCORE_EV[min(p, 5)] / point if score else 1
    shift = lambda m: spin_orbit_shift(m, point * t, zeta)
    return base * p_ratio(k, t) + shift(k - 1) - shift(k)


# ---------------------------------------------------------------- 誤差
BANDS = (5, 10, 15, 33, 50)


def error(value, Z):
    """百分比；沒有對照值時是 None。"""
    ref = MEASURED[Z]["ie"]
    return None if value is None or ref is None else 100 * (value / ref - 1)


def band(e):
    return next((i for i, x in enumerate(BANDS) if abs(e) <= x), len(BANDS))


def measured():
    """有實測的 103 個（鐠、鏷由鄰近元素內插）。"""
    return [Z for Z, m in MEASURED.items() if m["kind"] in ("measured", "interpolated")]


def outcome(Z):
    """修正以後的結果。"""
    if ELEMENTS[Z - 1]["symbol"] in RULER_ELEMENTS:
        return "ruler"
    a, b = band(error(estimate(Z), Z)), band(error(corrected(Z), Z))
    return "worse" if b > a else "already within 5%" if a == 0 else "no change" if a == b else "rescued" if b < 2 else "partly rescued"
