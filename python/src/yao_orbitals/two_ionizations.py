"""第一與第二游離能：三把尺並排。單位 eV。

m 顆電子的殼層，能量是 -RY·m·x²，x = a + b·(Q - 屏蔽)。Q 是核與內層合起來露出的電荷，
屏蔽由卦的分數算出。三把尺的差別只在 a 與 b：

old     舊尺（first_ionization.estimate 用的）：a = 0，b = 1/n*，n* 全表共用
true_n  b = 1/n，n 是真正的排數；a 由每排的排頭定
middle  折衷尺：a 也由排頭定，b 在 1/n 與 1/n* 之間，全表同一個比例

只用四則與開根號，不需要 numpy。
"""
import json
from fractions import Fraction as F
from importlib.resources import files
from math import comb, factorial, sqrt

from .energy import energy
from .first_ionization import (ALKALI, GROUP13, LEAK, MEASURED, PAIR, RULER, RULER_ELEMENTS, RY, Z_OF, _radial,
                               _slater, error, ie, p_repulsion, period)
from .table import ELEMENTS

HIGHER = {z: dict(ie2=second, uncertainty=u, kind=kind, ie3=third) for z, second, u, kind, third in
          json.loads(files(__package__).joinpath("higher_ionization_energies.json").read_text(encoding="utf-8"))}
RULERS = ("old", "true_n", "middle")
# 滿殼層外只有一顆 d 的離子，用來定 d 的尺。排: (離子, 露出的電荷, d 的 n, 游離能)
LONE_D = {4: ("Sc2+", 3, 3, 24.756839), 5: ("Y2+", 3, 4, 20.52441), 6: ("Hf3+", 4, 5, 33.37)}
# 比較平均誤差時一律不算的元素：任何一把尺用過它的這個值
EXCLUDED = {1: RULER_ELEMENTS + ("Au",), 2: ("Ca",)}


# ---------------------------------------------------------------- 屏蔽：全由係數與分數決定
def _d_cloud():
    """氫的 3d 電子雲，一對電子的 F0、F2、F4（有效電荷 1，Hartree）。"""
    u, density = _radial(3, 2), {}
    for a, x in u.items():
        for b, y in u.items():
            density[a + b] = density.get(a + b, 0) + x * y
    norm = sum(x * F(factorial(p)) * F(3, 2) ** (p + 1) for p, x in density.items())
    return [_slater(k, density, density, 3) / norm ** 2 for k in (0, 2, 4)]


D_CLOUD = _d_cloud()


def d_repulsion(k):
    """k 個 d 陽爻的互斥合計，取最低的一組，Hartree × 有效電荷。"""
    up, down = min(k, 5), max(k - 5, 0)
    second, fourth = energy("1" * up + "0" * (5 - up) + "1" * down + "0" * (5 - down))
    f0, f2, f4 = D_CLOUD
    return comb(k, 2) * f0 + second * f2 / 49 + fourth * f4 / 441


def shield(kind, m):
    """同殼層 m 顆電子，每一顆少看到多少核電荷。"""
    if m < 2:
        return 0.0
    if kind == "1s":
        return 5 / 16 * (m - 1)
    if kind == "s":
        return PAIR / 256 * (m - 1)
    return float(p_repulsion(m) / (128 * m) if kind == "p" else d_repulsion(m) * 9 / m)


# ---------------------------------------------------------------- 拿走哪兩顆
def steps(Z):
    """依中性原子的排布，兩次各拿走哪一顆：[(殼層, n, 拿之前的顆數, 露出的電荷 Q, 內層 d 陽爻數, 尺的排), ...]"""
    P, shells = period(Z), {(n, l): k for n, l, k in ELEMENTS[Z - 1]["actual"]}
    if Z == 1:
        return [("1s", 1, 1, 1, 0, 1)]
    if Z == 2:
        return [("1s", 1, 2, 2, 0, 1), ("1s", 1, 1, 2, 0, 1)]
    if Z == 46:                                              # 鈀先借一顆 4d 給 5s
        return [("s", 5, 1, 1, 9, 5), ("d", 4, 9, 10, 0, 5)]
    s, p, d = shells[P, 0], shells.get((P, 1), 0), shells.get((P - 1, 2), 0)
    if p:
        if Z != 103 and P > 3:
            d = 10
        return [("p", P, p, p, 0, P), ("p", P, p - 1, p, 0, P) if p > 1 else ("s", P, s, 3, d, P)]
    first = ("s", P, s, s, d, P)
    if s == 2:
        return [first, ("s", P, 1, 2, d, P)]
    if d:
        return [first, ("d", P - 1, d, d + 1, 0, P)]
    return [first, ("1s", 1, 2, 3, 0, 1) if P == 2 else ("p", P - 1, 6, 7, 0, P - 1)]


def third_step(Z):
    """第三次。只給沒有歧義的：碳族到惰性氣體，以及拿內層 p⁶ 的 2 族。"""
    P, shells = period(Z), {(n, l): k for n, l, k in ELEMENTS[Z - 1]["actual"]}
    p = shells.get((P, 1), 0)
    if p > 2:
        return "p", P, p - 2, p, 0, P
    if p == 2:
        return "s", P, 2, 4, 10 if P > 3 else 0, P
    return "p", P - 1, 6, 8, 0, P - 1


def inner_f(Z):
    P, shells = period(Z), {(n, l): k for n, l, k in ELEMENTS[Z - 1]["actual"]}
    return 14 if 72 <= Z <= 86 or Z >= 104 else shells.get((P - 2, 3), 0)


# ---------------------------------------------------------------- 尺
root = lambda value: sqrt(value / RY)                        # x：一顆電子的游離能開根號
HEAD = {"s": {p: root(ie(e)) for p, e in ALKALI.items()}, "p": {p: root(ie(e)) for p, e in GROUP13.items()}}
HEAD["p"][7] = HEAD["p"][6]                                  # 第七排的 p 沒有實測的排頭，借用鉈
# 折衷尺的三個數
SHARE = (root(HIGHER[Z_OF["Ca"]]["ie2"]) - HEAD["s"][4] - 1 / 4) / (HEAD["s"][4] - 1 / 4)
D_STEP = sum(root(ie(b)) - root(ie(a)) for a, b in (("K", "Cu"), ("Rb", "Ag"))) / 20
F_STEP = (root(ie("Au")) - HEAD["s"][6] - 10 * D_STEP) / 14
# 真排數尺：每個 d 陽爻多看到多少核電荷
D_CHARGE = sum(p * (root(ie(b)) - root(ie(a))) for p, a, b in ((4, "K", "Cu"), (5, "Rb", "Ag"))) / 20
OLD_D = sum(q / root(v) for _, q, _, v in LONE_D.values()) / 3


def line(kind, n, d, f, row, ruler, share=None):
    """x = a + b·q 的 (a, b)。"""
    if kind == "1s":
        return 0.0, 1.0
    if ruler == "old":
        b = 1 / float(OLD_D if kind == "d" else RULER["2p" if kind == "p" and n == 2 else kind])
        return (float(LEAK) * d * b if kind == "s" else 0.0), b
    if kind == "d":                                          # 兩把新的尺相同
        _, q, n, value = LONE_D[row]
        return root(value) - q / n, 1 / n
    head = HEAD[kind][row]
    if ruler == "true_n":
        return head - 1 / row + (D_CHARGE * d / row if kind == "s" else 0), 1 / row
    b = 1 / row + (SHARE if share is None else share) * (head - 1 / row)
    return head - b + (D_STEP * d + F_STEP * f if kind == "s" else 0), b


def ionization(Z, which, ruler="middle", share=None):
    """第 which 次游離能（1、2；3 只給 third_step 說的那些）。氫沒有第二次，回傳 None。"""
    if which == 3:
        step = third_step(Z)
    elif which > len(steps(Z)):
        return None
    else:
        step = steps(Z)[which - 1]
    kind, n, m, q, d, row = step
    a, b = line(kind, n, d, inner_f(Z), row, ruler, share)
    level = lambda k: k * (a + b * (q - shield(kind, k))) ** 2 if k else 0.0
    return RY * (level(m) - level(m - 1))


# ---------------------------------------------------------------- 誤差
def reference(Z, which):
    return MEASURED[Z]["ie"] if which == 1 else HIGHER.get(Z, {}).get("ie2" if which == 2 else "ie3")


def compared(which):
    """三把尺共同比較的元素：有實測或由鄰近元素推估，而且沒有拿來定任何一把尺。"""
    if which == 3:
        return [Z for Z, h in HIGHER.items() if h["ie3"]]
    kind = MEASURED if which == 1 else HIGHER
    return [Z for Z in kind if kind[Z]["kind"] in ("measured", "interpolated")
            and ELEMENTS[Z - 1]["symbol"] not in EXCLUDED[which]]


def percent(value, Z, which):
    return error(value, Z) if which == 1 else 100 * (value / reference(Z, which) - 1)


def mean_error(which, ruler, elements=None, share=None):
    zs = compared(which) if elements is None else elements
    return sum(abs(percent(ionization(Z, which, ruler, share), Z, which)) for Z in zs) / len(zs)
