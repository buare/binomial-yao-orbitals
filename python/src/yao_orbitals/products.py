"""多項式相乘 (x+y)²(x+y)⁶：讓兩顆 2s 一起搬到 2p，同一種光譜項的兩種卦混在一起。

用氫的 n = 2 電子雲，全部是精確分數，單位 η/512 Hartree。混合只解一條二次方程式。
"""
from fractions import Fraction as F
from math import sqrt

from .energy import p_term_energy
from .first_ionization import HARTREE, PAIR, POINT, SCORE, cloud, simple

_C = cloud(2)
SS, SP = 512 * _C["ss"], 1024 * _C["sp"]            # 77：2s2s；151：一顆 2p 對兩顆 2s
G1 = F(45)                                          # 2s、2p 的交換積分
# 一顆電子由 2s 換到 2p，和 1s² 的互斥差：2p 是 2·59/243 - (112/2187)/3，2s 是 2·17/81 - 16/729
CORE_GAP = 512 * ((2 * F(59, 243) - F(112, 2187) / 3) - (2 * F(17, 81) - F(16, 729)))
# 每一種 p^k 要比較的光譜項：(L, 2S, 沒有配成對的電子數 v)，由低到高
TERMS = {2: ((1, 2, 2), (2, 0, 2), (0, 0, 0)), 3: ((0, 3, 3), (2, 1, 3), (1, 1, 1)), 4: ((1, 2, 2), (2, 0, 2), (0, 0, 0))}
GROUND = {0: (0, 0, 0), 1: (1, 1, 1), 2: (1, 2, 2), 3: (0, 3, 3), 4: (1, 2, 2), 5: (1, 1, 1), 6: (0, 0, 0)}


def term_level(s, k, L, S2):
    """2s^s 2p^k 某一光譜項的互斥，s 是 0 或 2。"""
    return s * SS / 2 + s * k * SP / 2 + F(PAIR * k * (k - 1), 2) + POINT * F(p_term_energy(k, L, S2 / 2)) + k * CORE_GAP


def mix(k, L, S2, v):
    """(夥伴高多少 Δ, 耦合的平方 K², 混合以後低多少)。沒有夥伴時是 (None, 0, 0.0)。

    夥伴是 2s⁰ 2p^(k+2) 的同一種光譜項；K² = (G¹/3)² · ((k-v)/2 + 1)(3 - (k+v)/2)。"""
    n2 = ((k - v) // 2 + 1) * (3 - (k + v) // 2)
    if n2 <= 0:
        return None, 0, 0.0
    gap, K2 = term_level(0, k + 2, L, S2) - term_level(2, k, L, S2), (G1 / 3) ** 2 * n2
    return gap, K2, float(gap) / 2 - sqrt(float(gap) ** 2 / 4 + float(K2))


def interval_ratio(k, mixed=True):
    """最高減中間，除以中間減最低。單一多項式時是 3/2 或 2/3。"""
    e = [float(term_level(2, k, L, S2)) + (mix(k, L, S2, v)[2] if mixed else 0) for L, S2, v in TERMS[k]]
    return (e[2] - e[1]) / (e[1] - e[0])


def simple_with_products(Z):
    """鈹到氖：規則一的游離能，加上混合讓原子與離子各降低多少。"""
    k = Z - 4
    if not 0 <= k <= 6:
        raise ValueError("只適用於鈹到氖")
    eta = 4 * (k + 2) / 4 - float(SS + SP * k + F(PAIR * k * (k - 1), 2) + POINT * SCORE[k]) / (128 * (k + 2))
    low = lambda j: mix(j, *GROUND[j])[2] if j >= 0 else 0.0
    return simple(Z) + (low(k - 1) - low(k)) * eta / 512 * HARTREE
