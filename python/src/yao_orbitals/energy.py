"""規則四、五、七：電子互斥能，單位為 F2、F4、F6（Slater 參數）。"""
from itertools import combinations
from math import comb

from .coefficients import coefficients

_ALL = {l: [coefficients(l, k) for k in range(2, 2 * l + 1, 2)] for l in (1, 2, 3)}
WEIGHTS = {l: [w for w, _ in v] for l, v in _ALL.items()}   # 每一階的爻權重
SAME = {l: [s for _, s in v] for l, v in _ALL.items()}      # 同卦內每對陽爻的值


def _bits(w):
    """接受 0/1 整數序列或 '110100' 這樣的字串；其他值報錯。"""
    b = tuple(int(x) for x in w)
    if any(x not in (0, 1) for x in b) or any(x != y for x, y in zip(b, w) if not isinstance(y, str)):
        raise ValueError("每一爻只能是 0 或 1")
    return b


def _on(w):
    return [i for i, b in enumerate(w) if b]


def energy(w):
    """回傳 (F2 係數, F4 係數, ...)。w 的前半是下卦（自旋向上），後半是上卦（自旋向下）。"""
    w = _bits(w)
    h = len(w) // 2
    l = (h - 1) // 2
    if len(w) != 2 * (2 * l + 1) or l not in WEIGHTS:
        raise ValueError("只支援 6、10、14 爻")
    lo, up = _on(w[:h]), _on(w[h:])
    return tuple(
        sum(S[i][j] for i, j in combinations(lo, 2)) + sum(S[i][j] for i, j in combinations(up, 2))
        + sum(W[i] for i in lo) * sum(W[i] for i in up)
        for W, S in zip(WEIGHTS[l], SAME[l]))


def hexagram_energy(w):
    """六爻短公式：-5 x 同卦陽爻對數 + w(下) x w(上)，權重 (1, -2, 1)。"""
    w = _bits(w)
    if len(w) != 6:
        raise ValueError("只支援 6 爻")
    W = (1, -2, 1)
    lo, up = w[:3], w[3:]
    return (-5 * (comb(sum(lo), 2) + comb(sum(up), 2))
            + sum(a * b for a, b in zip(lo, W)) * sum(a * b for a, b in zip(up, W)))


def p_term_energy(k, L, S):
    """規則七：p 殼層有 k 個電子時，譜項 (L, S) 的能量，單位 F2。"""
    return (20 * k - 5 * k * k - 3 * L * (L + 1) - 12 * S * (S + 1)) / 2
