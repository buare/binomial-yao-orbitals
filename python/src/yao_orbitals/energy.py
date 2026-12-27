"""電子互斥能的短公式，單位為 F2、F4、F6（Slater 參數）。"""
import json
from importlib.resources import files
from itertools import combinations
from math import comb

_raw = json.loads(files(__package__).joinpath("coulomb.json").read_text())
WEIGHTS = {int(l): v["W"] for l, v in _raw.items()}   # 每一階的爻權重
SAME = {int(l): v["S"] for l, v in _raw.items()}      # 同卦內每對陽爻的值


def _on(w):
    return [i for i, b in enumerate(w) if b]


def energy(w):
    """回傳 (F2 係數, F4 係數, ...)。w 的前半是下卦（自旋向上），後半是上卦（自旋向下）。"""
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
    W = (1, -2, 1)
    lo, up = w[:3], w[3:]
    return (-5 * (comb(sum(lo), 2) + comb(sum(up), 2))
            + sum(a * b for a, b in zip(lo, W)) * sum(a * b for a, b in zip(up, W)))
