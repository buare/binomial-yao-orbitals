"""2p3 離子的權重 q，以及 (x+y)^6 的係數變成多少。需要 numpy、scipy、sympy。

一份是 zeta/2；尺是 4S 到 2D 的實測距離（已去掉自旋軌道耦合）。q = exp(一份 / 尺)。
q 的數值隨尺的選法改變，整數次方不變。
"""
import csv
from math import exp
from pathlib import Path

import numpy as np
from np3_relativity import ALPHA, CM, Grid, density, dirac

from yao_orbitals.weighted import evaluate, spin_orbit_weights, weighted_expansion

DATA = Path(__file__).parents[2] / "data" / "np3_ions.csv"


def zeta(Z):
    """2p 的自旋軌道耦合常數，cm^-1；電子感受到的核電荷扣掉其他電子的遮蔽。"""
    g = Grid(Z)
    r, rho = g.r, density(Z, g)
    V = np.minimum(-Z / r + g.potential(rho, 0, 1) - (3 / np.pi * rho / (4 * np.pi * r * r)) ** (1 / 3), -(Z - 6) / r)
    P = dirac(Z, ALPHA * 1e-4, V, g)[0][2][0]
    inside = np.cumsum((rho - P * P) * g.w)
    return ALPHA ** 2 / 2 * g.integral(P * P * (Z - inside) / r ** 3) * CM


def weights():
    with DATA.open(encoding="utf-8") as f:
        for row in csv.DictReader(f):
            if row["shell"] == "2p3":
                d3, d5, p1, p3 = (float(row[k]) for k in ("2D3/2", "2D5/2", "2P1/2", "2P3/2"))
                yield row["ion"], exp(zeta(int(row["Z"])) / 2 / (2 * d5 + p1 - d3 - p3))


if __name__ == "__main__":
    rows = weighted_expansion(spin_orbit_weights(1))
    for ion, q in weights():
        print(f"{ion:8} q = {q:.4f}  ", "  ".join(f"{evaluate(r, q):.4f}" for r in rows))
