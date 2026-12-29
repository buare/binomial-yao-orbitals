"""不需要任何徑向數字的比值，和 NIST 能階比；再看每一排 p 元素的游離能，有多少是分數管得到的。需要 numpy。"""
import numpy as np

from yao_orbitals.first_ionization import SCORE, ie

# NIST 能階，cm^-1，(J, 能量)
P2 = {"C": ([(0, 0), (1, 16.417), (2, 43.413)], 10192.657, 21648.030), "Si": ([(0, 0), (1, 77.115), (2, 223.157)], 6298.850, 15394.370),
      "O": ([(2, 0), (1, 158.265), (0, 226.977)], 15867.862, 33792.583), "S": ([(2, 0), (1, 396.05648), (0, 573.59573)], 9238.6090, 22179.9542)}
P3 = {"N": ([(1.5, 19233.177), (2.5, 19224.464)], [(.5, 28838.920), (1.5, 28839.306)]),
      "P": ([(1.5, 11361.02), (2.5, 11376.63)], [(.5, 18722.71), (1.5, 18748.01)]),
      "As": ([(1.5, 10592.5), (2.5, 10914.6)], [(.5, 18186.1), (1.5, 18647.5)]),
      "Bi": ([(1.5, 11419.039), (2.5, 15437.501)], [(.5, 21660.914), (1.5, 33164.805)])}
D2 = {"Ti2+": ([(2, 0), (3, 184.9), (4, 420.4)], [(0, 10538.4), (1, 10603.6), (2, 10721.2)], 8473.5, 14397.6),
      "Ni2+": ([(4, 0), (3, 1360.7), (2, 2269.6)], [(2, 16661.6), (1, 16977.8), (0, 17230.7)], 14031.6, 23108.7)}
ROWS = {2: "B C N O F Ne", 3: "Al Si P S Cl Ar", 4: "Ga Ge As Se Br Kr", 5: "In Sn Sb Te I Xe", 6: "Tl Pb Bi Po At Rn"}


def average(levels):
    return sum((2 * j + 1) * e for j, e in levels) / sum(2 * j + 1 for j, _ in levels)


def ratios():
    """{原子: (只用分數的比值, 實測的比值)}。實測取各 J 的加權平均。"""
    out = {n: (3 / 2, (s - d) / (d - average(p))) for n, (p, d, s) in P2.items()}
    out |= {n: (2 / 3, (average(p) - average(d)) / average(d)) for n, (d, p) in P3.items()}
    return out | {n: (7 / 15, (g - d) / (average(p) - average(f))) for n, (f, p, d, g) in D2.items()}


def leftover(row, with_score=True):
    """三個數湊六個實測：起點、每多一個電子的斜率、一分的值。回傳 (最大剩餘, 一分的值)，eV。只用來找界線，不是預測。"""
    y, k = np.array([ie(s) for s in ROWS[row].split()]), np.arange(1, 7)
    columns = [np.ones(6), k] + ([np.array([SCORE[i - 1] - SCORE[i] for i in k])] if with_score else [])
    A = np.column_stack(columns)
    x = np.linalg.lstsq(A, y, rcond=None)[0]
    return float(abs(y - A @ x).max()), float(x[2]) if with_score else None


if __name__ == "__main__":
    for n, (a, b) in ratios().items():
        print(f"{n:5} {a:.3f} {b:.3f} {100 * (a / b - 1):+.0f}%")
    for row in ROWS:
        line, (best, point) = leftover(row, False)[0], leftover(row)
        print(row, f"{line:.2f} -> {best:.2f} eV，一分 {point:.3f} eV")
