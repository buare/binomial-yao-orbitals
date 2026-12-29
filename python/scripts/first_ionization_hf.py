"""用高斯函數算 118 個元素的第一游離能（Hartree–Fock），寫成 data/first_ionization_hf.csv。需要 numpy 與 scipy，四核心約幾分鐘。

frozen_eV：純量相對論，拿走一顆，其他不動。relaxed_eV：剩下的重新算。relaxed_nonrel_eV：同上，不計相對論。
三者用來把初估的誤差拆成雲形、相對論、閃避。zeta_eV：被拿走的殼層的自旋軌道常數。都不含電子互相閃避。
用法：python first_ionization_hf.py [只算哪幾個原子序，以逗號分隔；這時只印出，不寫檔]"""
import csv
import os
import sys
from multiprocessing import Pool
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np   # noqa: E402

from atom_hartree_fock import C, Atom   # noqa: E402
from yao_orbitals import ELEMENTS   # noqa: E402
from yao_orbitals.first_ionization import HARTREE, removed   # noqa: E402

OUT = Path(__file__).resolve().parents[2] / "data" / "first_ionization_hf.csv"
CORES = {2: [(1, 0, 2)], 10: [(2, 0, 2), (2, 1, 6)], 18: [(3, 0, 2), (3, 1, 6)], 36: [(3, 2, 10), (4, 0, 2), (4, 1, 6)],
         54: [(4, 2, 10), (5, 0, 2), (5, 1, 6)], 86: [(4, 3, 14), (5, 2, 10), (6, 0, 2), (6, 1, 6)]}
# 離子的實測基態（NIST）少的是 d；鈀少的是 4d
D_REMOVED = {39, 46, 71, 72, 89, 90, 91, 92, 96} | set(range(104, 113))


def configuration(Z):
    """{(n, l): 電子數}，含內層。"""
    out = {}
    for end, shells in CORES.items():
        if end < Z:
            out |= {(n, l): k for n, l, k in shells}
    out |= {(n, l): k for n, l, k in ELEMENTS[Z - 1]["actual"]}
    assert sum(out.values()) == Z, (Z, out)
    return out


def run(Z):
    mass = 1 if Z == 1 else min(round(2 * Z + 0.0058 * Z ** (8 / 3)), 295)
    atom, (n, l, *_) = configuration(Z), removed(Z)
    if Z in D_REMOVED:
        n, l = (4, 2) if Z == 46 else (n - 1, 2)
    shell, row = (n, l), {"Z": Z, "symbol": ELEMENTS[Z - 1]["symbol"], "removed": f"{n}{'spdf'[l]}"}
    ion = {q: k - (q == shell) for q, k in atom.items() if k - (q == shell)}
    for relativistic in (True, False):
        a = Atom(Z, mass, relativistic)
        _, cs, orbitals = a.scf(atom)
        total = a.energy(atom, cs) + a.shift(atom, cs)
        frozen = relaxed = -total * HARTREE
        if ion:
            frozen = (a.energy(ion, cs) + a.shift(ion, cs) - total) * HARTREE
            _, ci, _ = a.scf(ion, start=cs)
            relaxed = (a.energy(ion, ci) + a.shift(ion, ci) - total) * HARTREE
        if relativistic:
            row |= {"frozen_eV": frozen, "relaxed_eV": relaxed}
        else:
            zeta = 0.0
            if l:
                P = orbitals[shell]
                rho = sum(k * orbitals[q] ** 2 for q, k in atom.items()) - P ** 2
                V = a.Vn + a.Y(0, rho)
                zeta = float((a.w * P * P * np.gradient(V, a.r) / a.r).sum() / (2 * C * C) * HARTREE)
            row |= {"relaxed_nonrel_eV": relaxed, "zeta_eV": zeta}
    return row


def main(only):
    chosen = sorted(only or range(1, 119), reverse=True)          # 重的先算
    with Pool(min(4, os.cpu_count() or 1)) as pool:
        rows = sorted(pool.imap_unordered(run, chosen), key=lambda r: r["Z"])
    rows = [{k: f"{v:.4f}" if isinstance(v, float) else v for k, v in r.items()} for r in rows]
    out = sys.stdout if only else OUT.open("w", newline="", encoding="utf-8")
    w = csv.DictWriter(out, rows[0].keys(), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)


if __name__ == "__main__":
    main([int(z) for z in sys.argv[1].split(",")] if len(sys.argv) > 1 else [])
