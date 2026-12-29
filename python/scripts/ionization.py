"""綜合例題的全部數字：氫與氧的游離能。需要 numpy 與 scipy，約一秒。

氧的電子關聯取自 data/oxygen_correlation.csv，由 oxygen_correlation.py 算出（需要 pyscf）。
"""
import csv
from pathlib import Path

from yao_orbitals.ionization import *   # noqa: F403

DATA = Path(__file__).parents[2] / "data" / "oxygen_correlation.csv"


def oxygen_ladder():
    """各階的改變，單位 eV。"""
    rows = {(r["basis"], r["mode"]): [float(r[k]) for k in ("uhf_O", "uhf_Oplus", "total_O", "total_Oplus")]
            for r in csv.DictReader(DATA.open(encoding="utf-8"))}
    hf = lambda *key: (rows[key][1] - rows[key][0]) * HARTREE
    ie = lambda *key: (rows[key][3] - rows[key][2]) * HARTREE
    big = [("aug-cc-pwcvqz", ""), ("aug-cc-pwcv5z", "")]
    small, large = (ie(*b) - hf(*b) for b in big)
    # 關聯能隨基底的收斂取 1/X³，X = 4、5
    many = hf(*big[1]) + large + (large - small) * 4 ** 3 / (5 ** 3 - 4 ** 3)
    eta, whole = shell_model(4)
    first = float(shell_model(3, eta)[1] - whole) * HARTREE
    s = oxygen_steps()
    return {
        "1 借用氫的形狀，其他不動": first,
        "2 換成氧自己的形狀": s["軌域不動"] - first,
        "3 其他電子縮緊": s["軌域重新調整"],
        "4 電子互相閃避（很多張圖）": many - s["一張圖"] + ie("cc-pvtz", "fci") - ie("cc-pvtz", "frozen"),
        "5 相對論（純量部分）": ie("unc-cc-pcvqz", "x2c") - ie("unc-cc-pcvqz", ""),
        "6 自旋軌道，用到 O 的實測分裂": centroid(O_3P) * CM,
        "7 原子核會動（只算主要部分）": -s["一張圖"] / (15.9949 / 5.48579909e-4 - 8),
    }


def show(ladder, exact):
    total = 0.0
    for name, step in ladder.items():
        total += step
        print(f"  {name:<24}{step:+12.6f}{total:12.6f}{100 * (total / exact - 1):+12.6f}%")
    print(f"  NIST{exact:44.6f}")


if __name__ == "__main__":
    print("氫：會合矩陣", matrix_from_series(4), matrix_from_series(4) == matrix_from_ladders(4))
    for n in (1, 2, 3, 4):
        print("  n =", n, "係數", [str(c) for c in hydrogen_series(n)], "能量", Fraction(-1, 2 * n * n))
    avg = lambda x: (x[0] + 2 * x[1]) / 3
    print("  (1-1/4):(1-1/9)", 27 / 32, "NIST", avg(H_2P) / avg(H_3P))
    print("  常數", M_E * E_CHARGE ** 4, 8 * EPS0 ** 2 * H ** 2, M_E * E_CHARGE ** 4 / (8 * EPS0 ** 2 * H ** 2), rydberg_ev())
    show({k: v for k, v in hydrogen_budget().items() if k != "合計"}, NIST_IE["H"])
    for n in (1, 2, 3, 4):
        e = hydrogen_gaussians(n)
        print(f"  {n} 個高斯 {e:.5f} {-e * HARTREE:.3f} eV {100 * (-e * HARTREE / NIST_IE['H'] - 1):+.2f}%")

    print("氧：會合矩陣 64×64 相同", (p_repulsion() == p_repulsion_from_invariants()).all())
    box = [index(w) for w in ("110001", "101010", "011100")]
    print(p_repulsion()[np.ix_(box, box)], "分配", {k: str(v) for k, v in parentage().items()})
    print("  第一階：F0 =", pascal_f0(), "外層互斥", shell_repulsion(4), shell_repulsion(3), "η =", shell_model(4)[0])
    print("  第一階若讓其他電子調整", float(shell_model(3)[1] - shell_model(4)[1]) * HARTREE)
    r = radial(8, 4)
    print("  積分", {k: round(r[k], 5) for k in ("I2p", "F0pp", "F2pp")}, r["sp0"].diagonal().round(5),
          r["sp1"].diagonal().round(5), "W", round(outer(r), 5))
    for k in (4, 3):
        print(f"  2p{k}", energy_from_counts(r, k), energy_from_matrices(r, k))
    f2 = r["F2pp"] / 25 * HARTREE
    print("  O+ 的 2D、2P", 9 * f2, 15 * f2, "NIST", [centroid(O_PLUS[t]) * CM for t in ("2D", "2P")])
    print("  軌域能量", oxygen_steps()["軌域不動"] + 7.5 * f2)
    show(oxygen_ladder(), NIST_IE["O"])
