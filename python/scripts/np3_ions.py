"""由 NIST 的實測能階（cm^-1，4S 為零點）算 np3 離子的間隔比，並去掉自旋軌道耦合的一階影響。

對角和規則：在 p3 裡，J = 5/2 只有 2D，J = 1/2 只有 2P，單電子的自旋軌道耦合不改變它們；
J = 3/2 的三個能階會互推，但總和不變。所以三個光譜項原來的能量可以直接還原。
"""
import csv
from pathlib import Path

DATA = Path(__file__).parents[2] / "data" / "np3_ions.csv"


def rows():
    with DATA.open(encoding="utf-8") as f:
        for r in csv.DictReader(f):
            d3, d5, p1, p3 = (float(r[k]) for k in ("2D3/2", "2D5/2", "2P1/2", "2P3/2"))
            D, P = (4 * d3 + 6 * d5) / 10, (2 * p1 + 4 * p3) / 6
            S0 = d3 + p3 - d5 - p1                # 由 J = 3/2 的總和還原 4S
            yield r["ion"], r["shell"], (P - D) / D, (p1 - d5) / (d5 - S0), r["note"]


if __name__ == "__main__":
    for ion, shell, raw, fixed, note in rows():
        print(f"{ion:8}{shell}  加權平均 {raw:.4f}  還原後 {fixed:.4f}  {note}")
