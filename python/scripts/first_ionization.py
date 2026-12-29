"""118 個元素第一游離能的總表：寫出 data/first_ionization.csv，並印出 THEORY 第五部用到的統計。需要 numpy、scipy。

誤差拆成三個相乘的因子：雲形（初估對不計相對論的 Hartree–Fock）、相對論、閃避（Hartree–Fock 對實測）。
Hartree–Fock 的數字取自 data/first_ionization_hf.csv，由 first_ionization_hf.py 算出。"""
import csv
from math import comb
from pathlib import Path
from statistics import mean

from yao_orbitals import ELEMENTS, shell_code
from yao_orbitals import first_ionization as fi

DATA = Path(__file__).resolve().parents[2] / "data"
percent = lambda a, b: 100 * (a / b - 1)


def shells(e):
    """例外元素取實際的排布，略去已滿的 s² 與 f¹⁴。"""
    if not e["exception"]:
        return [(e["n"], e["l"], e["k"])]
    return sorted(((n, l, k) for n, l, k in e["actual"] if (l, k) not in ((0, 2), (3, 14))), key=lambda t: -t[1])


def rows():
    hf = {int(r["Z"]): r for r in csv.DictReader((DATA / "first_ionization_hf.csv").open(encoding="utf-8"))}
    out = []
    for e in ELEMENTS:
        Z, m, h = e["Z"], fi.MEASURED[e["Z"]], hf[e["Z"]]
        n, l, k, _, _ = fi.removed(Z)
        f, ruler = fi.ratio_and_ruler(Z)
        est, fixed = fi.estimate(Z), fi.corrected(Z)
        nonrel, rel, frozen = (float(h[c]) for c in ("relaxed_nonrel_eV", "relaxed_eV", "frozen_eV"))
        known = Z in fi.measured()
        out.append({
            "Z": Z, "symbol": e["symbol"], "name_zh": m["name_zh"], "block": "spdf"[e["l"]], "period": fi.period(Z),
            "codes": "; ".join(f"{a}{'spdf'[b]} " + "".join(map(str, shell_code(b, c))) for a, b, c in shells(e)),
            "arrangements": "; ".join(str(comb(4 * b + 2, c)) for _, b, c in shells(e)),
            "normalized": "; ".join(f"{comb(4 * b + 2, c) / 2 ** (4 * b + 2):.4f}" for _, b, c in shells(e)),
            "removed": f"{n}{'spdf'[l]}{k}", "ratio_f": float(f), "ruler": float(ruler),
            "simple_eV": fi.simple(Z), "estimate_eV": est, "reference_eV": m["ie"], "reference_kind": m["kind"],
            "estimate_error_pct": fi.error(est, Z), "corrected_eV": fixed, "corrected_error_pct": fi.error(fixed, Z),
            "outcome": fi.outcome(Z) if known else None, "hf_frozen_eV": frozen, "hf_error_pct": fi.error(frozen, Z),
            "cloud_pct": percent(est, nonrel), "relativity_pct": percent(nonrel, rel),
            "avoidance_pct": percent(rel, m["ie"]) if known else None,
            "corrected_cloud_pct": percent(fixed, nonrel) if fixed else None, "source": m["source"]})
    return out


def text(key, v):
    if v is None:
        return ""
    if not isinstance(v, float) or key == "reference_eV":
        return v
    out = f"{v:.{1 if key.endswith('pct') else 4 if key == 'ratio_f' else 2}f}"
    return out.lstrip("-") if float(out) == 0 else out


def write(table, path=DATA / "first_ionization.csv"):
    with path.open("w", newline="", encoding="utf-8") as fo:
        w = csv.writer(fo, lineterminator="\n")
        w.writerow(table[0])
        w.writerows([text(k, v) for k, v in r.items()] for r in table)


def refit():
    """重新定出兩個由游離能定的數：(s–d 的分數, 第四排)、(f 的漏, 鑭系)。"""
    from scipy.optimize import minimize_scalar

    def fit(name, elements, lo, hi):
        loss = lambda x: sum(fi.error(fi.corrected(Z, **{name: x}), Z) ** 2 for Z in elements)
        return float(minimize_scalar(loss, bounds=(lo, hi), method="bounded", options={"xatol": 1e-9}).x)
    return fit("sd", fi.FITTED_ON["SD_SCORE"], -1, 2), fit("f_leak", fi.FITTED_ON["F_LEAK"], -.02, .06)


def slater(Z):
    """Slater（1930）的屏蔽規則，原子與離子的總能量相減。拿來和這裡的尺比較。"""
    n_star = {1: 1, 2: 2, 3: 3, 4: 3.7, 5: 4.0, 6: 4.2, 7: 4.3}

    def total(shells):
        groups = {}
        for (n, l), k in shells.items():
            groups[n, max(l, 1) if l > 1 else 0] = groups.get((n, max(l, 1) if l > 1 else 0), 0) + k
        e = 0
        for (n, l), k in groups.items():
            s = (.3 if n == 1 else .35) * (k - 1)
            for (m, q), c in groups.items():
                if (m, q) != (n, l):
                    s += c * ((.85 if m == n - 1 else 1 if m < n - 1 else 0) if l == 0 else 1 if m < n or (m == n and q < l) else 0)
            e -= k * (Z - s) ** 2 / n_star[n] ** 2
        return e * fi.RY
    from first_ionization_hf import configuration
    atom = configuration(Z)
    n, l, *_ = fi.removed(Z)
    shell = (4, 2) if Z == 46 else (n, l)
    return total({q: k - (q == shell) for q, k in atom.items() if k - (q == shell)}) - total(atom)


def alternatives():
    """選定這條規則以前比較過的寫法：平均誤差，百分比。"""
    def frozen(Z):                                         # 拿走一顆以後，剩下的不重新配方
        n, l, k, d, _ = fi.removed(Z)
        r = float(fi.ratio_and_ruler(Z)[1])
        if l:
            eta = k - float(fi.p_repulsion(k)) / (128 * k)
            f = 8 * (k / 4 - float(fi.p_repulsion(k) - fi.p_repulsion(k - 1)) / 512) * eta - eta ** 2
        else:
            q, s = k + float(fi.LEAK) * (0 if n == 1 else d), 5 / 16 if n == 1 else fi.PAIR / 256
            eta = q - s * (k - 1)
            f = 2 * (q - 2 * s * (k - 1)) * eta - eta ** 2
        return fi.RY * f / r ** 2

    def s_only(Z, **change):                               # 只改外層 s 的一個數
        n, l, k, d, _ = fi.removed(Z)
        if l or n == 1:
            return fi.estimate(Z)
        return fi.RY * float(fi.s_ratio(k, change.get("leak", fi.LEAK) * d, change.get("pair", fi.F(fi.PAIR, 256))) / fi.RULER["s"] ** 2)
    ways = {"規則一": fi.simple, "Slater 1930": slater, "採用的規則": fi.estimate, "剩下的不重新配方": frozen,
            "不加 d 的 0.03": lambda Z: s_only(Z, leak=0), "s 的互斥用 77/256": lambda Z: s_only(Z, pair=fi.F(77, 256))}
    return {name: mean(abs(fi.error(way(Z), Z)) for Z in fi.measured()) for name, way in ways.items()}


def summary(table):
    known = [r for r in table if r["outcome"]]
    free = [r for r in known if r["outcome"] != "ruler"]
    fitted = {Z for r in fi.FITTED_ON.values() for Z in r}
    size = lambda rs, key: mean(abs(r[key]) for r in rs)
    for name, rs in (("有實測", known), ("不含定尺", free), ("連新數也沒用過", [r for r in free if r["Z"] not in fitted])):
        print(name, len(rs), *(f"{size(rs, k):.1f}" for k in ("estimate_error_pct", "corrected_error_pct", "hf_error_pct")))
        for b in "spdf":
            part = [r for r in rs if r["block"] == b]
            worst = max(part, key=lambda r: abs(r["estimate_error_pct"]))
            print("  ", b, len(part), f"{size(part, 'estimate_error_pct'):.1f}", f"HF {size(part, 'hf_error_pct'):.1f}",
                  worst["symbol"], f"{worst['estimate_error_pct']:+.0f}")
    for key in ("estimate_error_pct", "corrected_error_pct"):
        print(key, [sum(fi.band(r[key]) == i for r in free) for i in range(6)])
    for i in range(6):
        print("初估級", i, " ".join(r["symbol"] for r in known if fi.band(r["estimate_error_pct"]) == i))
    for o in ("rescued", "partly rescued", "no change", "worse", "already within 5%", "ruler"):
        rs = [r["symbol"] for r in known if r["outcome"] == o]
        print(o, len(rs), " ".join(rs))
    close = [r for r in free if abs(r["estimate_error_pct"]) <= 5]
    print("5% 以內", len(close), "其中藏著 8% 以上的", sum(max(abs(r[k]) for k in ("cloud_pct", "relativity_pct", "avoidance_pct")) >= 8 for r in close))
    for r in free:
        if abs(r["corrected_error_pct"]) > 10:
            print(r["symbol"], *(f"{r[k]:+.0f}" for k in ("corrected_error_pct", "corrected_cloud_pct", "relativity_pct", "avoidance_pct")))


if __name__ == "__main__":
    table = rows()
    write(table)
    summary(table)
    print("重定", refit())
    print({k: round(v, 1) for k, v in alternatives().items()})
