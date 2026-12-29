"""第一與第二游離能的總表與圖：寫出 data/two_ionizations.csv 與 docs/pictures/10_two_ionizations_{zh,en}.svg，
並印出 THEORY 第五部最後一節用到的數字。不需要額外的套件。"""
import csv
from pathlib import Path

from yao_orbitals import ELEMENTS
from yao_orbitals import first_ionization as fi
from yao_orbitals import two_ionizations as ti

ROOT = Path(__file__).resolve().parents[2]
NAMES = {"old": "old_ruler", "true_n": "true_n_ruler", "middle": "middle_ruler"}


def rows():
    out = []
    groups = {i: set(ti.compared(i)) for i in (1, 2)}
    for e in ELEMENTS:
        Z = e["Z"]
        r = {"Z": Z, "symbol": e["symbol"], "name_zh": fi.MEASURED[Z]["name_zh"], "block": "spdf"[e["l"]], "period": fi.period(Z)}
        for i, tag in ((1, "first"), (2, "second")):
            step = ti.steps(Z)[i - 1] if i <= len(ti.steps(Z)) else None
            ref = ti.reference(Z, i)
            kind = fi.MEASURED[Z]["kind"] if i == 1 else ti.HIGHER.get(Z, {}).get("kind", "none")
            r[f"{tag}_removed"] = "" if step is None else ("1s" if step[0] == "1s" else f"{step[1]}{step[0]}") + str(step[2])
            r[f"{tag}_reference_eV"] = "" if ref is None else ref
            if i == 2:
                r["second_uncertainty_eV"] = ti.HIGHER.get(Z, {}).get("uncertainty") or ""
            r[f"{tag}_reference_kind"], r[f"{tag}_compared"] = kind, "yes" if Z in groups[i] else ""
            for ruler, name in NAMES.items():
                v = ti.ionization(Z, i, ruler)
                r[f"{tag}_{name}_eV"] = "" if v is None else f"{v:.2f}"
                r[f"{tag}_{name}_error_pct"] = f"{ti.percent(v, Z, i) + 0:.1f}".replace("-0.0", "0.0") if v is not None and kind in ("measured", "interpolated") else ""
        out.append(r)
    return out


def write(table, path=ROOT / "data" / "two_ionizations.csv"):
    with path.open("w", newline="", encoding="utf-8") as fo:
        w = csv.DictWriter(fo, list(table[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(table)


# ---------------------------------------------------------------- 圖
LOW = ["#efefef", "#dce8f5", "#b9d1ec", "#8cb4e0", "#5a92d0", "#4a86c8"]       # 和圖 9 相同
HIGH = ["#efefef", "#fbe2de", "#f5c3bb", "#ec9b90", "#e0685c", "#d9564a"]
FONT = "'Noto Sans TC','PingFang TC','Microsoft JhengHei',Arial,sans-serif"


def place(e):
    row, l, k = fi.period(e["Z"]) - 1, e["l"], e["k"]
    if l == 0:
        return (17 if e["Z"] == 2 else k - 1), row
    return (11 + k, row) if l == 1 else (1 + k, row) if l == 2 else (1 + k, row + 2.35)


def picture(zh):
    t = (lambda a, b: a) if zh else (lambda a, b: b)
    w, h, top = 56, 56, 44
    panel = top + 9.35 * h + 18
    s = []
    text = lambda x, y, v, size, color="#1b1b1b", anchor="middle", weight="400": s.append(
        f'<text x="{x:g}" y="{y:g}" font-size="{size}" fill="{color}" text-anchor="{anchor}" font-weight="{weight}">{v}</text>')
    for i, (ruler, title) in enumerate((("old", t("第二游離能的誤差（%）：舊尺", "Error of the second ionization energy (%): old ruler")),
                                        ("middle", t("第二游離能的誤差（%）：折衷尺", "Error of the second ionization energy (%): middle ruler")))):
        y0 = i * panel
        text(4, y0 + 26, title, 20, anchor="start", weight="600")
        for k, name in enumerate(("≤ 5", "5–10", "10–15", "15–33", "33–50", "&gt; 50")):
            x = 4 + 3.15 * w + 100 * k
            s.append(f'<rect x="{x:g}" y="{y0 + top + 12:g}" width="16" height="16" fill="{LOW[k]}" stroke="#c9c9c9"/>'
                     f'<rect x="{x + 16:g}" y="{y0 + top + 12:g}" width="16" height="16" fill="{HIGH[k]}" stroke="#c9c9c9"/>')
            text(x + 38, y0 + top + 25, name, 13, anchor="start")
        text(4 + 3.15 * w, y0 + top + 50, t("藍：算得太低　紅：算得太高　粗框：拿來定折衷尺　–：沒有可比的值",
                                             "Blue: too low; red: too high; thick frame: sets the middle ruler; –: nothing to compare"), 13, "#5f5f5f", "start")
        for e in ELEMENTS:
            Z = e["Z"]
            x, y = place(e)
            x, y = 4 + x * w, y0 + top + y * h
            known = ti.HIGHER.get(Z, {}).get("kind") in ("measured", "interpolated")
            err = ti.percent(ti.ionization(Z, 2, ruler), Z, 2) if known else None
            fill = "#ffffff" if err is None else (LOW if err < 0 else HIGH)[fi.band(err)]
            frame = ruler == "middle" and e["symbol"] in ti.EXCLUDED[2]
            s.append(f'<rect x="{x + 1.5:g}" y="{y + 1.5:g}" width="{w - 3}" height="{h - 3}" fill="{fill}" '
                     f'stroke="{"#1b1b1b" if frame else "#c9c9c9"}" stroke-width="{2.5 if frame else 1}"/>')
            text(x + 5, y + 13, Z, 9.5, "#5f5f5f", "start")
            text(x + w / 2, y + 30, e["symbol"], 17)
            text(x + w / 2, y + 47, "–" if err is None else "0" if round(err) == 0 else f"{err:+.0f}".replace("-", "−"), 14)
    W, H = 18 * w + 8, 2 * panel
    label = t("118 個元素第二游離能的誤差：舊尺與折衷尺", "Errors of the second ionization energy: old and middle rulers")
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W:g} {H:g}" width="{W:g}" height="{H:g}" font-family="{FONT}" role="img" '
            f'aria-label="{label}">\n<rect width="100%" height="100%" fill="#ffffff"/>\n' + "\n".join(s) + "\n</svg>\n")


def draw(folder=ROOT / "docs" / "pictures"):
    for lang in ("zh", "en"):
        (folder / f"10_two_ionizations_{lang}.svg").write_text(picture(lang == "zh"), encoding="utf-8", newline="\n")


# ---------------------------------------------------------------- THEORY 的表
def comparison():
    """[(名稱, 第一的個數, 三把尺, 第二的個數, 三把尺), ...]"""
    zs = {i: ti.compared(i) for i in (1, 2)}
    groups = [("all", lambda e: True)] + [(b, lambda e, l=l: e["l"] == l) for l, b in enumerate("spdf")]
    out = []
    for name, keep in groups:
        r = [name]
        for i in (1, 2):
            part = [Z for Z in zs[i] if keep(ELEMENTS[Z - 1])]
            r += [len(part)] + [round(ti.mean_error(i, u, part)) for u in ti.RULERS]
        out.append(r)
    return out


def bands():
    return [[sum(fi.band(ti.percent(ti.ionization(Z, 2, u), Z, 2)) == k for Z in ti.compared(2)) for u in ti.RULERS] for k in range(6)]


def shares():
    """由每一排的 2 族各定一次比例：[(元素, 比例, 第二游離能平均誤差), ...]"""
    out = []
    for p, s in zip(range(2, 8), ("Be", "Mg", "Ca", "Sr", "Ba", "Ra")):
        head = ti.HEAD["s"][p]
        x = (ti.root(ti.reference(fi.Z_OF[s], 2)) - head - 1 / p) / (head - 1 / p)
        out.append((s, x, ti.mean_error(2, "middle", share=x)))
    return out


def far():
    """折衷尺差 15% 以上的：{1: [(元素, 誤差)], 2: ...}"""
    out = {}
    for i in (1, 2):
        e = [(ELEMENTS[Z - 1]["symbol"], ti.percent(ti.ionization(Z, i), Z, i)) for Z in ti.compared(i)]
        out[i] = [(s, round(x)) for s, x in e if abs(x) > 15]
    return out


if __name__ == "__main__":
    write(rows())
    draw()
    print("比例", round(ti.SHARE, 4), "d", round(ti.D_STEP, 5), "f", round(ti.F_STEP, 5))
    for i in (1, 2, 3):
        print("第", i, len(ti.compared(i)), {u: round(ti.mean_error(i, u), 1) for u in ti.RULERS})
    print("四個修正，同一批", round(sum(abs(fi.error(fi.corrected(Z), Z)) for Z in ti.compared(1)) / len(ti.compared(1)), 1))
    print(*comparison(), sep="\n")
    print(bands())
    print([(s, round(a, 2), round(b, 1)) for s, a, b in shares()])
    print(far())
    real = [Z for Z in ti.compared(2) if ti.HIGHER[Z]["kind"] == "measured"]
    print("只含直接量到的", len(real), round(ti.mean_error(2, "middle", real), 1))
    for s in ("S", "Na", "Au"):
        Z = fi.Z_OF[s]
        for u in ti.RULERS:
            kind, n, m, q, d, row = ti.steps(Z)[1]
            print(s, u, ti.steps(Z)[1], [round(v, 4) for v in ti.line(kind, n, d, ti.inner_f(Z), row, u)],
                  [round(ti.shield(kind, k), 4) for k in (m, m - 1)], round(ti.ionization(Z, 2, u), 2), ti.reference(Z, 2))
