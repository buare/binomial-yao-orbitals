"""畫出規則十的五張圖、相對論的一張圖與第一游離能的兩張圖（中文與英文）。需要 matplotlib 與一套中文字型。用法：python make_pictures.py [輸出資料夾 [只畫哪幾張，如 6_relativity]]"""
import sys
from math import comb
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.font_manager as fm
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle

from yao_orbitals import ELEMENTS
from yao_orbitals import first_ionization as fi
from yao_orbitals.pictures import h2, h2_ground, p_shell
from yao_orbitals.weighted import evaluate, spin_orbit_weights, weighted_expansion

INK, EL, EMPTY, GREY, ARROW = "#1b1b1b", "#c2410c", "#b9b9b9", "#5f5f5f", "#1d4e89"
names = {f.name for f in fm.fontManager.ttflist}
CJK = next((n for n in ("Noto Sans CJK TC", "Noto Sans TC", "Microsoft JhengHei", "PingFang TC", "Noto Sans CJK JP", "WenQuanYi Zen Hei") if n in names), None)
plt.rcParams.update({"font.family": [CJK, "DejaVu Sans"] if CJK else ["DejaVu Sans"], "axes.unicode_minus": False, "font.size": 12,
                     "axes.titlesize": 14, "axes.titlelocation": "left", "savefig.dpi": 200, "savefig.bbox": "tight",
                     "axes.spines.top": False, "axes.spines.right": False})


def num(x, d=0):
    return f"{x:.{d}f}".replace("-", "−")


def hexagram(ax, code, x, y, w=0.62, dy=0.125):
    for i, c in enumerate(code):
        yy = y + i * dy + (0.07 if i >= 3 else 0)
        for x0, ww in ([(x - w / 2, w)] if c == "1" else [(x - w / 2, w * .4), (x + w * .1, w * .4)]):
            ax.add_patch(Rectangle((x0, yy), ww, 0.07, fc=EL if c == "1" else EMPTY, ec="none"))


def cells(ax, code, x, y, z=0.62, share=1.0):
    """氫分子的四格：左右是原子，下排自旋向上，上排自旋向下。"""
    for i, c in enumerate(code):
        cx, cy = x + (i % 2 - 1) * z, y + (0 if i // 2 else -z)
        ax.add_patch(Rectangle((cx + .03, cy + .03), z - .06, z - .06, fc=EL if c == "1" else "white", ec=GREY, lw=1, alpha=share))
        if c == "1":
            ax.text(cx + z / 2, cy + z / 2, "↓" if i // 2 else "↑", color="white", ha="center", va="center", fontsize=13)


def arrow(ax, p, q, lw=2.2, style="<->"):
    ax.annotate("", q, p, arrowprops=dict(arrowstyle=style, color=ARROW, lw=lw, shrinkA=0, shrinkB=0))


def canvas(w, h, xlim, ylim, title):
    fig, ax = plt.subplots(figsize=(w, h))
    ax.set(xlim=xlim, ylim=ylim)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(title)
    return fig, ax


def shape(t):
    fig, ax = plt.subplots(figsize=(6, 4.4))
    for j in range(-3, 4):
        for i in range(comb(6, 3 + j)):
            ax.add_patch(Rectangle((j - .42, i + .06), .84, .88, fc=EL, ec="none", alpha=.85))
    x = np.linspace(-3.6, 3.6, 200)
    ax.plot(x, 20 * np.exp(-x * x / 3), color=INK, lw=1.8)
    ax.text(1.35, 16.6, t("曲線：高斯\n20·exp(−j²/3)", "Curve: Gaussian\n20·exp(−j²/3)"), va="center")
    ax.set(xlim=(-3.8, 3.8), ylim=(0, 22), xticks=range(-3, 4), yticks=range(0, 21, 5), xlabel=t("位置 j", "Position j"),
           ylabel=t("路徑數 C(6, 3+j)", "Number of paths, C(6, 3+j)"))
    ax.set_xticklabels([num(j) for j in range(-3, 4)])
    ax.set_title(t("64 條路徑疊成一個軌域的形狀", "64 paths stack into the shape of an orbital"))
    return fig


def collision(t):
    codes, H = p_shell(3)
    s = H[codes.index("101010"), codes.index("110001")]
    fig, ax = canvas(7.6, 4.0, (0, 9.6), (-.75, 4.0), t("一支箭頭，就是兩個電子碰撞一次", "One arrow is one collision of two electrons"))
    for x0, code, name in ((1.5, "110001", t("損 110001", "損 Sun 110001")), (6.0, "101010", t("既濟 101010", "既濟 Ji Ji 101010"))):
        for i, c in enumerate(code):
            cx, cy = x0 + (i % 3) * .85, 1.1 + (i // 3) * .95
            ax.add_patch(Rectangle((cx, cy), .8, .8, fc=EL if c == "1" else "white", ec=GREY, lw=1.1))
            if c == "1":
                ax.text(cx + .4, cy + .4, "↓" if i // 3 else "↑", color="white", ha="center", va="center", fontsize=16)
        for i, m in enumerate(("+1", "0", "−1")):
            ax.text(x0 + i * .85 + .4, .95, m, ha="center", va="top", color=GREY)
        ax.text(x0 + 1.25, 3.2, name, ha="center", va="bottom", fontsize=13)
    ax.text(1.35, 1.5, t("自旋上", "spin up"), ha="right", va="center", color=GREY)
    ax.text(1.35, 2.45, t("自旋下", "spin down"), ha="right", va="center", color=GREY)
    ax.text(1.35, .78, t("方向 m", "direction m"), ha="right", va="center", color=GREY)
    arrow(ax, (4.35, 1.95), (5.75, 1.95), 3)
    ax.text(5.05, 2.12, t(f"強度 {num(s)}", f"strength {num(s)}"), ha="center", va="bottom", color=ARROW)
    ax.text(4.9, -.05, t("自旋上的電子：0 → −1　　自旋下的電子：−1 → 0", "Spin-up electron: 0 → −1     Spin-down electron: −1 → 0"), ha="center", va="center")
    ax.text(4.9, -.55, t("碰撞前後，總方向都是 0，總自旋不變", "Total direction is 0 before and after; total spin is unchanged"), ha="center", va="center", color=ARROW)
    return fig


def nitrogen(t):
    codes, H = p_shell(3)
    trio = ("110001", "101010", "011100")
    i = [codes.index(c) for c in trio]
    M = H[np.ix_(i, i)]
    E = np.linalg.eigvalsh(M)
    fig, ax = canvas(8.2, 4.6, (-.6, 6.9), (-.45, 4.0), t("氮：三個卦互相碰撞，得到三個能階", "Nitrogen: three hexagrams collide and give three levels"))
    pos = ((.55, 2.55), (1.95, .35), (3.35, 2.55))
    label = (t("損", "損 Sun"), t("既濟", "既濟 Ji Ji"), t("恆", "恆 Heng"))
    for k, (x, y) in enumerate(pos):
        hexagram(ax, trio[k], x, y)
        ax.text(x, y + (1.0 if k != 1 else -.12), t(f"{label[k]}　自身 {num(M[k, k])}", f"{label[k]}, own {num(M[k, k])}"), ha="center", va="bottom" if k != 1 else "top")
    arrow(ax, (1.02, 2.95), (2.88, 2.95), 4)
    arrow(ax, (.68, 2.4), (1.55, 1.3), 2)
    arrow(ax, (3.22, 2.4), (2.35, 1.3), 2)
    ax.text(1.95, 3.05, num(M[0, 2]), ha="center", va="bottom", color=ARROW, fontsize=13)
    ax.text(.82, 1.78, num(M[0, 1]), ha="center", va="center", color=ARROW, fontsize=13)
    ax.text(3.08, 1.78, num(M[1, 2]), ha="center", va="center", color=ARROW, fontsize=13)
    ax.text(4.45, 3.55, t("能階（F₂）　損：既濟：恆", "Level (F₂)     損 : 既濟 : 恆"), color=GREY, va="center")
    for y, e, s, r in ((2.85, E[2], "²P", "1/2 : 0 : 1/2"), (1.85, E[1], "²D", "1/6 : 2/3 : 1/6"), (.4, E[0], "⁴S", "1/3 : 1/3 : 1/3")):
        ax.plot([4.45, 6.85], [y, y], color=INK, lw=2)
        ax.text(4.45, y + .08, f"{s}   {num(round(e) + 0)}", va="bottom")
        ax.text(6.85, y - .08, r, va="top", ha="right", color=GREY)
    return fig


def bond(t):
    e, w = h2_ground(1.4)
    apart = h2_ground(10.0)[0]
    codes, H = h2(1.4)
    hop = H[codes.index("1001"), codes.index("1010")]
    fig, ax = canvas(9, 4.2, (0, 12.4), (-.3, 5.0), t("氫分子：電子在兩個原子的格子間跳動，就是化學鍵", "H₂: electrons hopping between the cells of two atoms make the bond"))
    for code, x, y in (("1001", 2.0, 3.75), ("0110", 2.0, 1.05), ("1010", 6.4, 3.75), ("0101", 6.4, 1.05)):
        cells(ax, code, x, y)
        ax.text(x + (-.8 if x < 4 else .8), y, f"{code}\n{100 * w[code]:.1f}%", ha="right" if x < 4 else "left", va="center")
    for p, q in (((2.8, 3.75), (5.6, 3.75)), ((2.8, 1.05), (5.6, 1.05)), ((2.8, 3.2), (5.6, 1.6)), ((2.8, 1.6), (5.6, 3.2))):
        arrow(ax, p, q, 2.4)
    ax.text(4.2, 3.95, t(f"跳一格 {num(hop, 3)}", f"one hop {num(hop, 3)}"), color=ARROW, ha="center")
    ax.text(2.0, -.05, t("各在一個原子", "one on each atom"), ha="center", color=GREY)
    ax.text(6.4, -.05, t("擠在同一原子", "both on one atom"), ha="center", color=GREY)
    ax.text(8.5, 4.0, t("能量（Hartree）", "Energy (Hartree)"), color=GREY, va="center")
    for y, s, v in ((3.0, t("兩個分開的氫", "two separate H"), apart), (1.35, t("氫分子", "H₂ molecule"), e)):
        ax.plot([8.5, 12.3], [y, y], color=INK, lw=2)
        ax.text(8.5, y + .12, f"{s}  {num(v, 3)}", va="bottom")
    arrow(ax, (12.0, 2.94), (12.0, 1.42), 2, "->")
    ax.text(11.85, 2.45, t(f"成鍵，低 {apart - e:.3f}", f"bond, lower by {apart - e:.3f}"), color=ARROW, ha="right", va="center")
    return fig


def stretch(t):
    Rs = (1.0, 1.4, 2.0, 3.0, 5.0)
    fig, ax = canvas(9, 3.9, (-1.9, 11.6), (-.9, 4.2), t("把氫分子慢慢拉開：擠在一起的站位逐漸消失", "Pulling H₂ apart: the crowded patterns fade away"))
    for k, R in enumerate(Rs):
        w = h2_ground(R)[1]
        x = 1.0 + 2.35 * k
        for y, pair in ((2.75, ("1001", "0110")), (.55, ("1010", "0101"))):
            s = w[pair[0]] + w[pair[1]]
            z = 1.62 * s ** .5            # 面積與比例成正比
            ax.add_patch(Rectangle((x - z / 2, y - z / 2), z, z, fc=EL if y > 2 else ARROW, ec="none"))
            ax.text(x, y - 1.0, f"{100 * s:.1f}%", ha="center", va="center")
        ax.text(x, 3.95, f"R = {R:g}", ha="center", va="center")
    ax.text(-.15, 2.75, t("各在\n一個原子", "one on\neach atom"), ha="right", va="center", color=GREY)
    ax.text(-.15, .55, t("擠在\n同一原子", "both on\none atom"), ha="right", va="center", color=GREY)
    ax.text(11.6, -.85, t("R：兩原子的距離（Bohr）。方塊面積＝比例", "R: distance between the atoms (Bohr). Square area = share"), ha="right", va="center", color=GREY, fontsize=11)
    return fig


def relativity(t, q=1.285):
    """左：六爻由 3+3 改分成 4+2。右：每個卦是一塊，高度是它的份量 q^p；虛線是不計相對論的整數。"""
    up = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
    tint = lambda p: EL if p > 0 else ARROW if p < 0 else "#8a8a8a"
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.6, 5.4), width_ratios=(1, 2.15))
    fig.subplots_adjust(wspace=.12)
    a.set(xlim=(0, 5), ylim=(0, 9.6))
    a.axis("off")
    for x, sizes, colors in ((.35, (.34,) * 6, ("#8a8a8a",) * 6), (3.0, (.34 * q,) * 4 + (.34 / q ** 2,) * 2, (EL,) * 4 + (ARROW,) * 2)):
        for i, (s, c) in enumerate(zip(sizes, colors)):
            y = 1.9 + i * .82 + (.55 if i >= (3 if x < 1 else 4) else 0)
            a.add_patch(Rectangle((x, y - s / 2), 1.35, s, fc=c, ec="none"))
    a.annotate("", (2.75, 4.2), (1.95, 4.2), arrowprops=dict(arrowstyle="->", color=INK, lw=1.8))
    a.text(1.02, 7.75, "3 + 3", ha="center", fontsize=15)
    a.text(3.67, 7.75, "4 + 2", ha="center", fontsize=15)
    a.text(1.02, .75, t("不計相對論\n六爻同重", "no relativity\nequal weights"), ha="center", va="center", color=GREY)
    a.text(3.67, .75, t("加入相對論\n有重有輕", "with relativity\nunequal weights"), ha="center", va="center", color=GREY)
    a.text(4.45, 3.13, "q", va="center", fontsize=14)
    a.text(4.45, 6.14, "q⁻²", va="center", fontsize=14)
    a.set_title(t("相對論改變每一爻的份量", "Each line changes weight"))
    for k, row in enumerate(weighted_expansion(spin_orbit_weights(1))):
        y = 0
        for p, c in sorted(row.items(), reverse=True):
            h = q ** p
            for i in range(c):
                b.add_patch(Rectangle((k - .36, y + i * h + .05 * h), .72, .9 * h, fc=tint(p), ec="none"))
            if c * h > 1.5 and k not in (0, 6):
                b.text(k, y + c * h / 2, f"{c if c > 1 else ''}q{str(p).translate(up) if p != 1 else ''}" if p else str(c), ha="center", va="center",
                       fontsize=11, color=INK, bbox=dict(fc="white", ec="none", pad=1.6))
            y += c * h
        n = comb(6, k)
        b.plot([k - .46, k + .46], [n, n], color=INK, lw=1.6, ls=(0, (3, 2)))
        b.text(k, max(y, n) + .35, "1" if k in (0, 6) else f"{evaluate(row, q):.2f}", ha="center", va="bottom", fontsize=13)
    b.set(xlim=(-.6, 6.6), ylim=(0, 25), xticks=range(7), yticks=range(0, 21, 5), xlabel=t("陽爻數（電子數）", "Number of yang lines (electrons)"),
          ylabel=t("加權後的總和", "Weighted sum"))
    b.set_title(t("鐵離子 Fe¹⁹⁺，q = 1.285：每一塊是一個卦", "Iron ion Fe¹⁹⁺, q = 1.285: each block is one code"))
    b.text(-.5, 22.2, t("虛線：原來的整數\n1、6、15、20、15、6、1", "Dashed: the original integers\n1, 6, 15, 20, 15, 6, 1"), va="top", color=GREY)
    for i, (c, s) in enumerate(((EL, t("變重", "heavier")), ("#8a8a8a", t("不變", "unchanged")), (ARROW, t("變輕", "lighter")))):
        b.add_patch(Rectangle((5.15, 21.6 - 1.5 * i), .22, .9, fc=c, ec="none"))
        b.text(5.47, 22.05 - 1.5 * i, s, va="center", color=GREY)
    return fig


# 誤差的顏色：藍是算得太低，紅是算得太高，六級
LOW = ["#efefef", "#dce8f5", "#b9d1ec", "#8cb4e0", "#5a92d0", "#4a86c8"]
HIGH = ["#efefef", "#fbe2de", "#f5c3bb", "#ec9b90", "#e0685c", "#d9564a"]


def ionization(t):
    fig, ax = plt.subplots(figsize=(13, 5.2))
    Z, known = range(1, 119), fi.measured()
    ax.plot(Z, [fi.simple(z) for z in Z], color="#9a9a9a", lw=1.6, ls=(0, (4, 3)), label=t("規則一：氫的電子雲", "First rule: hydrogen's clouds"))
    ax.plot(Z, [fi.estimate(z) for z in Z], color=EL, lw=1.8, marker="o", ms=3.2, label=t("初估：加上一把尺", "Estimate: one ruler added"))
    ax.plot(known, [fi.MEASURED[z]["ie"] for z in known], color=INK, lw=1.8, marker="o", ms=3.2, label=t("實測", "Measured"))
    for z in (2, 10, 18, 36, 54, 86, 3, 11, 19, 37, 55, 87, 30, 48, 80):
        e, noble = ELEMENTS[z - 1]["symbol"], z in fi.PERIOD_ENDS or z in (30, 48, 80)
        v = max(fi.MEASURED[z]["ie"], fi.estimate(z)) if noble else min(fi.MEASURED[z]["ie"], fi.estimate(z))
        ax.annotate(e, (z, v), (0, 6 if noble else -16), textcoords="offset points", ha="center", color=INK, fontsize=12)
    ax.set(xlim=(0, 119), ylim=(0, 27), xticks=range(0, 119, 10), xlabel=t("原子序", "Atomic number"), ylabel=t("第一游離能（eV）", "First ionization energy (eV)"))
    ax.grid(axis="y", color="#e2e2e2", lw=.8)
    ax.set_axisbelow(True)
    ax.legend(loc="upper right", frameon=False)
    ax.set_title(t("118 個元素的第一游離能：104 號以後沒有實測", "First ionization energies of 118 elements: none measured beyond 103"))
    return fig


def place(e):
    """週期表上的 (直行, 橫列)；f 區另放兩列。"""
    row, l, k = fi.period(e["Z"]) - 1, e["l"], e["k"]
    if l == 0:
        return (17 if e["Z"] == 2 else k - 1), row
    return (11 + k, row) if l == 1 else (1 + k, row) if l == 2 else (1 + k, row + 2.35)


def errors(t):
    fig, axes = plt.subplots(2, 1, figsize=(13, 15.6))
    known = set(fi.measured())
    for ax, value, title in ((axes[0], fi.estimate, t("初估的誤差（%）", "Error of the estimate (%)")),
                             (axes[1], fi.corrected, t("加上四個修正以後（%）", "After the four corrections (%)"))):
        for e in ELEMENTS:
            x, y = place(e)
            err = fi.error(value(e["Z"]), e["Z"]) if e["Z"] in known else None
            ruler = e["symbol"] in fi.RULER_ELEMENTS
            fc = "white" if err is None else (LOW if err < 0 else HIGH)[fi.band(err)]
            ax.add_patch(Rectangle((x + .03, -y + .03), .94, .94, fc=fc, ec=INK if ruler else "#c9c9c9", lw=1.8 if ruler else .8))
            ax.text(x + .08, -y + .9, e["Z"], fontsize=7.5, va="top", color=GREY)
            ax.text(x + .5, -y + .56, e["symbol"], fontsize=13, ha="center", va="center", color=INK)
            label = "–" if err is None else "0" if round(err) == 0 else f"{err:+.0f}".replace("-", "−")
            ax.text(x + .5, -y + .2, label, fontsize=11, ha="center", va="center", color=INK)
        for i, name in enumerate(("≤ 5", "5–10", "10–15", "15–33", "33–50", "> 50")):
            x = 3.1 + 1.85 * i
            ax.add_patch(Rectangle((x, .45), .32, .32, fc=LOW[i], ec="#c9c9c9", lw=.8))
            ax.add_patch(Rectangle((x + .32, .45), .32, .32, fc=HIGH[i], ec="#c9c9c9", lw=.8))
            ax.text(x + .72, .6, name, va="center", fontsize=10.5)
        ax.text(3.1, .12, t("藍：算得太低　紅：算得太高　粗框：定尺用的元素　–：沒有實測",
                            "Blue: too low   Red: too high   Thick frame: ruler elements   –: not measured"), va="center", fontsize=10.5, color=GREY)
        ax.set(xlim=(-.05, 18.05), ylim=(-8.45, 1.05))
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title(title)
    fig.subplots_adjust(hspace=.06)
    return fig


ALL = {"1_shape": shape, "2_collision": collision, "3_nitrogen": nitrogen, "4_bond": bond, "5_stretch": stretch, "6_relativity": relativity,
       "8_ionization": ionization, "9_errors": errors}


def main(out, only=()):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    for lang in ("zh", "en"):
        t = (lambda zh, en: zh) if lang == "zh" else (lambda zh, en: en)
        for name, f in ALL.items():
            if only and name not in only:
                continue
            fig = f(t)
            fig.savefig(out / f"{name}_{lang}.png", dpi=130 if name[0] in "89" else 200)
            plt.close(fig)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).resolve().parents[2] / "docs" / "pictures", sys.argv[2:])
