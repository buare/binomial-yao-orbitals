"""由套件資料產生 docs/periodic_table.svg 與 data/periodic_table.csv。"""
import csv
from pathlib import Path

from yao_orbitals import ELEMENTS, code, hund_term, shell_code

ROOT = Path(__file__).resolve().parents[2]
COLOR = ["#f2b705", "#1d7fbf", "#d8432f", "#7a4fa3"]
STEP = [6, 5, 4, 3.2]
CW, CH, X0, Y0 = 62, 104, 14, 86
SUP = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")
TOP = [0, 2, 10, 18, 36, 54, 86, 118]


def place(e):
    Z, l, k = e["Z"], e["l"], e["k"]
    period = next(i for i in range(1, 8) if Z <= TOP[i])
    if l == 0:
        return period - 1, 17 if Z == 2 else k - 1
    if l == 1:
        return period - 1, 11 + k
    if l == 2:
        return period - 1, 1 + k
    return period + 1.3, 2 + k


def shells(e):
    """例外元素畫實際的卦，略去已滿的 s2 與 f14。"""
    if not e["exception"]:
        return [(e["n"], e["l"], e["k"])]
    return sorted(((n, l, k) for n, l, k in e["actual"] if (l, k) not in ((0, 2), (3, 14))), key=lambda t: -t[1])


def glyph(l, k, x, bottom, w=19):
    out, w_code, s = [], shell_code(l, k), STEP[l]
    half = len(w_code) // 2
    for i, b in enumerate(w_code):
        y = bottom - i * s - (s * 0.7 if i >= half else 0) - s * 0.6
        if b:
            out.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{w}" height="{s * .6:.1f}"/>')
        else:
            out.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{w * .4:.1f}" height="{s * .6:.1f}"/>'
                       f'<rect x="{x + w * .6:.1f}" y="{y:.1f}" width="{w * .4:.1f}" height="{s * .6:.1f}"/>')
    return "".join(out)


def main():
    W, H = X0 * 2 + 18 * CW, int(Y0 + 9.5 * CH)
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" font-family="Noto Sans TC, Microsoft JhengHei, PingFang TC, sans-serif">',
         f'<rect width="{W}" height="{H}" fill="#fff"/>',
         '<text x="14" y="38" font-size="26" font-weight="700">以爻卦表示的週期表：118 個元素，32 種卦</text>',
         '<text x="14" y="64" font-size="15">實線為陽爻（電子），斷線為陰爻（空位），初爻在最下。下半自旋向上，上半自旋向下。虛線框為排布例外，畫實際的卦。</text>']
    for e in ELEMENTS:
        r, c = place(e)
        x, y = X0 + c * CW, Y0 + r * CH
        dash = ' stroke-dasharray="4 3"' if e["exception"] else ""
        col = COLOR[e["l"]]
        o.append(f'<rect x="{x + 1.5}" y="{y + 1.5}" width="{CW - 3}" height="{CH - 3}" rx="3" fill="{col}" fill-opacity=".13" stroke="{col}" stroke-width="1.6"{dash}/>')
        o.append(f'<text x="{x + CW / 2}" y="{y + 15}" font-size="11" text-anchor="middle">{e["Z"]}</text>'
                 f'<text x="{x + CW / 2}" y="{y + 32}" font-size="16" font-weight="700" text-anchor="middle">{e["symbol"]}</text>')
        sh = shells(e)
        start = x + CW / 2 - (len(sh) * 23 - 4) / 2
        o.append("<g>" + "".join(glyph(l, k, start + i * 23, y + 85) for i, (n, l, k) in enumerate(sh)) + "</g>")
        lab = "".join(f"{n}{'spdf'[l]}{str(k).translate(SUP)}" for n, l, k in sh)
        o.append(f'<text x="{x + CW / 2}" y="{y + 98}" font-size="11" text-anchor="middle">{lab}</text>')
    o.append("</svg>")
    (ROOT / "docs" / "periodic_table.svg").write_text("\n".join(o), encoding="utf-8")
    with open(ROOT / "data" / "periodic_table.csv", "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow(["Z", "symbol", "last_shell_code", "electrons_in_shell", "term_from_code", "observed_term", "exception", "actual_valence"])
        for e in ELEMENTS:
            w.writerow([e["Z"], e["symbol"], code(e["Z"]), e["k"], hund_term(e["l"], e["k"]), e["observed"] or "", int(e["exception"]),
                        " ".join(f"{n}{'spdf'[l]}{k}" for n, l, k in e["actual"])])


if __name__ == "__main__":
    main()
