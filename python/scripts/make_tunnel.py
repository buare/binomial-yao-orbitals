"""畫隧道圖：展開式與升降算符從山的兩邊進來，在同一個矩陣會合。輸出 docs/pictures/7_tunnel_{zh,en}.svg。"""
from pathlib import Path

TEXT = {
    "zh": {"label": "隧道圖：展開式與升降算符在同一個矩陣會合，再代入常數，到達實測值",
           "top": "不變量：決定會合點的數值", "left": ("西口", "展開式"), "right": ("東口", "升降算符"),
           "ls": ("寫多項式", "比較係數"), "rs": ("寫 a、a†", "矩陣相乘"), "meet": "會合：同一個矩陣",
           "h": "氫：1, 2, 3, …", "o": "氧：−15 與 −15",
           "const": "代入物理常數與徑向積分", "out": "游離能（實測）", "vh": "氫 13.598 eV", "vo": "氧 13.618 eV"},
    "en": {"label": "Tunnel: the expansion and the ladder operators meet at one matrix; constants lead on to the measured values",
           "top": "invariants: fix the numbers where they meet", "left": ("west", "expansion"), "right": ("east", "ladders"),
           "ls": ("polynomial", "coefficients"), "rs": ("a and a†", "multiply"), "meet": "they meet: one matrix",
           "h": "H: 1, 2, 3, …", "o": "O: −15 and −15",
           "const": "constants and radial integrals", "out": "ionization energy (measured)",
           "vh": "H 13.598 eV", "vo": "O 13.618 eV"},
}
INK, MUTE, WOOD, FIRE, RED = "#1a1a1a", "#6b6b6b", "#8a5a2b", "#c9752d", "#b03a2e"


def worker(x, y, color, side):
    """戴安全帽的人，side = 1 時手伸向右邊。"""
    return (f'<g stroke="{color}" stroke-width="2.4" fill="none" stroke-linecap="round"><circle cx="{x}" cy="{y}" r="5" fill="#fff"/>'
            f'<path d="M{x} {y + 5}V{y + 21}M{x} {y + 21}l-5 11M{x} {y + 21}l5 11M{x} {y + 10}L{x + 14 * side} {y + 13}M{x} {y + 10}l{-7 * side} 8"/>'
            f'<path d="M{x - 7} {y - 2}h14M{x - 5} {y - 2}a5 5 0 0 1 10 0" fill="{color}"/></g>')


def draw(lang):
    t = TEXT[lang]

    def s(x, y, text, size=13, color=INK, bold=False, anchor="middle"):
        return (f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" fill="{color}"'
                + (' font-weight="700"' if bold else "") + f">{text}</text>")

    def arrow(d):
        return f'<path d="{d}" stroke="{INK}" stroke-width="2" fill="none" marker-end="url(#tn)"/>'

    x = f'<path d="M4 196L70 104L104 128L180 40L256 128L290 104L356 196Z" fill="#efe9dd" stroke="{WOOD}" stroke-width="1.6"/>'
    x += s(180, 22, t["top"], 14, RED, True) + arrow("M180 28V60")
    x += f'<path d="M20 196V160Q20 142 38 142H322Q340 142 340 160V196Z" fill="#fff" stroke="{WOOD}" stroke-width="2"/>'
    x += f'<circle cx="180" cy="168" r="25" fill="#fdf0c8"/>' + worker(167, 158, WOOD, 1) + worker(193, 158, FIRE, -1)
    for cx, a, b, c in ((82, t["left"], t["ls"], WOOD), (278, t["right"], t["rs"], FIRE)):
        x += s(cx, 162, b[0], 12.5) + s(cx, 180, b[1], 12.5)
        x += s(48 if cx < 180 else 312, 216, a[0], 12, MUTE) + s(48 if cx < 180 else 312, 234, a[1], 15, c, True)
    x += arrow("M126 171H150") + arrow("M234 171H210")
    x += arrow("M180 198V212") + f'<rect x="96" y="216" width="168" height="66" rx="5" fill="#fff" stroke="{INK}" stroke-width="1.6"/>'
    x += s(180, 235, t["meet"], 13, INK, True) + s(180, 254, t["h"], 13) + s(180, 272, t["o"], 13)
    x += arrow("M180 284V318") + s(180, 335, t["const"], 13, RED, True) + arrow("M180 342V364")
    x += f'<rect x="70" y="368" width="220" height="56" rx="5" fill="#f3f0e9" stroke="{WOOD}" stroke-width="1.6"/>'
    x += s(180, 388, t["out"], 13, INK, True) + s(125, 412, t["vh"], 13) + s(235, 412, t["vo"], 13)
    marker = (f'<defs><marker id="tn" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6" markerHeight="6" orient="auto">'
              f'<path d="M0 0L10 5L0 10z" fill="{INK}"/></marker></defs>')
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 360 430" style="width:100%;max-width:520px;background:#fbfaf7" '
            f'font-family="Noto Sans TC,PingFang TC,Microsoft JhengHei,Noto Sans CJK TC,sans-serif" role="img" aria-label="{t["label"]}">{marker}{x}</svg>\n')


if __name__ == "__main__":
    out = Path(__file__).parents[2] / "docs" / "pictures"
    for lang in TEXT:
        (out / f"7_tunnel_{lang}.svg").write_text(draw(lang), encoding="utf-8")
        print(out / f"7_tunnel_{lang}.svg")
