"""以最後填入殼層的卦重排週期表。"""
import json
from importlib.resources import files

from .path import shell_code
from .terms import LETTERS

ELEMENTS = json.loads(files(__package__).joinpath("elements.json").read_text(encoding="utf-8"))


def code(Z):
    """元素的表示式，例如 code(26) = '3d 1111110000'。"""
    if not 1 <= Z <= len(ELEMENTS):
        raise ValueError(f"原子序須在 1 到 {len(ELEMENTS)} 之間")
    e = ELEMENTS[Z - 1]
    return f"{e['n']}{'spdf'[e['l']]} " + "".join(map(str, shell_code(e["l"], e["k"])))


def hund_term(l, k):
    """單憑一卦，依洪德規則推出基態，例如 '5D4'。"""
    h = 2 * l + 1
    up, dn = min(k, h), max(0, k - h)
    S2 = up - dn
    c = up if k <= h else dn
    L = c * (h - c) // 2
    J2 = abs(2 * L - S2) if k <= h else 2 * L + S2
    return f"{S2 + 1}{LETTERS[L]}" + (str(J2 // 2) if J2 % 2 == 0 else f"{J2}/2")
