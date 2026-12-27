"""用法：yao Fe    或    python -m yao_orbitals 26"""
import sys

from .energy import energy
from .path import shell_code
from .table import ELEMENTS, code, hund_term


def main(argv=None):
    args = sys.argv[1:] if argv is None else argv
    if not args:
        print(__doc__)
        return 1
    for a in args:
        hit = [e for e in ELEMENTS if a == e["symbol"] or a == str(e["Z"])]
        if not hit:
            print(f"找不到元素：{a}")
            return 1
        e = hit[0]
        w = shell_code(e["l"], e["k"])
        print(f"{e['Z']} {e['symbol']}  {code(e['Z'])}")
        for i in range(len(w) - 1, -1, -1):
            if i == len(w) // 2 - 1:
                print()
            print("   " + ("━━━━━━━" if w[i] else "━━━ ━━━"))
        print(f"  單憑此卦推出的基態：{hund_term(e['l'], e['k'])}；實測：{e['observed'] or '無完整資料'}")
        if e["l"]:
            print("  互斥能：" + " ".join(f"{c:+d} F{2 * i + 2}" for i, c in enumerate(energy(w))))
        if e["exception"]:
            print("  排布例外，實際為 " + " ".join(f"{n}{'spdf'[l]}{k}" for n, l, k in e["actual"]))
        print("  同卦元素：" + "、".join(x["symbol"] for x in ELEMENTS if (x["l"], x["k"]) == (e["l"], e["k"])))
    return 0


if __name__ == "__main__":
    sys.exit(main())
