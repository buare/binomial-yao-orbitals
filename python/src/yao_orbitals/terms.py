"""由展開式 prod(1 + y t^m s^sigma) 讀出光譜項。"""
from collections import Counter

LETTERS = "SPDFGHIKLMNOQRTUV"


def expansion(l, k):
    poly = Counter({(0, 0, 0): 1})
    for s in (1, -1):
        for m in range(l, -l - 1, -1):
            new = Counter(poly)
            for (q, M, S), c in poly.items():
                if q < k:
                    new[q + 1, M + m, S + s] += c
            poly = new
    return {(M, S): c for (q, M, S), c in poly.items() if q == k}


def terms(l, k):
    """回傳 [(符號, 次數), ...]，例如 terms(1, 3) = [('4S', 1), ('2D', 1), ('2P', 1)]。"""
    e = expansion(l, k)
    c = lambda M, S: e.get((M, S), 0)
    out = []
    for S in range(k, -1, -1):
        for L in range(l * k, -1, -1):
            m = c(L, S) - c(L + 1, S) - c(L, S + 2) + c(L + 1, S + 2)
            if m:
                out.append((f"{S + 1}{LETTERS[L]}", m))
    return out
