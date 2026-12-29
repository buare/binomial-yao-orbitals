"""第三排：(x+y)²(x+y)⁶(x+y)¹⁰ 三個多項式相乘，3s、3p、3d 同能量的極限（氫的電子雲，核電荷很大）。

沒有可調參數。依總方向 M、總自旋 M_S 分格對角化，再像規則 6 那樣由格子相減，讀出每個 L、S 的最低能階。
用法：python third_shell_products.py [電子數 ...]。4、5、6 是矽、磷、硫；10 是 Ti²⁺，16 是 Ni²⁺。最慢的 Ni²⁺ 約一分鐘。"""
import importlib.util
import itertools
import sys
from pathlib import Path

import numpy as np

_spec = importlib.util.spec_from_file_location("np3_limit", Path(__file__).with_name("np3_limit.py"))
np3 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(np3)


def setup(n, ls):
    so = [o for o in np3._orbitals(n) if o[1] in ls]
    core = [o for m in range(1, n) for o in np3._orbitals(m)]
    # 沒進混合的同排殼層不列入內層（只比混合範圍內的差）
    N = len(so)
    h = [sum(np3._two(a, c, a, c) - np3._two(a, c, c, a) for c in core) for a in so]
    P = {}
    for k, l in itertools.combinations(range(N), 2):
        L = []
        for i, j in itertools.combinations(range(N), 2):
            v = np3._two(so[i], so[j], so[k], so[l]) - np3._two(so[i], so[j], so[l], so[k])
            if abs(v) > 1e-13:
                L.append(((1 << i) | (1 << j), i, j, v))
        P[k, l] = L
    return so, h, P


def block(S, ne, M, ms2, par):
    so, h, P = S
    N = len(so)
    up = [i for i in range(N) if so[i][3] == 1]
    dn = [i for i in range(N) if so[i][3] != 1]
    nu = (ne + ms2) // 2
    codes = []
    for a in itertools.combinations(up, nu):
        ma = sum(so[i][2] for i in a)
        la = sum(so[i][1] for i in a)
        for b in itertools.combinations(dn, ne - nu):
            if ma + sum(so[i][2] for i in b) == M and (la + sum(so[i][1] for i in b)) % 2 == par:
                codes.append(sum(1 << i for i in a + b))
    ix = {w: i for i, w in enumerate(codes)}
    A = np.zeros((len(codes),) * 2)
    sg = lambda w, p: -1 if bin(w & ((1 << p) - 1)).count("1") & 1 else 1
    for c, w in enumerate(codes):
        oc = [i for i in range(N) if w >> i & 1]
        A[c, c] += sum(h[i] for i in oc)
        for k, l in itertools.combinations(oc, 2):
            w1 = w ^ (1 << l)
            s1 = sg(w, l)
            w2 = w1 ^ (1 << k)
            s1 *= sg(w1, k)
            for m, i, j, v in P[k, l]:
                if w2 & m:
                    continue
                w3 = w2 | (1 << i)
                s = s1 * sg(w2, i)
                w4 = w3 | (1 << j)
                s *= sg(w3, j)
                # a_i† a_j† a_l a_k 的次序
                r = ix.get(w4)
                if r is not None:
                    A[r, c] += v * s
    return np.linalg.eigvalsh(A) if len(codes) else np.zeros(0)


def terms(S, ne, par, want):
    C = {}

    def B(M, s):
        if (M, s) not in C:
            C[M, s] = block(S, ne, M, s, par)
        return C[M, s]

    def minus(a, b):
        a = list(a)
        for x in b:
            i = min(range(len(a)), key=lambda q: abs(a[q] - x))
            if abs(a[i] - x) < 1e-7:
                a.pop(i)
        return a

    o = {}
    for L, s in want:
        x = minus(minus(B(L, s), B(L + 1, s)), minus(B(L, s + 2), B(L + 1, s + 2)))
        o[L, s] = min(x)
    return o, {str(k): len(v) for k, v in C.items()}


P2 = ((1, 2), (2, 0), (0, 0))                              # (L, 2S)：³P、¹D、¹S
P3 = ((0, 3), (2, 1), (1, 1))                              # ⁴S、²D、²P
D2 = ((3, 2), (1, 2), (2, 0), (4, 0))                      # ³F、³P、¹D、¹G


def interval_ratio(electrons, shells=(0, 1, 2)):
    """p² 與 p⁴：(¹S−¹D) : (¹D−³P)；p³：(²P−²D) : (²D−⁴S)；d² 與 d⁸：(¹G−¹D) : (³P−³F)。"""
    want = D2 if electrons >= 10 else P3 if electrons == 5 else P2
    e, _ = terms(setup(3, shells), electrons, electrons % 2, want)
    if want is D2:
        return (e[4, 0] - e[2, 0]) / (e[1, 2] - e[3, 2])
    a, b, c = (e[t] for t in want)
    return (c - b) / (b - a)


if __name__ == "__main__":
    for n in map(int, sys.argv[1:] or (4, 5, 6, 10, 16)):
        print(n, f"{interval_ratio(n):.4f}", flush=True)
