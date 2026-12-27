"""規則十：把矩陣畫成圖。節點是卦，箭頭是兩個電子的碰撞。需要 numpy。"""
from itertools import combinations
from math import erf, exp, pi, sqrt

import numpy as np

# c^2(1m, 1m') 乘以 5，Condon–Shortley 相位
_C2 = {(1, 1): -1, (-1, -1): -1, (0, 0): 2, (1, 0): sqrt(3), (0, 1): -sqrt(3), (0, -1): -sqrt(3),
       (-1, 0): sqrt(3), (1, -1): -sqrt(6), (-1, 1): -sqrt(6)}
P_PLACES = [(m, s) for s in (0, 1) for m in (1, 0, -1)]


def _p_repulsion(p, q, r, s):
    (a, x), (b, y), (c, z), (d, t) = (P_PLACES[i] for i in (p, q, r, s))
    return _C2[a, c] * _C2[d, b] if x == z and y == t and a + b == c + d else 0.0


def _move(state, out, into):
    """依序拿走 out、放入 into；回傳新狀態與正負號。"""
    d, sign = list(state), 1
    for o in out:
        if o not in d:
            return None, 0
        i = d.index(o)
        sign *= (-1) ** i
        d.pop(i)
    for o in into:
        if o in d:
            return None, 0
        i = sum(e < o for e in d)
        sign *= (-1) ** i
        d.insert(i, o)
    return tuple(d), sign


def matrix(n, k, two, one=None):
    """n 個位置、k 個電子的完整矩陣。回傳 (卦的列表, 矩陣)。"""
    states = list(combinations(range(n), k))
    at = {d: i for i, d in enumerate(states)}
    H = np.zeros((len(states),) * 2)
    for d in states:
        for r in d:
            if one is not None:
                for p in range(n):
                    e, sg = _move(d, (r,), (p,))
                    if sg:
                        H[at[e], at[d]] += sg * one[p, r]
            for s in d:
                if r != s:
                    for p in range(n):
                        for q in range(n):
                            e, sg = _move(d, (r, s), (q, p)) if p != q else (None, 0)
                            if sg:
                                H[at[e], at[d]] += 0.5 * sg * two(p, q, r, s)
    return ["".join("1" if i in d else "0" for i in range(n)) for d in states], H


def p_shell(k):
    """p 殼層 k 個電子的矩陣，單位 F2。"""
    return matrix(6, k, _p_repulsion)


def groups(codes, H):
    """能互相碰撞到的卦歸成一組。"""
    left, out = set(range(len(codes))), []
    while left:
        todo, comp = [min(left)], {min(left)}
        while todo:
            a = todo.pop()
            for b in left - comp:
                if abs(H[a, b]) > 1e-9:
                    comp.add(b)
                    todo.append(b)
        left -= comp
        out.append(sorted(comp))
    return out


# 氫分子：每個原子一個 STO-3G 軌域，正交化後的四個位置為 A↑ B↑ A↓ B↓
_A = np.array([3.42525091, 0.62391373, 0.16885540])
_CO = np.array([0.15432897, 0.53532814, 0.44463454]) * (2 * _A / pi) ** 0.75


def _f0(t):
    return 1.0 if t < 1e-10 else 0.5 * sqrt(pi / t) * erf(sqrt(t))


def h2(R):
    """距離 R（Bohr）的氫分子。回傳 (卦的列表, 含原子核互斥的矩陣)，單位 Hartree。"""
    X = (0.0, R)
    pair = {(i, j): [(a * b / (a + b), a + b, (a * X[i] + b * X[j]) / (a + b),
                      ca * cb * exp(-a * b / (a + b) * (X[i] - X[j]) ** 2)) for a, ca in zip(_A, _CO) for b, cb in zip(_A, _CO)]
            for i in (0, 1) for j in (0, 1)}
    S, h, G = np.zeros((2, 2)), np.zeros((2, 2)), np.zeros((2,) * 4)
    for (i, j), ps in pair.items():
        for m, p, x, c in ps:
            s = (pi / p) ** 1.5 * c
            S[i, j] += s
            h[i, j] += m * (3 - 2 * m * (X[i] - X[j]) ** 2) * s - sum(2 * pi / p * c * _f0(p * (x - Y) ** 2) for Y in X)
        for (k, l), qs in pair.items():
            G[i, j, k, l] = sum(2 * pi ** 2.5 / (p * q * sqrt(p + q)) * c * c2 * _f0(p * q / (p + q) * (x - y) ** 2)
                                for _, p, x, c in ps for _, q, y, c2 in qs)
    w, U = np.linalg.eigh(S)
    T = U @ np.diag(w ** -0.5) @ U.T
    h, G = T @ h @ T, np.einsum("ijkl,ia,jb,kc,ld->abcd", G, T, T, T, T)
    one = np.array([[h[p % 2, r % 2] if p // 2 == r // 2 else 0.0 for r in range(4)] for p in range(4)])
    two = lambda p, q, r, s: G[p % 2, r % 2, q % 2, s % 2] if p // 2 == r // 2 and q // 2 == s // 2 else 0.0
    codes, H = matrix(4, 2, two, one)
    return codes, H + np.eye(6) / R


def h2_ground(R):
    """基態能量，以及每種站位所占比例。"""
    codes, H = h2(R)
    e, v = np.linalg.eigh(H)
    return float(e[0]), dict(zip(codes, (v[:, 0] ** 2).tolist()))
