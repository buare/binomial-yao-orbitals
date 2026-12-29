"""高斯函數基底的原子計算：平均組態 Hartree–Fock（不計相對論，或純量相對論 X2C），再用洪德基態的分數補正。

徑向函數 P(r) = Σ c·N r^(l+1) e^(-a r²)；庫侖積分在格點上做。由 first_ionization_hf.py 使用。需要 numpy 與 scipy。
總能量與 HF 極限的比對見 test_first_ionization.py。"""
from functools import lru_cache
from math import factorial

import numpy as np
import scipy.linalg as sl
from scipy.special import erf

C = 137.035999


@lru_cache(None)
def w3(a, b, c, d, e, f):
    """3j 符號。"""
    if d + e + f or not abs(a - b) <= c <= a + b or abs(d) > a or abs(e) > b or abs(f) > c:
        return 0.0
    F = factorial
    t = sum(
        (-1) ** k / (F(k) * F(a + b - c - k) * F(a - d - k) * F(b + e - k) * F(c - b + d + k) * F(c - a - e + k))
        for k in range(0, a + b + c + 1)
        if min(a + b - c - k, a - d - k, b + e - k, c - b + d + k, c - a - e + k) >= 0
    )
    D = F(a + b - c) * F(a - b + c) * F(-a + b + c) / F(a + b + c + 1)
    return (-1) ** (a - b - f) * np.sqrt(D * F(a + d) * F(a - d) * F(b + e) * F(b - e) * F(c + f) * F(c - f)) * t


def ck(l, m, l2, m2, k):
    """球面積分 c^k(l m, l2 m2)。"""
    return (-1) ** m * np.sqrt((2 * l + 1) * (2 * l2 + 1)) * w3(l, k, l2, -m, m - m2, m2) * w3(l, k, l2, 0, 0, 0)


def hund(l, n):
    """洪德基態相對於組態平均：回傳 {k: F^k 的係數}"""
    ms = [(m, s) for s in (1, -1) for m in range(l, -l - 1, -1)][:n]
    r = {}
    for k in range(2, 2 * l + 1, 2):
        e = 0.0
        for i in range(n):
            for j in range(i):
                (a, s), (b, t) = ms[i], ms[j]
                e += ck(l, a, l, a, k) * ck(l, b, l, b, k) - (s == t) * ck(l, a, l, b, k) ** 2
        av = -(2 * l + 1) / (4 * l + 1) * w3(l, k, l, 0, 0, 0) ** 2
        r[k] = e - n * (n - 1) / 2 * av
    return r


class Atom:
    def __init__(s, Z, A, rel=True):
        s.Z, s.rel = Z, rel
        # 均勻格點 t=ln r
        s.t = np.linspace(np.log(1e-10), np.log(60.0), 3400)
        s.r = np.exp(s.t)
        s.w = s.r * (s.t[1] - s.t[0])
        s.h = s.t[1] - s.t[0]
        rms = (0.836 * A ** (1 / 3) + 0.57) / 52917.721
        xi = 1.5 / rms**2
        s.Vn = -Z * erf(np.sqrt(xi) * s.r) / s.r
        # 等比級數的高斯指數
        hi = {
            0: 2e7 if Z > 54 else 3e6 if Z > 18 else 3e5,
            1: 1e6 if Z > 54 else 1e5 if Z > 18 else 1e4,
            2: 3e4 if Z > 54 else 3e3,
            3: 3e3 if Z > 54 else 5e2,
        }
        s.B = {}
        for l in range(4):
            lo = {0: 0.012, 1: 0.012, 2: 0.02, 3: 0.05}[l]
            n = int(np.ceil(np.log(hi[l] / lo) / np.log(2.05))) + 1
            a = lo * 2.05 ** np.arange(n)
            r = s.r[None]
            P = r ** (l + 1) * np.exp(-a[:, None] * r**2)
            N = 1 / np.sqrt((P * P * s.w).sum(1))
            P *= N[:, None]
            dP = ((l + 1) / r - 2 * a[:, None] * r) * P
            S = (P * s.w) @ P.T
            T = 0.5 * ((dP * s.w) @ dP.T + l * (l + 1) * (P * s.w / s.r**2) @ P.T)
            V = (P * s.w * s.Vn) @ P.T
            if rel:
                Q = dP - P / r
                W = (Q * s.w * s.Vn) @ Q.T + l * (l + 1) * (P * s.w * s.Vn / s.r**2) @ P.T
                H = s.x2c(S, T, V, W)
            else:
                H = T + V
            v, U = np.linalg.eigh(S)
            X = U / np.sqrt(v) @ U.T if v[0] > 1e-10 else U[:, v > 1e-10] / np.sqrt(v[v > 1e-10])
            s.B[l] = (P, S, H, X, dP)

    @staticmethod
    def x2c(S, T, V, W):
        n = len(S)
        h = np.block([[V, T], [T, W / (4 * C * C) - T]])
        m = np.block([[S, 0 * S], [0 * S, T / (2 * C * C)]])
        e, c = sl.eigh(h, m)
        c = c[:, n:]
        X = np.linalg.solve(c[:n].T, c[n:].T).T
        St = S + X.T @ T @ X / (2 * C * C)
        v, U = np.linalg.eigh(S)
        sh = U * np.sqrt(v) @ U.T
        si = U / np.sqrt(v) @ U.T
        M = si @ St @ si
        v, U = np.linalg.eigh(M)
        R = si @ (U / np.sqrt(v) @ U.T) @ sh
        L = V + T @ X + X.T @ T + X.T @ (W / (4 * C * C) - T) @ X
        return R.T @ L @ R

    def Y(s, k, f):  # f: (...,grid) → ∫ r<^k/r>^{k+1} f
        g = f * s.w
        a = np.cumsum(g * s.r**k, -1) - 0.5 * g * s.r**k
        b = g / s.r ** (k + 1)
        c = np.cumsum(b[..., ::-1], -1)[..., ::-1] - 0.5 * b
        return a / s.r ** (k + 1) + c * s.r**k - s.h**2 / 12 * (2 * k + 1) * f

    def Rk(s, k, a, b, c, d):
        return float((s.w * a * b * s.Y(k, c * d)).sum())

    def scf(s, conf, start=None, tol=1e-9):
        """conf={(n,l):occ}。同殼層取洪德基態，不同殼層之間取平均。"""
        nm = {l: max([n - l for (n, q) in conf if q == l], default=0) for l in range(4)}
        cs = {}
        ls = [l for l in nm if nm[l]]
        if start is None:  # 用屏蔽過的位能起步
            v = np.zeros_like(s.r)
            tot = sum(conf.values())
            v = (tot - 1) * (1 - 1 / (1 + s.r * s.Z ** (1 / 3) * 1.1) ** 2) / s.r
            for l in ls:
                P, S, H, X, _ = s.B[l]
                e, c = np.linalg.eigh(X.T @ (H + (P * s.w * v) @ P.T) @ X)
                cs[l] = (X @ c)[:, : nm[l]]
        else:
            cs = {l: start[l][:, : nm[l]].copy() for l in ls}
        shells = [(n, l, o) for (n, l), o in conf.items()]
        Eold = 0
        hist = {}
        for it in range(400):
            orb = {(n, l): cs[l][:, n - l - 1] @ s.B[l][0] for n, l, _ in shells}
            Vd = {(n, l): s.Y(0, orb[n, l] ** 2) for n, l, _ in shells}
            tot = sum(o * Vd[n, l] for n, l, o in shells)
            E = 0
            err = 0
            for l in ls:
                P, S, H, X, _ = s.B[l]
                mine = [(n, o) for n, q, o in shells if q == l]
                # 閉殼與不同殼層的交換：每個電子平均 -1/2 Σ_k 3j² G^k
                K = np.zeros_like(S)
                for n2, l2, o2 in shells:
                    for k in range(abs(l - l2), l + l2 + 1, 2):
                        c = 0.5 * o2 * w3(l, k, l2, 0, 0, 0) ** 2
                        PP = P * orb[n2, l2]
                        K += c * ((PP * s.w) @ s.Y(k, PP).T)
                J = (P * s.w * tot) @ P.T
                F0 = H + J - K
                Fs = {}
                for n, o in mine:  # 殼層自身的修正：扣掉自作用
                    p = orb[n, l]
                    q = P * p
                    D = (P * s.w * Vd[n, l]) @ P.T
                    hc = hund(l, int(o)) if 0 < o < 4 * l + 2 else {}
                    # 真正的同殼層（洪德基態）：(o-1)[F0 - (2l+1)/(4l+1) Σ 3j² F^k]；上面用了 o F0 - o/2 Σ_{k>=0} 3j² F^k
                    corr = np.zeros_like(S)
                    for k in range(0, 2 * l + 1, 2):
                        t = w3(l, k, l, 0, 0, 0) ** 2
                        Kk = (q * s.w) @ s.Y(k, q).T
                        # 以 K 型算子表示：此算子對 p 的作用 = Fk 作用；Hermitian
                        corr += o * 0.5 * t * Kk
                        if k:
                            corr += (-(o - 1) * (2 * l + 1) / (4 * l + 1) * t + 2 * hc.get(k, 0.0) / o) * Kk
                    Fs[n] = F0 - D + corr
                    ci = cs[l][:, n - l - 1]
                    eps = ci @ Fs[n] @ ci
                    E += 0.5 * o * (eps + ci @ H @ ci)
                # 有效 Fock：同 l 不同殼層以投影合成（Roothaan 型耦合）
                Cc = cs[l]
                nsh = len(mine)
                occ = sorted(mine)
                Fm = [Fs[n] for n, _ in occ]
                oo = [o for _, o in occ]
                SC = S @ Cc
                Pv = np.eye(len(S)) - Cc @ SC.T
                Feff = Pv.T @ Fm[-1] @ Pv + sum(np.outer(SC[:, i], SC[:, i]) * (Cc[:, i] @ Fm[i] @ Cc[:, i]) for i in range(nsh))
                for i in range(nsh):
                    x = np.outer(SC[:, i], Cc[:, i] @ Fm[i] @ Pv)
                    Feff += x + x.T
                    for j in range(i):
                        if abs(oo[i] - oo[j]) > 1e-9:
                            v = (oo[j] * Cc[:, i] @ Fm[j] @ Cc[:, j] - oo[i] * Cc[:, i] @ Fm[i] @ Cc[:, j]) / (oo[j] - oo[i])
                        else:
                            v = 0.5 * Cc[:, i] @ (Fm[i] + Fm[j]) @ Cc[:, j]
                        y = np.outer(SC[:, i], SC[:, j]) * v
                        Feff += y + y.T
                Fo = X.T @ Feff @ X
                Do = np.linalg.solve(X.T @ S @ X, X.T @ S) @ Cc
                # DIIS（以占有-虛 及 占有-占有 梯度）
                Dn = Do @ np.diag(oo) @ Do.T
                g = Fo @ Dn - Dn @ Fo
                hist.setdefault(l, []).append((Fo, g))
                hist[l] = hist[l][-8:]
                err = max(err, abs(g).max())
            if it > 3:
                m = len(hist[ls[0]])
                Bm = -np.ones((m + 1, m + 1))
                Bm[m, m] = 0
                for i in range(m):
                    for j in range(m):
                        Bm[i, j] = sum((hist[l][i][1] * hist[l][j][1]).sum() for l in ls)
                sc = np.max(np.abs(Bm[:m, :m]))
                Bm[:m, :m] /= sc
                co = np.linalg.lstsq(Bm, np.r_[np.zeros(m), -1], rcond=1e-14)[0][:m]
            else:
                co = None
            for l in ls:
                Fo = hist[l][-1][0] if co is None else sum(c * h[0] for c, h in zip(co, hist[l]))
                e, c = np.linalg.eigh(Fo)
                X = s.B[l][3]
                Cn = (X @ c)[:, : nm[l]]
                cs[l] = Cn
            if abs(E - Eold) < tol * max(1, abs(E) * 1e-2) and err < 1e-4 * s.Z:
                break
            Eold = E
        s.it = it
        s.err = err
        return E, cs, {k: cs[k[1]][:, k[0] - k[1] - 1] @ s.B[k[1]][0] for k in conf}

    def energy(s, conf, cs):
        """任何軌域、任何佔據的組態平均能量"""
        orb = {k: cs[k[1]][:, k[0] - k[1] - 1] @ s.B[k[1]][0] for k in conf}
        ks = list(conf)
        E = 0
        for a in ks:
            c = cs[a[1]][:, a[0] - a[1] - 1]
            E += conf[a] * (c @ s.B[a[1]][2] @ c)
        for i, a in enumerate(ks):
            l = a[1]
            o = conf[a]
            Pa = orb[a]
            if o > 1:
                x = s.Rk(0, Pa, Pa, Pa, Pa)
                for k in range(2, 2 * l + 1, 2):
                    x -= (2 * l + 1) / (4 * l + 1) * w3(l, k, l, 0, 0, 0) ** 2 * s.Rk(k, Pa, Pa, Pa, Pa)
                E += o * (o - 1) / 2 * x
            for b in ks[:i]:
                l2 = b[1]
                x = s.Rk(0, Pa, Pa, orb[b], orb[b])
                for k in range(abs(l - l2), l + l2 + 1, 2):
                    x -= 0.5 * w3(l, k, l2, 0, 0, 0) ** 2 * s.Rk(k, Pa, orb[b], Pa, orb[b])
                E += o * conf[b] * x
        return E

    def shift(s, conf, cs):
        """洪德基態的修正（同殼層精確；s¹ 與 d、f 的自旋耦合精確）"""
        orb = {k: cs[k[1]][:, k[0] - k[1] - 1] @ s.B[k[1]][0] for k in conf}
        E = 0
        op = [(k, o) for k, o in conf.items() if 0 < o < 4 * k[1] + 2]
        for (n, l), o in op:
            P = orb[n, l]
            for k, c in hund(l, int(o)).items():
                E += c * s.Rk(k, P, P, P, P)
            if l == 0:
                for (m, q), j in op:
                    if q:
                        E -= min(j, 4 * q + 2 - j) / 2 * s.Rk(q, P, orb[m, q], P, orb[m, q]) / (2 * q + 1)
        return E
