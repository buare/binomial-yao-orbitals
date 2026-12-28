"""2p3 離子的 (2P-2D) : (2D-4S)：有沒有相對論修正，差多少？需要 numpy、scipy、sympy。

做法，對每個核電荷 Z：
1. 解非相對論的平均組態自洽場，得到電子密度與一個局部位能。
2. 在這個位能裡解狄拉克方程，得到 1s、2s、2p1/2、2p3/2。
3. 1s2 不動，把 2s2 2p3 與 2p5 的全部狀態一起對角化，包含庫侖與 Breit 作用。
4. 把光速放大一萬倍再做一次，就是不計相對論的結果；兩者相減是相對論的影響。

沒有可調參數。沒有算的是 n = 2 以外的電子關聯，所以比值本身偏低，只取「差」來用。
"""
import csv
from math import sqrt
from pathlib import Path

import numpy as np
from np3_limit import _c
from scipy.linalg import eigh

ALPHA, CM = 1 / 137.035999, 219474.6313
SHELLS = [(1, -1), (2, -1), (2, 1), (2, -2)]                 # (n, kappa)：1s、2s、2p1/2、2p3/2
RANKS = [(k, q) for k in range(4) for q in range(-k, k + 1)]


def _lj(kappa):
    return (kappa, kappa - 0.5) if kappa > 0 else (-kappa - 1, -kappa - 0.5)


ORBITALS = [(i, m / 2) for i, (_, kap) in enumerate(SHELLS)
            for m in range(int(2 * _lj(kap)[1]), -int(2 * _lj(kap)[1]) - 1, -2)]


class Grid:
    def __init__(self, Z, points=6000):
        x = np.linspace(np.log(1e-5 / Z), np.log(60 / (Z - 5)), points)
        self.r = np.exp(x)
        self.w = self.r * (x[1] - x[0])

    def integral(self, f):
        return (f * self.w).sum(-1)

    def potential(self, f, inner, outer):
        """積分 f(s) r<^inner / r>^outer ds。"""
        a, b = f * self.r ** inner * self.w, f * self.r ** (-outer) * self.w
        return ((np.cumsum(a, -1) - a / 2) * self.r ** (-outer)
                + (b.sum(-1, keepdims=True) - np.cumsum(b, -1) + b / 2) * self.r ** inner)


def density(Z, g, size=11):
    """2s2 2p3 平均組態的 Hartree-Fock 徑向電子密度。"""
    r, I = g.r, g.integral
    Y = lambda k, f: g.potential(f, k, k + 1)
    B, S, h = {}, {}, {}
    for l in (0, 1):
        n, zs = l + 1, Z * np.geomspace(0.12, 2.2, size)
        u = np.array([r ** n * np.exp(-z * r) for z in zs])
        d2 = np.array([(n * (n - 1) * r ** (n - 2.0) - 2 * n * z * r ** (n - 1) + z * z * r ** n) * np.exp(-z * r)
                       for z in zs])
        norm = np.sqrt(I(u * u))[:, None]
        B[l], d2 = u / norm, d2 / norm - l * (l + 1) * u / norm / r ** 2
        S[l] = I(B[l][:, None] * B[l][None])
        h[l] = -0.5 * I(B[l][:, None] * d2[None]) - Z * I(B[l][:, None] * B[l][None] / r)

    def exchange(l, a, k):
        return I(Y(k, B[l] * a)[:, None] * (B[l] * a)[None])

    s, p, old = eigh(h[0], S[0])[1][:, :2], eigh(h[1], S[1])[1][:, 0], None
    for _ in range(200):
        s1, s2, u = s[:, 0] @ B[0], s[:, 1] @ B[0], p @ B[1]
        closed = 2 * Y(0, s1 * s1) + 2 * Y(0, s2 * s2)
        Fs = (h[0] + I(B[0][:, None] * B[0][None] * (closed + 3 * Y(0, u * u)))
              - exchange(0, s1, 0) - exchange(0, s2, 0) - 0.5 * exchange(0, u, 1))
        Vp = closed + 2 * (Y(0, u * u) - 0.08 * Y(2, u * u))
        Fp = h[1] + I(B[1][:, None] * B[1][None] * Vp) - (exchange(1, s1, 1) + exchange(1, s2, 1)) / 3
        if old:
            Fs, Fp = (Fs + old[0]) / 2, (Fp + old[1]) / 2
        old = Fs, Fp
        s_new, p_new = eigh(Fs, S[0])[1][:, :2], eigh(Fp, S[1])[1][:, 0]
        change = abs(abs(s_new.T @ S[0] @ s) - np.eye(2)).max() + abs(abs(p_new @ S[1] @ p) - 1)
        s, p = s_new, p_new
        if change < 1e-10:
            break
    return 2 * (s[:, 0] @ B[0]) ** 2 + 2 * (s[:, 1] @ B[0]) ** 2 + 3 * (p @ B[1]) ** 2


def dirac(Z, alpha, V, g, size=14):
    """位能 V 裡的四個狄拉克軌域 (P, Q) 與能量。"""
    r, I, out, energy = g.r, g.integral, [], []
    for n, kap in SHELLS:
        l, zs = _lj(kap)[0], Z * np.geomspace(0.1, 12, size)
        X = np.array([r ** (l + 1) * np.exp(-z * r) for z in zs])
        F = np.array([((l + 1 + kap) * r ** l - z * r ** (l + 1)) * np.exp(-z * r) for z in zs])
        norm = np.sqrt(I(X * X))[:, None]
        X, F = X / norm, F / norm
        M = lambda A, f: I(A[:, None] * (A * f)[None])
        S, T = M(X, 1.0), M(F, 0.5)
        H = np.block([[M(X, V), T], [T, alpha ** 2 / 4 * M(F, V) - T]])
        N = np.block([[S, 0 * S], [0 * S, alpha ** 2 / 2 * T]])
        d = 1 / np.sqrt(np.diag(N))
        e, v = eigh(H * d * d[:, None], N * d * d[:, None])
        i = size + n - l - 1                                  # 跳過負能態
        c = v[:, i] * d
        P, Q = c[:size] @ X, alpha / 2 * (c[size:] @ F)
        sign = np.sign(P[np.argmax(abs(P))])
        out.append((P * sign, Q * sign))
        energy.append(e[i])
    return out, np.array(energy)


def _spinor(kap, m):
    l, j = _lj(kap)
    out = {}
    for s in (1, -1):
        ml = m - s / 2
        if abs(ml) <= l:
            c = sqrt((l + 0.5 + s * m if j > l else l + 0.5 - s * m) / (2 * l + 1))
            out[int(ml), s] = c if j > l or s < 0 else -c
    return l, out


_SIGMA = [{(1, 1): 1, (-1, -1): 1}, {(1, -1): 1, (-1, 1): 1}, {(1, -1): -1j, (-1, 1): 1j}, {(1, 1): 1, (-1, -1): -1}]


def _angular(k, q, mu, ka, ma, kc, mc):
    (la, A), (lc, C) = _spinor(ka, ma), _spinor(kc, mc)
    return sum(a * c * _SIGMA[mu][s, t] * _c(k, la, x, lc, y)
               for (x, s), a in A.items() for (y, t), c in C.items() if (s, t) in _SIGMA[mu] and x - y == q)


def _angles():
    n = len(ORBITALS)
    W = np.zeros((n, n, len(RANKS), 4, 4), complex)           # 最後一維：PP、QQ、PQ、QP
    for a, (i, ma) in enumerate(ORBITALS):
        for c, (j, mc) in enumerate(ORBITALS):
            ka, kc = SHELLS[i][1], SHELLS[j][1]
            for x, (k, q) in enumerate(RANKS):
                W[a, c, x, 0, 0] = _angular(k, q, 0, ka, ma, kc, mc)
                W[a, c, x, 0, 1] = _angular(k, q, 0, -ka, ma, -kc, mc)
                for mu in (1, 2, 3):
                    W[a, c, x, mu, 2] = 1j * _angular(k, q, mu, ka, ma, -kc, mc)
                    W[a, c, x, mu, 3] = -1j * _angular(k, q, mu, -ka, ma, kc, mc)
    return W


def interaction(orbitals, energy, alpha, g, breit=True):
    """<ab|1/r12 + Breit|cd>。Breit 分成磁作用與推遲兩部分，後者用連續方程式化成密度。"""
    W, sh = _angles(), np.array([o[0] for o in ORBITALS])
    pairs = np.array([[a[0] * c[0], a[1] * c[1], a[0] * c[1], a[1] * c[0]] for a in orbitals for c in orbitals])
    pairs = pairs.reshape(64, -1)
    E = energy[sh]
    gap = E[None] - E[:, None]
    G = np.zeros((len(sh),) * 4, complex)

    def spread(M):
        return M.reshape((4,) * 6)[sh][:, sh][:, :, :, sh][:, :, :, :, sh]

    for k in range(4):
        R = spread((pairs * g.w) @ g.potential(pairs, k, k + 1).T)
        D = spread((pairs * g.w) @ (g.potential(pairs, k + 2, k + 1) / (2 * k + 3)
                                    - g.potential(pairs, k, k - 1) / (2 * k - 1)).T)
        for q in range(-k, k + 1):
            x, y, sign = RANKS.index((k, q)), RANKS.index((k, -q)), (-1) ** q
            for mu in range(4 if breit else 1):
                term = np.einsum("act,actbdu,bdu->abcd", W[:, :, x, mu], R, W[:, :, y, mu], optimize=True)
                G += sign * term if mu == 0 else -sign * term
            if breit:
                G += sign * alpha ** 2 / 2 * np.einsum("act,actbdu,bdu,ac,bd->abcd", W[:, :, x, 0], D, W[:, :, y, 0],
                                                       gap, gap, optimize=True)
    return G.real


def _fock_space():
    """八個 n = 2 自旋軌域的消滅算符，以及 J = 1/2、3/2、5/2 的子空間。"""
    val = [i for i, o in enumerate(ORBITALS) if o[0] > 0]
    a = []
    for i in range(8):
        m = np.eye(1)
        for j in range(8):
            m = np.kron(m, np.array([[0, 1], [0, 0]]) if j == i else np.diag([1, -1]) if j < i else np.eye(2))
        a.append(m)
    n2s = sum(a[i].T @ a[i] for i in (0, 1)).diagonal()
    keep = np.where((sum(x.T @ x for x in a).diagonal() == 5) & (n2s % 2 == 0))[0]
    Jz, Jp = np.zeros((256, 256)), np.zeros((256, 256))
    for i, p in enumerate(val):
        for j, q in enumerate(val):
            (x, m), (y, mq) = ORBITALS[p], ORBITALS[q]
            if p == q:
                Jz += m * a[i].T @ a[i]
            if x == y and m == mq + 1:
                J = _lj(SHELLS[x][1])[1]
                Jp += sqrt(J * (J + 1) - m * mq) * a[i].T @ a[j]
    ix = np.ix_(keep, keep)
    Jz, Jp, one = Jz[ix], Jp[ix], np.eye(len(keep))
    J2, spaces = Jp.T @ Jp + Jz @ Jz + Jz, {}
    for J in (0.5, 1.5, 2.5):
        e, U = np.linalg.eigh(J2 + 100 * (Jz - J * one) @ (Jz - J * one))
        spaces[J] = U[:, abs(e - J * (J + 1)) < 1e-6]
    return val, a, ix, n2s[keep], spaces


def levels(Z, alpha=ALPHA, breit=True, mixing=True):
    """2s2 2p3 的能階 (4S3/2, 2D3/2, 2D5/2, 2P1/2, 2P3/2)，單位 Hartree。mixing=False 時不混入 2p5。"""
    g = Grid(Z)
    r, rho = g.r, density(Z, g)
    exchange = (3 / np.pi * rho / (4 * np.pi * r * r)) ** (1 / 3)     # 局部交換位能
    V = np.minimum(-Z / r + g.potential(rho, 0, 1) - exchange, -(Z - 6) / r)
    orb, e = dirac(Z, alpha, V, g)
    h = [e[i] - g.integral((P * P + Q * Q) * (V + Z / r)) for i, (P, Q) in enumerate(orb)]
    G = interaction(orb, e, alpha, g, breit)
    val, a, ix, n2s, spaces = _fock_space()
    core = [i for i, o in enumerate(ORBITALS) if o[0] == 0]
    H = np.zeros((256, 256))
    for i, p in enumerate(val):
        for j, q in enumerate(val):
            x = (h[ORBITALS[p][0]] if p == q else 0) + sum(G[p, t, q, t] - G[p, t, t, q] for t in core)
            if abs(x) > 1e-13:
                H += x * a[i].T @ a[j]
    pair = {(k, l): a[l] @ a[k] for k in range(8) for l in range(8) if k != l}
    v = G[np.ix_(val, val, val, val)]
    for i, j, k, l in zip(*np.nonzero(abs(v) > 1e-12)):
        if i != j and k != l:
            H += 0.5 * v[i, j, k, l] * pair[i, j].T @ pair[k, l]
    H, found = H[ix], {}
    if not mixing:
        H = np.where((n2s == 0)[:, None] == (n2s == 0), H, 0.0)
    for J, U in spaces.items():
        x, c = np.linalg.eigh(U.T @ H @ U)
        weight = ((U @ c)[n2s == 0] ** 2).sum(0)
        found[J] = [float(y) for y, w in zip(x, weight) if w < 0.5]   # 去掉以 2p5 為主的能階
    (p1,), (s3, d3, p3), (d5,) = found[0.5], found[1.5], found[2.5]
    return s3, d3, d5, p1, p3


def ratio(lv):
    """與 np3_ions.py 相同的還原：由 J = 3/2 的總和得到 4S。"""
    s3, d3, d5, p1, p3 = lv
    return (p1 - d5) / (2 * d5 + p1 - s3 - d3 - p3)


def shift(Z):
    """相對論使比值改變多少。"""
    return ratio(levels(Z)) - ratio(levels(Z, ALPHA * 1e-4))


if __name__ == "__main__":
    from np3_ions import rows
    data = Path(__file__).parents[2] / "data" / "np3_ions.csv"
    charge = {r["ion"]: int(r["Z"]) for r in csv.DictReader(data.open(encoding="utf-8"))}
    for ion, shell, _, observed, _ in rows():
        if shell == "2p3":
            d = shift(charge[ion])
            print(f"{ion:8} 實測 {observed:.4f}  相對論的影響 {d:+.4f}  扣除後 {observed - d:.4f}", flush=True)
