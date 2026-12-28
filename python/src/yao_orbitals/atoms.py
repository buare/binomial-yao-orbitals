"""用二項式係數代替高斯函數，解氫與氦的薛丁格方程。需要 numpy 與 scipy。

基底：phi_m(j) = C(2m, m+j) / C(2m, m)，r = j h。m 大時趨近 exp(-j^2/m)，即 alpha = 1/(m h^2)。
能量單位 Hartree。混合係數由變分法決定，不來自二項式。
"""
import numpy as np
from scipy.linalg import eigh

_C8 = (4 / 5, -1 / 5, 4 / 105, -1 / 280)


def binomial_shape(m, N):
    """C(2m, m+j)/C(2m, m)，j = 0..N；j > m 時為 0。"""
    i = np.arange(1, N + 1)
    return np.concatenate([[1.0], np.cumprod(np.where(i <= m, (m - i + 1.0) / (m + i), 0.0))])


def gaussian_shape(m, N):
    return np.exp(-np.arange(N + 1.0) ** 2 / m)


def q_binomial_shape(q, m, N):
    """[2m, m+j]_q / [2m, m]_q；q > 1 且 m 變大時趨近 q**(-j*j)。"""
    i, lq = np.arange(1.0, N + 1), np.log(q)
    a, b = np.maximum(m - i + 1, 0), m + i          # 指數都取負，m 很大時不會溢位
    ratio = np.exp((a - b) * lq) * np.expm1(-a * lq) / np.expm1(-b * lq)
    return np.concatenate([[1.0], np.cumprod(ratio)])


class Grid:
    def __init__(self, h, rmax):
        self.h, self.N = h, int(round(rmax / h))
        self.r = h * np.arange(self.N + 1)

    def diff(self, f, parity):
        """八階差分；以奇偶性延伸到 r < 0。"""
        n = self.N + 1
        e = np.concatenate([parity * f[..., 4:0:-1], f, np.zeros(f.shape[:-1] + (4,))], -1)
        return sum(c * (e[..., 4 + k:4 + k + n] - e[..., 4 - k:4 - k + n]) for k, c in enumerate(_C8, 1)) / self.h

    def cumulative(self, f, parity):
        g = self.diff(f, parity)
        return self.h * (np.cumsum(f, -1) - 0.5 * f - 0.5 * f[..., :1]) - self.h ** 2 / 12 * (g - g[..., :1])


def _radial(g, ms, l, shape):
    f = np.array([shape(m, g.N) for m in ms])
    u = g.r ** (l + 1) * f
    n = np.sqrt(g.h * (u * u).sum(-1))
    return u / n[:, None], f / n[:, None]


def _one_body(g, u, f, l, Z):
    du = g.diff(u, -1 if l % 2 == 0 else 1)
    a, r = u[:, 1:], g.r[1:]
    T = 0.5 * g.h * (du @ du.T - 0.5 * np.outer(du[:, 0], du[:, 0])) + 0.5 * l * (l + 1) * g.h * (a / r ** 2 @ a.T)
    V = -Z * g.h * (a / r @ a.T)
    if l == 0:
        V -= Z * g.h ** 2 / 12 * np.outer(f[:, 0], f[:, 0])
    return g.h * (u @ u.T), T + V


def _slater(g, ua, ub, k):
    """徑向互斥積分 R^k，指標為 [i, m, j, n]。"""
    rho = ua[:, None] * ub[None]
    inner = g.cumulative(rho * g.r ** k, 1)
    q = np.zeros_like(rho)
    q[..., 1:] = rho[..., 1:] / g.r[1:] ** (k + 1)
    outer = g.cumulative(q, -1)
    y = (outer[..., -1:] - outer) * g.r ** k
    y[..., 1:] += inner[..., 1:] / g.r[1:] ** (k + 1)
    n1, n2 = rho.shape[:2]
    return (g.h * rho.reshape(-1, g.N + 1) @ y.reshape(-1, g.N + 1).T).reshape(n1, n2, n1, n2)


def hydrogen(ms, h=0.01, rmax=30.0, shape=binomial_shape):
    g = Grid(h, rmax)
    S, H = _one_body(g, *_radial(g, ms, 0, shape), 0, 1)
    return eigh(H, S, eigvals_only=True)[0]


def helium_hf(ms, h=0.01, rmax=14.0, shape=binomial_shape):
    """兩個電子占同一軌域（卦 11）的最佳能量。"""
    g = Grid(h, rmax)
    u, f = _radial(g, ms, 0, shape)
    S, H = _one_body(g, u, f, 0, 2)
    R = _slater(g, u, u, 0)
    c, last = eigh(H, S)[1][:, 0], 0.0
    for _ in range(300):
        J = np.einsum("ijkl,k,l->ij", R, c, c)
        E = 2 * c @ H @ c + c @ J @ c
        if abs(E - last) < 1e-11:
            break
        last, c = E, eigh(H + J, S)[1][:, 0]
    return E


def _angular(l, k, lp):
    x, w = np.polynomial.legendre.leggauss(20)
    P = lambda n: np.polynomial.legendre.Legendre.basis(n)(x)
    return np.sqrt((2 * l + 1) * (2 * lp + 1)) * 0.5 * (w * P(l) * P(k) * P(lp)).sum()


def helium(alphas, h=0.01, rmax=14.0, triplet=False, shape=binomial_shape):
    """組態交互作用。alphas[l] 是第 l 個分波的寬窄參數；回傳逐一加入 s、p、d... 後的能量。

    triplet=False：自旋相反，軌域部分對稱；True：自旋相同，兩電子不能占同一軌域。
    """
    g, sign = Grid(h, rmax), -1 if triplet else 1
    U, e = [], []
    for l, a in enumerate(alphas):
        u, f = _radial(g, [max(1, round(1 / (x * h * h))) for x in a], l, shape)
        S, H = _one_body(g, u, f, l, 2)
        w, v = np.linalg.eigh(S)
        X = v[:, w > 1e-9] / np.sqrt(w[w > 1e-9])
        ev, c = np.linalg.eigh(X.T @ H @ X)
        U.append((X @ c).T @ u)
        e.append(ev)
    idx = [np.array([(i, j) for i in range(len(u)) for j in range(i + triplet, len(u))]) for u in U]
    off = np.cumsum([0] + [len(i) for i in idx])
    H = np.zeros((off[-1], off[-1]))
    for l in range(len(U)):
        for lp in range(l + 1):
            M = sum(_angular(l, k, lp) * _slater(g, U[l], U[lp], k) for k in range(l - lp, l + lp + 1, 2))
            i, j = idx[l][:, :1], idx[l][:, 1:]
            m, n = idx[lp][:, 0][None], idx[lp][:, 1][None]
            B = (M[i, m, j, n] + sign * M[i, n, j, m]) * np.where(i == j, 0.5 ** 0.5, 1) * np.where(m == n, 0.5 ** 0.5, 1)
            if l == lp:
                B = B + np.diag(e[l][idx[l]].sum(1))
            H[off[l]:off[l + 1], off[lp]:off[lp + 1]] = B
            H[off[lp]:off[lp + 1], off[l]:off[l + 1]] = B.T
    return [float(np.linalg.eigvalsh(H[:o, :o])[0]) for o in off[1:]]


SINGLET = [np.geomspace(.12, 900, 11), np.geomspace(.25, 60, 8), np.geomspace(.5, 30, 6), np.geomspace(.8, 20, 5)]
TRIPLET = [np.geomspace(.012, 300, 13), np.geomspace(.04, 20, 8), np.geomspace(.08, 8, 5)]
