"""相對論對 2p3 間隔比的影響從哪裡來？以鐵離子 Fe19+ 為例。需要 numpy、scipy、sympy。

一、只留 2s2 2p3 一個組態，分別看單電子的修正與 Breit 作用。
二、把 Breit 作用再分成兩部分：光譜項整體移動，以及同一光譜項內各 J 的移動。
    後者不會被「J = 5/2 與 J = 1/2 不受影響」的還原法去掉，因為那只對單電子的自旋軌道耦合成立。
"""
import numpy as np
from np3_relativity import ALPHA, Grid, _fock_space, density, dirac, interaction, levels, ratio


def one_configuration(Z):
    """(單電子修正, Breit 作用) 對比值的影響，不混入 2p5。"""
    none, one, both = (ratio(levels(Z, a, b, mixing=False)) for a, b in
                       ((ALPHA * 1e-4, False), (ALPHA, False), (ALPHA, True)))
    return one - none, both - one


def split(Z):
    """Breit 作用的一階影響：(光譜項整體移動的部分, 還原法得到的全部)。"""
    g = Grid(Z)
    r, rho = g.r, density(Z, g)
    V = np.minimum(-Z / r + g.potential(rho, 0, 1) - (3 / np.pi * rho / (4 * np.pi * r * r)) ** (1 / 3), -(Z - 6) / r)
    val, a, ix, n2s, spaces = _fock_space()
    pair = {(k, l): a[l] @ a[k] for k in range(8) for l in range(8) if k != l}

    def matrix(G):
        H, v = np.zeros((256, 256)), G[np.ix_(val, val, val, val)]
        for i, j, k, l in zip(*np.nonzero(abs(v) > 1e-13)):
            if i != j and k != l:
                H += 0.5 * v[i, j, k, l] * pair[i, j].T @ pair[k, l]
        return H[ix]

    slow, fast = (dirac(Z, x, V, g) for x in (ALPHA * 1e-4, ALPHA))
    coulomb = matrix(interaction(*slow, ALPHA * 1e-4, g, False))
    breit = matrix(interaction(*fast, ALPHA, g, True) - interaction(*fast, ALPHA, g, False))
    E, d = [], []
    for J in (1.5, 2.5, 0.5):
        u, s, _ = np.linalg.svd((n2s == 2)[:, None] * spaces[J], full_matrices=False)
        u = u[:, s > 0.5]                                     # 只留 2s2 2p3
        x, c = np.linalg.eigh(u.T @ coulomb @ u)
        E += list(x)
        d += [float(y @ breit @ y) for y in (u @ c).T]
    (S, D3, P3, D5, P1), (dS, dD3, dP3, dD5, dP1) = E, d
    D, P = D5 + (4 * dD3 + 6 * dD5) / 10, P1 + (2 * dP1 + 4 * dP3) / 6
    before = (P1 - D5) / (D5 - S)
    whole = ratio((S + dS, D3 + dD3, D5 + dD5, P1 + dP1, P3 + dP3))
    return (P - D) / (D - S - dS) - before, whole - before


if __name__ == "__main__":
    one, two = one_configuration(26)
    print(f"只有 2s2 2p3：單電子修正 {one:+.4f}，Breit 作用 {two:+.4f}")
    term, total = split(26)
    print(f"Breit 作用一階：光譜項移動 {term:+.4f}，各 J 的移動 {total - term:+.4f}，合計 {total:+.4f}")
