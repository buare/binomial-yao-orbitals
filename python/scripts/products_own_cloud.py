"""多項式相乘時，把氫的電子雲換成碳、氮、氧自己的（Hartree–Fock），間隔比變成多少。需要 numpy 與 scipy。

只加同一個夥伴 2s⁰ 2p^(k+2)，軌域不重新調整。氮由 0.493 變成 0.328，衝過了實測的 0.500。"""
from math import sqrt

from atom_hartree_fock import Atom
from yao_orbitals import p_term_energy
from yao_orbitals.products import TERMS, interval_ratio

SYMBOL = {2: "C", 3: "N", 4: "O"}


def own_cloud_ratio(k):
    Z = 4 + k
    a = Atom(Z, 2 * Z, False)
    one, two = {(1, 0): 2, (2, 0): 2, (2, 1): k}, {(1, 0): 2, (2, 1): k + 2}
    _, cs, orb = a.scf(one)
    s, p = orb[2, 0], orb[2, 1]
    F2, G1 = a.Rk(2, p, p, p, p) / 25, a.Rk(1, s, p, s, p)
    # 組態平均能量裡已含平均的分數 -k(k-1) F2，先扣掉再加各光譜項自己的分數
    level = lambda conf, n, L, S2: a.energy(conf, cs) + n * (n - 1) * F2 + p_term_energy(n, L, S2 / 2) * F2
    e = []
    for L, S2, v in TERMS[k]:
        low, n2 = level(one, k, L, S2), ((k - v) // 2 + 1) * (3 - (k + v) // 2)
        if n2 > 0:
            gap = level(two, k + 2, L, S2) - low
            low += gap / 2 - sqrt(gap * gap / 4 + G1 * G1 / 9 * n2)
        e.append(low)
    return (e[2] - e[1]) / (e[1] - e[0])


if __name__ == "__main__":
    for k, name in SYMBOL.items():
        print(name, f"{interval_ratio(k, False):.3f} {interval_ratio(k):.3f} {own_cloud_ratio(k):.3f}")
