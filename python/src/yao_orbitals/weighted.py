"""給每一爻加權的展開：prod(x + y q^e)。e 是整數，q = 1 時回到 (x+y)^n。"""
from collections import Counter
from math import comb


def spin_orbit_weights(l):
    """自旋軌道耦合，單位 zeta/2：j = l+1/2 的 2l+2 爻加 l，j = l-1/2 的 2l 爻減 l+1。"""
    return [l] * (2 * l + 2) + [-(l + 1)] * (2 * l)


def magnetic_weights(l):
    """只看軌道方向 m 的磁場：上下兩個半卦都是 l, ..., -l。"""
    return 2 * list(range(l, -l - 1, -1))


def weighted_expansion(weights):
    """回傳 [y^0, y^1, ...] 的係數；每個係數是 {q 的次方: 卦數}。"""
    rows = [Counter({0: 1})] + [Counter() for _ in weights]
    for e in weights:
        for k in range(len(weights), 0, -1):
            for p, c in rows[k - 1].items():
                rows[k][p + e] += c
    return [dict(sorted(r.items())) for r in rows]


def evaluate(row, q):
    return sum(c * q ** p for p, c in row.items())


def second_order(l, k):
    """q = exp(h) 而 h 很小時，C(n,k) 變成 C(n,k) + 這個整數 * h^2。"""
    n = 2 * (2 * l + 1)
    return l * (l + 1) * (2 * l + 1) * comb(n - 2, k - 1) if 0 < k < n else 0
