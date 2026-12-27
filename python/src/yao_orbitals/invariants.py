"""規則三的來源：三個不變量括號 [ij] = x_i y_j - x_j y_i 的乘積。"""
from collections import Counter
from math import comb


def bracket_product(l, k):
    """展開 [12]^(2l-k) [23]^k [31]^k，回傳 {(x1, x2, x3 的次數): 係數}。"""
    out = Counter()
    for t in range(2 * l - k + 1):
        for u in range(k + 1):
            for v in range(k + 1):
                # 各括號取第一項 x_i y_j 的次數為 (2l-k-t), u, v，其餘取 -x_j y_i
                c = comb(2 * l - k, t) * comb(k, u) * comb(k, v) * (-1) ** (t + (k - u) + (k - v))
                out[(2 * l - k - t) + (k - v), t + u, (k - u) + v] += c
    return {e: c for e, c in out.items() if c}


def spin_content(n):
    """n 個自旋 1/2 合成時，總自旋 2S = n, n-2, ... 各出現幾次。"""
    return {n - 2 * j: comb(n, j) - (comb(n, j - 1) if j else 0) for j in range(n // 2 + 1)}
