"""(x+y)^n 的展開路徑就是 n 爻卦。0 = x = 陰爻 = 空位，1 = y = 陽爻 = 電子；初爻在最左。"""
from itertools import product


def words(n):
    """全部 2**n 條路徑。"""
    return list(product((0, 1), repeat=n))


def ones(w):
    return sum(w)


def shell_code(l, k):
    """ℓ 殼層有 k 個電子時，由初爻往上填的卦。"""
    n = 2 * (2 * l + 1)
    if not 0 <= k <= n:
        raise ValueError(f"k 必須在 0 到 {n} 之間")
    return (1,) * k + (0,) * (n - k)
