"""綜合例題：氫與氧最外層電子的游離能，從展開式與升降算符兩邊各算一次。

左邊（展開式）：比較多項式的係數，或用規則 3、4 的整數。
右邊（升降算符）：寫出 a、a† 的矩陣，相乘、相加，再求特徵值。
兩邊在同一個矩陣會合，之後才代入物理常數。需要 numpy 與 scipy。
"""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import comb, factorial, gamma, log, pi, sqrt

import numpy as np

from .energy import energy, p_term_energy

# ---------------------------------------------------------------- 常數與實測值
# CODATA 2022，https://physics.nist.gov/cuu/pdf/wall_2022.pdf
H = 6.62607015e-34          # J s，定義值
E_CHARGE = 1.602176634e-19  # C，定義值
C = 299792458.0             # m/s，定義值
M_E = 9.1093837139e-31      # kg
EPS0 = 8.8541878188e-12     # F/m
INV_ALPHA = 137.035999177
RY = 13.605693122990        # eV
HARTREE = 27.211386245981   # eV
ME_MP = 5.446170214889e-4
BETHE_1S = 2.984128556      # CODATA 2022 報告表 V
CM = 1e2 * H * C / E_CHARGE  # 1 cm^-1 是多少 eV

# NIST ASD 游離能，eV。氫的值在 NIST 表中加括號，是理論配合精密光譜得到的，不是直接量到的。
NIST_IE = {"H": 13.598434599702, "B": 8.298019, "C": 11.2602880, "N": 14.53413,
           "O": 13.618055, "F": 17.42282, "Ne": 21.564541}
# NIST Handbook 能階，cm^-1
H_2P = (82258.9191, 82259.2850)
H_3P = (97492.2112, 97492.3196)
O_3P = {2: 0.0, 1: 158.265, 0: 226.977}
O_PLUS = {"2D": {2.5: 26810.55, 1.5: 26830.57}, "2P": {1.5: 40468.01, 0.5: 40470.00}}


def centroid(levels):
    """各 J 能階依 2J+1 加權平均。"""
    return sum((2 * j + 1) * e for j, e in levels.items()) / sum(2 * j + 1 for j in levels)


# ---------------------------------------------------------------- 氫，左邊：比較係數
def hydrogen_series(n):
    """u = (s 的多項式) exp(-s)，s = Zr/n 時，s^1 ... s^n 的係數。

    第 k 項 = (-2)^(k-1) C(n-1, k-1) / k!，C(n-1, ·) 就是 (a+b)^(n-1) 的係數。
    """
    return [Fraction((-2) ** (k - 1) * comb(n - 1, k - 1), factorial(k)) for k in range(1, n + 1)]


def matrix_from_series(size):
    """把 u = Σ c_k s^k exp(-s) 代入方程，s^k 的係數必須滿足
    k c_k - k(k+1)/2 c_(k+1) = n c_k。把左邊寫成表格（第 0 列到第 size-1 列）。"""
    return [[k if j == k else -k * (k + 1) // 2 if j == k + 1 else 0 for j in range(size)] for k in range(size)]


# ---------------------------------------------------------------- 氫，右邊：升降算符
def power_ladders(size):
    """在 1, s, s^2, ... 上，升 = 乘以 s，降 = 對 s 微分。整數矩陣，行對應原來的次方。"""
    up = np.zeros((size, size), dtype=object)
    down = np.zeros((size, size), dtype=object)
    for k in range(size - 1):
        up[k + 1, k] = 1
        down[k, k + 1] = k + 1
    return up, down


def matrix_from_ladders(size):
    """計數矩陣 G = a†a - (1/2) a†aa。"""
    up, down = power_ladders(size)
    return (up @ down - (up @ down @ down) // 2).tolist()


def spin_matrices(n):
    """(a+b)^(n-1) 的 n 個單項式上，J+ = a ∂/∂b、J- = b ∂/∂a，Jz 是次方差的一半。

    單項式 a^p b^q 先除以 √(p! q!)，讓每個狀態的長度都是 1。"""
    N = n - 1
    jp = np.zeros((n, n))
    for q in range(1, n):            # a^(N-q) b^q -> q a^(N-q+1) b^(q-1)
        jp[q - 1, q] = q * sqrt((N - q + 1) / q)
    jz = np.diag([(N - 2 * q) / 2 for q in range(n)])
    return jp, jp.T, jz


def hidden_rotation(n):
    """包立的作法：兩組互相獨立的 J 與 K，回傳 (L², A², L·A) 三個 n²×n² 矩陣。"""
    jp, jm, jz = spin_matrices(n)
    one = np.eye(n)
    j = [(jp + jm) / 2, (jp - jm) / 2j, jz]
    J, K = [np.kron(x, one) for x in j], [np.kron(one, x) for x in j]
    L, A = [x + y for x, y in zip(J, K)], [x - y for x, y in zip(J, K)]
    dot = lambda p, q: sum(x @ y for x, y in zip(p, q))
    return dot(L, L), dot(A, A), dot(L, A)


def rydberg_ev():
    """m e^4 / (8 ε0² h²)，換成 eV。"""
    return M_E * E_CHARGE ** 4 / (8 * EPS0 ** 2 * H ** 2) / E_CHARGE


def hydrogen_budget():
    """氫的游離能，逐項加上修正，單位 eV。"""
    a = 1 / INV_ALPHA
    f = 1 / (1 + ME_MP)
    moving = RY * (f - 1)                                      # 原子核也會動
    dirac = RY * f * ((1 - sqrt(1 - a * a)) * 2 / a ** 2 - 1)   # 狄拉克方程的精確解減去上面的值
    # 氫的蘭姆位移，只取最低階：自能加真空極化
    lamb = -8 * a ** 3 * RY * f ** 3 / (3 * pi) * (log(1 / (a * a * f)) - BETHE_1S + 5 / 6 - 1 / 5)
    return {"起點": RY, "原子核會動": moving, "相對論": dirac, "蘭姆位移": lamb,
            "合計": RY + moving + dirac + lamb}


# ---------------------------------------------------------------- 佔位的升降算符
def occupation_ladders(n):
    """n 爻的 a_i 矩陣（2^n × 2^n，整數）。第 i 爻左邊每有一個陽爻就變號一次。"""
    a = np.array([[0, 1], [0, 0]], dtype=np.int64)
    z, one = np.diag([1, -1]).astype(np.int64), np.eye(2, dtype=np.int64)
    out = []
    for i in range(n):
        m = np.eye(1, dtype=np.int64)
        for j in range(n):
            m = np.kron(m, z if j < i else a if j == i else one)
        out.append(m)
    return out


def index(w):
    """卦（初爻在左）在佔位基底中的編號。"""
    return int(str(w), 2)


def polynomial_ladder(n, i, raise_=False):
    """同一件事用多項式做：乘以 y_i，或對 y_i 微分。y 互換要變號。回傳矩陣。"""
    out = np.zeros((2 ** n,) * 2, dtype=np.int64)
    for c in range(2 ** n):
        term = [k for k in range(n) if c >> (n - 1 - k) & 1]   # 單項式 y_k1 y_k2 ...
        if raise_ == (i in term):
            continue                                          # y_i y_i = 0，或沒有 y_i 可微
        sign = (-1) ** sum(k < i for k in term)
        new = sorted(term + [i]) if raise_ else [k for k in term if k != i]
        out[sum(1 << (n - 1 - k) for k in new), c] = sign
    return out


# 5 c²(m, m')：球面上的積分，取自教科書（Condon 與 Shortley）；測試以 3j 符號重算。
# 記成帶正負號的平方，乘積開方後都是整數。
_M = (1, 0, -1)
_C2 = {(1, 1): -1, (0, 0): 4, (-1, -1): -1, (1, 0): 3, (0, 1): -3, (0, -1): -3, (-1, 0): 3, (1, -1): -6, (-1, 1): -6}


def _c2c2(a, c, d, b):
    x, y = _C2[a, c], _C2[d, b]
    r = round(sqrt(abs(x * y)))
    assert r * r == abs(x * y)
    return r if x * y > 0 else -r


def p_repulsion():
    """p 殼層互斥的 64×64 整數矩陣，單位 F2：½ Σ V a†a†aa。"""
    a = occupation_ladders(6)
    lines = [(m, s) for s in (0, 1) for m in _M]
    V = np.zeros((64, 64), dtype=np.int64)
    for i, (mi, si) in enumerate(lines):
        for j, (mj, sj) in enumerate(lines):
            for k, (mk, sk) in enumerate(lines):
                for l, (ml, sl) in enumerate(lines):
                    if i != j and k != l and si == sk and sj == sl and mi + mj == mk + ml:
                        V += _c2c2(mi, mk, ml, mj) * (a[i].T @ a[j].T @ a[l] @ a[k])
    assert not (V % 2).any()
    return V // 2


def p_invariants():
    """N、L²、S² 的 64×64 整數矩陣，由升降算符組成。"""
    a = occupation_ladders(6)
    up = [x.T for x in a]
    N = sum(u @ d for u, d in zip(up, a))
    Lz = sum(_M[i % 3] * up[i] @ a[i] for i in range(6))
    Kp = sum(up[i] @ a[i + 1] for i in (0, 1, 3, 4))           # L+ = √2 Kp
    S2z = sum((1 if i < 3 else -1) * up[i] @ a[i] for i in range(6))
    Sp = sum(up[i] @ a[i + 3] for i in range(3))
    L2 = 2 * Kp.T @ Kp + Lz @ Lz + Lz
    S2x4 = 4 * Sp.T @ Sp + S2z @ S2z + 2 * S2z                 # 4 S²
    return N, L2, S2x4


def p_repulsion_from_invariants():
    """規則 7 寫成矩陣：[20N - 5N² - 3L² - 12S²]/2。"""
    N, L2, S2x4 = p_invariants()
    M = 20 * N - 5 * N @ N - 3 * L2 - 3 * S2x4
    assert not (M % 2).any()
    return M // 2


def normalized_expansions():
    """三位一體：兩組變數的二次式，u = x1 y2、v = x2 y1，u²、uv、v² 的係數各除以 1, 2, 1。

    除以 1, 2, 1 就是把 x²、xy、y² 依長度歸一化（兩組變數各出一個 √2）。
    回傳 {光譜項: (係數, 歸一化後)}，後者應是 p_repulsion 的三個特徵向量。"""
    from .invariants import bracket_product
    square = bracket_product(1, 0)                             # [12]² 展開
    inv = [square[key] for key in ((2, 0, 0), (1, 1, 0), (0, 2, 0))]
    times = lambda p, q: [sum(p[i] * q[k - i] for i in range(2) if 0 <= k - i < 2) for k in range(3)]
    assert inv == times([1, -1], [1, -1])
    table = {"4S": inv, "2P": times([1, -1], [1, 1]), "2D": [comb(2, i) * comb(2, 2 - i) for i in range(3)]}
    return {t: (c, [Fraction(x, comb(2, i)) for i, x in enumerate(c)]) for t, c in table.items()}


def parentage():
    """從大壯 111100 拿掉四個陽爻之一，得到 O+ 三個光譜項的機會，精確分數。"""
    a, V = occupation_ladders(6), p_repulsion()
    out = {-15: Fraction(0), -6: Fraction(0), 0: Fraction(0)}
    for i in range(4):
        v = a[i][:, index("111100")]
        # 以多項式投影：能量只有 -15、-6、0 三個值
        for e in out:
            w, d = v.copy(), 1
            for f in out:
                if f != e:
                    w, d = V @ w - f * w, d * (e - f)
            out[e] += Fraction(int(v @ w), 4 * d)
    return out


# ---------------------------------------------------------------- 氧的第一階：形狀借用氫的 n = 2，全部是分數
def pascal_f0():
    """F⁰(2p,2p) 的 93/512，由巴斯卡三角形的 1, 4, 10, 20, 35 加出來。"""
    return Fraction(1, 2) * (1 - sum(Fraction(comb(3 + j, 3), 2 ** (4 + j)) for j in range(5)))


# 有效電荷為 1 時 n = 2 的 u(r)，去掉 exp(-r/2)；{次方: 係數}，長度平方分別是 1/2 與 1/24 倍
_U = {"s": ({1: Fraction(1), 2: Fraction(-1, 2)}, Fraction(1, 2)), "p": ({2: Fraction(1)}, Fraction(1, 24))}


def hydrogenic_slater(k, ab, cd):
    """R^k(ab, cd)，a、b 屬於同一顆電子；有效電荷 1，單位 Hartree，精確分數。

    內層積分 ∫₀ʳ x^n e^(-x) dx = n! (1 - e^(-r) Σ r^j/j!)，也就是指數級數截斷後剩下的部分。"""
    def density(ab):
        (f, x), (g, y) = _U[ab[0]], _U[ab[1]]
        out = {}
        for i, p in f.items():
            for j, q in g.items():
                out[i + j] = out.get(i + j, 0) + p * q
        n2 = x * y
        root = Fraction(round(sqrt(n2.numerator * n2.denominator) * 10 ** 6), 10 ** 6) if ab[0] == ab[1] else None
        return out, (root / n2.denominator if root is not None else None), n2

    (f, nf, sf), (g, ng, sg) = density(ab), density(cd)
    norm = nf * ng if nf is not None and ng is not None else sf   # 兩邊同為 sp 時 √·√ = 本身
    total = Fraction(0)
    for one, two in ((f, g), (g, f)):
        for m, x in one.items():
            for n, y in two.items():
                a, b = m + k, n - k - 1                        # 內層次方 a，外層次方 b
                total += x * y * factorial(a) * (
                    factorial(b) - sum(Fraction(factorial(b + j), factorial(j) * 2 ** (b + j + 1)) for j in range(a + 1)))
    return total * norm


def shell_repulsion(k):
    """2s² 2p^k 基態的互斥，等於有效電荷乘上這個分數。"""
    F = hydrogenic_slater
    a, b = pair_counts(k)
    return (F(0, "ss", "ss") + k * (2 * F(0, "ss", "pp") - F(1, "sp", "sp") / 3)
            + a * F(0, "pp", "pp") - b * F(2, "pp", "pp"))


def shell_model(k, eta=None, core=6):
    """外層 m = k+2 顆電子都用氫的 n = 2 形狀，內層 1s² 當作擋掉 2 個核電荷。

    E(η) = m η²/8 - m·6·η/4 + Bη，最低點在 η = 6 - 4B/m。回傳 (η, E)，精確分數，單位 Hartree。"""
    m, B = k + 2, shell_repulsion(k)
    eta = core - 4 * B / m if eta is None else eta
    return eta, Fraction(m, 8) * eta ** 2 - Fraction(m * core, 4) * eta + B * eta


def hydrogen_gaussians(n):
    """氫的能量，用 n 個高斯函數相加，寬窄由能量最低決定。單位 Hartree。"""
    from scipy.linalg import eigh
    from scipy.optimize import minimize

    def lowest(x):
        S, T = _one(0, np.exp(x), 1)
        return eigh(T, S, eigvals_only=True)[0]
    start = np.log(0.28 * 4.5 ** (np.arange(n) - (n - 1) / 2))
    return float(minimize(lowest, start, method="BFGS", options={"gtol": 1e-8}).fun)


# ---------------------------------------------------------------- 氧的徑向積分（變分法，高斯函數相加）
_T, _W = np.polynomial.legendre.leggauss(48)
_T, _W = (_T + 1) / 2, _W / 2


def _norm(l, a):
    return np.sqrt(2 * (2 * a) ** (l + 1.5) / gamma(l + 1.5))


def _moment(n, p):
    return gamma((n + 1) / 2) / (2 * p ** ((n + 1) / 2))


def _one(l, al, Z):
    a, b = al[:, None], al[None, :]
    N, p = _norm(l, a) * _norm(l, b), a + b
    T = 0.5 * N * (4 * a * b * _moment(2 * l + 4, p) - 2 * l * p * _moment(2 * l + 2, p)
                   + (2 * l * l + l) * _moment(2 * l, p))
    return N * _moment(2 * l + 2, p), T - Z * N * _moment(2 * l + 1, p)


def _two(k, l1, A, l2, B, l3, G, l4, D):
    p, q = (A[:, None] + B)[:, :, None, None], (G[:, None] + D)[None, None]
    n1, n2 = l1 + l2 + 2, l3 + l4 + 2
    m, o = n1 + n2 + 1, 0
    for t, w in zip(_T, _W):
        o = o + w * (t ** (n2 + k) * (p + q * t * t) ** (-m / 2) + t ** (n1 + k) * (q + p * t * t) ** (-m / 2))
    return o * gamma(m / 2) / 2 * np.einsum("i,j,k,l->ijkl", _norm(l1, A), _norm(l2, B), _norm(l3, G), _norm(l4, D))


# 1s² 2s² 2p^k 基態的互斥：a 個 F⁰ 減 b 個 F²，來自規則 4 的整數（F2 = F²/25）
GROUND = {k: "1" * k + "0" * (6 - k) for k in range(7)}


def pair_counts(k):
    return comb(k, 2), Fraction(-energy(GROUND[k])[0], 25)


@lru_cache(None)
def _basis(Z):
    s, p = 0.06 * 2.1 ** np.arange(22), 0.05 * 2.1 ** np.arange(15)
    return (s, p, _one(0, s, Z), _one(1, p, Z), _two(0, 0, s, 0, s, 0, s, 0, s), _two(0, 0, s, 0, s, 1, p, 1, p),
            _two(1, 0, s, 1, p, 0, s, 1, p), _two(0, 1, p, 1, p, 1, p, 1, p), _two(2, 1, p, 1, p, 1, p, 1, p))


@lru_cache(None)
def self_consistent(Z, k):
    """1s² 2s² 2p^k 的最佳軌域（一張圖）。回傳總能量與軌域，單位 Hartree。"""
    s, p, (Ss, Hs), (Sp, Hp), J0, Jsp, K, P0, P2 = _basis(Z)
    a, b = pair_counts(k)
    a, b = 2 * a / k ** 2, 2 * float(b) / k ** 2             # 除以電子對的正規化

    def half(S):
        w, v = np.linalg.eigh(S)
        assert w[0] > 1e-9
        return v / np.sqrt(w)

    Xs, Xp = half(Ss), half(Sp)
    Ds, Dp, old = np.zeros_like(Ss), np.zeros_like(Sp), 0.0
    for it in range(400):
        Fs = (Hs + np.einsum("ijkl,kl", J0, Ds) - .5 * np.einsum("ikjl,kl", J0, Ds)
              + np.einsum("ijkl,kl", Jsp, Dp) - np.einsum("ikjl,kl", K, Dp) / 6)
        Fp = (Hp + np.einsum("klij,kl", Jsp, Ds) - np.einsum("kilj,kl", K, Ds) / 6
              + a * np.einsum("ijkl,kl", P0, Dp) - b * np.einsum("ijkl,kl", P2, Dp))
        E = .5 * np.sum(Ds * (Hs + Fs)) + .5 * np.sum(Dp * (Hp + Fp))
        cs = Xs @ np.linalg.eigh(Xs.T @ Fs @ Xs)[1][:, :2]
        cp = Xp @ np.linalg.eigh(Xp.T @ Fp @ Xp)[1][:, 0]
        Dn, Pn = 2 * cs @ cs.T, k * np.outer(cp, cp)
        x = 1 if it == 0 else .7
        Ds, Dp = (1 - x) * Ds + x * Dn, (1 - x) * Dp + x * Pn
        if it > 10 and abs(E - old) < 1e-11:
            return float(E), cs, cp
        old = E
    raise RuntimeError("沒有收斂")


def radial(Z, k):
    """把軌域化成少數幾個徑向積分，單位 Hartree。o = 0、1、2 是 1s、2s、2p。"""
    s, p, (_, Hs), (_, Hp), J0, Jsp, K, P0, P2 = _basis(Z)
    _, cs, cp = self_consistent(Z, k)
    t = lambda T, *c: float(np.einsum("ijkl,i,j,k,l", T, *c))
    r = {"h": cs.T @ Hs @ cs, "I2p": float(cp @ Hp @ cp), "F0pp": t(P0, cp, cp, cp, cp), "F2pp": t(P2, cp, cp, cp, cp)}
    S = range(2)
    r["ss"] = np.array([[[[t(J0, cs[:, i], cs[:, j], cs[:, m], cs[:, n]) for n in S] for m in S] for j in S] for i in S])
    r["sp0"] = np.array([[t(Jsp, cs[:, i], cs[:, j], cp, cp) for j in S] for i in S])
    r["sp1"] = np.array([[t(K, cs[:, i], cp, cs[:, j], cp) for j in S] for i in S])
    return r


def energy_from_counts(r, k):
    """左邊：數電子對，再乘上徑向積分。"""
    a, b = pair_counts(k)
    core = 2 * (r["h"][0, 0] + r["h"][1, 1]) + sum(
        2 * r["ss"][i, i, j, j] - r["ss"][i, j, i, j] for i in range(2) for j in range(2))
    return core + k * outer(r) + a * r["F0pp"] - float(b) * r["F2pp"]


def outer(r):
    """一個 2p 電子與原子核、內層 1s² 2s² 的總能量。"""
    return r["I2p"] + sum(2 * r["sp0"][i, i] - r["sp1"][i, i] / 3 for i in range(2))


def energy_from_matrices(r, k):
    """右邊：十個格子（1s、2s 各二，2p 六）的 a、a† 矩陣，組成 1024×1024 的能量矩陣，
    取電子數為 4+k 的那一塊求最低特徵值。回傳 (最低能量, 方塊大小)。"""
    from scipy.sparse import csr_matrix, identity, kron
    orb = [(0, 0, 0), (1, 0, 0)] + [(2, 1, m) for m in _M]
    lines = [o + (s,) for s in (0, 1) for o in orb]
    n = len(lines)
    lower, z = csr_matrix([[0., 1.], [0., 0.]]), csr_matrix([[1., 0.], [0., -1.]])
    a = []
    for i in range(n):
        m = identity(1, format="csr")
        for j in range(n):
            m = kron(m, z if j < i else lower if j == i else identity(2), format="csr")
        a.append(m)

    c1 = lambda l, m, lp, mp: {(0, 0, 1, 0): 1, (0, 0, 1, 1): -1, (0, 0, 1, -1): -1,
                               (1, 0, 0, 0): 1, (1, 1, 0, 0): 1, (1, -1, 0, 0): 1}[l, m, lp, mp] / sqrt(3)

    def v(A, B, G, D):
        """<AB|1/r|GD>，第一個電子 A→G，第二個電子 B→D。"""
        if A[3] != G[3] or B[3] != D[3] or A[2] + B[2] != G[2] + D[2]:
            return 0.0
        l = (A[1], G[1], B[1], D[1])
        if sum(l) == 0:
            return r["ss"][A[0], G[0], B[0], D[0]]
        if l == (0, 0, 1, 1):
            return r["sp0"][A[0], G[0]] * (B[2] == D[2])
        if l == (1, 1, 0, 0):
            return r["sp0"][B[0], D[0]] * (A[2] == G[2])
        if l == (1, 1, 1, 1):
            return (r["F0pp"] * (A[2] == G[2]) + _c2c2(A[2], G[2], D[2], B[2]) / 25 * r["F2pp"])
        if A[1] != G[1] and B[1] != D[1]:
            q = [o[0] for o in (A, G, B, D) if o[1] == 0]
            return c1(A[1], A[2], G[1], G[2]) * c1(D[1], D[2], B[1], B[2]) * r["sp1"][q[0], q[1]]
        return 0.0

    ham = csr_matrix((2 ** n, 2 ** n))
    for i, A in enumerate(lines):
        for j, B in enumerate(lines):
            if A[1:] == B[1:]:
                x = r["h"][A[0], B[0]] if A[1] == 0 else r["I2p"]
                ham = ham + x * (a[i].T @ a[j])
    pair = {(j, i): a[j] @ a[i] for i in range(n) for j in range(n) if i != j}
    for i, j in pair:                                          # a†_i a†_j a_l a_k，其中 a†_i a†_j = (a_j a_i)†
        term = csr_matrix((2 ** n, 2 ** n))
        for l, k2 in pair:
            x = v(lines[i], lines[j], lines[k2], lines[l])
            if abs(x) > 1e-15:
                term = term + 0.5 * x * pair[l, k2]
        ham = ham + pair[j, i].T @ term
    count = np.array([bin(c).count("1") for c in range(2 ** n)])
    pick = np.flatnonzero(count == 4 + k)
    block = ham[pick][:, pick].toarray()
    assert abs(block - block.T).max() < 1e-12
    return float(np.linalg.eigvalsh(block)[0]), len(pick)


def oxygen_steps():
    """氧的游離能，只到一張圖為止，單位 eV。"""
    r = radial(8, 4)
    frozen = -(outer(r) + 3 * r["F0pp"])                       # F2 的部分是 -15 - (-15) = 0
    relaxed = self_consistent(8, 3)[0] - self_consistent(8, 4)[0]
    return {"軌域不動": frozen * HARTREE, "軌域重新調整": (relaxed - frozen) * HARTREE, "一張圖": relaxed * HARTREE}
