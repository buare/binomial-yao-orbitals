"""二項式與高斯函數的兩種關係。

(1) 分布：C(n,k)/2^n 趨近常態分布（棣美弗－拉普拉斯定理）。這裡 k 是陽爻數。
(2) 振幅：psi_n(k) = sqrt(C(n,k)/2^n) 趨近 exp(-x^2/4)，x = (2k-n)/sqrt(n)，
    也就是量子化學的 s 型高斯軌域（一個方向）；乘上 x 得到 p 型。
    這裡 k 要解釋成位置，不是電子數。兩種解讀不可混用。
"""
from math import exp, lgamma, log, pi, sqrt


def _p(n, k):
    return exp(lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1) - n * log(2))


def _g(n, k):
    return sqrt(2 / (pi * n)) * exp(-2 * (k - n / 2) ** 2 / n)


def total_variation(n):
    return 0.5 * sum(abs(_p(n, k) - _g(n, k)) for k in range(n + 1))


def binomial_amplitude(n):
    return [sqrt(_p(n, k)) for k in range(n + 1)]


def overlap(n, kind="s"):
    """二項式振幅與高斯軌域的正規化重疊。kind = 's'、'p' 或 'd'（x^2-1）。"""
    f = {"s": lambda x: 1.0, "p": lambda x: x, "d": lambda x: x * x - 1}[kind]
    xs = [(2 * k - n) / sqrt(n) for k in range(n + 1)]
    a = [sqrt(_p(n, k)) * f(x) for k, x in enumerate(xs)]
    b = [exp(-x * x / 4) * f(x) for x in xs]
    dot = lambda u, v: sum(p * q for p, q in zip(u, v))
    return abs(dot(a, b)) / sqrt(dot(a, a) * dot(b, b))
