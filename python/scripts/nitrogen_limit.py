"""規則 7 的 2 : 3 加入 2p5 組態後變成多少：核電荷 Z 很大、不計相對論的極限。

電子為 1s2 加上 n = 2 的五個電子，類氫軌域，一階微擾。沒有可調參數，不需要任何套件。
2s 與 2p 在這個極限同能量，所以 2s2 2p3 與 2p5 一定要一起算。
內層 1s2 對 2s 與 2p 的排斥不同，漏掉它會把比值錯算成 29/81。
"""
from fractions import Fraction as Q

# 徑向積分，單位 Z Hartree
F0_SS, F0_SP, F0_PP, F2_PP, G1_SP = Q(77, 512), Q(83, 512), Q(93, 512), Q(45, 512), Q(45, 512)
J_1S2S, J_1S2P, K_1S2S, K_1S2P = Q(17, 81), Q(59, 243), Q(16, 729), Q(112, 6561)
F2 = F2_PP / 25                                   # 規則 7 的單位


def rule7(k, L, S2):
    """規則 7，S2 = 2S。"""
    return Q(20 * k - 5 * k * k - 3 * L * (L + 1) - 3 * S2 * (S2 + 2), 2) * F2


def levels(core=True):
    """以 2s2 2p3 的 4S 為零點：回傳 (2D, 單一組態 2P, 混合後 2P, 混合係數比)。"""
    zero = rule7(3, 0, 3)
    D, P = rule7(3, 2, 1) - zero, rule7(3, 1, 1) - zero
    base = F0_SS + 6 * F0_SP + 3 * F0_PP - G1_SP
    P5 = 10 * F0_PP + rule7(5, 1, 1) - base - zero
    if core:                                      # 兩個電子由 2s 移到 2p
        P5 += 2 * ((2 * J_1S2P - K_1S2P) - (2 * J_1S2S - K_1S2S))
    gap, V2 = P5 - P, Q(2, 9) * G1_SP ** 2        # 耦合 V = sqrt(2)/3 G1
    drop = (float(gap * gap + 4 * V2) ** 0.5 - float(gap)) / 2
    return D, P, float(P) - drop, drop / float(V2) ** 0.5


def ratios(core=True):
    D, P, mixed, _ = levels(core)
    return (P - D) / D, (mixed - float(D)) / float(D)


if __name__ == "__main__":
    single, mixed = ratios()
    print("單一組態     ", single)
    print("加入 2p5 之後", round(mixed, 4))
