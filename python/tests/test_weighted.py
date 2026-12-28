from math import comb

import pytest

from yao_orbitals.weighted import evaluate, magnetic_weights, second_order, spin_orbit_weights, weighted_expansion


@pytest.mark.parametrize("l", [1, 2, 3])
def test_spin_orbit(l):
    n, w = 2 * (2 * l + 1), spin_orbit_weights(l)
    rows = weighted_expansion(w)
    assert sum(w) == 0
    for k, row in enumerate(rows):
        assert sum(row.values()) == comb(n, k)                                # 卦數不變
        assert sum(p * c for p, c in row.items()) == 0                        # 一次方抵消
        assert sum(p * p * c for p, c in row.items()) == 2 * second_order(l, k)
        assert row == {-p: c for p, c in rows[n - k].items()} or row == dict(
            sorted((-p, c) for p, c in rows[n - k].items()))                  # 錯卦等於 q 換成 1/q
        assert row == {l * a - (l + 1) * (k - a): comb(2 * l + 2, a) * comb(2 * l, k - a)
                       for a in sorted(range(k + 1)) if comb(2 * l + 2, a) * comb(2 * l, k - a)}


def test_p_shell():
    rows = weighted_expansion(spin_orbit_weights(1))
    assert rows[1] == {-2: 2, 1: 4}
    assert rows[3] == {-3: 4, 0: 12, 3: 4}
    assert [round(evaluate(r, 1.1), 2) for r in rows] == [1, 6.05, 15.22, 20.33, 15.22, 6.06, 1]


@pytest.mark.parametrize("l", [1, 2, 3])
def test_spin_orbit_matrix_in_the_old_codes(l):
    """在原來的上下卦裡，自旋軌道耦合是對角線的整數，加上一支換卦的箭頭。"""
    for m in range(-l, l):                                                    # (m, 下旋的 m+1) 兩個位置
        up, down, arrow2 = m, -(m + 1), (l - m) * (l + m + 1)
        for e in (l, -(l + 1)):
            assert (up - e) * (down - e) == arrow2


@pytest.mark.parametrize("l", [1, 2, 3])
def test_pascal_gives_the_shares(l):
    """j = l+1/2 的每一爻，兩種自旋所占比例是巴斯卡三角形相鄰兩數。"""
    for a in range(1, 2 * l + 1):
        assert comb(2 * l + 1, a) == comb(2 * l, a) + comb(2 * l, a - 1)
        m = l - a                                                             # 上旋 m = l-a，下旋 m+1
        up2, down2 = l + m + 1, l - m                                         # 特徵向量 (上, 下) 的平方比
        assert up2 * comb(2 * l, a - 1) == down2 * comb(2 * l, a)


def test_magnetic_field_gives_q_binomials():
    half = weighted_expansion(range(1, -2, -1))
    assert half[1] == {-1: 1, 0: 1, 1: 1}                                     # 高斯二項式 [3,1]
    assert weighted_expansion(magnetic_weights(1))[1] == {-1: 2, 0: 2, 1: 2}


def test_n2_shell_of_hydrogen():
    """狄拉克能階展開到 (Z alpha)^4：n = 2 的八爻，單位 1/128，是 -5 四個、-1 四個。"""
    from fractions import Fraction as Q
    shift = {j2: -Q(1, 32) * (Q(4, j2 + 1) - Q(3, 4)) * 128 for j2 in (1, 3)}
    assert shift == {1: -5, 3: -1}
    assert weighted_expansion([-5] * 4 + [-1] * 4)[1] == {-5: 4, -1: 4}
