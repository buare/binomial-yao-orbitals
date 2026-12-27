"""規則三：由二項式係數算出的整數，與 3j 符號逐一核對（精確有理數）。"""
from sympy import Integer, Rational
from sympy.physics.wigner import wigner_3j

from yao_orbitals.energy import SAME, WEIGHTS

DEN = {(1, 2): Integer(25), (2, 2): Integer(49), (2, 4): Integer(441),
       (3, 2): Integer(225), (3, 4): Integer(1089), (3, 6): Rational(184041, 25)}


def ck(l, k, a, b):
    return (-1) ** abs(a) * (2 * l + 1) * wigner_3j(l, k, l, 0, 0, 0) * wigner_3j(l, k, l, -a, a - b, b)


def test_tables_are_exact():
    for l in (1, 2, 3):
        ms = range(l, -l - 1, -1)
        for i, k in enumerate(range(2, 2 * l + 1, 2)):
            D = DEN[l, k]
            for a, ma in enumerate(ms):
                for b, mb in enumerate(ms):
                    direct = ck(l, k, ma, ma) * ck(l, k, mb, mb) * D
                    assert direct == WEIGHTS[l][i][a] * WEIGHTS[l][i][b]
                    if a != b:
                        assert direct - ck(l, k, ma, mb) ** 2 * D == SAME[l][i][a][b]
