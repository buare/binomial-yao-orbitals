from collections import Counter
from itertools import combinations, combinations_with_replacement, product

from yao_orbitals.coefficients import R
from yao_orbitals.invariants import bracket_product, spin_content


def test_R_is_a_coefficient_of_the_invariant():
    for l in (1, 2, 3):
        for k in range(2, 2 * l + 1, 2):
            p = bracket_product(l, k)
            for a in range(2 * l + 1):
                for b in range(2 * l + 1):
                    if abs(a - b) > k:
                        assert R(l, k, a, b) == 0
                        continue
                    # x1 出現 2l-a 次、x2 出現 b 次
                    assert abs(p.get((2 * l - a, b, k + a - b), 0)) == abs(R(l, k, a, b))


def test_spin_content():
    assert spin_content(6) == {6: 1, 4: 5, 2: 9, 0: 5}
    for n in range(1, 15):
        assert sum((s + 1) * m for s, m in spin_content(n).items()) == 2 ** n


def test_su3_content():
    w = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    add = lambda vs: tuple(map(sum, zip((0, 0, 0), *vs)))
    paths = Counter(add(p) for p in product(w, repeat=3))
    ten = Counter(add(p) for p in combinations_with_replacement(w, 3))
    one = Counter({(1, 1, 1): 1})
    # 八重態 = 3 x 3bar - 1，整體平移 (1,1,1)
    eight = Counter(tuple(1 + a - b for a, b in zip(p, q)) for p, q in product(w, w))
    eight[1, 1, 1] -= 1
    assert (sum(paths.values()), sum(ten.values()), sum(eight.values())) == (27, 10, 8)
    assert paths == ten + eight + eight + one


def test_occupation_reading_of_eight_trigrams():
    assert [len(list(combinations(range(3), k))) for k in range(4)] == [1, 3, 3, 1]
