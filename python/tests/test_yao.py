from math import comb

import pytest

from yao_orbitals import ELEMENTS, code, energy, hexagram_energy, hund_term, ones, overlap, p_term_energy, shell_code, terms, words
from yao_orbitals.energy import WEIGHTS
from yao_orbitals.gaussian import total_variation


@pytest.mark.parametrize("n", range(1, 15))
def test_paths(n):
    w = words(n)
    assert len(set(w)) == 2 ** n
    assert [sum(ones(x) == k for x in w) for k in range(n + 1)] == [comb(n, k) for k in range(n + 1)]


def test_hexagram_formula():
    assert all(energy(w) == (hexagram_energy(w),) for w in words(6))


def test_top_weights_are_binomial():
    for l in (1, 2, 3):
        alt = [(-1) ** i * comb(2 * l, i) for i in range(2 * l + 1)]
        assert WEIGHTS[l][-1] in (alt, [-x for x in alt])


def test_nitrogen():
    E = lambda s: energy(tuple(map(int, s)))[0]
    assert (E("111000"), E("110100"), E("101100"), E("110010")) == (-15, -6, -3, -3)
    assert terms(1, 3) == [("4S", 1), ("2D", 1), ("2P", 1)]


def test_half_filled():
    assert energy(shell_code(2, 5)) == (-35, -315)
    assert energy(shell_code(3, 7)) == (-210, -693, -6006)
    assert sum(m for _, m in terms(3, 7)) == 119


def test_term_dimension():
    L = "SPDFGHIKLMNOQRTUV"
    for l, N in ((1, 6), (2, 10), (3, 14)):
        for k in range(N + 1):
            assert sum(int(t[:-1]) * (2 * L.index(t[-1]) + 1) * m for t, m in terms(l, k)) == comb(N, k)


def test_table():
    assert len(ELEMENTS) == 118
    assert len({(e["l"], e["k"]) for e in ELEMENTS}) == 32
    assert code(26) == "3d 1111110000"
    known = [e for e in ELEMENTS if e["observed"]]
    regular = [e for e in known if not e["exception"]]
    assert (len(known), len(regular)) == (102, 83)
    assert all(hund_term(e["l"], e["k"]) == e["observed"] for e in regular)
    assert [e["symbol"] for e in known if e["exception"] and hund_term(e["l"], e["k"]) == e["observed"]] == ["Rh"]


def test_gaussian_limits():
    assert total_variation(6) < 0.02 and total_variation(1000) < 2e-4
    for kind in "spd":
        assert overlap(1000, kind) > 0.99999
    assert overlap(6) > 0.9997


def test_coefficients_from_binomials():
    assert WEIGHTS == {1: [[1, -2, 1]], 2: [[-2, 1, 2, 1, -2], [1, -4, 6, -4, 1]],
                       3: [[-5, 0, 3, 4, 3, 0, -5], [3, -7, 1, 6, 1, -7, 3], [-1, 6, -15, 20, -15, 6, -1]]}


def test_full_half_code_has_zero_weight():
    assert all(sum(w) == 0 for ws in WEIGHTS.values() for w in ws)


@pytest.mark.parametrize("l,step", [(1, (10,)), (2, (14, 126)), (3, (60, 198, 1716))])
def test_complement(l, step):
    h = 2 * l + 1
    for w in words(2 * h):
        diff = tuple(b - a for a, b in zip(energy(w), energy(tuple(1 - x for x in w))))
        assert diff == tuple(s * (ones(w) - h) for s in step)


def test_p_closed_form():
    L = "SPDFGHIKLMNOQRTUV"
    ms = [1, 0, -1] * 2
    for k in range(7):
        ts = [(L.index(t[-1]), int(t[:-1]) - 1, m) for t, m in terms(1, k)]
        sums = {}
        for w in words(6):
            if ones(w) == k:
                key = sum(a * b for a, b in zip(ms, w)), sum(w[:3]) - sum(w[3:])
                sums[key] = sums.get(key, 0) + energy(w)[0]
        for (M, S2), e in sums.items():
            assert e == sum(m * p_term_energy(k, l, s / 2) for l, s, m in ts if l >= abs(M) and s >= abs(S2))


def test_strings_and_integers_agree():
    for w in words(6):
        s = "".join(map(str, w))
        assert energy(s) == energy(w) == (hexagram_energy(s),)
    for bad in ("11100x", "111002", (2, 1, 1, 0, 0, 0), (0.5, 1, 1, 0, 0, 0), "111"):
        for f in (energy, hexagram_energy):
            with pytest.raises(ValueError):
                f(bad)


def test_code_rejects_unknown_elements():
    for Z in (0, -1, 119):
        with pytest.raises(ValueError):
            code(Z)


def test_d3_repeated_term_gives_only_the_sum():
    """d3 有兩個 2D：對角和只給出兩個能量的總和 10 F2 + 6 F4。"""
    ms = (2, 1, 0, -1, -2) * 2
    def total(M, S2):
        cell = [w for w in words(10) if sum(w) == 3 and sum(m for m, b in zip(ms, w) if b) == M
                and sum(w[:5]) - sum(w[5:]) == S2]
        return [len(cell)] + [sum(energy(w)[i] for w in cell) for i in (0, 1)]
    four = [total(2, 1), total(3, 1), total(2, 3), total(3, 3)]
    assert [a - b - c + d for a, b, c, d in zip(*four)] == [2, 10, 6]


def test_superheavy_configurations_follow_newer_theory():
    # arXiv:1910.01414、arXiv:2202.08304；尚無實測
    assert ELEMENTS[109]["actual"] == [[7, 0, 2], [5, 3, 14], [6, 2, 8]]
    assert ELEMENTS[110]["actual"] == [[7, 0, 2], [5, 3, 14], [6, 2, 9]]
    assert [e["symbol"] for e in ELEMENTS[102:] if e["exception"]] == ["Lr"]
    assert all(sum(k for _, _, k in e["actual"]) == e["Z"] - 86 for e in ELEMENTS[109:112])
