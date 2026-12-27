import pytest

np = pytest.importorskip("numpy")
from yao_orbitals import energy, p_term_energy, terms
from yao_orbitals.pictures import groups, h2_ground, p_shell


def test_node_values_are_rule_4():
    for k in range(7):
        codes, H = p_shell(k)
        for i, c in enumerate(codes):
            assert H[i, i] == pytest.approx(energy(tuple(map(int, c)))[0])


def test_picture_gives_rule_7():
    L = "SPDFGHIK"
    for k in range(7):
        want = sorted(p_term_energy(k, L.index(t[-1]), (int(t[:-1]) - 1) / 2)
                      for t, m in terms(1, k) for _ in range(m * int(t[:-1]) * (2 * L.index(t[-1]) + 1)))
        assert np.allclose(np.linalg.eigvalsh(p_shell(k)[1]), want)


def test_arrows_conserve_direction_and_spin():
    ms = (1, 0, -1) * 2
    codes, H = p_shell(3)
    q = lambda c: (sum(m for m, b in zip(ms, c) if b == "1"), c[:3].count("1"))
    for g in groups(codes, H):
        assert len({q(codes[i]) for i in g}) == 1


def test_nitrogen_triangle():
    codes, H = p_shell(3)
    i = [codes.index(c) for c in ("110001", "101010", "011100")]
    e, v = np.linalg.eigh(H[np.ix_(i, i)])
    assert np.allclose(e, (-15, -6, 0))
    assert np.allclose((v ** 2).T, [[1 / 3] * 3, [1 / 6, 2 / 3, 1 / 6], [1 / 2, 0, 1 / 2]])


def test_h2():
    e, w = h2_ground(1.4)
    assert e == pytest.approx(-1.13728, abs=1e-4)
    assert w["1001"] + w["0110"] == pytest.approx(0.612, abs=1e-3)
    assert h2_ground(10.0)[1]["1010"] < 1e-4
