import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("scipy")
from yao_orbitals.atoms import SINGLET, TRIPLET, gaussian_shape, helium, helium_hf, hydrogen, q_binomial_shape


def test_q_binomial_limit_is_gaussian():
    j = np.arange(21.0)
    assert np.abs(q_binomial_shape(2.0, 20, 20) - 2.0 ** (-j * j)).max() < 1e-6


def test_q_binomial_does_not_overflow():
    assert np.allclose(q_binomial_shape(2.0, 1100, 3), [1, 1 / 2, 1 / 16, 1 / 512])
    assert np.allclose(q_binomial_shape(2.0, 3, 4), [1, 7 / 15, 7 / 155, 1 / 1395, 0])


def test_hydrogen():
    ms = [round(1 / (a * 1e-4)) for a in (0.151374, 0.681277, 4.50038)]
    assert abs(hydrogen(ms) + 0.49697) < 5e-5


def test_one_gaussian_helium_is_analytic():
    assert abs(helium_hf([1 / (0.766993 * 1e-4)], shape=gaussian_shape) + 2.300987) < 1e-5


def test_helium_hf_five_binomials():
    assert abs(helium_hf([40857, 11432, 3012, 677, 102]) + 2.859885) < 1e-5


def test_helium_ground_state():
    E = helium(SINGLET, h=0.005)
    assert E == sorted(E, reverse=True)
    assert -2.903724 < E[-1] < -2.9032


def test_helium_triplet():
    E = helium(TRIPLET, h=0.01, rmax=40, triplet=True)
    assert -2.175229 < E[-1] < -2.1750
