import importlib.util
from fractions import Fraction as F
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("scipy")

from yao_orbitals import ionization as ion   # noqa: E402
from yao_orbitals.energy import energy       # noqa: E402

ROOT = Path(__file__).parents[2]


def load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "python" / "scripts" / f"{name}.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def test_hydrogen_tunnel_meets():
    G = ion.matrix_from_series(8)
    assert G == ion.matrix_from_ladders(8)                       # 整數，逐格相同
    for n in range(1, 8):                                        # 二項式係數確實是特徵向量
        c = [F(0)] + ion.hydrogen_series(n) + [F(0)] * (7 - n)
        assert [sum(g * x for g, x in zip(row, c)) for row in G] == [n * x for x in c]


def test_hydrogen_series_solves_the_radial_equation():
    sympy = pytest.importorskip("sympy")
    r = sympy.symbols("r", positive=True)
    for n in range(1, 5):
        u = sum(sympy.Rational(c.numerator, c.denominator) * (r / n) ** (k + 1)
                for k, c in enumerate(ion.hydrogen_series(n))) * sympy.exp(-r / n)
        assert sympy.simplify(-u.diff(r, 2) / 2 - u / r + u / (2 * n ** 2)) == 0


def test_hidden_rotation():
    for n in range(1, 6):
        L2, A2, LA = ion.hidden_rotation(n)
        assert abs(L2 + A2 + np.eye(n * n) - n * n * np.eye(n * n)).max() < 1e-12 and abs(LA).max() < 1e-12
    sympy = pytest.importorskip("sympy")                         # A 是真的氫原子的量：z = (3/2) n A_z
    r = sympy.symbols("r", positive=True)
    s2, p2 = r * (1 - r / 2) * sympy.exp(-r / 2) / sympy.sqrt(2), r ** 2 * sympy.exp(-r / 2) / sympy.sqrt(24)
    z = sympy.integrate(s2 * r * p2, (r, 0, sympy.oo)) / sympy.sqrt(3)
    _, _, jz = ion.spin_matrices(2)
    Az = np.kron(jz, np.eye(2)) - np.kron(np.eye(2), jz)
    s, p = np.array([0, 1, -1, 0]) / np.sqrt(2), np.array([0, 1, 1, 0]) / np.sqrt(2)
    assert abs(abs(float(z)) - 3 * abs(s @ Az @ p)) < 1e-12


def test_hydrogen_against_nist():
    assert abs(ion.rydberg_ev() - ion.RY) < 1e-8
    assert abs(ion.hydrogen_budget()["合計"] - ion.NIST_IE["H"]) < 5e-7
    assert abs(ion.hydrogen_gaussians(1) + 4 / (3 * np.pi)) < 1e-9
    assert abs(ion.hydrogen_gaussians(3) + 0.49698) < 1e-5


def test_polynomial_operations_are_ladder_matrices():
    a = ion.occupation_ladders(6)
    for i in range(6):
        assert (ion.polynomial_ladder(6, i) == a[i]).all() and (ion.polynomial_ladder(6, i, True) == a[i].T).all()
        for j in range(6):
            assert (a[i] @ a[j].T + a[j].T @ a[i] == (i == j) * np.eye(64)).all() and not (a[i] @ a[j] + a[j] @ a[i]).any()


def test_oxygen_tunnel_meets():
    V = ion.p_repulsion()
    assert (V == ion.p_repulsion_from_invariants()).all()        # 4096 格
    for c in range(64):                                          # 對角線就是規則 4
        assert V[c, c] == energy(format(c, "06b"))[0]
    i, j = ion.index("111100"), ion.index("111000")
    assert V[i, i] == V[j, j] == -15 and np.count_nonzero(V[i]) == np.count_nonzero(V[j]) == 1
    box = [ion.index(w) for w in ("110001", "101010", "011100")]
    assert V[np.ix_(box, box)].tolist() == [[-6, 3, -6], [3, -9, 3], [-6, 3, -6]]
    assert ion.occupation_ladders(6)[3][j, i] == -1
    assert ion.parentage() == {-15: F(1, 3), -6: F(5, 12), 0: F(1, 4)}


def test_normalized_coefficients_are_the_eigenvectors():
    box = [ion.index(w) for w in ("110001", "101010", "011100")]
    M, table = ion.p_repulsion()[np.ix_(box, box)].tolist(), ion.normalized_expansions()
    assert table["4S"] == ([1, -2, 1], [1, -1, 1]) and table["2D"] == ([1, 4, 1], [1, 2, 1])
    for term, value in (("4S", -15), ("2D", -6), ("2P", 0)):
        v = table[term][1]
        assert [sum(m * x for m, x in zip(row, v)) for row in M] == [value * x for x in v]


def test_angular_strengths():
    pytest.importorskip("sympy")
    from sympy.physics.wigner import wigner_3j
    for (m, q), v in ion._C2.items():
        x = 15 * (-1) ** m * float(wigner_3j(1, 2, 1, 0, 0, 0) * wigner_3j(1, 2, 1, -m, m - q, q))
        assert abs(x * abs(x) - v) < 1e-12


def test_first_rung_is_fractions(monkeypatch):
    S = ion.hydrogenic_slater
    assert ion.pascal_f0() == S(0, "pp", "pp") == F(93, 512) and S(2, "pp", "pp") == F(45, 512)
    assert S(0, "ss", "pp") == F(83, 512) and S(1, "sp", "sp") == F(45, 512) and S(0, "ss", "ss") == F(77, 512)
    assert ion.shell_repulsion(4) == F(1212, 512) and ion.shell_repulsion(3) == F(782, 512)
    eta, whole = ion.shell_model(4)
    assert eta == F(283, 64)
    first = float(ion.shell_model(3, eta)[1] - whole)
    assert abs(first - 0.475006) < 1e-6
    pytest.importorskip("sympy")
    monkeypatch.syspath_prepend(str(ROOT / "python" / "scripts"))
    lim = load("np3_limit")                                      # 另一支程式的徑向積分
    s, p = (2, 0), (2, 1)
    for k, q, v in ((0, (p, p, p, p), 93), (2, (p, p, p, p), 45), (0, (s, p, s, p), 83), (1, (s, s, p, p), 45), (0, (s, s, s, s), 77)):
        assert abs(lim.slater(k, *q) - v / 512) < 1e-12


def test_oxygen_total_energies():
    assert abs(ion.self_consistent(8, 4)[0] + 74.8094) < 1e-4 and abs(ion.self_consistent(8, 3)[0] + 74.3726) < 1e-4
    r = ion.radial(8, 4)
    assert abs(ion.energy_from_counts(r, 4) - ion.self_consistent(8, 4)[0]) < 1e-9
    for k, size in ((4, 45), (3, 120)):
        e, n = ion.energy_from_matrices(r, k)
        assert n == size and abs(e - ion.energy_from_counts(r, k)) < 1e-11


def test_ladders_and_text():
    run = load("ionization")
    steps = run.oxygen_ladder()
    assert abs(sum(steps.values()) / ion.NIST_IE["O"] - 1) < 0.002
    total, shown = 0, []
    for v in steps.values():
        total += v
        shown.append(f"{total:.3f}")
    for name in ("THEORY.md", "THEORY.en.md"):                   # 文件裡的數字和程式一致
        text = (ROOT / name).read_text(encoding="utf-8")
        for number in shown + [f"{ion.rydberg_ev():.5f}", f"{ion.hydrogen_budget()['合計']:.6f}", "0.843751"]:
            assert number in text, (name, number)


def test_tunnel_picture_is_current():
    m = load("make_tunnel")
    for lang in ("zh", "en"):
        assert (ROOT / "docs" / "pictures" / f"7_tunnel_{lang}.svg").read_text(encoding="utf-8") == m.draw(lang)
