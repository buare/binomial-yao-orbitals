import importlib.util
import sys
from fractions import Fraction as F
from pathlib import Path
from statistics import mean

import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("scipy")

from yao_orbitals import ELEMENTS                                                   # noqa: E402
from yao_orbitals import first_ionization as fi                                     # noqa: E402
from yao_orbitals import products                                                   # noqa: E402

ROOT = Path(__file__).parents[2]
SCRIPTS = ROOT / "python" / "scripts"
THEORY = [(ROOT / name).read_text(encoding="utf-8") for name in ("THEORY.md", "THEORY.en.md")]
S = {e["symbol"]: e["Z"] for e in ELEMENTS}


def load(name):
    sys.path.insert(0, str(SCRIPTS))
    try:
        spec = importlib.util.spec_from_file_location(name, SCRIPTS / f"{name}.py")
        m = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(m)
        return m
    finally:
        sys.path.remove(str(SCRIPTS))


def signed(x):
    return "0" if round(x) == 0 else f"{x:+.0f}%".replace("-", "−")


def test_cloud_fractions():
    c = fi.cloud(2)
    assert [512 * c[k] for k in ("ss", "sp", "pp", "score")] == [77, F(151, 2), 93, F(9, 5)]
    assert fi.cloud(1)["ss"] == F(5, 8)
    # 任何 n：有效電荷 1 時 <1/r> = 1/n²，互斥不會超過它
    assert all(0 < fi.cloud(n)["ss"] < F(1, n * n) for n in range(1, 8))
    from yao_orbitals.ionization import hydrogenic_slater as slater
    assert c["ss"] == slater(0, "ss", "ss") and c["pp"] == slater(0, "pp", "pp")


def test_simple_rule_agrees_with_the_oxygen_example():
    from yao_orbitals.ionization import shell_model
    eta, whole = shell_model(4)
    assert abs(fi.simple(8) - float(shell_model(3, eta)[1] - whole) * fi.HARTREE) < 1e-9
    assert [round(fi.simple(Z), 2) for Z in range(5, 11)] == [10.10, 12.98, 15.90, 12.93, 15.45, 18.05]
    for n, s in enumerate(("Li", "Na", "K", "Rb", "Cs", "Fr"), 2):
        assert abs(fi.simple(S[s]) - fi.RY / n ** 2) < 1e-9


def test_energy_ratios():
    assert fi.p_ratio(1) == 1 and fi.p_ratio(2) == F(3257, 2048) and fi.p_ratio(4) == F(103081, 65536)
    assert [round(float(fi.p_ratio(k)), 3) for k in range(1, 7)] == [1, 1.590, 2.202, 1.573, 2.095, 2.631]
    assert round(fi.estimate(S["S"]), 2) == 9.51 and round(fi.estimate(S["Fe"]), 2) == 8.21


def test_spin_orbit():
    assert abs(fi.spin_orbit_shift(1, 0.1, 0.5) + 0.5) < 1e-12           # 一顆電子：最低能階降低 ζ
    assert fi.spin_orbit_shift(6, 0.1, 0.5) == 0
    for k in range(2, 6):                                                # 很小時：洪德基態 J 的一階值
        z = 1e-5
        first = {2: -1.0, 3: 0.0, 4: -0.5, 5: -0.5}[k]
        assert abs(fi.spin_orbit_shift(k, 1.0, z) / z - first) < 1e-3


def test_four_corrections():
    script = load("first_ionization")
    sd, leak = script.refit()
    assert abs(sd - fi.SD_SCORE) < 1e-3 and abs(leak - fi.F_LEAK) < 1e-4
    size = lambda f, zs: round(mean(abs(fi.error(f(Z), Z)) for Z in zs), 1)
    p_row = lambda p: [Z for Z in fi.measured() if fi.period(Z) == p and ELEMENTS[Z - 1]["l"] == 1]
    d_row = lambda p: [Z for Z in fi.measured() if fi.period(Z) == p and ELEMENTS[Z - 1]["l"] == 2 and Z != 103]
    point = lambda Z: fi.corrected(Z, spin_orbit=False)
    assert [size(fi.estimate, p_row(p)) for p in range(2, 7)] == [8.4, 9.6, 13.6, 24.7, 35.1]
    assert [size(point, p_row(p)) for p in range(2, 7)] == [7.4, 8.5, 7.2, 8.5, 20.4]
    assert [size(fi.corrected, p_row(p)) for p in (5, 6)] == [6.7, 9.6]
    no_score = lambda Z: fi.corrected(Z, sd=0, f_leak=0)
    assert [size(no_score, d_row(p)) for p in (4, 5, 6)] == [7.7, 9.9, 14.3]
    assert [size(fi.corrected, d_row(p)) for p in (4, 5, 6)] == [5.4, 7.2, 6.3]
    assert [size(fi.estimate, r) for r in (range(57, 71), range(89, 103))] == [6.1, 5.9]
    assert [size(fi.corrected, r) for r in (range(57, 71), range(89, 103))] == [0.7, 2.4]


def test_table_is_current_and_matches_the_text(tmp_path):
    script = load("first_ionization")
    table = script.rows()
    script.write(table, tmp_path / "t.csv")
    assert (tmp_path / "t.csv").read_bytes().replace(b"\r\n", b"\n") == (ROOT / "data" / "first_ionization.csv").read_bytes().replace(b"\r\n", b"\n")
    known = [r for r in table if r["outcome"]]
    free = [r for r in known if r["outcome"] != "ruler"]
    assert (len(known), len(free)) == (103, 90)
    size = lambda rs, key: round(mean(abs(r[key]) for r in rs), 1)
    assert (size(known, "estimate_error_pct"), size(free, "estimate_error_pct"), size(free, "corrected_error_pct")) == (11.1, 11.8, 5.9)
    fitted = {Z for r in fi.FITTED_ON.values() for Z in r}
    rest = [r for r in free if r["Z"] not in fitted]
    assert (len(rest), size(rest, "estimate_error_pct"), size(rest, "corrected_error_pct")) == (67, 13.7, 7.1)
    bands = [[sum(fi.band(r[k]) == i for r in free) for i in range(6)] for k in ("estimate_error_pct", "corrected_error_pct")]
    assert bands == [[30, 26, 9, 19, 4, 2], [50, 22, 9, 9, 0, 0]]
    good = [r for r in free if abs(r["estimate_error_pct"]) <= 5]
    assert sum(max(abs(r[k]) for k in ("cloud_pct", "relativity_pct", "avoidance_pct")) >= 8 for r in good) == 28
    for text in THEORY:
        for name in ("rescued", "partly rescued", "no change", "worse", "already within 5%"):    # 結果表的元素名單
            symbols = [r["symbol"] for r in known if r["outcome"] == name]
            assert f"| {len(symbols)} | {' '.join(symbols)} |" in text
        off = [r for r in free if abs(r["corrected_error_pct"]) > 10]
        assert len(off) == 18
        for r in off:                                                                            # 剩下的誤差那張表
            cells = " | ".join(signed(r[k]) for k in ("corrected_error_pct", "corrected_cloud_pct", "relativity_pct", "avoidance_pct"))
            assert f"| {r['symbol']} | {cells} |" in text, r["symbol"]


def test_products_of_polynomials():
    assert [round(products.interval_ratio(k), 3) for k in (2, 3, 4)] == [1.078, 0.493, 1.149]
    assert [round(products.interval_ratio(k, False), 6) for k in (2, 3, 4)] == [1.5, 0.666667, 1.5]
    gap, K2, x = products.mix(4, 0, 0, 0)
    assert (round(float(gap), 1), K2, round(x, 2)) == (174.4, 675, -3.79)
    assert [round(products.simple_with_products(Z), 2) for Z in range(4, 11)] == [6.89, 9.79, 12.65, 15.58, 12.93, 15.45, 18.05]


def test_products_agree_with_the_full_matrix():
    """2×2 的手算，和第二排、第三排全部狀態一起對角化的結果相同；第三排的 p³ 與 np3_limit 相同。"""
    third = load("third_shell_products")
    assert [round(third.interval_ratio(k), 4) for k in (4, 5)] == [1.3377, 0.5952]
    e, _ = third.terms(third.setup(2, (0, 1)), 6, 0, third.P2)           # 1s² 之外六顆電子：氧
    a, b, c = (e[t] for t in third.P2)
    assert abs((c - b) / (b - a) - products.interval_ratio(4)) < 1e-9


def test_symmetry_ratios():
    script = load("symmetry_ratios")
    for name, (exact, seen) in script.ratios().items():
        row = f"{exact:.3f} | {seen:.3f} | {signed(100 * (exact / seen - 1))} |"
        assert all(row in t for t in THEORY), name
    assert [round(script.leftover(r)[0], 2) for r in range(2, 7)] == [0.48, 0.26, 0.14, 0.12, 0.53]
    assert [round(script.leftover(r, False)[0], 2) for r in range(2, 7)] == [2.03, 1.16, 0.86, 0.47, 0.50]


def test_hartree_fock_limits():
    """總能量與文獻的 Hartree–Fock 極限相差在 0.0001 Hartree 以內。"""
    hf = load("atom_hartree_fock")
    for Z, shells, limit in ((2, {(1, 0): 2}, -2.861680), (7, {(1, 0): 2, (2, 0): 2, (2, 1): 3}, -54.400934),
                             (8, {(1, 0): 2, (2, 0): 2, (2, 1): 4}, -74.809398), (10, {(1, 0): 2, (2, 0): 2, (2, 1): 6}, -128.547098)):
        a = hf.Atom(Z, 2 * Z, False)
        _, cs, _ = a.scf(shells)
        assert abs(a.energy(shells, cs) + a.shift(shells, cs) - limit) < 1e-4
