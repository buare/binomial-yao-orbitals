import importlib.util
from pathlib import Path

import pytest

S = Path(__file__).parents[1] / "scripts"


def load(name):
    spec = importlib.util.spec_from_file_location(name, S / f"{name}.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def test_limits():
    pytest.importorskip("numpy")
    pytest.importorskip("sympy")
    limit = load("np3_limit")
    assert abs(limit.ratio(2) - load("nitrogen_limit").ratios()[1]) < 1e-9   # 兩種算法一致
    assert abs(limit.ratio(3) - 0.5952) < 5e-5


def test_no_ion_returns_to_two_thirds():
    r = {ion: (shell, fixed) for ion, shell, _, fixed, _ in load("np3_ions").rows()}
    second = [v for shell, v in r.values() if shell == "2p3"]
    assert len(second) == 11 and all(0.50 < v < 0.56 for v in second)
    assert abs(r["N I"][1] - 0.5004) < 1e-4 and abs(r["Fe XII"][1] - 0.6346) < 1e-4


def test_relativity_at_iron(monkeypatch):
    np = pytest.importorskip("numpy")
    pytest.importorskip("scipy")
    pytest.importorskip("sympy")
    monkeypatch.syspath_prepend(str(S))
    rel = load("np3_relativity")
    lv = np.array(rel.levels(26))
    observed = np.array([138620, 176130, 260270, 323340])                    # NIST，cm^-1
    assert abs((lv[1:] - lv[0]) * rel.CM / observed - 1).max() < 0.02
    assert abs(rel.shift(26) - 0.0561) < 1e-3


def test_where_the_relativistic_effect_comes_from(monkeypatch):
    pytest.importorskip("numpy")
    pytest.importorskip("scipy")
    pytest.importorskip("sympy")
    monkeypatch.syspath_prepend(str(S))
    m = load("np3_magnetic")
    one, two = m.one_configuration(26)
    term, total = m.split(26)
    assert abs(one) < 0.002 and 0.040 < two < 0.043                          # 同一組態內，單電子修正幾乎抵消
    assert 0.015 < term < 0.018 and 0.040 < total < 0.043
