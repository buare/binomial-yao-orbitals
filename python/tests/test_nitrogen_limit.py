import importlib.util
from fractions import Fraction
from pathlib import Path

_p = Path(__file__).parents[1] / "scripts" / "nitrogen_limit.py"
_s = importlib.util.spec_from_file_location("nitrogen_limit", _p)
nl = importlib.util.module_from_spec(_s)
_s.loader.exec_module(nl)


def test_single_configuration_is_rule_7():
    assert nl.ratios()[0] == Fraction(2, 3)


def test_ratio_with_2p5():
    assert abs(nl.ratios()[1] - 0.4933) < 5e-5


def test_against_friesecke_goddard():
    """arXiv:0807.0628 的 Z = 7 能量：4S -49.1503、2D -48.9288、2P -48.8195，混合係數 0.1324。"""
    D, _, P, c = nl.levels()
    assert abs(7 * float(D) - (49.1503 - 48.9288)) < 1.5e-4
    assert abs(7 * P - (49.1503 - 48.8195)) < 1.5e-4
    assert abs(c - 0.1324) < 5e-5
