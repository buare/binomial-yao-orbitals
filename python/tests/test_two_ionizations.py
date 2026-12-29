"""第一與第二游離能：三把尺、THEORY 第五部最後一節的數字、CSV 與圖都是最新的。"""
import importlib.util
from fractions import Fraction as F
from pathlib import Path

from yao_orbitals import ELEMENTS
from yao_orbitals import first_ionization as fi
from yao_orbitals import two_ionizations as ti

ROOT = Path(__file__).parents[2]
THEORY = [(ROOT / name).read_text(encoding="utf-8") for name in ("THEORY.md", "THEORY.en.md")]
S = {e["symbol"]: e["Z"] for e in ELEMENTS}


def script():
    spec = importlib.util.spec_from_file_location("two_ionizations_script", ROOT / "python" / "scripts" / "two_ionizations.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def signed(x):
    return f"{x:+.0f}".replace("-", "−")


def test_old_ruler_is_the_published_estimate():
    assert all(abs(ti.ionization(Z, 1, "old") - fi.estimate(Z)) < 1e-9 for Z in range(1, 119))


def test_rulers_pass_through_the_measured_heads():
    for ruler in ("true_n", "middle"):
        for s in "Li Na K Rb Cs Fr B Al Ga In Tl".split():
            assert abs(ti.ionization(S[s], 1, ruler) - fi.ie(s)) < 1e-9, (ruler, s)
    assert abs(ti.ionization(S["Ca"], 2) - ti.HIGHER[S["Ca"]]["ie2"]) < 1e-9
    assert abs(ti.ionization(S["Au"], 1) - fi.ie("Au")) < 1e-9
    assert ti.ionization(1, 2) is None and abs(ti.ionization(2, 2) - 4 * fi.RY) < 1e-9      # 氦離子就是氫的四倍


def test_d_shell_repulsion():
    assert ti.D_CLOUD == [F(793, 9216), F(2093, 46080), F(91, 3072)]
    f0, f2, f4 = ti.D_CLOUD
    assert ti.d_repulsion(1) == 0
    assert ti.d_repulsion(10) == 45 * f0 - 70 * f2 / 49 - 630 * f4 / 441                       # 全滿：沒有分組


def test_every_step_removes_an_electron_that_is_there():
    for e in ELEMENTS:
        if e["Z"] in (1, 46):
            continue
        left = {(n, l): k for n, l, k in e["actual"]}
        for kind, n, m, *_ in ti.steps(e["Z"]):
            shell = n, {"1s": 0, "s": 0, "p": 1, "d": 2}[kind]
            now = left.get(shell, 4 * shell[1] + 2)                                            # 沒有列出的內層是滿的
            assert now == m, e["symbol"]
            left[shell] = now - 1


def test_mean_errors_quoted_in_the_text():
    means = [[round(ti.mean_error(i, r), 1) for r in ti.RULERS] for i in (1, 2, 3)]
    assert means == [[11.8, 16.1, 7.2], [50.6, 30.8, 9.0], [102.4, 28.2, 13.5]]
    assert [len(ti.compared(i)) for i in (1, 2, 3)] == [89, 97, 29]
    assert round(sum(abs(fi.error(fi.corrected(Z), Z)) for Z in ti.compared(1)) / 89, 1) == 5.9
    direct = [Z for Z in ti.compared(2) if ti.HIGHER[Z]["kind"] == "measured"]
    assert len(direct) == 56 and round(ti.mean_error(2, "middle", direct)) == 9
    assert [round(ti.ionization(S["S"], 2, r), 1) for r in ti.RULERS] == [39.8, 19.5, 26.2]
    assert (round(ti.SHARE, 3), round(ti.D_STEP, 4), round(ti.F_STEP, 4)) == (0.379, 0.0190, 0.0070)


def test_tables_in_the_text():
    m = script()
    table, shares, far = m.comparison(), m.shares(), m.far()
    for text in THEORY:
        for name, n1, *a in table:                                                             # 三把尺並排
            first, n2, second = a[:3], a[3], a[4:]
            row = f"| {n1} | {' | '.join(f'{x}%' for x in first)} | {n2} | {' | '.join(f'{x}%' for x in second)} |"
            assert row in text.replace("**", ""), name
        assert "| w | " + " | ".join(f"{w:.2f}" for _, w, _ in shares) + " |" in text
        assert " | ".join(f"{e:.1f}%" for *_, e in shares) in text
        part = text[text.index("#### 哪裡還差" if "哪裡還差" in text else "#### Where it is still off"):]
        part = part[:part.index("*Python")]
        lines = [l.split("|") for l in part.split("\n") if l.startswith("|")]
        for i in (1, 2):
            for symbol, e in far[i]:
                assert any(symbol in l[1].split() and signed(e) in l[2] for l in lines), symbol


def test_csv_and_pictures_are_current(tmp_path):
    m = script()
    m.write(m.rows(), tmp_path / "t.csv")
    m.draw(tmp_path)
    clean = lambda p: p.read_bytes().replace(b"\r\n", b"\n")
    assert clean(tmp_path / "t.csv") == clean(ROOT / "data" / "two_ionizations.csv")
    for lang in ("zh", "en"):
        name = f"10_two_ionizations_{lang}.svg"
        assert clean(tmp_path / name) == clean(ROOT / "docs" / "pictures" / name)
