# 從二項式的各級展開到高斯函數，再到週期表中電子的表示

**From binomial expansion to Gaussian functions to the electrons of the periodic table**

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25677315-blue)](https://doi.org/10.5281/zenodo.25677315)

作者：Chi-Tsung Chen（buare）

(x+y)ⁿ 的每一條展開路徑，是一個 n 爻卦，也是電子填入殼層的一種方式。n = 2、6、10、14 時，正好是 s、p、d、f 殼層。

![以爻卦表示的週期表](docs/periodic_table.svg)

## 內容

| 位置 | 說明 |
| --- | --- |
| [`PURPOSE.md`](PURPOSE.md) | 目的、動機、人與 AI 的分工 |
| [`AXIOMS.md`](AXIOMS.md) | 公理，以及 Lean 已證明和尚未證明的部分 |
| [`RESULTS.md`](RESULTS.md) | 計算結果，含失敗與修正 |
| [`lean/`](lean) | Lean 4 證明，不需要 Mathlib |
| [`python/`](python) | 套件 `yao-orbitals`、測試與繪圖程式 |
| [`docs/index.html`](docs/index.html) | 互動週期表，可直接用瀏覽器開啟 |
| [`data/periodic_table.csv`](data/periodic_table.csv) | 118 個元素的卦、推出的基態與實測基態 |
| [`analysis/`](analysis) | 研究過程的完整計算紀錄與輸出 |

## 使用

```bash
# Python 3.10 以上
cd python
pip install -e ".[test]"
pytest
yao Fe          # 顯示鐵的卦、推出的基態與同卦元素
python scripts/make_table.py       # 重新產生週期表圖與 CSV
python scripts/gaussian_report.py  # 二項式到高斯的收斂表

# Lean：先安裝 elan
cd ../lean
lake build
```

```python
from yao_orbitals import code, hexagram_energy, terms

code(7)                                  # '2p 111000'，泰
hexagram_energy((1, 1, 1, 0, 0, 0))      # -15
terms(1, 3)                              # [('4S', 1), ('2D', 1), ('2P', 1)]
```

## 一條公式

> 能量 = −5 ×（同卦內陽爻對數）+ w(下卦) × w(上卦)，每爻權重為 1、−2、1

它給出 p 殼層每一卦的電子互斥能，單位是 F₂。對全部 64 卦的證明見 `lean/YaoOrbitals/Energy.lean`。

## 界線

- 卦決定元素的族，以及依序填入元素的基態。它不決定主量子數，也不決定何時換殼層。
- 能量單位 F₂、F₄、F₆ 要由實驗或徑向方程決定。
- 物理內容不是新的；新的是統一的寫法與形式化證明。這不是「由易經推出量子力學」。

## 資料來源

- 基態與電子排布：W. C. Martin，Review of Particle Physics 1998，[Electronic structure of the elements](https://ccwww.kek.jp/pdg/1998/elecstrpp.pdf)
- 能階：[NIST Atomic Spectra Database](https://physics.nist.gov/asd)
- 游離能與 103 號以後的排布：Python 套件 [mendeleev](https://pypi.org/project/mendeleev/) 1.4.0
- 對角和規則：[MIT 5.73 講義](https://ocw.mit.edu/courses/5-73-quantum-mechanics-i-fall-2018/1a8c595d7c95840fda2a6f9744bd972a_MIT5_73F18_Lec35.pdf)
- pⁿ、fⁿ 能階公式：[arXiv:2505.03107](https://arxiv.org/abs/2505.03107)

## 引用與授權

> Chen, C.-T. (2026). 從二項式的各級展開到高斯函數，再到週期表中電子的表示 (Version 0.1.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25677316

上面的 DOI 指 0.1.0 版；[10.5281/zenodo.25677315](https://doi.org/10.5281/zenodo.25677315) 永遠指向最新版。機器可讀的格式見 [`CITATION.cff`](CITATION.cff)。程式與文件採 MIT 授權。
