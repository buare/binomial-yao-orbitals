**中文** | [English](README.en.md)

# 從二項式的各級展開到高斯函數，再到週期表中電子的表示

**From binomial expansion to Gaussian functions to the electrons of the periodic table**

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25718361-blue)](https://doi.org/10.5281/zenodo.25718361)

作者：Chi-Tsung Chen（buare）

把 (x+y)ⁿ 展開而不合併，每一條路徑是一串 0 與 1：1 是電子，0 是空位。n = 2、6、10、14 時，正好是 s、p、d、f 殼層。這就是量子力學的佔據數表象。由此出發，用十條規則整理出電子互斥能、光譜項、基態與週期表，並把計算畫成圖。

本文借用易經的畫法，把 1 畫成陽爻、0 畫成陰爻。傳統的卦有六爻，正好是 p 殼層；2、10、14 爻是延伸。只用排列的形式，不涉及卦辭與占卜，見[目的](PURPOSE.md#關於卦爻)。

**完整推導見 [`THEORY.md`](THEORY.md)。** English: [theory](THEORY.en.md), [purpose](PURPOSE.en.md).

## 動手玩 Try it

**電子格子 Electron Cells**：點格子放電子，畫面立刻畫出能撞到哪些卦、能階在哪裡。
Click a cell to place an electron, and see at once which hexagrams it can reach and where the energy levels are.

[![電子格子 Electron Cells](docs/pictures/app.png)](docs/index.html)

| | 中文 | English |
| --- | --- | --- |
| 1 | [下載 ZIP](https://github.com/buare/binomial-yao-orbitals/archive/refs/heads/main.zip) 並解壓縮 | [Download the ZIP](https://github.com/buare/binomial-yao-orbitals/archive/refs/heads/main.zip) and unpack it |
| 2 | 打開 `docs` 資料夾，點兩下 `index.html` | Open the `docs` folder and double-click `index.html` |
| 3 | 在瀏覽器裡玩，可切換中文、英文或對照 | Play in the browser, in Chinese, English or both |

不用安裝，不用連網，電腦和手機都能用。MIT 授權，歡迎拿去教學、修改和分享。
No installation and no internet needed; it works on computers and phones. MIT license: teach with it, change it and share it.

## 三個主要簡化

1. **係數不用查表。** 電子互斥的 120 個整數，全部由二項式係數以一條公式算出。
2. **上下卦之間，每一階只要一次乘法。** 能量 = s(下卦) + s(上卦) + w(下卦) × w(上卦)。f 殼層原本有 16,384 個卦，只需列 128 個半卦。這種上下分開的作法有前例，見[規則 4](THEORY.md#規則-4每個半卦只留兩個數)。
3. **118 個元素只用 32 種卦。** 也就是長式週期表的 32 欄。依序填入的 83 個元素，由一個卦讀出的基態與實測逐一相符；19 個排布例外中只有 1 個相符。
   這是**一致性檢查，不是預測**：填入次序（規則 9）與洪德規則（規則 8）都是輸入，實測基態也是輸入。檢查的是「一個卦 + 兩條已知規則」能不能重現教科書結果，而不是推導出新事實。

![以爻卦表示的週期表](docs/periodic_table.svg)

## 把算法變成圖

卦是電子的站位，箭頭是兩個電子的碰撞。圖把矩陣畫出來，幫助理解；能階仍要解方程才得到。

![氮的三個卦與三個能階](docs/pictures/3_nitrogen_zh.png)

![氫分子的四種站位與化學鍵](docs/pictures/4_bond_zh.png)

前五張圖見 [規則 10](THEORY.md#規則-10把矩陣畫成圖)；第六張畫相對論怎樣扭曲 (x+y)⁶，見 [THEORY](THEORY.md)。

想看從展開式一步一步算到實驗值，見[綜合例題：氫與氧的游離能](THEORY.md#綜合例題氫與氧的游離能從兩邊打通隧道)。

## 內容

| 位置 | 說明 |
| --- | --- |
| [`THEORY.md`](THEORY.md)、[English](THEORY.en.md) | 十條規則的推導、例子與界線 |
| [`PURPOSE.md`](PURPOSE.md)、[English](PURPOSE.en.md) | 目的、動機、人與 AI 的分工 |
| [`lean/`](lean) | 數學部分的 Lean 4 證明，不需要 Mathlib |
| [`docs/pictures/`](docs/pictures) | 七張圖，中文與英文各一套 |
| [`docs/index.html`](docs/index.html) | 互動網頁「電子格子」，下載後可離線使用 |
| [`python/`](python) | 套件 `yao-orbitals` 與測試 |
| [`data/periodic_table.csv`](data/periodic_table.csv) | 118 個元素的卦、推出的基態與實測基態 |
| [`data/np3_ions.csv`](data/np3_ions.csv) | 19 個 p³ 原子與離子的實測能階 |
| [`data/oxygen_correlation.csv`](data/oxygen_correlation.csv) | 氧與氧離子的電子關聯計算，供綜合例題使用 |
| [`CHANGELOG.md`](CHANGELOG.md) | 各版更新說明 |

## 使用

```bash
# Python 3.10 以上
cd python
pip install -e ".[test]"
pytest
yao Fe          # 顯示鐵的卦、推出的基態與同卦元素

# Lean：先安裝 elan
cd ../lean
lake build
```

```python
from yao_orbitals import code, coefficients, energy, p_term_energy, terms

code(7)                        # '2p 111000'
coefficients(1, 2)[0]          # [1, -2, 1]，由二項式係數算出
energy((1, 1, 0, 1, 0, 0))     # (-6,)
terms(1, 3)                    # [('4S', 1), ('2D', 1), ('2P', 1)]
p_term_energy(3, L=2, S=0.5)   # -6.0

# 以二項式係數代替高斯函數解氦（需要 numpy、scipy）
from yao_orbitals.atoms import SINGLET, helium
helium(SINGLET, h=0.005)[-1]   # 約 -2.9033 Hartree，精確值 -2.9037
```

## 資料來源

- 基態與電子排布：W. C. Martin，Review of Particle Physics 1998，[Electronic structure of the elements](https://ccwww.kek.jp/pdg/1998/elecstrpp.pdf)
- 能階：[NIST Atomic Spectra Database](https://physics.nist.gov/asd)
- 103 號以後的排布：Python 套件 [mendeleev](https://pypi.org/project/mendeleev/) 1.4.0；鐽（6d⁸7s²）與錀（6d⁹7s²）改依 B. G. C. Lackenby 等人 [arXiv:1910.01414](https://arxiv.org/abs/1910.01414) 與 M. Y. Kaygorodov 等人 [arXiv:2202.08304](https://arxiv.org/abs/2202.08304) 的計算，尚無實測
- 卦依陰陽爻數分組：朱熹《周易本義》[〈卦變圖〉](https://zh.wikisource.org/wiki/%E5%91%A8%E6%98%93%E6%9C%AC%E7%BE%A9_(%E5%9B%9B%E5%BA%AB%E5%85%A8%E6%9B%B8%E6%9C%AC)/%E5%BA%8F)
- 清代以卦爻研究組合：A. Bréard，[Divination with Hexagrams as Combinatorial Practice](https://doi.org/10.3726/ZhouyiStudies11_171)，*Zhouyi Studies* 1 (2024) 171–189
- 賈憲三角：[莊國彰，〈賈憲三角及其應用〉](https://mathseed.ntue.edu.tw/resoures/96/970122-25-11.pdf)
- 斯萊特行列式與對角和規則：J. C. Slater，[The Theory of Complex Spectra](https://doi.org/10.1103/PhysRev.34.1293)，*Phys. Rev.* **34**, 1293 (1929)
- 以生成函數推導光譜項：R. F. Curl Jr.、J. E. Kilpatrick，[Atomic Term Symbols by Group Theory](https://pubs.aip.org/aapt/ajp/article-abstract/28/4/357/1036679/Atomic-Term-Symbols-by-Group-Theory)，*Am. J. Phys.* **28**, 357 (1960)；K. E. Hyde，*J. Chem. Educ.* **52**, 87 (1975)
- 以不變量與二項式表示 3j 係數：B. L. van der Waerden，*Die gruppentheoretische Methode in der Quantenmechanik*（1932）；D. Ritchie（[2011](https://tel.archives-ouvertes.fr/tel-00587962)）；R. W. Donley Jr.、W. G. Kim，[arXiv:1707.03022](https://arxiv.org/abs/1707.03022)；整理見 [arXiv:2011.05184](https://arxiv.org/abs/2011.05184)
- 以卦比對元素週期表的先例：雷元星，[〈伏羲的元素周期律〉](https://blog.sina.com.cn/s/blog_4a47c67301000525.html)（2006），比對的是電子層的數目，作法與本專案不同
- 對角和規則的教學說明：[MIT 5.73 講義](https://ocw.mit.edu/courses/5-73-quantum-mechanics-i-fall-2018/1a8c595d7c95840fda2a6f9744bd972a_MIT5_73F18_Lec35.pdf)
- 氦的精確能量：[arXiv:1810.11288](https://arxiv.org/abs/1810.11288)
- 離散諧振子與氫原子模型：[arXiv:quant-ph/0401087](https://arxiv.org/abs/quant-ph/0401087)
- pⁿ、fⁿ 能階公式：[arXiv:2505.03107](https://arxiv.org/abs/2505.03107)

## 界線

物理內容與標準量子力學相同，不宣稱首創。能量的大小（F₂、F₄、F₆）與填入次序是輸入，不是結果。不含可調參數的比值可以直接和實測比較，例如 p³ 的 2 : 3（0.667），氮的實測只有 0.500；原因與離子的檢驗見 [THEORY](THEORY.md#2--3-為什麼會變成接近-1--2)。

## 引用與授權

> Chen, C.-T. (2026). 從二項式的各級展開到高斯函數，再到週期表中電子的表示 [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25718361

這個 DOI 永遠指向 Zenodo 上的最新版；0.3.0 版是 [10.5281/zenodo.25718362](https://doi.org/10.5281/zenodo.25718362)。0.1.0 版在另一筆紀錄 [10.5281/zenodo.25677316](https://doi.org/10.5281/zenodo.25677316)，不再更新；0.3.0 壓縮檔內寫的舊 DOI 指向那一筆。機器可讀的格式見 [`CITATION.cff`](CITATION.cff)。程式與文件採 MIT 授權。
