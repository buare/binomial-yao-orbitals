**中文** | [English](README.en.md)

# 從二項式的各級展開到高斯函數，再到週期表中電子的表示

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25718361-blue)](https://doi.org/10.5281/zenodo.25718361)

作者：Chi-Tsung Chen（buare）

把 (x+y)ⁿ 展開而不合併，每一條路徑是一串 0 與 1：**1 是電子，0 是空位。** n = 2、6、10、14 時，正好是 s、p、d、f 殼層，這就是量子力學的佔據數表象。係數歸一化以後，得到能量的比。

本專案借用易經的畫法，把 1 畫成陽爻、0 畫成陰爻。傳統的卦有六爻，正好是 p 殼層；2、10、14 爻是延伸。只用排列的形式，不涉及卦辭與占卜，見[目的](PURPOSE.md#關於卦爻)。

**完整推導見 [`THEORY.md`](THEORY.md)。** 從[導讀](THEORY.md#導讀象理數)開始，一頁就能走完一個例子。

## 閱讀鏈

三個專案是同一條線，可以照順序讀，也可以從任何一篇進來。

1. **[六爻同構](https://buare.github.io/yao-binomial-walsh/)**（[GitHub](https://github.com/buare/yao-binomial-walsh)）<br>語言：六十四卦、(x+y)⁶、Walsh 矩陣，逐項對上
2. **[被遺忘的中國樸素古群論](https://buare.github.io/Group-Theory-in-the-Song-Dynasty/)**（[GitHub](https://github.com/buare/Group-Theory-in-the-Song-Dynasty)）<br>原典：朱熹 1186 年的三十二圖，是一張完整的 64×64 群表
3. **[從二項式到週期表的電子](https://buare.github.io/binomial-yao-orbitals/)**（你在這裡）（[GitHub](https://github.com/buare/binomial-yao-orbitals)）<br>物質：同一套展開，用來讀電子軌域、游離能與週期表

## 算到哪裡

| 問題 | 結果 | 詳見 |
| --- | --- | --- |
| p³ 兩段間隔的比 | 只用整數得 2 : 3（0.667）。磷實測 0.648，氮只有 0.500 | [規則 7](THEORY.md#規則-7p-殼層的能量只看-kls) |
| 氮為什麼不準 | 再乘一個多項式，得 0.493，沒有可調參數；但有一部分是運氣 | [第六部](THEORY.md#第六部多項式相乘) |
| 118 個元素的卦 | 32 種卦。依序填入的 83 個元素與實測基態全部相符，19 個例外只對 1 個 | [規則 9](THEORY.md#規則-9依次序填入得到週期表) |
| 氫與氧的游離能 | 由展開式一步一步加修正，到 13.598 與 13.622 eV；實測 13.598 與 13.618 | [綜合例題](THEORY.md#綜合例題氫與氧的游離能從兩邊打通隧道) |
| 118 個元素的第一游離能 | 有實測的 103 個，初估平均差 11%。四個修正以後，不用來定尺的 90 個由 12% 降到 6% | [第五部](THEORY.md#第五部118-個元素的第一游離能) |
| 再拿走第二顆電子 | 舊的尺平均差 51%。折衷尺多用兩個實測值，第一差 7%、第二差 9%；它是看過結果才想到的，拿沒碰過的第三游離能再考，差 14% | [第二游離能](THEORY.md#再考一次第二游離能) |

![118 個元素第一游離能初估的誤差，修正前與修正後](docs/pictures/9_errors_zh.png)

三件事要一起看：

- 83 個元素的比對是**一致性檢查，不是預測**。填入次序（規則 9）、洪德規則（規則 8）與實測基態都是輸入；檢查的是「一個卦加兩條已知規則」能不能重現教科書結果，不是推導出新事實。
- 游離能的尺由 13 個元素的實測值定出，另外多用八個數；採用哪些修正是看過結果才決定的。
- 修正前誤差在 5% 以內的 30 個，有 28 個其實是兩個以上的誤差互相抵消。

![以爻卦表示的週期表](docs/periodic_table.svg)

## 三個主要簡化

1. **係數不用查表。** 電子互斥的 120 個整數，全部由二項式係數以一條公式算出。
2. **上下卦之間，每一階只要一次乘法。** 能量 = s(下卦) + s(上卦) + w(下卦) × w(上卦)。f 殼層原本有 16,384 個卦，只需列 128 個半卦。這種上下分開的作法有前例，見[規則 4](THEORY.md#規則-4每個半卦只留兩個數)。
3. **118 個元素只用 32 種卦。** 也就是長式週期表的 32 欄。

卦是電子的站位，箭頭是兩個電子的碰撞，圖把矩陣畫出來；能階仍要解方程才得到。見[規則 10](THEORY.md#規則-10把矩陣畫成圖)。

![氮的三個卦與三個能階](docs/pictures/3_nitrogen_zh.png)

## 動手玩

**電子格子**：點格子放電子，畫面立刻畫出能撞到哪些卦、能階在哪裡。

[![電子格子 Electron Cells](docs/pictures/app.png)](https://buare.github.io/binomial-yao-orbitals/pages/electron-cells.html)

**線上直接看，不用下載**（[首頁](https://buare.github.io/binomial-yao-orbitals/)）：

- [總綱領：殊途同歸，絕招同路](https://buare.github.io/binomial-yao-orbitals/pages/orbitals-walsh.html)：從電子軌域、多項式、六十四卦、Walsh 基到矩陣力學，一頁串起全站，每一段連回原來的課文
- [第零課：磷和硫，誰先放手？](https://buare.github.io/binomial-yao-orbitals/pages/lesson-zero.html)：第一次來從這裡開始，看 (x+y)ⁿ 怎麼對上填電子
- [電子格子](https://buare.github.io/binomial-yao-orbitals/pages/electron-cells.html)：中英對照
- [用初等代數估第一游離能](https://buare.github.io/binomial-yao-orbitals/pages/first-ionization.html)：從氫一路算到 118 號
- [118 個元素的第一游離能總表](https://buare.github.io/binomial-yao-orbitals/pages/first-ionization-table.html)
- [118 個元素的第一、第二游離能，每一步都寫清楚](https://buare.github.io/binomial-yao-orbitals/pages/ionization-step-by-step.html)：二項式係數加最小平方，每個數都寫來歷
- [第一、第二游離能：三把尺，三級展開](https://buare.github.io/binomial-yao-orbitals/pages/two-ionizations.html)
- [骨董車加渦輪](https://buare.github.io/binomial-yao-orbitals/pages/retro.html)：不用量子力學能算到哪裡，研究紀錄
- [點一卦，看 64 個係數怎樣加成游離能](https://buare.github.io/binomial-yao-orbitals/pages/walsh-64.html)：沃爾什展開，加上最小平方、多電子和座位緊鬆的修正
- [可以轉的立體易](https://buare.github.io/binomial-yao-orbitals/pages/liti-yi-cube.html)：八卦站在立方體的八個角，對上沃爾什函數表 W(3)
- [卦變圖與電子：七課](https://buare.github.io/binomial-yao-orbitals/pages/hexagram-lessons.html)：朱熹的卦變圖能讀出多少化學，從碳的 15 卦到鑽石和石墨

想離線使用，就下載：

1. [下載 ZIP](https://github.com/buare/binomial-yao-orbitals/archive/refs/heads/main.zip) 並解壓縮。
2. 打開 `docs` 資料夾，點兩下 `index.html`，再點「電子格子」。
3. 在瀏覽器裡玩，可切換中文、英文或對照。

不用安裝，不用連網，電腦和手機都能用。

## 內容

| 位置 | 說明 |
| --- | --- |
| [`THEORY.md`](THEORY.md)、[English](THEORY.en.md) | 十條規則、兩個例題、118 個元素、修正與界線 |
| [`PURPOSE.md`](PURPOSE.md)、[English](PURPOSE.en.md) | 目的、動機、人與 AI 的分工 |
| [`CHANGELOG.md`](CHANGELOG.md) | 各版更新說明 |
| [`docs/index.html`](docs/index.html) | 網站首頁，列出全部網頁，線上或下載後都能用 |
| [`docs/pages/`](docs/pages) | 互動網頁「電子格子」與五頁游離能，後者只有中文 |
| [`docs/pictures/`](docs/pictures) | 十張圖，中文與英文各一套 |
| [`lean/`](lean) | 數學部分的 Lean 4 證明，不需要 Mathlib |
| [`python/`](python) | 套件 `yao-orbitals` 與測試 |
| [`data/periodic_table.csv`](data/periodic_table.csv) | 118 個元素的卦、推出的基態與實測基態 |
| [`data/first_ionization.csv`](data/first_ionization.csv) | 118 個元素第一游離能的初估、修正、實測、誤差與誤差來源 |
| [`data/first_ionization_hf.csv`](data/first_ionization_hf.csv) | 同上，用高斯函數（Hartree–Fock）算出的值 |
| [`data/two_ionizations.csv`](data/two_ionizations.csv) | 118 個元素的第一、第二游離能，三把尺並排 |
| [`data/np3_ions.csv`](data/np3_ions.csv) | 19 個 p³ 原子與離子的實測能階 |
| [`data/oxygen_correlation.csv`](data/oxygen_correlation.csv) | 氧與氧離子的電子關聯計算，供綜合例題使用 |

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

# 第一游離能，eV：沒有實測值的規則、初估、四個修正以後（需要 numpy）
from yao_orbitals.first_ionization import corrected, estimate, simple
[round(f(16), 2) for f in (simple, estimate, corrected)]   # 硫 [9.29, 9.51, 9.99]，實測 10.36

# 以二項式係數代替高斯函數解氦（需要 numpy、scipy）
from yao_orbitals.atoms import SINGLET, helium
helium(SINGLET, h=0.005)[-1]   # 約 -2.9033 Hartree，精確值 -2.9037
```

## 界線

物理內容與標準量子力學相同，不宣稱首創。能量的大小（F₂、F₄、F₆）與填入次序是輸入，不是結果。不含可調參數的比值可以直接和實測比較，例如 p³ 的 2 : 3；原因與離子的檢驗見 [THEORY](THEORY.md#2--3-為什麼會變成接近-1--2)。118 個元素的游離能是初估，要精確仍須用量子力學，見[第七部](THEORY.md#第七部交給量子力學)。

## 資料來源與前人的工作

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
- 屏蔽與有效主量子數：J. C. Slater，[Atomic Shielding Constants](https://doi.org/10.1103/PhysRev.36.57)，*Phys. Rev.* **36**, 57 (1930)
- 多項式相乘，即同一主量子數的組態混合：D. Layzer，*Ann. Phys.* **8**, 271 (1959)；G. Friesecke、B. D. Goddard，[arXiv:0807.0628](https://arxiv.org/abs/0807.0628)
- 第一游離能：NIST ASD；鐨、鍆取自 T. K. Sato 等人，*J. Am. Chem. Soc.* **140**, 14609 (2018)；104 號以後的理論值，出處逐列寫在 [`first_ionization.csv`](data/first_ionization.csv)
- 第二、第三游離能：NIST ASD 的值，取自 Python 套件 [mendeleev](https://github.com/lmmentel/mendeleev) 1.4.0（MIT 授權）內附的表

## 引用與授權

> Chen, C.-T. (2026). 從二項式的各級展開到高斯函數，再到週期表中電子的表示 [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25718361

這個 DOI 永遠指向 Zenodo 上的最新版；0.3.0 版是 [10.5281/zenodo.25718362](https://doi.org/10.5281/zenodo.25718362)。0.1.0 版在另一筆紀錄 [10.5281/zenodo.25677316](https://doi.org/10.5281/zenodo.25677316)，不再更新；0.3.0 壓縮檔內寫的舊 DOI 指向那一筆。

機器可讀的格式見 [`CITATION.cff`](CITATION.cff)。程式與文件採 MIT 授權，歡迎拿去教學、修改和分享。
