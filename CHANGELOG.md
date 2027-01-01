# 更新說明 Changelog

## 未發行 Unreleased

- 規則 6 補上界線：同一種光譜項出現兩次以上時（例如 d³ 的兩個 ²D），對角和只給出能量總和。附獨立核對程式 `check_ls_traces.py`。
- 更正氫原子三個函數的能量為 −0.49698；游離能、錯卦能譜與高斯極限的說法加上適用條件。
- `energy` 現在接受字串並檢查每一爻是 0 或 1；先前字串 "0" 會被當成陽爻。`code` 拒絕 1 到 118 以外的原子序。`q_binomial_shape` 在 m 很大時不再溢位。
- 規則 3 與規則 6 補上前人出處（van der Waerden、Ritchie、Donley 與 Kim；Curl 與 Kilpatrick、Hyde）。
- 新增綜合例題「氫與氧的游離能」（附錄之前）：從展開式與升降算符兩邊各算一次，在同一個矩陣會合，再代入常數與修正，和 NIST 實測比對。附 `ionization.py`、`oxygen_correlation.py`、隧道圖與測試。
- 鐽與錀的排布由 6d⁹7s¹、6d¹⁰7s¹ 改為 6d⁸7s²、6d⁹7s²，依較新的理論計算，兩者都還沒有實測。它們因此不再是排布例外；與 1–102 號實測基態的比對（83 個依序、19 個例外）不受影響。
- 說明文件全部重整，中英逐節對齊。THEORY 分成導讀、七個部分與附錄，照「象 → 理 → 數 → 偏差 → 修正 → 量子力學」排列；規則 1 到 10 的編號、內容與標題不變。README 先列結果與界線；英文版補上用法與完整出處。PURPOSE 補上「象、理、數」與「第一步是翻譯」。
- 新增 118 個元素的第一游離能（THEORY 第五部）：由展開式的係數得到一條簡單規則，再定尺、列出全部誤差，推導四個修正。有實測的 103 個平均差 11.1%；不用來定尺的 90 個，修正以後由 11.8% 降到 5.9%。附 `first_ionization.csv`、`first_ionization_hf.csv`、兩張圖、程式與測試。
- 新增多項式相乘（THEORY 第六部）：(x+y)²(x+y)⁶ 使碳、氮、氧的能階間隔比由差三成變成差 4% 以內；第三排的中性原子則愈救愈差，兩者都列出。
- 新增誤差來源與群論、不變量的適用範圍（THEORY 第七部）。
- 新增第二游離能與折衷尺（THEORY 第五部最後一節）：舊尺算第二游離能平均差 51%。把尺寫成一條直線，斜率取在 1/n 與 1/n\* 之間，第一差 7%、第二差 9%。折衷尺多用金與鈣兩個實測值，而且是看過結果才想到的；拿第三游離能再考，差 14%。舊尺與四個修正不變，`estimate` 與 `corrected` 的結果相同。附 `two_ionizations.py`、`two_ionizations.csv`、一張圖與測試。
- 網頁可以在 GitHub Pages 線上直接看，不用下載：電子格子之外，新增游離能的四頁中文網頁（`docs/pages/`）。網站首頁改為目錄，「電子格子」由 `docs/index.html` 移到 `docs/pages/electron-cells.html`。
- 新增網頁「118 個元素的第一、第二游離能，每一步都寫清楚」（`docs/pages/ionization-step-by-step.html`，只有中文）：25 個全表共用的數由最小平方定出。可比的 201 個數有 199 個在 10% 以內；鉭與釙的第二游離能沒過，兩者的對照值都是推估。逐一蓋住元素再猜，198 個過 190 個。
- 新增六課課文「卦變圖與電子」（`docs/pages/hexagram-lessons.html` 與 `hexagram-1` 到 `hexagram-6`，只有中文）：碳、氮的能階，卦變圖的對稱，疊圖數單身，主幹樹和週期表，分子的形狀。各課分開列出哪些是圖裡有的、哪些要加規則、哪些靠實測；這種讀法有沒有前人，還沒有查清楚。
- 「卦變圖與電子」加上第七課「碳的三種接法」（`docs/pages/hexagram-7-carbon-bonds.html`，只有中文）：乙烷、乙烯、乙炔、鑽石、石墨與苯。鍵長、層距用實測；彎鍵、苯與石墨的算法都有前人，頁中列出。
- 新增「第零課：磷和硫，誰先放手？」（`docs/pages/lesson-zero.html`，只有中文）：把 (x+y)ⁿ 的 x、y、n、指數與係數逐項對上填電子，分開列出展開式不知道的事（填入次序、洪德規則、例外、能量大小），再逐步手算磷與硫的第一游離能。這一頁用 x 記電子，THEORY 用 y。
- 「卦變圖與電子」七課開頭各加一個小框「先和展開式對一對」，寫明這一課用到哪一條展開式、對到什麼，以及展開式不知道什麼。第零課折線圖的數字移開，不再碰到線。
- 新增網頁「點一卦，看 64 個係數怎樣加成游離能」（`docs/pages/walsh-64.html`，只有中文）：把六十四卦上的游離能寫成沃爾什函數的和，逐步列出最小平方、多電子與座位緊鬆的修正。逐一蓋住再猜，122 個能量都在 10% 以內，平均 1.5%；釙的第二游離能是推估值，沒有放入，砷與硒的次序算反。
- 新增網頁「可以轉的立體易」（`docs/pages/liti-yi-cube.html`，只有中文）：八卦站在立方體的八個角，和沃爾什函數表 W(3) 逐格對照，並標出第 2 到第 6 排的游離能。
- 新增總綱領「殊途同歸，絕招同路」（`docs/pages/orbitals-walsh.html`，只有中文），由作者與 ChatGPT 完成：把佔位圖、帶標記的多項式、卦、Walsh 函數與矩陣、費米子算符接成可逆的一圈，每一段連回原來的課文。頁中寫明這是表示之間的對應，能量與哈密頓量仍要由物理給定；也說明屯、解的正負號為何和第一課相反。
- Rule 6 now states its limit: when a term occurs more than once, such as the two ²D of d³, the diagonal sum gives only the total. An independent check is in `check_ls_traces.py`.
- The hydrogen energy with three functions is corrected to −0.49698. Conditions are added to the statements on ionization energies, complementary spectra and the Gaussian limit.
- `energy` accepts strings and checks that every line is 0 or 1; the string "0" used to count as a yang line. `code` rejects atomic numbers outside 1 to 118. `q_binomial_shape` no longer overflows for large m.
- Rules 3 and 6 now credit earlier work (van der Waerden, Ritchie, Donley and Kim; Curl and Kilpatrick, Hyde).
- New worked example, "The ionization energies of hydrogen and oxygen", placed before the appendix. The answer is computed from the expansion and from ladder operators, the two meet at one matrix, and constants and corrections lead on to the NIST values. Includes `ionization.py`, `oxygen_correlation.py`, the tunnel picture and tests.
- Darmstadtium and roentgenium change from 6d⁹7s¹ and 6d¹⁰7s¹ to 6d⁸7s² and 6d⁹7s², following newer calculations. Neither has been measured. They are no longer marked as exceptions; the comparison with observed ground states of elements 1–102 (83 regular, 19 exceptions) is unchanged.
- All documents are reorganized, and the Chinese and English versions now match section by section. THEORY has a guide, seven parts and an appendix, in the order image, principle, number, deviation, correction, quantum mechanics; Rules 1 to 10 keep their numbers, content and headings. README opens with results and limits, and its English version gains the usage section and the full list of sources. PURPOSE gains "Image, principle, number" and the statement that the first step is translation.
- New: first ionization energies of 118 elements (THEORY, Part 5). The coefficients of the expansion give a simple rule; rulers are then fixed, every error is listed, and four corrections are derived. The mean error is 11.1% for the 103 measured elements, and for the 90 that set no ruler the corrections bring 11.8% down to 5.9%. Includes `first_ionization.csv`, `first_ionization_hf.csv`, two pictures, code and tests.
- New: products of polynomials (THEORY, Part 6). (x+y)²(x+y)⁶ brings the interval ratios of C, N and O from a third off to within 4%, while the neutral atoms of the third row get worse; both are listed.
- New: where the remaining errors come from, and how far groups and invariants reach (THEORY, Part 7).
- New: the second ionization energy and a middle ruler (last section of THEORY, Part 5). The old ruler is off by 51% on average for the second ionization energy. Written as a straight line with a slope between 1/n and 1/n\*, the ruler is off by 7% for the first and 9% for the second. The middle ruler uses two more measured values, from gold and calcium, and was found after seeing the results; on third ionization energies it is off by 14%. The old ruler and the four corrections are unchanged, and `estimate` and `corrected` give the same results. Includes `two_ionizations.py`, `two_ionizations.csv`, a picture and tests.
- Pages can be read online through GitHub Pages without downloading: besides Electron Cells there are four new pages on ionization energies, in Chinese (`docs/pages/`). The home page is now the list of pages, and Electron Cells moves from `docs/index.html` to `docs/pages/electron-cells.html`.
- New page, "First and second ionization energies of 118 elements, every step written out" (`docs/pages/ionization-step-by-step.html`, Chinese only): 25 numbers shared by the whole table are set by least squares. Of the 201 values that can be compared, 199 are within 10%; the second ionization energies of tantalum and polonium are not, and both reference values are estimates. With each element held out in turn, 190 of 198 are within 10%.
- New: six lessons, "Hexagram charts and electrons" (`docs/pages/hexagram-lessons.html` and `hexagram-1` to `hexagram-6`, Chinese only): the levels of carbon and nitrogen, the symmetries of Zhu Xi's chart, counting single electrons, the tree and the periodic table, and the shapes of molecules. Each lesson separates what the chart contains from added rules and measured values. Whether anyone has read the chart this way before has not been fully checked.
- "Hexagram charts and electrons" gains a seventh lesson, "Three ways to join carbon" (`docs/pages/hexagram-7-carbon-bonds.html`, Chinese only): ethane, ethylene, acetylene, diamond, graphite and benzene. The single-bond length and the layer spacing are measured values; the bent-bond, benzene and graphite calculations follow earlier work, which the page names.
- New: "Lesson zero: phosphorus or sulfur, which lets go first?" (`docs/pages/lesson-zero.html`, Chinese only). It matches x, y, n, the exponents and the coefficients of (x+y)ⁿ with the filling of electrons, lists what the expansion does not know (filling order, Hund's rule, exceptions, the size of the energies), and works out the first ionization energies of phosphorus and sulfur step by step. This page writes x for an electron; THEORY writes y.
- Each of the seven lessons on hexagram charts now opens with a box that names the expansion it uses, what it matches, and what the expansion does not know. In lesson zero, the numbers in the line chart no longer touch the lines.
- New page, "Pick a hexagram, see how 64 coefficients add up to an ionization energy" (`docs/pages/walsh-64.html`, Chinese only): ionization energies on the 64 hexagrams are written as sums of Walsh functions, with the least-squares, many-electron and spin-orbit corrections step by step. Predicted with each one left out in turn, all 122 energies fall within 10%, with a mean error of 1.5%. The second ionization energy of polonium is an estimate and is left out; the order of arsenic and selenium comes out reversed.
- New page, "The cube of trigrams, free to turn" (`docs/pages/liti-yi-cube.html`, Chinese only): the eight trigrams on the corners of a cube are matched entry by entry with the Walsh table W(3), and the ionization energies of rows 2 to 6 are marked on it.
- New overview, "Different roads, one destination" (`docs/pages/orbitals-walsh.html`, Chinese only), written by the author with ChatGPT: occupations, labelled polynomials, hexagrams, Walsh functions and matrices, and fermion operators form one reversible loop, and each part links back to the lessons. The page states that this is a correspondence between representations, while energies and the Hamiltonian must come from physics. It also explains why the sign for hexagrams 3 and 40 is opposite to that in lesson one.

## 0.3.0（2026-12-28）

### 新內容

- **p³ 的 2 : 3 為什麼不準。** 加入 2p⁵ 組態後，核電荷很大的極限是 0.4933，3p³ 是 0.5952，沒有可調參數。以 19 個原子與離子的 NIST 能階檢驗。
- **相對論的影響。** 以狄拉克方程與 Breit 作用計算 11 個 2p³ 原子與離子，解釋重離子的比值為什麼上升。
- **相對論怎樣扭曲 (x+y)ⁿ。** 給每一爻加上整數次方的權，六爻由 3+3 改分成 4+2，整數係數變成加權和。附第六張圖。
- 規則 10：把矩陣畫成圖；互動網頁「電子格子」；以二項式係數解氫與氦；全部文件的英文版。

### 更正

- 說明卦就是量子力學的佔據數表象，規則 4 的上下卦拆法有前例（Handy 1980）。
- 83 個元素的比對是一致性檢查，不是預測。
- 32 種卦就是長式週期表的 32 欄；氦是同族同卦的例外。
- 刪去「不需要浮點積分表」的說法，計算仍用浮點數。
- SU(3) 移到附錄。

### 還沒有做到的

- p³ 比值只解釋了偏離的方向、次序與重離子的上升，沒有算出每個離子的數值。
- 氮到氖離子的變化屬於 n = 2 以外的電子關聯，尚未解釋。
- 相對論與加權展開兩節沒有 Lean 證明。

## 0.3.0 (2026-12-28), English

### New

- **Why the 2 : 3 of p³ fails.** With the 2p⁵ configuration included, the limit of large nuclear charge is 0.4933, and 0.5952 for 3p³, with no adjustable parameters. Tested against NIST levels of 19 atoms and ions.
- **The effect of relativity.** A calculation with the Dirac equation and the Breit interaction for 11 2p³ atoms and ions explains why the ratio rises in heavy ions.
- **How relativity distorts (x+y)ⁿ.** Each line is given an integer power as its weight, the six lines regroup from 3+3 to 4+2, and the integer coefficients become weighted sums. A sixth picture is included.
- Rule 10, which draws the matrix as a picture; the interactive page Electron Cells; hydrogen and helium solved with binomial coefficients; English versions of all documents.

### Corrections

- The codes are identified as the occupation number representation, and the split in Rule 4 is credited to earlier work (Handy 1980).
- The comparison of 83 elements is a consistency check, not a prediction.
- The 32 codes are the 32 columns of the long-form periodic table; helium is an exception to one code per group.
- The claim that no floating-point integral tables are needed is withdrawn.
- SU(3) is moved to an appendix.

### Not yet done

- For the p³ ratio, only the direction of the deviation, its order and the rise in heavy ions are explained, not the value in each ion.
- The change from nitrogen to the neon ion belongs to electron correlation beyond n = 2 and is not explained.
- The sections on relativity and weighted expansion have no Lean proof.
