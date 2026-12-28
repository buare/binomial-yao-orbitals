# 更新說明 Changelog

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
