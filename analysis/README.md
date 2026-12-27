# 研究過程的計算紀錄

- `notebook.ipynb`：依時間排列的全部計算，含中途失敗的嘗試。它是紀錄，不保證能由頭到尾重跑；部分格子需要 `mendeleev`、`scipy`，並依賴較早格子的變數。
- `radial.py`：「每個殼層的縮放」計算所用的 Hartree–Fock 程式，輸入只有原子序與電子排布。
- `results/`：各步驟輸出的 JSON。

要驗證正式結論，請用 `lean/` 與 `python/tests/`，兩者都能獨立執行。
