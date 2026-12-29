[中文](README.md) | **English**

# From binomial expansion to Gaussian functions to the electrons of the periodic table

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25718361-blue)](https://doi.org/10.5281/zenodo.25718361)

Author: Chi-Tsung Chen (buare)

Expand (x+y)ⁿ without collecting like terms, and each path is a string of 0s and 1s: 1 is an electron, 0 is an empty place. For n = 2, 6, 10 and 14 these are exactly the s, p, d and f shells. This is the occupation number representation of quantum mechanics. Starting from here, ten rules organize the electron repulsion energies, spectral terms, ground states and periodic table, and turn the calculation into pictures.

The drawing is borrowed from the I Ching: 1 is a solid line and 0 is a broken line. A traditional hexagram has six lines, which matches the p shell; 2, 10 and 14 lines are an extension. Only the form is used, not the texts or divination; see [Purpose](PURPOSE.en.md#about-the-hexagrams).

**The full derivation is in [`THEORY.en.md`](THEORY.en.md).**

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

## Three main simplifications

1. **No table of coefficients.** All 120 integers of electron repulsion come from binomial coefficients through one formula.
2. **One multiplication per order between the two halves.** Energy = s(lower) + s(upper) + w(lower) × w(upper). The f shell has 16,384 codes, but only 128 half-codes need to be listed. Splitting the two halves has precedents; see [Rule 4](THEORY.en.md).
3. **32 codes for 118 elements.** These are the 32 columns of the long-form periodic table. For the 83 elements that fill in order, the ground state read from one code agrees with observation in every case. Of the 19 exceptions, only one agrees.
   This is a **consistency check, not a prediction**: the filling order (Rule 9), Hund's rules (Rule 8) and the observed ground states are all inputs. What is checked is whether one code plus two known rules reproduces the textbook result, not whether anything new is derived.

![The periodic table written in hexagram lines](docs/periodic_table.svg)

## Turning algorithms into pictures

A code is where the electrons stand, and an arrow is a collision of two electrons. The picture draws the matrix and helps in understanding it; the levels still come from solving the equation.

![Three hexagrams and three levels of nitrogen](docs/pictures/3_nitrogen_en.png)

![Four patterns of H2 and the chemical bond](docs/pictures/4_bond_en.png)

The first five pictures are in [Rule 10](THEORY.en.md#rule-10-draw-the-matrix-as-a-picture). The sixth shows how relativity distorts (x+y)⁶; see [THEORY](THEORY.en.md).

To follow the calculation step by step from the expansion to a measured value, see the [worked example on hydrogen and oxygen](THEORY.en.md#worked-example-the-ionization-energies-of-hydrogen-and-oxygen-a-tunnel-dug-from-both-sides).

## Contents

| Location | Description |
| --- | --- |
| [`THEORY.en.md`](THEORY.en.md) | The ten rules, with examples and limits |
| [`PURPOSE.en.md`](PURPOSE.en.md) | Purpose, motivation, division of work between human and AI |
| [`docs/index.html`](docs/index.html) | The interactive page Electron Cells, usable offline |
| [`docs/pictures/`](docs/pictures) | Seven pictures, in Chinese and in English |
| [`lean/`](lean) | Lean 4 proofs of the mathematical part, without Mathlib |
| [`python/`](python) | The package `yao-orbitals` and its tests |
| [`data/periodic_table.csv`](data/periodic_table.csv) | Code, derived ground state and observed ground state of 118 elements |
| [`data/np3_ions.csv`](data/np3_ions.csv) | Observed levels of 19 p³ atoms and ions |
| [`data/oxygen_correlation.csv`](data/oxygen_correlation.csv) | Electron correlation of O and O⁺, used in the worked example |
| [`CHANGELOG.md`](CHANGELOG.md) | Changes in each version |

Commands, code examples, data sources and references are in the [Chinese README](README.md#使用).

## Main references

- J. C. Slater, [The Theory of Complex Spectra](https://doi.org/10.1103/PhysRev.34.1293), *Phys. Rev.* **34**, 1293 (1929)
- Spectral terms from generating functions: R. F. Curl Jr. and J. E. Kilpatrick, [Atomic Term Symbols by Group Theory](https://pubs.aip.org/aapt/ajp/article-abstract/28/4/357/1036679/Atomic-Term-Symbols-by-Group-Theory), *Am. J. Phys.* **28**, 357 (1960); K. E. Hyde, *J. Chem. Educ.* **52**, 87 (1975)
- 3j coefficients from invariants and binomials: B. L. van der Waerden, *Die gruppentheoretische Methode in der Quantenmechanik* (1932); D. Ritchie ([2011](https://tel.archives-ouvertes.fr/tel-00587962)); R. W. Donley Jr. and W. G. Kim, [arXiv:1707.03022](https://arxiv.org/abs/1707.03022); an overview is in [arXiv:2011.05184](https://arxiv.org/abs/2011.05184)
- An earlier comparison of hexagrams with the periodic table: 雷元星 (Lei Yuanxing), [blog article in Chinese](https://blog.sina.com.cn/s/blog_4a47c67301000525.html) (2006). It compares the sizes of electron shells and works differently from this project
- Exact helium energies: [arXiv:1810.11288](https://arxiv.org/abs/1810.11288)
- Energy formulas for pⁿ and fⁿ: [arXiv:2505.03107](https://arxiv.org/abs/2505.03107)

## Limits

The physical content is that of standard quantum mechanics. The size of the energies and the order of filling are inputs, not results. No priority is claimed. Ratios without adjustable parameters can be compared directly with experiment. One is the 2 : 3 (0.667) of p³, for which nitrogen is observed at only 0.500; the cause and a test with ions are in [THEORY](THEORY.en.md#why-2--3-becomes-close-to-1--2).

## Citation and license

> Chen, C.-T. (2026). From binomial expansion to Gaussian functions to the electrons of the periodic table [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25718361

This DOI always points to the latest version on Zenodo. Version 0.3.0 is [10.5281/zenodo.25718362](https://doi.org/10.5281/zenodo.25718362). Version 0.1.0 is a separate record, [10.5281/zenodo.25677316](https://doi.org/10.5281/zenodo.25677316), which is no longer updated; the older DOI printed inside the 0.3.0 archive points to that record.

MIT license.
