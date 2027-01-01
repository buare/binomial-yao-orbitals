[中文](README.md) | **English**

# From binomial expansion to Gaussian functions to the electrons of the periodic table

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25718361-blue)](https://doi.org/10.5281/zenodo.25718361)

Author: Chi-Tsung Chen (buare)

Expand (x+y)ⁿ without collecting like terms, and each path is a string of 0s and 1s: **1 is an electron, 0 is an empty place.** For n = 2, 6, 10 and 14 these are exactly the s, p, d and f shells. This is the occupation number representation of quantum mechanics. Once normalized, the coefficients give ratios of energies.

The drawing is borrowed from the I Ching: 1 is a solid (yang) line and 0 is a broken (yin) line. A traditional hexagram has six lines, which matches the p shell; 2, 10 and 14 lines are an extension. Only the form is used, not the texts or divination; see [Purpose](PURPOSE.en.md#about-the-hexagrams).

**The full derivation is in [`THEORY.en.md`](THEORY.en.md).** Start with the [guide](THEORY.en.md#guide-image-principle-number), which walks through one example on a single page.

## Reading chain

Three projects, one thread. Read them in order, or enter anywhere.

1. **[Six Lines, One Structure](https://buare.github.io/yao-binomial-walsh/)** ([GitHub](https://github.com/buare/yao-binomial-walsh))<br>The language: 64 hexagrams, (x+y)⁶ and the Walsh matrix, matched term by term
2. **[Group Theory in the Song Dynasty](https://buare.github.io/Group-Theory-in-the-Song-Dynasty/)** ([GitHub](https://github.com/buare/Group-Theory-in-the-Song-Dynasty))<br>The source: Zhu Xi’s 32 charts of 1186, a complete 64×64 group table
3. **[From binomials to the electrons of the periodic table](https://buare.github.io/binomial-yao-orbitals/)** (you are here) ([GitHub](https://github.com/buare/binomial-yao-orbitals))<br>The matter: the same expansion read as orbitals, ionization energies and the periodic table

## What has been computed

| Question | Result | Details |
| --- | --- | --- |
| Ratio of the two gaps of p³ | Integers alone give 2 : 3 (0.667). Phosphorus is measured at 0.648, nitrogen at only 0.500 | [Rule 7](THEORY.en.md#rule-7-p-shell-energies-depend-only-on-k-l-s) |
| Why nitrogen fails | One more polynomial gives 0.493 with no adjustable parameter, but part of this is luck | [Part 6](THEORY.en.md#part-6-products-of-polynomials) |
| Codes for 118 elements | 32 codes. All 83 elements that fill in order agree with the observed ground state; of the 19 exceptions only 1 does | [Rule 9](THEORY.en.md#rule-9-fill-in-order-to-obtain-the-periodic-table) |
| Ionization energies of hydrogen and oxygen | Corrections added step by step to the expansion lead to 13.598 and 13.622 eV; measured 13.598 and 13.618 | [Worked example](THEORY.en.md#worked-example-the-ionization-energies-of-hydrogen-and-oxygen-a-tunnel-dug-from-both-sides) |
| First ionization energies of 118 elements | For the 103 measured ones the estimate is off by 11% on average. For the 90 that set no ruler, four corrections bring 12% down to 6% | [Part 5](THEORY.en.md#part-5-first-ionization-energies-of-118-elements) |
| Removing a second electron | The old ruler is off by 51% on average. A middle ruler with two more measured values is off by 7% (first) and 9% (second); it was found after seeing the results, and on untouched third ionization energies it is off by 14% | [Second ionization energy](THEORY.en.md#a-second-test-the-second-ionization-energy) |

![Errors of the estimated first ionization energies of 118 elements, before and after the corrections](docs/pictures/9_errors_en.png)

Three things belong with these results:

- The comparison of 83 elements is a **consistency check, not a prediction**. The filling order (Rule 9), Hund's rules (Rule 8) and the observed ground states are all inputs. What is checked is whether one code plus two known rules reproduces the textbook result, not whether anything new is derived.
- The rulers for the ionization energies come from the measured values of 13 elements, and eight more numbers were used; which corrections to keep was decided after seeing the results.
- Of the 30 elements within 5% before the corrections, 28 are there because two or more errors cancel.

![The periodic table written in hexagram lines](docs/periodic_table.svg)

## Three main simplifications

1. **No table of coefficients.** All 120 integers of electron repulsion come from binomial coefficients through one formula.
2. **One multiplication per order between the two halves.** Energy = s(lower) + s(upper) + w(lower) × w(upper). The f shell has 16,384 codes, but only 128 half-codes need to be listed. Splitting the two halves has precedents; see [Rule 4](THEORY.en.md#rule-4-each-half-code-keeps-two-numbers).
3. **32 codes for 118 elements.** These are the 32 columns of the long-form periodic table.

A code is where the electrons stand, an arrow is a collision of two electrons, and the picture draws the matrix; the levels still come from solving the equation. See [Rule 10](THEORY.en.md#rule-10-draw-the-matrix-as-a-picture).

![Three hexagrams and three levels of nitrogen](docs/pictures/3_nitrogen_en.png)

## Try it

**Electron Cells**: click a cell to place an electron, and see at once which hexagrams it can reach and where the energy levels are.

[![電子格子 Electron Cells](docs/pictures/app.png)](https://buare.github.io/binomial-yao-orbitals/pages/electron-cells.html)

**Read online, nothing to download** ([home page](https://buare.github.io/binomial-yao-orbitals/); every page but Electron Cells is in Chinese only):

- [Overview: different roads, one destination](https://buare.github.io/binomial-yao-orbitals/pages/orbitals-walsh.html), from orbitals through polynomials, hexagrams and Walsh functions to matrix mechanics and back, with links to the lessons (in Chinese)
- [Lesson zero: phosphorus or sulfur, which lets go first?](https://buare.github.io/binomial-yao-orbitals/pages/lesson-zero.html), the place to start: how (x+y)ⁿ matches the filling of electrons (in Chinese)
- [Electron Cells](https://buare.github.io/binomial-yao-orbitals/pages/electron-cells.html), in Chinese and English
- [Estimating first ionization energies with elementary algebra](https://buare.github.io/binomial-yao-orbitals/pages/first-ionization.html), from hydrogen to element 118 (in Chinese)
- [Table of the first ionization energies of 118 elements](https://buare.github.io/binomial-yao-orbitals/pages/first-ionization-table.html) (in Chinese)
- [First and second ionization energies of 118 elements, every step written out](https://buare.github.io/binomial-yao-orbitals/pages/ionization-step-by-step.html), binomial coefficients and least squares (in Chinese)
- [First and second ionization energies: three rulers, three levels of expansion](https://buare.github.io/binomial-yao-orbitals/pages/two-ionizations.html) (in Chinese)
- [Vintage car with a turbocharger](https://buare.github.io/binomial-yao-orbitals/pages/retro.html), how far one gets without quantum mechanics, a research log (in Chinese)
- [Pick a hexagram, see how 64 coefficients add up to an ionization energy](https://buare.github.io/binomial-yao-orbitals/pages/walsh-64.html), a Walsh expansion with least squares, many-electron and spin-orbit corrections (in Chinese)
- [The cube of trigrams, free to turn](https://buare.github.io/binomial-yao-orbitals/pages/liti-yi-cube.html), the eight trigrams on its corners matched with the Walsh table W(3) (in Chinese)
- [Hexagram charts and electrons, seven lessons](https://buare.github.io/binomial-yao-orbitals/pages/hexagram-lessons.html), how much chemistry can be read from Zhu Xi's chart, from the carbon atom to diamond and graphite (in Chinese)

To use it offline, download it:

1. [Download the ZIP](https://github.com/buare/binomial-yao-orbitals/archive/refs/heads/main.zip) and unpack it.
2. Open the `docs` folder and double-click `index.html`, then choose Electron Cells.
3. Play in the browser, in Chinese, English or both.

No installation and no internet needed; it works on computers and phones.

## Contents

| Location | Description |
| --- | --- |
| [`THEORY.en.md`](THEORY.en.md), [中文](THEORY.md) | Ten rules, two worked atoms, 118 elements, corrections and limits |
| [`PURPOSE.en.md`](PURPOSE.en.md), [中文](PURPOSE.md) | Purpose, motivation, division of work between human and AI |
| [`CHANGELOG.md`](CHANGELOG.md) | Changes in each version |
| [`docs/index.html`](docs/index.html) | Home page of the site, a list of all pages, usable online or offline |
| [`docs/pages/`](docs/pages) | The interactive page Electron Cells, and five pages on ionization energies in Chinese only |
| [`docs/pictures/`](docs/pictures) | Ten pictures, in Chinese and in English |
| [`lean/`](lean) | Lean 4 proofs of the mathematical part, without Mathlib |
| [`python/`](python) | The package `yao-orbitals` and its tests |
| [`data/periodic_table.csv`](data/periodic_table.csv) | Code, derived ground state and observed ground state of 118 elements |
| [`data/first_ionization.csv`](data/first_ionization.csv) | First ionization energies of 118 elements: estimate, correction, measurement, errors and their sources |
| [`data/first_ionization_hf.csv`](data/first_ionization_hf.csv) | The same energies computed with Gaussian functions (Hartree–Fock) |
| [`data/two_ionizations.csv`](data/two_ionizations.csv) | First and second ionization energies of 118 elements with three rulers side by side |
| [`data/np3_ions.csv`](data/np3_ions.csv) | Observed levels of 19 p³ atoms and ions |
| [`data/oxygen_correlation.csv`](data/oxygen_correlation.csv) | Electron correlation of O and O⁺, used in the worked example |

## Usage

```bash
# Python 3.10 or later
cd python
pip install -e ".[test]"
pytest
yao Fe          # the code of iron, the derived ground state and elements with the same code

# Lean: install elan first
cd ../lean
lake build
```

```python
from yao_orbitals import code, coefficients, energy, p_term_energy, terms

code(7)                        # '2p 111000'
coefficients(1, 2)[0]          # [1, -2, 1], from binomial coefficients
energy((1, 1, 0, 1, 0, 0))     # (-6,)
terms(1, 3)                    # [('4S', 1), ('2D', 1), ('2P', 1)]
p_term_energy(3, L=2, S=0.5)   # -6.0

# First ionization energy, eV: rule without measured values, estimate, four corrections (needs numpy)
from yao_orbitals.first_ionization import corrected, estimate, simple
[round(f(16), 2) for f in (simple, estimate, corrected)]   # sulfur [9.29, 9.51, 9.99], measured 10.36

# Helium with binomial coefficients in place of Gaussians (needs numpy, scipy)
from yao_orbitals.atoms import SINGLET, helium
helium(SINGLET, h=0.005)[-1]   # about -2.9033 Hartree, exact -2.9037
```

## Limits

The physical content is that of standard quantum mechanics, and no priority is claimed. The size of the energies (F₂, F₄, F₆) and the order of filling are inputs, not results. Ratios without adjustable parameters can be compared directly with experiment. One is the 2 : 3 of p³; the cause of its deviation and a test with ions are in [THEORY](THEORY.en.md#why-2--3-becomes-close-to-1--2). The ionization energies of 118 elements are estimates, and exact values still need quantum mechanics; see [Part 7](THEORY.en.md#part-7-over-to-quantum-mechanics).

## Data sources and earlier work

- Ground states and configurations: W. C. Martin, Review of Particle Physics 1998, [Electronic structure of the elements](https://ccwww.kek.jp/pdg/1998/elecstrpp.pdf)
- Levels: [NIST Atomic Spectra Database](https://physics.nist.gov/asd)
- Configurations beyond element 103: the Python package [mendeleev](https://pypi.org/project/mendeleev/) 1.4.0; darmstadtium (6d⁸7s²) and roentgenium (6d⁹7s²) follow the calculations of B. G. C. Lackenby et al., [arXiv:1910.01414](https://arxiv.org/abs/1910.01414), and M. Y. Kaygorodov et al., [arXiv:2202.08304](https://arxiv.org/abs/2202.08304), and have not been measured
- Hexagrams grouped by yin and yang lines: Zhu Xi, *Zhouyi Benyi*, [hexagram-change diagram](https://zh.wikisource.org/wiki/%E5%91%A8%E6%98%93%E6%9C%AC%E7%BE%A9_(%E5%9B%9B%E5%BA%AB%E5%85%A8%E6%9B%B8%E6%9C%AC)/%E5%BA%8F)
- Combinations studied with hexagrams in the Qing dynasty: A. Bréard, [Divination with Hexagrams as Combinatorial Practice](https://doi.org/10.3726/ZhouyiStudies11_171), *Zhouyi Studies* 1 (2024) 171–189
- Jia Xian's triangle: 莊國彰 (in Chinese), [賈憲三角及其應用](https://mathseed.ntue.edu.tw/resoures/96/970122-25-11.pdf)
- Slater determinants and the diagonal sum rule: J. C. Slater, [The Theory of Complex Spectra](https://doi.org/10.1103/PhysRev.34.1293), *Phys. Rev.* **34**, 1293 (1929)
- Spectral terms from generating functions: R. F. Curl Jr. and J. E. Kilpatrick, [Atomic Term Symbols by Group Theory](https://pubs.aip.org/aapt/ajp/article-abstract/28/4/357/1036679/Atomic-Term-Symbols-by-Group-Theory), *Am. J. Phys.* **28**, 357 (1960); K. E. Hyde, *J. Chem. Educ.* **52**, 87 (1975)
- 3j coefficients from invariants and binomials: B. L. van der Waerden, *Die gruppentheoretische Methode in der Quantenmechanik* (1932); D. Ritchie ([2011](https://tel.archives-ouvertes.fr/tel-00587962)); R. W. Donley Jr. and W. G. Kim, [arXiv:1707.03022](https://arxiv.org/abs/1707.03022); an overview is in [arXiv:2011.05184](https://arxiv.org/abs/2011.05184)
- An earlier comparison of hexagrams with the periodic table: 雷元星 (Lei Yuanxing), [blog article in Chinese](https://blog.sina.com.cn/s/blog_4a47c67301000525.html) (2006). It compares the sizes of electron shells and works differently from this project
- Teaching notes on the diagonal sum rule: [MIT 5.73](https://ocw.mit.edu/courses/5-73-quantum-mechanics-i-fall-2018/1a8c595d7c95840fda2a6f9744bd972a_MIT5_73F18_Lec35.pdf)
- Exact helium energies: [arXiv:1810.11288](https://arxiv.org/abs/1810.11288)
- Discrete models of the harmonic oscillator and the hydrogen atom: [arXiv:quant-ph/0401087](https://arxiv.org/abs/quant-ph/0401087)
- Energy formulas for pⁿ and fⁿ: [arXiv:2505.03107](https://arxiv.org/abs/2505.03107)
- Screening and the effective principal quantum number: J. C. Slater, [Atomic Shielding Constants](https://doi.org/10.1103/PhysRev.36.57), *Phys. Rev.* **36**, 57 (1930)
- Products of polynomials, that is, mixing of configurations with the same principal quantum number: D. Layzer, *Ann. Phys.* **8**, 271 (1959); G. Friesecke and B. D. Goddard, [arXiv:0807.0628](https://arxiv.org/abs/0807.0628)
- First ionization energies: NIST ASD; Fm and Md from T. K. Sato et al., *J. Am. Chem. Soc.* **140**, 14609 (2018); the sources of the theoretical values beyond element 103 are given row by row in [`first_ionization.csv`](data/first_ionization.csv)
- Second and third ionization energies: NIST ASD values, taken from the table bundled with the Python package [mendeleev](https://github.com/lmmentel/mendeleev) 1.4.0 (MIT licence)

## Citation and license

> Chen, C.-T. (2026). From binomial expansion to Gaussian functions to the electrons of the periodic table [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25718361

This DOI always points to the latest version on Zenodo. Version 0.3.0 is [10.5281/zenodo.25718362](https://doi.org/10.5281/zenodo.25718362). Version 0.1.0 is a separate record, [10.5281/zenodo.25677316](https://doi.org/10.5281/zenodo.25677316), which is no longer updated; the older DOI printed inside the 0.3.0 archive points to that record.

A machine-readable form is in [`CITATION.cff`](CITATION.cff). Code and documents are under the MIT license: teach with them, change them and share them.
