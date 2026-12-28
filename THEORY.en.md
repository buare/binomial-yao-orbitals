[中文](THEORY.md) | **English**

# From (x+y)ⁿ to the periodic table: ten rules

There is one starting point: expand (x+y)ⁿ **without collecting like terms**. The rules below proceed in order, and each one states how much it simplifies the calculation.

Terms used here: a *yao* is one line of a hexagram, either yang (solid) or yin (broken). An *n-yao code* is a stack of n such lines. A *half-code* is its lower or upper half.

| Rule | Statement | Simplification |
| --- | --- | --- |
| 1 | Each path of the expansion is an n-yao code | States are written directly as 0s and 1s |
| 2 | n = 2, 6, 10, 14 are the s, p, d, f shells | One notation for four kinds of orbital |
| 3 | Repulsion coefficients come from binomial coefficients | 120 integers → one formula |
| 4 | Each half-code keeps only a pair value and a weight | p 64 → 8, d 1,024 → 32, f 16,384 → 128 |
| 5 | The complementary code differs in energy by a constant | Compute only up to half filling |
| 6 | Label y, then read off the spectral terms | No equation to solve |
| 7 | p-shell energies depend only on k, L, S | No summing over codes |
| 8 | Read the ground state from one code | Count yang lines |
| 9 | Fill in order to obtain the periodic table | 118 elements → 32 codes |
| 10 | Draw the matrix as a picture | Solving equations → seeing how codes exchange |

Rule 1 is pure combinatorics. Rule 2 uses the Pauli principle and electron spin. Rules 3 to 7 are mathematical results, given that electrons repel by the Coulomb force and only a single shell is considered. Rules 8 and 9 are empirical and have exceptions. Rule 10 is a representation.

---

## Rule 1: each path of the expansion is a code

Without collecting terms, (x+y)² is xx + xy + yx + yy. Write x as 0 (yin, an empty place) and y as 1 (yang, an electron), and this becomes 00, 01, 10, 11.

- (x+y)ⁿ has 2ⁿ paths. They are exactly all the n-yao codes, with no repeats.
- C(n,k) codes have k yang lines. This is the coefficient obtained by collecting like terms.

For n = 6 these are the sixty-four hexagrams, grouped by yang lines as 1, 6, 15, 20, 15, 6, 1. A traditional hexagram has exactly six lines and so matches the p shell; codes of 2, 10 and 14 lines are an extension of the same drawing.

Here 0 and 1 are symbols, not values to substitute. Setting x=0 and y=1 numerically would only give (x+y)ⁿ = 1.

**This is the occupation number representation of many-body quantum mechanics.** A shell has 2(2ℓ+1)
spin-orbitals, which is exactly 6 for a p shell, so a six-line code and the p-shell occupation basis
|n₁n₂…n₆⟩ are the same object, each nᵢ being 0 or 1. This is not an analogy. The standard notation is
in any text on second quantization. No priority is claimed for the correspondence. The split into
upper and lower halves in Rule 4 also has precedents; see the note there.

*Lean: `length_words`, `mem_words`, `nodup_words`, `count_words`, for all n.*

## Rule 2: a shell is a particular n

A shell with angular momentum ℓ has 2ℓ+1 orientations, and each holds one spin-up and one spin-down electron. Hence

> n = 2(2ℓ+1)

| Shell | ℓ | n | Lines in a half-code | Expansion matching a half-code |
| --- | --- | --- | --- | --- |
| s | 0 | 2 | 1 | (x+y)⁰ |
| p | 1 | 6 | 3 | (x+y)² |
| d | 2 | 10 | 5 | (x+y)⁴ |
| f | 3 | 14 | 7 | (x+y)⁶ |

The lower half is spin up and the upper half is spin down. Within a half-code, line a (counted from the bottom, a = 0, …, 2ℓ) has m = ℓ−a. It matches term a of (x+y)²ˡ, whose coefficient is C(2ℓ,a).

The binomial therefore appears twice: **the whole shell** is the set of paths of (x+y)ⁿ, and **the lines of each half-code** are the terms of (x+y)²ˡ. Rule 3 uses the second.

## Rule 3: every repulsion coefficient comes from binomials

Electron repulsion splits into orders k = 2, 4, …, 2ℓ. First define an integer built only from binomial coefficients:

> R(a,b) = Σₜ (−1)ᵗ · C(2ℓ−k, t) · C(k, a−t) · C(k, b−t)

The weight w of each line, and the pair value s of two yang lines in the same half-code, are then

> w(a) = c · (−1)ᵃ · R(a,a) / C(2ℓ,a)
>
> s(a,b) = w(a)·w(b) − c² · C(2k,k) · R(a,b)² / [ C(2k, k+a−b) · C(2ℓ,a) · C(2ℓ,b) ]

The constant c only scales the results to the smallest integers. When |a−b| > k the second term is 0. The weights are:

| Shell | k = 2 | k = 4 | k = 6 |
| --- | --- | --- | --- |
| p | 1, −2, 1 | | |
| d | −2, 1, 2, 1, −2 | 1, −4, 6, −4, 1 | |
| f | −5, 0, 3, 4, 3, 0, −5 | 3, −7, 1, 6, 1, −7, 3 | −1, 6, −15, 20, −15, 6, −1 |

**The highest order is the binomial coefficients with alternating signs**: 1, 2, 1; 1, 4, 6, 4, 1; 1, 6, 15, 20, 15, 6, 1.

**A hand calculation for the p shell.** Here k = 2ℓ = 2 and R(a,b) = C(2,a)·C(2,b), so w = 1, −2, 1. The pair value of the first and second lines is

> 1·(−2) − 6·(2·1)²/(C(4,1)·1·2) = −2 − 3 = −5

All three pairs give −5.

Together p, d and f have 34 weights and 86 pair values. All 120 integers come from this one formula.

### Why binomials: the coefficients come from an invariant

R(a,b) was not found by trial. It is an expansion coefficient of an **algebraic invariant**.

Take two pairs of variables (x₁, y₁) and (x₂, y₂), and let

> [12] = x₁y₂ − x₂y₁

Apply the same SU(2) rotation to both pairs and [12] does not change. It is also 01 − 10, the state in which two spins ½ combine to total spin 0.

A repulsion coefficient involves three angular momenta: ℓ and ℓ for the electron before and after, and the order k of the repulsion. Up to an overall factor, there is only one invariant built from three pairs of variables with degrees 2ℓ, 2ℓ and 2k:

> [12]²ˡ⁻ᵏ · [23]ᵏ · [31]ᵏ

Applying the binomial theorem once to each bracket gives the three factors C(2ℓ−k, t), C(k, ·) and C(k, ·). The signs come from the minus signs inside the brackets. After like terms are collected, the coefficients are R(a,b) up to an overall sign.

When the monomials in each pair of variables are normalized to unit length, the coefficients of this invariant are the **3j symbols** of quantum mechanics, the symmetric form of the Clebsch–Gordan coefficients. Rule 3 is therefore equivalent to a known result and is not new physics. Its advantage is that it needs only Pascal's triangle.

**Earlier work.** Deriving these coefficients from invariants goes back to van der Waerden, *Die gruppentheoretische Methode in der Quantenmechanik* (1932). Ritchie ([2011](https://tel.archives-ouvertes.fr/tel-00587962), 2018) has written them as a sum of products of three binomial coefficients, and Donley and Kim ([arXiv:1707.03022](https://arxiv.org/abs/1707.03022)) compute them with Pascal's recurrence. The various forms are collected in [arXiv:2011.05184](https://arxiv.org/abs/2011.05184). What this document adds is the direct application to the repulsion within one shell, arranged as line weights for hand calculation.

*Lean: `p_from_binomials`, `d_from_binomials`, `f_from_binomials`, `top_weight_binomial`. Python also checks the values against 3j symbols, and expands the three brackets to compare them with R(a,b) term by term.*

## Rule 4: each half-code keeps two numbers

> energy = s(lower) + s(upper) + w(lower) × w(upper)

For a half-code, s is the sum of the pair values over its pairs of yang lines, and w is the sum of the weights of its yang lines. The d shell has two orders and the f shell three. Each order is computed once and multiplied by F₂, F₄ or F₆.

The repulsion between the two halves would otherwise be summed pair by pair. It is now **a single multiplication**, so only half-codes need to be listed. These eight half-codes are all the data for the p shell:

| Half-code (first line on the left) | s | w |
| --- | --- | --- |
| 000 | 0 | 0 |
| 100, 001 | 0 | 1 |
| 010 | 0 | −2 |
| 110, 011 | −5 | −1 |
| 101 | −5 | 2 |
| 111 | −15 | 0 |

Example: hexagram Gui Mei (歸妹), 110100. The lower half is 110 and the upper half is 100, so the energy is −5 + 0 + (−1)×1 = −6.

**A full half-code has w = 0.** The weights of every order sum to 0. Once the lower half is full, the first electron in the upper half has zero cross energy with it. Nitrogen (111000) and oxygen (111100) both have repulsion energy −15: the third electron lowers the energy by 10 F₂, but the fourth does not lower it further. This helps to explain why oxygen has a lower ionization energy than nitrogen. Only the F₂ part is compared here: the F⁰ shared by every pair appears 3 times in p³ and 6 times in p⁴, and the nuclear charge and the orbitals also differ. A quantitative comparison needs the total energies of N, N⁺, O and O⁺.

*Lean: `cross_eq_mul` holds for any weights and any length; `hexagram_energy` covers all 64 hexagrams.*

A code corresponds to one **Slater determinant** of quantum chemistry, and Rule 4 computes its electrostatic repulsion energy. The approach is that of [Slater (1929)](https://doi.org/10.1103/PhysRev.34.1293). Here it is rewritten with a weight for each line, which reduces the part between the two halves to one multiplication.

**This split is not new.** Two electrons of opposite spin have no exchange term, and the Coulomb coefficient is already a product of two factors, so the sum over pairs becomes sum × sum by itself. Splitting a determinant into a spin-up string and a spin-down string, and listing only the strings, has been standard in configuration-interaction programs since Handy (*Chem. Phys. Lett.* **74**, 280, 1980) ([tutorial](https://vergil.chemistry.gatech.edu/static/content/ci.pdf), section 6.2). What this document adds is writing the coefficients directly as binomials, arranging them in tables small enough for hand calculation, and checking them in Lean.

## Rule 5: the complementary code differs by a constant

Swap yin and yang everywhere, and k electrons become n−k electrons, that is, holes. The change in energy depends only on k, not on which code it is:

| Shell | E(complement) − E(code) |
| --- | --- |
| p | 10(k−3) F₂ |
| d | 14(k−5) F₂ + 126(k−5) F₄ |
| f | 60(k−7) F₂ + 198(k−7) F₄ + 1716(k−7) F₆ |

Each shell therefore needs computing only up to half filling. The other half has a spectrum of exactly the same shape. This last step also uses the fact that collisions between codes keep their size when electrons and holes are exchanged, which is the known particle–hole symmetry and is not part of the Lean proof below. It also assumes the same F₂, F₄, F₆ on both sides; different elements have different values, so what they share is the integers, not the actual energies.

*Lean: `ones_complement` (all n), `complement_p`, `complement_d`. For f, Python checks all 16,384 codes.*

## Rule 6: add labels and read off the spectral terms

In each bracket replace y by y·tᵐ·zˢ, where m is the orientation of that line and s is its spin (+1 up, −1 down). After expansion, the coefficient c(M, S) of yᵏ·tᴹ·zˢ is the number of codes with total orientation M and total spin S.

The number of spectral terms (L, S) is a signed sum of four coefficients. Here S is counted in units of one half:

> c(L, S) − c(L+1, S) − c(L, S+2) + c(L+1, S+2)

**Earlier work.** Deriving spectral terms from generating functions was proposed by [Curl and Kilpatrick (1960)](https://pubs.aip.org/aapt/ajp/article-abstract/28/4/357/1036679/Atomic-Term-Symbols-by-Group-Theory). Hyde (*J. Chem. Educ.* **52**, 87, 1975) compares it with tabulation in a teaching article.

| Configuration | Terms |
| --- | --- |
| p² | ³P, ¹D, ¹S |
| p³ | ⁴S, ²D, ²P |
| d² | ³F, ³P, ¹G, ¹D, ¹S |

Once the terms are known, the energies of all codes in one cell (M, S) add up to the sum of all levels in that cell. Applying the same signed sum of four to these totals gives the energy of each kind of term. This is the **diagonal sum rule**. It needs no matrix to be solved, and it is the method Slater used in 1929.

**Limit: the energies separate only when each kind of term occurs once.** This holds for the whole p shell, for d² and for f². But d³ has two ²D terms, and the diagonal sum gives only their total, 10 F₂ + 6 F₄. Separating them needs the collisions between codes (Rule 10). From the sum of squared energies, Tr H², one finds

> E = 5F₂ + 3F₄ ± √(193F₂² − 1650F₂F₄ + 8325F₄²)

This formula is already known; [`check_ls_traces.py`](python/scripts/check_ls_traces.py) recomputes it independently from 3j symbols.

*Lean: `coeff_eq_count` holds for any shell; `terms_p2`, `terms_p3`, `terms_d2`, `terms_d3`, `terms_f2`.*

## Rule 7: p-shell energies depend only on k, L, S

Grouping the energies of Rule 4 by spectral term reduces the p shell to one formula:

> E = [ 20k − 5k² − 3L(L+1) − 12S(S+1) ] / 2, in units of F₂

| Configuration | Terms and energies |
| --- | --- |
| p² | ³P −5, ¹D 1, ¹S 10 |
| p³ | ⁴S −15, ²D −6, ²P 0 |
| p⁴ | ³P −15, ¹D −9, ¹S 0 |

The two gaps of p³ must therefore satisfy (²P−²D) : (²D−⁴S) = 6 : 9 = 2 : 3, with no adjustable constant.

This formula is already known. The d and f shells have no expression this simple and still use Rules 4 and 6.

*Lean: `p_closed_form` checks every total orientation and total spin for k = 0 to 6; `nitrogen_ratio`.*

## Rule 8: read the ground state from one code

Electrons fill from the first line of the lower half upward, and move to the upper half once the lower half is full. Let h = 2ℓ+1, and let c be the number of yang lines in **the half-code that is not full**:

- 2S = yang lines in the lower half − yang lines in the upper half
- L = c(h−c)/2
- J = |L−S| below half filling, and L+S above it

Example: iron, 3d 1111110000. 2S = 5−1 = 4, c = 1, L = 1×4/2 = 2 and J = 2+2 = 4, giving ⁵D₄, which agrees with observation.

These are Hund's rules rewritten as line counts.

## Rule 9: fill in order to obtain the periodic table

Shells are ordered by increasing n+ℓ, with smaller n first when tied (here n is the principal quantum number). Each element is written as its principal quantum number plus the code of the last shell filled. Nitrogen is `2p 111000` and iron is `3d 1111110000`.

- s, p, d and f have 2+6+10+14 = **32 codes** in total, enough for all 118 elements. These 32 are the 32 columns of the long-form periodic table, so elements of the same group share a code when shells fill in order. Helium is an exception: a code records only the last shell filled, so helium is `1s 11`, the same code as `2s 11` of group 2, although chemically it belongs to group 18.
- A new period starts at the first electron of each s shell. The starting points are 1, 3, 11, 19, 37, 55, 87.

Comparison with the observed ground states of elements 1–102:

| | Count | Correct from one code |
| --- | --- | --- |
| Filled in order | 83 | 83 |
| Exceptional configurations (such as Cr, Cu) | 19 | 1 (Rh) |

*Lean: `codes_32`, `period_starts`, `regular_all_agree`, `exceptions_agree`. Lean proves that the comparison holds; the observed data themselves are inputs.*

## Rule 10: draw the matrix as a picture

Every calculation in quantum mechanics ends in a matrix, and a matrix can be drawn directly:

- **A code** is one pattern of occupation, showing which cells hold electrons. The number beside it is its own energy, from Rule 4.
- **An arrow** is one collision of two electrons, which turns one code into another. The number on it is the strength of the collision. In a molecule, an arrow can also be one electron hopping to another atom.
- **A level** is a state in which these codes coexist in fixed shares and no longer change as a whole. The shares are the squares of the mixing coefficients.

Feynman diagrams turn pictures into formulas; here formulas are turned into pictures. The reverse also works: the numbers in the picture are enough to rebuild the matrix and recover the same levels.

### Shape

![64 paths stack into the shape of an orbital](docs/pictures/1_shape_en.png)

Stack the 64 paths of (x+y)⁶ by position and they form the shape of an orbital. With only 64 cells it is already close to a Gaussian.

### Collision

![One arrow is one collision of two electrons](docs/pictures/2_collision_en.png)

As in Newtonian collisions there are conservation laws: **the total direction M does not change, and the total spin does not change.** When m falls by 1 for one electron, it rises by 1 for the other. Codes that would break conservation have no arrow between them, so the 20 codes of p³ split into 12 small groups with at most three codes each.

### Nitrogen: three levels

![Three hexagrams and three levels of nitrogen](docs/pictures/3_nitrogen_en.png)

The hexagrams Sun (損), Ji Ji (既濟) and Heng (恆) all have total direction 0 and can collide with one another. Solving this triangle gives −15, −6 and 0, which are ⁴S, ²D and ²P of Rule 7. The lowest level is shared equally by all three. The highest contains only Sun and Heng, with no Ji Ji.

### The hydrogen molecule: a chemical bond

![Four patterns of H2 and the chemical bond](docs/pictures/4_bond_en.png)

Two atoms and two spins make four cells for two electrons. Hopping between the cells lowers the energy by 0.204 Hartree, and this is the chemical bond.

![Shares of the patterns as H2 is pulled apart](docs/pictures/5_stretch_en.png)

As the atoms are pulled apart, the share with both electrons on one atom falls from 42.4% to 0.5%, and each electron ends up on its own atom.

### Try it yourself

[`docs/index.html`](docs/index.html) is an interactive page that works offline. Place electrons by clicking cells, see at once which codes they can reach and where the levels are, and pull H₂ apart. The [README](README.en.md) explains how to download it.

### How to read the pictures

- A level is the result of all collisions **in balance at once**, not of electrons hitting each other one after another in time.
- The signs of the arrows and the shares depend on the choice of orbitals. The levels do not.
- The strengths of the arrows must be computed first. The picture does not produce numbers by itself.
- The H₂ pictures use one orbital per atom. This is a simplified model, and its energies are not accurate. Only the four arrows that move one electron are drawn. The weak couplings of about 0.011 Hartree between 1001 and 0110 and between 1010 and 0101 are included in the calculation but left out of the picture.

Quantum mechanics already has many pictorial languages, such as Feynman diagrams, Young diagrams and the resonance structures of chemistry. What is particular here is that one set of codes shows shape, occupation and collision together.

*Python: `pictures.py`, `test_pictures.py`, `make_pictures.py`. The tests confirm that the picture gives the levels of Rule 7 for every number of electrons in the p shell. This section has no Lean proof.*

## Where the Gaussian function appears

The same binomial coefficients have two limits, which must not be confused.

1. **Counting codes.** C(n,k)/2ⁿ approaches the normal distribution, where k is the number of yang lines.
2. **The shape of an orbital.** √(C(n,k)/2ⁿ), divided by its central value, approaches exp(−x²/4), with x = (2k−n)/√n. This is the shape, along one direction, of the s-type Gaussian orbital of quantum chemistry. Multiplying by x gives the p type. Here k is a **position**, not a number of electrons.

| n | s-type overlap | p-type overlap |
| --- | --- | --- |
| 6 | 0.999753 | 0.999665 |
| 50 | 0.999991 | 0.999918 |
| 1000 | 1.000000 | 1.000000 |

The second limit also has a meaning in terms of spin. When n spins ½ all point in a horizontal direction, the amplitude for finding k of them up is exactly √(C(n,k)/2ⁿ).

Rules 3 to 7 use exact binomial coefficients, not the Gaussian approximation.

### The width of a Gaussian is set by n or q

Quantum chemistry writes an orbital as a combination of Gaussians, c₁·exp(−α₁r²) + c₂·exp(−α₂r²) + …. The exponent α sets the width, and binomials can supply it. Let r = j·h, where h is the grid spacing:

| Shape | Limit | Corresponding α |
| --- | --- | --- |
| C(2m, m+j) / C(2m, m) | exp(−j²/m) for large m | 1/(m·h²) |
| [2m, m+j] / [2m, m], q-binomials with q > 1 | q^(−j²) for large m | ln q / h² |

The width of the ordinary binomial changes with m; the width of the q-binomial is fixed by q. Each Gaussian needs its own q, so only the q-binomial coefficients are used here. This does not mean that an atom has the symmetry of a quantum group.

The mixing coefficients c are **not** given by binomials. They come from the variational solution of the Schrödinger equation, and the values of n or q are likewise chosen by minimizing the energy.

### Solving hydrogen and helium with binomial coefficients

Replace every Gaussian by C(2m, m+j) / C(2m, m) and leave the rest of the method unchanged. Energies are in Hartree.

**Hydrogen, three functions:** binomial −0.49698, Gaussian −0.49698, exact −0.5.

**Helium** has two electrons and uses three ingredients at once:

- **Shape:** binomial coefficients.
- **Occupation:** two electrons of opposite spin may share one s orbital, which is code 11. With equal spins they may not, and must occupy two orbitals.
- **Repulsion:** the full Coulomb force between the electrons.

| Calculation | Binomial | Gaussian | Reference |
| --- | --- | --- | --- |
| Ground state, both electrons in one orbital, 5 functions | −2.85989 | −2.85990 | −2.86168 (limit of this approximation) |
| Ground state with electron correlation, using s, p, d, f | −2.90326 | −2.90327 | −2.90372 (exact) |
| Lowest state with equal spins, using s, p, d | −2.17509 | −2.17509 | −2.17523 (exact) |

The two basis sets differ by about 0.00001 or less. The ground state is 0.016% above the exact value because the partial waves stop at f; Gaussians give the same error. The resulting ionization energy is 0.90326 Hartree, about 24.58 eV, against 24.59 eV observed.

Binomial coefficients can therefore replace Gaussians in atomic calculations. They are not more accurate than Gaussians, and the equation still has to be solved. What the binomial basis buys is not accuracy but form: the basis functions are ratios of integers on a discrete grid. The calculation itself still uses floating-point numbers, and the radial integrals are still summed numerically on the grid; see `atoms.py`. For higher accuracy, use Gaussians. Discrete models of the harmonic oscillator and the hydrogen atom built from Kravchuk and Meixner polynomials have [been studied before](https://arxiv.org/abs/quant-ph/0401087). The exact helium values are from [arXiv:1810.11288](https://arxiv.org/abs/1810.11288).

*Python: `atoms.py`, `test_atoms.py`, `helium.py`. This section is numerical and has no Lean proof.*

## What these rules cannot determine

- **The size of the energies.** F₂, F₄ and F₆ must come from experiment or a radial equation. The rules give only the integers in front of them.
- **When to change shells.** The order in Rule 9 is an input, and 19 exceptional elements do not follow it.
- **Details of heavy elements.** Spin–orbit coupling is not included.
- **Deviations from experiment.** The 2 : 3 ratio (0.667) of Rule 7 is a single-configuration approximation. The observed value is 0.648 for phosphorus and only 0.500 for nitrogen.
  The cause is another configuration, 2p⁵. It has only a ²P term, so of the three levels only ²P is pushed down; see the next section.
  Levels from [NIST ASD](https://physics.nist.gov/PhysRefData/Handbook/Tables/nitrogentable5.htm).

## Why 2 : 3 becomes close to 1 : 2

Rule 7 looks at the single configuration 2s²2p³. When the nuclear charge Z is large, 2s and 2p have the same energy, and 2s²2p³ and 2p⁵ must be treated together. The radial integrals are then known fractions, so there are **no adjustable parameters**:

- The three levels start at 0, 9 F₂ and 15 F₂, with F₂ = 9Z/2560 Hartree.
- The coupling between the two ²P states is (√2/3)·G¹(2s,2p), with G¹ = 45Z/512.
- Solving this 2×2 matrix lowers ²P by 1.56 F₂.

| | (²P−²D) : (²D−⁴S) |
| --- | --- |
| Rule 7, one configuration | 0.6667 |
| With 2p⁵, limit of large Z | **0.4933** |
| Nitrogen, observed | 0.500 |

Raising the nuclear charge therefore does not bring the ratio back to 2 : 3. Without relativistic effects, the limit is 0.4933.

**Limits.** This is the limit of large Z, not a calculation of neutral nitrogen. To first order the intervals of neutral nitrogen are far off: ²D−⁴S comes out as 0.221 Hartree against 0.088 observed. In neutral nitrogen, adding 2p⁵ alone also overshoots: the energies of a [minimal configuration model](https://arxiv.org/abs/0905.1236) give 0.28. The closeness of 0.500 to 0.4933 for nitrogen is therefore not a verification. The proper test is ions that also have seven electrons; see below.

The energies in this limit are not new; [Friesecke and Goddard](https://arxiv.org/abs/0807.0628) have computed them. That configuration mixing moves the interval ratios away from Slater's values was discussed for oxygen ions by [Hartree and Swirles (1937)](https://doi.org/10.1017/S0305004100019587).

### Testing with ions

The 3p³ shell of phosphorus and ions such as S⁺ can be treated in the same way, but n = 3 also has 3d, so all states of five electrons in 3s, 3p and 3d must be solved together. The limit is **0.5952**.

Spin–orbit coupling must first be removed from the observed values. The method is the diagonal sum of Rule 6: within p³, J = 5/2 has only ²D and J = 1/2 has only ²P, so one-electron spin–orbit coupling does not affect them, while the three levels with J = 3/2 push one another but keep their sum.

| 2p³ | N | O⁺ | F²⁺ | Ne³⁺ | Na⁴⁺ | Mg⁵⁺ | Si⁷⁺ | S⁹⁺ | Ar¹¹⁺ | Ca¹³⁺ | Fe¹⁹⁺ | Limit |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Ratio | 0.500 | 0.510 | 0.513 | 0.515 | 0.516 | 0.517 | 0.520 | 0.523 | 0.528 | 0.534 | 0.559 | 0.4933 |

| 3p³ | P | S⁺ | Cl²⁺ | Ar³⁺ | Fe¹¹⁺ | Limit |
| --- | --- | --- | --- | --- | --- | --- |
| Ratio | 0.646 | 0.648 | 0.647 | 0.644 | 0.635 | 0.5952 |

- **What agrees:** no ion returns to 0.667 as Z grows. The deviation is large for 2p³ and small for 3p³, in the same order as the two limits, and from S⁺ onward 3p³ moves toward its limit.
- **What seems not to:** 2p³ does not move toward 0.4933. It rises slowly, to 0.559 at iron. The limit ignores relativity, whose effects grow with Z, so they are calculated separately below.

### The effect of relativity

For each ion the Dirac equation is solved, and all states of 2s²2p³ and 2p⁵ are diagonalized together, with the Coulomb and Breit interactions between electrons. The same program with the speed of light made ten thousand times larger gives the result without relativity. The difference of the two is the effect of relativity. There are no adjustable parameters.

| 2p³ | N | O⁺ | F²⁺ | Ne³⁺ | Na⁴⁺ | Mg⁵⁺ | Si⁷⁺ | S⁹⁺ | Ar¹¹⁺ | Ca¹³⁺ | Fe¹⁹⁺ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Observed | 0.500 | 0.510 | 0.513 | 0.515 | 0.516 | 0.517 | 0.520 | 0.523 | 0.528 | 0.534 | 0.559 |
| Effect of relativity | 0.000 | 0.002 | 0.003 | 0.004 | 0.005 | 0.007 | 0.011 | 0.016 | 0.022 | 0.029 | 0.056 |
| Remainder | 0.500 | 0.508 | 0.510 | 0.511 | 0.510 | 0.510 | 0.509 | 0.507 | 0.506 | 0.506 | 0.503 |

Once relativity is subtracted, the rise is gone: from the neon ion onward the ratio drifts down, in the direction of 0.4933. Neighbouring points often differ by only about 0.001, less than the change caused by another choice of orbitals, so what counts is the overall direction and not the order of every step.

There are two causes. Of the 0.056 at iron, about 0.021 comes from the first and about 0.035 from the second:

- **One-electron corrections act only indirectly.** Every state of one configuration has the same number of 2s and 2p electrons, so their energy corrections shift all states together and leave the intervals unchanged, while spin–orbit coupling is removed by the method above. With 2s²2p³ alone, one-electron corrections change the ratio by only 0.001. Nearly all their effect passes through 2p⁵: the correction is larger for 2s than for 2p, which moves 2p⁵ further away and weakens the mixing.
- **The Breit interaction changes the intervals directly.** It acts between two electrons and depends on their states, so it does not shift all states together. With 2s²2p³ alone, it changes the ratio by 0.041.

The share of the Breit interaction is large not because it is stronger than the one-electron corrections, but because most of the latter cancel.

The Breit interaction also depends on spin directions and moves the levels with J = 5/2 and J = 1/2. The method above therefore removes one-electron spin–orbit coupling but not this part. Of the 0.041 at iron, about 40% is a shift of the terms themselves, and about 60% comes from different shifts for different J. Observation and calculation are treated by the same method, so the subtraction still holds, but the observed 0.559 of iron in the table should not be read as a pure ratio of term intervals.

**Limits.** The model leaves out electron correlation beyond n = 2, so its own ratio is too low: 0.520 at iron against 0.559 observed, and further off for nitrogen. What can be relied on is the difference of the two calculations, not the ratio itself. The four excited levels of iron agree with observation to within 1.4%. With other choices of orbitals the effect at iron lies between 0.054 and 0.061, which does not change the conclusion. For the lightest cases, nitrogen to neon, the remainder still rises; that belongs to electron correlation and is not explained here.

Configuration mixing therefore accounts for the direction of the deviation and the order of its size, and relativity for the rise in heavy ions. Neither gives the value in each ion.

Levels are from [NIST ASD](https://physics.nist.gov/asd); see [`np3_ions.csv`](data/np3_ions.csv). In Ca⁵⁺ and Ti⁷⁺ the doublets have an undetermined common offset from ⁴S, so they are left out of the table.

*Python: `nitrogen_limit.py`, `np3_limit.py`, `np3_ions.py`, `np3_relativity.py`, `np3_magnetic.py`, `test_nitrogen_limit.py`, `test_np3.py`, checked against the energies of Friesecke and Goddard. This section has no Lean proof.*

## Generalization: how relativity distorts (x+y)ⁿ

Relativity changes neither the rule of expansion nor the number of codes. It changes **the weight of each line**.

### A weight on every y

Write (x+y)ⁿ as a product of n brackets, and multiply the y of bracket i by q to the power eᵢ:

> (x + y·q^e₁)(x + y·q^e₂) … (x + y·q^eₙ)

Each eᵢ is an integer that records how many units of energy the line gains. Setting q = 1 gives back (x+y)ⁿ. This is the same device as the markers t and z of Rule 6.

For spin–orbit coupling the unit is ζ/2. In a shell of angular momentum ℓ, 2ℓ+2 lines gain ℓ units each and 2ℓ lines lose ℓ+1 units each:

| Shell | Without relativity | With spin–orbit coupling |
| --- | --- | --- |
| p | (x+y)⁶ | (x+yq)⁴ (x+yq⁻²)² |
| d | (x+y)¹⁰ | (x+yq²)⁶ (x+yq⁻³)⁴ |
| f | (x+y)¹⁴ | (x+yq³)⁸ (x+yq⁻⁴)⁶ |

### The coefficients split

For the p shell, 1, 6, 15, 20, 15, 6, 1 becomes:

| Electrons | Coefficient |
| --- | --- |
| 1 | 4q + 2q⁻² |
| 2 | 6q² + 8q⁻¹ + q⁻⁴ |
| 3 | 4q³ + 12 + 4q⁻³ |
| 4 | q⁴ + 8q + 6q⁻² |
| 5 | 2q² + 4q⁻¹ |

The integers in each row still add up to 6, 15, 20, 15, 6. In general, two rows of Pascal's triangle are multiplied:

> coefficient of yᵏ = Σₐ C(2ℓ+2, a) · C(2ℓ, k−a) · q^( ℓa − (ℓ+1)(k−a) )

### Integers become decimals

When q is given a value, the coefficients are no longer integers. They are weighted sums, not numbers of codes. The distortion follows three rules:

1. **The first power cancels.** The eᵢ add up to 0, so near q = 1 there is no change of first order.
2. **The second order is again a binomial coefficient.** With q = exp(h) and h small,

   > C(n,k) → C(n,k) + ℓ(ℓ+1)(2ℓ+1) · C(n−2, k−1) · h²

   For the p shell the increases are 6, 24, 36, 24, 6 times h². The middle is distorted most, and the 1 at each end does not change.
3. **The left–right symmetry changes.** Exchanging all yin and yang replaces q by 1/q, so the 6 at one side no longer equals the 6 at the other. This is the form Rule 5 takes with relativity.

![Relativity regroups the six lines from 3+3 to 4+2, and the integer coefficients become weighted sums](docs/pictures/6_relativity_en.png)

Each block in the picture is one code, and its height is its weight. The number of blocks does not change; the heights do. The picture contains spin–orbit coupling only.

For nitrogen and some ions, take the distance from ⁴S to ²D as the ruler and let h be one unit divided by the ruler:

| | q | Coefficients |
| --- | --- | --- |
| Without relativity | 1 | 1, 6, 15, 20, 15, 6, 1 |
| N | 1.002 | 1, 6.000, 15.000, 20.000, 15.000, 6.000, 1 |
| S⁹⁺ | 1.051 | 1, 6.014, 15.058, 20.088, 15.059, 6.015, 1 |
| Ca¹³⁺ | 1.111 | 1, 6.06, 15.26, 20.40, 15.27, 6.07, 1 |
| Fe¹⁹⁺ | 1.285 | 1, 6.35, 16.50, 22.37, 16.64, 6.42, 1 |

The value of q depends on the choice of ruler and is not a constant of nature. The integer powers do not depend on it.

### Seen in the original codes

The original six lines are divided by spin into a lower and an upper half, 3+3. The new division is 4+2. Both describe the same 64 codes, and they are related as follows:

- Each line gains an integer of its own: 1, 0, −1 in the lower half and −1, 0, 1 in the upper half.
- There is one new arrow: a yang line of direction m in the lower half can flip to m+1 in the upper half. The square of its strength is (ℓ−m)(ℓ+m+1), which is always 2 in the p shell.
- After such flips the number of yang lines in each half is no longer fixed. Only the total angular momentum is conserved.

In the new group of four, the shares of the two spins follow from the addition rule of Pascal's triangle: 1, 3, 3, 1 = (1, 2, 1, 0) + (0, 1, 2, 1). The middle 3 = 2 + 1 gives 2/3 and 1/3.

### Other deformations

| Deformation | Method | Still a product? |
| --- | --- | --- |
| None | equal weights, (x+y)ⁿ | yes |
| Magnetic field (orbital part only) | weights m = ℓ, …, −ℓ; each half gives q-binomial coefficients | yes |
| Spin–orbit coupling | weights ℓ and −(ℓ+1) | yes |
| 2s and 2p together | the eight lines of n = 2 in a hydrogen-like ion, unit α²Z⁴/128: (x+yq⁻⁵)⁴ (x+yq⁻¹)⁴ | yes |
| Electron repulsion (Rule 4), Breit interaction | weights **between two lines** | no |

In the first four, the lines are independent and each contributes one bracket. The last cannot be split into n brackets. It must be computed code by code, and it has arrows, so a matrix must be solved.

A real atom has both spin–orbit coupling and electron repulsion. The first is simplest in 4+2 and the second in 3+3. No division makes both simple, so the levels must be solved together. Light atoms are close to 3+3, and heavier ones move toward 4+2. The table of coefficients above contains spin–orbit coupling only. It shows how the expansion is distorted and should not be read as energy levels.

**Limits.** The integer powers come from angular momentum; this is the known jj coupling in another notation. The size of ζ comes from the radial equation and the speed of light, which are outside these rules. Nor is relativity caused by the binomial expansion.

*Python: `weighted.py`, `test_weighted.py`, `np3_weights.py`, `make_pictures.py`. This section has no Lean proof.*

The physical content is that of standard quantum mechanics. What this document offers is a unified notation starting from (x+y)ⁿ, together with machine-checked proofs. It does not claim priority. Only the combinatorial form of the hexagrams is used, and the claim is that a method can be general, not that the ancients foresaw modern physics; see [Purpose](PURPOSE.en.md#about-the-hexagrams).

---

## Appendix: from SU(2) to SU(3)

(x+y)ⁿ is itself an object of group theory. The following is known mathematics, included to show where these rules sit.

### The same 2ⁿ codes can be read in two ways

| Reading | One line stands for | Group | The eight trigrams split into |
| --- | --- | --- | --- |
| Spin | the direction of one spin ½ | SU(2) acting on x and y | 4 + 2 + 2 |
| Occupation | whether one place holds an electron | SU(3) acting on the three places | 1 + 3 + 3̄ + 1 |

Rules 1 to 10 all use the **occupation** reading. The split 1 + 3 + 3̄ + 1 is the grouping 1, 3, 3, 1 by yang lines. Its total is also 8, but it is not the octet of SU(3), so it has nothing to do with the eight gluons.

### Spin reading: splitting by total spin

After like terms are collected, the n+1 terms of (x+y)ⁿ form one spin n/2. Without collecting, the 2ⁿ paths split into several total spins. The multiplicities are differences of neighbouring binomial coefficients:

> total spin n/2 − j occurs C(n, j) − C(n, j−1) times

For n = 6:

| Total spin | 3 | 2 | 1 | 0 |
| --- | --- | --- | --- | --- |
| States | 7 | 5 | 3 | 1 |
| Multiplicity | 1 | 5 | 9 | 5 |

The total is 7 + 25 + 27 + 5 = 64. Rule 6 reads spectral terms from a signed sum of four coefficients, which is the same method applied to L and S together.

### Three variables: SU(3)

Replace two variables by three, and (x+y+z)ⁿ corresponds to SU(3). Let x, y, z be the u, d, s quarks:

- After collecting like terms, (x+y+z)³ has 10 terms, the baryon decuplet.
- Without collecting there are 27 paths, which split as **27 = 10 + 8 + 8 + 1**.

The invariant of SU(2) is the 2×2 determinant [12]. The invariant of SU(3) is the 3×3 determinant, which is the final 1 above. In general (x₁+…+x_d)ⁿ corresponds to SU(d).

*Python: `test_invariants.py` checks the spin splitting (n = 1 to 14), the decomposition of 27, and 1, 3, 3, 1. This section has no Lean proof.*

*This section is a cross-reference to known mathematics. Rules 1 to 10 do not depend on it; it is in an appendix because it is not needed for the main text.*
