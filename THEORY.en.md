[中文](THEORY.md) | **English**

# From (x+y)ⁿ to the periodic table: nine rules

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

Rule 1 is pure combinatorics. Rule 2 uses the Pauli principle and electron spin. Rules 3 to 7 are mathematical results, given that electrons repel by the Coulomb force and only a single shell is considered. Rules 8 and 9 are empirical and have exceptions.

---

## Rule 1: each path of the expansion is a code

Without collecting terms, (x+y)² is xx + xy + yx + yy. Write x as 0 (yin, an empty place) and y as 1 (yang, an electron), and this becomes 00, 01, 10, 11.

- (x+y)ⁿ has 2ⁿ paths. They are exactly all the n-yao codes, with no repeats.
- C(n,k) codes have k yang lines. This is the coefficient obtained by collecting like terms.

For n = 6 these are the sixty-four hexagrams, grouped by yang lines as 1, 6, 15, 20, 15, 6, 1.

Here 0 and 1 are symbols, not values to substitute. Setting x=0 and y=1 numerically would only give (x+y)ⁿ = 1.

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

Together p, d and f have 34 weights and 86 pair values. All 120 integers come from this one formula. It is equivalent to the 3j symbols of quantum mechanics and is not new physics. Its advantage is that it needs only Pascal's triangle.

*Lean: `p_from_binomials`, `d_from_binomials`, `f_from_binomials`, `top_weight_binomial`. Python also checks the values against 3j symbols.*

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

**A full half-code has w = 0.** The weights of every order sum to 0. Once the lower half is full, the first electron in the upper half has zero cross energy with it. Nitrogen (111000) and oxygen (111100) both have repulsion energy −15: the third electron lowers the energy by 10 F₂, but the fourth does not lower it further. This is the main reason why oxygen has a lower ionization energy than nitrogen.

*Lean: `cross_eq_mul` holds for any weights and any length; `hexagram_energy` covers all 64 hexagrams.*

## Rule 5: the complementary code differs by a constant

Swap yin and yang everywhere, and k electrons become n−k electrons, that is, holes. The change in energy depends only on k, not on which code it is:

| Shell | E(complement) − E(code) |
| --- | --- |
| p | 10(k−3) F₂ |
| d | 14(k−5) F₂ + 126(k−5) F₄ |
| f | 60(k−7) F₂ + 198(k−7) F₄ + 1716(k−7) F₆ |

Each shell therefore needs computing only up to half filling. The other half has a spectrum of exactly the same shape.

*Lean: `ones_complement` (all n), `complement_p`, `complement_d`. For f, Python checks all 16,384 codes.*

## Rule 6: add labels and read off the spectral terms

In each bracket replace y by y·tᵐ·zˢ, where m is the orientation of that line and s is its spin (+1 up, −1 down). After expansion, the coefficient c(M, S) of yᵏ·tᴹ·zˢ is the number of codes with total orientation M and total spin S.

The number of spectral terms (L, S) is a signed sum of four coefficients. Here S is counted in units of one half:

> c(L, S) − c(L+1, S) − c(L, S+2) + c(L+1, S+2)

| Configuration | Terms |
| --- | --- |
| p² | ³P, ¹D, ¹S |
| p³ | ⁴S, ²D, ²P |
| d² | ³F, ³P, ¹G, ¹D, ¹S |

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

- s, p, d and f have 2+6+10+14 = **32 codes** in total, enough for all 118 elements. Elements of the same group share a code.
- A new period starts at the first electron of each s shell. The starting points are 1, 3, 11, 19, 37, 55, 87.

Comparison with the observed ground states of elements 1–102:

| | Count | Correct from one code |
| --- | --- | --- |
| Filled in order | 83 | 83 |
| Exceptional configurations (such as Cr, Cu) | 19 | 1 (Rh) |

*Lean: `codes_32`, `period_starts`, `regular_all_agree`, `exceptions_agree`. Lean proves that the comparison holds; the observed data themselves are inputs.*

---

## Where the Gaussian function appears

The same binomial coefficients have two limits, which must not be confused.

1. **Counting codes.** C(n,k)/2ⁿ approaches the normal distribution, where k is the number of yang lines.
2. **The shape of an orbital.** √(C(n,k)/2ⁿ) approaches exp(−x²/4), with x = (2k−n)/√n. This is the shape, along one direction, of the s-type Gaussian orbital of quantum chemistry. Multiplying by x gives the p type. Here k is a **position**, not a number of electrons.

| n | s-type overlap | p-type overlap |
| --- | --- | --- |
| 6 | 0.999753 | 0.999665 |
| 50 | 0.999991 | 0.999918 |
| 1000 | 1.000000 | 1.000000 |

Rules 3 to 7 use exact binomial coefficients, not the Gaussian approximation. This section is a numerical check and has not been proved in Lean.

## What these rules cannot determine

- **The size of the energies.** F₂, F₄ and F₆ must come from experiment or a radial equation. The rules give only the integers in front of them.
- **When to change shells.** The order in Rule 9 is an input, and 19 exceptional elements do not follow it.
- **Details of heavy elements.** Spin–orbit coupling is not included.
- **Deviations from experiment.** The 2 : 3 ratio (0.667) of Rule 7 is a single-configuration approximation. The observed value is 0.648 for phosphorus and only 0.500 for nitrogen.

The physical content is that of standard quantum mechanics. What this document offers is a unified notation starting from (x+y)ⁿ, together with machine-checked proofs. It does not claim priority, and it does not derive quantum mechanics from the I Ching.
