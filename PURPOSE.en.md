[中文](PURPOSE.md) | **English**

# Purpose

**Title:** From binomial expansion to Gaussian functions to the electrons of the periodic table  
**First author:** Chi-Tsung Chen (buare)  
**Computation and formalization assistance:** Claude (an AI model by Anthropic), not an author

## About the hexagrams

This work uses only the combinatorial form of the hexagrams: two states, placed in order, changed line by line. It does not use the hexagram or line texts, and it has nothing to do with telling fortunes.

Set fortune-telling aside, and the sixty-four hexagrams leave a fact that anyone can check. Grouped by the number of yang lines, they count 1, 6, 15, 20, 15, 6, 1, which are the coefficients of (x+y)⁶. When yin and yang are equally likely, the number of yang lines follows the binomial distribution, and with more lines it approaches the normal distribution.

| Yang lines | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Hexagrams | 1 | 6 | 15 | 20 | 15 | 6 | 1 |
| Divided by 64 | 1.6% | 9.4% | 23.4% | 31.3% | 23.4% | 9.4% | 1.6% |
| Normal distribution | 1.6% | 8.6% | 23.3% | 32.6% | 23.3% | 8.6% | 1.6% |

Scaling the total to 1 is the same step as in modern probability, and the same as in the probability interpretation of quantum mechanics: when six spins ½ all point in a horizontal direction, this row gives the probability of finding k of them up. The difference is that quantum mechanics adds amplitudes before squaring, so interference is also possible. Coins and yarrow stalks have none.

This row of numbers was already written down in two places in Song-dynasty China:

- **In the study of the I Ching:** the [hexagram-change diagram (卦變圖)](https://zh.wikisource.org/wiki/%E5%91%A8%E6%98%93%E6%9C%AC%E7%BE%A9_(%E5%9B%9B%E5%BA%AB%E5%85%A8%E6%9B%B8%E6%9C%AC)/%E5%BA%8F) in Zhu Xi's *Zhouyi Benyi* (Zhu Xi, 1130–1200) groups the hexagrams by their yin and yang lines and states that there are six with one, fifteen with two, and twenty with three.
- **In mathematics:** the triangle of Jia Xian (11th century), recorded by Yang Hui in 1261, lists the [binomial coefficients from power zero to power six](https://mathseed.ntue.edu.tw/resoures/96/970122-25-11.pdf). Its last row is 1, 6, 15, 20, 15, 6, 1, and it was used to extract higher roots.

**In practice the ancients used a procedure in which yin and yang were equally likely, and the study of the I Ching and mathematics each arrived at the same row of numbers.** In the Qing dynasty these two lines were joined, and more than once (for all of the following see [Bréard 2024](https://doi.org/10.3726/ZhouyiStudies11_171)):

- **Chen Houyao (陳厚耀, 1648–1722), *Cuozong fayi*** already took the lines of a hexagram as an abstract model for combinatorial problems, stacking one line at a time and multiplying 2 × 2 × … up to 2⁶ = 64, and stated plainly that the *Nine Chapters* lacked any method of this kind.
- **Wang Lai (汪萊, 1768–1813), *Dijian shuli* (1799)** studied combinations with hexagram figures as his model, without limiting them to six lines. He obtained the total number of line mutations of one hexagram, C¹₆ + … + C⁶₆ = 63, by the recursion Sₖ = 2Sₖ₋₁ + 1.
- **Jiao Xun (焦循, 1763–1820), *Jiajian chengchu shi* (1797)** went furthest. He read

  (a+b)⁶ = 1a⁶ + 6a⁵b + 15a⁴b² + 20a³b³ + 15a²b⁴ + 6ab⁵ + 1b⁶

  directly as the number of ways a hexagram can mutate: starting from six Jia lines (Qian), zero mutated lines in one way, one in six ways, two in fifteen ways, and so on, and from this he produced an ordering of the 64 hexagrams. His own note reads "this carries the signification of hexagrams which end with 64".

**That is the layering by number of yang lines that this package uses, and Jiao Xun had already produced it from the binomial coefficients in 1797.** So neither "the lines of a hexagram are combinations" nor "group them by the number of yang lines" originates here. This work starts from the hexagram-change diagram and carries that line further, to Gaussian functions and electron occupation, and formalizes it.

Bréard also notes where they stopped: Wang Lai and Jiao Xun were close friends, yet Wang never connected his own calculation to the arithmetic triangle, neither text contains 1023 = 2¹⁰ − 1 or any generalization such as Sₙ = 2ⁿ − 1, and neither normalizes the coefficients into probabilities.

A form is neither right nor wrong; it only fits a use well or badly. Aristotle's physics was overturned, but his logical forms passed through Boolean algebra and became the basis of circuits and computers, and Boole knew nothing of circuits. The ancient Greeks knew nothing of electrons, but atomism left behind the habit of breaking things into basic units. In the same way, the ancients knew nothing of quantum mechanics, yet the way electrons occupy orbitals happens to be one that the form of the hexagrams can represent, compute and teach.

The claim here is that **a method can be general**, not that the ancients foresaw modern physics. The formal part is checked by proof, claims about nature are tested against measurement, and the cases that fail are listed as they are.

## Motivation

The first author had long felt that the traditional hexagram-change diagram, in which twelve "waxing and waning" hexagrams (消息卦) govern the remaining ones, resembles the position of the transition elements in the periodic table. He could not find a way in.

Three observations changed this:

1. Gaussian functions are a basic tool for computing orbitals in quantum chemistry.
2. The coefficients of (x+y)ⁿ approach a Gaussian distribution as n grows.
3. If like terms are not collected, and x is written as 0 and y as 1, each path of the expansion is an n-yao code, that is, a stack of n solid or broken lines.

This led to a conjecture: the ancient notation of hexagram lines may be a ready-made way to describe how electrons occupy orbitals.

## Image, principle, number

The author draws the whole approach as one line:

```text
                     algebraic invariants
                              ↑
image (cells) ⟷ principle (expansion) ⟷ number (normalized coefficients → ratios of spectra or energies)
                              ↓
                         group theory
```

The cells are only an image, a way to see where the electrons stand: a yang line is an electron and a yin line is an empty place. The real content comes after: **once the coefficients of the expansion are normalized they give ratios of energies, and these can be compared with measurement.** The bridge in the middle is the polynomial.

## Why pictures

Newtonian mechanics can be understood by imagining particles colliding. In quantum mechanics and quantum chemistry, students mostly meet matrices, functions and repeated numerical trials, and it is hard to see in the mind what is happening.

The author's view is that what quantum mechanics often lacks is not equations but a concrete way of thinking. Feynman diagrams turn pictures into algorithms. This work goes the other way and **turns algorithms into pictures**: a code is where the electrons stand, an arrow is a collision of electrons, and a level is the balance of collisions.

## Place in history

This work uses two old roads, and both start from determinants.

- **Clebsch and Gordan (1860s)** studied algebraic invariants: what stays the same however the variables are changed? The Clebsch–Gordan coefficients, later used to combine angular momenta, are named after them. Rule 3 follows this road.
- **Slater (1929)** wrote many-electron states as determinants: what changes sign when two electrons are exchanged? The abstract of his paper [*The Theory of Complex Spectra*](https://doi.org/10.1103/PhysRev.34.1293) opens by stating that atomic spectra are treated without group theory. Rules 4, 6 and 10 follow this road, and one code corresponds to one Slater determinant.

Counting out spectra with 0s and 1s is closer to the spirit of Slater: **do not begin with abstract group theory, but compute spectra from things that can be counted.** Group theory is still useful, because it explains why the rules hold. A beginner can learn to count first and learn the reasons afterwards.

## Aims

**The first step is translation, not the prediction of something new.** High-school and university students can enter quantum chemistry by asking whether a cell holds an electron. The calculation starts from the simplest algebra. Where it works, the pattern is studied; where it fails, the errors are listed and corrected step by step. This takes an old method as far as it goes. It is not meant to replace modern theory, and the text says where quantum mechanics has to take over.

More concretely, the aim is to extract from an ancient combinatorial form the part that can be stated rigorously:

1. **Derive:** start from (x+y)ⁿ and obtain rules shared by the s, p, d and f shells.
2. **Simplify:** make the rules as few and as short as possible, so that hand calculation replaces table lookup wherever it can.
3. **Verify:** prove the mathematical part in Lean 4, and compare the physical part with public atomic data.
4. **Rewrite the periodic table:** give each of the 118 elements a code, and state what a code can and cannot determine.
5. **Draw pictures:** let students see where energy levels and chemical bonds come from without working through matrices.
6. **Calculate until it fails:** estimate the first ionization energies of 118 elements with one set of rules, list every error, derive the corrections that work, and give the quantum-mechanical cause where none does.

The results are in [`THEORY.en.md`](THEORY.en.md).

## On human–AI collaboration

The author's view: humans have motives and make conjectures. A human proposed that hexagrams resemble the periodic table and kept asking. AI connected the two fields, carried out the bulk of the computation and checked each step. The roles differ, so AI need not be seen only in terms of replacement.

The division of work in this project was as follows:

| Work | Mainly done by |
| --- | --- |
| Original intuition, research direction, the question behind each turn | buare |
| The idea of binomial paths and of rearranging the periodic table by outermost electrons | buare |
| Derivation of formulas, numerical computation, Lean proofs, code | Claude |
| Finding counterexamples and correcting claims that failed | Proposed by Claude |
| Deciding what to adopt, and responsibility for the content | buare |

This is one case of collaboration. It shows that human questions could not be left out here, but a single case is not enough to draw conclusions about the job market as a whole.

## Closing

> Divination is probability that went unrecognized: reason wrapped in superstition.  
> Aristotle's physics became an authority that could not be questioned: reason turned into superstition.
