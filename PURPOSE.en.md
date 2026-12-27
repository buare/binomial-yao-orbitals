[中文](PURPOSE.md) | **English**

# Purpose

**Title:** From binomial expansion to Gaussian functions to the electrons of the periodic table  
**First author:** Chi-Tsung Chen (buare)  
**Computation and formalization assistance:** Claude (an AI model by Anthropic), not an author

## Motivation

The first author had long felt that the traditional hexagram-change diagram, in which twelve "waxing and waning" hexagrams (消息卦) govern the remaining ones, resembles the position of the transition elements in the periodic table. He could not find a way in.

Three observations changed this:

1. Gaussian functions are a basic tool for computing orbitals in quantum chemistry.
2. The coefficients of (x+y)ⁿ approach a Gaussian distribution as n grows.
3. If like terms are not collected, and x is written as 0 and y as 1, each path of the expansion is an n-yao code, that is, a stack of n solid or broken lines.

This led to a conjecture: the ancient notation of hexagram lines may be a ready-made way to describe how electrons occupy orbitals.

## Why pictures

Newtonian mechanics can be understood by imagining particles colliding. In quantum mechanics and quantum chemistry, students mostly meet matrices, functions and repeated numerical trials, and it is hard to see in the mind what is happening.

The author's view is that what quantum mechanics often lacks is not equations but a concrete way of thinking. Feynman diagrams turn pictures into algorithms. This work goes the other way and **turns algorithms into pictures**: a code is where the electrons stand, an arrow is a collision of electrons, and a level is the balance of collisions.

## Place in history

This work uses two old roads, and both start from determinants.

- **Clebsch and Gordan (1860s)** studied algebraic invariants: what stays the same however the variables are changed? The Clebsch–Gordan coefficients, later used to combine angular momenta, are named after them. Rule 3 follows this road.
- **Slater (1929)** wrote many-electron states as determinants: what changes sign when two electrons are exchanged? The abstract of his paper [*The Theory of Complex Spectra*](https://doi.org/10.1103/PhysRev.34.1293) opens by stating that atomic spectra are treated without group theory. Rules 4, 6 and 10 follow this road, and one code corresponds to one Slater determinant.

Counting out spectra with 0s and 1s is closer to the spirit of Slater: **do not begin with abstract group theory, but compute spectra from things that can be counted.** Group theory is still useful, because it explains why the rules hold. A beginner can learn to count first and learn the reasons afterwards.

## Aims

To extract from an ancient combinatorial form the part that can be stated rigorously:

1. **Derive:** start from (x+y)ⁿ and obtain rules shared by the s, p, d and f shells.
2. **Simplify:** make the rules as few and as short as possible, so that hand calculation replaces table lookup wherever it can.
3. **Verify:** prove the mathematical part in Lean 4, and compare the physical part with public atomic data.
4. **Rewrite the periodic table:** give each of the 118 elements a code, and state what a code can and cannot determine.
5. **Draw pictures:** let students see where energy levels and chemical bonds come from without working through matrices.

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
