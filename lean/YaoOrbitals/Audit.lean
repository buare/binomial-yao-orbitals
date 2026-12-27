import YaoOrbitals.Energy
import YaoOrbitals.Terms
import YaoOrbitals.Table
import YaoOrbitals.Binomial
import YaoOrbitals.ClosedForm
/-! 列出主要定理用到的公理。只應出現 propext、Quot.sound 或 Classical.choice；
不應出現 `sorryAx` 或 `Lean.ofReduceBool`。 -/
open YaoOrbitals
#print axioms length_words
#print axioms mem_words
#print axioms nodup_words
#print axioms count_words
#print axioms ones_complement
#print axioms cross_eq_mul
#print axioms hexagram_energy
#print axioms top_weight_binomial
#print axioms p_from_binomials
#print axioms d_from_binomials
#print axioms f_from_binomials
#print axioms complement_p
#print axioms complement_d
#print axioms p_closed_form
#print axioms nitrogen_ratio
#print axioms manganese
#print axioms europium
#print axioms coeff_eq_count
#print axioms terms_p3
#print axioms terms_d3
#print axioms terms_f2
#print axioms codes_32
#print axioms period_starts
#print axioms regular_all_agree
#print axioms exceptions_agree
