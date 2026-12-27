import YaoOrbitals.Path

/-! # 第三部分：由展開式讀出譜項

把 y 改成 y·tᵐ·s^σ，某譜項 (L, S) 的個數等於四個係數的交錯和。 -/

namespace YaoOrbitals

/-- ℓ 殼層每一爻的 (m, 2σ)，下卦自旋向上，上卦自旋向下。 -/
def places (l : Nat) : List (Int × Int) :=
  let ms := (List.range (2 * l + 1)).map fun (i : Nat) => (l : Int) - (i : Int)
  ms.map (·, 1) ++ ms.map (·, -1)

/-- 展開式的係數：由各括號遞迴相乘，得到電子數 k、總 m、總 2σ 的路徑數。 -/
def coeff : List (Int × Int) → Nat → Int → Int → Nat
  | [], k, M, S => if k = 0 ∧ M = 0 ∧ S = 0 then 1 else 0
  | _ :: ps, 0, M, S => coeff ps 0 M S
  | (m, s) :: ps, k + 1, M, S => coeff ps (k + 1) M S + coeff ps k (M - m) (S - s)

/-- 一條路徑的總 m 與總 2σ。 -/
def sumM : List (Int × Int) → Word → Int
  | (m, _) :: ps, b :: bs => (if b then m else 0) + sumM ps bs
  | _, _ => 0

def sumS : List (Int × Int) → Word → Int
  | (_, s) :: ps, b :: bs => (if b then s else 0) + sumS ps bs
  | _, _ => 0

/-- **展開式的係數就是路徑的個數**：對任何殼層成立。 -/
theorem coeff_eq_count (ps : List (Int × Int)) (k : Nat) (M S : Int) :
    coeff ps k M S = ((words ps.length).filter
      (fun w => ones w == k && sumM ps w == M && sumS ps w == S)).length := by
  induction ps generalizing k M S with
  | nil =>
    simp only [coeff, words, List.length_nil, List.filter_cons, List.filter_nil, ones, sumM, sumS]
    by_cases h : k = 0 ∧ M = 0 ∧ S = 0
    · obtain ⟨rfl, rfl, rfl⟩ := h; simp
    · rw [if_neg h, if_neg]
      · rfl
      · simp only [Bool.and_eq_true, beq_iff_eq]; omega
  | cons p ps ih =>
    obtain ⟨m, s⟩ := p
    have h0 : ((fun w => ones w == k && sumM ((m, s) :: ps) w == M && sumS ((m, s) :: ps) w == S)
        ∘ fun w : Word => false :: w) = fun w => ones w == k && sumM ps w == M && sumS ps w == S := by
      funext w; simp [ones, sumM, sumS]
    simp only [List.length_cons, words, List.filter_append, List.filter_map, List.length_append,
      List.length_map, h0]
    cases k with
    | zero =>
      have h1 : ((fun w => ones w == 0 && sumM ((m, s) :: ps) w == M && sumS ((m, s) :: ps) w == S)
          ∘ fun w : Word => true :: w) = fun _ => false := by
        funext w; simp [ones]
      simp [h1, coeff, ih]
    | succ k =>
      have h1 : ((fun w => ones w == k + 1 && sumM ((m, s) :: ps) w == M && sumS ((m, s) :: ps) w == S)
          ∘ fun w : Word => true :: w)
          = fun w => ones w == k && sumM ps w == M - m && sumS ps w == S - s := by
        funext w
        rw [Bool.eq_iff_iff]
        simp only [Function.comp, ones, sumM, sumS, Bool.and_eq_true, beq_iff_eq, if_true]
        omega
      simp only [h1, coeff, ih]

/-- 譜項 (L, 2S) 在 ℓᵏ 中出現的次數。 -/
def mult (l k : Nat) (L S2 : Int) : Int :=
  let c := fun M S => (coeff (places l) k M S : Int)
  c L S2 - c (L + 1) S2 - c L (S2 + 2) + c (L + 1) (S2 + 2)

/-- 所有譜項，表示為 (2S, L, 次數)。 -/
def terms (l k : Nat) : List (Int × Int × Int) :=
  ((List.range (k + 1)).reverse.flatMap fun (s : Nat) =>
    (List.range (l * k + 1)).reverse.map fun (L : Nat) => ((s : Int), (L : Int), mult l k L s)).filter
      (fun t => t.2.2 != 0)

/-- p²：³P、¹D、¹S。 -/
theorem terms_p2 : terms 1 2 = [(2, 1, 1), (0, 2, 1), (0, 0, 1)] := by decide +kernel
/-- p³：⁴S、²D、²P。 -/
theorem terms_p3 : terms 1 3 = [(3, 0, 1), (1, 2, 1), (1, 1, 1)] := by decide +kernel
/-- d²：³F、³P、¹G、¹D、¹S。 -/
theorem terms_d2 : terms 2 2 = [(2, 3, 1), (2, 1, 1), (0, 4, 1), (0, 2, 1), (0, 0, 1)] := by decide +kernel
/-- d³：⁴F、⁴P、²H、²G、²F、²D（兩個）、²P。 -/
theorem terms_d3 : terms 2 3 =
    [(3, 3, 1), (3, 1, 1), (1, 5, 1), (1, 4, 1), (1, 3, 1), (1, 2, 2), (1, 1, 1)] := by decide +kernel
/-- f²：³H、³F、³P、¹I、¹G、¹D、¹S。 -/
theorem terms_f2 : terms 3 2 =
    [(2, 5, 1), (2, 3, 1), (2, 1, 1), (0, 6, 1), (0, 4, 1), (0, 2, 1), (0, 0, 1)] := by decide +kernel

end YaoOrbitals
