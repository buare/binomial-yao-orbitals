/-! # 第一部分：(x+y)ⁿ 的路徑就是 n 爻卦

`false` 是 x（陰爻、空位），`true` 是 y（陽爻、電子）。
這一檔的定理對所有 n 成立，不是逐一計算。 -/

namespace YaoOrbitals

/-- 卦：由初爻起的二元字串。 -/
abbrev Word := List Bool

/-- (x+y)ⁿ 不合併同類項的全部展開路徑。 -/
def words : Nat → List Word
  | 0 => [[]]
  | n + 1 => (words n).map (false :: ·) ++ (words n).map (true :: ·)

/-- 陽爻數，即電子數。 -/
def ones : Word → Nat
  | [] => 0
  | b :: w => (if b then 1 else 0) + ones w

/-- 二項式係數，以巴斯卡遞迴定義。 -/
def choose : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => choose n k + choose n (k + 1)

/-- 路徑共有 2ⁿ 條。 -/
theorem length_words (n : Nat) : (words n).length = 2 ^ n := by
  induction n with
  | zero => rfl
  | succ n ih => simp [words, ih, Nat.pow_succ]; omega

/-- 每一個 n 爻卦都是一條路徑，反之亦然。 -/
theorem mem_words (n : Nat) (w : Word) : w ∈ words n ↔ w.length = n := by
  induction n generalizing w with
  | zero => simp [words]
  | succ n ih =>
    cases w with
    | nil => simp [words]
    | cons b t => cases b <;> simp [words, ih]

/-- 路徑兩兩不同。 -/
theorem nodup_words (n : Nat) : (words n).Nodup := by
  induction n with
  | zero => simp [words]
  | succ n ih =>
    have inj : ∀ b : Bool, ((words n).map (b :: ·)).Nodup := by
      intro b
      refine List.Pairwise.map _ ?_ ih
      intro x y hne h
      exact hne (List.cons.inj h).2
    refine List.nodup_append.2 ⟨inj false, inj true, ?_⟩
    intro x hx y hy hxy
    obtain ⟨u, _, rfl⟩ := List.mem_map.1 hx
    obtain ⟨v, _, rfl⟩ := List.mem_map.1 hy
    exact absurd (List.cons.inj hxy).1 (by decide)

/-- 有 k 個陽爻的 n 爻卦恰有 C(n,k) 個。 -/
theorem count_words (n k : Nat) :
    ((words n).filter (fun w => ones w == k)).length = choose n k := by
  induction n generalizing k with
  | zero => cases k <;> simp [words, ones, choose]
  | succ n ih =>
    have h0 : ((fun w => ones w == k) ∘ fun w : Word => false :: w) = fun w => ones w == k := by
      funext w; simp [ones]
    cases k with
    | zero =>
      have h1 : ((fun w => ones w == 0) ∘ fun w : Word => true :: w) = fun _ => false := by
        funext w; simp [ones]
      have := ih 0
      simp only [words, List.filter_append, List.filter_map, List.length_append, List.length_map, h0, h1]
      simp [this, choose]
    | succ k =>
      have h1 : ((fun w => ones w == k + 1) ∘ fun w : Word => true :: w) = fun w => ones w == k := by
        funext w
        have e : ((1 + ones w == k + 1) = (ones w == k)) := by
          rw [Bool.eq_iff_iff]; simp only [beq_iff_eq]; omega
        simpa [ones] using e
      simp only [words, List.filter_append, List.filter_map, List.length_append, List.length_map, h0, h1, ih, choose]
      omega

/-- 錯卦（陰陽全換）把電子換成電洞：k 變成 n − k。 -/
theorem ones_complement (w : Word) : ones (w.map (!·)) + ones w = w.length := by
  induction w with
  | nil => rfl
  | cons b t ih => cases b <;> simp [ones] <;> omega

/-- 六十四卦的分布。 -/
example : (List.range 7).map (choose 6) = [1, 6, 15, 20, 15, 6, 1] := by decide

end YaoOrbitals
