import YaoOrbitals.Path

/-! # 第四部分：以最後填入殼層的卦重排週期表

填充次序（先 n+ℓ、後 n）是公理 A3；洪德規則是公理 A4。
`observed` 與 `exceptions` 是實測資料，不是推導結果。 -/

namespace YaoOrbitals

/-- 殼層 (n, ℓ)，依 n+ℓ 再依 n 排序。 -/
def shells : List (Nat × Nat) :=
  (List.range 9).flatMap fun t =>
    (List.range (t + 1)).filterMap fun n =>
      if n ≥ 1 ∧ t - n < n ∧ t - n ≤ 3 then some (n, t - n) else none

/-- 元素 = (主量子數, ℓ, 陽爻數)。 -/
def elements : List (Nat × Nat × Nat) :=
  shells.flatMap fun (n, l) => (List.range (2 * (2 * l + 1))).map fun k => (n, l, k + 1)

/-- 原子序 Z 的元素。 -/
def element (Z : Nat) : Option (Nat × Nat × Nat) := elements[Z - 1]?

/-- 由初爻往上填的卦。 -/
def code (l k : Nat) : Word :=
  List.replicate k true ++ List.replicate (2 * (2 * l + 1) - k) false

theorem shells_order : shells =
    [(1,0),(2,0),(2,1),(3,0),(3,1),(4,0),(3,2),(4,1),(5,0),(4,2),(5,1),(6,0),(4,3),(5,2),(6,1),(7,0),
     (5,3),(6,2),(7,1),(8,0)] := by decide +kernel

theorem ones_replicate_append (k j : Nat) :
    ones (List.replicate k true ++ List.replicate j false) = k := by
  induction k with
  | zero => induction j with
    | zero => rfl
    | succ j ih => simpa [List.replicate_succ, ones] using ih
  | succ k ih => simp [List.replicate_succ, ones, ih]; omega

/-- 卦的陽爻數就是殼層的電子數。 -/
theorem ones_code (l k : Nat) : ones (code l k) = k := ones_replicate_append _ _

/-- 118 個元素只用到 32 種卦。 -/
theorem codes_32 :
    (((elements.take 118).map fun (_, l, k) => code l k).eraseDups).length = 32 := by decide +kernel

/-- s 殼層起點給出週期長度 2, 8, 8, 18, 18, 32, 32。 -/
def periodStarts : List Nat :=
  (List.range elements.length).filterMap fun i =>
    match elements[i]? with
    | some (_, 0, 1) => some (i + 1)
    | _ => none

theorem period_starts : periodStarts = [1, 3, 11, 19, 37, 55, 87, 119] := by decide +kernel

/-- 氮是泰 111000；鐵是 1111110000；銪是 11111110000000。 -/
theorem samples :
    element 7 = some (2, 1, 3) ∧ element 26 = some (3, 2, 6) ∧ element 63 = some (4, 3, 7)
      ∧ code 1 3 = [true, true, true, false, false, false] := by decide +kernel

/-- 由單一卦依洪德規則讀出 (2S, L, 2J)。 -/
def hund (l k : Nat) : Nat × Nat × Nat :=
  let h := 2 * l + 1
  let up := min k h
  let dn := k - up
  let mag := fun (c : Nat) => c * (h - c) / 2
  let S2 := up - dn
  let L := if k ≤ h then mag up else mag dn
  let J2 := if k ≤ h then (if 2 * L ≥ S2 then 2 * L - S2 else S2 - 2 * L) else 2 * L + S2
  (S2, L, J2)

/-- 1–102 號的實測基態 (2S, L, 2J)。 -/
def observed : List (Nat × Nat × Nat) :=
  [(1,0,1), (0,0,0), (1,0,1), (0,0,0), (1,1,1), (2,1,0), (3,0,3), (2,1,4), (1,1,3), (0,0,0), (1,0,1), (0,0,0), (1,1,1), (2,1,0), (3,0,3), (2,1,4), (1,1,3), (0,0,0), (1,0,1), (0,0,0), (1,2,3), (2,3,4), (3,3,3), (6,0,6), (5,0,5), (4,2,8), (3,3,9), (2,3,8), (1,0,1), (0,0,0), (1,1,1), (2,1,0), (3,0,3), (2,1,4), (1,1,3), (0,0,0), (1,0,1), (0,0,0), (1,2,3), (2,3,4), (5,2,1), (6,0,6), (5,0,5), (4,3,10), (3,3,9), (0,0,0), (1,0,1), (0,0,0), (1,1,1), (2,1,0), (3,0,3), (2,1,4), (1,1,3), (0,0,0), (1,0,1), (0,0,0), (1,2,3), (0,4,8), (3,6,9), (4,6,8), (5,5,5), (6,3,0), (7,0,7), (8,2,4), (5,5,15), (4,6,16), (3,6,15), (2,5,12), (1,3,7), (0,0,0), (1,2,3), (2,3,4), (3,3,3), (4,2,0), (5,0,5), (4,2,8), (3,3,9), (2,2,6), (1,0,1), (0,0,0), (1,1,1), (2,1,0), (3,0,3), (2,1,4), (1,1,3), (0,0,0), (1,0,1), (0,0,0), (1,2,3), (2,3,4), (3,7,11), (4,8,12), (5,8,11), (6,3,0), (7,0,7), (8,2,4), (5,5,15), (4,6,16), (3,6,15), (2,5,12), (1,3,7), (0,0,0)]

/-- 實際排布與依序填入不同的元素（1–102 號）。 -/
def exceptions : List Nat := [24, 29, 41, 42, 44, 45, 46, 47, 57, 58, 64, 78, 79, 89, 90, 91, 92, 93, 96]

/-- 第 Z 號元素的預測是否等於實測。 -/
def agrees (Z : Nat) : Bool :=
  match element Z, observed[Z - 1]? with
  | some (_, l, k), some o => hund l k == o
  | _, _ => false

def Zs : List Nat := (List.range 102).map (· + 1)

theorem data_size : observed.length = 102 ∧ exceptions.length = 19 := by decide +kernel

/-- **83 個全對**：依序填入的元素，單憑一卦就得到實測基態。 -/
theorem regular_all_agree :
    (Zs.filter (fun Z => !exceptions.contains Z)).length = 83
      ∧ ∀ Z ∈ Zs, exceptions.contains Z = false → agrees Z = true := by decide +kernel

/-- 例外元素中只有銠（45）碰巧相符。 -/
theorem exceptions_agree : exceptions.filter agrees = [45] := by decide +kernel

end YaoOrbitals
