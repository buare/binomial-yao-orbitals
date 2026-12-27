import YaoOrbitals.Path

/-! # 規則四：電子互斥能的短公式

`same*` 與 `w*` 是 Slater–Condon 積分的整數係數，單位為 F₂、F₄、F₆。
它們不是額外的輸入：`Binomial.lean` 證明每一個都由二項式係數算出，
`python/tests/test_coulomb.py` 再以 3j 符號核對。這一檔證明短公式等於逐對相加。 -/

namespace YaoOrbitals

abbrev Mat := List (List Int)

def b2i (b : Bool) : Int := if b then 1 else 0

/-- 權重總和 w(卦)。 -/
def wsum : List Int → Word → Int
  | x :: xs, b :: bs => b2i b * x + wsum xs bs
  | _, _ => 0

/-- 一個卦內逐對相加（只取 i < j）。 -/
def pairs : Mat → Word → Int
  | row :: rows, b :: bs => b2i b * wsum (row.drop (row.length - bs.length)) bs + pairs rows bs
  | _, _ => 0

/-- 上下卦之間逐對相加，每對的值是 xᵢ·xⱼ。 -/
def cross (ws : List Int) : List Int → Word → Word → Int
  | x :: xs, b :: bs, up => b2i b * wsum (ws.map (x * ·)) up + cross ws xs bs up
  | _, _, _ => 0

theorem wsum_scale (x : Int) (ws : List Int) (u : Word) :
    wsum (ws.map (x * ·)) u = x * wsum ws u := by
  induction ws generalizing u with
  | nil => simp [wsum]
  | cons y ys ih =>
    cases u with
    | nil => simp [wsum]
    | cons b bs => simp only [List.map_cons, wsum, ih, Int.mul_add, Int.mul_left_comm]

/-- **因式分解定理**：對任何軌域、任何權重，跨卦的逐對總和等於 w(下卦)·w(上卦)。 -/
theorem cross_eq_mul (ws xs : List Int) (lo up : Word) :
    cross ws xs lo up = wsum xs lo * wsum ws up := by
  induction xs generalizing lo with
  | nil => simp [cross, wsum]
  | cons x xs ih =>
    cases lo with
    | nil => simp [cross, wsum]
    | cons b bs => simp only [cross, wsum, ih, wsum_scale, Int.add_mul, Int.mul_assoc]

/-- 一階互斥的能量：下卦、上卦各自成對，加上跨卦。 -/
def energy (same : Mat) (w : List Int) (lo up : Word) : Int :=
  pairs same lo + pairs same up + wsum w lo * wsum w up

def wp2 : List Int := [1, -2, 1]
def samep2 : Mat := [[0, -5, -5], [-5, 0, -5], [-5, -5, 0]]

def wd2 : List Int := [-2, 1, 2, 1, -2]
def samed2 : Mat := [[0, -8, -8, -2, 4], [-8, 0, 1, -5, -2], [-8, 1, 0, 1, -8], [-2, -5, 1, 0, -8], [4, -2, -8, -8, 0]]

def wd4 : List Int := [1, -4, 6, -4, 1]
def samed4 : Mat := [[0, -9, -9, -39, -69], [-9, 0, -54, -24, -39], [-9, -54, 0, -54, -9], [-39, -24, -54, 0, -9], [-69, -39, -9, -9, 0]]

def wf2 : List Int := [-5, 0, 3, 4, 3, 0, -5]
def samef2 : Mat := [[0, -25, -25, -20, -15, 0, 25], [-25, 0, -15, -20, 0, 0, 0], [-25, -15, 0, 10, -15, 0, -15], [-20, -20, 10, 0, 10, -20, -20], [-15, 0, -15, 10, 0, -15, -25], [0, 0, 0, -20, -15, 0, -25], [25, 0, -15, -20, -25, -25, 0]]

def wf4 : List Int := [3, -7, 1, 6, 1, -7, 3]
def samef4 : Mat := [[0, -51, -51, -45, -39, -21, 9], [-51, 0, -39, -45, -21, -21, -21], [-51, -39, 0, -9, -39, -21, -39], [-45, -45, -9, 0, -9, -45, -45], [-39, -21, -39, -9, 0, -39, -51], [-21, -21, -21, -45, -39, 0, -51], [9, -21, -39, -45, -51, -51, 0]]

def wf6 : List Int := [-1, 6, -15, 20, -15, 6, -1]
def samef6 : Mat := [[0, -13, -13, -104, -195, -468, -923], [-13, 0, -195, -104, -468, -468, -468], [-13, -195, 0, -650, -195, -468, -195], [-104, -104, -650, 0, -650, -104, -104], [-195, -468, -195, -650, 0, -195, -13], [-468, -468, -468, -104, -195, 0, -13], [-923, -468, -195, -104, -13, -13, 0]]

/-- p 殼層：同卦內每對陽爻固定為 −5。 -/
theorem samep_const : ∀ t ∈ words 3, pairs samep2 t = -5 * (choose (ones t) 2 : Int) := by decide

/-- **六爻短公式**：能量 = −5·(同卦陽爻對數) + w(下)·w(上)，對全部 64 卦成立。 -/
theorem hexagram_energy (lo up : Word) (hl : lo.length = 3) (hu : up.length = 3) :
    energy samep2 wp2 lo up
      = -5 * ((choose (ones lo) 2 : Int) + (choose (ones up) 2 : Int)) + wsum wp2 lo * wsum wp2 up := by
  have a := samep_const lo ((mem_words 3 lo).2 hl)
  have b := samep_const up ((mem_words 3 up).2 hu)
  simp only [energy, a, b]; omega

/-- 正負交錯的二項式係數。 -/
def altBinom (n : Nat) : List Int :=
  (List.range (n + 1)).map fun i => (if i % 2 == 0 then 1 else -1) * (choose n i : Int)

/-- 最高階互斥的權重就是交錯二項式：p、d、f 分別是二、四、六次方。 -/
theorem top_weight_binomial :
    wp2 = altBinom 2 ∧ wd4 = altBinom 4 ∧ wf6 = (altBinom 6).map (-1 * ·) := by decide

def T : Bool := true
def F : Bool := false

/-! ## 氮 p³ -/
def tai := energy samep2 wp2 [T, T, T] [F, F, F]
def guimei := energy samep2 wp2 [T, T, F] [T, F, F]
def feng := energy samep2 wp2 [T, F, T] [T, F, F]
def jie := energy samep2 wp2 [T, T, F] [F, T, F]

theorem nitrogen : tai = -15 ∧ guimei = -6 ∧ feng = -3 ∧ jie = -3 := by decide

/-- ⁴S = 泰，²D = 歸妹，²P = 豐 + 節 − ²D；(²P−²D):(²D−⁴S) = 2:3。 -/
theorem nitrogen_ratio :
    let s := tai; let d := guimei; let p := feng + jie - guimei
    p = 0 ∧ 3 * (p - d) = 2 * (d - s) := by decide

/-! ## 錳 d⁵ 與銪 f⁷ 的基態 -/
def full (n : Nat) : Word := List.replicate n T
def none' (n : Nat) : Word := List.replicate n F

theorem manganese : energy samed2 wd2 (full 5) (none' 5) = -35
    ∧ energy samed4 wd4 (full 5) (none' 5) = -315
    ∧ energy samed2 wd2 [T,T,T,T,F] [T,F,F,F,F] = -25
    ∧ energy samed4 wd4 [T,T,T,T,F] [T,F,F,F,F] = -190 := by decide

theorem europium : energy samef2 wf2 (full 7) (none' 7) = -210
    ∧ energy samef4 wf4 (full 7) (none' 7) = -693
    ∧ energy samef6 wf6 (full 7) (none' 7) = -6006 := by decide

end YaoOrbitals
