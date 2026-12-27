import YaoOrbitals.Energy

/-! # 規則三：互斥係數全部來自二項式係數

一卦有 h = 2ℓ+1 爻，第 a 爻（a = 0, …, 2ℓ）對應 (x+y)²ˡ 的第 a 項。令

  R(a,b) = Σₜ (−1)ᵗ C(2ℓ−k, t) · C(k, a−t) · C(k, b−t)

則第 k 階的爻權重 w 與同卦成對值 s 由下面兩式決定（c 是取最小整數的比例常數）：

  w(a) · C(2ℓ,a) = c · (−1)ᵃ · R(a,a)
  (w(a)·w(b) − s(a,b)) · C(2k,k+a−b) · C(2ℓ,a) · C(2ℓ,b) = c² · C(2k,k) · R(a,b)²   (a ≠ b)

這裡證明 `Energy.lean` 的六組整數表都滿足這兩式，所以整數表不是額外的輸入。 -/

namespace YaoOrbitals

/-- C(n, a−t)；a < t 時為 0。 -/
def chooseSub (n a t : Nat) : Int := if t ≤ a then (choose n (a - t) : Int) else 0

def sgn (t : Nat) : Int := if t % 2 == 0 then 1 else -1

def R (l k a b : Nat) : Int :=
  (List.range (2 * l - k + 1)).foldl
    (fun acc t => acc + sgn t * (choose (2 * l - k) t : Int) * chooseSub k a t * chooseSub k b t) 0

def at1 (w : List Int) (a : Nat) : Int := w.getD a 0
def at2 (s : Mat) (a b : Nat) : Int := at1 (s.getD a []) b

/-- 權重 w 與成對值 s 都由二項式係數決定。 -/
def fromBinomials (l k : Nat) (c : Int) (w : List Int) (s : Mat) : Bool :=
  (List.range (2 * l + 1)).all fun a =>
    (at1 w a * choose (2 * l) a == c * sgn a * R l k a a) &&
    (List.range (2 * l + 1)).all fun b =>
      a == b ||
      -- |a−b| > k 時沒有交換項
      (if a > b + k || b > a + k then at2 s a b == at1 w a * at1 w b else
      (at1 w a * at1 w b - at2 s a b) * choose (2 * k) (k + a - b) * choose (2 * l) a * choose (2 * l) b
        == c * c * choose (2 * k) k * (R l k a b * R l k a b))

theorem p_from_binomials : fromBinomials 1 2 1 wp2 samep2 = true := by decide +kernel
theorem d_from_binomials :
    fromBinomials 2 2 (-2) wd2 samed2 = true ∧ fromBinomials 2 4 1 wd4 samed4 = true := by decide +kernel
theorem f_from_binomials :
    fromBinomials 3 2 (-5) wf2 samef2 = true ∧ fromBinomials 3 4 3 wf4 samef4 = true
      ∧ fromBinomials 3 6 (-1) wf6 samef6 = true := by decide +kernel

/-! ## 規則五：錯卦只差一個與電子數成正比的常數 -/

def neg (w : Word) : Word := w.map (!·)

/-- E(錯卦) − E(卦) 只由電子數決定：p 是 10k−30。 -/
theorem complement_p : ∀ lo ∈ words 3, ∀ up ∈ words 3,
    energy samep2 wp2 (neg lo) (neg up) - energy samep2 wp2 lo up
      = 10 * ((ones lo + ones up : Nat) : Int) - 30 := by decide +kernel

/-- d 的兩階分別是 14k−70 與 126k−630。 -/
theorem complement_d : ∀ lo ∈ words 5, ∀ up ∈ words 5,
    energy samed2 wd2 (neg lo) (neg up) - energy samed2 wd2 lo up
        = 14 * ((ones lo + ones up : Nat) : Int) - 70
      ∧ energy samed4 wd4 (neg lo) (neg up) - energy samed4 wd4 lo up
        = 126 * ((ones lo + ones up : Nat) : Int) - 630 := by decide +kernel

end YaoOrbitals
