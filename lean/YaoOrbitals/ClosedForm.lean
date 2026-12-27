import YaoOrbitals.Energy
import YaoOrbitals.Terms

/-! # 規則七：p 殼層每個譜項的能量只看 k、L、S

2E = 20k − 5k² − 3L(L+1) − 3·2S(2S+2)，單位 F₂。
驗證方式是對角和：每個 (電子數, 總 m, 總 2σ) 之下，
全部卦的能量總和，等於含有該分量的各譜項能量總和。 -/

namespace YaoOrbitals

/-- 兩倍能量，避免分數；S2 = 2S。 -/
def twiceE (k L S2 : Int) : Int := 20 * k - 5 * k * k - 3 * L * (L + 1) - 3 * S2 * (S2 + 2)

def iabs (x : Int) : Int := if x < 0 then -x else x

/-- 左邊：由卦逐一相加。 -/
def sectorSum (k : Nat) (M S : Int) : Int :=
  (((words 6).filter fun w => ones w == k && sumM (places 1) w == M && sumS (places 1) w == S).map
    fun w => energy samep2 wp2 (w.take 3) (w.drop 3)).foldl (· + ·) 0

/-- 右邊：由譜項相加；總 2σ 必須與 2S 同奇偶。 -/
def termSum (k : Nat) (M S : Int) : Int :=
  (((terms 1 k).filter fun t => t.2.1 ≥ iabs M && t.1 ≥ iabs S && (t.1 - S) % 2 == 0).map
    fun t => t.2.2 * twiceE k t.2.1 t.1).foldl (· + ·) 0

theorem p_closed_form : ∀ k ∈ List.range 7, ∀ i ∈ List.range 7, ∀ j ∈ List.range 7,
    2 * sectorSum k ((i : Int) - 3) ((j : Int) - 3) = termSum k ((i : Int) - 3) ((j : Int) - 3) := by
  decide +kernel

end YaoOrbitals
