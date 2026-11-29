import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.NumberTheory.LSeries.Nonvanishing
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! # Conditional assembly of the squarefree Chen theorem

The analytic inputs below are implications from Dirichlet GRH. All intervals
use the natural logarithm. The three analytic ranges follow the Round 3, Round 4 and P8 drafts.
-/

namespace Chen

noncomputable section

/-- The second summand may be a single prime or two distinct prime factors. -/
def P2 (m : ℕ) : Prop :=
  m.Prime ∨ ∃ q r : ℕ, q.Prime ∧ r.Prime ∧ q ≠ r ∧ m = q * r

def Represented (N : ℕ) : Prop :=
  ∃ p m : ℕ, p.Prime ∧ P2 m ∧ N = p + m

/-- Zeros of the continued L-function of every primitive character of positive
modulus in the open critical strip. Modulus one supplies the zeta case. -/
def DirichletGRH : Prop :=
  ∀ (q : ℕ) [NeZero q] (χ : DirichletCharacter ℂ q), χ.IsPrimitive →
    ∀ s : ℂ, 0 < s.re → s.re < 1 → χ.LFunction s = 0 → s.re = 1 / 2

/-- The ultimate target, stated independently of the auxiliary proof obligations. -/
def ChenUnderGRH : Prop :=
  DirichletGRH → ∀ N : ℕ, 4 ≤ N → Even N → Represented N

theorem DirichletGRH.riemannHypothesis (h : DirichletGRH) : RiemannHypothesis := by
  intro s hz hnontriv _
  have hpos : 0 < s.re := lt_of_not_ge fun hn =>
    hnontriv ((riemannZeta_eq_zero_iff_of_re_nonpos hn).mp hz)
  have hlt : s.re < 1 := lt_of_not_ge fun hn => riemannZeta_ne_zero_of_one_le_re hn hz
  apply h 1 1 DirichletCharacter.isPrimitive_one_level_one s hpos hlt
  simpa only [DirichletCharacter.LFunction_modOne_eq] using hz

def finiteLimit : ℕ := 4 * 10 ^ 18

/-- Strict subrange of the inclusive Oliveira e Silva–Herzog–Pardi verification,
Math. Comp. 83 (2014), 2033–2060, DOI 10.1090/S0025-5718-2013-02787-1. -/
def FiniteGoldbach : Prop :=
  ∀ N : ℕ, 4 ≤ N → Even N → N < finiteLimit →
    ∃ p q : ℕ, p.Prime ∧ q.Prime ∧ N = p + q

abbrev lowStart : ℝ := 4283 / 100

/-- The finite range and the analytic range overlap strictly. -/
theorem finite_overlap : lowStart < Real.log (finiteLimit : ℝ) := by
  have hcast : (finiteLimit : ℝ) = 4 * 10 ^ 18 := by
    simp only [finiteLimit, Nat.cast_mul, Nat.cast_ofNat, Nat.cast_pow]
  rw [hcast, Real.log_mul (by positivity) (by positivity), Real.log_four_eq,
    Real.log_pow, Real.log_ten_eq]
  calc
    lowStart < lowStart + 14130137 / 5000000000 := lt_add_of_pos_right _ (by positivity)
    _ = 2 * 0.6931471803 + 18 * (0.6931471803 + 1.6094379123) := by
      unfold lowStart
      ring
    _ < _ := add_lt_add
      (mul_lt_mul_of_pos_left Real.log_two_gt_d9 (by positivity))
      (mul_lt_mul_of_pos_left (add_lt_add Real.log_two_gt_d9 Real.log_five_gt_d9) (by positivity))

/-- The P6/P7/P8 count counts prime summands, once per value of p. -/
def goodPrimes (N : ℕ) : Finset ℕ := by
  classical
  exact (Finset.range N).filter fun p => p.Prime ∧ P2 (N - p)

def count (N : ℕ) : ℕ := (goodPrimes N).card

private theorem represented_of_nonempty {N : ℕ} (h : (goodPrimes N).Nonempty) :
    Represented N := by
  classical
  obtain ⟨p, hp⟩ := h
  obtain ⟨hpN, hprime, hP2⟩ := Finset.mem_filter.mp (show p ∈
    (Finset.range N).filter (fun p => p.Prime ∧ P2 (N - p)) from hp)
  exact ⟨p, N - p, hprime, hP2, (Nat.add_sub_of_le (Finset.mem_range.mp hpN).le).symm⟩

theorem represented_of_count_pos {N : ℕ} (h : 0 < count N) : Represented N :=
  represented_of_nonempty (Finset.card_pos.mp h)

/-- P9 and Round 3 sum the quadratic weight over qualifying prime summands. -/
def weightedCount (N : ℕ) : ℝ :=
  ∑ p ∈ goodPrimes N, Real.log p * ((p : ℝ) / N) * (1 - (p : ℝ) / N)

theorem represented_of_weight_pos {N : ℕ} (h : 0 < weightedCount N) : Represented N := by
  apply represented_of_nonempty
  apply Finset.nonempty_iff_ne_empty.mpr
  intro he
  simp only [weightedCount, he, Finset.sum_empty, lt_self_iff_false] at h

/-- Sieve survival product over odd primes at most the integer cutoff. -/
def sieveVolume (N cut : ℕ) : ℝ :=
  ∏ q ∈ (Finset.range (cut + 1)).filter (fun q => 3 ≤ q ∧ q.Prime ∧ ¬q ∣ N),
    (1 - 1 / ((q : ℝ) - 1))

private theorem sieveFactor_bounds {q : ℕ} (hq : 3 ≤ q) :
    0 < 1 - 1 / ((q : ℝ) - 1) ∧ 1 - 1 / ((q : ℝ) - 1) ≤ 1 := by
  have hq3 : (3 : ℝ) ≤ q := by exact_mod_cast hq
  have hq2 : (2 : ℝ) < q := lt_of_lt_of_le (by exact_mod_cast Nat.lt_succ_self 2) hq3
  have hden : (1 : ℝ) < q - 1 :=
    (lt_sub_iff_add_lt).mpr (by simpa only [one_add_one_eq_two] using hq2)
  have hpos := zero_lt_one.trans hden
  exact ⟨sub_pos.mpr ((div_lt_one hpos).mpr hden), sub_le_self _ (one_div_nonneg.mpr hpos.le)⟩

theorem sieveVolume_pos (N cut : ℕ) : 0 < sieveVolume N cut := by
  apply Finset.prod_pos
  exact fun _ hq => (sieveFactor_bounds (Finset.mem_filter.mp hq).2.1).1

theorem sieveVolume_antitone (N : ℕ) : Antitone (sieveVolume N) := by
  intro a b hab
  apply Finset.prod_le_prod_of_subset_of_le_one₀
  · exact Finset.filter_subset_filter _ (Finset.range_mono (Nat.succ_le_succ hab))
  · exact fun _ hq => (sieveFactor_bounds (Finset.mem_filter.mp hq).2.1).1.le
  · exact fun _ hq _ => (sieveFactor_bounds (Finset.mem_filter.mp hq).2.1).2

/-- A lower bound in units of (N/6) V_N(cut). -/
def WeightBound (margin : ℝ) (cut N : ℕ) : Prop :=
  margin * ((N : ℝ) / 6) * sieveVolume N cut < weightedCount N

theorem WeightBound.of_cut_le {margin : ℝ} {N a b : ℕ} (hm : 0 ≤ margin) (hab : a ≤ b)
    (h : WeightBound margin a N) : WeightBound margin b N :=
  (mul_le_mul_of_nonneg_left (sieveVolume_antitone N hab) (mul_nonneg hm (by positivity))).trans_lt h

private theorem represented_of_weight_bound {margin : ℝ} {cut N : ℕ} (hm : 0 ≤ margin)
    (h : WeightBound margin cut N) : Represented N :=
  represented_of_weight_pos ((mul_nonneg (mul_nonneg hm (by positivity))
    (sieveVolume_pos N cut).le).trans_lt h)

/-- Unweighted lower bound c N / (log N)^k < C(N). -/
def CountBound (k : ℕ) (c : ℝ) (N : ℕ) : Prop :=
  c * (N : ℝ) / (Real.log N) ^ k < (count N : ℝ)

private theorem represented_of_count_bound {k N : ℕ} {c : ℝ} (hc : 0 ≤ c)
    (h : CountBound k c N) : Represented N := by
  apply represented_of_count_pos
  exact Nat.cast_pos.mp ((div_nonneg (mul_nonneg hc (Nat.cast_nonneg N))
    (pow_nonneg (Real.log_natCast_nonneg N) k)).trans_lt h)

/-- Each future analytic lemma must derive its bound from precisely this GRH. -/
def BoundOn (range : Set ℝ) (bound : ℕ → Prop) : Prop :=
  DirichletGRH → ∀ N : ℕ, 4 ≤ N → Even N → Real.log N ∈ range → bound N

/-- The uniform weighted margins use the smaller volume V_N(N) to hide the
individual cell cutoffs from the assembly. -/
abbrev lowMargin : ℝ := 115238443 / 10 ^ 12

def Round3Bound : Prop :=
  BoundOn (Set.Icc lowStart 120) (fun N => WeightBound lowMargin N N)

def Round4Bound : Prop :=
  BoundOn (Set.Icc 120 475) (fun N => WeightBound (497144637 / 10 ^ 12) N N)

/-- P8's one-piece j = 6 estimate. L K₆(L) increases from 475. Multiplying
the endpoint margin by 475 and dividing by L³ preserves this normalization. -/
def P8Bound : Prop :=
  BoundOn (Set.Ici 475) (CountBound 3 (475 * (14486 / 10 ^ 7) * (7413 / 10000) / 2))

/-- Alternative proof of the low input using the four P9 panels up to 60. -/
def P9Panel (a b Z margin : ℝ) : Prop :=
  BoundOn (Set.Icc a b) (WeightBound margin ⌊Real.exp Z⌋₊)

private theorem common_weight_of_panel {N : ℕ} {Z margin : ℝ} (hN : 0 < (N : ℝ))
    (h : WeightBound margin ⌊Real.exp Z⌋₊ N) (hz : Z ≤ Real.log N)
    (hm : lowMargin ≤ margin) : WeightBound lowMargin N N := by
  have hcut : ⌊Real.exp Z⌋₊ ≤ N :=
    Nat.floor_le_of_le ((Real.exp_le_exp.mpr hz).trans_eq (Real.exp_log hN))
  have hm₀ : 0 ≤ lowMargin := by unfold lowMargin; positivity
  have hw := WeightBound.of_cut_le (hm₀.trans hm) hcut h
  exact (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right hm (by positivity))
    (sieveVolume_pos N N).le).trans_lt hw

-- All eight side conditions below compare closed rational endpoints or margins.
local macro "panel_le" : tactic => `(tactic| (
  apply sub_nonneg.mp
  try dsimp only [lowStart, lowMargin]
  ring_nf <;> positivity))

theorem round3Bound_of_p9_and_tail
    (p9a : P9Panel lowStart 47 (9 / 2) (7559806 / 10 ^ 9))
    (p9b : P9Panel 47 (205 / 4) 5 (6454878 / 10 ^ 9))
    (p9c : P9Panel (205 / 4) (111 / 2) (43 / 8) (7147869 / 10 ^ 9))
    (p9d : P9Panel (111 / 2) 60 (93 / 16) (4012498 / 10 ^ 9))
    (tail : BoundOn (Set.Icc 60 120) (fun N => WeightBound lowMargin N N)) :
    Round3Bound := by
  intro grh N hN he hL
  have hpos : 0 < (N : ℝ) := Nat.cast_pos.mpr ((Nat.zero_lt_succ 3).trans_le hN)
  obtain ha | ha := le_or_gt (Real.log N) 47
  · apply common_weight_of_panel hpos (p9a grh N hN he ⟨hL.1, ha⟩) (le_trans ?_ hL.1)
    all_goals panel_le
  obtain hb | hb := le_or_gt (Real.log N) (205 / 4)
  · apply common_weight_of_panel hpos (p9b grh N hN he ⟨ha.le, hb⟩) (le_trans ?_ ha.le)
    all_goals panel_le
  obtain hc | hc := le_or_gt (Real.log N) (111 / 2)
  · apply common_weight_of_panel hpos (p9c grh N hN he ⟨hb.le, hc⟩) (le_trans ?_ hb.le)
    all_goals panel_le
  obtain hd | hd := le_or_gt (Real.log N) 60
  · apply common_weight_of_panel hpos (p9d grh N hN he ⟨hc.le, hd⟩) (le_trans ?_ hc.le)
    all_goals panel_le
  exact tail grh N hN he ⟨hd.le, hL.2⟩

/-- Both shared endpoints belong to the adjacent closed ranges. -/
theorem log_range_cover {L : ℝ} (h : lowStart ≤ L) :
    L ∈ Set.Icc lowStart 120 ∨ L ∈ Set.Icc 120 475 ∨ L ∈ Set.Ici 475 := by
  obtain h₁ | h₁ := le_or_gt L 120
  · exact .inl ⟨h, h₁⟩
  obtain h₂ | h₂ := le_or_gt L 475
  · exact .inr (.inl ⟨h₁.le, h₂⟩)
  exact .inr (.inr h₂.le)

/-- Discharging the four auxiliary hypotheses gives precisely ChenUnderGRH. -/
theorem chen_all_even_of_bounds
    (finite : FiniteGoldbach) (low : Round3Bound) (middle : Round4Bound) (high : P8Bound)
    (grh : DirichletGRH) (N : ℕ) (hN : 4 ≤ N) (he : Even N) : Represented N := by
  obtain hf | ha := lt_or_ge N finiteLimit
  · obtain ⟨p, q, hp, hq, hsum⟩ := finite N hN he hf
    exact ⟨p, q, hp, Or.inl hq, hsum⟩
  have hlim : (0 : ℝ) < finiteLimit := by
    unfold finiteLimit
    positivity
  have hlog := finite_overlap.le.trans (Real.log_le_log hlim (Nat.cast_le.mpr ha))
  rcases log_range_cover hlog with h | h | h
  · exact represented_of_weight_bound (by unfold lowMargin; positivity) (low grh N hN he h)
  · exact represented_of_weight_bound (by positivity) (middle grh N hN he h)
  · exact represented_of_count_bound (by positivity) (high grh N hN he h)

example (finite : FiniteGoldbach) (low : Round3Bound) (middle : Round4Bound) (high : P8Bound) :
    ChenUnderGRH := chen_all_even_of_bounds finite low middle high

end

end Chen

#print axioms Chen.chen_all_even_of_bounds
