/-
  JacobsthalMirror2D.lean -- Standalone Lean 4 verification of the 2D primorial-wheel
  Jacobsthal mirror criterion for twin primes (accompanying jacobsthal_exponents v2.1.0).
  Zero sorry, standard axioms only.
-/
import Mathlib.Data.Nat.Prime.Basic
import Mathlib.Tactic

namespace JacobsthalMirror2D

/-- **2D Jacobsthal Mirror Criterion:**
    If an interval `[B + 2, B + 2 + J)` with `J + B + 3 ≤ (B + 1)^2` contains an integer `d`
    such that no prime `p ≤ B` divides `d - 1` or `d + 1`, then `(d - 1, d + 1)` is a twin prime
    pair inside `(B, (B + 1)^2)`. -/
theorem jacobsthal2D_mirror_implies_twin {B J : ℕ} (hB : 2 ≤ B)
    (hJ : J + B + 3 ≤ (B + 1) ^ 2)
    (hjac : ∃ d : ℕ, B + 2 ≤ d ∧ d < B + 2 + J ∧
      (∀ p : ℕ, p.Prime → p ≤ B → ¬ p ∣ (d - 1) ∧ ¬ p ∣ (d + 1))) :
    ∃ d : ℕ, B + 2 ≤ d ∧ d + 1 < (B + 1) ^ 2 ∧ (d - 1).Prime ∧ (d + 1).Prime := by
  obtain ⟨d, hdlo, hdhi, hfree⟩ := hjac
  have hd_lt : d + 1 < (B + 1) ^ 2 := by omega
  have hprime_of_free : ∀ m : ℕ, 2 ≤ m → m < (B + 1) ^ 2 →
      (∀ p : ℕ, p.Prime → p ≤ B → ¬ p ∣ m) → m.Prime := by
    intro m hm2 hmlt hno
    rw [Nat.prime_def_lt']
    refine ⟨hm2, fun k hk2 hklt hkdvd => ?_⟩
    obtain ⟨p, hp, hpk⟩ := Nat.exists_prime_and_dvd (by omega : k ≠ 1)
    have hpm : p ∣ m := dvd_trans hpk hkdvd
    by_cases hple : p ≤ B
    · exact hno p hp hple hpm
    · have hq_ge : 2 ≤ m / k := by
        have h1 : k * (m / k) = m := Nat.mul_div_cancel' hkdvd
        nlinarith
      obtain ⟨q, hq, hqdiv⟩ := Nat.exists_prime_and_dvd (by omega : m / k ≠ 1)
      have hqm : q ∣ m := dvd_trans hqdiv (Nat.div_dvd_of_dvd hkdvd)
      have hqgt : B + 1 ≤ q := by
        by_contra hqle
        exact hno q hq (by omega) hqm
      have hpgt : B + 1 ≤ p := by omega
      have hmul : k * (m / k) = m := Nat.mul_div_cancel' hkdvd
      have hplek : p ≤ k := Nat.le_of_dvd (by omega) hpk
      have hqlem : q ≤ m / k := Nat.le_of_dvd (by omega) hqdiv
      have hprod : (B + 1) ^ 2 ≤ k * (m / k) := by nlinarith
      omega
  refine ⟨d, hdlo, hd_lt, ?_, ?_⟩
  · exact hprime_of_free (d - 1) (by omega) (by omega) (fun p hp hple => (hfree p hp hple).1)
  · exact hprime_of_free (d + 1) (by omega) (by omega) (fun p hp hple => (hfree p hp hple).2)

end JacobsthalMirror2D

#print axioms JacobsthalMirror2D.jacobsthal2D_mirror_implies_twin
