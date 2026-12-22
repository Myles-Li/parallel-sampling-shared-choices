import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset

/- Finite, strictly positive laws. Only two laws of the logarithm are used. -/
noncomputable section
namespace Choices
open Finset
structure LogSpec (L : ℝ → ℝ) : Prop where
  div : ∀ x y : ℝ, 0 < x → 0 < y → L (x/y) = L x - L y
  tan : ∀ x : ℝ, 0 < x → L x ≤ x - 1

variable {L : ℝ → ℝ} {A Z : Type} [Fintype A] [Fintype Z]

def law (p : A → ℝ) : Prop := (∀ i, 0 < p i) ∧ ∑ i, p i = 1
def D (L : ℝ → ℝ) (p q : A → ℝ) := ∑ i, p i * (L (p i) - L (q i))
def E (p f : A → ℝ) := ∑ i, p i * f i

theorem tangent (h : LogSpec L) (x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    x * (L x - L y) ≤ x * (x/y - 1) := by
  rw [← h.div x y hx hy]
  exact mul_le_mul_of_nonneg_left (h.tan _ (by positivity)) hx.le

theorem testPoint (h : LogSpec L) (p q t f : ℝ)
    (hp : 0 < p) (hq : 0 < q) (hf : f^2 ≤ 1) :
    2*t*(p*f-q*f) ≤ 4*(p*(L p-L q)-p+q) + t^2/2*(p+q) := by
  let s := (p+q)/2
  have hs : 0 < s := by unfold s; positivity
  have u := h.tan (q/s) (by positivity)
  have v := h.tan (s/p) (by positivity)
  rw [h.div q s hq hs] at u
  rw [h.div s p hs hp] at v
  have ub := (le_div_iff₀ hs).mp (show L q-L s+1 ≤ q/s by linarith)
  have vb := (le_div_iff₀ hp).mp (show L s-L p+1 ≤ s/p by linarith)
  have a := mul_le_mul_of_nonneg_right ub hp.le
  have b := mul_le_mul_of_nonneg_right vb hs.le
  have c := mul_le_mul_of_nonneg_left hf (sq_nonneg (t*(p+q)))
  have e := sq_nonneg (2*(p-q)-t*f*(p+q))
  unfold s at a b
  apply le_of_mul_le_mul_left _ (show 0 < p+q by positivity)
  linarith only [a,b,c,e]

theorem test (h : LogSpec L) {p q f : A → ℝ}
    (hp : law p) (hq : law q) (hf : ∀ i, (f i)^2 ≤ 1) :
    (E p f - E q f)^2 ≤ 4 * D L p q := by
  let t := E p f - E q f
  have a := sum_le_sum (s := univ) (fun i _ => testPoint h (p i) (q i) t (f i)
    (hp.1 i) (hq.1 i) (hf i))
  simp only [sum_add_distrib, sum_sub_distrib, ← mul_sum, hp.2, hq.2] at a
  unfold t E D at *
  linarith only [a]

-- Exact posterior extension. w is the prior and a z i is the component likelihood.
def mix (w : Z → ℝ) (a : Z → A → ℝ) (i : A) := ∑ z, w z * a z i
def lift (p : A → ℝ) (w : Z → ℝ) (a : Z → A → ℝ) (z : Z) (i : A) :=
  (p i / mix w a i) * (w z * a z i)

omit [Fintype A] in
theorem lift_row (p : A → ℝ) (w : Z → ℝ) (a : Z → A → ℝ) (i : A)
    (hm : 0 < mix w a i) : ∑ z, lift p w a z i = p i := by
  unfold lift
  rw [← mul_sum]
  exact div_mul_cancel₀ _ hm.ne'

theorem posterior (h : LogSpec L) (p : A → ℝ) (w : Z → ℝ) (a : Z → A → ℝ)
    (hp : law p) (hw : law w) (ha : ∀ z, law (a z)) (hm : law (mix w a)) :
    (∑ z, D L (lift p w a z) (fun i => w z * a z i)) = D L p (mix w a) := by
  unfold D
  rw [sum_comm]
  refine sum_congr rfl fun i _ => ?_
  conv => rhs; lhs; rw [← lift_row p w a i (hm.1 i)]
  rw [sum_mul]
  refine sum_congr rfl fun z _ => ?_
  have j : 0 < w z * a z i := mul_pos (hw.1 z) ((ha z).1 i)
  have b : 0 < p i / mix w a i := div_pos (hp.1 i) (hm.1 i)
  have ell : 0 < lift p w a z i := mul_pos b j
  rw [← h.div _ _ ell j, ← h.div _ _ (hp.1 i) (hm.1 i)]
  unfold lift
  rw [mul_div_cancel_right₀ _ j.ne']

#print axioms test
#print axioms posterior

theorem nonneg (h : LogSpec L) {p q : A → ℝ} (hp : law p) (hq : law q) :
    0 ≤ D L p q := by
  have a := test (f := fun _ => 0) h hp hq (fun _ => by simp)
  linarith [sq_nonneg (E p (fun _ => 0) - E q (fun _ => 0))]

-- Sharp test-function Pinsker bound, proved using the two log laws only.
theorem slope (h : LogSpec L) (p q r t : ℝ) (hp : 0 < p) (hq : 0 < q)
    (hr : 0 < r) (ht : 0 < t) (he : r = q+t*(p-q)) :
    t*(p-q)^2 ≤ (q+t*p)*((p-q)*(L r-L q)) := by
  have hm : 0 ≤ (p-q)*(L r-L q) := by
    rcases le_total q p with b|b
    · have y := h.tan (q/r) (by positivity)
      rw [h.div _ _ hq hr] at y
      have k := (le_div_iff₀ hr).mp (show L q-L r+1 ≤ q/r by linarith)
      have j : 0 ≤ L r-L q := by
        apply nonneg_of_mul_nonneg_right _ hr
        linarith [mul_nonneg ht.le (sub_nonneg.mpr b)]
      exact mul_nonneg (sub_nonneg.mpr b) j
    · have y := h.tan (r/q) (by positivity)
      rw [h.div _ _ hr hq] at y
      have k := (le_div_iff₀ hq).mp (show L r-L q+1 ≤ r/q by linarith)
      have j : L r-L q ≤ 0 := by
        apply nonpos_of_mul_nonpos_right _ hq
        linarith [mul_nonneg ht.le (sub_nonneg.mpr b)]
      exact mul_nonneg_of_nonpos_of_nonpos (sub_nonpos.mpr b) j
  rcases le_total q p with b|b
  · have y := h.tan (q/r) (by positivity)
    rw [h.div _ _ hq hr] at y
    have k := (le_div_iff₀ hr).mp (show L q-L r+1 ≤ q/r by linarith)
    have w := mul_le_mul_of_nonneg_left k (sub_nonneg.mpr b)
    have u := mul_le_mul_of_nonneg_left (show r ≤ q+t*p by linarith [mul_pos ht hq]) hm
    linarith only [w,u,congrArg (fun a => (p-q)*a) he]
  · have y := h.tan (r/q) (by positivity)
    rw [h.div _ _ hr hq] at y
    have k := (le_div_iff₀ hq).mp (show L r-L q+1 ≤ r/q by linarith)
    have w := mul_le_mul_of_nonneg_left k (sub_nonneg.mpr b)
    linarith only [w,congrArg (fun a => (p-q)*a) he, mul_nonneg (mul_pos ht hp).le hm]

theorem stepTest (h : LogSpec L) {p q r f : A → ℝ} (hp : law p) (hq : law q)
    (hr : law r) (hf : ∀ i, (f i)^2 ≤ 1)
    (t : ℝ) (ht : 0 < t) (ht' : t < 1)
    (he : ∀ i, r i = q i + t*(p i-q i)) :
    D L p r + t*(1-t)^2*(E p f-E q f)^2 ≤ D L p q := by
  let x := E p f - E q f
  have one : ∀ i, t*(2*x*(p i*f i-q i*f i)-x^2*(q i + t*p i)) ≤
      (p i-q i)*(L (r i)-L (q i)) := by
    intro i
    have s := slope h _ _ _ _ (hp.1 i) (hq.1 i) (hr.1 i) ht (he i)
    have a := sq_nonneg ((p i-q i)-x*f i*(q i+t*p i))
    have b := mul_le_mul_of_nonneg_left (hf i) (sq_nonneg (x*(q i+t*p i)))
    apply le_of_mul_le_mul_left _ (show 0 < q i+t*p i from add_pos (hq.1 i) (mul_pos ht (hp.1 i)))
    linarith only [s,mul_le_mul_of_nonneg_left b ht.le,mul_nonneg ht.le a]
  have z := sum_le_sum (s := univ) (fun i _ => one i)
  simp only [← mul_sum,sum_sub_distrib,sum_add_distrib,hp.2,hq.2] at z
  have w : D L p q = D L p r + D L r q +
      (1-t)*∑ i, (p i-q i)*(L (r i)-L (q i)) := by
    unfold D
    rw [mul_sum,← sum_add_distrib,← sum_add_distrib]
    refine sum_congr rfl fun i _ => ?_
    rw [he]
    ring
  have y := mul_le_mul_of_nonneg_left z (sub_nonneg.mpr ht'.le)
  unfold x E at y
  unfold E
  linarith only [y,w,nonneg h hr hq]

def Good (L : ℝ → ℝ) (p f : A → ℝ) (c : ℝ) : Prop :=
  ∀ u : A → ℝ, law u → c*(E p f-E u f)^2 ≤ D L p u

theorem improve (h : LogSpec L) {p f : A → ℝ} {c t : ℝ}
    (hp : law p) (hf : ∀ i, (f i)^2 ≤ 1) (ht : 0 < t) (ht' : t < 1)
    (hc : 0 ≤ c) (hm : c ≤ 1/2-2*t) (good : Good L p f c) :
    Good L p f (c+t^2) := by
  intro u hu
  let r := fun i => u i + t*(p i-u i)
  have hr : law r := by
    constructor
    · intro i
      unfold r
      linarith only [mul_pos (sub_pos.mpr ht') (hu.1 i),mul_pos ht (hp.1 i)]
    · unfold r
      rw [sum_add_distrib,← mul_sum,sum_sub_distrib,hp.2,hu.2]
      ring
  have a := stepTest h hp hu hr hf t ht ht' (fun i => rfl)
  have b := good r hr
  have eq : E p f-E r f=(1-t)*(E p f-E u f) := by
    unfold E r
    simp only [add_mul,mul_assoc,sub_mul,sum_add_distrib,sum_sub_distrib,← mul_sum]
    ring
  rw [eq] at b
  have gt : c+t^2 ≤ (c+t)*(1-t)^2 := by
    linarith only [sq_nonneg t, mul_le_mul_of_nonneg_left hm ht.le,
      mul_nonneg (add_nonneg hc ht.le) (sq_nonneg t)]
  linarith only [a,b,mul_le_mul_of_nonneg_right gt (sq_nonneg (E p f-E u f))]

def UnboundedNaturals : Prop := ∀ x : ℝ, ∃ n : ℕ, x < (n : ℝ)

theorem sharp (h : LogSpec L) (arch : UnboundedNaturals) {p q f : A → ℝ}
    (hp : law p) (hq : law q) (hf : ∀ i, (f i)^2 ≤ 1) :
    (E p f - E q f)^2 ≤ 2*D L p q := by
  by_contra no
  let x := (E p f-E q f)^2
  have bad : 2*D L p q < x := lt_of_not_ge no
  have hx : 0 < x := by linarith [nonneg h hp hq]
  let t := (1/2 - D L p q/x)/2
  have ht : 0 < t := by
    have v : D L p q/x < 1/2 := (div_lt_iff₀ hx).mpr (by linarith)
    unfold t
    linarith
  have ht' : t < 1 := by
    unfold t
    linarith [div_nonneg (nonneg h hp hq) hx.le]
  have all : ∀ n : ℕ, Good L p f ((n:ℝ)*t^2) := by
    intro n
    induction n with
    | zero =>
      intro u hu
      simpa using nonneg h hp hu
    | succ n ih =>
      have k : (n:ℝ)*t^2 ≤ D L p q/x := (le_div_iff₀ hx).mpr (ih q hq)
      rw [Nat.cast_succ,add_mul,one_mul]
      exact improve h hp hf ht ht' (by positivity) (by unfold t at *; linarith) ih
  obtain ⟨n,hn⟩ := arch (D L p q/x/t^2)
  have a := (div_lt_iff₀ (show 0 < t^2 by positivity)).mp hn
  exact (not_le_of_gt ((div_lt_iff₀ hx).mp a)) (all n q hq)

#print axioms sharp

-- Conditional on a past and Z=z, r is the posterior law of a pair,
-- u the product of its two marginals, p its unconditional law at this past.
theorem component (h : LogSpec L) (arch : UnboundedNaturals) {p r u x y : A → ℝ}
    (hp : law p) (hr : law r) (hu : law u)
    (hx : ∀ i, (x i)^2 ≤ 1) (hy : ∀ i, (y i)^2 ≤ 1)
    (huv : E u (fun i => x i*y i) = E r x * E r y)
    (w t : ℝ) (hw : 0 ≤ w) (ht : 0 < t) :
    t*w*(E r (fun i => x i*y i) - E r x*E p y - E p x*E r y + E p x*E p y)
    ≤ 2*t*w*D L r p + D L r u + (t*w)^2/2 := by
  have a := sharp h arch hr hp hx
  have b := sharp h arch hr hp hy
  have xy : ∀ i, (x i*y i)^2 ≤ 1 := by
    intro i
    rw [mul_pow]
    exact (mul_le_of_le_one_right (sq_nonneg _) (hy i)).trans (hx i)
  have c := sharp h arch hr hu xy
  rw [huv] at c
  have ab : (E r x - E p x)*(E r y - E p y) ≤ 2*D L r p := by
    linarith only [a,b,sq_nonneg ((E r x - E p x)-(E r y - E p y))]
  have ab' := mul_le_mul_of_nonneg_left ab (show 0 ≤ t*w by positivity)
  have d := sq_nonneg ((E r (fun i => x i*y i) - E r x * E r y) - t*w)
  linarith only [c,d,ab']

theorem pair (h : LogSpec L) (arch : UnboundedNaturals) {p x y : A → ℝ} {b : Z → ℝ}
    {r u : Z → A → ℝ} (hp : law p) (hb : law b)
    (hr : ∀ z, law (r z)) (hu : ∀ z, law (u z))
    (hx : ∀ i, (x i)^2 ≤ 1) (hy : ∀ i, (y i)^2 ≤ 1)
    (hm : ∀ i, ∑ z, b z*r z i = p i)
    (huv : ∀ z, E (u z) (fun i => x i*y i) = E (r z) x * E (r z) y)
    (w t : ℝ) (hw : 0 ≤ w) (ht : 0 < t) :
    t*w*(E p (fun i => x i*y i) - E p x * E p y)
    ≤ 2*t*w*(∑ z, b z*D L (r z) p) + (∑ z, b z*D L (r z) (u z)) + (t*w)^2/2 := by
  have ex : ∀ f : A → ℝ, ∑ z, b z * E (r z) f = E p f := by
    intro f
    unfold E
    simp only [mul_sum]
    rw [sum_comm]
    simp only [← mul_assoc, ← sum_mul, hm]
  have a := sum_le_sum (s := univ) (fun z _ =>
    mul_le_mul_of_nonneg_left (component h arch hp (hr z) (hu z) hx hy (huv z) w t hw ht)
      (hb.1 z).le)
  simp only [mul_left_comm (b _) (t*w),  mul_left_comm (b _) (2*t*w),
    mul_add (b _), mul_sub (b _), ← mul_assoc (b _) (E (r _) x),
    mul_left_comm (b _) (E p x), sum_add_distrib, sum_sub_distrib, ← mul_sum,
    ← sum_mul, ex, hb.2] at a
  linarith only [a]

#print axioms component
#print axioms pair

-- Expected charges for individual rounds. s is the weighted covariance floor.
theorem weighted {s t H B M err : ℝ} (m w info loss : Z → ℝ)
    (ht : 0 < t) (hH : 0 ≤ H)
    (hm : ∑ z, m z = M) (hw : ∀ z, 0 ≤ w z)
    (hb : ∑ z, w z ≤ B) (hi : ∀ z, info z ≤ H)
    (he : ∑ z, loss z ≤ err)
    (hc : ∀ z, t*s*m z ≤ 2*t*w z*info z + loss z + (t^2/2)*m z) :
    t*s*M ≤ 2*t*B*H + err + (t^2/2)*M := by
  have a := sum_le_sum (s := univ) (fun z _ =>
    (hc z).trans (add_le_add_left
      (add_le_add_left (mul_le_mul_of_nonneg_left (hi z)
      (show 0 ≤ 2*t*w z by have := hw z; positivity)) _) _))
  simp only [sum_add_distrib, ← sum_mul, ← mul_sum, hm] at a
  have b := mul_le_mul_of_nonneg_right
    (mul_le_mul_of_nonneg_left hb (show 0 ≤ 2*t by positivity)) hH
  linarith only [a,b,he]

theorem converse {s H B M err : ℝ} (m w info loss : Z → ℝ)
    (hH : 0 ≤ H) (hm : ∑ z, m z = M) (hw : ∀ z, 0 ≤ w z)
    (hb : ∑ z, w z ≤ B) (hi : ∀ z, info z ≤ H)
    (he : ∑ z, loss z ≤ err)
    (hc : ∀ t : ℝ, 0 < t → ∀ z, t*s*m z ≤ 2*t*w z*info z + loss z + (t^2/2)*m z) (hM : 0 < M) (res : 0 < s*M-2*B*H) :
    (s*M-2*B*H)^2 ≤ 2*M*err := by
  let t := (s*M-2*B*H)/M
  have ht : 0 < t := div_pos res hM
  have a := weighted m w info loss ht hH hm hw hb hi he (hc _ ht)
  have eq : t*M = s*M-2*B*H := div_mul_cancel₀ _ hM.ne'
  linarith only [mul_le_mul_of_nonneg_right a hM.le,
    congrArg (fun x => x^2) eq, congrArg (fun x => (s*M-2*B*H)*x) eq]

-- Convert the reverse-oriented chi square error into forward KL after smoothing.
theorem smooth (h : LogSpec L) {p r q : A → ℝ} (hp : law p) (hr : law r)
    {a b : ℝ} (ha : 0 < a) (hb : 0 < b) (hba : b ≤ a)
    (h1 : ∀ i, a*r i ≤ q i) (h2 : ∀ i, b*p i ≤ q i) :
    D L p q ≤ 1/a - 1 + (1/b)*∑ i, (p i-r i)^2 / p i := by
  have point : ∀ i, p i*(L (p i)-L (q i)) ≤
      (1/a)*(2*p i-r i) - p i + (1/b)*((p i-r i)^2 / p i) := by
    intro i
    have hx := hp.1 i
    have hy := hr.1 i
    have hq := (mul_pos hb hx).trans_le (h2 i)
    have c := div_le_div_of_nonneg_left (sq_nonneg (p i-r i)) (mul_pos hb hx) (h2 i)
    -- Split according to the sign of the deviation.
    have comp : (p i)^2/(q i) ≤ (2*p i-r i)/a + (p i-r i)^2/(b*p i) := by
      by_cases z : p i ≤ r i
      · have k := div_le_div_of_nonneg_left (sq_nonneg (p i)) (mul_pos ha hy) (h1 i)
        have v := div_le_div_of_nonneg_left (sq_nonneg (p i-r i))
          (mul_pos hb hx) (show b*p i ≤ a*r i from by
            exact (mul_le_mul_of_nonneg_left z hb.le).trans
              (mul_le_mul_of_nonneg_right hba hy.le))
        have iden : (p i)^2/(a*r i) = (2*p i-r i)/a + (p i-r i)^2/(a*r i) := by
          field_simp
          ring
        linarith only [k,iden,v]
      · have z' := le_of_not_ge z
        have u := div_le_div_of_nonneg_left
          (show 0 ≤ (2*p i-r i)*r i by exact mul_nonneg (by linarith) hy.le)
          (mul_pos ha hy) (h1 i)
        have iden : (p i)^2/q i = (2*p i-r i)*r i/q i + (p i-r i)^2/q i := by ring
        have iden' : (2*p i-r i)*r i/(a*r i) = (2*p i-r i)/a := by field_simp
        linarith only [iden,iden',u,c]
    have u := tangent h _ _ hx hq
    rw [show p i*(p i/q i-1) = (p i)^2/q i - p i by ring] at u
    rw [show 1/a*(2*p i-r i) = (2*p i-r i)/a by ring,
      show 1/b*((p i-r i)^2/p i) = (p i-r i)^2/(b*p i) by ring]
    linarith only [u,comp]
  have g := sum_le_sum (s := univ) (fun i _ => point i)
  simp only [sum_add_distrib, sum_sub_distrib, ← mul_sum, hp.2, hr.2] at g
  unfold D
  linarith only [g]

#print axioms converse
#print axioms smooth

-- Finite chain rule at an arbitrary split, also usable with a posterior coordinate.
theorem split (h : LogSpec L) {p q : Z → ℝ} {r s : Z → A → ℝ}
    (hp : law p) (hq : law q) (hr : ∀ z, law (r z)) (hs : ∀ z, law (s z)) :
    (∑ z, D L (fun i => p z*r z i) (fun i => q z*s z i)) =
    D L p q + ∑ z, p z*D L (r z) (s z) := by
  have mulLog : ∀ a b : ℝ, 0 < a → 0 < b → L (a*b) = L a + L b := by
    intro a b ha hb
    have eq := h.div (a*b) b (by positivity) hb
    rw [mul_div_cancel_right₀ _ hb.ne'] at eq
    linarith
  unfold D
  rw [← sum_add_distrib]
  refine sum_congr rfl fun z _ => ?_
  rw [show p z*(L (p z)-L (q z)) =
      ∑ i, p z*(L (p z)-L (q z))*r z i by rw [← mul_sum,(hr z).2,mul_one],
    mul_sum, ← sum_add_distrib]
  refine sum_congr rfl fun i _ => ?_
  rw [mulLog _ _ (hp.1 z) ((hr z).1 i), mulLog _ _ (hq.1 z) ((hs z).1 i)]
  ring

-- The mean posterior information is at most log K, where u=1/K.
theorem capacity (h : LogSpec L) {p : A → ℝ} {r : A → Z → ℝ} {w : Z → ℝ}
    {u : ℝ} (hp : law p) (hw : law w) (hr : ∀ i, law (r i))
    (hm : ∀ z, ∑ i, p i*r i z = w z)
    (hu : law (fun _ : Z => u)) :
    (∑ i, p i * D L (r i) w) ≤ - L u := by
  have a := nonneg h hw hu
  have up : ∀ i z, r i z ≤ 1 := by
    intro i z
    have b := single_le_sum (f := r i) (fun j _ => ((hr i).1 j).le) (mem_univ z)
    exact b.trans_eq (hr i).2
  have neg : ∀ i z, L (r i z) ≤ 0 :=
    fun i z => (h.tan _ ((hr i).1 z)).trans (sub_nonpos.mpr (up i z))
  unfold D at *
  have b : (∑ i, p i * ∑ z, r i z * (L (r i z) - L (w z))) ≤
      ∑ i, ∑ z, -(p i * r i z * L (w z)) := by
    refine sum_le_sum fun i _ => ?_
    rw [mul_sum]
    refine sum_le_sum fun z _ => ?_
    have c := mul_nonpos_of_nonneg_of_nonpos
      (mul_pos (hp.1 i) ((hr i).1 z)).le (neg i z)
    linarith only [c]
  rw [sum_comm (f := fun i z => -(p i * r i z * L (w z)))] at b
  simp only [sum_neg_distrib, ← sum_mul, hm] at b
  simp only [mul_sub, sum_sub_distrib, ← sum_mul, hw.2] at a
  linarith only [a,b]

-- Variational certificate for the finite spectral optimization.
-- a is the cyclic adjacency spectrum, v = min a t, c = max (a-t) 0.
theorem projection (a b v c : A → ℝ) (t u m : ℝ)
    (hv : ∀ i, v i ≤ t) (hc : ∀ i, a i = v i + c i)
    (comp : ∀ i, (v i - t)*c i = 0) (hb : ∀ i, 0 ≤ b i)
    (hz : ∑ i, (v i + u) = 0) :
    (∑ i, (v i + u)^2) + 2*(t+u)*((∑ i, c i) - ∑ i, b i) ≤
    ∑ i, (a i + m - b i)^2 := by
  have k : ∀ i, (v i + u)^2 + 2*(t+u)*(c i-b i) + 2*(m-u)*(v i+u) ≤
      (a i + m - b i)^2 := by
    intro i
    rw [hc i]
    have d := mul_nonneg (sub_nonneg.mpr (hv i)) (hb i)
    linarith only [d,comp i,sq_nonneg (c i + m - b i - u)]
  have z := sum_le_sum (s := univ) (fun i _ => k i)
  simp only [sum_add_distrib, ← mul_sum, sum_sub_distrib] at z
  rw [sum_add_distrib] at hz
  linarith only [z,congrArg (fun r => 2*(m-u)*r) hz]

#print axioms split
#print axioms capacity
#print axioms projection
end Choices
end


namespace SharedChoice

-- f labels each position with its reveal round. Indices start at zero.
-- The distance bound improves for pairs forced into a later round.
def Forced (f : Nat → Nat) (a len stop : Nat) : Prop :=
  ∃ i j, a ≤ i ∧ i < j ∧ j < a + len ∧ f i = f j ∧
      (∀ k, i < k → k < j → f i ≤ f k) ∧
      j - i ≤ 2 ^ (stop - (f i + 1))

theorem window (f : Nat → Nat) (r : Nat) :
    ∀ a lo stop : Nat, stop = lo + r →
    (∀ k, a ≤ k → k < a + 2^r → lo ≤ f k ∧ f k < stop) →
    Forced f a (2^r) stop := by
  induction r with
  | zero =>
    intro a lo stop hs h
    have hk := h a (Nat.le_refl _) (by simp)
    omega
  | succ r ih =>
    intro a lo stop hs h
    rw [Nat.pow_succ] at h ⊢
    apply Classical.byContradiction
    intro no
    have cover : ∀ b, a ≤ b → b ≤ a + 2^r →
        ∃ k, b ≤ k ∧ k < b + 2^r ∧ f k = lo := by
      intro b hab hb
      apply Classical.byContradiction
      intro miss
      have later : ∀ k, b ≤ k → k < b + 2^r →
          lo+1 ≤ f k ∧ f k < stop := by
        intro k hk hkb
        have hk' := h k (by omega) (by omega)
        have hn : f k ≠ lo := fun eq => miss ⟨k,hk,hkb,eq⟩
        omega
      obtain ⟨i,j,hi,hij,hj,eq,mid,dist⟩ := ih b (lo+1) stop (by omega) later
      exact no ⟨i,j,by omega,hij,by omega,eq,mid,dist⟩
    obtain ⟨i,hi,hii,ei⟩ := cover a (Nat.le_refl _) (Nat.le_add_right _ _)
    obtain ⟨j,hij,hj,ej⟩ := cover (i+1) (by omega) (by omega)
    apply no
    refine ⟨i,j,hi,by omega,by omega,by omega,?_,?_⟩
    · intro k hk hkj
      rw [ei]
      exact (h k (by omega) (by omega)).1
    · rw [show stop - (f i + 1) = r by omega]
      omega
#print axioms window

-- Each old gap contributes floor(k/2) to a budget, if k sites are
-- revealed in the gap. This is NOT a proof of the matrix-rank premise.
def charge : List Nat → Nat
  | [] => 0
  | k :: ks => k / 2 + charge ks

def count : List Nat → Nat
  | [] => 0
  | k :: ks => k + count ks

theorem fill (ks : List Nat) : count ks ≤ ks.length + 2 * charge ks := by
  induction ks with
  | nil => simp [count, charge]
  | cons k ks ih =>
    simp only [count, List.length_cons, charge]
    omega

inductive Schedule (b : Nat) : Nat → Nat → Prop
| start : Schedule b 0 0
| step {t m} (old : Schedule b t m) (ks : List Nat)
    (gaps : ks.length ≤ m + 1) (paid : charge ks ≤ b) :
    Schedule b (t+1) (m+count ks)

theorem ceiling {b t m : Nat} (sched : Schedule b t m) :
    m + (2*b+1) ≤ (2*b+1) * 2^t := by
  induction sched with
  | start => simp
  | step _old ks gaps paid ih =>
    have one := fill ks
    rw [Nat.pow_succ, ← Nat.mul_assoc]
    omega
#print axioms ceiling

def singles : Nat → List Nat
  | 0 => []
  | n+1 => 1 :: singles n

theorem singles_ok (m : Nat) : (singles m).length = m ∧
    charge (singles m) = 0 ∧ count (singles m) = m := by
  induction m with
  | zero => simp [singles,count,charge]
  | succ m ih => simp [singles,charge,count,ih.1,ih.2.1,ih.2.2,Nat.add_comm]

-- Capacity is attained in the abstract gap model.
theorem attained (b t : Nat) : ∃ m, Schedule b t m ∧
    m + (2*b+1) = (2*b+1)*2^t := by
  induction t with
  | zero => exact ⟨0,Schedule.start,by simp⟩
  | succ t ih =>
    obtain ⟨m,h,hm⟩ := ih
    let ks := (2*b+1) :: singles m
    have specs := singles_ok m
    have h1 : ks.length ≤ m + 1 := by simp [ks,specs.1]
    have h2 : charge ks ≤ b := by
      simp only [ks, charge, specs.2.1]
      omega
    refine ⟨m+count ks,Schedule.step h ks h1 h2,?_⟩
    rw [Nat.pow_succ, ← Nat.mul_assoc, ← hm]
    simp only [ks,count,specs.2.2]
    omega
#print axioms attained
end SharedChoice


namespace Choices
open Finset

-- Gaps counted with two virtual exterior boundaries. bad counts disjoint
-- windows in the holes left after round one. Each long hole spoils at most
-- one real edge, on top of the missing anchors charged to that hole.
theorem gaps (d : ℕ) (g : List ℕ) :
    g.sum + g.length ≤ d * ((g.map (fun n => n/d)).sum + g.length)
    ∨ d = 0 := by
  by_cases hd : d = 0
  · exact Or.inr hd
  left
  induction g with
  | nil => simp
  | cons a g ih =>
    simp only [List.sum_cons, List.map_cons, List.length_cons]
    have h := Nat.mod_add_div a d
    have k := Nat.mod_lt a (Nat.pos_of_ne_zero hd)
    rw [show a / d + (g.map (fun n => n/d)).sum + (g.length + 1) =
        (g.map (fun n => n/d)).sum + g.length + (a/d+1) by omega,
      Nat.mul_add, Nat.mul_add d (a/d), Nat.mul_one]
    omega

theorem independentRegion (edges good bad J C cost : ℝ)
    (hcount : edges ≤ good + 2*bad) (hb : 0 ≤ bad) (hj : 0 ≤ J)
    (hcost : good*J + bad*C ≤ cost) (hstrong : 2*J ≤ C) :
    edges*J ≤ cost := by
  linarith only [mul_le_mul_of_nonneg_right hcount hj,
    mul_le_mul_of_nonneg_left hstrong hb,hcost]

-- One edge-sign filter update, averaging out the new independent fair bit.
theorem filterStep (a b x : ℝ) :
    (1+a*x*(b+1)) - (1+a*x*(b-1)) = 2*a*x ∧
    (1+a*x*(b+1)) + (1+a*x*(b-1)) = 2*(1+a*x*b) := by
  constructor <;> ring

theorem edgeError (d u : ℝ) (hd : 0 ≤ d) (hd' : d ≤ 1/4)
    (lo : -2*d ≤ u) (hi : u ≤ 2*d) :
    -4*d^2 ≤ d/(1+u)-d ∧ d/(1+u)-d ≤ 4*d^2 := by
  have h : 0 < 1+u := by linarith
  have a := mul_le_mul_of_nonneg_left lo hd
  have b := mul_le_mul_of_nonneg_left hi hd
  have c := mul_le_mul_of_nonneg_left (show 1/2 ≤ 1+u by linarith) (sq_nonneg d)
  constructor
  · rw [le_sub_iff_add_le, le_div_iff₀ h]
    linarith only [b,c]
  · rw [sub_le_iff_le_add, div_le_iff₀ h]
    linarith only [a,c]

theorem bridge (a b r : ℝ) (_h : 0 < 1+a*b*r) :
    (r+a*b)/(1+a*b*r) - ((a+r*b)/(1+a*b*r))*((b+r*a)/(1+a*b*r)) =
    r*(1-a^2)*(1-b^2)/(1+a*b*r)^2 := by
  field_simp
  ring

theorem bridgeFloor (a b r c : ℝ) (hr : 0 ≤ r) (hc : 0 ≤ c)
    (ha : c ≤ 1-a^2) (hb : c ≤ 1-b^2) (h : 0 < 1+a*b*r) (hu : 1+a*b*r ≤ 2) :
    r*c^2/4 ≤ (r+a*b)/(1+a*b*r) - ((a+r*b)/(1+a*b*r))*((b+r*a)/(1+a*b*r)) := by
  rw [bridge a b r h, le_div_iff₀ (by positivity)]
  have k : (1+a*b*r)^2 ≤ 4 := by
    linarith only [mul_le_mul hu hu h.le (by positivity)]
  have z := mul_le_mul ha hb hc (hc.trans ha)
  linarith only [mul_le_mul_of_nonneg_left z hr,
    mul_le_mul_of_nonneg_left k (show 0 ≤ r*c^2 by positivity)]

#print axioms gaps
#print axioms independentRegion
#print axioms filterStep
#print axioms edgeError
#print axioms bridgeFloor
end Choices

namespace Choices
open Finset
variable {A Z I : Type} [Fintype A] [Fintype Z] [Fintype I]

-- v i z is the centered likelihood ratio on draw i in experiment z.
theorem variance (w : Z → ℝ) (v : I → Z → ℝ)
    (cross : ∀ i j, i ≠ j → ∑ z, w z * (v i z * v j z) = 0) :
    ∑ z, w z * (∑ i, v i z)^2 = ∑ i, ∑ z, w z * (v i z)^2 := by
  classical
  simp only [pow_two, sum_mul, mul_sum]
  rw [sum_comm]
  refine sum_congr rfl fun i _ => ?_
  rw [sum_comm, sum_eq_single i]
  · intro j _ h
    exact cross j i h
  · simp

theorem selectList {L : ℝ → ℝ} (h : LogSpec L)
    {w : Z → ℝ} {p : A → ℝ} (r q : Z → A → ℝ)
    (hw : law w) (hp : law p) (hr : ∀ z, law (r z))
    {a b G : ℝ} (ha : 0 < a) (hb : 0 < b) (hba : b ≤ a)
    (h1 : ∀ z i, a*r z i ≤ q z i) (h2 : ∀ z i, b*p i ≤ q z i)
    (hg : ∑ z, w z * (∑ i, (p i-r z i)^2/p i) ≤ G) :
    ∃ z, D L p (q z) ≤ 1/a - 1 + (1/b)*G := by
  classical
  let cost := fun z => ∑ i, (p i-r z i)^2/p i
  have ne : (univ : Finset Z).Nonempty := by
    by_contra empty
    rw [not_nonempty_iff_eq_empty] at empty
    have eq := hw.2
    rw [empty, sum_empty] at eq
    exact zero_ne_one eq
  have le : ∑ z, w z * cost z ≤ ∑ z, w z * G := by
    rw [← sum_mul, hw.2, one_mul]
    exact hg
  obtain ⟨z, _, hz⟩ := exists_le_of_sum_le ne le
  have hcost := le_of_mul_le_mul_left hz (hw.1 z)
  exact ⟨z, (smooth h hp (hr z) ha hb hba (h1 z) (h2 z)).trans
    (by linarith only [mul_le_mul_of_nonneg_left hcost (show 0 ≤ 1/b by positivity)])⟩

-- A sign-conjugation average preserves positivity of quadratic forms
-- and cannot increase each squared off-diagonal error.
theorem attenuate (w : Z → ℝ) (hw : law w) (sign : Z → A → ℝ)
    (mat : A → A → ℝ)
    (ps : ∀ x : A → ℝ, 0 ≤ ∑ i, ∑ j, x i * x j * mat i j)
    (x : A → ℝ) :
    0 ≤ ∑ i, ∑ j, x i * x j * (∑ z, w z * (sign z i * sign z j * mat i j)) := by
  simp only [mul_sum]
  have eq : ∀ i j z, x i * x j * (w z * (sign z i * sign z j * mat i j)) =
      w z * ((x i * sign z i) * (x j * sign z j) * mat i j) := by
    intros
    ring
  simp only [eq]
  conv => rhs; arg 2; ext i; rw [sum_comm]
  rw [sum_comm]
  refine sum_nonneg fun z _ => ?_
  simp only [← mul_sum]
  exact mul_nonneg (hw.1 z).le (ps (fun i => x i * sign z i))

theorem contraction (a b t : ℝ) (ht : t^2 ≤ 1) :
    (t*a-t*b)^2 ≤ (a-b)^2 := by
  rw [← mul_sub, mul_pow]
  exact mul_le_of_le_one_left (sq_nonneg _) ht

#print axioms variance
#print axioms selectList
#print axioms attenuate
#print axioms contraction
end Choices

namespace Choices

-- Stronger finite bound by keeping the right boundary free in round one.
theorem monotoneBridge {r s u : ℝ}
    (hr : 0 ≤ r) (hrs : r ≤ s) (hs : s ≤ 1) (hu : 0 ≤ u) (hu' : u ≤ 1) :
    r/(1+u*r)^2 ≤ s/(1+u*s)^2 := by
  have hs0 := hr.trans hrs
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  have h1 : u*u ≤ 1 := by simpa using mul_le_mul hu' hu' hu zero_le_one
  have h2 : r*s ≤ 1 := by simpa using mul_le_mul (hrs.trans hs) hs hs0 zero_le_one
  have h3 : u*u*(r*s) ≤ 1 := by
    simpa using mul_le_mul h1 h2 (by positivity) zero_le_one
  linarith only [mul_nonneg (sub_nonneg.mpr hrs) (sub_nonneg.mpr h3)]

theorem tightFilter {d v u : ℝ} (h : d = v*(1-v))
    (hv : 0 ≤ v) (hv' : v < 1) (hu : -v ≤ u) (hu' : u ≤ v) :
    -v ≤ d/(1+u) ∧ d/(1+u) ≤ v ∧
    -v^2 ≤ d/(1+u)-d ∧ d/(1+u)-d ≤ v^2 := by
  have hp : 0 < 1+u := by linarith
  have hd : 0 ≤ d := by rw [h]; exact mul_nonneg hv (by linarith)
  have ha : 0 ≤ d/(1+u) := div_nonneg hd hp.le
  have hb : d/(1+u) ≤ v := by
    rw [div_le_iff₀ hp]
    linarith only [h,mul_le_mul_of_nonneg_left hu hv]
  have iden : d/(1+u)-d = -(d/(1+u))*u := by field_simp; ring
  refine ⟨by linarith,hb,?_⟩
  rw [iden]
  constructor
  · linarith only [mul_le_mul_of_nonneg_left hu' ha, mul_le_mul_of_nonneg_left hb hv]
  · linarith only [mul_le_mul_of_nonneg_left hu ha, mul_le_mul_of_nonneg_left hb hv]

theorem finiteExample (H a b c e l : ℝ)
    (ha : a = (1-1/4)*(1/16))
    (hb : b = a*(1+(1/4)*(1/4))^2/((1-1/4)^2*(1/4)))
    (hc : c = a*(1+(1/4)*(1/2))^2/((1-1/4)^2*(1/2)))
    (hr : e^2 ≤ 2*4096*(1/10))
    (hw : a*4096 ≤ 2*(1+b+c)*H+e)
    (hl : l ≤ 694/1000) : 74*l < H := by
  subst b
  subst c
  subst a
  have he : e < 2863/100 := by
    by_contra h
    have k := le_of_not_gt h
    linarith only [hr,mul_self_le_mul_self (by positivity) k]
  linarith only [he, hw,hl]

theorem localExample (v : ℝ) (hv : 0 ≤ v) (hv' : v ≤ 1/2)
    (he : 1/16 = v*(1-v)) :
    8190*v^4/(2*(1-v^2)) < 83/1000 := by
  have ht : v ≤ 67/1000 := by
    by_contra h
    have k := le_of_not_ge h
    linarith only [he, mul_nonneg (sub_nonneg.mpr k)
      (show 0 ≤ 1-67/1000-v by linarith)]
  have h2 := mul_self_le_mul_self hv ht
  have h4 := mul_self_le_mul_self (by positivity) h2
  rw [div_lt_iff₀ (by linarith only [h2])]
  linarith only [h4,h2]

#print axioms monotoneBridge
#print axioms tightFilter
#print axioms finiteExample
#print axioms localExample
end Choices

namespace Choices
open Finset
-- One record for each past before a witness pair, averaged with mass 'mass'.
structure Witness (A Z : Type) [Fintype A] [Fintype Z] where
  p : A → ℝ
  b : Z → ℝ
  r : Z → A → ℝ
  u : Z → A → ℝ
  x : A → ℝ
  y : A → ℝ
  mass : ℝ
  pos : 0 ≤ mass
  hp : law p
  hb : law b
  hr : ∀ z, law (r z)
  hu : ∀ z, law (u z)
  hx : ∀ i, (x i)^2 ≤ 1
  hy : ∀ i, (y i)^2 ≤ 1
  hm : ∀ i, ∑ z, b z*r z i = p i
  prod : ∀ z, E (u z) (fun i => x i*y i) = E (r z) x * E (r z) y

variable {A Z I J : Type} [Fintype A] [Fintype Z] [Fintype I] [Fintype J]
noncomputable section
def Witness.cov (v : Witness A Z) :=
  E v.p (fun i => v.x i*v.y i) - E v.p v.x * E v.p v.y

def Witness.info (v : Witness A Z) (L : ℝ → ℝ) :=
  ∑ z, v.b z*D L (v.r z) v.p

def Witness.loss (v : Witness A Z) (L : ℝ → ℝ) :=
  ∑ z, v.b z*D L (v.r z) (v.u z)

theorem witnessBound {L : ℝ → ℝ} (h : LogSpec L) (arch : UnboundedNaturals)
    (v : I → J → Witness A Z) (w : I → ℝ) (s H B M err : ℝ)
    (hH : 0 ≤ H) (hM : 0 < M)
    (hm : ∑ i, ∑ j, (v i j).mass = M)
    (hw : ∀ i, 0 ≤ w i) (hu : ∀ i, w i ≤ 1) (hb : ∑ i, w i ≤ B)
    (signal : ∀ i j, (v i j).mass ≠ 0 → s ≤ w i * (v i j).cov)
    (hi : ∀ i, ∑ j, (v i j).mass*(v i j).info L ≤ H)
    (he : ∑ i, ∑ j, (v i j).mass*(v i j).loss L ≤ err) :
    s*M ≤ 2*B*H ∨ (s*M-2*B*H)^2 ≤ 2*M*err := by
  rcases le_or_gt (s*M) (2*B*H) with le | gt
  · exact Or.inl le
  right
  refine converse (fun i => ∑ j, (v i j).mass) w
    (fun i => ∑ j, (v i j).mass*(v i j).info L)
    (fun i => ∑ j, (v i j).mass*(v i j).loss L)
    hH hm hw hb hi he ?_ hM (sub_pos.mpr gt)
  intro t ht i
  simp only [mul_sum, ← sum_add_distrib]
  refine sum_le_sum fun j _ => ?_
  let r := v i j
  by_cases z : (v i j).mass = 0
  · simp [z]
  have sig := signal i j z
  have p := pair h arch r.hp r.hb r.hr r.hu r.hx r.hy r.hm r.prod (w i) t (hw i) ht
  change t*w i*r.cov ≤ 2*t*w i*r.info L + r.loss L + (t*w i)^2/2 at p
  have small : (w i)^2 ≤ 1 := by simpa [pow_two] using mul_le_mul (hu i) (hu i) (hw i) zero_le_one
  have g := mul_le_mul_of_nonneg_left small (sq_nonneg t)
  change s ≤ w i*r.cov at sig
  have step : t*s ≤ 2*t*w i*r.info L + r.loss L + t^2/2 := by
    linarith only [mul_le_mul_of_nonneg_left sig ht.le,p,g]
  have final := mul_le_mul_of_nonneg_right step r.pos
  unfold r at final
  linarith only [final]
#print axioms witnessBound
end
end Choices

namespace Choices

-- Section 9.1. Exponential tilting changes the boundary fields, not r.
theorem tiltedBridge (a b r : ℝ) (ha : a^2 ≤ 1) (hb : b^2 ≤ 1)
    (hr : 0 ≤ r) (hr' : r ≤ 1) (h : 0 < 1+a*b*r) :
    r*(1-a^2)*(1-b^2)/(1+a*b*r)^2 ≤ r := by
  have h₁ : 0 ≤ 1-(a^2+b^2)/2 := by linarith
  have h₂ : 1-(a^2+b^2)/2 ≤ 1+a*b*r := by
    linarith only [mul_nonneg hr (sq_nonneg (a+b)),
      mul_nonneg (sub_nonneg.mpr hr') (add_nonneg (sq_nonneg a) (sq_nonneg b))]
  have h₃ : (1-a^2)*(1-b^2) ≤ (1+a*b*r)^2 := by
    linarith only [sq_nonneg (a^2-b^2),mul_self_le_mul_self h₁ h₂]
  rw [div_le_iff₀ (by positivity)]
  linarith only [mul_le_mul_of_nonneg_left h₃ hr]

-- The hypothesis is the one-dimensional variational inequality in the text.
theorem sumTest (x y r D : ℝ) (hr : 0 ≤ r)
    (test : ∀ t : ℝ, t*(x+y)-(1+r)*t^2 ≤ D) : x*y ≤ (1+r)*D := by
  have h : 0 < 1+r := by positivity
  have z := mul_le_mul_of_nonneg_left (test ((x+y)/(2*(1+r)))) h.le
  have iden : (1+r)*(((x+y)/(2*(1+r)))*(x+y)-(1+r)*((x+y)/(2*(1+r)))^2)
      = (x+y)^2/4 := by field_simp; ring
  linarith only [z,iden,sq_nonneg (x-y)]

-- For boundaries with squared magnitude at most 1/4, r ranges up to 1/2.
theorem costRatio {r s : ℝ} (hr : 0 < r) (hrs : r ≤ s) (hs : s ≤ 1/2) :
    (1+s)*(1+s/4)^2/s ≤ (1+r)*(1+r/4)^2/r := by
  have h := hr.trans_le hrs
  have prod : r*s ≤ 1/4 := by
    linarith only [mul_le_mul (hrs.trans hs) hs h.le (by positivity)]
  have bound : r*s*(9+r+s) ≤ 16 := by
    have small : 9+r+s ≤ 10 := by linarith
    linarith only [mul_le_mul prod small (by positivity) (by positivity)]
  rw [div_le_div_iff₀ h hr]
  linarith only [mul_nonneg (sub_nonneg.mpr hrs) (sub_nonneg.mpr bound)]

theorem strongerExample (H e l : ℝ)
    (hr : e^2 ≤ 2*4096*(1/10))
    (hw : (3/64:ℝ)*4096 ≤ (17/16 + (5/4)*(289/768) + (3/2)*(27/128))*H+e)
    (hl : l ≤ 694/1000) : 127*l < H := by
  have he : e < 2863/100 := by
    by_contra h
    have k := le_of_not_gt h
    linarith only [hr,mul_self_le_mul_self (by positivity) k]
  linarith only [he, hw,hl]

#print axioms tiltedBridge
#print axioms sumTest
#print axioms costRatio
#print axioms strongerExample
end Choices
