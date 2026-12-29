import Init
namespace TD

/- The scalar carrier is a parameter. Only constructive order and algebra
   rules used by the argument are requested. In particular no decision
   procedure for real inequalities is required. -/
class Scalar (R : Type) extends LE R, LT R, Zero R, OfNat R 1,
    Add R, Mul R, Sub R, Div R where
  refl (x : R) : x ≤ x
  trans {x y z : R} : x ≤ y → y ≤ z → x ≤ z
  weak {x y : R} : x < y → x ≤ y
  closed {x : R} : (∀ e : R, 0 < e → x ≤ e) → x ≤ 0
  addMono {a b c d : R} : a ≤ b → c ≤ d → a+c ≤ b+d
  mulMono {x y z : R} : 0 ≤ x → y ≤ z → x*y ≤ x*z
  positive {x y : R} : 0 ≤ x → 0 ≤ y → 0 ≤ x*y
  plus {x y : R} : 0 ≤ x → 0 ≤ y → 0 ≤ x+y
  one : (0 : R) ≤ 1
  add0 (x : R) : x+0=x
  zeroMul (x : R) : 0*x=0
  unit (x : R) : 1*x=x
  comm (x y : R) : x*y=y*x
  assoc (x y z : R) : (x*y)*z=x*(y*z)
  dist (x y z : R) : (x+y)*z=x*z+y*z
  leftDist (x y z : R) : x*(y+z)=x*y+x*z
  subNonneg {x y : R} : y ≤ x → 0 ≤ x-y
  subLe {x y : R} : 0 ≤ y → x-y ≤ x
  subZero {x y : R} : x-y ≤ 0 ↔ x ≤ y
  cancel {x y z : R} : 0 < z → z*x ≤ z*y → x ≤ y
  clear {x y z : R} : 0 < z → (x/z ≤ y ↔ x ≤ z*y)
  below {x y z : R} : 0 < z → (x ≤ y/z ↔ z*x ≤ y)

open Scalar
variable {R I : Type} [Scalar R]

def dot (row : List (R × I)) (x : I → R) : R :=
  match row with
  | [] => 0
  | (a,i)::r => a*x i + dot r x

theorem dotMono (r : List (R × I)) (x y : I → R)
    (pos : ∀ a ∈ r, 0 ≤ a.1) (h : ∀ i, x i ≤ y i) : dot r x ≤ dot r y := by
  induction r with
  | nil => exact refl _
  | cons a r ih =>
    cases a with
    | mk c i =>
      exact addMono (mulMono (pos (c,i) (.head _)) (h i))
        (ih fun a ha => pos a (.tail _ ha))

theorem dotScale (r : List (R × I)) (x : I → R) (u : R) :
    dot r (fun i => x i*u) = dot r x*u := by
  induction r with
  | nil => exact (zeroMul u).symm
  | cons a r ih =>
    cases a with
    | mk c i =>
      simp only [dot, ih, dist, assoc]

theorem dotCap (r : List (R × I)) (x : I → R) (u : R)
    (pos : ∀ a ∈ r, 0 ≤ a.1) (h : ∀ i, x i ≤ u) :
    dot r x ≤ dot r (fun _ => 1)*u := by
  rw [← dotScale]
  exact dotMono r _ _ pos (fun i => by rw [unit]; exact h i)

/- D is a derivative on the current smooth piece. This one-sided uniform
   Taylor remainder is the only regularity needed for an upper comparison. -/
def Modulus (domain : R → Prop) (x D : R → I → R) : Prop :=
  ∀ ε : R, 0 < ε → ∃ δ : R, 0 < δ ∧
    ∀ t h : R, domain t → domain (t+h) → 0 ≤ h → h ≤ δ →
      ∀ i, x (t+h) i ≤ x t i + h*D t i + h*ε

/- A small Euler step has nonnegative rows of mass at most 1+d.
   d can be K h for K ≥ 1 and K above the row sums of A. -/
def MetzlerStep (A : R → (I → R) → I → R) (t h d : R) : Prop :=
  ∀ i, ∃ r : List (R × I), (∀ a ∈ r, 0 ≤ a.1) ∧
    dot r (fun _ => 1) ≤ 1+d ∧ ∀ v, v i+h*A t v i = dot r v

inductive Walk (domain : R → Prop) (A : R → (I → R) → I → R)
    (δ start : R) : R → R → Prop where
  | beginAt : Walk domain A δ start start 0
  | step {t u h d : R} : Walk domain A δ start t u →
      domain t → domain (t+h) → 0 ≤ h → h ≤ δ → h ≤ d →
      0 ≤ u → u ≤ 1 → MetzlerStep A t h d →
      Walk domain A δ start (t+h) (u+d+d)

theorem eulerPolygon {domain : R → Prop} {A : R → (I → R) → I → R}
    {x D : R → I → R} {ε δ a b v : R} (pe : 0 < ε)
    (diff : ∀ t h : R, domain t → domain (t+h) → 0 ≤ h → h ≤ δ →
      ∀ i, x (t+h) i ≤ x t i + h*D t i + h*ε)
    (ineq : ∀ t, domain t → ∀ i, D t i ≤ A t (x t) i)
    (initial : ∀ i, x a i ≤ 0) (mesh : Walk domain A δ a b v) :
    ∀ i, x b i ≤ v*ε := by
  induction mesh with
  | beginAt => rw [zeroMul]; exact initial
  | @step t u h d _ here there ph small hd pu cap met ih =>
    intro i
    obtain ⟨row,pos,mass,act⟩ := met i
    have hu := weak pe
    have up := positive pu hu
    have bd := dotCap row (x t) (u*ε) pos ih
    have hmass : dot row (fun _ => 1)*(u*ε) ≤ (1+d)*(u*ε) := by
      rw [comm, comm (1+d)]
      exact mulMono up mass
    have grow : (1+d)*(u*ε) ≤ u*ε+d*ε := by
      rw [dist, unit]
      apply addMono (refl _)
      apply mulMono (trans ph hd)
      rw [comm]
      have m := mulMono hu cap
      rw [comm ε (1:R), unit] at m
      exact m
    have dir := addMono (refl (x t i)) (mulMono ph (ineq t here i))
    rw [act] at dir
    have last : h*ε ≤ d*ε := by rw [comm, comm d]; exact mulMono hu hd
    rw [dist, dist]
    exact trans (diff t h here there ph small i)
      (addMono (trans dir (trans bd (trans hmass grow))) last)

/- The grid hypothesis concerns only the operator, interval and scalar
   arithmetic. It has no reference to either solution or its derivative. -/
def Short (domain : R → Prop) (A : R → (I → R) → I → R) (a b : R) : Prop :=
  ∀ δ : R, 0 < δ → ∃ v, Walk domain A δ a b v ∧ v ≤ 1

inductive Cover (domain : R → Prop) (A : R → (I → R) → I → R) (a : R) : R → Prop where
  | start : Cover domain A a a
  | append {b c} : Cover domain A a b → Short domain A b c → Cover domain A a c

theorem continuousComparison {domain : R → Prop} {A : R → (I → R) → I → R}
    {x D : R → I → R} {a : R}
    (fine : ∀ t, domain t → Cover domain A a t)
    (smooth : Modulus domain x D)
    (ineq : ∀ t, domain t → ∀ i, D t i ≤ A t (x t) i)
    (initial : ∀ i, x a i ≤ 0) :
    ∀ t, domain t → ∀ i, x t i ≤ 0 := by
  intro t ht
  have cv := fine t ht
  clear ht
  induction cv with
  | start => exact initial
  | append _ short ih =>
    intro i
    apply closed
    intro ε pe
    obtain ⟨δ,pδ,diff⟩ := smooth ε pe
    obtain ⟨v,path,cap⟩ := short δ pδ
    have bd := eulerPolygon pe diff ineq ih path i
    have m := mulMono (weak pe) cap
    rw [comm ε v, comm ε (1:R), unit] at m
    exact trans bd m

/- Normalized Bernstein evaluation via the de Casteljau recurrence. -/
def bern (s : R) : Nat → (Nat → R) → R
  | 0, c => c 0
  | n+1, c => (1-s)*bern s n c + s*bern s n (fun j => c (j+1))

theorem bernMono (s : R) (hs : 0 ≤ s) (ht : s ≤ 1) (n : Nat)
    (x y : Nat → R) (h : ∀ j, j ≤ n → x j ≤ y j) :
    bern s n x ≤ bern s n y := by
  induction n generalizing x y with
  | zero => exact h 0 (Nat.le_refl _)
  | succ n ih =>
    rw [bern, bern]
    exact addMono (mulMono (subNonneg ht)
      (ih x y (fun j hj => h j (Nat.le_succ_of_le hj))))
      (mulMono hs (ih _ _ (fun j hj => h (j+1) (Nat.succ_le_succ hj))))

theorem bernScale (s k : R) (n : Nat) (x : Nat → R) :
    bern s n (fun i => x i*k) = bern s n x*k := by
  induction n generalizing x with
  | zero => rfl
  | succ n ih =>
    rw [bern, bern, ih, ih (fun i => x (i+1)), dist, assoc, assoc]

theorem quinticNonnegative (s : R) (hs : 0 ≤ s) (ht : s ≤ 1)
    (c : Nat → R) (h : ∀ j, j ≤ 5 → 0 ≤ c j) : 0 ≤ bern s 5 c := by
  have cmp := bernMono s hs ht 5 (fun _ => 0) c h
  have z : ∀ n : Nat, bern s n (fun _ => 0) = 0 := by
    intro n
    induction n with
    | zero => rfl
    | succ n ih => rw [bern, ih, comm _ 0, zeroMul, comm s 0, zeroMul, add0]
  rw [z] at cmp
  exact cmp

theorem degreeSix (s k : R) (hs : 0 ≤ s) (ht : s ≤ 1) (x y : Nat → R)
    (coeff : ∀ j, j ≤ 6 → x j ≤ y j*k) :
    bern s 6 x ≤ bern s 6 y*k := by
  rw [← bernScale]
  exact bernMono s hs ht 6 x _ coeff

/- For L = 1-b(t), b' = ε, the lower gap L y-X has defect
   L(y'-Ay)-εy. The upper gap X-y/L has defect
   (L(Ay-y')-εy)/L². Use den = 1 or L² respectively. -/
theorem barrier {b ε y r den d a : R} (hb : 0 ≤ b) (hh : b ≤ 1)
    (pe : 0 ≤ ε) (py : 0 ≤ y) (res : r ≤ y*ε) (pd : 0 < den)
    (identity : den*(d-a) = (1-b)*r-y*ε) : d ≤ a := by
  have h := mulMono (subNonneg hh) res
  have h' := mulMono (positive py pe) (subLe (x:=(1:R)) hb)
  rw [comm _ (1-b), comm _ (1:R), unit] at h'
  apply subZero.mp
  apply cancel pd
  rw [identity, comm den 0, zeroMul]
  exact subZero.mpr (trans h h')

theorem rationalEnvelope {b x y : R} (p : 0 < 1-b)
    (low : (1-b)*y-x ≤ 0) (high : x-y/(1-b) ≤ 0) :
    (1-b)*y ≤ x ∧ x ≤ y/(1-b) ∧ (1-b)*x ≤ y :=
  ⟨subZero.mp low, subZero.mp high, (below p).mp (subZero.mp high)⟩

theorem compareGap {domain : R → Prop} {A : R → (I → R) → I → R}
    {x D y r den : R → I → R} {b : R → R} {ε a : R}
    (fine : ∀ t, domain t → Cover domain A a t)
    (smooth : Modulus domain x D)
    (initial : ∀ i, x a i ≤ 0)
    (pe : 0 ≤ ε)
    (budget : ∀ t, domain t → 0 ≤ b t ∧ b t ≤ 1)
    (controls : ∀ t, domain t → ∀ i, 0 ≤ y t i ∧ r t i ≤ y t i*ε ∧ 0 < den t i)
    (identity : ∀ t, domain t → ∀ i,
      den t i*(D t i-A t (x t) i) = (1-b t)*r t i-y t i*ε) :
    ∀ t, domain t → ∀ i, x t i ≤ 0 := by
  apply continuousComparison fine smooth _ initial
  intro t ht i
  obtain ⟨pb,hb⟩ := budget t ht
  obtain ⟨py,res,pd⟩ := controls t ht i
  exact barrier pb hb pe py res pd (identity t ht i)

/- Each piece can restart with new derivatives, domain and generator.
   Supply the one-sided gap comparisons and an endpoint inclusion to
   account for outward relaxation of the constraints at each switch. -/
def Inside (l x u : I → R) : Prop := ∀ i, l i ≤ x i ∧ x i ≤ u i

structure Gap (x : R → I → R) (a z : R) where
  domain : R → Prop
  atEnd : domain z
  A : R → (I → R) → I → R
  fine : ∀ t, domain t → Cover domain A a t
  D : R → I → R
  smooth : Modulus domain x D
  ε : R
  pe : 0 ≤ ε
  b : R → R
  budget : ∀ t, domain t → 0 ≤ b t ∧ b t ≤ 1
  y : R → I → R
  r : R → I → R
  den : R → I → R
  controls : ∀ t, domain t → ∀ i, 0 ≤ y t i ∧ r t i ≤ y t i*ε ∧ 0 < den t i
  identity : ∀ t, domain t → ∀ i,
    den t i*(D t i-A t (x t) i) = (1-b t)*r t i-y t i*ε

theorem gapEnd {x : R → I → R} {a z : R} (g : Gap x a z)
    (initial : ∀ i, x a i ≤ 0) : ∀ i, x z i ≤ 0 :=
  compareGap g.fine g.smooth initial g.pe g.budget g.controls g.identity z g.atEnd

inductive Chain (X : R → I → R) (L U : R → I → R) (a : R) : R → Prop where
  | start : Chain X L U a a
  | next {t z : R} {l u : R → I → R} :
      Chain X L U a t →
      (∀ i, l t i ≤ L t i ∧ U t i ≤ u t i) →
      Gap (fun s i => l s i-X s i) t z →
      Gap (fun s i => X s i-u s i) t z →
      (∀ i, L z i ≤ l z i ∧ u z i ≤ U z i) → Chain X L U a z

theorem chaining {X L U : R → I → R} {a z : R}
    (init : Inside (L a) (X a) (U a)) (chain : Chain X L U a z) :
    Inside (L z) (X z) (U z) := by
  induction chain with
  | start => exact init
  | next _ left low high right ih =>
    have hl := gapEnd low fun i => subZero.mpr (trans (left i).1 (ih i).1)
    have hu := gapEnd high fun i => subZero.mpr (trans (ih i).2 (left i).2)
    exact fun i => ⟨trans (right i).1 (subZero.mp (hl i)),
      trans (subZero.mp (hu i)) (right i).2⟩

theorem fissionRatio (r : List (R × I)) (l x u : I → R)
    (pos : ∀ a ∈ r, 0 ≤ a.1) (inc : Inside l x u)
    (p q w : R) (hp : 0 < p) (hq : 0 < q) (hw : 0 < w)
    (pq : p ≤ q) (qw : q ≤ w) (pl : 0 ≤ dot r l/w) (pu : 0 ≤ dot r u/p) :
    dot r l/w ≤ dot r x/q ∧ dot r x/q ≤ dot r u/p := by
  have hl := dotMono r l x pos (fun i => (inc i).1)
  have hu := dotMono r x u pos (fun i => (inc i).2)
  have a := mulMono pl qw
  have b := mulMono pu pq
  rw [comm _ q, comm _ w] at a
  rw [comm _ p, comm _ q] at b
  exact ⟨(below hq).mpr (trans a (trans ((below hw).mp (refl _)) hl)),
    (clear hq).mpr (trans hu (trans ((clear hp).mp (refl _)) b))⟩

theorem ratioCap (s k : R) (hs : 0 ≤ s) (ht : s ≤ 1) (l u : Nat → R)
    (coeff : ∀ j, j ≤ 5 → u j ≤ l j*k) (pl : 0 < bern s 5 l) :
    bern s 5 u/bern s 5 l ≤ k := by
  apply (clear pl).mpr
  rw [← bernScale]
  exact bernMono s hs ht 5 u _ coeff

/- Exact numerator and positive denominator, with cross-multiplied tests. -/
structure Frac where
  num : Int
  den : Nat
  ok : 0 < den
def q (m : Int) (n : Nat := 1) (p : 0 < n := by decide) : Frac := ⟨m,n,p⟩
instance : Add Frac := ⟨fun a b =>
  ⟨a.num*b.den+b.num*a.den,a.den*b.den,Nat.mul_pos a.ok b.ok⟩⟩
instance : Mul Frac := ⟨fun a b =>
  ⟨a.num*b.num,a.den*b.den,Nat.mul_pos a.ok b.ok⟩⟩
def eqQ (a b : Frac) : Bool := decide (a.num*b.den = b.num*a.den)
def kinetics (x y c : Frac) : Frac × Frac × Frac :=
  (q (-3)*x + q 1 2*y + q 1 4*c, q 2*x+q (-1)*y, q 1 8*(x+y+q (-1)*c))
def check3 (v : Frac × Frac × Frac) (x y z : Frac) : Bool :=
  eqQ v.1 x && eqQ v.2.1 y && eqQ v.2.2 z
theorem twoGroup : check3 (kinetics (q 1 2) (q 3 4) (q 5 4))
    (q (-13) 16) (q 1 4) (q 0) = true := by decide
def advance (x y c : Frac) : Frac × Frac × Frac :=
  let v := kinetics x y c
  (x+q 1 4*v.1,y+q 1 4*v.2.1,c+q 1 4*v.2.2)
theorem eulerBlock :
    check3 (advance (q 1) (q 0) (q 0)) (q 1 4) (q 1 2) (q 1 32) = true ∧
    check3 (advance (q 0) (q 1) (q 0)) (q 1 8) (q 3 4) (q 1 32) = true ∧
    check3 (advance (q 0) (q 0) (q 1)) (q 1 16) (q 0) (q 31 32) = true := by decide
end TD
