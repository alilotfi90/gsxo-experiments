module

/-!
# Shared column algorithm

Active indices are 0,…,k−1. All loops are ordered. The scalar and vector operations
are parameters of the same program for the real proofs and the executable tests.
Division is total in the underlying arithmetic. The proof for independent columns
shows that the exact divisions reached by either method have positive denominators.
-/

namespace Papers.GSXO.V10
@[expose] public section

structure Ops (F V : Type) where
  zero : F
  plus : F → F → F
  minus : F → F → F
  times : F → F → F
  divide : F → F → F
  root : F → F
  dot : V → V → F
  origin : V
  add : V → V → V
  sub : V → V → V
  scale : F → V → V
  byScalar : V → F → V

inductive Method
  | gsxo | mgs | cgs
  deriving Repr, DecidableEq

variable {F V : Type}

/-- Left to right summation, with a separate product at each index. -/
def acc {T : Type} (z : T) (add : T → T → T) (f : Nat → T) : Nat → T
  | 0 => z
  | k+1 => add (acc z add f k) (f k)

variable (o : Ops F V)

abbrev Sq (F : Type) := Nat → Nat → F
abbrev Col (F : Type) := Nat → F

def prod (x y : Col F) (k : Nat) : F :=
  acc o.zero o.plus (fun i => o.times (x i) (y i)) k

/-- Form the lower triangle only, and read the other triangle by symmetry. -/
def gram (q : Col V) (i j : Nat) : F :=
  if j ≤ i then o.dot (q i) (q j) else o.dot (q j) (q i)

/-- Lower triangular Cholesky, using inner products computed before subtraction. -/
def chol (x : Sq F) : Nat → Sq F
  | 0 => fun _ _ => o.zero
  | k+1 =>
    let l := chol x k
    let d := o.root (o.minus (x k k) (prod o (l k) (l k) k))
    fun i j => if j = k then
      if i = k then d
      else if k < i then o.divide (o.minus (x i k) (prod o (l i) (l k) k)) d
      else o.zero
    else l i j

def forward (l : Sq F) (s : Col F) : Nat → Col F
  | 0 => fun _ => o.zero
  | k+1 =>
    let y := forward l s k
    let t := o.divide (o.minus (s k) (prod o (l k) y k)) (l k k)
    fun i => if i = k then t else y i

/-- The last t rows are solved. Each inner product is in increasing index order. -/
def backward (l : Sq F) (y : Col F) (k : Nat) : Nat → Col F
  | 0 => fun _ => o.zero
  | t+1 =>
    let r := backward l y k t
    let i := k - (t+1)
    let p := prod o (fun j => l (i+1+j) i) (fun j => r (i+1+j)) t
    let c := o.divide (o.minus (y i) p) (l i i)
    fun j => if j = i then c else r j

def solve (x : Sq F) (s : Col F) (k : Nat) : Col F :=
  let l := chol o x k
  backward o l (forward o l s k) k k

structure Step (F V : Type) where
  r : Col F
  w : V

/-- MGS updates the vector after each dot product. -/
def modified (q : Col V) (a : V) : Nat → Step F V
  | 0 => ⟨fun _ => o.zero, a⟩
  | k+1 =>
    let t := modified q a k
    let c := o.dot (q k) t.w
    ⟨fun i => if i = k then c else t.r i, o.sub t.w (o.scale c (q k))⟩

def projection (q : Col V) (r : Col F) (k : Nat) : V :=
  acc o.origin o.add (fun i => o.scale (r i) (q i)) k

def step (alg : Method) (q : Col V) (a : V) (k : Nat) : Step F V :=
  match alg with
  | .mgs => modified o q a k
  | .gsxo =>
    let s := fun i => o.dot (q i) a
    let r := solve o (gram o q) s k
    ⟨r, o.sub a (projection o q r k)⟩
  | .cgs =>
    let s := fun i => o.dot (q i) a
    ⟨s, o.sub a (projection o q s k)⟩

structure Factors (F V : Type) where
  q : Col V
  r : Sq F
  w : Col V

def run (alg : Method) (a : Col V) : Nat → Factors F V
  | 0 => ⟨fun _ => o.origin, fun _ _ => o.zero, fun _ => o.origin⟩
  | k+1 =>
    let prev := run alg a k
    let t := if k = 0 then Step.mk (fun _ => o.zero) (a k)
      else step o alg prev.q (a k) k
    let d := o.root (o.dot t.w t.w)
    let v := o.byScalar t.w d
    ⟨fun i => if i = k then v else prev.q i,
      fun i j => if j = k then
        if i < k then t.r i else if i = k then d else o.zero
      else prev.r i j,
      fun i => if i = k then t.w else prev.w i⟩

end
end Papers.GSXO.V10
