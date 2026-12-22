import Kernel

/-!
Binary64 tests of the column algorithms. The input and output records use
unsigned decimal representations of IEEE 754 bit patterns, in column order.
-/

open Papers.GSXO.V10
namespace Cases
abbrev Vec := Array Float

def vec (m : Nat) (f : Nat → Float) : Vec :=
  (Array.range m).map f

def ops (m : Nat) : Ops Float Vec :=
  ⟨0, (· + ·), (· - ·), (· * ·), (· / ·), Float.sqrt,
   fun x y => acc (0 : Float) (· + ·) (fun i => x[i]! * y[i]!) m,
   Array.replicate m 0, fun x y => vec m fun i => x[i]! + y[i]!,
   fun x y => vec m fun i => x[i]! - y[i]!,
   fun c x => x.map fun v => c * v, fun x d => x.map fun v => v / d⟩

def bits (x : Vec) := x.toList.map fun v => toString v.toBits

def emit (label : String) (m n : Nat) (a : Col Vec) : IO Unit := do
  for (name, alg) in [("GSXO", Method.gsxo), ("MGS", .mgs), ("CGS", .cgs)] do
    let p := run (ops m) alg a n
    let cols := List.range n
    let input := cols.flatMap fun j => bits (a j)
    let q := cols.flatMap fun j => bits (p.q j)
    let r := cols.flatMap fun j => bits (vec n fun i => p.r i j)
    let w := cols.flatMap fun j => bits (p.w j)
    let header := [label, name, toString m, toString n]
    IO.println (String.intercalate " " (header ++ input ++ q ++ r ++ w))

/-- Four unit columns with dyadic entries, followed by four zero rows. -/
def frame (j : Nat) : Vec :=
  vec 8 fun i =>
    if i ≥ 4 then 0 else
      if ((i &&& j) == 1 || (i &&& j) == 2) then -0.5 else 0.5

def bidiagonal (ρ : Float) : Col Vec
  | 0 => frame 0
  | j+1 => (ops 8).sub (frame (j+1)) ((ops 8).scale ρ (frame j))

def fixed : IO Unit := do
  for (name, ρ) in [("half", (0.5 : Float)), ("two", 2), ("negative", -2), ("three", 3)] do
    let a := bidiagonal ρ
    emit name 8 4 a
    emit (name ++ "_rev") 8 4 (fun j => a (3-j))
  emit "singleton" 4 1 (fun _ => #[3, -4, 0, 0])
  emit "row" 5 4 (fun j => vec 5 fun i =>
    if i == 0 then 1 else if i == j+1 then 1/1048576 else 0)

def readCase (line : String) : IO Unit := do
  match line.splitOn " " with
  | label :: rows :: cols :: tail =>
    let m := rows.toNat!
    let n := cols.toNat!
    let data := tail.toArray.map (fun x => Float.ofBits x.toNat!.toUInt64)
    unless 0 < n && n ≤ m && data.size == m*n do
      throw (IO.userError s!"Invalid dimensions for {label}")
    emit label m n (fun j => vec m fun i => data[m*j+i]!)
  | _ => throw (IO.userError "Expected a name, dimensions and entries")

end Cases

def main (args : List String) : IO Unit := do
  Cases.fixed
  for path in args do
    for line in (← IO.FS.lines path) do
      unless line.isEmpty do Cases.readCase line
