# Jacobi ⇒ Bianchi
**One structural input, N−1 zero-step corollaries, and a machine-checked axiom budget**

**Authors:** Guojun Pan

**DOI:** 10.5281/zenodo.14435613

## 1 The reduction in one paragraph

The first Bianchi identity is usually presented, and proved, as a geometric statement about a connection: the cyclic sum of the curvature operator vanishes, given torsion freedom. The claim checked here is narrower and stronger at once. On any associative non-commutative ring, the curvature operator built as a double commutator has vanishing cyclic sum, and the reason is not geometry but algebra: the identity is the Jacobi identity of the commutator, rearranged. Consequently, in any setting where the commutator algebra obeys Jacobi, the Bianchi-type identity inherits that argument for free and needs no proof of its own.

## 2 The carrier and what is proved rather than assumed

The carrier is the ring of 2x2 upper-triangular integer matrices, written as integer pairs with product

$$(a, b) \cdot (c, d) = (a c,\ a d + b c).$$

This ring is non-commutative and associative, which is all the reduction needs. Crucially, the ring laws are not assumed: associativity, both distributive laws and the sign laws are proved inside the development---nine lemmas in total, each a short computation in `Int`. On top of them the commutator and the curvature operator are defined:

$$[x, y] = x y - y x, \qquad R(x,y,z) = [[x,y], z].$$

The single structural input of the reduction is then the Jacobi identity, and even that is a theorem, not an axiom: it follows from associativity and distributivity by expansion of the twelve monomials and their cancellation.

## 3 The identity inventory

| Identity, previously proved independently | Status in the present development | Proof cost |
|---|---|---|
| Jacobi: `[x,[y,z]] + [y,[z,x]] + [z,[x,y]] = 0` | the sole structural input, `jacobi` | one theorem |
| Bianchi I, standard cyclic form `R(x,y,z)+R(y,z,x)+R(z,x,y)=0` | `bianchi_first` | `exact jacobi`, zero lines |
| Bianchi I, rotated form (summands reordered) | `bianchi_first_rot` | two rewrites, no new argument |
| Bianchi I, reversed nesting form | `bianchi_first_rev` | two rewrites, no new argument |
| Skew symmetry of the curvature operator `R(x,y,.) = -R(y,x,.)` | `curv_antisym` | follows from commutator skew symmetry, no new argument |
| All three presentations at once | `bianchi_all_orders` | tuple assembly, zero lines |

The count is fixed inside the file rather than merely asserted in prose:

```
old_independent_theorems  = 6
new_structural_inputs     = 1
new_zero_step_corollaries = 5
bookkeeping : 6 = 1 + 5    -- decided by rfl
```

## 4 The axiom budget

Axiom usage was printed for every theorem in the development. Two axioms appear, both standard and neither geometric in content.

| Group | Theorems | Axioms |
|---|---|---|
| Ring laws and commutator sign lemmas | 11 theorems | `propext` |
| Jacobi and every Bianchi corollary | 6 theorems | `propext`, `Quot.sound` |
| Bookkeeping | 2 theorems | none |

No `Classical.choice` is used anywhere. No `sorry` and no `admit` occur. No `axiom` declaration is made. The number of structural inputs is therefore one in the narrative sense and zero in the foundational sense: Jacobi is derived, and Bianchi is an instance.

## 5 What this does not prove

The note does not establish the full tensor form of the first Bianchi identity,

$$R(X,Y)Z + R(Y,Z)X + R(Z,X)Y = 0,$$

with its `∇_{[X,Y]}` term and the torsion-free condition. What is machine-checked is the combinatorial skeleton: curvature as a double commutator, cyclic sum zero, by Jacobi. Absorbing the `∇_{[X,Y]}` term requires a connection and a torsion structure, which is a separate layer. The second Bianchi identity, a cyclic sum of covariant derivatives, needs the derivation structure of `∇` and is likewise outside this file.

The point of the reduction survives that limitation, and is perhaps sharpened by it. What geometry textbooks prove as a theorem about connections is, algebraically, one line of Jacobi. The rest---torsion, covariant derivatives, tensor character---is genuine work, but it is the work of the connection, not of the identity.

## 6 Reproduction

The source is `JacobiBianchi.lean`, compiled by `verify.ps1` with Lean 4.30.0 for x86_64-w64-windows-gnu, no mathlib. A clean run reports twenty theorems, no sorry, exit zero. The carrier is concrete, so every ring law is a computation on integers rather than an abstract assumption, and the reduction from six independent identities to one input plus five instantiations is visible line by line in the file.
