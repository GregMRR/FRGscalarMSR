# Modules

Each module is a grey box. This file gives, for each one, its objective, its input and output stage, its mathematical
assumptions, the manipulations it performs, its checks, and its `Show…` commands.

## Behaviour common to every module

- **Stages.** Every stage is an immutable Association:
  `<|"Stage" -> name, "Pipeline" -> "DerivativeExpansion", "Fingerprint" -> hash, "Upstream" -> {upstream fingerprints}, data…,
  "Checks" -> {…}, "Warnings" -> {…}, "Timing" -> seconds|>`.
- **Pipelines.** `"Pipeline"` is `"DerivativeExpansion"` or `"LO"` (couplings that are functions of p², design/LOPIPELINE.md). The
  Ansatz infers it (`fn[f, X]` in the density means LO) and every later stage copies it from upstream (Theory keeps its literal).
  DE-only constructors (`ProjectOnMonomials`, `CheckClosure`, `AssembleEquations`, `ExportJulia`) abort on an LO stage
  (`Projection.pipeline`, `Closure.pipeline`, `Assemble.pipeline`, `JuliaExport.pipeline`); `ExportPython` aborts on a DE stage
  (`PythonExport.pipeline`). DE stages keep exactly their former keys (guarded by `tests/acceptance/DEBaseline.wl`).
- **Input validation.** Every constructor checks the `"Stage"` key of its input and recomputes its fingerprint. A stage edited by
  hand, or one whose fields or couplings got a value after it was built, aborts with `Stage.fingerprint`.
- **Failed checks.** A failed check prints a red FAIL block (check name, module, short offending expression, hint) and then
  calls `Abort[]`. In a `math -script` run it calls `Exit[2]` instead, so headless runs exit non-zero. The name of the failed
  check is kept in `$FRGLastFailure`.
- **Summary cards.** Every constructor prints a card: one PASS line per check, warnings, LeafCount, timing and the first 8
  characters of the fingerprint.

---

## Core (`Kernel/Core.wl`)

**Objective.** Shared machinery: assertions, exact zero tests, stage bookkeeping and cards, scalar products.

**Contents.**
- `FRGAssert[name, cond, details, hint]` returns `name` when `cond` is True; otherwise it fails as described above. `details` and
  `hint` are evaluated only on failure.
- `ExactlyZeroQ[expr]` replaces `Simplify[…] == 0` (primer rule 7). It evaluates expr at 3 random rational points and requires
  exact 0 at each:
  - every non-System symbol (couplings, `q`, `k`, `Dim`, …) gets an independent random rational (E12: `Dim` is randomised too);
  - every remaining function atom, such as `r[y]`, `r'[y]`, `r''[y]`, `scal[a,b]`, `GammaAtom[a,b,m][x]`,
    `Derivative[k][GammaAtom[a,b,m]][x]`, gets its own independent random rational, so the identity is tested for arbitrary
    shape functions. Atoms are replaced whole: matching inside `Derivative[k][f[a]]` would give `Derivative[k][number]` = 0 and
    hide every derivative term (design/MOMENTUMPROJECTION.md step 0);
  - if the result is not an exact number, it aborts with `ExactlyZeroQ.numeric`.
- `RandomRationalPoint[syms, seed]`, `PrintCard[stage]`.
- `scal[a, b]` is the scalar product: Orderless, linear over sums and over explicit numbers only (E14). The rules come from
  `DE4plus_fast.wl` §1.
- `wedge[a, b]` = ε_ij a_i b_j in d = 2 (ε₁₂ = +1, design/LEVICIVITA.md). It is antisymmetric, `wedge[a, a]` = 0, and linear
  over sums and explicit numbers. It is kept in canonical order (`wedge[b, a]` → −`wedge[a, b]`), not Orderless.
- Internal `reduceWedge2D[e]` applies the d = 2 identity (F2)
  wedge[a,b] wedge[c,d] = scal[a,c] scal[b,d] − scal[a,d] scal[b,c] until each term has at most one wedge. With a symbolic d
  the p² projection of a wedge² term would be off by d − 1, which is why ε needs the declared d = 2.

**Assumption.** An identity that holds at 3 random rational points is treated as exact. A rational function of degree D in
its variables that vanishes at a random point drawn from M values does so by accident with probability ≤ D/M (the
Schwartz–Zippel bound), so three independent points make an accidental pass negligible.

---

## Theory (`Kernel/Theory.wl`) — `DefineTheory`

**Objective.** Declare the physical scalars, their response fields, the field order and the space dimension.

**Input / output.** Options `"Scalars" -> {φ1, …}` and `"Dimension" -> Dim` (a fresh symbol) or `"Dimension" -> FixedDimension[2]`
(needed by `jac`; the stage then stores `"Dimension" -> 2` and the card says "dimension 2 (declared)"). Output: the `"Theory"` stage, with keys
`Scalars`, `ResponseFields`, `Fields` (in field order), `ResponseOf`, `Dimension`.

**Assumptions.** N = 1 or 2. With 2 scalars, the propagator denominator Δ(ω) has degree 2 in ω, which is the largest degree
v1 integrates in closed form.

**Manipulations.** Creates the symbol `φbar`, in the same context as φ, for each scalar.

**Checks.**
- `Theory.N`: N ∈ {1, 2}.
- `Theory.scalars.*`, `Theory.responseFields.*`, `Theory.dimension.*`: the symbols are plain, not System symbols, not reserved
  (`k q p y t x ω ν`), do not collide with library names, have no definitions, and are not duplicated.
- `Theory.dimension`: a symbol or `FixedDimension[2]`. A literal number, `FixedDimension[3]`, or a `Dim` that got a value aborts.
- `Theory.dimensionDistinct`: `Dim` is not a field (symbolic d only).

**Show.** The card prints the field order.

---

## Ansatz (`Kernel/Ansatz.wl`) — `DefineAnsatz`

**Objective.** Turn the action density of Γ_k into a table of monomials, coefficient × Π(derivatives of single fields), that the
Vertices module Fourier-transforms (milestone 2).

**Input / output.** The Theory stage, plus `"Density" -> expr`, `"Couplings" -> {…}` and `"Pipeline" -> "DerivativeExpansion"`.
Output: the `"Ansatz"` stage. Its key `"Monomials"` is a list of
`<|"Coefficient", "Factors" -> {FieldFactor[φ, n_t, {indices}], …}, "Fields", "FieldCount", "ResponseCount", "TimeOrder",
"MomentumOrder"|>`. When a monomial carries ε (from `jac`), the stage also has `"Epsilon" -> True`; read it with
`Lookup[ansatz, "Epsilon", False]`.

**Assumptions.**
- Couplings depend on k only. They have no t or x dependence and never sit under an operator.
- The density is a polynomial in the fields, at most quartic.
- Any momentum order: the projection downstream is valid for every (p²)ⁿ (design/MOMENTUMPROJECTION.md).
- MSR structure: every monomial contains a response field. There are no linear terms.

**Manipulations.**
1. Each vector sub-expression is given a rank, 0 for scalars and 1 for vectors. Ill-formed expressions abort, for example a
   product of two gradients without a dot, or `div` of a scalar.
2. The operators are expanded by the Leibniz rule until each acts on a single field. For example
   `div[H grad[Psi]] → grad[H]·grad[Psi] + H lap[Psi]`, and `lap[H Psi] → Psi lap[H] + 2 grad[H]·grad[Psi] + H lap[Psi]`.
   Gradients carry explicit spatial indices, and contractions are repeated indices.
3. The density is expanded into monomials. Since the momentum order is ≤ 2, there is at most one summed index, which is
   renamed `SpaceIndex[1]`; equal monomials then combine, and monomials that cancel are dropped (reported as INFO).
4. `jac[a, b]` puts `EpsIndex[1]` on the factors of a and `EpsIndex[2]` on those of b. ε is antisymmetric, so a monomial and
   its copy with the two slots swapped are the same monomial with opposite sign: the smaller of the two factor lists is kept,
   with sign −1 when the swapped one is chosen, and a list equal to its swap is zero (`jac[A, A]`, `jac[A,B] + jac[B,A]` cancel).
   The momentum order of a `jac` monomial is 2, so it has no other spatial index.

**Checks** (named as in the FAIL block).
- `Ansatz.noSystemDerivatives` (E7): no `Dt`, `D`, `Grad`, `Div`, `Laplacian` or `Derivative`.
  - Caveat: System operators applied to explicit coordinates (`Laplacian[H, {x, y}]`) evaluate to 0 before the library sees
    them. Only the package operators are safe.
- `Ansatz.knownSymbols`: every symbol is a field, a declared coupling or `Dim`. An explicit `t` or `x` gets its own hint.
- `Ansatz.couplingsOutsideOperators`: no `dt[nk H]` (every argument of `jac` is checked).
- `Ansatz.operatorArity` (`jac` takes 2 arguments, the others 1), `Ansatz.operatorOnField` (every argument contains a field).
- `Ansatz.epsilonDimension`: `jac` needs `"Dimension" -> FixedDimension[2]`.
- `Ansatz.singleEpsilon`: at most one `jac` per monomial, counted in slots (so `jac[…]^2` aborts): the ε reduction handles one
  pair of ε indices.
- Canonical form (`canonical`, review E9 of MOMENTUMPROJECTION): for every numbering of the summed indices, each factor's index
  list is sorted (derivatives commute) and the factor list is sorted; the smallest is kept, so lap[lap[A]] = div[grad[lap[A]]].
  With ε the same minimum over the slot-swapped list gives the sign (−1) or zero (equal minima). Each factor of a power gets its
  own dummies (`lap[h]^2`, `(grad[h].grad[h])^2`).
- `Ansatz.jacQuadratic`: a quadratic `jac` term is a total derivative, ∂_i(ε_ij A ∂_j B), whose vertex vanishes (F5): it aborts
  instead of leaving a coupling that silently does nothing.
- `Ansatz.indexPairs` (internal): every `SpaceIndex` appears twice; `EpsIndex[1]` and `EpsIndex[2]` once each or not at all.
- `Ansatz.vectorRank`, `Ansatz.vectorSum`, `Ansatz.vectorProduct`, `Ansatz.scalarDensity`: the vector algebra is well formed.
- `Ansatz.polynomial`, `Ansatz.unknownStructure`: the density is polynomial in the fields.
- `Ansatz.MSR`, `Ansatz.noLinear`, `Ansatz.quartic`.
- `Ansatz.pipeline`: only `"DerivativeExpansion"` exists in v1.
- Warning `Ansatz.unusedCouplings`: a declared coupling is absent from the density.

**Show.** `ShowMonomials[ansatz]` prints the table coefficient | fields | operators | order. It is printed automatically by
`DefineAnsatz`. `MonomialString[m]` writes a monomial back in the DSL (the ε pair as `jac[a, b]`).


**LO branch** (design/LOPIPELINE.md L1–L4).
- `fn[f, X]` = f(−∇²) acting on X: X is one field, optionally under grad/lap. The parser tags the factors of X with f in a 4th slot,
  `FieldFactor[φ, nt, ix, f]`, so `fn[fnu, lap[h]]` and `lap[fn[fnu, h]]` give the same monomial. `MonomialString` prints it back
  as `fn[f, …]`; `MonomialFunction[m]` returns f or `None`.
- `"Functions" -> {f -> reference, …}` ties each function to a coupling and states f(0) = 1; its order is the export order.
  `"Pipeline" -> Automatic` (default) is inferred; an explicit value must match (`Ansatz.pipeline`).
- A reference may be `1` (design/LOFLAMBDA.md F2): f(0) = 1 is then a Ward identity, not an η equation (KPZ's f_λ, which
  multiplies iω). A function may also sit in vertex monomials (on the named leg, any constant coefficient), as long as it sits
  in one Γ2 monomial, whose flow it is (KPZ: `fn[flam, hbar] (dt[h] - lamk/2 grad[h].grad[h])`).
- Checks: `Ansatz.fnOneField` (one field inside, one fn per monomial), `Ansatz.functionReference` (declared, fresh, distinct
  references, or 1; each function in exactly one bilinear monomial with coefficient number × reference),
  `Ansatz.functionInGamma2` (a vertex function also sits in a Γ2 monomial), `Ansatz.oneFunctionPerCoefficient` (at most one
  function per (Γ2 entry, ω order)), `Ansatz.omegaFunctionReference` (a function times iω has reference 1; no function × ω²),
  `Ansatz.mixedNotYet` (every ω⁰ bilinear term carries a function, every iω term a number or a reference-1 function).
- LO-only keys: `"Functions"`, `"CouplingKinds"` (`"Function"` for a reference of a function, `"Constant"` otherwise).

---

## Vertices (`Kernel/Vertices.wl`) — `BuildVertices`

**Objective.** Fourier-transform the parsed density and build every vertex Γ⁽ⁿ⁾ (n = 2, 3, 4): the Γ2 matrix and the Γ3 (and Γ4)
functions in the leg convention of CONVENTIONS.md. This replaces the hand-written `Γ3[i]` and `AnsatzBMW` of `DE4plus_fast.wl`.

**Input / output.** The Ansatz stage. Output: the `"Vertices"` stage. Its key `"VertexTable"` maps each field multiset, sorted
in field order, to Γ⁽ⁿ⁾ as a function of all n leg momenta, before the δ is stripped. Accessors:
- `VertexValue[v, {a1,…,an}, {{ω1,q1},…,{ω_{n−1},q_{n−1}}}]`: leg j at (ωj, qj), last leg at −(sum of the others).
- `Gamma2Matrix[v, ω, q]`: entry (a, b) = Γ2_ab(ω,q), leg a at (ω,q), leg b at (−ω,−q). No regulator.
- `Gamma3Matrix[v, i, {ν,p}, {ω,q}]`: entry (a, b) = Γ⁽³⁾_{iab}, leg i at (ν,p), leg a at (ω,q), leg b at −(ν+ω, p+q). This is the
  script's `Γ3[i][ν,p,ω,q]`.

**Assumptions.** Those of the Ansatz. Couplings are constants, so each monomial is a product of independent plane-wave factors.

**Manipulations.**
1. A factor ∂t^{n_t} ∂_{i…} φ at leg l becomes (iω_l)^{n_t} Π(−i q_l,i). A repeated index between legs l and m becomes
   `scal[q_l, q_m]`, and within one factor `scal[q_l, q_l]`. The ε pair, `EpsIndex[1]` at leg l and `EpsIndex[2]` at leg m,
   becomes `wedge[q_l, q_m]`; with the (−i)² prefactor, `jac[A, B]` gives −`wedge[q_A, q_B]` (F3). Γ2 never carries a wedge,
   because `wedge[q, −q]` = 0.
2. The n-th functional derivative of c ∫dt dᵈx Π φ is the sum, over every assignment of the monomial's factors to legs that carry
   the same field, of c Π(symbols). This sum is the full symmetrisation: identical fields give the multiplicity factors (2 for
   φ̄², 3! for φ̄φ³).
3. The prefactors (2π)^{d+1} δ(Σω) δ(Σq) from ∫dt dᵈx and from the derivative normalisation cancel against those in the
   definition of Γ⁽ⁿ⁾. Nothing else remains: there is no 2π factor at vertex level.

**Checks.**
- `Vertices.planeWave` (independent). For every field multiset with n = 2..4, including those with no vertex, set
  φ_a(t,x) = Σ_l ε_l e^{i(ω_l t − q_l·x)}, with explicit 3-component vectors (2 for a declared d = 2, where `jac` becomes
  ∂₁a ∂₂b − ∂₂a ∂₁b and `wedge[a, b]` becomes a₁b₂ − a₂b₁), in the **raw density** using System `D`, `Grad`,
  `Div` and `Laplacian`. The coefficient of ε_1⋯ε_n must equal the derived vertex exactly. This tests the parser and the Fourier
  transform together, independently of their code.
- `Vertices.gamma2Symmetry`, `Vertices.causality` (Γ_φφ = 0), `Vertices.gamma2Polynomial`. These are implementation checks (E11):
  near-tautological by construction and labelled as such on the card.
- `Vertices.retardedPole[φ]` (E1) checks the scalar convention.
  - It takes the free response G_{φ̄φ}(ω) = 1/Γ2_{φφ̄}(ω), with couplings at random positive values and q² = 1/2, and requires
    its pole in the upper half plane.
  - The time-mirrored convention or a damping term of the wrong sign aborts.
  - With no damping term (pole on the real axis) or no dt term, the check is inconclusive and reported as a WARN.
- `Vertices.coupledRetardedPoles` reports poles of the unregulated mixed block at one sample for coupled fields.
  Use the propagator's regulated validity conditions over the full loop domain.
- `Vertices.gamma4` identifies an ansatz with a tadpole contribution. See Loops for the independent scalar test.

**Show.** The vertex table, with the convention header, is printed by `BuildVertices`. The commands are `ShowVertexTable[v]`,
`ShowGamma2[v]` and `ShowVertex[v, {Hbar, H, Psi}]`.

**Acceptance (milestone 2).** In `tests/acceptance/ShallowWaterVertices.wl`, the derived Γ2 (regulator off) and Γ3[1..4] equal the
script's `Γ2 /. AnsatzBMW /. form*` and `Γ3[i] /. AnsatzBMW` exactly. The reference definitions are copied mechanically, with
renamed heads, into `tests/reference/DE4plusReference.wl`.


**LO branch.** A tagged factor gives f(q_l²) of its own leg l, so Γ2 contains `fnu[scal[q, q]]`. The plane-wave check
multiplies each plane wave of the field inside `fn[f, X]` by f(k_l²): an independent route for the leg assignment.
`Vertices.gamma2Polynomial` is replaced by `Vertices.gamma2Functions`: every (iω)^m coefficient of Γ2 is a number or
number × reference × (q²)ⁿ × F(q²). The retarded-pole convention check takes F = 1.

---

## Regulator (`Kernel/Regulator.wl`) — `DefineRegulator`

**Objective.** Declare the regulator R_k per field pair and derive ∂sR = k ∂k R. The shape functions stay abstract all the way
to the export.

**Input / output.** The Ansatz stage, plus rules `{a, b} -> R_ab` and `"Shapes" -> {r1, …}`. Output: the `"Regulator"` stage.
- `RegulatorMatrix[reg, s]` and `DsRegulatorMatrix[reg, s]` give the matrices at q² = s.
- `DsRAbstractMatrix[reg]` gives the matrix of abstract symbols `dsR[a, b]`.
- `DsRRules[reg, s]` gives the rules `dsR[a, b] -> derived entry`.

**Conventions (E10).**
- R_ab is the **Γ2-level entry**: what adds to Γ2_ab, including the factor 2 of a diagonal pair. For example,
  `{Hbar, Hbar} -> -2 Dhk q^2 armh[q^2/k^2]` gives (Γ2+R)_{H̄H̄} = −2Dhk q²(aDhk + armh).
- R is ω-independent and even in q, so R_ab = R_ba, and each unordered pair is given once.
- You write the entries with your own `q` (loop momentum) and `k` (RG scale); they are recognised by name. `k` remains the
  scale symbol in every later stage. Your `q` is stored as `"LoopMomentum"`, and the assembled equations are written in
  it.
- Map to `DE4plus_fast.wl`: dsNh = `dsR[H,Hbar]`, dsMh = `dsR[Hbar,Hbar]`, dsNphi = `dsR[Psi,Psibar]`,
  dsMphi = `dsR[Psibar,Psibar]`.

**Assumptions.**
- Couplings depend on k only.
- Shapes enter only as r(y), with y = q²/k².
- The overall amplitude is absorbed into r (Q5b): there is no separate amplitude symbol.

**Manipulations.** ∂sR = Σ_c (∂R/∂c) `dsCoupling[c]` + k ∂R/∂k at fixed q.
- `dsCoupling[c]` = k dc/dk. Downstream it becomes −η c for the couplings that carry anomalous dimensions.
- The chain rule gives k ∂k r(q²/k²) = −2 y r′(y).

**Checks.**
- `Regulator.pairFields` and `Regulator.responsePair`: only φ̄φ and φ̄φ̄ pairs, because a φφ entry would break causality.
- `Regulator.pairOnce` and `Regulator.evenInQ`.
- `Regulator.knownSymbols`: only couplings, q, k and shapes. In particular there is no frequency.
- `Regulator.onlyDeclaredShapes` and `Regulator.shapeArgument`: every shape appears only as r[q²/k²].
- `Regulator.dsRChainRule`: the same ∂sR is computed by a second route (couplings as functions c(k), total derivative) and the
  two results are compared exactly.

**Show.** `ShowRegulator[reg]` prints R_ab and ∂sR_ab. `DefineRegulator` calls it automatically.

---

## Propagator (`Kernel/Propagator.wl`) — `BuildPropagator`

**Objective.** Compute G = (Γ2 + R)⁻¹ symbolically and generically. This replaces the hand-written `G2Implicit`/`proprules`.

**Input / output.** The Vertices and Regulator stages, which must come from the same Ansatz. Output: the `"Propagator"` stage.
- `PropagatorMatrix[prop, ω, s]` gives G in atoms, with `Δ[±ω, s]`.
- `FullMatrix[prop, ω, s]` gives Γ2 + R in atoms.
- `AtomRules[prop]`, `DeltaRules[prop]` and `ValidityConditions[prop]` give the atom values, the Δ rules and the validity
  conditions.

**Abstract atoms (primer rule 1).**
- Each entry of Γ2 + R is a polynomial in iω. For a before b in field order, `GammaAtom[a, b, m][s]` is the coefficient of
  (iω)^m at q² = s. The (b, a) entry is the same polynomial evaluated at −ω.
- Numeric coefficients, such as the 1 in front of iω, stay numbers.
- The atoms get their explicit values (couplings, shapes) only at the very end.

**Mathematics.** In the order (φ1..φN | φ̄1..φ̄N), Γ2 + R = [[0, B(ω)], [B(−ω)ᵀ, C]], where:
- B is the (φ, φ̄) block, with rows φ at frequency ω;
- C is the (φ̄, φ̄) noise block;
- the (φ, φ) block is 0 by causality.

Then
- G_{φ̄φ} = B(ω)⁻¹ = adj B(ω)/Δ(ω). This is the retarded response, with poles at the roots of Δ(ω).
- G_{φφ̄} = (B(−ω)ᵀ)⁻¹, with denominator Δ(−ω).
- G_{φφ} = −(B(−ω)ᵀ)⁻¹ C B(ω)⁻¹, with denominator Δ(ω)Δ(−ω).
- G_{φ̄φ̄} = 0.

Here Δ(ω) = det B(ω) = c0 + c1 (iω) + c2 (iω)², with coefficients `DeltaCoefficient[m]`. For the shallow-water ansatz, c2 = 1,
c1 = 2A and c0 = CC of the script.

**Validity conditions.** All roots of Δ(ω) must lie in the upper half ω-plane (causal poles); every frequency integral assumes
this.
- Write u = iω. A root of Δ in the upper half ω-plane is a root u with negative real part.
- For degree 2, c2 u² + c1 u + c0 has both roots with Re u < 0 exactly when its three coefficients have the same sign: c1/c2 > 0
  and c0/c2 > 0. For the shallow-water ansatz this is A > 0 and CC > 0, as in the primer.
- For degree 1, the condition is c0/c1 > 0.
- The conditions are emitted as an ASSUMPTION: they must hold at every q. The library does not check them; Adimensional carries
  them in minimal dimensionless form and ExportJulia writes them as `causal_poles` (design/CAUSALITY.md).

**Checks.**
- `Propagator.sameAnsatz`, `Propagator.polynomial`, `Propagator.atomsReal`, `Propagator.atomForm`, `Propagator.causalBlock`.
- `Propagator.deltaDegree`: 1 ≤ deg_ω Δ ≤ 2. Degree 3 or more is a future extension; degree 0 means the frequency integrals
  diverge.
- `Propagator.deltaDegreeMatch`: the explicit and atomized determinants have the same frequency degree.
- `Propagator.inverse` and `Propagator.inverseRight`: G·(Γ2+R) = (Γ2+R)·G = 1, exactly at random rationals for every atom, ω
  and q².
- `Propagator.responseBlock`.

**Show.** `ShowPropagator[prop]` prints the atoms, Δ, its coefficients and the validity conditions. `ShowPropagator[prop, {a, b}]`
prints G_ab.

**Acceptance (milestone 3).** In `tests/acceptance/ShallowWaterPropagator.wl`:
- the atoms (Γ_k + R) equal the script's `form*`, with the regulator included;
- Δ equals the script's Δ;
- {c0, c1, c2} = {CC, 2A, 1};
- G equals `G2Explicit /. AnsatzBMW` entry by entry, with Δ abstract on both sides;
- the dsR pattern equals `dsRmat` under the E10 map.

---

## Symmetries (`Kernel/Symmetries.wl`) — `DeclareSymmetries`

This module was added to the design's file list. `ProjectOnMonomials` needs the classification, and the classification needs
no flow, so it can fail early, before any loop is computed.

**Objective.** Classify every monomial (iω)^m (q²)^n, with m ≤ `"Frequency"` and n ≤ `"Momentum"`, of every Γ2 entry. The pair
is (a, b) with a before b in field order; the (b, a) entry is the same polynomial at −ω.

**Input / output.** The Ansatz stage, plus tags `Protected[pairPattern, "Frequency" -> m | {m..} | All, "Momentum" -> …,
"Reason" -> "…"]`, `Neglected[…]` with the same options, and `NonRenormalised[coupling, "Reason" -> "…"]`, plus
`"TruncationOrders" -> <|"Frequency" -> mf, "Momentum" -> mp|>`. Output: the `"Symmetries"` stage, whose `"Classification"`
lists one record per monomial: pair, m, n, class, Γ_k coefficient and reason.

**Classes**, in order of precedence:
- `Causality`: Γ_φφ between two physical fields. Its flow is computed and must vanish.
- `Structure`: odd m in a diagonal entry. Γ2_aa(ω) = Γ2_aa(−ω), so the monomial vanishes identically and is not computed (E5).
- `Protected`: the flow must vanish exactly, otherwise `CheckClosure` aborts with the reason.
  - A monomial that carries a coupling **and** is Protected is a contradiction and aborts (`Symmetries.contradiction`).
  - A numeric coefficient that is also Protected is consistent.
- `DeclaredNumeric`: a numeric coefficient in the ansatz, such as the 1 in front of iω. Its flow must vanish.
- `Declared`: a coefficient carrying couplings. It gives the equation ∂s(coefficient as written) = RHS (Q10).
- `Neglected`: the flow is computed, reported as a warning with its size, and dropped.
- Anything else aborts (`Symmetries.allTagged`).

**Pattern matching.** A pair pattern matches the unordered pair: `{Hbar, _}` matches every entry with an H̄ leg, including
`{Hbar, Hbar}`.

**Checks.**
- `Symmetries.truncation` (card line, any mp), `Symmetries.allTagged` and `Symmetries.contradiction`.
- `Symmetries.truncationCoversAnsatz`: no ansatz monomial lies beyond the truncation.
- `Symmetries.reason`: every tag has a reason.
- `Symmetries.nonRenormalised`.
- WARN for an unused tag.
- ASSUMPTION lines for `NonRenormalised` and for the Ward identities, which are declared, not derived.

**Show.** `ShowClassification[sym]` is printed automatically.


**LO branch** (L7). Declarations only: `Protected[pair, "Frequency" -> 0 | 1, "Momentum" -> n, "Reason" -> …]`,
`Neglected[pairPattern, "Reason" -> …]` (whole Γ2 entries), `NonRenormalised[c, …]`; no `"TruncationOrders"`, no
`"Classification"`. `BuildLOEquations` checks them: the iω tags at p = 0, the ω⁰ tags through `ExternalMomentum.dividedOrders`.
Checks: `Symmetries.arguments`, `Symmetries.tagOptions`, `Symmetries.nonRenormalised`, card line `Symmetries.declarationsLO`.

---

## Loops (`Kernel/Loops.wl`) — `BuildLoopIntegrands`

**Objective.** Build the one-loop integrand of ∂sΓ2_ab(ν,p) at a fixed loop point (ω, q).

**Formula.** With every ∂sR entry kept abstract (`dsR[c,d]`):

  ∂sΓ2_ab(ν,p) = ∫dω/(2π) ∫dᵈq/(2π)ᵈ { Tr[∂sR G(ω,q) Γ3_a(ν,p;ω,q) G(ω+ν,p+q) Γ3_b(−ν,−p;ω+ν,p+q) G(ω,q)]
                                         − ½ Tr[∂sR G(ω,q) Γ4_ab(ν,p;ω,q) G(ω,q)] }

- Γ3_a(ν,p;ω,q) is `Gamma3Matrix`: entry (c,d) = Γ⁽³⁾_{acd}, with leg a at (ν,p), leg c at (ω,q) and leg d at −(ν+ω,p+q).
- Γ4_ab(ν,p;ω,q) has entry (c,d) = Γ⁽⁴⁾_{abcd}, with legs at (ν,p), (−ν,−p), (ω,q) and (−ω,−q).
- The 1/(2π) of the ω-measure is included in the integrand. ∫dᵈq/(2π)ᵈ is left to the numerics.

**Hand derivation (E3/E4).** Independent tests cover the KPZ bubble and a scalar quartic tadpole.
1. **Wetterich equation.** ∂sΓ = ½ Tr[∂sR (Γ⁽²⁾+R)⁻¹]. The fields are bosonic, so this is a plain trace. In Fourier space,
   Tr A = Σ_a ∫dω dᵈq/(2π)^{d+1} A_aa(ω,q).
2. **Inverting in Fourier space.** With the derivative normalisation of CONVENTIONS.md, the second derivative at a uniform
   background is (2π)^{d+1} δ(ω+ω′) δ(q+q′) Γ2_ab(ω,q). The operator inverse then has the same δ structure, with the matrix
   G(ω,q) = (Γ2(ω,q) + R(q))⁻¹.
3. **First field derivative.** δG/δφ_a = −G (δΓ⁽²⁾/δφ_a) G = −G Γ3_a G.
4. **Second field derivative.**
   δ²/δφ_a δφ_b of ½ Tr[∂sR G] = ½ Tr[∂sR (G Γ3_a G Γ3_b G + G Γ3_b G Γ3_a G − G Γ4_ab G)].
5. **The two cubic orderings are equal.** Shift the loop variables (ω,q) → −(ω+ν, q+p) and transpose inside the trace
   (Tr Mᵀ = Tr M), using:
   - ∂sR is symmetric;
   - G_cd(ω,q) = G_dc(−ω,−q), which follows from Γ2_cd(ω,q) = Γ2_dc(−ω,−q);
   - Γ3 is symmetric in its legs.

   The second ordering then becomes the first. Together, the two give the prefactor 1, and the tadpole keeps −½.
6. **Stripping the external δ.** Removing (2π)^{d+1} δ(ν+ν′) δ(p+p′) from both sides of the result of step 4 leaves the measure
   ∫dω dᵈq/(2π)^{d+1} = ∫dω/(2π) ∫dᵈq/(2π)ᵈ.

**What this is and is not tested against.**
- `DE4plus_fast.wl` and its oracle use exactly this formula (`d3Γ`, 1/(2π) included). Agreement with `flowsFAST` therefore
  checks the implementation, **not** the normalisation.
- **KPZ cross-check (`tests/acceptance/KPZ.wl`, milestone 6).** This test is independent of the formula. L. Canet,
  arXiv:2509.01472, Eq. (20), derives the flow of g = v_d k^{d−2} λ² D/ν³ for the same ansatz with the Litim cutoff
  r(y) = (1/y − 1) θ(1 − y). The same flow is used as the reference in `LPA_KPZ_thermal_forcing/lpa/kpz.jl`.
  - The test integrates our dimensionful ν and D equations over q with that cutoff, solves the linear system for η_ν and η_D,
    and compares d − 2 − η_D + 3η_ν with Canet's ratio. The agreement is exact, for symbolic d.
  - This fixes the bubble prefactor 1, its sign and the 2π. It also checks the residues, the frequency and momentum
    projections, and the assembly.
  - It does **not** test the Γ⁽⁴⁾ tadpole (−½), because KPZ has no Γ⁽⁴⁾. It tests only the combination
    d − 2 − η_D + 3η_ν, not each η separately; a compensating error in the ν and D equations is conceivable but would have
    to hold for every d and g.
- In the scalar quartic test, two background derivatives of the original half-trace give the mixed flow
  −u ∂sR/(4a) after frequency integration. The full DE pipeline reproduces this expression.
- A scale-independent regulator entry contributes zero to the insertion. Its value still enters the propagator.

**Checks.** `Loops.sameUpstream` and `Loops.dsRSymmetric`. The normalisation is printed on the card as an ASSUMPTION.

---

## Projection (`Kernel/Projection.wl`) — `ProjectOnMonomials`

**Objective.** For each classified monomial except `Structure`, turn the loop integrand into an ω-integrand at ν = p = 0. This
is pipeline 1: the external variables are set to zero. As a result the only ω-poles left are those of Δ(±ω).

**Operator** (design/MOMENTUMPROJECTION.md M1, any n). The coefficient of (iν)^m (p²)^n is [(∂/∂(iν))^m / m!] applied to the
integrand, followed by the direction average of its s^{2n} Taylor coefficient along p = s e, all at ν = 0, p = 0.
- The loop holds p only in scal[p,p] → s² and scal[p,q] → s c (scal is bilinear, so (p+q)² is already expanded). D[·,{s,2n}]/(2n)!
  at s = 0 leaves a polynomial in c; ⟨c^{2k}⟩ = q^{2k}(2k−1)!!/[d(d+2)⋯(d+2k−2)] (`projCAverage`); odd powers of c vanish by
  degree counting (asserted, `Projection.noOddC`).
- Equivalent to (∇²_p)ⁿ at p = 0 / N_n, N_n = 4ⁿ n! (d/2)_n (M2; N_1 = 2d, N_2 = 8d(d+2)). The old Laplacian trick (exact for
  n ≤ 1 only) is kept test-only in `tests/reference/OldProjection.wl`: the new operator is Expand-identical to it on every
  existing integrand (`tests/acceptance/ProjectionRegression.wl`).
- Literature check at p⁴: `benchmarks/KuramotoSivashinsky` (suite hook `tests/acceptance/KuramotoSivashinsky.wl`). The flows of
  ν, τ (Γ⁽¹¹⁾ at p², p⁴), D and ζ (Γ⁽⁰²⁾ at p⁰, p²) equal Eqs. (34)–(37) of arXiv:2607.15784 exactly, pointwise in q, with generic
  shapes. The time-reversal identities hold at d = 1 and fail at d = 2. Only d = 1 is tested, which does not see the n = 2
  d-normalisation.
- At order p^{2n} the flows contain shape derivatives up to order 2n: the card prints an ASSUMPTION (any explicit shape substituted
  later must be C^{2n}; the library itself accepts only generic declared shapes).
- Derivatives of Δ(ω, s) are completed with Δ = Σ_m c_m(s) (iω)^m, so they come out in `DeltaCoefficient[m]` atoms and their
  s-derivatives.
- **With ε** (`jac`, declared d = 2 only), before anything else:
  - `reduceWedge2D` (F2) leaves at most one wedge per term, so every term is wedge[p,q]^e f(p², p·q, q², ν) with e ∈ {0, 1}
    (wedge[q, q] = wedge[p, p] = 0 and linearity reduce any other wedge to this one);
  - the e = 1 terms are dropped: their projection vanishes for every m and n (M3: the reflection of e about q keeps c and
    flips ε_ij e_i q_j, F4 of LEVICIVITA for n ≤ 1).

**Checks.**
- `Projection.LHS`: the same operator, applied to Γ_k (regulator off), reproduces every classified Γ_k coefficient. Γ_k depends on
  p only through p², so this checks the frequency normalisation and the s-order, not the d-normalisation (MOMENTUMPROJECTION r1 E2).
- `Projection.normalisation` (n ≥ 1 in the truncation): the full projection of (p·q)^{2k}(p²)^{n−k}, k = 0..n, equals
  q^{2k} Γ(k+½)Γ(d/2)/(√π Γ(k+d/2)), a closed form written independently of `projCAverage`.
- `Projection.explicitVectors` (n ≥ 2 only; n ≤ 1 is certified by the regression vs the old operator): every p^{2n} integrand
  equals (∇²_p)ⁿ/N_n on explicit d-vectors, at the declared d, or at d = 1, …, n+1 for a symbolic d (n+1 independent
  d-structures). Uses the sound `ExactlyZeroQ`. About 0.03–0.3 s per KPZ p⁴ integrand.
- `Projection.noOddC` (internal invariant) and `Projection.complete`: no external variable, vector, wedge, s, c, or derivative of
  `scal` or Δ is left.
- With ε: `Projection.epsilonDimension` (d = 2), and `Projection.wedgeOdd`. After F2 every remaining wedge must be
  ±wedge[p, q] to a power ≤ 1, and the projection of the dropped part, (∇²_p)ⁿ on explicit 2-vectors at a random rational
  point, must be exactly 0 (any n). The card counts the integrands with a nonzero dropped part.

**Show.** `ShowIntegrand[projected, nk*Ak]` or `ShowIntegrand[projected, {a, b}, {m, n}]`.

---

## FrequencyIntegration (`Kernel/FrequencyIntegration.wl`) — `IntegrateFrequencies`

**Objective.** Integrate every projected integrand over the real ω axis, exactly. The result contains no ω, no Δ and no square
roots. This replaces the notebook's lookup table and generalises the script's `Iint`/`ωIntegrate`.

**Mathematics.**
- Δ(ω) = c0 + c1 (iω) + c2 (iω)². Its roots z1, z2 lie in the upper half plane (the propagator's validity conditions). Those of
  Δ(−ω) are −z1, −z2, in the lower half plane.
- `FrequencyIntegral[n, a, b, deg]` = ∫ ω^n Δ(ω)^{−a} Δ(−ω)^{−b} dω = 2πi × (sum of the residues at z1, z2), obtained by closing
  the contour in the upper half plane.
- Write z1,2 = iα ± β, with α = c1/(2c2) and β² = (4 c0 c2 − c1²)/(4 c2²). The residue sum is symmetric under z1 ↔ z2, so it is
  even in β, and replacing β² by its value makes it rational in c0, c1, c2.
- This covers overdamped motion (β² < 0) and underdamped motion (β² > 0) alike.
- For degree 1, the single root is z = i c0/c1.
- For a = 0 there is no pole in the upper half plane, so the integral is 0.
- A monomial converges when n − deg·(a+b) ≤ −2. If a DE term exceeds this bound, combine the row over a common denominator
  and check the remaining degree. Resolve the high coefficients against the model where atom abstraction masks an exact cancellation.
- Dispatch is by structure: Δ(ω) → 1/X and Δ(−ω) → 1/Y, then `CoefficientRules` over {ω, X, Y}. Every monomial ω^n X^a Y^b is
  integrated by the memoised `FrequencyIntegral`. Nothing is skipped silently, and nothing depends on rule order.

**Modes.**
- `Declared` monomials are integrated symbolically, in `GammaAtom`, `DeltaCoefficient` and `dsR` atoms.
- `Protected`, `DeclaredNumeric` and `Causality` monomials are checked at three nonsingular exact samples when the projected
  expression is nonzero. Each sample uses the same couplings, shape derivatives and regulator derivatives throughout the row.
  The rational residue expression gives the algebraic zero test on the causal domain. `FrequencyIntegration.nonRationalClosure`
  rejects nonrational expressions whose values can depend on the sampled branch.
- A magnitude for a `Neglected` monomial uses one sample with causal poles. If the sampler finds no such point, the report marks
  the magnitude unavailable and continues.
- `CheckClosure` asserts the zeros and reports the sizes.

**Checks.** `FrequencyIntegration.convergence`, `.evenInBeta`, `.rational`, `.ready`, `.complete` and `.inconclusiveSamples`. The unit tests compare
the results with the script's I(0,1,1) = π/(2AC) and with `NIntegrate`, in the overdamped, underdamped and degree-1 cases.

**Acceptance (milestone 4).** In `tests/acceptance/ShallowWaterFlows.wl`:
- All 9 shallow-water equations equal `flowsFAST/*.wdx` exactly, at random rationals for every symbol and every shape atom.
  This holds both with the abstract dsR mapped to dsNh, … (E10) and with the derived ∂sR substituted on both sides.
- HEQ ≡ 0.
- Every Protected, DeclaredNumeric and Causality flow samples to exactly 0.
- The three frequency terms of script §6b are generated.
- The full suite runs in about 26 s.


**Two pole families (LO).** `FrequencyIntegralFamilies[n, {{a1, b1, deg}, {a2, b2, deg}}]` = ∫ ω^n Π_j Δ_j(ω)^{−a_j} Δ_j(−ω)^{−b_j} dω
for Δ_1 = Δ(·, q²) and Δ_2 = Δ(·, Q²) at external frequency 0: residues at the upper-half-plane roots of both families, each
family's roots iα_j ± β_j eliminated separately (`evenInBeta`, `rational` per family), rational in `FrequencyIntegralC[j, m]`.
`loIntegrate` dispatches over {ω, X_q, Y_q, X_Q, Y_Q} (a single family goes to `FrequencyIntegral`).
`FrequencyIntegration.regularAtCoincidence`: single residues carry 1/(z_q − z_Q); the `Together`-ed sum must have no denominator
that vanishes when the Q data equal the q data. Tests: 1/(Δ_q(ω)Δ_Q(−ω)) = 2π/(l_q + l_Q), NIntegrate (deg 1 and 2), and at
coincidence the two-family integral equals `FrequencyIntegral` of the merged powers.
The DE dispatch `integrate` now aborts with `FrequencyIntegration.singleMomentum` when Δ appears at two momenta (it would give
every pole factor the same residue: π/l_q instead of 2π/(l_q + l_Q)).

**Shifted family (NLO, design/NLOPIPELINE.md N1).** A family `{a, b, deg, "Shifted"}` stands for Δ_j(ω + s_j)^{−a} Δ_j(−ω − s_j)^{−b},
s_j = `FrequencyIntegralShift[j]` real: the poles of the X factors move to z − s_j and stay in the upper half plane. The result is
rational in the coefficients and in s_j. `regularAtCoincidence` maps the Q data to the q data and s_2 → 0 together (for s ≠ 0 the
1/(z_q − z_Q + s) factors are finite). `FrequencyIntegration.shiftToZero` (internal): every shifted result at s = 0 equals the
unshifted one. `loIntegrate[e, ω, {s1, s2}, deg, ν, part]` maps Δ(±(ω + ν), Q²) to the shifted family and returns the full
result, its even part in ν or its odd part divided by iν ("Full", "Even", "Odd"). Each term t = c(ν) R(ν) (c the monomial's
coefficient) gives E[t] = E[c]E[R] + O[c]O[R], O[t] = E[c]O[R] + O[c]E[R]; E[R] and O[R]/(iν) are memoised per exponent
pattern, so ν cancels exactly and the odd part is finite at ν = 0. A Q-only term is shifted back (ω → ω − ν, binomial in ω^n)
and integrated by `FrequencyIntegral`. Tests: shifted families = NIntegrate at s = 3/5, −11/7 (deg 1, deg 2, underdamped),
s → 0 = unshifted, the E/O identities, expectFails `shiftToZero` (a factor 2) and `ready` (Δ(ω + 2ν, Q²)).

---

## Closure (`Kernel/Closure.wl`) — `CheckClosure`

**Objective.** Decide, monomial by monomial, whether the integrated flows close on the ansatz. Then turn each declared
monomial into a flow equation.

**Input / output.** Input: the Integrated stage, plus the Symmetries stage it was projected with. Using any other Symmetries
stage aborts with `Closure.sameSymmetries`. Output: the "Closure" stage, with these keys:
- `Equations`: the declared records, each with `Normalisation`, `Flowing` and `RHS`;
- `Report`: every classified monomial, including those that vanish by structure.

**What happens to each class.**
- **Protected**, **DeclaredNumeric** and **Causality**: all 3 exact samples must be 0. If one is not, the module aborts
  with `Closure.protected`, `Closure.declaredNumeric` or `Closure.causality`; the hint lists the offending monomials and the
  reasons of their tags. A nonzero Protected flow means one of two things: the declared symmetry is not a symmetry of the
  ansatz with this regulator, or the ansatz breaks it.
- **Neglected**: report a value at a causal point when available (see FrequencyIntegration). A nonzero sample identifies a
  generated term. A failed search leaves the magnitude unavailable.
- **Structure**: an INFO count. These monomials are not computed.
- **Declared**: the Γ_k coefficient is split into its pure number (sign included) and the rest, the *flowing combination*
  (Q10, agreed with the user). For example, −2 Dhk aDhk gives normalisation −2 and combination Dhk aDhk. The equation is
  ∂s(combination) = Value/normalisation.
  - Projection returns the coefficient itself (its N_n is already applied). The normalisations therefore equal the LHS factors in
    the script's `jobs` table divided by (2 Dim)ⁿ: −4Dim → −2, −2Dim → −1.

**Assumptions printed.** Every `NonRenormalised` tag with its reason (not checkable in v1, because that needs ∂sΓ⁽³⁾), and
the banner "Ward identities are assumed (the Protected tags), not derived".

**Show.** `ShowClosureReport[closure]` prints a table pair | monomial | class | outcome, preceded by a plain-words
explanation of each class.

**Acceptance.** `tests/acceptance/ShallowWaterClosure.wl`:
- the 9 combinations and normalisations of the script;
- script §6b: iω and ω² in Γ_{HΨ̄} and ω² in Γ_{Ψ̄Ψ̄} are reported as generated.

`tests/unit/ClosureTest.wl` (KPZ) covers the split and the negative test of design §10: a protected term with nonzero flow
(ω² in Γ_{h̄h̄} tagged Protected) aborts. The untagged-monomial negative test is in `SymmetriesTest.wl`, because the
monomial is caught there, before any flow is computed.

---

## Assemble (`Kernel/Assemble.wl`) — `AssembleEquations`

**Objective.** Write every equation in two forms:
- **compact**: scale-stripped atoms and abstract ∂sR entries, as the script's `compact.wdx`;
- **explicit**: the q-integrand in couplings, `dsCoupling[c]`, shapes and `Dim`, ready for FlowRG (design §6 item 10). For a
  declared d = 2 the integrand has the number 2 in place of `Dim`, and the card says "d = 2 (declared)".

**Scale-stripped atoms.** These are generated automatically, replacing the script's hand-written `toAtoms`/`atomVals`.
- Each propagator atom v(s) = `GammaAtom[a,b,m](s)`, with s = q², is written v = c·sⁿ·X. Here c is the number and coupling
  factor common to every term of v, n is the smallest power of s among those terms, and X is what is left.
- When X is a sum, it becomes the atom `ScaleAtom[a,b,m,0]`; when it is a single term, it stays explicit.
- The j-th s-derivative is written c·X_j with X_j = dʲ(sⁿX)/dsʲ. It becomes `ScaleAtom[a,b,m,j]` when it is a sum.
- In shallow water this reproduces the script's atoms exactly: xE = Ak + r, xE1 = Ak + r + y r′, xE2 = (2r′ + y r″)/k², and
  so on, with xL = gk + g2k q² and fl′ = g2k left explicit.
- Check `Assemble.atomSync`: atom form = explicit value, exactly, for every atom and every derivative used.

**Manipulations.**
1. The Δ coefficients and their s-derivatives are replaced by their expressions in GammaAtom atoms.
2. GammaAtom atoms are replaced by their atom forms, with q² = the user's `q`^2 (the regulator's loop-momentum symbol).
3. The result is collected over the dsR entries and brought to canonical form with `Together`. It is checked to be linear
   and homogeneous in dsR (`Assemble.linearInDsR`): the loop is proportional to ∂sR.
4. `compactify`, ported from script §5. The candidates are per-dsR or whole-fraction forms, with the numerator content
   pulled out and nested `Collect` over the atoms: derivative atoms first, then the others in two orders. Small results also
   get a time-limited `Simplify` per dsR coefficient. The smallest explicit LeafCount wins, and it is checked exactly against
   the canonical form (`Assemble.compactExact`).
5. Explicit form: atoms → values, then the derived ∂sR (`DsRRules`) is substituted only here. `Assemble.dsRLinear` checks
   that ∂sR is linear in the `dsCoupling` symbols. `Assemble.noIntermediates` checks that no GammaAtom, ScaleAtom, Δ,
   DeltaCoefficient, dsR, `LoopMomentumSquared` or private symbol remains.

**Output contract per equation.**
- `Flowing`, `Normalisation`, `Pair`, `Frequency`, `Momentum`;
- `Compact`, `CompactForm` (which candidate won), `DsR`;
- `Integrand`: the ∫dᵈq/(2π)ᵈ integrand of ∂s(Flowing);
- `DsCouplings`, `IdenticallyZero`, `LeafCount`. The compact LeafCount counts each ScaleAtom and dsR as one leaf, as the
  script's xE and dsNh do.

The stage also carries:
- `Atoms`: ScaleAtom → explicit value;
- `AtomForms`;
- `ValidityConditions`: `Atoms` and `Explicit`; they must hold at every q, which is checked at run time downstream;
- `DsRRules`, `LoopMomentum`, `Scale`, `Shapes`, `Couplings`, `Dimension`.

Shapes appear as r[q²/k²], r′ and r″. FlowRG binds r″ for its smooth regulators, not for Litim (docs/STATUS.md).

**Show.** `ShowEquation[equations, comb]` prints the compact form, the atoms it uses, the ∂sR entries and the validity
conditions. `EquationOf[equations, comb]` returns the equation record.

**Acceptance.** `tests/acceptance/ShallowWaterEquations.wl`:
- all 9 `Integrand`s equal `flowsFAST/*.wdx` exactly, with the derived ∂sR on both sides;
- compact LeafCounts are no larger than 1.5× the script's `compact.wdx`. In practice they are close or smaller: g2 28 306 vs
  30 130, D2phi 111 465 vs 115 792, Dphi·aDphi 2 141 vs 1 572;
- HEQ ≡ 0;
- assembly takes about 35 s, most of it (20 s) on D2phi.

**LPA acceptance** (`tests/acceptance/ShallowWaterLPA.wl`). The LPA ansatz, DE4plus without the Kk, g2k and D2phik terms,
is derived from scratch, with those three flows reported as Neglected. Its equations equal the old notebooks' exactly:
- `flowsDE4plus_agreed` /. {K, D2ϕ, g2 → 0}, for g, Dϕ, N, Dh and A. This is the input of
  `LPA_KPZ_thermal_forcing/AdimensionalFlowEQGenericReg.nb`.
- `flowsLPAold` with λ = 1, A = 0 and no H-noise regulator, for g, Dϕ, N and Dh, with the LHS factors of
  `shallow_water_DE4plus.nb` §14.

The old-notation map and the provenance are in `tests/reference/legacy/README.md`.

**DE4 against the old notebooks** (`tests/acceptance/ShallowWaterDE4Legacy.wl`).
- Exact agreement with `flowsDE4plus_agreed` for g, Dϕ, N, Dh, A and K.
- Exact agreement with the notebook's `flowsNEW` for g, Dϕ, N, Dh, A, K, H and g2.
- Not compared:
  - the agreed HEQ, which holds only a placeholder symbol;
  - the flowsNEW D2ϕ file, which is corrupt;
  - the agreed g2 and D2ϕ. These contain unsubstituted f″ and, even when completed, disagree with this library, which
    agrees with flowsNEW, flowsFAST and the oracle. See `tests/reference/legacy/README.md`.

---

## ExternalMomentum (`Kernel/ExternalMomentum.wl`) — `BuildLOEquations`

**Objective.** The LO flow equations (design/LOPIPELINE.md step 5): the one-loop ∂sΓ2_ab(ν = 0, p) at generic external momentum,
for an ansatz whose Γ2 couplings are reference × F(p²). Replaces `ProjectOnMonomials`, `IntegrateFrequencies`, `CheckClosure` and
`AssembleEquations`. Input: Loops and Symmetries stages (LO). Output: the `"Equations"` stage with `"Pipeline" -> "LO"`.

**Manipulations.**
- For each pair a ≤ b: `LoopIntegrand[loops, {a, b}, ν, p]` (the DE loop formula), ν = 0, the ω integral by the two-family residues
  (Δ at q² and at Q² = p² + q² + 2 p q c), the atoms explicit (F at q² and Q², shapes, dsCoupling), vectors → magnitudes
  p, q and c = `CosTheta`.
- Flowing coefficients: the (iν)^m coefficient of Γ2_ab(ν, p), m = 0 or 1, is norm × ref × (p²)ⁿ × F(p²); the integrand is
  divided by norm p^{2n} and n is recorded as `P2Divided`. For m = 1 (a function times iω, design/LOFLAMBDA.md F3) the loop is
  differentiated in ν before the ω integral (`deltaCompletion`, then the two-family residues with a double pole at Q).
  Each record: `Function`, `Reference`, `Pair`, `Frequency` (m), `HasEta` (reference ≠ 1), `Normalisation`, `P2Divided`,
  `Prefactor`, `GammaK`, `Flowing` (= ref F(p²)), `Integrand` (∫d^dq/(2π)^d integrand of ∂s(ref F(p²))), `EtaIntegrand` (its
  p → 0 limit: integrand of ∂s ref; `None` without η). In the η rows and the p = 0 checks every function at the external leg
  is F(0) = 1.
- p → 0 and low orders use Projection's `project` (`directionalAverage`, Δ derivatives) and the single-momentum `integrate`.

**Checks** (in this order).
- `ExternalMomentum.unitReference`: a reference-1 function multiplies iω in an entry with a Protected iω tag at p = 0 (the Ward
  identity that keeps f(0) = 1).
- `ExternalMomentum.isotropicAngles`: after vectors → magnitudes nothing depends on the angle except through c (rejects wedge/jac).
- `FrequencyIntegration.regularAtCoincidence` (card line): every two-family integral used.
- `ExternalMomentum.zeroEntries`: entries outside the ansatz (causal, structural) vanish exactly at every p; a `Neglected[pair]`
  tag drops an entry instead (WARN `ExternalMomentum.neglected` with its value).
- `ExternalMomentum.ward`: each Protected iω coefficient flows to exactly 0 at p = 0 (∂/∂(iν), then the p^{2n} average, then
  ν → 0); INFO "Neglected (LO)" at p ≠ 0 for those without a function (with one, it flows: f_λ).
- `ExternalMomentum.etaAtZero`: the η rows hold functions at the external leg only as F(0) = 1, no F′(0) (no reachable
  expectFail: such a model breaks `ward` first).
- `ExternalMomentum.firstDerivativesOnly` (L5): the η rows contain only F, F′, r, r′ (BMWflow has no r″). Checked before
  `dividedOrders` (user decision): with shift symmetry the h-leg vertex is O(p), so a p² row only gets G′(Q); a model that needs
  G″ breaks shift symmetry and would otherwise always stop at `dividedOrders`.
- `ExternalMomentum.dividedOrders`: for a row divided by p^{2n}, every order below vanishes exactly (also the Protected ω⁰ low-p
  entries; a Protected order ≥ n aborts).
- Internal: `ExternalMomentum.pipeline`, `.sameAnsatz`, `.prefactor`, `.functionsFlow`.
- ASSUMPTION `ExternalMomentum.causalPoles`: the roots of Δ at q and at Q in the upper half plane (residue assumption; not
  exported in LO, L8).

**Tests.** `tests/unit/ExternalMomentumTest.wl`: KPZ LO records; the η rows equal the p → 0 limit and, at F = 1, the DE KPZ
flows; expectFail: c4 tadpole (`dividedOrders`), constant vertex c3 h̄h² (`firstDerivativesOnly`), non-Galilean h̄ h ∇²h
(`ward`), no noise function (`zeroEntries`), jac in d = 2 (`isotropicAngles`), a DE stage (`pipeline`), f_λ without its Protected
iω tag (`unitReference`), and the DE-only guards. The f_λ model: `benchmarks/KPZLOLambda` (Kloss kernels at generic f_λ, the DE
at f_λ = 1 + x p², f_λ = 1 → KPZLO).

**NLO (`"ExternalFrequency" -> True`, design/NLOPIPELINE.md).** The functions depend on (ϖ, p), ϖ = `Global`w`; in the loop
every function stays at zero frequency and ϖ enters through G(ω + ϖ, Q) (KCW Eq. 43). Every LO record and check is built first,
unchanged; then each row is replaced by the ϖ-dependent row: a (iϖ)⁰ function's `Integrand` is the even part in ϖ, a (iϖ)¹
function's the odd part divided by iϖ (`loIntegrate` parts), divided by norm p^{2n}. `Together` keeps conjugate denominator
pairs (A ± iB)ⁿ apart; `nloRealDenominator` multiplies them into (A² + B²)ⁿ. Rows gain `IntegrandLO` (the LO row); the stage gains
`"Approximation" -> "NLO"` and `"ExternalFrequency" -> w` (an LO stage has neither key, so it is unchanged). `EtaIntegrand` stays
at ϖ = 0. Checks (each a helper, so that its expectFail feeds a row that breaks the identity only at ϖ ≠ 0):
- `ExternalMomentum.nloLimit`: each row at ϖ = 0 equals its LO row.
- `ExternalMomentum.nloNoiseEven`: an entry with a (iϖ)⁰ function and none at (iϖ)¹ has no odd part. The KPZ omission applies
  when the declared iϖ coefficient at p = 0 vanishes for every ϖ (INFO `ExternalMomentum.wardNeglectedNLO`).
- `ExternalMomentum.nloEvenForOddOnly`: an entry with only an (iϖ)¹ function has zero even flow.
- `ExternalMomentum.nloWardAllFrequencies`: a (iϖ)¹ row with a Protected iω tag vanishes at p = 0 for every ϖ (KCW Eq. 39).
- `ExternalMomentum.nloDividedOrders`: the p⁰ order of a row divided by p² vanishes at every ϖ.
- `ExternalMomentum.nloZeroEntries`: entries outside the ansatz vanish at every ϖ.
- Internal: `ExternalMomentum.options`, `.nloReal` (even parts and odd parts/(iϖ) are real), `.nloP2Divided` (P2Divided ≤ 1).
The p = 0 checks set p to zero in the integrated rows and apply the existing zero-momentum normalization in the loop. They keep ϖ symbolic.
Reference-1 functions require zero momentum order in their quadratic frequency coefficient.

**Show.** `ShowLOEquation[equations, f]`.

---

## Oracle (`Kernel/Oracle.wl`) — `RunOracle`

**Objective.** A numerical cross-check of the assembled equations, by a route independent of Propagator, Projection,
FrequencyIntegration and Assemble. It generalises script §6c.

**Method.** At one random point:
- couplings and `dsCoupling[c]` are random rationals and k is random;
- each shape is a concrete function (1/(1+y²), e^{−y}, 2/(2+y), …);
- d = 2 and d = 3 (`"Dimensions" -> Automatic`); for a declared d = 2, only d = 2. An explicit list must be a subset of
  {2, 3} for a symbolic d, and exactly {2} for a declared d = 2; anything else aborts with `Oracle.declaredDimension`;
- the loop momentum is an explicit d-vector; `wedge[a, b]` becomes a₁b₂ − a₂b₁ once p is explicit.

The point is redrawn until the validity conditions hold, because the symbolic side assumes causal poles. Then, for each
equation:
1. Γ2 + R is built numerically as a matrix polynomial in ω and inverted as a matrix. Γ3, Γ4 and ∂sR are evaluated
   numerically.
2. The loop trace (the formula of Loops) is a rational function of ω with numeric coefficients. It is integrated by
   `NIntegrate` over the real axis, with 40 digits. An absolute accuracy goal stops the search on integrands that vanish.
3. The projections are taken by central finite differences with h = 10⁻⁵:
   - (∇²_p)ⁿ by nested second differences over the tuples (c₁…cₙ) of unit vectors, divided by N_n (2d at n = 1). For n ≥ 1
     the error of 2n-th differences is cut by Richardson extrapolation (h, h/2) and the working precision is raised to
     8 + 10n + 6 + 18 digits (PrecisionGoal 8 + 10n + 6); the precision is part of the memo key, so no point computed for
     n = 0 (40 digits, PrecisionGoal 22, as before) is reused (reviews E3, E15, E19). The card's `Oracle.highMomentum` line says
     that, the oracle running only d = 2, 3, the d-dependence at n ≥ 2 is certified by `Projection.explicitVectors`;
   - d^m/dν^m, divided by iᵐ m!;
   - the normalisation is applied.
4. The result is compared with `Integrand` at the same point: relative error < 10⁻⁸, or absolute for zero flows.
   `"ZeroFlows" -> True` also checks every Protected, DeclaredNumeric and Causality flow. This exercises the ν
   finite differences and gives an independent numerical check of the Ward identities.

**What it does not test.** It shares the vertices and the loop formula (prefactor, −½ tadpole, 1/(2π)) with the symbolic
chain, so it does not test the normalisation (E3/E4). The card says so. The bubble normalisation is tested by the KPZ comparison
with Canet's flow instead (see Loops).

**Acceptance.**
- Shallow water, 9 equations in d = 2 and 3: relative errors ≤ 2·10⁻⁹. This is the finite-difference error, about h²; the
  script used a tolerance of 10⁻⁶. HEQ is numerically 5·10⁻¹³. Runs in 11 s.
- KPZ with zero flows (`AssembleTest.wl`): 20 comparisons in 2 s.
- `jac` in d = 2 (`tests/acceptance/Jacobian2D.wl`): 5 equations, relative errors ≤ 10⁻⁹.
- p⁴ (manual run, KPZ + κ lap[lap[h]], `"Momentum" -> 2`): the κ equation agrees to 10⁻²⁰ in d = 2, 3 (Oracle 26 s).
  The stencil itself is tested in `tests/unit/OracleTest.wl` on F((p+q)²) at n = 2 (error < 10⁻⁹).


**LO branch** (step 6). At random rational couplings, d_s couplings, k, the concrete shapes and concrete positive test
functions F, and explicit vectors p, q in d = 2 and 3 (causal point at q and at Q): numeric inverse of Γ2 + R, the loop at ν = 0
integrated over ω with `NIntegrate`, against `Integrand × norm × p^{2n}`. `"ZeroFlows" -> True` adds the zero entries. A row
of frequency order m = 1 (f_λ) takes the exact ∂ν of the numeric loop (ν symbolic in the numeric matrices), divided by i.
An NLO stage (design/NLOPIPELINE.md N9) is compared at ϖ = 3/10, 7/5, 4 instead: the even part (F(ϖ) + F(−ϖ))/2 or the odd part
(F(ϖ) − F(−ϖ))/(2iϖ) of the numeric loop, against `Integrand` at that ϖ (the ϖ = 0 rows are the LO rows, `nloLimit`).
Acceptance: `benchmarks/KPZNLO` (`KPZNLO.oracle`, 24 comparisons in d = 2, 3).

---

## Stages (`Kernel/Stages.wl`) — `SaveStage`, `LoadStage`

**Objective.** Optional persistence of any stage (Q13).
- `SaveStage[stage, file]` writes the stage, with every stage it embeds, as WDX.
- `LoadStage[file, "Expect" -> {stages…}]` reads it back. It validates the saved and expected stages (an edited stage aborts with
  `Stage.fingerprint`), then checks that the fingerprint of every expected stage appears among the saved stage's
  fingerprints and upstream fingerprints (`StageFingerprints`). Pass, for example, the current theory, ansatz, regulator and
  symmetries from the original build. A fresh rebuild can change their fingerprints. A mismatch aborts with `Stages.stale`.

**Tests.** `tests/unit/StagesTest.wl`:
- a round trip gives the identical stage, which is usable downstream;
- an ansatz with an extra coupling makes the saved stage stale;
- a modified file and a missing file abort.

---

## Dimensions (`Kernel/Dimensions.wl`) — `DeriveDimensions`

**Objective.** Derive the scaling dimension of every coupling, every field and of time from the ansatz, written in a basis the
user chooses: the RG scale k and **N+1 reference couplings** (N = number of scalars). It runs right after `DefineAnsatz`, so the
dimensions can be checked before the expensive part of the pipeline. A loaded `Equations` stage works too:
`DeriveDimensions[AnsatzOf[equations], …]`.

**Assumption.** Γ_k = ∫dt dᵈx 𝓛 has no dimension. [x] = 1/k; [t] is an unknown.

**Manipulations.**
- A dimension is an exponent vector over (k, ref₁, …, ref_{N+1}): the quantity scales as k^x ref₁^{y₁} ⋯ . Exponents may
  depend on the symbolic dimension (`Dim`); with a declared d = 2 they are numbers.
- One linear equation per monomial **term**, where τ = [t]:
  [coefficient term] + Σ[fields] − (number of dt)·τ + (number of spatial indices)·e_k + τ − Dim·e_k = 0.
  Every spatial index counts once: a `SpaceIndex` and each slot of a `jac` (ε_ij) alike. A summed coefficient (e.g.
  `−nk − Ak nk`) gives one equation per term, and all of them must agree.
- Unknowns: τ, the 2N field dimensions, and every coupling that is neither a reference nor declared `"Dimensionless"`.
  References are unit vectors; declared dimensionless couplings are 0.
- The system is overdetermined (e.g. lk appears in three monomials). It is solved exactly and the residual is checked.

**Checks** (each aborts with a readable hint):
- `Dimensions.referenceCount`: exactly N+1 references.
- `Dimensions.freedoms`: with the references treated as unknowns too, the homogeneous system leaves exactly N+1 free units
  besides k. More means an amplitude split such as `nk Ak` is undetermined: declare `Ak` in `"Dimensionless"` (the error
  lists the undetermined unknowns). Fewer means a monomial fixes more than expected, e.g. a φ̄ dt φ term with a coupling in
  front.
- `Dimensions.referencesIndependent`: the references fix all N+1 freedoms (no dimensional relation among them).
- `Dimensions.consistent`: every monomial equation holds; otherwise the conflicting monomials are listed.
- `Dimensions.rescaling` (independent route): the **action** is invariant under the derived change of units. Explicit polynomial
  test fields are put into the density as written (not the parsed monomial table), every quantity of dimension v is multiplied
  by a random s(v), and 𝓛_new(t, x) = s(Dim e_k − τ) 𝓛(t/s(τ), λ_k x) is checked exactly, in d = 2 and 3 (d = 2 if declared).
- `Dimensions.names`: generated names do not collide (see below).

**Names.** A dimensionful coupling c becomes `a<>c` (gk → agk). A coupling declared dimensionless, or that comes out
dimensionless, keeps its name (the latter is reported INFO). A reference has no dimensionless version; it names its η:
`nk -> "nu"` gives the symbol `etanu` and the FlowRG name `:nu`. A collision aborts; `"Names" -> <|gk -> ghat|>` overrides.

**Linear part.** With ∂s ref_j = −η_j ref_j, a coupling of dimension k^x Π ref_j^{y_j} has ĉ = c/(k^x Π ref_j^{y_j}) and
∂s ĉ = ĉ (−x + Σ_j y_j η_j) + (∂s c)/[c]. `LinearPart[dims, c]` returns −x + Σ y_j η_j.

**Options.** `"References" -> {nk -> "nu", …}`; a reference times an amplitude may be written
`nk -> {"nu", "Mode" -> "Running", "Equation" -> nk ank}` (see Adimensional). `"Dimensionless" -> {…}`, `"Names"`,
`"Scale" -> k`.

**Show.** `ShowDimensions[dims]` prints coupling | monomials it appears in | dimension | dimensionless name | linear part, then
the field dimensions, [ω] and z (e.g. [ω] = k² nk, z = 2 − η_ν). `CheckDimensions[dims, <|gk -> k Dphik^(1/2) Dhk^(-1/2) nk,
…, "Frequency" -> k^2 nk|>]` compares hand values exactly and aborts on any difference. `DimensionOf[dims, x]`.

**Tests.** `tests/unit/DimensionsTest.wl`: the old notebook's hand values for DE4plus (g, g2, D2φ, K, H, λ: H and λ fail if the
measure entered with the wrong sign, review E1), the old `betal` linear parts, LPA (mk, Dmk), KPZ ([λ²D/ν³] = k^{2−d}), the 2D
`jac` example, and every abort.


**LO branch.** Functions are dimensionless (f(0) = 1): the exponent-vector engine sees only the reference in the coefficient,
and the rescaling check evaluates `fn[f, X]` as X. `Dimensions.functionReferences`: each function's reference is a running
reference. LO stages add `"Functions"`.

---

## Adimensional (`Kernel/Adimensional.wl`) — `AdimensionalEquations`

**Objective.** From the dimensionful equations ∂s(comb) = ∫dᵈq/(2π)ᵈ I(q) and the derived dimensions, build for each state
coupling c

  ∂s ĉ = BetaL + ∫daq LoopMeasure(d, aq) BetaNL,  LoopMeasure = S_d aq^{d−1}/(2π)^d, S_d = 2π^{d/2}/Γ(d/2),

with BetaL **not integrated** (canonical part and local Leibniz terms) and BetaNL the loop integrand, and the linear system for
the η's: (EtaML + ∫daq LoopMeasure EtaMNL) η = EtaBL + ∫daq LoopMeasure EtaBNL. `Dim` stays symbolic.

**References.** Each reference is one of two kinds:
- **Running**: it appears alone as a flowing combination (`nk` in LPA). Its η comes from that equation, η_j = −loop_j/ref_j,
  and gives one row of the η system (identity in EtaML, loop coefficients in EtaMNL/EtaBNL).
- **Fixed**: it appears only times dimensionless amplitudes (`Dphik aDphik`). Its η is fixed by hand at run time; the
  equation becomes the flow of the amplitude, β_a = a η_j + loop/ref_j, and the η row is a placeholder η_j = 0, listed in
  `MustFix` (FlowRG `fixed_etas`).
- Opt-in `"Mode" -> "Running"` on a reference with an amplitude restores the old notebook's convention: η_j = −loop/ref_j with
  the amplitude counted as 1, the amplitude stays in the state with β_a = (a − 1)η_j at the solved η. When several equations
  qualify, `"Equation" -> comb` picks one.
- Aborts: a reference with no equation, an ambiguous running reference, a `NonRenormalised` reference, `"Mode" -> "Fixed"` on a
  reference that appears alone.

**Manipulations.**
1. Leibniz: ∂s(comb) = Σ_c (∂comb/∂c) ∂s c, with ∂s ref = −η ref and ∂s c = 0 for `NonRenormalised` c. The system for the
   remaining ∂s c must be square and regular (`Adimensional.leibnizSquare`, `leibnizSolvable`); an equation that determines
   nothing aborts (`Adimensional.unusedEquation`).
2. Units: c → ĉ [c], q → k aq, `dsCoupling[ref]` → −η ref. A loop piece α ∫dᵈq/(2π)ᵈ I(q)/[c] becomes the integrand
   α k^d I(k aq)/[c] of ∫daq LoopMeasure.
3. Homogeneity (`homVec`, generalised from the old notebook's HomVec/HomClean): every sum must carry one exponent vector over
   (k, refs), units may not appear in exponents or function arguments (shape arguments must reduce to aq²), and the total must be
   zero. This proves that the β's depend on neither k nor the references.
4. Independent route (`Adimensional.unitInvariance`): before the units are stripped, every loop piece is evaluated with the units
   multiplied by random factors (perfect powers, so all fractional powers stay rational) in d = 2 and 3, and must not change.
5. Compact form: the scale-stripped atoms of Assemble become dimensionless atoms `AdimAtom[a, b, m, j]` (stage key `Atoms`);
   BetaNL, EtaMNL, EtaBNL are written in them. `Adimensional.compactExact`: compact = explicit at random points, for every β and
   every η row.
6. Causal poles (design/CAUSALITY.md), stage key `CausalPoles` = `<|"Compact", "Explicit", "Stripped"|>`: each validity
   condition e > 0 of the Equations stage becomes p > 0 with p = n·d (n/d = e; p = sign(d)·n when d is a number). After the
   units, p = (monomial in k, refs) × rest; the positive numeric content of rest and its lowest power of aq (counted outside
   shape arguments) are stripped too. Minimal = rest / content, in atoms (`Compact`) and with the atoms substituted
   (`Explicit`); `Stripped` = the removed positive factor. A condition that becomes a positive constant is dropped.
   Assumes references > 0 (and k, aq > 0): ASSUMPTION `Adimensional.referencesPositive`. The conditions are listed in the
   ASSUMPTION `Adimensional.causalPoles`: each must be > 0 at every aq; they are exported, not checked. No use of shape
   positivity: KPZ keeps 1 + rn(aq²) > 0.

**Checks.**
- `Adimensional.sameAnsatz`: the dimensions were derived from the ansatz embedded in the equations (fingerprint).
- `Adimensional.regulatorReferences` (plan D4): ∂sR contains ∂s of reference couplings only. A regulator such as
  `nk (1 + Ak) q^2 arnh` aborts (docs/STATUS.md).
- `Adimensional.regulatorDimension`: each R_ab has the dimension of Γ2_ab = Dim e_k − τ − [a] − [b].
- `Adimensional.lhsDimension`: the Γ_k coefficient of each equation has the dimension of its monomial (iω)^m (p²)^n in Γ2_ab.
- `Adimensional.state` / `noBeta` / `stateMissing`: every state coupling gets a flow, from an equation or as `NonRenormalised`
  (linear part only); every coupling with an equation is in the state.
- `Adimensional.linearNoMomentum`: BetaL is free of aq.
- `Adimensional.causalPolesMinimal`: original p = Stripped × minimal exactly (`ExactlyZeroQ`), and Stripped is a positive number
  times powers of k, references and aq. Tested by mutating the private `causalPolesStrip`.
- `Adimensional.causalPoles`: aborts when a condition is `False` or reduces to a constant ≤ 0 (Δ acausal at every state);
  `Adimensional.causalPolesDimension`: a condition is not homogeneous in the units.

**Options.** `"State" -> {gk, lk, …}`: dimensionful names, in the order of FlowRG's COUPLINGS. Default: every non-reference
coupling in ansatz order.

**Show.** `ShowBeta[adim, c]` prints BetaL, the measure, BetaNL and the atoms used. `ShowEtaSystem[adim]` prints the η system
row by row, with the placeholder rows marked MUST_FIX. `ShowCausalPoles[adim]` prints the minimal causal-pole conditions
(explicit, with the compact form and the atoms used).

**Tests.** `tests/acceptance/KPZAdimensional.wl`: the dimensionless KPZ flow, with the η system solved and the loop integrals done
exactly with the Litim shape, equals Canet's Eq. (20) for symbolic d. Canet's v_d = 1/(2^{d−1}π^{d/2}Γ(d/2)) = S_d/(2π)^d, so this
also fixes the (2π)^{−d} of the measure. `tests/acceptance/ShallowWaterDE4Adimensional.wl`: DE4plus against the old hand-built
export (below).


**LO branch** (step 7, private `adimensionalLO`, dispatched on `"Pipeline"`).
- F_k(p²) = f(p²/k²) = f(ap²): no unit inside a function argument (`homVec` would reject F(k² ap²)); q → k aq, p → k ap,
  ∂s ref → −η ref; function and shape arguments are expanded so that k cancels term by term.
- The flow of f at fixed ap = p/k: ∂s f = η_X f + 2 ap² f′(ap²) + loop/ref (`"Linear"`, `"Loop"`, f′ = d/d(ap²)).
- η from f(0) = 1: η_X + ⟨EtaIntegrand_X⟩/ref = 0, written (1 + ⟨M⟩) η = −⟨b⟩ (`"EtaMatrix"` row X = function X, column Y
  multiplies η_Y; `"EtaVector"`), ⟨·⟩ = ∫ daq `LoopMeasure`. ETAS in FUNCTIONS order.
- Constant couplings: only NonRenormalised ones (`Adimensional.noBeta`); `"BetaL"` is their linear part.
- Kept: `sameAnsatz`, `referencesFlow`, `regulatorReferences`, `regulatorDimension`, `lhsDimension`, `referenceEquation` (each
  reference is a function's), `unusedEquation`, `unitInvariance`, `homogeneous`, `etaLinear`.
- `"Measure"`: `<|"Loop" -> S_{d−1}/(2π)^d aq^{d−1} sin^{d−2}θ, "Eta" -> LoopMeasure|>` (documentation; the Python export excludes it).


**NLO branch** (gated on `"Approximation" -> "NLO"` of the Equations stage; design/NLOPIPELINE.md N5). w = aw × the frequency unit
of `DeriveDimensions` (ν_k k² for KPZ); the left-hand-side functions are f(ap², aw); the loop keeps one-argument functions (ϖ = 0).
Linear part: η f + 2ap² ∂f/∂(ap²) + c_w aw ∂f/∂aw with c_w = −`linearPart` of the frequency (2 − η_ν for KPZ, KCW Eq. 56). The
η system and β are the LO ones. Stage keys `"Approximation"`, `"ExternalFrequency" -> aw`, `"FrequencyScaling" -> c_w`.
Check `Adimensional.nloSlice`: the dimensionless rows at aw = 0 equal those of `IntegrandLO`.
---

## JuliaExport (`Kernel/JuliaExport.wl`) — `ExportJulia`

**Objective.** Write the Adimensional stage at one integer dimension d as a FlowRG equations file
(`FlowRG.jl/docs/equations-interface.md`): `COUPLINGS`, `ETAS`, `SHAPES`, `MUST_FIX` (when some η is fixed), `betal`, `betanl`,
`etaMl`, `etaMnl`, `etabl`, `etabnl`, positional arguments in the documented order, row-major matrices, all-zero parts left out
except `betal`. Plus `causal_poles(couplings…, aq) = (e1, …)`: the causal-pole conditions of Adimensional (Compact or Explicit
with `"Form"`), each entry must be > 0 at every aq (sign only: the stripped scale is arbitrary). It is an extra definition
(interface rule 6): FlowRG does not call it. When no condition is left it is omitted (INFO `JuliaExport.causalPoles`).

**Manipulations.** `Dim` → d (a declared d = 2 must be exported with d = 2: `JuliaExport.declaredDimension`); the loop measure is
multiplied into every loop part; shape derivatives become applied functions `Darmh(aq^2)`, `D2armh(aq^2)`; compact form
(default): each loop function first computes the dimensionless atoms it uses as local variables `atom_H_Hbar_0_1`.
`"Form" -> "Explicit"` writes the expanded expressions. `JuliaParts[adim, d]` returns the same parts as Mathematica
expressions.

**Checks.** `JuliaExport.noUnits` (no k, references, q, symbolic `Dim`), `knownSymbols`, `identifiers`, `write`, `systemHeads` (only + × ^ and
sqrt/exp/log/abs), `linearNoMomentum`, `shapeDerivative` (only r, r′, r″: p⁴ flows need r‴/r⁗ and a FlowRG interface
extension). A file that uses r″ gets a warning. FlowRG must bind `D2<shape>`.

**Tests.** `tests/reference/JuliaRoundTrip.wl`, used by the acceptance tests: the file is evaluated in plain Julia with smooth
test shapes and compared with Mathematica at a random point (relative 1e-11); then FlowRG's `load_model` must accept it and give
finite η's and β. Files that need r″ use Wetterich with bounded quadrature. The round trip includes `causal_poles`. Without Julia or FlowRG these tests print SKIP;
`runTests.wl --require-julia` turns a SKIP into a failure. DE4plus against the old `eqs/Equations2D.jl`
(`tests/reference/legacy/DE4plusEquations2D.jl`): `betal` equal; `betanl`, `M·η` and `b` of the η system equal to the old ones
times (2π)^{−2} (the old file lacks the (2π)^{−d}) at η_h = η_φ (the old file multiplies ∂sM_h by η_φ, a bug).

---

## PythonExport (`Kernel/PythonExport.wl`) — `ExportPython`

**Objective.** Write an LO Adimensional stage as a Python module for BMWflow's generic adapter (`ModelGenerated`). The contract
(version 3, design/LOFLAMBDA.md F5) is in `design/LOPIPELINE.md`, §6. Every model-specific step is done here, so the
module describes itself.

**Output.** `ExportPython[adim, "G" -> alamk^2, "Model" -> "KPZ", "File" -> ".../KPZ_LO.py"]`: constants `CONTRACT_VERSION`,
`FUNCTIONS`, `ETAS`, `COUPLINGS = ("g",)`, `SHAPES`, `P2_DIVIDED`, `FIXED_DIMENSION`, `APPROXIMATION = "LO"`, `MODEL` (the label);
functions `linear(p, f, fprime, eta, couplings, d)`, `loop(p, q, c, Q2, fp, fq, fQ, rq, rq_, rQ, eta, couplings, d)` (fp: f at p,
for vertex functions at the external leg), `ETAS` with `None` for a reference-1 function, the η system n_η × n_η,
`eta_matrix(q, f, fprime, r, r_, couplings, d)`, `eta_vector(…)`, `beta(couplings, eta, d)` (∂s g); each returns a tuple (nested
for `eta_matrix`). Pure numpy + math, elementwise, no state, no value-dependent branching. The header carries a content hash
(no date): exporting unchanged equations gives the same file.

**Manipulations.** Own printer (Power → `**`, numbers as float literals and quotients `(3.0/2.0)`, `math.pi`, `np.sqrt`; not
`toJulia`: `^` is XOR in Python). Placeholders `PythonVariable[name, i]` (0-based): f at ap² → `fp[i]`, at aq² → `fq[i]`, at Q̂² → `fQ[i]`; shapes
r(aq²) → `rq[j]`, r′(aq²) → `rq_[j]` (d/d(q²)), r(Q̂²) → `rQ[j]`; in `linear` and the η functions F′(x²) → `fprime[i]/(2 x)`
(f′ = d/d|momentum|). The coupling: solve g = G for it, substitute, β_g = G′ β. The loop, conditioned for small Q: f → A − r with
the atoms `PythonAtom["fq", i, "rq", j]` = fq[i] + rq[j] (and at Q), j the shape of the regulator of function i's Γ2 entry
(`pyAtomPairs`, ω⁰ functions only: a function at iω is not paired with a regulator); then p^(2n) → (Q2 − q² − 2pqc)^n with numerators re-expanded to a fixed point. Rows free of the arrays get
`+ 0.0*p` (`0.0*q`). The measure is not included. `PythonParts[adim]`, `PythonParts[adim, G]` give the expressions.

**Checks.** `PythonExport.pipeline`, `.options`, `.model` (a label), `.file`, `.etaPerFunction` (one η per function with a running reference, ETAS in FUNCTIONS
order, None for reference 1), `.singleCoupling` (n_c = 1), `.p2DividedAtMostOne`, `.gMap` (G given, a function of the coupling alone, invertible),
`.gEven` (every kernel and β rational in g), `.conditionedLoop` (internal: the atom/Q2 loop equals the plain loop exactly),
`.noMeasure` (no Γ, sin, d-dependent powers of 2 or π), `.knownSymbols` (only contract arguments left: no unit, no F′ in `loop`,
no r′ at Q, no r″), `.systemHeads`, `.printable`, `.write`.

**Tests.** `tests/unit/PythonExportTest.wl` with `tests/reference/PythonRoundTrip.wl`: the KPZ module imported by python3, every
function at 4 points (d = 2, 3/2, 1, 5/2) = Mathematica to 1e-13 (or 10× Mathematica's machine-precision error at a cancelling value), `loop` broadcasts over a numpy array; SKIP without numpy
(a failure with `--require-python`); exporting twice gives the same file; β_g = g(d − 2 − η_D + 3η_ν); expectFail per check.
`tests/acceptance/BMWflowLO.wl`: BMWflow's acceptance test (`ModelGenerated` = `ModelKPZ`) on a fresh export, and the export =
BMWflow's vendored fixture; SKIP without BMWflow and its `.venv`.


**NLO (contract v4, design/NLOPIPELINE.md N6).** For an NLO Adimensional stage: `APPROXIMATION = "NLO"`,
`loop(p, w, q, c, Q2, fp, fq, fQ, rq, rq_, rQ, eta, couplings, d)` (functions in the loop at w = 0) and
`linear(p, w, f, fprime, fprime_w, eta, couplings, d)` (fprime_w = ∂f/∂aw); `eta_matrix`, `eta_vector`, `beta` as LO. Rows free of
the arrays broadcast with `+ 0.0*p*w`. LO modules keep their v3 signatures and now say `CONTRACT_VERSION = 4`.
