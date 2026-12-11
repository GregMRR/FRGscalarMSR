(* ::Package:: *)

(* Assemble: scale stripping, KPZ equations (contract), oracle on KPZ including the flows that must vanish *)

Get[FileNameJoin[{testRoot, "reference", "KPZSetup.wl"}]];

strip = FRGscalarMSR`Private`stripScale;
test["scale stripping: nk s (Ak + r[s])", strip[nk s Ak + nk s r[s], s, {nk, Ak}, {r}], {nk, 1, Ak + r[s]}];
test["scale stripping: -2 D (a + D2 s + r[s])", strip[-2 D a - 2 D D2 s - 2 D r[s], s, {D, a, D2}, {r}], {-2 D, 0, a + D2 s + r[s]}];
test["scale stripping: single term H l s", strip[H l s, s, {H, l}, {r}], {H l, 1, 1}];

eqD = EquationOf[kpzEquations, Dk];
test["KPZ: 2 equations", Length[kpzEquations["Equations"]], 2];
test["KPZ: explicit integrand has no intermediate symbols",
  FreeQ[kpzEquations["Equations"][[All, "Integrand"]], GammaAtom | ScaleAtom | DeltaCoefficient | dsR | LoopMomentumSquared | \[CapitalDelta]], True];
test["KPZ: d_s Dk depends on dsCoupling[nuk] and dsCoupling[Dk]", eqD["DsCouplings"], {dsCoupling[Dk], dsCoupling[nuk]}];
test["KPZ: integrand linear in dsCoupling", ExactlyZeroQ[D[eqD["Integrand"], {dsCoupling[Dk], 2}]], True];
test["KPZ: compact form /. atoms /. d_s R rules = integrand",
  ExactlyZeroQ[(eqD["Compact"] /. Normal[kpzEquations["Atoms"]] /. kpzEquations["DsRRules"]) - eqD["Integrand"]], True];
test["KPZ: shapes kept abstract in q^2/k^2", Union[Cases[eqD["Integrand"], (rn | rd)[x_] | Derivative[_][rn | rd][x_] :> x, Infinity]], {q^2/k^2}];

kpzOracle = quiet[RunOracle[kpzEquations, "ZeroFlows" -> True]];
test["KPZ oracle (d = 2, 3), equations and every flow that must vanish", Length[kpzOracle["Results"]], 20];
test["KPZ oracle max error below 1e-8", Max[kpzOracle["Results"][[All, "Error"]]] < 10^-8, True];

Module[{n = AssembleModel`Private`nu, a, v, r, s, lp, closure, eqs},
  a = quiet[DefineAnsatz[kpzTheory, "Density" -> hbar (dt[h] - n lap[h] - lamk/2 grad[h].grad[h]) - Dk hbar^2,
    "Couplings" -> {n, lamk, Dk}]];
  v = quiet[BuildVertices[a]];
  r = quiet[DefineRegulator[a, {hbar, hbar} -> -2 Dk k^2, "Shapes" -> {rd}]];
  s = quiet[DeclareSymmetries[a, Neglected[_, "Reason" -> "beyond the ansatz"],
    "TruncationOrders" -> <|"Frequency" -> 1, "Momentum" -> 1|>]];
  lp = quiet[BuildLoopIntegrands[v, BuildPropagator[v, r], r]];
  closure = quiet[CheckClosure[IntegrateFrequencies[ProjectOnMonomials[lp, s]], s]];
  eqs = quiet[AssembleEquations[closure]];
  test["assembly preserves user symbols from a private context", ! FreeQ[EquationOf[eqs, Dk]["Integrand"], n], True];
  Block[{q = 0},
    expectFail["an assigned fallback momentum cannot enter the assembled equations", AssembleEquations[closure], "Assemble.loopMomentum"]]];
