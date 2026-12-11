(* ::Package:: *)

(* ExternalMomentum (BuildLOEquations, design/LOPIPELINE.md step 5): the KPZ LO equations, their records, every check, and the
   pipeline guards of the DE-only modules. The physics (equality with BMWflow's LO equations) is in tests/acceptance/KPZLO.wl. *)

Get[FileNameJoin[{testRoot, "reference", "KPZSetup.wl"}]];
Get[FileNameJoin[{testRoot, "reference", "KPZLOSetup.wl"}]];

emRec[f_] := SelectFirst[kpzloEquations["Equations"], #Function === f &];
test["KPZ LO: stage and pipeline", {kpzloEquations["Stage"], kpzloEquations["Pipeline"]}, {"Equations", "LO"}];
test["KPZ LO: one equation per function", Sort[kpzloEquations["Equations"][[All, "Function"]]], {fD, fnu}];
test["KPZ LO: fnu sits in Gamma2(h, hbar) = nuk p^2 fnu(p^2), divided by p^2",
  emRec[fnu][[{"Pair", "Reference", "Normalisation", "P2Divided", "GammaK"}]], <|"Pair" -> {h, hbar}, "Reference" -> nuk, "Normalisation" -> 1,
   "P2Divided" -> 1, "GammaK" -> nuk p^2 fnu[p^2]|>];
test["KPZ LO: fD sits in Gamma2(hbar, hbar) = -2 Dk fD(p^2)",
  emRec[fD][[{"Pair", "Reference", "Normalisation", "P2Divided"}]], <|"Pair" -> {hbar, hbar}, "Reference" -> Dk, "Normalisation" -> -2, "P2Divided" -> 0|>];
test["KPZ LO: integrands in p, q, CosTheta only (no vector, no Delta, no atom)",
  FreeQ[kpzloEquations["Equations"][[All, "Integrand"]], scal | wedge | \[CapitalDelta] | GammaAtom | DeltaCoefficient | dsR], True];
test["KPZ LO: f at q^2 and at Q^2 in the flows, only at q^2 in the eta rows",
  {Union[Cases[emRec[fnu]["Integrand"], fnu[x_] :> x, {0, Infinity}]], Union[Cases[emRec[fnu]["EtaIntegrand"], (fnu | Derivative[1][fnu])[x_] :> x, {0, Infinity}]]},
  {Sort[{q^2, p^2 + 2 CosTheta p q + q^2}], {q^2}}];
test["KPZ LO: the eta rows are the exact p -> 0 limit of the flows (angular average at p = 0)",
  ExactlyZeroQ[(emRec[fD]["Integrand"] /. p -> 0) - emRec[fD]["EtaIntegrand"]], True];
test["KPZ LO at F = 1: the eta rows are the DE flows of Dk and nuk (tests/reference/KPZSetup.wl)",
  ExactlyZeroQ[({emRec[fD]["EtaIntegrand"], emRec[fnu]["EtaIntegrand"]} /. {fD -> (1 &), fnu -> (1 &)}) -
    {EquationOf[kpzEquations, Dk]["Integrand"], EquationOf[kpzEquations, nuk]["Integrand"]}], True];
test["KPZ LO: card", Sort[kpzloEquations["Checks"][[All, "Check"]]], Sort[{"ExternalMomentum.isotropicAngles", "FrequencyIntegration.regularAtCoincidence",
    "ExternalMomentum.zeroEntries", "ExternalMomentum.ward", "ExternalMomentum.firstDerivativesOnly", "ExternalMomentum.dividedOrders",
    "ExternalMomentum.unitReference", "ExternalMomentum.etaAtZero"}]];

(* every check fires on a model that breaks it *)
emTheory = quiet[DefineTheory["Scalars" -> {h}, "Dimension" -> Dim]];
expectFail["a Gamma4 tadpole c4 hbar h grad[h].grad[h] gives a p^0 term in the row divided by p^2",
  loEquationsOf[emTheory, kpzloDensity + c4 hbar h grad[h].grad[h], {nuk, lamk, Dk, c4}, {fD -> Dk, fnu -> nuk}, kpzloTags, kpzloRegs], "ExternalMomentum.dividedOrders"];
expectFail["a constant vertex c3 hbar h^2: the eta row of fnu needs r'' and F''",
  loEquationsOf[emTheory, hbar (dt[h] - nuk fn[fnu, lap[h]] - c3 h^2) - Dk hbar fn[fD, hbar], {nuk, c3, Dk}, {fD -> Dk, fnu -> nuk}, {}, kpzloRegs],
  "ExternalMomentum.firstDerivativesOnly"];
expectFail["a non-Galilean vertex hbar h lap[h] breaks the declared Ward identity at p = 0",
  loEquationsOf[emTheory, hbar (dt[h] - nuk fn[fnu, lap[h]] - lamk h lap[h]) - Dk hbar fn[fD, hbar], {nuk, lamk, Dk}, {fD -> Dk, fnu -> nuk},
   Take[kpzloTags, 1], kpzloRegs], "ExternalMomentum.ward"];
expectFail["no noise function: the generated Gamma2(hbar, hbar) is outside the ansatz",
  loEquationsOf[emTheory, hbar (dt[h] - nuk fn[fnu, lap[h]] - lamk/2 grad[h].grad[h]), {nuk, lamk, Dk}, {fnu -> nuk}, Take[kpzloTags, 2], kpzloRegs],
  "ExternalMomentum.zeroEntries"];
test["no noise function + Neglected[{hbar, hbar}]: built, the dropped entry is reported",
  MemberQ[quiet[loEquationsOf[emTheory, hbar (dt[h] - nuk fn[fnu, lap[h]] - lamk/2 grad[h].grad[h]), {nuk, lamk, Dk}, {fnu -> nuk},
       Append[Take[kpzloTags, 2], Neglected[{hbar, hbar}, "Reason" -> "noise not followed"]], kpzloRegs]]["Warnings"][[All, "Check"]], "ExternalMomentum.neglected"], True];
emTheory2D = quiet[DefineTheory["Scalars" -> {h}, "Dimension" -> FixedDimension[2]]];
expectFail["a jac vertex (d = 2): the loop depends on wedge(p, q)",
  loEquationsOf[emTheory2D, kpzloDensity + c2 hbar jac[h, lap[h]], {nuk, lamk, Dk, c2}, {fD -> Dk, fnu -> nuk}, kpzloTags, kpzloRegs], "ExternalMomentum.isotropicAngles"];
(* f_lambda (design/LOFLAMBDA.md): reference-1 functions and vertex functions at the external leg *)
emLamDensity = fn[flam, hbar] (dt[h] - lamk/2 grad[h].grad[h]) - nuk hbar fn[fnu, lap[h]] - Dk hbar fn[fD, hbar];
expectFail["a reference-1 function at i w without the Protected i w tag (nothing keeps f(0) = 1)",
  loEquationsOf[emTheory, emLamDensity, {nuk, lamk, Dk}, {fD -> Dk, fnu -> nuk, flam -> 1}, Drop[kpzloTags, 1], kpzloRegs], "ExternalMomentum.unitReference"];
(* ExternalMomentum.etaAtZero has no reachable expectFail: a vertex function at the external leg that survives p -> 0 also breaks the
   Ward check, which runs first (design/LOFLAMBDA.md section 5) *)
expectFail["a DE loop stage is refused", BuildLOEquations[kpzLoops, kpzSymmetries], "ExternalMomentum.pipeline"];

(* the DE-only stage functions refuse LO stages *)
expectFail["ProjectOnMonomials refuses LO stages", ProjectOnMonomials[kpzloLoops, kpzloSymmetries], "Projection.pipeline"];
expectFail["CheckClosure refuses an LO symmetries stage", CheckClosure[kpzIntegrated, kpzloSymmetries], "Closure.pipeline"];
expectFail["AssembleEquations refuses an LO stage", AssembleEquations[kpzloEquations], "Assemble.pipeline"];
expectFail["ExportJulia refuses an LO stage", ExportJulia[kpzloAdim, "Dimension" -> 2, "File" -> FileNameJoin[{$TemporaryDirectory, "lo.jl"}]], "JuliaExport.pipeline"];

(* NLO (design/NLOPIPELINE.md): "ExternalFrequency" -> True *)
Get[FileNameJoin[{testRoot, "reference", "KPZNLOSetup.wl"}]];
test["KPZ NLO: LO stages carry no NLO key (unchanged LO stage, design/NLOPIPELINE.md N2)",
  {KeyExistsQ[kpzloEquations, "Approximation"], kpzlamnloEquations["Approximation"], kpzlamnloEquations["ExternalFrequency"]}, {False, "NLO", w}];
test["KPZ NLO + f_lambda: card", Complement[kpzlamnloEquations["Checks"][[All, "Check"]], kpzlamEquations["Checks"][[All, "Check"]]],
  Sort[{"ExternalMomentum.nloLimit", "ExternalMomentum.nloNoiseEven", "ExternalMomentum.nloWardAllFrequencies", "ExternalMomentum.nloDividedOrders",
    "ExternalMomentum.nloEvenForOddOnly", "ExternalMomentum.nloZeroEntries"}]];
test["KPZ NLO + f_lambda: rows depend on w, EtaIntegrand as LO, IntegrandLO = the LO row",
  {AllTrue[kpzlamnloEquations["Equations"], ! FreeQ[#Integrand, w] &],
   kpzlamnloEquations["Equations"][[All, "EtaIntegrand"]] === kpzlamEquations["Equations"][[All, "EtaIntegrand"]],
   kpzlamnloEquations["Equations"][[All, "IntegrandLO"]] === kpzlamEquations["Equations"][[All, "Integrand"]], FreeQ[kpzlamnloEquations["Equations"][[All, "Integrand"]], Complex]},
  {True, True, True, True}];
test["KPZ NLO (f_lambda = 1): the odd part of Gamma(hbar, h) is dropped at the Protected i w entry (INFO)",
  MemberQ[kpznloEquations["Warnings"][[All, "Check"]], "ExternalMomentum.wardNeglectedNLO"], True];
expectFail["NLO: \"ExternalFrequency\" must be True or False", BuildLOEquations[kpzloLoops, kpzloSymmetries, "ExternalFrequency" -> 1], "ExternalMomentum.options"];
expectFail["NLO: a misspelled frequency option fails", BuildLOEquations[kpzloLoops, kpzloSymmetries, "ExternalFrequence" -> True], "ExternalMomentum.options"];
Block[{w = 0},
  expectFail["NLO: a global value of w cannot erase the external frequency",
    BuildLOEquations[kpzloLoops, kpzloSymmetries, "ExternalFrequency" -> True], "ExternalMomentum.transport"]];
(* every NLO check fires on input that breaks it; the all-w checks get rows that vanish at w = 0 (a w = 0-only test would pass them) *)
nloEquationsOf[th_, dens_, cps_, funcs_, tags_List, regs_List] := Module[{an, sy, ve, re, pr, lo},
   an = DefineAnsatz[th, "Density" -> dens, "Couplings" -> cps, "Functions" -> funcs]; sy = DeclareSymmetries[an, Sequence @@ tags];
   ve = BuildVertices[an]; re = DefineRegulator[an, Sequence @@ regs, "Shapes" -> {rn, rd}];
   pr = BuildPropagator[ve, re]; lo = BuildLoopIntegrands[ve, pr, re];
   BuildLOEquations[lo, sy, "ExternalFrequency" -> True]];
expectFail["NLO: KPZ without the Protected i w tag: the odd part of Gamma(hbar, h) flows and no function carries it (zero at w = 0)",
  nloEquationsOf[emTheory, kpzloDensity, {nuk, lamk, Dk}, {fD -> Dk, fnu -> nuk}, Drop[kpzloTags, 1], kpzloRegs], "ExternalMomentum.nloNoiseEven"];
expectFail["NLO: a coupling named w collides with the external frequency",
  nloEquationsOf[emTheory, kpzloDensity /. lamk -> w, {nuk, w, Dk}, {fD -> Dk, fnu -> nuk}, kpzloTags /. lamk -> w, kpzloRegs],
  "ExternalMomentum.transport"];
emP2LamDensity = -fn[flam, hbar] dt[lap[h]] - nuk hbar fn[fnu, lap[h]] - lamk/2 hbar (grad[h].grad[h]) - Dk hbar fn[fD, hbar];
expectFail["LO: a reference-1 function cannot multiply i w p^2",
  loEquationsOf[emTheory, emP2LamDensity, {nuk, lamk, Dk}, {fnu -> nuk, fD -> Dk, flam -> 1}, kpzloTags, kpzloRegs],
  "ExternalMomentum.unitReference"];
expectFail["NLO: a reference-1 function cannot multiply i w p^2",
  nloEquationsOf[emTheory, emP2LamDensity, {nuk, lamk, Dk}, {fnu -> nuk, fD -> Dk, flam -> 1}, kpzloTags, kpzloRegs],
  "ExternalMomentum.unitReference"];

(* The mixed pair has an odd function only. Its quartic vertex contributes an even tadpole at finite external frequency. *)
{emOddLoops, emOddSym} = quiet[Module[{th, an, ve, re, prop, sy},
   th = DefineTheory["Scalars" -> {hh, jj}, "Dimension" -> Dim];
   an = DefineAnsatz[th, "Density" -> hhbar (dt[hh] - nh fn[fhh, lap[hh]]) + jjbar (dt[jj] - nj fn[fj, lap[jj]]) +
      jjbar dt[fn[fhj, hh]] - dj jjbar fn[fnoise, jjbar] + gg dt[lap[jjbar]] dt[lap[hh]] jj^2,
    "Couplings" -> {nh, nj, dj, gg}, "Functions" -> {fhh -> nh, fj -> nj, fhj -> 1, fnoise -> dj}];
   sy = DeclareSymmetries[an, Protected[_, "Frequency" -> 1, "Momentum" -> 0, "Reason" -> "odd part vanishes at p = 0"],
    Neglected[{hh, jjbar}, "Reason" -> "an entry tag cannot drop part of a declared row"]];
   ve = BuildVertices[an];
   re = DefineRegulator[an, {jjbar, jjbar} -> -2 dj rn[q^2/k^2], "Shapes" -> {rn}];
   prop = BuildPropagator[ve, re];
   {BuildLoopIntegrands[ve, prop, re], sy}]];
test["NLO: direct frequency integral of the even tadpole is nonzero",
  Module[{omega, qv, pv, prop, x},
   {omega, qv} = LoopVariables[emOddLoops]; prop = emOddLoops["Propagator"];
   x = Together[LoopIntegrand[emOddLoops, {hh, jjbar}, 3/10, pv] /. DeltaRules[prop] /. AtomRules[prop] /.
     {scal[qv, qv] -> 4, scal[pv, pv] -> 1, scal[pv, qv] -> 0, nh -> 1, nj -> 1, gg -> 1, dj -> 1, k -> 1,
      (fhh | fj | fhj | fnoise | rn)[_] -> 1, dsR[jjbar, jjbar] -> 1}];
   Integrate[x, {omega, -Infinity, Infinity}]],
  -9/800];
expectFail["NLO: the unrepresented even part of an odd-only pair fails despite a whole-entry Neglected tag",
  BuildLOEquations[emOddLoops, emOddSym, "ExternalFrequency" -> True], "ExternalMomentum.nloEvenForOddOnly"];

expectFail["NLO: a row 2x its LO row (independent of w)", FRGscalarMSR`Private`nloCheckLimit[{<|"Function" -> fD, "Integrand" -> 2 q^2 w^0, "IntegrandLO" -> q^2|>}, w],
  "ExternalMomentum.nloLimit"];
expectFail["NLO: an (I w)^1 row w^2 q^2 at p = 0 (zero at w = 0)", FRGscalarMSR`Private`nloCheckAtZero["ExternalMomentum.nloWardAllFrequencies",
   {<|"Function" -> flam, "Undivided" -> w^2 q^2|>}, p, "", ""], "ExternalMomentum.nloWardAllFrequencies"];
test["NLO: the zero-momentum Ward check applies the loop normalization at symbolic w",
  FRGscalarMSR`Private`nloCheckAtZero["ExternalMomentum.nloWardAllFrequencies",
    {<|"Function" -> flam, "Undivided" -> (flam[p^2] - 1) w^2|>}, p, "", "", {flam[0] -> 1}]["Status"], "PASS"];
expectFail["NLO: a row divided by p^2 with p^0 order w^2 q^2 (zero at w = 0)", FRGscalarMSR`Private`nloCheckAtZero["ExternalMomentum.nloDividedOrders",
   {<|"Function" -> fnu, "Undivided" -> w^2 q^2 + p^2|>}, p, "", ""], "ExternalMomentum.nloDividedOrders"];
expectFail["NLO: an entry outside the ansatz equal to w^2 (zero at w = 0)", FRGscalarMSR`Private`nloCheckZeroEntries[{{h, h} -> w^2 q^2}],
  "ExternalMomentum.nloZeroEntries"];
expectFail["NLO: an even part with I left", FRGscalarMSR`Private`nloCheckReal[I w q^2, {h, hbar}, "Even"], "ExternalMomentum.nloReal"];
expectFail["NLO: a row divided by p^4", FRGscalarMSR`Private`nloCheckP2Divided[{<|"Function" -> fnu, "P2Divided" -> 2|>}], "ExternalMomentum.nloP2Divided"];
test["NLO: conjugate denominator factors are multiplied into a real factor",
  FRGscalarMSR`Private`nloRealDenominator[x/((a + I b)^2 (a - I b)^2 c)], x/((a^2 + b^2)^2 c)];
