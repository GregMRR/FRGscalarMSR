(* ::Package:: *)

(* Closure: normalisation split, Neglected values at valid points, Protected / Causality checks, aborts (KPZ) *)

Get[FileNameJoin[{testRoot, "reference", "KPZSetup.wl"}]];

kpzEq[c_] := SelectFirst[kpzClosure["Equations"], #Flowing === c &];
test["KPZ: two equations, d_s nuk and d_s Dk", Sort[kpzClosure["Equations"][[All, "Flowing"]]], Sort[{nuk, Dk}]];
test["KPZ: Gamma_k coefficient -2 Dk splits as -2 x Dk", {kpzEq[Dk]["Normalisation"], kpzEq[nuk]["Normalisation"]}, {-2, 1}];
test["KPZ: RHS = Value / normalisation", Expand[kpzEq[Dk]["RHS"] + kpzEq[Dk]["Value"]/2], 0];
test["KPZ: Neglected values sampled at valid points", AllTrue[Select[kpzIntegrated["Flows"], #Class === "Neglected" &], #SampleValid &], True];
test["KPZ: Galilean Ward identity and causality checked", SubsetQ[kpzClosure["Checks"][[All, "Check"]], {"Closure.protected", "Closure.causality"}], True];
test["KPZ: NonRenormalised printed as an assumption", MemberQ[kpzClosure["Warnings"][[All, "Check"]], "NonRenormalised[lamk]"], True];
test["KPZ: report covers every classified monomial", Length[kpzClosure["Report"]], Length[kpzSymmetries["Classification"]]];

(* a protected term with nonzero flow: w^2 in Gamma_{hbar hbar} is generated, tagging it Protected must abort (design section 10) *)
badSym = quiet[DeclareSymmetries[kpzAnsatz,
    Protected[{hbar, h}, "Frequency" -> 1, "Momentum" -> 0, "Reason" -> "Galilean Ward identity"],
    Protected[{h, hbar}, "Frequency" -> 0, "Momentum" -> 0, "Reason" -> "shift"],
    Protected[{hbar, hbar}, "Frequency" -> 2, "Momentum" -> 0, "Reason" -> "wrong on purpose"],
    Neglected[_, "Reason" -> "beyond the ansatz"], "TruncationOrders" -> <|"Frequency" -> 2, "Momentum" -> 1|>]];
expectFail["protected term with nonzero flow", CheckClosure[IntegrateFrequencies[ProjectOnMonomials[kpzLoops, badSym]], badSym], "Closure.protected"];
expectFail["flows projected with other symmetries", CheckClosure[kpzIntegrated, badSym], "Closure.sameSymmetries"];
expectFail["wrong input stage", CheckClosure[kpzLoops, kpzSymmetries], "Stage.input"];

closureProbe[scalars_, density_, couplings_, entries_, shapes_] := Module[{th, an, sy, ve, re, pr, lo},
  th = quiet[DefineTheory["Scalars" -> scalars, "Dimension" -> Dim]];
  an = quiet[DefineAnsatz[th, "Density" -> density, "Couplings" -> couplings]];
  sy = quiet[DeclareSymmetries[an, Neglected[_, "Reason" -> "beyond the ansatz"],
    "TruncationOrders" -> <|"Frequency" -> 1, "Momentum" -> 0|>]];
  ve = quiet[BuildVertices[an]];
  re = quiet[DefineRegulator[an, Sequence @@ entries, "Shapes" -> shapes]];
  pr = quiet[BuildPropagator[ve, re]];
  lo = quiet[BuildLoopIntegrands[ve, pr, re]];
  {quiet[ProjectOnMonomials[lo, sy]], sy}];

Module[{projection, sy, eq, re, independent},
  {projection, sy} = closureProbe[{hTad}, hTadbar (dt[hTad] + tadMass hTad + tadU hTad^3/6) - tadD hTadbar^2,
    {tadMass, tadU, tadD}, {{hTadbar, hTadbar} -> -2 tadD tadShape[q^2/k^2]}, {tadShape}];
  eq = quiet[AssembleEquations[CheckClosure[IntegrateFrequencies[projection], sy]]];
  re = projection["Loops"]["Regulator"];
  (* Two background derivatives of the regulated half-trace give -u d_sR/(2 (a^2 + w^2)). *)
  independent = (-tadU dsR[hTadbar, hTadbar]/(4 tadMass)) /. DsRRules[re, q^2];
  test["analytic scalar tadpole from the background half-trace",
    Together[EquationOf[eq, tadMass]["Integrand"] - independent], 0]];

Module[{build, projection, sy, integrated, required, density},
  density = hCorrbar (dt[hCorr] + hCorr) + hOtherbar (dt[hOther] + hOther)
    - corrD (hCorrbar^2 + hOtherbar^2) + corrU hCorrbar hCorr (hOther^2/2 - hCorr^2/6);
  build[factor_] := closureProbe[{hCorr, hOther}, density, {corrD, corrU},
    {{hCorrbar, hCorrbar} -> corrShape[q^2/k^2], {hOtherbar, hOtherbar} -> factor corrShape[q^2/k^2]}, {corrShape}];
  {projection, sy} = build[1];
  integrated = quiet[IntegrateFrequencies[projection]];
  required = SelectFirst[integrated["Flows"], #Pair === {hCorr, hCorrbar} && #Frequency == 0 &];
  test["equal nonzero insertions cancel in required closure samples", required["Samples"], {0, 0, 0}];
  test["correlated regulator model closes", quiet[CheckClosure[integrated, sy]]["Stage"], "Closure"];
  {projection, sy} = build[2];
  expectFail["unequal regulator insertions produce a forbidden flow",
    CheckClosure[IntegrateFrequencies[projection], sy], "Closure.declaredNumeric"]];

Module[{projection, sy, lo, re, rows},
  {projection, sy} = closureProbe[{hStatic, hActive},
    hStaticbar (dt[hStatic] + hStatic + staticU hStatic^2) - staticD hStaticbar^2
      + hActivebar (dt[hActive] + activeMass hActive) - activeD hActivebar^2,
    {staticU, staticD, activeMass, activeD},
    {{hStaticbar, hStatic} -> 1, {hActivebar, hActive} -> activeMass staticShape[q^2/k^2]}, {staticShape}];
  lo = projection["Loops"]; re = lo["Regulator"];
  rows = Select[projection["Integrands"], #Pair === {hStatic, hStaticbar} &];
  test["static regulator remains in the inverse but its scale insertion vanishes",
    {RegulatorMatrix[re, q^2][[2, 1]], dsR[hStatic, hStaticbar] /. DsRRules[re, q^2], rows[[All, "Integrand"]]},
    {1, 0, ConstantArray[0, Length[rows]]}];
  test["the static-regulator sector closes",
    quiet[CheckClosure[IntegrateFrequencies[projection], sy]]["Stage"], "Closure"]];

Module[{integrated, revTh, revAn, revSy, revVe, revRe, revPr, revLo},
  revTh = quiet[DefineTheory["Scalars" -> {hReverse}, "Dimension" -> Dim]];
  revAn = quiet[DefineAnsatz[revTh,
    "Density" -> -hReversebar (dt[hReverse] - revNu lap[hReverse] - revLambda grad[hReverse].grad[hReverse]/2) - revD hReversebar^2,
    "Couplings" -> {revNu, revLambda, revD}]];
  revSy = quiet[DeclareSymmetries[revAn, Neglected[_, "Reason" -> "beyond the ansatz"],
    "TruncationOrders" -> <|"Frequency" -> 2, "Momentum" -> 1|>]];
  revVe = quiet[BuildVertices[revAn]];
  revRe = quiet[DefineRegulator[revAn, {hReversebar, hReverse} -> -revNu q^2 revR[q^2/k^2],
    {hReversebar, hReversebar} -> -2 revD revNoise[q^2/k^2], "Shapes" -> {revR, revNoise}]];
  revPr = quiet[BuildPropagator[revVe, revRe]];
  revLo = quiet[BuildLoopIntegrands[revVe, revPr, revRe]];
  integrated = quiet[IntegrateFrequencies[ProjectOnMonomials[revLo, revSy]]];
  test["a response-field reversal still has causal diagnostic samples",
    AllTrue[Select[integrated["Flows"], #Class === "Neglected" &], #SampleValid &], True]];

Module[{projection, sy, center = 1234567/7654321, mixing, density, integrated, closure, row, mandatory, sourceRow, shown, reported, capture},
  mixing = 1 - 10^-18 + (narrowMass - center)^2;
  density = hNarrowbar (dt[hNarrow] + hNarrow + mixing hNarrowOther) +
    hNarrowOtherbar (dt[hNarrowOther] + hNarrowOther + mixing hNarrow) -
    narrowD (hNarrowbar^2 + hNarrowOtherbar^2) + narrowU hNarrowbar hNarrow (hNarrowOther^2/2 - hNarrow^2/6);
  {projection, sy} = closureProbe[{hNarrow, hNarrowOther}, density, {narrowMass, narrowD, narrowU},
    {{hNarrowbar, hNarrowbar} -> narrowShape[q^2/k^2], {hNarrowOtherbar, hNarrowOtherbar} -> narrowShape[q^2/k^2]}, {narrowShape}];
  integrated = quiet[IntegrateFrequencies[projection]];
  mandatory = SelectFirst[integrated["Flows"], #Pair === {hNarrow, hNarrowbar} && #Frequency == 0 &];
  sourceRow = SelectFirst[projection["Integrands"], #Pair === mandatory["Pair"] && #Frequency === 0 &];
  test["required closures sample a rational identity even when a causal point is hard to find",
    {sourceRow["Integrand"] =!= 0, mandatory["Samples"]}, {True, {0, 0, 0}}];
  row = SelectFirst[integrated["Flows"], #Class === "Neglected" &];
  test["a missing causal diagnostic carries an empty list", {row["SampleValid"], row["Samples"]}, {False, {}}];
  closure = quiet[CheckClosure[integrated, sy]];
  capture[args___] := (Scan[Sow, Cases[{args}, _String]]; Null);
  shown = Reap[Block[{Print = capture},
    ShowFlow[integrated, row["Pair"], {row["Frequency"], row["Momentum"]}]]][[2, 1]];
  reported = Reap[Block[{Print = capture}, ShowClosureReport[closure]]][[2, 1]];
  test["a missing causal diagnostic reaches every display",
    AllTrue[{shown, reported, closure["Warnings"][[All, "Detail"]]}, AnyTrue[#, StringContainsQ[#, "causal sample unavailable"] &] &],
    True]];

Module[{projection, sy},
  {projection, sy} = closureProbe[{hGate, hDamped},
    hGatebar (dt[hGate] + hGate) + hDampedbar (dt[hDamped] + (gateMass - 1) hDamped)
      - gateNoise (hGatebar^2 + hDampedbar^2) + gateU UnitStep[gateMass - 1] hGatebar hGate^3/6,
    {gateMass, gateNoise, gateU}, {{hGatebar, hGatebar} -> gateShape[q^2/k^2]}, {gateShape}];
  (* The tadpole is nonzero on the causal domain gateMass > 1. *)
  expectFail["piecewise flows cannot pass an algebraic closure test on the wrong branch",
    IntegrateFrequencies[projection], "FrequencyIntegration.nonRationalClosure"]];
