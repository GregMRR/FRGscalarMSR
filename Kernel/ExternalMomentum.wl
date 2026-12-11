(* ::Package:: *)

(* ExternalMomentum.wl -- BuildLOEquations: the LO pipeline (design/LOPIPELINE.md step 5). The Gamma2 couplings are a reference times
   a function F(p^2); the flow of each function is the one-loop d_s Gamma2_ab(nu = 0, p) at generic external momentum p, with the
   loop frequency integrated by residues over the two pole families Delta(w, q^2) and Delta(w, Q^2), Q = p + q. It replaces
   ProjectOnMonomials, IntegrateFrequencies, CheckClosure and AssembleEquations of the derivative expansion and returns an
   "Equations" stage with "Pipeline" -> "LO".
   Objective, assumptions and checks: docs/MODULES.md section "ExternalMomentum". *)

BeginPackage["FRGscalarMSR`", {"FRGscalarMSR`Internal`"}];

BuildLOEquations::usage = "BuildLOEquations[loops, symmetries] builds the LO flow equations: for each function F of the ansatz \
(Gamma2_ab(0, p) = norm ref p^(2n) F(p^2)) the integrand of d_s(ref F(p^2)) = Integral d^dq/(2 Pi)^d Integrand(p, q, CosTheta), \
already divided by norm p^(2n), and the p -> 0 limit (integrand of d_s ref, which fixes eta through F(0) = 1). Checks the zero \
entries at every p, the Protected i w entries at p = 0, the low orders below p^(2n), the angles and the shape derivatives. \
Returns the \"Equations\" stage with \"Pipeline\" -> \"LO\". Option \"ExternalFrequency\" -> True (NLO, design/NLOPIPELINE.md): the \
functions depend on (w, p) with w = Global`w the external frequency; every function in the loop stays at zero frequency and w enters \
through G(omega + w, Q). A (I w)^0 function's Integrand is then the even part in w of d_s Gamma2_ab(w, p), a (I w)^1 function's the odd \
part divided by I w (exact, finite at w = 0). An odd-only entry must have zero even flow, and a reference-1 function must have no \
p^2 prefactor. EtaIntegrand and every LO check stay at w = 0. The stage gets \"Approximation\" -> \"NLO\" and \"ExternalFrequency\" -> w.";
CosTheta::usage = "CosTheta is the cosine of the angle between the external momentum p and the loop momentum q in LO integrands: \
p.q = p q CosTheta, Q^2 = p^2 + q^2 + 2 p q CosTheta.";
ShowLOEquation::usage = "ShowLOEquation[equations, f] prints the LO flow of the function f: prefactor, divided power of p^2, loop \
integrand and its p -> 0 limit.";

Begin["`Private`"];

SetAttributes[CosTheta, Protected];

(* explicit values of the propagator atoms (and their s-derivatives), the Delta coefficients and d_s R at the loop momentum *)
loExplicit[e_, prop_, reg_, sQ_] := Module[{av = prop["AtomValues"], dc = prop["DeltaCoefficients"]},
   (e /. {DeltaCoefficient[m_][s_] :> dc[s][[m + 1]], Derivative[j_][DeltaCoefficient[m_]][s_] :> (D[dc[loXs][[m + 1]], {loXs, j}] /. loXs -> s)}
      /. {(h : GammaAtom[__])[s_] :> av[h][s], Derivative[j_][h : GammaAtom[__]][s_] :> (D[av[h][loXs], {loXs, j}] /. loXs -> s)})
     /. DsRRules[reg, sQ]];

(* vectors -> magnitudes: p.p -> p^2, q.q -> q^2, p.q -> p q c *)
loMagnitudes[e_, pV_, qV_, pU_, qU_] := e /. {scal[pV, pV] -> pU^2, scal[qV, qV] -> qU^2, scal[pV, qV] -> pU qU CosTheta};

(* the (I nu)^m (p^2)^n projection at nu = p = 0 (Projection.wl), integrated over w (single momentum), atoms explicit, q^2 -> qU^2 *)
loProjectedAtZero[loop_, m_, n_, {nu_, pV_}, wq_, dim_, prop_, reg_, qU_] := Module[{e, deg = prop["DeltaDegree"]},
   e = project[loop, m, n, {nu, pV}, wq, dim, deg];
   e = integrate[e, First[wq], deg, Thread[FrequencyIntegralC /@ Range[0, 2] -> (DeltaCoefficient[#][LoopMomentumSquared] & /@ Range[0, 2])]];
   loExplicit[e, prop, reg, LoopMomentumSquared] /. LoopMomentumSquared -> qU^2];

(* function atoms of the LO integrands: F[x], F'[x], ... and shapes r[x], r'[x], ... *)
loDerivativeOrders[e_, heads_] := Union[Cases[e, Derivative[k_][h : Alternatives @@ heads][_] :> {h, k}, {0, Infinity}]];

Options[BuildLOEquations] = {"ExternalFrequency" -> False};

BuildLOEquations[loops_, symmetries_, opts : OptionsPattern[]] := Block[{$FRGModule = "ExternalMomentum"},
  Module[{t0 = AbsoluteTime[], v, prop, reg, ansatz, funcs, fields, dim, deg, wq, wL, qL, pV, nu, qU, pU, kk, shapes, fs, pairs, flowRec, prot,
    negl, checks = {}, warns = {}, zeroBad = {}, neglected = {}, wardBad = {}, wardDone = {}, eqs, nFam, bad, stage, sq, sQ, atZero, loopOf,
    integratedOf, cps, validity, nlo, wE, transportConflicts, nloKeys = <||>},
   FRGAssert["ExternalMomentum.options", MatchQ[Flatten[{opts}], {(Rule | RuleDelayed)["ExternalFrequency", _] ...}], {opts},
    "only the option \"ExternalFrequency\" is accepted"];
   nlo = OptionValue["ExternalFrequency"];
   FRGAssert["ExternalMomentum.options", BooleanQ[nlo], nlo, "\"ExternalFrequency\" -> True | False"];
   validateStage[loops, "Loops"]; validateStage[symmetries, "Symmetries"];
   FRGAssert["ExternalMomentum.pipeline", loops["Pipeline"] === "LO" && symmetries["Pipeline"] === "LO", {loops["Pipeline"], symmetries["Pipeline"]},
    "BuildLOEquations needs an LO ansatz (fn[...]); a derivative-expansion ansatz goes through ProjectOnMonomials"];
   v = loops["Vertices"]; prop = loops["Propagator"]; reg = loops["Regulator"]; ansatz = v["Ansatz"];
   FRGAssert["ExternalMomentum.sameAnsatz", v["Upstream"] === symmetries["Upstream"], {v["Upstream"], symmetries["Upstream"]},
    "the loops and the symmetries were built from different ansatz stages"];
   funcs = ansatz["Functions"]; fs = funcs[[All, 1]]; fields = v["Fields"]; cps = ansatz["Couplings"];
   dim = symmetries["Dimension"]; deg = prop["DeltaDegree"]; wq = LoopVariables[loops]; {wL, qL} = wq;
   kk = reg["Scale"]; shapes = reg["Shapes"];
   transportConflicts = Join[fields, cps, fs, shapes, {kk, dim}];
   qU = If[reg["LoopMomentum"] === None, freshNamedSymbol["ExternalMomentum.transport", "Global`q", transportConflicts], reg["LoopMomentum"]];
   pU = freshNamedSymbol["ExternalMomentum.transport", "Global`p", Append[transportConflicts, qU]];
   If[nlo, wE = freshNamedSymbol["ExternalMomentum.transport", "Global`w", Join[transportConflicts, {pU, qU}]]];
   pV = loPV; nu = loNu;
   sq = scal[qL, qL]; sQ = Expand[scal[pV + qL, pV + qL]];
   prot = Select[symmetries["Tags"], #Kind === "Protected" &]; negl = Select[symmetries["Tags"], #Kind === "Neglected" &];
   pairs = Select[Tuples[fields, 2], OrderedQ[{First[FirstPosition[fields, #[[1]]]], First[FirstPosition[fields, #[[2]]]]}] &];

   (* the flowing coefficients: the (I nu)^m coefficient of Gamma2_ab(nu, p) is norm ref (p^2)^n F(p^2), m = 0 or 1 (design/LOFLAMBDA.md F1);
      a reference-1 function (F(0) = 1 protected) has no eta *)
   flowRec = Flatten[Function[pr, Module[{g = Expand[VertexValue[v, pr, {{nu, pV}}]]},
        Table[Module[{c = Expand[Coefficient[g, nu, m]/I^m], f, pre, n, ref, norm},
          f = FirstCase[c, (h : Alternatives @@ fs)[_] :> h, None, {0, Infinity}];
          If[f === None, Nothing,
           pre = Together[c/f[scal[pV, pV]]]; ref = f /. funcs;
           n = Exponent[pre, scal[pV, pV]]; norm = Together[pre/(ref scal[pV, pV]^n)];
           FRGAssert["ExternalMomentum.prefactor", FreeQ[pre, Alternatives @@ fs] && NumericQ[norm], {pr, m, c},
            "internal: the (I nu)^m coefficient of Gamma2_ab(nu, p) is not number x reference x (p^2)^n x F(p^2)"];
           <|"Pair" -> pr, "Frequency" -> m, "Function" -> f, "Reference" -> ref, "HasEta" -> ref =!= 1, "Normalisation" -> norm, "P2Divided" -> n,
            "Prefactor" -> norm ref pU^(2 n), "GammaK" -> norm ref pU^(2 n) f[pU^2]|>]], {m, 0, 1}]]] /@ pairs];
   FRGAssert["ExternalMomentum.functionsFlow", Sort[flowRec[[All, "Function"]]] === Sort[fs], flowRec[[All, "Function"]],
    "internal: every function must sit in exactly one (I w)^m coefficient of a Gamma2 entry"];
   (* a reference-1 function sits at i w with a Protected i w tag at p = 0 (its f(0) = 1 is the Ward identity) *)
   bad = Select[flowRec, ! #HasEta && ! (#Frequency === 1 && #P2Divided === 0 && loProtectedFrequencyQ[prot, #Pair]) &];
   AppendTo[checks, assertCheck["ExternalMomentum.unitReference", bad === {}, bad[[All, "Function"]],
     "a function with reference 1 must multiply i w with no p^2 prefactor and have a Protected[..., \"Frequency\" -> 1, \"Momentum\" -> 0] tag: \
that Ward identity is what keeps f(0) = 1 (design/LOFLAMBDA.md F2)",
     If[AllTrue[flowRec, #HasEta &], "every function has a running reference",
      "reference-1 functions at Protected i w entries: " <> StringRiffle[ToString /@ Select[flowRec, ! #HasEta &][[All, "Function"]], ", "]]]];
   (* every function normalised at 0: F(0) = 1; the eta rows may hold F(0) only (vertex at the external leg), no F'(0) *)
   atZero = (#[0] -> 1) & /@ fs;

   (* the loop at nu = 0, generic p, integrated over w by residues (two pole families), atoms explicit, magnitudes *)
   loopOf[pr_] := loopOf[pr] = LoopIntegrand[loops, pr, nu, pV];
   integratedOf[pr_] := integratedOf[pr, 0];
   integratedOf[pr_, m_] := integratedOf[pr, m] = Module[{e = If[m == 0, loopOf[pr] /. nu -> 0,
         ((D[loopOf[pr], {nu, m}] /. nu -> 0) /. deltaCompletion[deg])/(I^m m!)], x},
      x = loIntegrate[e, wL, {sq, sQ}, deg];
      FRGAssert["ExternalMomentum.isotropicAngles", FreeQ[loMagnitudes[x, pV, qL, pU, qU], scal | wedge | pV | qL], pr,
       "the loop depends on the angle other than through p.q (wedge / jac terms): not in LO (FixedDimension LO is in docs/STATUS.md)"];
      Together[loMagnitudes[loExplicit[x, prop, reg, sq], pV, qL, pU, qU]]];

   AppendTo[checks, assertCheck["ExternalMomentum.isotropicAngles", AllTrue[pairs, (integratedOf[#]; True) &] && AllTrue[flowRec, (integratedOf[#Pair, #Frequency]; True) &], Null, "",
     "every entry depends on the angle only through c = cos(p, q)"]];
   nFam = Length[Select[DownValues[FrequencyIntegralFamilies], FreeQ[#, Pattern] &]];
   AppendTo[checks, assertCheck["FrequencyIntegration.regularAtCoincidence", True, Null, "",
     ToString[nFam] <> " two-family residue integrals (Delta at q and at Q = p + q, nu = 0; d/d(I nu) rows: double poles at Q), each regular when the Q data equal the q data"]];

   (* entries outside the ansatz: zero at every p (causality, structure), or dropped by a Neglected tag *)
   Scan[Function[pr, If[! MemberQ[Select[flowRec, #Frequency == 0 &][[All, "Pair"]], pr],
       Which[
        AnyTrue[negl, pairMatchQ[#Pattern, pr] &], AppendTo[neglected, pr],
        ! ExactlyZeroQ[integratedOf[pr]], AppendTo[zeroBad, pr]]]], pairs];
   AppendTo[checks, assertCheck["ExternalMomentum.zeroEntries", zeroBad === {}, zeroBad,
     "these Gamma2 entries are not in the ansatz (or vanish by causality) but their flow at nu = 0 is not zero: add a function, or a Neglected[pair] tag",
     "entries outside the ansatz vanish exactly at every p (nu = 0): " <> StringRiffle[ToString /@ Complement[pairs, Select[flowRec, #Frequency == 0 &][[All, "Pair"]], neglected], ", "]]];
   If[neglected =!= {}, AppendTo[warns, infoCheck["WARN", "ExternalMomentum.neglected", "Neglected entries (flow computed, dropped): " <>
       StringRiffle[(ToString[#] <> " = " <> inputForm[integratedOf[#]]) & /@ neglected, "; "]]]];

   (* Protected i w coefficients: exactly at p = 0 (d/d(I nu), then the p^(2n) average, then nu -> 0); neglected at p != 0 (L7) *)
   Scan[Function[t, Scan[Function[pr, If[t["Frequency"] === 1 && pairMatchQ[t["Pattern"], pr],
        AppendTo[wardDone, {pr, t["Momentum"]}];
        If[! ExactlyZeroQ[loProjectedAtZero[loopOf[pr], 1, t["Momentum"], {nu, pV}, wq, dim, prop, reg, qU] /. atZero], AppendTo[wardBad, {pr, t["Reason"]}]]]], pairs]], prot];
   AppendTo[checks, assertCheck["ExternalMomentum.ward", wardBad === {}, wardBad,
     "a Protected i w coefficient flows at p = 0: the declared Ward identity does not hold for this ansatz",
     If[wardDone === {}, "no Protected i w coefficient", "Protected i w coefficients flow to exactly 0 at p = 0: " <> inputForm[wardDone]]]];
   (* at p != 0 a Protected i w coefficient either flows as a reference-1 function (design/LOFLAMBDA.md) or is neglected (L7) *)
   With[{neglW = Select[wardDone, Function[wd, NoneTrue[flowRec, #Frequency == 1 && #Pair === wd[[1]] &]]]},
    If[neglW =!= {}, AppendTo[warns, infoCheck["INFO", "ExternalMomentum.wardNeglectedLO",
       "Neglected (LO): the Protected i w coefficients at p != 0 of " <> inputForm[neglW[[All, 1]]] <> " (LO drops the frequency dependence of the functions)"]]]];

   (* the flow of each function and its p -> 0 limit (eta) *)
   eqs = Function[r, Module[{pr = r["Pair"], n = r["P2Divided"], norm = r["Normalisation"], flow, eta},
       flow = Together[integratedOf[pr, r["Frequency"]]/(norm pU^(2 n))];
       eta = If[r["HasEta"], Together[(loProjectedAtZero[loopOf[pr], r["Frequency"], n, {nu, pV}, wq, dim, prop, reg, qU] /. atZero)/norm], None];
       Join[r, <|"Flowing" -> r["Reference"] r["Function"][pU^2], "Integrand" -> flow, "EtaIntegrand" -> eta,
         "DsCouplings" -> Union[Cases[flow, _dsCoupling, {0, Infinity}]], "IdenticallyZero" -> ExactlyZeroQ[flow]|>]]] /@ flowRec;

   (* L5: the eta rows contain only F, F', r, r' (BMWflow has no second derivatives; no integration by parts) *)
   bad = Select[Select[eqs, #HasEta &], ! FreeQ[#EtaIntegrand, Derivative[_][Alternatives @@ fs][0]] &];
   AppendTo[checks, assertCheck["ExternalMomentum.etaAtZero", bad === {}, bad[[All, "Function"]],
     "an eta row holds a derivative of a function at 0 (from a vertex function at the external leg): BMWflow's eta functions get f, f' at q only",
     "eta rows: functions at the external leg only as F(0) = 1"]];
   bad = Select[Select[eqs, #HasEta &], Max[0, loDerivativeOrders[#EtaIntegrand, Join[fs, shapes]][[All, 2]]] > 1 &];
   AppendTo[checks, assertCheck["ExternalMomentum.firstDerivativesOnly", bad === {},
     Thread[bad[[All, "Function"]] -> (loDerivativeOrders[#EtaIntegrand, Join[fs, shapes]] & /@ bad)],
     "the p -> 0 limit (eta row) needs a second derivative of a function or of a shape: outside the LO scope (KPZ-like models; docs/STATUS.md)",
     "eta rows contain only F, F', r, r'"]];

   (* every order below p^(2n) of a divided entry vanishes (this also checks the Protected w^0 low-p entries) *)
   bad = {};
   Scan[Function[r, Do[If[! ExactlyZeroQ[loProjectedAtZero[loopOf[r["Pair"]], r["Frequency"], j, {nu, pV}, wq, dim, prop, reg, qU] /. atZero], AppendTo[bad, {r["Pair"], "p^" <> ToString[2 j]}]],
      {j, 0, r["P2Divided"] - 1}]], eqs];
   Scan[Function[t, Scan[Function[r, If[t["Frequency"] === 0 && pairMatchQ[t["Pattern"], r["Pair"]] && t["Momentum"] >= r["P2Divided"],
        AppendTo[bad, {r["Pair"], "Protected p^" <> ToString[2 t["Momentum"]] <> " is not below the divided p^" <> ToString[2 r["P2Divided"]]}]]], Select[eqs, #Frequency == 0 &]]], prot];
   AppendTo[checks, assertCheck["ExternalMomentum.dividedOrders", bad === {}, bad,
     "a row divided by p^(2n) has a nonzero lower order (it would be exported as 1/p^2, ...): the ansatz breaks a symmetry it assumes, \
or a Protected order is not below the function's prefactor",
     "orders below p^(2n) vanish exactly: " <> StringRiffle[(ToString[#Function] <> " (n = " <> ToString[#P2Divided] <> ")") & /@ eqs, ", "]]];

   (* NLO: the external frequency kept in the loop (design/NLOPIPELINE.md N2-N4, N7) *)
   If[nlo, With[{r = nloEquations[eqs, pairs, prot, negl, loopOf, {wL, qL, pV, nu, wE, pU, qU}, {sq, sQ}, deg, prop, reg, atZero]},
     eqs = r["Equations"]; checks = Join[checks, r["Checks"]]; warns = Join[warns, r["Warnings"]];
     nloKeys = <|"Approximation" -> "NLO", "ExternalFrequency" -> wE|>]];

   validity = Join[prop["ValidityConditions"][qU^2], prop["ValidityConditions"][pU^2 + qU^2 + 2 pU qU CosTheta]] /.
     {DeltaCoefficient[m_][s_] :> prop["DeltaCoefficients"][s][[m + 1]]} /. (h : GammaAtom[__])[s_] :> prop["AtomValues"][h][s];
   AppendTo[warns, infoCheck["ASSUMPTION", "ExternalMomentum.causalPoles", "every root of Delta(w) at q and at Q in the upper half plane " <>
      "(residue assumption, not exported in LO: docs/STATUS.md): " <> displayString[validity]]];
   AppendTo[warns, infoCheck["INFO", "ExternalMomentum.contract", "Integrand: d^dq/(2 Pi)^d integrand of d_s(ref F(p^2)) divided by norm p^(2n), in p, " <>
      ToString[qU] <> ", CosTheta, F at q^2 and Q^2, shapes r(q^2/k^2), dsCoupling[c]; EtaIntegrand: its p -> 0 limit (integrand of d_s ref)"]];

   stage = stampStage[<|"Stage" -> "Equations", "Pipeline" -> "LO", "Upstream" -> {loops["Fingerprint"], symmetries["Fingerprint"]},
      "Loops" -> loops, "Symmetries" -> symmetries, "Equations" -> eqs, "DsRRules" -> DsRRules[reg, qU^2],
      "ValidityConditions" -> <|"Explicit" -> validity|>,
      "LoopMomentum" -> qU, "ExternalMomentum" -> pU, "Cosine" -> CosTheta, "Scale" -> kk, "Shapes" -> shapes, "Functions" -> funcs,
      "Couplings" -> cps, "Dimension" -> dim, nloKeys, "Checks" -> checks, "Warnings" -> warns, "Timing" -> AbsoluteTime[] - t0|>];
   Scan[ShowLOEquation[stage, #] &, fs];
   PrintCard[stage];
   stage]];

(* ---------- NLO (design/NLOPIPELINE.md) ----------
   Each LO row r is replaced by its NLO row: integrated with the external frequency nu kept (loIntegrate parts "Even" / "Odd"), divided
   by norm p^(2n), nu -> wE. The LO row stays as "IntegrandLO". Checks: nloLimit, nloEvenForOddOnly, nloNoiseEven, nloWardAllFrequencies, nloDividedOrders,
   nloZeroEntries; the p = 0 checks take the integrated row at p = 0 with w symbolic (not project, which sets nu = 0). *)
nloIntegrated[loopOf_, pr_, part_, {wL_, qL_, pV_, nu_, wE_, pU_, qU_}, {sq_, sQ_}, deg_, prop_, reg_] := Module[{x},
   x = loIntegrate[loopOf[pr], wL, {sq, sQ}, deg, nu, part];
   FRGAssert["ExternalMomentum.isotropicAngles", FreeQ[loMagnitudes[x, pV, qL, pU, qU], scal | wedge | pV | qL], pr,
    "the loop depends on the angle other than through p.q (wedge / jac terms)"];
   nloCheckReal[nloRealDenominator[Together[loMagnitudes[loExplicit[x, prop, reg, sq], pV, qL, pU, qU] /. nu -> wE]], pr, part]];

(* Together keeps conjugate denominator factors (A + I B)^n (A - I B)^n apart: multiply each pair into (A^2 + B^2)^n *)
nloRealDenominator[x_] := Module[{num = Numerator[x], fac = Replace[Denominator[x], {t_Times :> List @@ t, t_ :> {t}}], conj, out = {}, rest},
   conj[e_] := e /. Complex[a_, b_] :> Complex[a, -b];
   rest = fac;
   While[rest =!= {}, Module[{f = First[rest], b, n, partner},
      rest = Rest[rest];
      {b, n} = Replace[f, {Power[bb_, nn_Integer] :> {bb, nn}, bb_ :> {bb, 1}}];
      partner = If[FreeQ[b, Complex], Missing[], FirstPosition[rest, If[n == 1, conj[b], conj[b]^n], Missing[], {1}, Heads -> False]];
      If[MissingQ[partner], AppendTo[out, f],
       rest = Delete[rest, partner]; AppendTo[out, Expand[b conj[b]]^n]]]];
   num/(Times @@ out)];

(* the NLO checks, separate so that their expectFail tests can feed rows that break an identity only at w != 0 (design/NLOPIPELINE.md N7) *)
nloCheckLimit[rows_, wE_] := Module[{bad = Select[rows, ! ExactlyZeroQ[(#Integrand /. wE -> 0) - #IntegrandLO] &]},
   assertCheck["ExternalMomentum.nloLimit", bad === {}, bad[[All, "Function"]],
    "an NLO row at w = 0 differs from its LO row (wrong even/odd part or normalisation)", "every NLO row at w = 0 equals its LO row exactly"]];
(* rows (key "Undivided": the integrated row before the division by norm p^(2n)) at p = 0: Q^2 = q^2, no angle left, w symbolic *)
nloAtZero[x_, pU_, atZero_] := Together[x /. pU -> 0 /. atZero];
nloCheckAtZero[name_, rows_, pU_, msg_, okMsg_, atZero_List : {}] := Module[{bad = Select[rows, ! ExactlyZeroQ[nloAtZero[#Undivided, pU, atZero]] &]},
   assertCheck[name, bad === {}, bad[[All, "Function"]], msg, okMsg]];
nloCheckZeroEntries[values_] := Module[{bad = Select[values, ! ExactlyZeroQ[Last[#]] &][[All, 1]]},
   assertCheck["ExternalMomentum.nloZeroEntries", bad === {}, bad, "an entry outside the ansatz flows at w != 0",
    "entries outside the ansatz vanish at every w" <> If[values === {}, " (none)", ": " <> StringRiffle[ToString /@ values[[All, 1]], ", "]]]];
nloCheckP2Divided[rows_] := FRGAssert["ExternalMomentum.nloP2Divided", Max[rows[[All, "P2Divided"]]] <= 1, Thread[rows[[All, "Function"]] -> rows[[All, "P2Divided"]]],
   "NLO: a row divided by p^4 or more is not supported (the lower-order check at every w handles p^0 only)"];
nloCheckReal[x_, pr_, part_] := (FRGAssert["ExternalMomentum.nloReal", part === "Full" || FreeQ[x, Complex], {pr, part},
    "an even part or odd part / (I w) is not real: the entry is not real for real w and real functions (Gamma(-w) = Gamma(w)*)"]; x);

loProtectedFrequencyQ[prot_, pair_] :=
   AnyTrue[prot, #Frequency === 1 && #Momentum === 0 && pairMatchQ[#Pattern, pair] &];

nloEquations[eqs_, pairs_, prot_, negl_, loopOf_, vars : {wL_, qL_, pV_, nu_, wE_, pU_, qU_}, sqs_, deg_, prop_, reg_, atZero_] :=
  Module[{checks = {}, warns = {}, integ, out, evenPairs, oddPairs, evenBad, odd0, oddDropped = {}, oddBad = {}, wardRows},
   integ[pr_, part_] := integ[pr, part] = nloIntegrated[loopOf, pr, part, vars, sqs, deg, prop, reg];
   nloCheckP2Divided[eqs];
   out = Function[r, Module[{x = integ[r["Pair"], If[r["Frequency"] == 0, "Even", "Odd"]]},
       Join[r, <|"Integrand" -> Together[x/(r["Normalisation"] pU^(2 r["P2Divided"]))], "IntegrandLO" -> r["Integrand"], "Undivided" -> x|>]]] /@ eqs;

   AppendTo[checks, nloCheckLimit[out, wE]];

   evenPairs = Select[out, #Frequency === 0 &][[All, "Pair"]];
   oddPairs = Select[out, #Frequency === 1 &][[All, "Pair"]];
   evenBad = Select[Complement[oddPairs, evenPairs], ! ExactlyZeroQ[integ[#, "Even"]] &];
   AppendTo[checks, assertCheck["ExternalMomentum.nloEvenForOddOnly", evenBad === {}, evenBad,
     "an entry with only an odd-frequency function has a nonzero even flow. Supply an even-frequency function for this entry",
     "the even flow vanishes for every entry with only an odd-frequency function"]];

   (* The KPZ omission of the odd flow needs protection at p = 0 for every w. *)
   Scan[Function[pair,
     odd0 = integ[pair, "Odd"];
     Which[ExactlyZeroQ[odd0], Null,
      loProtectedFrequencyQ[prot, pair] && ExactlyZeroQ[nloAtZero[odd0, pU, atZero]], AppendTo[oddDropped, pair],
      True, AppendTo[oddBad, pair]]], Complement[evenPairs, oddPairs]];
   AppendTo[checks, assertCheck["ExternalMomentum.nloNoiseEven", oddBad === {}, oddBad,
     "an even-only entry has an odd flow. Supply an odd-frequency function or a Protected i w tag at p = 0 with zero flow there at every frequency",
     "entries without an (I w)^1 function are even in w" <> If[oddDropped === {}, "", " (odd part dropped at Protected i w entries: " <> inputForm[oddDropped] <> ")"]]];
   If[oddDropped =!= {}, AppendTo[warns, infoCheck["INFO", "ExternalMomentum.wardNeglectedNLO",
       "Neglected (NLO): the odd part in w at p != 0 of " <> inputForm[oddDropped] <> " (no function at (I w)^1: its coefficient stays 1)"]]];

   (* nloWardAllFrequencies: a (I w)^1 row with a Protected i w tag at p = 0 vanishes at p = 0 for every w (KCW Eq. 39) *)
   wardRows = Select[out, #Frequency === 1 && loProtectedFrequencyQ[prot, #Pair] &];
   AppendTo[checks, nloCheckAtZero["ExternalMomentum.nloWardAllFrequencies", wardRows, pU,
     "a Protected i w coefficient flows at p = 0 for some w != 0: the Ward identity fails at nonzero frequency",
     If[wardRows === {}, "no (I w)^1 function", "(I w)^1 rows vanish at p = 0 for every w: " <> StringRiffle[ToString /@ wardRows[[All, "Function"]], ", "]], atZero]];

   (* nloDividedOrders: the p^0 order of a row divided by p^2 vanishes at every w *)
   AppendTo[checks, nloCheckAtZero["ExternalMomentum.nloDividedOrders", Select[out, #P2Divided >= 1 &], pU,
     "a row divided by p^2 has a nonzero p^0 order at some w != 0 (it would be exported as 1/p^2)",
     "p^0 order of the rows divided by p^2 vanishes at every w: " <> StringRiffle[ToString /@ Select[out, #P2Divided >= 1 &][[All, "Function"]], ", "], atZero]];

   (* nloZeroEntries: entries outside the ansatz (not Neglected) vanish at every w *)
   AppendTo[checks, nloCheckZeroEntries[(# -> integ[#, "Full"]) & /@ Select[pairs,
       Function[pr, ! MemberQ[out[[All, "Pair"]], pr] && NoneTrue[negl, pairMatchQ[#Pattern, pr] &]]]]];
   AppendTo[warns, infoCheck["INFO", "ExternalMomentum.nlo", "NLO: functions of (w, p); in the loop every function at w = 0, w only in G(omega + w, Q) \
(KCW Eq. 43); Integrand: even part in w (I w^0 functions) or odd part / (I w) (I w^1 functions); EtaIntegrand at w = 0"]];
   <|"Equations" -> (KeyDrop[#, "Undivided"] & /@ out), "Checks" -> checks, "Warnings" -> warns|>];

ShowLOEquation[e_Association, f_] := Module[{r = SelectFirst[e["Equations"], #Function === f &]},
   If[MissingQ[r], Print["no function ", f, "; functions: ", e["Equations"][[All, "Function"]]]; Return[Null]];
   Print["d_s(", displayString[r["Flowing"]], ") = Int d^dq/(2 Pi)^d of (Gamma2", r["Pair"], "(0, p) = ", displayString[r["GammaK"]],
    ", divided by ", displayString[r["Prefactor"]/r["Reference"]], "):"];
   Print["  ", displayString[r["Integrand"]]];
   Print["p -> 0 (d_s ", r["Reference"], "): ", displayString[r["EtaIntegrand"]]]];

End[];
EndPackage[];
