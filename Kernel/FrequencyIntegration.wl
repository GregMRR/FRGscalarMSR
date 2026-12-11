(* ::Package:: *)

(* FrequencyIntegration.wl -- IntegrateFrequencies: integrate projected sums of w^n Delta(w)^-a Delta(-w)^-b.
   Combine terms if their decay must be checked together. Use residues in the upper half plane, where the roots of Delta(w) lie,
   with a result rational in the coefficients c0, c1, c2 of Delta (no square roots). Generalises Iint/omegaIntegrate of DE4plus_fast.wl.
   Objective, assumptions and checks: docs/MODULES.md section "FrequencyIntegration". *)

BeginPackage["FRGscalarMSR`", {"FRGscalarMSR`Internal`"}];

IntegrateFrequencies::usage = "IntegrateFrequencies[projected] integrates every projected integrand over w. Declared monomials are \
integrated symbolically in GammaAtom, DeltaCoefficient and dsR atoms. Required zero flows with rational coefficients are checked at coherent exact model points. \
Neglected flows are sampled at a causal point if available. Returns the \"Integrated\" stage.";
FrequencyIntegral::usage = "FrequencyIntegral[n, a, b, deg] = Integrate[w^n / (Delta(w)^a Delta(-w)^b), {w, -Infinity, Infinity}] with \
Delta(w) = C0 + C1 (I w) + C2 (I w)^2 (deg = 2) or C0 + C1 (I w) (deg = 1), all roots of Delta(w) in the upper half plane. \
The orders n, a and b are nonnegative integers. The result is rational in FrequencyIntegralC[0..2].";
FrequencyIntegralC::usage = "FrequencyIntegralC[m] is the coefficient c_m of Delta in FrequencyIntegral results; FrequencyIntegralC[j, m] \
the coefficient c_m of the Delta of pole family j in FrequencyIntegralFamilies results.";
FrequencyIntegralFamilies::usage = "FrequencyIntegralFamilies[n, {{a1, b1, deg}, {a2, b2, deg}}] = Integrate[w^n / Prod_j (Delta_j(w)^aj \
Delta_j(-w)^bj), {w, -Infinity, Infinity}] for two pole families Delta_j(w) = sum_m FrequencyIntegralC[j, m] (I w)^m (the propagator \
Delta at q and at Q = p + q, external frequency 0), all roots of each Delta_j(w) in the upper half plane; rational in the coefficients \
(LO pipeline, design/LOPIPELINE.md step 4). A family {aj, bj, deg, \"Shifted\"} stands for Delta_j(w + s_j)^aj Delta_j(-w - s_j)^bj with the \
real shift s_j = FrequencyIntegralShift[j] (the external frequency at Q, NLO pipeline, design/NLOPIPELINE.md N1). The orders n, aj and bj \
are nonnegative integers. The result is rational in the coefficients and in s_j.";
FrequencyIntegralShift::usage = "FrequencyIntegralShift[j] is the real frequency shift s_j of a \"Shifted\" pole family j in \
FrequencyIntegralFamilies results: the family's factors are Delta_j(w + s_j) and Delta_j(-w - s_j) (design/NLOPIPELINE.md N1).";
ShowFlow::usage = "ShowFlow[integrated, {a, b}, {m, n}] prints the integrated flow of a monomial (symbolic, or its sampled values).";

Begin["`Private`"];

cc[m_] := FrequencyIntegralC[m];

(* residues at the roots z1, z2 of Delta(w) (upper half plane); z1,2 = I alpha +- beta, the result is even in beta *)
FrequencyIntegral[n_Integer, a_Integer, b_Integer, deg_Integer] := FrequencyIntegral[n, a, b, deg] = Block[{$FRGModule = "FrequencyIntegration"},
   Module[{w, z1, z2, z, f1, f2, r, al, be, x, num, den},
    FRGAssert["FrequencyIntegration.orders", Min[n, a, b] >= 0, {n, a, b}, "frequency and pole orders must be nonnegative"];
    FRGAssert["FrequencyIntegration.degree", MemberQ[{1, 2}, deg], deg, "deg Delta must be 1 or 2"];
    FRGAssert["FrequencyIntegration.convergence", n - deg (a + b) <= -2, {n, a, b, deg},
     "divergent frequency integral: the integrand does not decay faster than 1/w^2"];
    Which[
     a == 0, 0,   (* no pole in the upper half plane *)
     deg == 1,
      z = I cc[0]/cc[1];
      f1 = w^n/((I cc[1])^a (-I cc[1])^b (w + z)^b);
      Together[2 Pi I (D[f1, {w, a - 1}] /. w -> z)/(a - 1)!],
     deg == 2,
      z1 = I al + be; z2 = I al - be;
      f1 = w^n/((-cc[2])^(a + b) (w - z2)^a ((w + z1) (w + z2))^b);
      f2 = w^n/((-cc[2])^(a + b) (w - z1)^a ((w + z1) (w + z2))^b);
      r = Together[2 Pi I ((D[f1, {w, a - 1}] /. w -> z1) + (D[f2, {w, a - 1}] /. w -> z2))/(a - 1)!];
      (* make the denominator even in beta, then beta^2 -> x *)
      num = Expand[Numerator[r] (Denominator[r] /. be -> -be)]; den = Expand[Denominator[r] (Denominator[r] /. be -> -be)];
      FRGAssert["FrequencyIntegration.evenInBeta", Expand[(num /. be -> -be) - num] === 0 && Expand[(den /. be -> -be) - den] === 0, {n, a, b},
       "internal: the residue sum is not symmetric in the two roots"];
      r = Together[((num /. be -> Sqrt[x]) /(den /. be -> Sqrt[x])) /. {x -> (4 cc[0] cc[2] - cc[1]^2)/(4 cc[2]^2), al -> cc[1]/(2 cc[2])}];
      FRGAssert["FrequencyIntegration.rational", FreeQ[r, be | x | al | Power[_, _Rational]], r, "internal: square roots survived"];
      r]]];

(* ---------- two pole families (LO): Delta(w, q^2) and Delta(w, Q^2), external frequency 0 ---------- *)

(* the roots of Delta_j(w) (upper half plane) and the leading coefficient: Delta_j(w) = lead (w - z_1)...; Delta_j(-w) = lead (-1)^deg (w + z_1)... *)
loFamilyRoots[j_, 1] := {{I FrequencyIntegralC[j, 0]/FrequencyIntegralC[j, 1]}, I FrequencyIntegralC[j, 1]};
loFamilyRoots[j_, 2] := {{I loAl[j] + loBe[j], I loAl[j] - loBe[j]}, -FrequencyIntegralC[j, 2]};

(* r is even in loBe[j] separately for each family: make the denominator even, then beta^2 and alpha in the coefficients *)
loEliminateBeta[r0_, j_] := Module[{be = loBe[j], num, den, x},
   num = Expand[Numerator[r0] (Denominator[r0] /. be -> -be)]; den = Expand[Denominator[r0] (Denominator[r0] /. be -> -be)];
   FRGAssert["FrequencyIntegration.evenInBeta", Expand[(num /. be -> -be) - num] === 0 && Expand[(den /. be -> -be) - den] === 0, j,
    "internal: the residue sum is not symmetric in the two roots of one pole family"];
   Together[((num /. be -> Sqrt[x]) /(den /. be -> Sqrt[x])) /. {x -> (4 FrequencyIntegralC[j, 0] FrequencyIntegralC[j, 2] - FrequencyIntegralC[j, 1]^2)/(4 FrequencyIntegralC[j, 2]^2),
      loAl[j] -> FrequencyIntegralC[j, 1]/(2 FrequencyIntegralC[j, 2])}]];

(* the residue sum is regular when the two families coincide (Q data -> q data): single residues carry 1/(z_q - z_Q) factors that
   must cancel in the Together-simplified sum (design/LOPIPELINE.md step 4) *)
(* a shifted family 2 coincides with family 1 only at zero shift: 1/(z_q - z_Q + s) is finite for s != 0 (design/NLOPIPELINE.md N1) *)
loCheckRegularAtCoincidence[r_] := Module[{den = Denominator[Together[r]], co},
   co = den /. {FrequencyIntegralC[2, m_] :> FrequencyIntegralC[1, m], FrequencyIntegralShift[2] -> 0};
   FRGAssert["FrequencyIntegration.regularAtCoincidence", ! ExactlyZeroQ[co], den,
    "internal: the two-family residue sum is singular when the Delta at Q equals the Delta at q (uncancelled 1/(z_q - z_Q))"];
   r];

(* the shift of family j: FrequencyIntegralShift[j] for a "Shifted" family, else 0 *)
loFamilyShift[fam_, j_] := If[Length[fam] == 4, FrequencyIntegralShift[j], 0];

FrequencyIntegralFamilies[n_Integer, fams : {({_Integer, _Integer, _Integer} | {_Integer, _Integer, _Integer, "Shifted"}) ..}] :=
  FrequencyIntegralFamilies[n, fams] = Block[{$FRGModule = "FrequencyIntegration"},
   Module[{w, roots, leads, shifts, f, r = 0, nf = Length[fams]},
    FRGAssert["FrequencyIntegration.orders", n >= 0 && Min[fams[[All, 1 ;; 2]]] >= 0, {n, fams},
     "frequency and pole orders must be nonnegative"];
    FRGAssert["FrequencyIntegration.convergence", n - Total[(#[[1]] + #[[2]]) #[[3]] & /@ fams] <= -2, {n, fams},
     "divergent frequency integral: the integrand does not decay faster than 1/w^2"];
    FRGAssert["FrequencyIntegration.degree", AllTrue[fams[[All, 3]], MemberQ[{1, 2}, #] &], fams, "deg Delta must be 1 or 2 per pole family"];
    {roots, leads} = Transpose[Table[loFamilyRoots[j, fams[[j, 3]]], {j, nf}]];
    shifts = Table[loFamilyShift[fams[[j]], j], {j, nf}];
    (* Delta_j(w + s) = lead Prod (w + s - z), Delta_j(-w - s) = lead (-1)^deg Prod (w + s + z) *)
    f = w^n/Product[(leads[[j]]^fams[[j, 1]] Product[(w + shifts[[j]] - z)^fams[[j, 1]], {z, roots[[j]]}]) *
        ((leads[[j]] (-1)^fams[[j, 3]])^fams[[j, 2]] Product[(w + shifts[[j]] + z)^fams[[j, 2]], {z, roots[[j]]}]), {j, nf}];
    (* residues at the upper-half-plane poles z - s_j of every Delta_j(w + s_j), pole order a_j (a real shift moves no pole across the axis) *)
    Do[With[{a = fams[[j, 1]], s = shifts[[j]]}, If[a > 0, Do[
        r += (D[Together[f (w + s - z)^a], {w, a - 1}] /. w -> z - s)/(a - 1)!, {z, roots[[j]]}]]], {j, nf}];
    r = Together[2 Pi I r];
    Do[If[fams[[j, 3]] == 2, r = loEliminateBeta[r, j]], {j, nf}];
    FRGAssert["FrequencyIntegration.rational", FreeQ[r, _loBe | _loAl | Power[_, _Rational]], r, "internal: square roots survived"];
    r = loCheckRegularAtCoincidence[r];
    If[MemberQ[fams, {_, _, _, "Shifted"}], loCheckShiftToZero[r, n, fams], r]]];

(* a shifted result at zero shift equals the unshifted one (design/NLOPIPELINE.md N7) *)
loCheckShiftToZero[r_, n_, fams_] := (FRGAssert["FrequencyIntegration.shiftToZero",
    ExactlyZeroQ[(r /. FrequencyIntegralShift[_] -> 0) - FrequencyIntegralFamilies[n, fams[[All, 1 ;; 3]]]], {n, fams},
    "internal: the shifted two-family residue sum at zero shift differs from the unshifted one"]; r);

(* NLO parts of a shifted result R(s) (s = FrequencyIntegralShift[2]): {E[R], O[R]/(I s)}, E/O the even/odd parts in s; exact,
   memoised per exponent pattern (design/NLOPIPELINE.md N4) *)
loShiftParts[n_, fams_] := loShiftParts[n, fams] = Module[{r = FrequencyIntegralFamilies[n, fams], s = FrequencyIntegralShift[2], rm},
   rm = r /. s -> -s;
   {Together[(r + rm)/2], Together[(r - rm)/(2 I s)]}];

(* LO dispatch: monomials w^n X1^a1 Y1^b1 X2^a2 Y2^b2 with X_j = 1/Delta(w, s_j), Y_j = 1/Delta(-w, s_j); a single family goes to
   FrequencyIntegral. cvals[j] are the rules FrequencyIntegralC[m] -> c_m of family j.
   NLO (design/NLOPIPELINE.md N1, N4): with the external frequency nu, the Q family is X2 = 1/Delta(w + nu, s2), Y2 = 1/Delta(-w - nu, s2)
   and part selects the result: "Full" F(nu), "Even" E[F], "Odd" O[F]/(I nu), E/O the even/odd parts in nu, built per term
   t = c(nu) R(nu) (c the monomial's coefficient) as E[t] = E[c] E[R] + O[c] O[R], O[t] = E[c] O[R] + O[c] E[R], nu cancelled exactly. *)
loIntegrate[e_, w_, {s1_, s2_}, deg_] := loIntegrate[e, w, {s1, s2}, deg, None, "Full"];
loIntegrate[e_, w_, {s1_, s2_}, deg_, nu_, part_] := Module[{exy, res, cv, terms, sh = FrequencyIntegralShift[2], ev, od},
   exy = e /. If[nu === None,
      {\[CapitalDelta][w, s1] -> 1/loX1, \[CapitalDelta][-w, s1] -> 1/loY1, \[CapitalDelta][w, s2] -> 1/loX2, \[CapitalDelta][-w, s2] -> 1/loY2},
      {\[CapitalDelta][w, s1] -> 1/loX1, \[CapitalDelta][-w, s1] -> 1/loY1, \[CapitalDelta][w + nu, s2] -> 1/loX2, \[CapitalDelta][-w - nu, s2] -> 1/loY2}];
   FRGAssert["FrequencyIntegration.ready", FreeQ[exy, \[CapitalDelta] | Derivative[__][\[CapitalDelta]]], Cases[exy, _\[CapitalDelta], Infinity],
    If[nu === None, "integrand not ready: Delta with a momentum other than q and Q",
     "integrand not ready (NLO): Delta other than Delta(+-w, q^2) and Delta(+-(w + nu), Q^2)"]];
   cv[j_, s_] := Table[FrequencyIntegralC[j, m] -> DeltaCoefficient[m][s], {m, 0, 2}];
   (* terms {c, {E[R], O[R]/(I sh)}, rules}: R abstract in FrequencyIntegralC and sh; c may hold nu *)
   terms = Flatten[Function[cr, Module[{n, a1, b1, a2, b2},
        {n, a1, b1, a2, b2} = cr[[1]];
        Which[
         a2 == 0 && b2 == 0, {{cr[[2]], {FrequencyIntegral[n, a1, b1, deg], 0}, FrequencyIntegralC[m_] :> DeltaCoefficient[m][s1]}},
         (* Q alone: the integral is shift invariant, w -> w - nu in w^n; LO: nu = 0 *)
         a1 == 0 && b1 == 0, If[nu === None, {{cr[[2]], {FrequencyIntegral[n, a2, b2, deg], 0}, FrequencyIntegralC[m_] :> DeltaCoefficient[m][s2]}},
          Table[{cr[[2]] Binomial[n, kk] (-nu)^(n - kk), {FrequencyIntegral[kk, a2, b2, deg], 0}, FrequencyIntegralC[m_] :> DeltaCoefficient[m][s2]}, {kk, 0, n}]],
         True, {{cr[[2]], If[nu === None, {FrequencyIntegralFamilies[n, {{a1, b1, deg}, {a2, b2, deg}}], 0},
            loShiftParts[n, {{a1, b1, deg}, {a2, b2, deg, "Shifted"}}]], Join[cv[1, s1], cv[2, s2]]}}]]] /@
      CoefficientRules[exy, {w, loX1, loY1, loX2, loY2}], 1];
   res = If[nu === None, Total[(#[[1]] #[[2, 1]] /. #[[3]]) & /@ terms],
     Total[Function[t, Module[{c = t[[1]], cm, ec, oc, er, or},
         cm = c /. nu -> -nu; ec = (c + cm)/2; oc = Together[(c - cm)/(2 I nu)];
         {er, or} = t[[2]] /. sh -> nu /. t[[3]];
         Switch[part,
          "Full", c (er + I nu or),
          "Even", ec er - nu^2 oc or,
          "Odd", ec or + oc er]]] /@ terms]];
   FRGAssert["FrequencyIntegration.complete", FreeQ[res, w | loX1 | loY1 | loX2 | loY2 | \[CapitalDelta] | _FrequencyIntegralShift | Power[_, _Rational]], res,
    "leftover w, Delta, shift or radicals"];
   res];

(* Dispatch individual monomials when possible. A sum can decay faster than its terms. *)
deFrequencyTerms[e_, w_, deg_, cvals_, resolve_] := Module[{exy, terms, a, b, delta, numerator, bound, high},
   (* one momentum only: a loop with Delta(w, q^2) and Delta(w, Q^2) needs the two-family residues (review E4 of design/LOPIPELINE.md) *)
   With[{moms = Union[Cases[e, \[CapitalDelta][w | -w, s_] :> s, {0, Infinity}]]},
    FRGAssert["FrequencyIntegration.singleMomentum", Length[moms] <= 1, moms,
     "Delta appears at several momenta: every pole factor would get the same residue (wrong); this needs FrequencyIntegralFamilies (LO pipeline)"]];
   exy = e /. {\[CapitalDelta][w, _] -> 1/xX, \[CapitalDelta][-w, _] -> 1/yY};
   FRGAssert["FrequencyIntegration.ready", FreeQ[exy, \[CapitalDelta] | Derivative[__][\[CapitalDelta]]], Cases[exy, _\[CapitalDelta], Infinity],
    "integrand not ready: Delta with another argument"];
   terms = DeleteCases[CoefficientRules[exy, {w, xX, yY}], HoldPattern[Rule[_, 0]]];
   If[AllTrue[First /@ terms, First[#] - deg Total[Rest[#]] <= -2 &], Return[terms]];

   {a, b} = Max /@ Transpose[Rest[First[#]] & /@ terms];
   delta = Table[cc[m] (I w)^m, {m, 0, deg}];
   numerator = Total[Function[term, With[{powers = term[[1]]},
        term[[2]] w^powers[[1]] (Total[delta])^(a - powers[[2]]) (Total[delta /. w -> -w])^(b - powers[[3]])]] /@ terms];
   terms = CoefficientRules[Expand[numerator], {w}];
   bound = deg (a + b) - 2;
   (* Resolve only the coefficients that must cancel to pass the decay bound. *)
   high = Select[terms, #[[1, 1]] > bound &];
   FRGAssert["FrequencyIntegration.convergence", AllTrue[high, Together[resolve[Last[#] /. cvals]] === 0 &], high,
    "the combined frequency integrand does not decay at least as fast as 1/w^2"];
   ({#[[1, 1]], a, b} -> (Last[#] /. cvals)) & /@ Select[terms, #[[1, 1]] <= bound &]];

deResidueSum[terms_, deg_, cvals_] :=
   Total[#[[2]] (FrequencyIntegral[#[[1, 1]], #[[1, 2]], #[[1, 3]], deg] /. cvals) & /@ terms];

integrate[e_, w_, deg_, cvals_, resolve_ : Identity] := Module[{res},
   res = deResidueSum[deFrequencyTerms[e, w, deg, cvals, resolve], deg, cvals];
   FRGAssert["FrequencyIntegration.complete", FreeQ[res, w | xX | yY | \[CapitalDelta] | Power[_, _Rational]], res, "leftover w, Delta or radicals"];
   res];

deModelCoefficients[e_, prop_, regulator_] := Module[{svar},
   e /. {DeltaCoefficient[m_][s_] :> prop["DeltaCoefficients"][s][[m + 1]],
      Derivative[j_][DeltaCoefficient[m_]][s_] :> (D[prop["DeltaCoefficients"][svar][[m + 1]], {svar, j}] /. svar -> s)} /.
    AtomRules[prop] /. DsRRules[regulator, LoopMomentumSquared]];

(* All shapes in a DE projection are evaluated at the same q^2/k^2. The derivatives
   of each shape at that argument can vary independently and must agree wherever reused. *)
deShapeJets[e_, shapes_, y_] := e /. {
   Derivative[j_Integer][f_Symbol /; MemberQ[shapes, f]][y] :> deShapeJet[f, j],
   (f_Symbol /; MemberQ[shapes, f])[y] :> deShapeJet[f, 0]};

deExactFiniteQ[x_] := NumericQ[x] && Precision[x] === Infinity && FreeQ[x, Indeterminate | DirectedInfinity[_] | ComplexInfinity];

deRationalInQ[expressions_, variables_] := With[{sampled = Alternatives @@ variables},
   Module[{rational},
    rational[x_] := Which[
      MatchQ[x, sampled] || FreeQ[x, sampled], True,
      Head[x] === Plus || Head[x] === Times, AllTrue[List @@ x, rational],
      MatchQ[x, Power[_, _Integer]], rational[First[x]],
      True, False];
    AllTrue[Flatten[expressions], rational]]];

(* the point is physical: q^2 > 0 and every root of Delta(w) in the upper half plane (Propagator validity conditions) *)
validPointQ[prop_, s_, cv_] := TrueQ[s > 0] && TrueQ[And @@ (prop["ValidityConditions"][s] /. DeltaCoefficient[m_][_] :> (cc[m] /. cv))];

(* Required zero tests sample the rational residue expression away from singularities.
   Only a diagnostic magnitude requires the sampled poles to be causal. *)
deSampleValues[terms_, prop_, regulator_, dim_, cvals_, resolve_, causal_] := BlockRandom[
  Module[{deg = prop["DeltaDegree"], expressions, variables, positive, couplings, usedPoints = {}, samples = {},
    point, values, cv, value, count = If[causal, 1, 3], draw},
   expressions = deShapeJets[resolve[{Last /@ terms, Last /@ cvals}], regulator["Shapes"], LoopMomentumSquared/regulator["Scale"]^2];
   couplings = regulator["Couplings"];
   variables = Union[couplings, dsCoupling /@ couplings, Cases[expressions, _deShapeJet, {0, Infinity}]];
   positive = Join[{LoopMomentumSquared, regulator["Scale"]}, If[IntegerQ[dim], {}, {dim}]];
   If[! causal, FRGAssert["FrequencyIntegration.nonRationalClosure", deRationalInQ[expressions, Join[positive, variables]],
     First /@ terms, "a required zero test needs rational dependence on the sampled model values"]];
   draw[n_] := RandomInteger[{2, 60}, n]/RandomInteger[{61, 97}, n];
   SeedRandom[104730];
   Do[
    point = Join[Thread[positive -> draw[Length[positive]]],
      Thread[variables -> RandomChoice[{-1, 1}, Length[variables]] draw[Length[variables]]]];
    If[MemberQ[usedPoints, point], Continue[]];
    values = Quiet[expressions /. point, {Power::infy, Infinity::indet}];
    If[! AllTrue[Flatten[values], deExactFiniteQ] || ! AllTrue[Take[values[[2]], deg + 1], TrueQ[# != 0] &], Continue[]];
    cv = Thread[cc /@ Range[0, 2] -> values[[2]]];
    If[causal && ! validPointQ[prop, LoopMomentumSquared /. point, cv], Continue[]];
    value = Quiet[Together[deResidueSum[Thread[(First /@ terms) -> values[[1]]], deg, cv]], {Power::infy, Infinity::indet}];
    If[! deExactFiniteQ[value], Continue[]];
    AppendTo[usedPoints, point];
    AppendTo[samples, value];
    If[Length[samples] == count, Break[]], {200}];
   If[! causal, FRGAssert["FrequencyIntegration.inconclusiveSamples", Length[samples] == count,
     First /@ terms, "could not find three distinct nonsingular model points for the closure check"]];
   samples]];

IntegrateFrequencies[projected_] := Block[{$FRGModule = "FrequencyIntegration"},
  Module[{t0 = AbsoluteTime[], prop, regulator, dim, resolve, w, deg, res, checks = {}, warns = {}, stage, symbolicC, nI},
   validateStage[projected, "Projection"];
   prop = projected["Loops"]["Propagator"]; w = projected["LoopFrequency"]; deg = prop["DeltaDegree"];
   regulator = projected["Loops"]["Regulator"]; dim = projected["Symmetries"]["Dimension"];
   resolve[e_] := deModelCoefficients[e, prop, regulator];
   symbolicC = Thread[cc /@ Range[0, 2] -> (DeltaCoefficient[#][LoopMomentumSquared] & /@ Range[0, 2])];
   res = Function[r, Module[{t1 = AbsoluteTime[], out, samples, causal = r["Class"] === "Neglected"},
        out = If[r["Class"] === "Declared",
          <|"Value" -> integrate[r["Integrand"], w, deg, symbolicC, resolve]|>,
          samples = If[! causal && r["Integrand"] === 0, {0, 0, 0},
            deSampleValues[deFrequencyTerms[r["Integrand"], w, deg, symbolicC, resolve], prop, regulator, dim, symbolicC, resolve, causal]];
          If[causal, <|"Samples" -> samples, "SampleValid" -> (samples =!= {})|>, <|"Samples" -> samples|>]];
        Join[KeyDrop[r, "Integrand"], out, <|"Seconds" -> AbsoluteTime[] - t1|>]]] /@ projected["Integrands"];
   nI = Length[Select[DownValues[FrequencyIntegral], FreeQ[#, Pattern] &]];
   AppendTo[checks, assertCheck["FrequencyIntegration.allIntegrated", True, Null, "",
     ToString[Count[res, KeyValuePattern["Class" -> "Declared"]]] <> " symbolic, " <> ToString[Count[res, _?(KeyExistsQ[#, "Samples"] &)]] <>
      " sampled; no leftover w, Delta or radicals; " <> ToString[nI] <> " distinct residue integrals"]];
   AppendTo[warns, infoCheck["INFO", "FrequencyIntegration.samples", "required zeros are literal or checked at three consistent model points. Neglected magnitudes use a causal point when available"]];
   AppendTo[warns, infoCheck["ASSUMPTION", "FrequencyIntegration.poles", "all roots of Delta(w) in the upper half plane (Propagator validity conditions)"]];
   stage = stampStage[<|"Stage" -> "Integrated", "Pipeline" -> "DerivativeExpansion", "Upstream" -> {projected["Fingerprint"]},
      "Projection" -> projected, "Flows" -> res, "Checks" -> checks, "Warnings" -> warns, "Timing" -> AbsoluteTime[] - t0|>];
   PrintCard[stage];
   stage]];

ShowFlow[it_Association, {a_, b_}, {m_, n_}] := Module[{r = SelectFirst[it["Flows"], #Pair === {a, b} && #Frequency == m && #Momentum == n &]},
   If[MissingQ[r], Print["no such monomial"],
    Print["d_s of (I nu)^", m, " (p^2)^", n, " in Gamma2[", a, ", ", b, "] (", r["Class"], "): ",
     Which[KeyExistsQ[r, "Value"], displayString[r["Value"]],
       Lookup[r, "SampleValid", True] === False, "causal sample unavailable",
       True, "samples " <> inputForm[r["Samples"]]]]]];

End[];
EndPackage[];
