(* ::Package:: *)

(* Vertices.wl -- BuildVertices: Fourier transform of the parsed density, vertices Gamma^(n) as symmetrised functional
   derivatives, the Gamma2 matrix and the Gamma3 matrices in the leg convention of docs/CONVENTIONS.md.
   Objective, assumptions and checks: docs/MODULES.md section "Vertices". *)

BeginPackage["FRGscalarMSR`", {"FRGscalarMSR`Internal`"}];

BuildVertices::usage = "BuildVertices[ansatz] Fourier-transforms every monomial (dt -> +I w, grad -> -I q, all momenta incoming), \
builds every nonzero vertex Gamma^(n), n = 2..4, checks it against an independent plane-wave substitution into the density, \
prints the vertex table with its convention header and returns the \"Vertices\" stage.";
VertexValue::usage = "VertexValue[vertices, {a1, ..., an}, {{w1, q1}, ..., {w(n-1), q(n-1)}}] is Gamma^(n)_{a1...an} with leg j at \
(wj, qj) and the last leg at -(sum of the others); vectors are symbols, scalar products scal[a, b].";
Gamma2Matrix::usage = "Gamma2Matrix[vertices, w, q] is the matrix Gamma2_ab(w, q) (leg a at (w, q), leg b at (-w, -q)) in field order, \
without regulator.";
Gamma3Matrix::usage = "Gamma3Matrix[vertices, i, {nu, p}, {w, q}] is the matrix with entries Gamma^(3)_{i a b}: leg i at (nu, p), \
leg a at (w, q), leg b at -(nu + w, p + q); i is a field or its position in the field order.";
ShowVertex::usage = "ShowVertex[vertices, {a1, ..., an}] prints Gamma^(n)_{a1...an}(w1, q1; ...; w(n-1), q(n-1)), last leg = -(sum).";
ShowGamma2::usage = "ShowGamma2[vertices] prints the nonzero entries Gamma2_ab(w, q) (without regulator).";
ShowVertexTable::usage = "ShowVertexTable[vertices] prints the convention header and every nonzero vertex (done by BuildVertices).";

Begin["`Private`"];

(* ---------- Fourier symbol of a monomial at a given assignment of legs ---------- *)

(* leg l carries frequency wv[l] and momentum qv[l]; a factor dt^nt d_i.. phi at leg l gives (I wv[l])^nt (-I qv[l]_i)... *)
factorSymbol[FieldFactor[_, nt_, ix_], l_] := {(I wv[l])^nt (-I)^Length[ix], Thread[ix -> qv[l]]};
(* LO: fn[f, X] is f(-Laplacian) on X, so the factor gets f of the squared momentum of its own leg *)
factorSymbol[FieldFactor[_, nt_, ix_, fnf_], l_] := {(I wv[l])^nt (-I)^Length[ix] fnf[scal[qv[l], qv[l]]], Thread[ix -> qv[l]]};

(* a SpaceIndex pair gives scal[qa, qb]; the eps pair EpsIndex[1], EpsIndex[2] gives wedge[q(slot 1), q(slot 2)] *)
monomialAt[m_Association, perm_List] := Module[{parts = MapThread[factorSymbol, {m["Factors"], perm}], g},
   g = GroupBy[Flatten[parts[[All, 2]]], First -> Last];
   m["Coefficient"] Times @@ parts[[All, 1]] Times @@ (scal @@ # & /@ Values[KeySelect[g, FreeQ[#, EpsIndex] &]]) *
    If[KeyExistsQ[g, EpsIndex[1]], wedge[First[g[EpsIndex[1]]], First[g[EpsIndex[2]]]], 1]];

(* Gamma^(n) for the field multiset ms (sorted in field order), all n momenta independent (before delta stripping):
   sum over every assignment of the monomial's factors to the legs carrying the same field = full symmetrisation *)
vertexExpr[ms_List, mons_List, sortF_] := Expand[Total[Function[m,
      Total[monomialAt[m, #] & /@ Select[Permutations[Range[Length[ms]]], m["Fields"] === ms[[#]] &]]] /@
     Select[mons, #FieldCount == Length[ms] && sortF[#Fields] === ms &]]];

(* ---------- evaluation in the leg convention ---------- *)

fieldPos[v_, a_] := First[FirstPosition[v["Fields"], a, {0}]];

VertexValue[v_Association, tuple_List, legs_List] := Module[{full, ord, ms, e},
   FRGAssert["Vertices.legCount", Length[legs] == Length[tuple] - 1 && AllTrue[legs, Length[#] == 2 &], {tuple, legs},
    "give n - 1 pairs {w, q} for an n-point vertex (the last leg carries minus their sum)"];
   FRGAssert["Vertices.knownFields", AllTrue[tuple, fieldPos[v, #] > 0 &], tuple, "unknown field"];
   full = Append[legs, -Total[legs]];
   ord = Ordering[fieldPos[v, #] & /@ tuple];   (* canonical leg j is original leg ord[[j]]; ties are identical fields *)
   ms = tuple[[ord]];
   e = Lookup[v["VertexTable"], Key[ms], 0];
   Expand[e /. {wv[j_] :> full[[ord[[j]], 1]], qv[j_] :> full[[ord[[j]], 2]]}]];

Gamma2Matrix[v_Association, w_, q_] := Table[VertexValue[v, {a, b}, {{w, q}}], {a, v["Fields"]}, {b, v["Fields"]}];

Gamma3Matrix[v_Association, i0_, {nu_, p_}, {w_, q_}] := Module[{i = If[IntegerQ[i0], v["Fields"][[i0]], i0]},
   Table[VertexValue[v, {i, a, b}, {{nu, p}, {w, q}}], {a, v["Fields"]}, {b, v["Fields"]}]];

(* ---------- independent check: plane waves substituted into the raw density ---------- *)

(* phi_a(t, x) = sum over the legs l of field a of eps[l] Exp[I (ww[l] t - kq[l].X)]  (nc = 3 components, 2 for a declared d = 2);
   the coefficient of eps[1]...eps[n] Exp[I sum(ww t - kq.X)] in the density is Gamma^(n)(all legs) *)
planeWaveCoefficient[dens_, fields_, ms_List, nc_] := Module[{n = Length[ms], X = Array[xx, nc], kq, phase, rules, e, fnWaves},
   kq[l_] := Table[kc[l, c], {c, nc}];
   phase = I Sum[ww[l] tt - kq[l] . X, {l, n}];
   rules = Thread[fields -> (Sum[If[ms[[l]] === #, eps[l] Exp[I (ww[l] tt - kq[l] . X)], 0], {l, n}] & /@ fields)];
   (* fn[f, X] (LO): f(-Laplacian) multiplies each plane wave of the field inside X by f(k^2) *)
   fnWaves = fnWave[f_, a_] :> Sum[If[ms[[l]] === a, eps[l] f[kq[l] . kq[l]] Exp[I (ww[l] tt - kq[l] . X)], 0], {l, n}];
   e = ((dens /. fn[f_, x_] :> (x /. a : (Alternatives @@ fields) :> fnWave[f, a])) /. fnWaves /. rules) /. {dt -> (D[#, tt] &), grad -> (Grad[#, X] &), div -> (If[# === 0, 0, Div[#, X]] &), lap -> (Laplacian[#, X] &),
      jac -> (D[#1, xx[1]] D[#2, xx[2]] - D[#1, xx[2]] D[#2, xx[1]] &)};
   e = D[e, Sequence @@ Table[eps[l], {l, n}]] /. eps[_] -> 0;
   e = Expand[e] /. Power[E, z_] :> Exp[Expand[z - phase]];
   FRGAssert["Vertices.planeWavePhase", FreeQ[e, tt | xx], e, "internal: the plane-wave coefficient still depends on t or x"];
   Expand[e]];

symbolAsPlaneWave[e_, nc_] := Module[{vec = # /. qv[l_] :> Table[kc[l, c], {c, nc}] &},
   Expand[e /. {scal[a_, b_] :> vec[a] . vec[b], wedge[a_, b_] :> vec[a][[1]] vec[b][[2]] - vec[a][[2]] vec[b][[1]]} /. wv[l_] :> ww[l]]];

(* ---------- display ---------- *)

legSymbols[n_] := Table[{Symbol["FRGscalarMSR`Vertices`Private`\[Omega]" <> ToString[j]], Symbol["FRGscalarMSR`Vertices`Private`q" <> ToString[j]]}, {j, n}];
vertexName[tuple_] := "Gamma(" <> ToString[Length[tuple]] <> ")_{" <> StringRiffle[ToString /@ tuple, " "] <> "}";
legString[legs_] := "(" <> StringRiffle[displayString[#[[1]]] <> "," <> displayString[#[[2]]] & /@ legs, "; "] <> ")";

conventionHeader = {
   "Fourier convention: phi(t,x) = Int dw d^dq/(2Pi)^(d+1) Exp[-I (q.x - w t)] phi(w,q)   =>   dt -> +I w,  grad -> -I q",
   "Functional derivative: d phi(w,q)/d phi(w',q') = (2Pi)^(d+1) delta(w-w') delta(q-q')",
   "d^n Gamma/d phi_a1(w1,q1)...d phi_an(wn,qn) = (2Pi)^(d+1) delta(sum w) delta(sum q) Gamma(n)_{a1..an}(w1,q1; ...; w(n-1),q(n-1))",
   "  all momenta incoming, delta stripped, LAST LEG = -(sum of the others), symmetrised over identical fields",
   "Gamma2_ab(w,q): leg a at (w,q), leg b at (-w,-q).  Vectors are symbols: q1.q2 = scal[q1,q2], q1^2 = scal[q1,q1]"};

ShowVertex[v_Association, tuple_List] := Module[{legs = legSymbols[Length[tuple] - 1]},
   Print[vertexName[tuple], legString[legs], " = ", displayString[VertexValue[v, tuple, legs]]]];

ShowGamma2[v_Association] := Module[{w = Symbol["FRGscalarMSR`Vertices`Private`\[Omega]"], q = Symbol["FRGscalarMSR`Vertices`Private`q"], m},
   m = Gamma2Matrix[v, w, q];
   Print["Gamma2_ab(", displayString[w], ",q), leg a at (", displayString[w], ",q), leg b at (-", displayString[w], ",-q), regulator not included:"];
   Do[If[m[[a, b]] =!= 0, Print["  Gamma2[", v["Fields"][[a]], ", ", v["Fields"][[b]], "] = ", displayString[Collect[m[[a, b]], w]]]],
    {a, Length[m]}, {b, Length[m]}]];

ShowVertexTable[v_Association] := (
   Print["---- Fourier vertices (", Length[v["VertexTable"]], " nonzero field multisets) ----"];
   Scan[Print, conventionHeader];
   ShowGamma2[v];
   Scan[If[Length[#] > 2, ShowVertex[v, #]] &, Keys[v["VertexTable"]]];
   Print["---- end of vertex table ----"]);

(* LO: every (I w)^m coefficient of a Gamma2 entry is a number, or (number) x reference x (q^2)^n x F(q^2) of the function tied to
   that reference (design/LOPIPELINE.md step 3) *)
loGamma2Check[g2_, w_, q_, funcs_] := Module[{fs = funcs[[All, 1]], coefs, okQ, bad},
   coefs = Flatten[Function[e, With[{x = Expand[e /. scal[q, q] -> ss]}, Table[Expand[Coefficient[x, w, m]], {m, 0, Max[0, Exponent[x, w]]}]]] /@ Flatten[g2]];
   okQ[c_] := Which[NumericQ[c], True,
     FreeQ[c, Alternatives @@ fs], False,
     True, With[{f = FirstCase[c, (h : Alternatives @@ fs)[_] :> h, None, {0, Infinity}]},
       With[{r = Together[c/((f /. funcs) f[ss])]}, NumericQ[r /. ss -> 1] && PolynomialQ[r, ss] && Length[CoefficientList[r, ss] /. 0 -> Nothing] == 1 &&
         FreeQ[c /. f[ss] -> 1, Alternatives @@ fs]]]];
   bad = Select[coefs, ! okQ[#] &];
   assertCheck["Vertices.gamma2Functions", bad === {}, bad,
    "LO: each (I w)^m coefficient of Gamma2 must be a number or number x reference x (q^2)^n x F(q^2), F the function of that reference",
    "Gamma2 coefficients: numbers or reference x (q^2)^n x F(q^2)"]];

(* ---------- BuildVertices ---------- *)

BuildVertices[ansatz_] := Block[{$FRGModule = "Vertices"},
  Module[{t0 = AbsoluteTime[], theory, fields, phis, bars, sortF, mons, nmax, msets, table, checks = {}, warns = {}, stage, w, q, g2, bad,
    pw, conv, nc},
   validateStage[ansatz, "Ansatz"];
   theory = ansatz["Theory"]; fields = theory["Fields"]; phis = theory["Scalars"]; bars = theory["ResponseFields"];
   mons = ansatz["Monomials"];
   sortF[l_] := SortBy[l, First[FirstPosition[fields, #]] &];
   nmax = Max[4, Max[#FieldCount & /@ mons]];
   msets = Join @@ Table[Union[sortF /@ Tuples[fields, n]], {n, 2, nmax}];
   table = Association[DeleteCases[(# -> vertexExpr[#, mons, sortF]) & /@ msets, _ -> 0]];

   (* (a) plane waves into the raw density, every multiset (also those with no vertex: nothing may be lost) *)
   nc = If[theory["Dimension"] === 2, 2, 3];
   bad = Select[msets, Expand[planeWaveCoefficient[ansatz["Density"], fields, #, nc] - symbolAsPlaneWave[Lookup[table, Key[#], 0], nc]] =!= 0 &];
   AppendTo[checks, assertCheck["Vertices.planeWave", bad === {}, bad,
     "the Fourier vertex differs from the plane-wave substitution into the density: parser or Fourier-transform error",
     "plane waves in the raw density = derived vertex, " <> ToString[Length[msets]] <> " field multisets (n = 2.." <> ToString[nmax] <> ", d = " <> ToString[nc] <> " components)"]];

   stage = <|"Fields" -> fields, "VertexTable" -> table|>;
   g2 = Gamma2Matrix[stage, w, q];
   (* implementation checks (E11): near-tautological by construction, kept as guards *)
   AppendTo[checks, assertCheck["Vertices.gamma2Symmetry", Expand[g2 - Transpose[Gamma2Matrix[stage, -w, -q]]] === ConstantArray[0, Dimensions[g2]],
     g2, "internal: Gamma2_ab(w,q) must equal Gamma2_ba(-w,-q)", "(implementation check) Gamma2_ab(w,q) = Gamma2_ba(-w,-q)"]];
   AppendTo[checks, assertCheck["Vertices.causality", AllTrue[Tuples[phis, 2], VertexValue[stage, #, {{w, q}}] === 0 &],
     Select[Tuples[phis, 2], VertexValue[stage, #, {{w, q}}] =!= 0 &], "a term quadratic in physical fields without response field (MSR)",
     "(implementation check) Gamma2_{phi phi} = 0 for physical fields"]];
   If[ansatz["Pipeline"] === "LO",
    AppendTo[checks, loGamma2Check[g2, w, q, ansatz["Functions"]]],
    AppendTo[checks, assertCheck["Vertices.gamma2Polynomial", AllTrue[Flatten[g2], PolynomialQ[# /. scal[q, q] -> ss, {w, ss}] && FreeQ[# /. scal[q, q] -> ss, q] &],
      g2, "Gamma2 entries must be polynomials in I w and q^2", "(implementation check) Gamma2 entries polynomial in I w and q^2"]]];

   (* The scalar convention check uses the free response pole. For coupled fields, report the mixed-block poles at the sample. *)
   conv = Module[{e, cs, roots, key, upper},
     e = Det[g2[[Range[1, Length[fields], 2], Range[2, Length[fields], 2]]]];
     e = e /. (f : Alternatives @@ Lookup[ansatz, "Functions", {}][[All, 1]])[_] -> 1;
     cs = Complement[Cases[e, s_Symbol /; Context[s] =!= "System`", Infinity], {w}];
     e = Expand[e /. scal[q, q] -> 1/2 /. RandomRationalPoint[cs, 1]];
     roots = If[Exponent[e, w] >= 1, w /. Solve[e == 0, w], {}];
     If[Length[phis] > 1,
      upper = roots =!= {} && AllTrue[roots, TrueQ[Im[#] > 0] &];
      infoCheck[If[upper, "INFO", "WARN"], "Vertices.coupledRetardedPoles",
       "unregulated mixed-block determinant at q^2 = 1/2, with positive sampled parameters and functions set to 1: " <>
        If[roots === {}, "no isolated poles at the sample", "poles " <> inputForm[roots]]],
      key = "Vertices.retardedPole[" <> ToString[First[phis]] <> "]";
      Which[
       roots === {}, infoCheck["WARN", key, "no dt term in Gamma2_{phi phibar}: convention check skipped"],
       AnyTrue[roots, Im[#] < 0 &], assertCheck[key, False, roots,
        "a free response pole is in the lower half plane: sign of the damping term, or of the Fourier convention"],
       AnyTrue[roots, Im[#] == 0 &], infoCheck["WARN", key,
        "pole on the real axis at " <> inputForm[roots] <> " (no damping): check inconclusive"],
       True, assertCheck[key, True, roots, "",
        "pole of G_{" <> ToString[First[bars]] <> " " <> ToString[First[phis]] <> "} at " <> inputForm[roots] <> " (upper half plane)"]]]];
   If[conv["Status"] === "PASS", AppendTo[checks, conv], AppendTo[warns, conv]];
   If[AnyTrue[Keys[table], Length[#] == 4 &], AppendTo[warns, infoCheck["WARN", "Vertices.gamma4",
     "Gamma(4) != 0 adds a tadpole term. An independent scalar benchmark checks its normalisation (tests/unit/FrequencyIntegrationTest.wl)."]]];

   stage = stampStage[<|"Stage" -> "Vertices", "Pipeline" -> ansatz["Pipeline"], "Upstream" -> {ansatz["Fingerprint"]},
      "Ansatz" -> ansatz, "Fields" -> fields, "VertexTable" -> table, "Checks" -> checks, "Warnings" -> warns, "Timing" -> AbsoluteTime[] - t0|>];
   ShowVertexTable[stage];
   PrintCard[stage];
   stage]];

End[];
EndPackage[];
