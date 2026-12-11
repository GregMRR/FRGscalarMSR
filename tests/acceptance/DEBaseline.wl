(* ::Package:: *)

(* DE regression guard (design/LOPIPELINE.md step 0): the derivative-expansion stages and the exported .jl text are unchanged
   across changes to the library. Content hashes exclude diagnostics at every level and the first two lines of each .jl file.
   The reference commits for KPZ, shallow-water DE4 and Kuramoto-Sivashinsky are in tests/reference/DEBaseline.wl. *)

Get[FileNameJoin[{testRoot, "reference", "DEBaseline.wl"}]];
deBaselineNow = deBaselineCompute[];
KeyValueMap[test["DE baseline unchanged: " <> #1, deBaselineNow[#1], #2] &, deBaselineExpected];
