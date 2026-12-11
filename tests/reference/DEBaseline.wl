(* ::Package:: *)

(* DE regression baseline (design/LOPIPELINE.md step 0). Content hashes of the DE stages and of the exported .jl text, recorded
   before the LO pipeline was added; tests/acceptance/DEBaseline.wl recomputes them. Reproducible across kernels and histories:
   the runtime and diagnostic keys (including Samples and SampleValid) are dropped at every nesting level (the
   stage fingerprint drops them at the top level only), and the .jl text loses its two header lines (date, fingerprint).
   Needs testRoot and quiet (the harness, or a recording script that defines them). *)

deBaselineVolatile = {"Timing", "Checks", "Fingerprint", "Warnings", "Upstream", "Seconds", "Samples", "SampleValid"};
deBaselineStrip[a_Association] := deBaselineStrip /@ KeyDrop[a, deBaselineVolatile];
deBaselineStrip[l_List] := deBaselineStrip /@ l;
deBaselineStrip[e_] := e;
deBaselineHash[stage_Association] := Hash[deBaselineStrip[stage], "SHA256", "HexString"];   (* the form of the r5/r6 probes *)
deBaselineJlHash[file_String] := Hash[StringRiffle[Drop[StringSplit[Import[file, "Text"], "\n", All], 2], "\n"], "SHA256", "HexString"];

(* every hash of the baseline, rebuilt from the shared setups (no reliance on other test files' globals beyond these setups) *)
deBaselineCompute[] := Module[{dir = FileNameJoin[{$TemporaryDirectory, "FRGscalarMSR-baseline-" <> ToString[$ProcessID]}], kpzD, kpzA, swD, swA, jl},
   Get[FileNameJoin[{testRoot, "reference", "KPZSetup.wl"}]];
   Get[FileNameJoin[{testRoot, "reference", "ShallowWaterSetup.wl"}]];
   quiet[Get[FileNameJoin[{ParentDirectory[testRoot], "benchmarks", "KuramotoSivashinsky", "Pipeline.wl"}]]];
   kpzD = quiet[DeriveDimensions[kpzAnsatz, "References" -> {nuk -> "nu", Dk -> "D"}]];
   kpzA = quiet[AdimensionalEquations[kpzEquations, kpzD]];
   swD = quiet[DeriveDimensions[swaAnsatz, "References" -> {Dphik -> {"phi", "Mode" -> "Running"}, Dhk -> {"h", "Mode" -> "Running"},
        nk -> {"nu", "Mode" -> "Running", "Equation" -> nk ank}}, "Dimensionless" -> {Ak, ank, aDhk, aDphik}]];
   swA = quiet[AdimensionalEquations[swaEquations, swD, "State" -> {gk, g2k, lk, Hk, aDphik, D2phik, Kk, Ak, ank, aDhk}]];
   jl[name_, adim_, d_] := deBaselineJlHash[quiet[ExportJulia[adim, "Dimension" -> d, "File" -> FileNameJoin[{dir, name <> ToString[d] <> "D.jl"}]]]];
   <|"KPZ Equations" -> deBaselineHash[kpzEquations], "ShallowWater DE4 Equations" -> deBaselineHash[swaEquations],
    "KS Equations" -> deBaselineHash[ksEquations],
    "KPZ Adimensional" -> deBaselineHash[kpzA], "ShallowWater DE4 Adimensional" -> deBaselineHash[swA],
    "KPZ .jl d = 2" -> jl["KPZ", kpzA, 2], "KPZ .jl d = 3" -> jl["KPZ", kpzA, 3], "ShallowWater DE4 .jl d = 2" -> jl["SW", swA, 2]|>];

(* Export hashes are from bfe883a. Stage hashes exclude diagnostic samples and were recorded from the unmodified 1483644. *)
deBaselineExpected = <|
   "KPZ Equations" -> "1a6f5a8d5bd288124d597cdddae231f31d4b0c6c7fc1cff1bae71356f25a71bb",
   "ShallowWater DE4 Equations" -> "fe1bd3adad0d82af1bc1dd886f67f19cbed7f03e648187ecf11f8f544f683cc2",
   "KS Equations" -> "dced5ea4ccbeaf6eed062bea9e25e57a4be40896b3aecc07bac38ede2c33baae",
   "KPZ Adimensional" -> "f31b3b93e49a57b177c1920a3a341d7329cb52ef4aa0a26a4404889e9d86c9f5",
   "ShallowWater DE4 Adimensional" -> "a4e361c2751830ffef4be54f4590627094704e8d4587c11d8e4cdf35ce619f9f",
   "KPZ .jl d = 2" -> "ad530621b6c819f422fa49393da7b79d0da0e5f10beee3027d69ba1c88f6a9bb",
   "KPZ .jl d = 3" -> "b9c318222d7e9ed285891f956b8abd5caa563629e7978c2e640f5bfd1813057e",
   "ShallowWater DE4 .jl d = 2" -> "2d8ba5f28dc0d15f84a84f8a2ff2850a22bf6808a5f2db6f8c81182a19e7e3ce"|>;
