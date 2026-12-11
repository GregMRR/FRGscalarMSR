# the-enemy review of REPAIRPLAN.md, round 1

Attacked base commit `1483644`. Date 2026-12-11. Class plan.

Verdict: 0 blocker, 5 major, 3 minor, 0 nit.

## Attack surface

- Acceptance checks and export contracts — full. Inspected harness flags, FlowRG skip branch, symbolic baselines and BMWflow test entry points. E4.
- NLO parity and protected normalization — full. Checked parity routing and declaration scope. A scratch mutation that requires the main KPZ NLO odd part divided by frequency to vanish at zero momentum passed 11 symbolic tests. Both Python round trips skipped in that probe. E5.
- Propagator determinant, reality and coupled pole test — full. Checked explicit versus abstract mixed blocks and real coefficients after dividing by powers of `i`. The rank-reduction rejection is a documented scope restriction. Held.
- DE truncation — full. Checked the frequency/momentum polynomial variables and coefficient enumeration against constructor structure. Held.
- Julia output — full. Ran public KPZ generation with a legal name that shadows the emitted constant. E1.
- Write failures — full. Inspected both existing write paths and their return values. An assertion on the write result addresses the reported false success. Held.
- Anomalous dimensions — full. Checked the constant-vector and zero-linear-matrix cases against the local and integrated terms on both branches. E7.
- Convergence and regulator sampling — full. Common denominators preserve the DE contour calculation when the combined numerator meets the absolute decay bound. Ran a two-sector model with correlated nonzero regulator insertions. E2, E6.
- Name and option validation, inspection, assembly and notebook execution — checklist. Inspected proposed stage boundaries and allowed inputs. Held.
- Stage loading and random state — full. Confirmed the documented KPZ Equations graph embeds its Symmetries. Checked the handling of an unavailable ancestor and runtime metadata on nested rows. E8.
- Oracle frequency order — full. Derived the precision loss for a fourth-order extraction. E3.

## Findings

### E1 [major] A legal Julia argument still shadows the emitted constant

- Where. REPAIRPLAN.md §2, Julia printing. `Kernel/JuliaExport.wl:27–30,92–105`.
- Evidence. Generate the standard KPZ DE export with `"Names" -> <|lamk -> pi|>`. At state `0.7` and loop momentum `0.4`, `etaMnl` first entry gives `0.0020032966404688523` in Julia. The Wolfram expression with the same shape values gives `0.0004463683879340074`. Both values differ by the exact factor `π/0.7`. The generated signature uses `pi` as a local argument and its body uses the same identifier for the measure constant. The beta sensitivity check passes with values `0.035` and `0.07` because that part excludes the measure. Evidence scripts `/tmp/frg-enemy-r1.vZtrG7/repro-serialization.wl` and `/tmp/frg-enemy-r1.vZtrG7/repro-serialization.jl`, run from that scratch checkout.
- Consequence. Token-safe placeholder rewriting can leave a silent numerical defect. `pi` is a valid Julia identifier.
- Hint. Reserve the identifiers used by the emitted runtime expressions or qualify them and cover an integrated part in the generated-code test.
- Resolution. Reserve identifiers used by the printer and target runtime. Test `juliaPi` in a beta function and an integrated term. Require a named failure for `pi`.

### E2 [major] Required closure checks still discard relations among nonzero regulator derivatives

- Where. REPAIRPLAN.md §3, physical sampling. `Kernel/FrequencyIntegration.wl:172,194–199`, `Kernel/Closure.wl:32–39`.
- Evidence. The public pipeline for `hbar (dt[h]+h) + gbar (dt[g]+g) - Dk (hbar^2+gbar^2) + u hbar h (g^2/2-h^2/6)` with equal noise regulators `rr[q^2/k^2]` in both sectors has a zero projected `hbar h` flow after applying `DsRRules`. The current required zero check samples that row as `{-5875/57596,-6215/1528176,53/34960}` and aborts `Closure.declaredNumeric`. Both derivatives are nonzero. The proposed static replacement and physical samples for neglected rows leave this required row unchanged. Run `math -script repro-correlated-reg.wl` in `/tmp/frg-enemy-r1.vZtrG7`.
- Consequence. A valid user symmetry fails when it depends on an actual regulator relation.
- Hint. Apply the actual regulator scale derivative to required zero checks as well. A regression with equal nonzero derivatives distinguishes this case from the static one.
- Resolution. Use consistent model points for mandatory closure checks and diagnostic samples. Add the equal-insertion case and a nonzero perturbation.

### E3 [major] Higher-order numerical stencils need a precision budget

- Where. REPAIRPLAN.md §4, Oracle frequency order. `Kernel/Oracle.wl:114,139–140,155–174`.
- Evidence. A fourth derivative at step `h = 10^-5` amplifies errors by `h^-4 = 10^20`. For `f(x)=1/(1+x^2)`, the centered stencil with integer weights `{1,-4,6,-4,1}` gives `23.999999988`. Perturb its center value by `10^-22` and the result becomes `24.059999988`, a relative error near `0.0025`. The current frequency-only branch requests precision goal 22. The current error budget depends on spatial order only. Exact arithmetic on a polynomial and an exact zero-flow model both bypass the failure mechanism.
- Consequence. Valid nonzero high-frequency derivatives can fail the oracle's default `10^-8` tolerance.
- Hint. Budget precision jointly for both stencil orders and test a nonzero integrated rational flow, or give the oracle an explicit supported-order assertion.
- Resolution. State and enforce the existing oracle frequency limit. Keep the higher-order DE derivation and defer the more expensive numerical extension.

### E4 [major] The release test plan leaves runtime paths outside a green full suite

- Where. REPAIRPLAN.md §1. `tests/reference/JuliaRoundTrip.wl:51–59`, `tests/acceptance/BMWflowLO.wl:16–24`, `docs/handoff/BMWflow_LO.md:25–28`.
- Evidence. FlowRG currently skips the entire second-derivative branch before choosing any regulator. A change to the regulator argument alone cannot exercise it. The Python round trips exercise generated kernels and the cross-repo suite hook sends only a fresh LO file. The contract lists separate NLO adapter comparisons at finite frequency.
- Consequence. A green run can skip the specified smooth-regulator checks and miss generated NLO integration or grid handling in BMWflow.
- Hint. Specify the exact checks to require. Replace the second-derivative skip with smooth-regulator execution, and test fresh NLO artifacts in the existing adapter tests.
- Resolution. Require the current BMWflow NLO tests on matching generated artifacts. Replace the Julia helper's derivative skip with a smooth-regulator FlowRG check.

### E5 [major] Whole-pair neglect acquires conflicting semantics in NLO

- Where. REPAIRPLAN.md §2. `Kernel/Symmetries.wl:121–122`, `Kernel/ExternalMomentum.wl:110–117,229–237,252–254`.
- Evidence. The public LO check describes `Neglected[pair]` as dropping whole entries. The plan retains the declared odd row and treats the same tag as permission to discard its generated even part. It leaves the treatment of a matching `Protected` even-order declaration unspecified. The existing all-frequency Ward test scans odd rows.
- Consequence. A broad neglect tag can turn a silent omission into a warning without establishing the model author's intended truncation. It can also hide a conflicting declared zero.
- Hint. Require a zero even part on an odd-only row for this repair. Add a scoped opt-in only if a model needs that truncation.
- Resolution. Require a zero even part for an odd-only entry. Preserve the existing whole-entry neglect and the separate KPZ exception.

## Minors

| ID | Where | Defect | Evidence | Resolution |
|---|---|---|---|---|
| E6 | REPAIRPLAN.md §3, physical sampling | The unavailable-magnitude case needs a consumer test. The existing code reads `First[#Samples]` in closure, formats it numerically and displays it twice. The sampler also integrates before checking causality. | `FrequencyIntegration.wl:175–186,212–215`, `Closure.wl:41–46,70–81` | Validate before residue calculation. Specify the missing sample representation and test consumers. |
| E7 | REPAIRPLAN.md §3, anomalous dimensions | The free Gaussian LO and NLO regression ends at AdimensionalEquations unless it adds a supported state coupling. The Python contract currently requires exactly one coupling. | `PythonExport.wl:145–150` | Make the Gaussian endpoint explicit. Keep the Python export tests on KPZ. |
| E8 | REPAIRPLAN.md §4, stage loading | State which nested metadata is excluded and test an unavailable ancestor. Timings also appear as `"Seconds"` in row associations. A standalone Regulator stage carries the Ansatz fingerprint without embedding the stage. | `DEBaseline.wl:9–12`, `FrequencyIntegration.wl:200`, `Regulator.wl:93–97` | Specify the metadata, preserve ancestry and cover a standalone Regulator. Ship expectation validation first. |
