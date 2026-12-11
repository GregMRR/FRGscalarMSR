# the-arch-enemy review of REPAIRPLAN.md, round 2

Attacked base commit `1483644` on 2026-12-11. Class plan. The initial round-two proposal is in the scratch copy `/tmp/frg-arch-r2.SPUDwc/design/REPAIRPLAN.md`. This round had no tests of the plan itself. The probes below ran against scratch copies of the library and existing outputs.

Verdict on the initial round-two proposal. 0 blockers, 5 major, 1 minor, 0 nits.

## Attack surface

- Round-one E1 and E4, export names and runtime checks. Reserving printer and runtime identifiers covers `pi` shadowing. Comparing the loop expression as well as beta can detect the defect. BMWflow's NLO fixtures and cross-repo comparisons are the right acceptance boundary. The revised FlowRG plan needs bounded runtime. E4 below.
- Round-one E2 and E6, sampled closure and missing diagnostics. Using actual `DsRRules` preserves nonzero derivative cancellations. The proposed missing-sample record has explicit consumers and preserves failure on nonzero mandatory rows. E1 and E2 below.
- Round-one E3, E7 and E8, Oracle scope, constant anomalous-dimension systems, and stage loading. A named unsupported-frequency check meets the proposed Oracle scope. Scratch constant-array normalization gave the zero eta matrix and vector through the public DE, LO and NLO Gaussian pipelines. Preserving fingerprints until versioned ancestry is available keeps the existing WDX integrity path. Held.
- Round-one E5 and the KPZ exception. A scratch prototype rejected the odd-only reproducer on the new parity assertion. It kept the omission only where the declared zero-momentum Ward identity holds at finite frequency. The full KPZNLO subset passed 17/17 with Python required. The normalization domain needs one small clarification. E6 below.
- Name validation and convergence. Reproduced a pre-existing global assignment that silently erases NLO frequency. Re-derived the common-denominator degree test. It gives the reviewed `-2` integral and requires explicit model identities in an additional class of cases. E3 and E5 below.
- Independent tadpole check. In a constant background the two Hessian entries are `u h hbar` and `a + u h²/2 ± i w`. The two background derivatives of the noise-regulated half-trace give `-u d_sR/(2(a²+w²))`. The frequency measure then gives `-u d_sR/(4a)` for positive `a`. Held.
- Architecture and remaining local changes. Inspected shared loop entry point, one- and two-family integrations, translated namespaces, named order failures, held notebook runner and random state. No migration dependency appeared. Held.

## Findings

### E1 [major] A consistent sample from a fixed regulator family can still hide a nonzero flow

- Where. Physical sampling in the initial round-two proposal, `Kernel/FrequencyIntegration.wl:165–178` and `Kernel/Regulator.wl:76–85`.
- Evidence. A family `r(y)=A/(B+y)` gives `r r''-2(r')²=0` for every draw of `A,B`. The permitted smooth decaying shape `r(y)=(1+y)^-2` gives `-2/(1+y)^6`. Run `math -script repro-sampling-and-decay.wl` in the scratch directory. This is a sample-seam counterexample.
- Consequence. Independent random parameters and repeated samples within such a family could certify an identity that fails for permitted shapes.
- Hint. Draw independent local derivatives at the common argument and reuse them consistently for the same shape. A Taylor polynomial realizes those values.
- Resolution. The current proposal specifies exact independent derivative values at the common argument, shared across every occurrence of each shape.

### E2 [major] Requiring three causal samples can exclude a valid causal domain

- Where. Physical sampling in the initial round-two proposal, `Kernel/FrequencyIntegration.wl:181–199`.
- Evidence. Take the mixed block with diagonal entries `1+i w` and off-diagonal entries `1` and `1-ε+(m-α)²`. It has degree two and both roots are causal exactly when `|m-α| < sqrt(ε)`. Choose `ε=10^-18` and `α=1234567/7654321`. The center is causal and the interval has radius `10^-9`. A bounded sampler can miss it. The exact probe is in `repro-sampling-and-decay.wl`. A polynomial numerator that vanishes as an identity on an open causal interval also vanishes under generic nonsingular substitutions into its rational expression.
- Consequence. The new mandatory search could fail for an otherwise valid model. The current required checks have no such search.
- Hint. Separate generic rational identity samples from causal diagnostic magnitudes.
- Resolution. The current proposal uses nonsingular model-consistent exact points for required checks and confines causal point search to diagnostic magnitudes.

### E3 [major] An existing value of the external-frequency symbol can erase NLO frequency

- Where. Generated names in the initial round-two proposal, `Kernel/ExternalMomentum.wl:50–54,163–165,190–191,206–208`.
- Evidence. Build standard KPZ LO stages, set ``Global`w = 0``, then build with `"ExternalFrequency" -> True`. The constructor returns an NLO stage with `"ExternalFrequency" -> 0` and all rows equal to the stored LO rows. The variable is distinct from the model's couplings, fields and shapes. Run `math -script repro-preassigned.wl` in the scratch directory against the original package.
- Consequence. Checking evaluated symbols for model name collisions can leave a silently frequency-independent result. The LO-limit check passes.
- Hint. Validate the held symbols before evaluation for every fixed intermediate or use hygienic placeholders.
- Resolution. The current proposal specifies held validation of fixed names, including existing values and the exact `w = 0` KPZ regression.

### E4 [major] A smooth regulator alone leaves the FlowRG runtime gate too slow

- Where. Acceptance in the initial round-two proposal, `tests/reference/JuliaRoundTrip.wl:9–10,55–59` and FlowRG `src/model.jl:150,172,197`.
- Evidence. Directly load the previously exported Jacobian and DE4plus files with Wetterich using the helper's `--compile=min -O0` flags. The default adaptive quadrature passed Jac2D. DE4plus exceeded the 90-second limit. With an eight-point Gauss–Legendre rule on `[0.05,4]`, both files gave finite etas and beta. See `repro-smooth-runtime.jl` and `repro-bounded-smooth-runtime.jl` in scratch.
- Consequence. A green release check with the old skip removed could be impractically slow. The original smoke check only requires finite values.
- Hint. Use the fixed-node numerical adapter smoke check and keep the independent pointwise comparison for accuracy.
- Resolution. The current proposal declares the tested bounded rule and keeps the separate pointwise comparisons.

### E5 [major] The generic decay check can reject a cancellation using a declared model coefficient

- Where. Frequency convergence in the initial round-two proposal, `Kernel/FrequencyIntegration.wl:152–160,193`.
- Evidence. For `Δ±=c0±i c1 w`, the common numerator for `w⁴/(Δ+Δ−)² - w²/(Δ+Δ−)` is `(1-c1²)w⁴-c0²w²`. The generic coefficient rules leave `c1` abstract. The model specialization `c1=c0=1` has decay `w^-2` and integral `−1/4` with the frequency measure. Run `repro-sampling-and-decay.wl`. This is a dispatch-seam counterexample.
- Consequence. Combining the terms before testing degree only solves cancellations visible to the abstract polynomial calculation.
- Hint. Resolve the surviving leading coefficients through the actual determinant and atom rules and require exact zeros.
- Resolution. The current proposal resolves surviving high powers to model expressions and tests the `c1=1` case.

## Minors

| ID | Where | Defect | Evidence | Resolution |
|---|---|---|---|---|
| E6 | REPAIRPLAN.md §2 and `Kernel/ExternalMomentum.wl:92,124,210` | Use the prescribed `F(0)=1` substitutions after the zero-momentum limit for the Ward check. | The existing NLO helper aborts on the synthetic row `(f(p²)-1) w²`. Applying the prescribed `f(0)=1` makes its zero-momentum value exactly zero. See `repro-ward-domain.wl`. This probe describes the helper contract. | Apply the existing normalization rules after zero-momentum substitution while keeping external frequency symbolic. |
