# the-arch-enemy — FrequencyIntegration.wl, round 1

Attacked base commit `1483644` and the repair worktree on 2026-12-11. Class code.
The scratch snapshot is `/tmp/frg-arch-de-code.4KGiG2`. The source SHA-256 begins `690251c99d2d`.

Verdict on the initial snapshot — 1 blocker, 2 majors, 0 minors, 0 nits.

## Attack surface

- Single-family rational residues, normalization and internal pole checks — full. A double root at `c0 = c2 = 1, c1 = 2` gave π/2 for the mixed denominator. Doubling the residue sum killed the independent scalar tadpole test. The negative-order public case exposed E2.
- Two-family and shifted residues, coincidence and frequency parity — full. For `Δ1=a+i v w` and `Δ2=b+i u (w+s)`, the independent simple residue gives `2π/(v b + u a - i s v u)` for the integral of `1/(Δ1 Conjugate[Δ2])`. The exact probe matched. The existing suite checks the coincidence and zero-shift limits and the even and odd decomposition. Held for polynomial numerators.
- DE convergence fallback, explicit coefficient resolution, and rejection of divergent terms — full. The sum `w²/(Δ+ Δ-²) + w²/(Δ+² Δ-)` gives a common numerator `2 c0 w²` and integrates to `π/c1³` for positive c0 and c1. The probe matched. Removing explicit model resolution killed the c1=1 regression. Removing the decay assertion killed the divergent-perturbation regression. Held.
- Mandatory samples, neglected-flow diagnostics, and coherence of entry atoms, regulator derivatives and determinant coefficients — full. The closure suite exercises equal and unequal regulator insertions and cold diagnostics. A fixed-family derivative mutation survived the initial tests, and two accepted nonrational ansätze exposed a causal-domain error. E1 and E3.
- Stage dispatch, named failures, and reporting — checklist. Literal mandatory zeros retain the sample-list shape. A missing diagnostic is represented explicitly and the closure suite checks its display. Held.

The scratch `FrequencyIntegrationTest` run passed 43/43 before the attacks.

## Findings

### E1 [blocker] Mandatory closure sampling can certify a piecewise flow on the wrong side of the causal boundary

- Where: initial `Kernel/FrequencyIntegration.wl:199–224`, the generic mandatory sampling path.
- Evidence: `cd /tmp/frg-arch-de-code.4KGiG2 && timeout 600 math -script causal-domain-probe.wl`. A two-scalar ansatz with masses 1 and c−1 has causal poles when c>1. A quartic term `u UnitStep[c-1] hbar h^3/6` gives a nonzero tadpole in that domain. All sampled c have magnitude below one, the required fixed-mass row reports `{0,0,0}`, and `CheckClosure` returns a Closure stage. At c=2 the two poles are i and direct integration of the projected row gives −1/2 for the chosen noise regulator. The same probe with second mass c and quartic factor `Abs[c]-c` shows the converse. The original implementation passes that case, whose flow vanishes throughout the causal domain c>0. The signed noncausal sampler rejects it.
- Consequence: The noncausal continuation argument requires rational dependence on the sampled model values. The supported ansatz parser also accepts piecewise coefficients.
- Hint: Guard the rational closure path or require causal samples for nonrational dependence.
- Resolution: The author added `FrequencyIntegration.nonRationalClosure`. Both examples now hit the named guard, and the patched scratch Closure tests pass 21/21.

### E2 [major] The public residues accept a negative numerator order with a pole on the real axis

- Where: `FrequencyIntegral` and `FrequencyIntegralFamilies`, initial `Kernel/FrequencyIntegration.wl:33–36,83–88`.
- Evidence: `cd /tmp/frg-arch-de-code.4KGiG2 && timeout 600 math -script negative-order-probe.wl`. Both public helpers return −π for n=−2 and `Δ±=1±i w`. The integrand is positive and has a nonintegrable (w^{-2}) pole at zero. Its one-sided integral from ε to ∞ is `1/ε−π/2+ArcTan[ε]`.
- Consequence: The public helpers accept inputs outside the contour derivation's polynomial domain and can report a finite answer for a divergent integral. The ordinary polynomial dispatcher supplies nonnegative orders.
- Hint: Document and enforce nonnegative numerator and pole orders before testing the infinity bound.
- Resolution: Both public residue helpers now check for nonnegative orders before checking decay. Regression tests exercise the negative numerator order in both helpers.

### E3 [major] The initial jet test leaves the sample assignment untested

- Where: `Kernel/FrequencyIntegration.wl:190–192,211–214` and initial `tests/unit/FrequencyIntegrationTest.wl:67–71`.
- Evidence: In a scratch copy, force every order-two jet to equal twice the squared order-one jet divided by the order-zero jet. The complete FrequencyIntegration and Closure test files still passed 43/43 and 20/20. The original test supplies handcrafted replacements after `deShapeJets`, independently of the sampler. Run `jet-sample-probe.wl` in the scratch original and the mutant named in `mut-jet-path`. The original sampler returned three nonzero exact samples for `r r''−2(r')²`; the mutant returned `{0,0,0}`.
- Consequence: An assignment that reintroduces the reciprocal-family identity could survive the initial regression tests.
- Hint: Exercise `deSampleValues` on this expression and require a nonzero result.
- Resolution: The author added a regression at the sampling seam.
