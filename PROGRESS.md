# Progress log

M0, the closure test, means reproducing published results before trusting the pipeline on new models. Both published
well-tempered models now go through stages 1–3 and reproduce arXiv:2009.01720, except one qualitative matter-era claim
for the Eq. 3.8 model (below). 33 tests pass, with no skips. No search has run yet.
Newest entries first. Paper links point to the physical PDF page. Jargon and symbols are defined in the [glossary](#glossary).
Each entry gives an approximate overall progress toward the finished project and paper. It is weighted
M0 10%, M1 15%, M2 35%, M3 15%, M4 10%, paper 15%. It measures work done; it does not promise that the search finds a model.

| Stage | State |
| --- | --- |
| 1a–1c symbolic (Λ cancels, degeneracy, non-degeneracy) | done, matches the paper |
| 1d canonicalize | not started (M2) |
| 2 background | done: integrator and pass/fail checks (matter era, attractor, Λ step, Λ scan) |
| 3 stability | done, including the Ġ/G bound today |
| 4 data | done: likelihoods, fits of the published models, mock null test and random-search control |

## 2026-11-28 · M1 finished: the Ġ/G bound today (condition 4)

**Overall: ~24%.** M1 is about 95% done. Only optional leftovers remain: a posterior for the M = 0 model and more
Dovekie mocks. Next is M2, the agent search, which needs Fable.

**Idea.** Newton's G is set by the effective Planck mass, G ∝ 1/M*². A running Planck mass therefore makes G drift, at
the rate Ġ/G = −α_M H. Lunar laser ranging (LLR) constrains that drift today. It gives Ġ/G = (−5.0 ± 9.6)×10⁻¹⁵ yr⁻¹
([Biskupek, Müller & Torre, arXiv:2012.12032, Table 1](https://arxiv.org/pdf/2012.12032v1#page=7)). With
H0 = 68 km/s/Mpc = 7.0×10⁻¹¹ yr⁻¹, this means −2×10⁻⁴ ≲ α_M ≲ 3.5×10⁻⁴ today, at 2σ. Appleby & Linder only ask for
α_M ≲ 1 ([App. A](https://arxiv.org/pdf/2009.01720v1#page=19)), so LLR is far tighter.
- `stage3_stability.gdot_today_ok(theory, params, sol)` evaluates α_M at the last point of a run, which is today in the
  stage 4 runs. It passes if Ġ/G is within 2σ of the LLR value.
- **Test:**
  - The Fig. 3 run ends with α_M ≈ 2×10⁻¹¹ and passes.
  - The Eq. 3.8 matter run ends with α_M ≈ 0.97 and fails.
  - The Sec. 5 model at M = 0, and every random-control model, has a constant G4, so α_M = 0 exactly.
- **Caveats:**
  - **Local G:** the check assumes that the G measured locally follows 1/M*². That holds when the scalar's fifth force is
    screened near the Earth and Moon. An unscreened model would also need the scalar-exchange factor.
  - **Error convention:** the paper does not say whether ± is 1σ. Reading it as 1σ gives the looser bound.
  - **Only today:** condition 4 in full also needs the Planck-mass shift by Λ (open item).
  - **h:** h is fixed at 0.68, and the bound on α_M scales as 1/h.
- 33 tests pass.

## 2026-11-28 · M1 random-search control: is the improvement special to well-tempering?

**Overall: ~23%.** M1 is about 85% done. What is left is optional: a posterior for the M = 0 model and more Dovekie mocks.

**Idea.** The null test showed the data really do contain a feature that ΛCDM misses. This control asks the
complementary question: does well-tempering capture that feature better than any model with the same freedom would? We draw
random models from our grammar that are *not* well-tempered. Each is fitted exactly like the M = 0 model, with the same
free parameters (Ω_m, s, φ̇_i), the same start point and the same data (DESI BAO + DES-Dovekie). The idea is the same
as CosmoAgent's random-search baseline.
- `wtsearch/stage0_random.py` defines the random family; the Sec. 5 model at M = 0 is one member. Each random model keeps
  G4 = M_pl²/2, the tadpole −λ³φ and the s/√X term in G3, and adds:
  - with probability 1/2, a random power X^p in K;
  - a random G3 term, ln X or a power, in place of the well-tempered ln X.
  
  Coefficients are ±10^U(−2,2) in units of the M = 0 best fit.
- `scripts/m1_random_control.py` ran 110 models (35 min on 11 cores).

| Random models (110) | Count |
| --- | --- |
| Fit found (the run reaches today with z ≥ 2.4 covered) | 58 |
| Δχ² ≤ −6.0, as good as the well-tempered fit to within 0.1 | 43 (39%) |
| Δχ² ≤ −6.08, i.e. better than the well-tempered fit | 16 (15%); best −8.14 |
| Those 16 also stable at z ≤ 3 / over the whole run | 9 / 0 |
| Better than −6.08: random ln X (well-tempered-like) vs random power in G3 | 5 of 26 vs 11 of 84 |

- **Well-tempering is not what improves the fit.**
  - The models split cleanly: those found either reach Δχ² ≈ −6 or stay ΛCDM-like (Δχ² > −3).
  - Well-tempered and non-well-tempered G3 terms succeed at similar rates.
  - So the gain comes from the generic behaviour of this family (the tadpole plus s/√X braiding, with tuned φ̇_i):
    dark energy that fades in the recent past, the same trend w0wa captures.
- **Null test and control together:** the data prefer fading dark energy at roughly 2–2.6σ, many flexible scalar models
  fit it, and well-tempering adds nothing on top. For the search, ΔAIC therefore will not single out well-tempered
  candidates. The theory conditions (fine-tuning, stability, Planck mass) must do that.
- **Stability:** no random model is stable over its whole run, and neither is the well-tempered best fit. It has a small
  gradient instability, c_s² ≈ −2e-4 at z = 400, which disappears by z ≈ 43. The earlier entry said "stable" because I
  checked only z ≤ 5; it is now corrected.
- **Cross-check:** CosmoAgent's ΛCDM reference for DES-SN + DESI DR2, χ² = 1645.28 with N = 1833
  ([arXiv:2610.16536, App. F](https://arxiv.org/abs/2610.16536)), matches ours exactly.
- **Caveats:**
  - The rates depend on the coefficient prior, as in CosmoAgent.
  - 52 of the 110 models failed to integrate and count as failures.
  - Only the Dovekie combination was run.

## 2026-11-28 · M1 null test: is the M = 0 improvement a fluke? (6c738d1 + user commit)

**Overall: ~20%.** M1 is about 70% done; the random-search control and a posterior are left.

**Idea.** A model with extra parameters always fits noise a little better, and a knife-edge fit might find a deep dip
by chance. To measure this, we simulate datasets in which ΛCDM is true and run the exact same fit on each. Each mock is the
ΛCDM best fit to the real data plus noise drawn with the real covariance. The fraction of mocks that improve as much as
the real data is the p-value. This is the toy-Monte-Carlo significance familiar from HEP.

- Code:
  - `stage4_data.mock` draws the noise; a test checks that the mock χ² at the true model averages to the number of measurements.
  - `null_delta_chi2` runs one mock.
  - `scripts/m1_null_test.py` runs 300 mocks in parallel (about 10 min on 11 cores).
- **Calibration with w0wa.** It nests ΛCDM with 2 extra parameters, so Wilks' theorem predicts a mean Δχ² of −2. We get
  −1.7 (Dovekie) and −1.95 (Pantheon+), and its tail probabilities roughly match χ²₂. So the mocks and fits behave as expected.

| SN sample (+ DESI BAO) | Mocks | Δχ² on real data | Mock mean / median | Mock 5% quantile | p-value |
| --- | --- | --- | --- | --- | --- |
| DES-Dovekie | 200 | −6.08 | −0.87 / −0.47 | −3.16 | 0.005 (1 mock), ~2.6σ |
| Pantheon+ | 100 | −4.72 | −1.06 / −0.45 | −3.95 | 0.04 (4 mocks), ~1.8σ |

- When ΛCDM is true, the M = 0 model usually gains less than 1 in χ², so the gain on real data is rare. The Dovekie p-value
  rests on a single mock and is uncertain by a factor of a few.
- This is about as strong as w0wa's preference on the same data (mock p = 0.01 for Dovekie). So the model is picking up
  the same evolving-dark-energy signal DESI reports, not a pure fluke.
- This frequentist test ignores how tiny the good parameter region is. BIC (+9), which penalises parameter volume, still
  favours ΛCDM, and a full Bayesian evidence would punish the fine-tuning even more.
- This is not yet a data claim: CLAUDE.md also requires a random-search control.

## 2026-11-28 · M1 fits of the published models (6c738d1)

**Overall: ~18%.** M1 is about 55% done: best fits and AIC/BIC are in hand, but the null test, the random-search control
and a full posterior are not.

**Idea.** The question is whether the published well-tempered models describe the late universe as well as ΛCDM.
Fitting them at a realistic Λ (~1e120 in Planck units) is impossible numerically, but a symmetry makes it unnecessary.
- **Shifting φ by a constant moves Λ into other constants, exactly** (SymPy tests for both models). So we can fit at Λ = 0:
  - Sec. 5 model: M_pl² → M_pl² + MΛ/|λ³|.
  - Eq. 3.8 model: M_pl² → M_pl² + Λ/(6H_c²) and k → k − Λ/(3H_c²).
- **Eq. 3.8:** its Planck-mass shift does not depend on M, so a realistic Λ always makes gravity absurdly weak (the
  App. C runaway). It also failed the stage 2 matter era, so by pipeline rule it is not fitted.
- **Sec. 5:** a realistic Λ needs MΛ/|λ³| ≪ M_pl², which means M → 0. At M = 0 the model is the original
  [arXiv:1805.00470](https://arxiv.org/abs/1805.00470) model: Λ drops out completely, and the Planck mass cannot run,
  so condition 4 holds automatically.
- **How the fit works:** "today" is set where Ω_m = ρ_m/(3M*²H²) reaches a fitted value. This plays the role of ΛCDM's Ω_m.

| Model (free shape parameters) | SN sample | χ²_min | Δχ² | ΔAIC | ΔBIC |
| --- | --- | --- | --- | --- | --- |
| ΛCDM (Ω_m) | DES-Dovekie | 1645.28 | 0 | 0 | 0 |
| Sec. 5 as published (Ω_m) | DES-Dovekie | 1645.28 | 0.00 | 0.00 | 0.00 |
| Sec. 5 at M = 0 (Ω_m, s, φ̇_i) | DES-Dovekie | 1639.20 | −6.08 | −2.08 | +8.95 |
| w0wa (reference, not well-tempered) | DES-Dovekie | 1638.12 | −7.16 | −3.16 | +7.87 |
| ΛCDM (Ω_m) | Pantheon+ | 1416.14 | 0 | 0 | 0 |
| Sec. 5 as published (Ω_m) | Pantheon+ | 1416.14 | 0.00 | 0.00 | 0.00 |
| Sec. 5 at M = 0 (Ω_m, s, φ̇_i) | Pantheon+ | 1411.42 | −4.72 | −0.72 | +10.04 |

All fits also use DESI DR2 BAO, with h·r_d and the SN offset free in every model.

- **As published, Sec. 5 is indistinguishable from ΛCDM.** Today falls in the loitering phase (H0 ≈ 120 H_c), whose
  energy acts as a cosmological constant. The observed dark energy is then set by the loitering scale, H ∝ |s|^{1/2},
  not by H_c.
- **At M = 0 there is a second regime, and the data mildly prefer it.**
  - Today sits in the final approach to the well-tempered vacuum (H0 ≈ 2.85 H_c).
  - The dark energy density has fallen ~20% since z = 3 (w > −1). This is the trend behind DESI's w0wa preference, and
    the fit gets most of w0wa's Δχ².
  - It has no ghost along the run. It is Laplace-stable from z ≈ 43 on, but slightly unstable before that
    (c_s² ≈ −2e-4 at z = 400). *Corrected in the random-control entry: this first said "stable", from checking only z ≤ 5.*
  - **But it is fine-tuned:** a 0.02% change in φ̇_i (at z ≈ 400) raises χ² by more than 1000. The approach must be
    tuned to happen now, which is a coincidence problem. A coarse grid missed this region entirely.
- **Verdict so far:** ΔAIC is −2.1 (Dovekie) and −0.7 (Pantheon+), weak at best. ΔBIC of +9 to +10 favours ΛCDM.
  No well-tempered model beats ΛCDM convincingly.
- **Caveats:**
  - These are best fits (Nelder–Mead), not posteriors.
  - There is no mock null test yet. A knife-edge improvement is exactly what look-elsewhere effects produce.
  - The runs start matter-only at z ≈ 400.
- Code: `stage4_data.expansion` turns a stage 2 run into E(z), `fit` returns χ²_min, AIC and BIC, and `bao_chi2` now
  minimises over h·r_d analytically.
- Tests: the two shift identities, Λ-independence of E(z) at M = 0 (Λ = 0, 1, 1e8), published ≈ ΛCDM, and the M = 0
  best fit with its fine-tuning. 31 tests pass.

## 2026-11-28 · Stage 4 likelihoods: DESI DR2 BAO and supernovae (6c738d1)

**Overall: ~12%.** M0 is done, and M1 is about 20% done: the data and likelihoods are in place, but the well-tempered fits
are not.

**Idea.** M1 fits the published well-tempered models to data. Before we trust our likelihood code on them, it must
reproduce the published ΛCDM results, the same closure logic as M0. Only the background expansion enters, through
E(z) = H(z)/H0.
- **BAO** (baryon acoustic oscillations): a sound wave in the early plasma left a preferred galaxy separation, r_d ≈ 150 Mpc.
  It is a standard ruler, so DESI measures distances in units of r_d:
  - D_M, the comoving distance, ∝ ∫dz/E;
  - D_H = c/H(z);
  - D_V, a combination of the two.
  
  Without an early-universe prior, only the product h·r_d is measured (h = H0/100 km/s/Mpc).
- **Supernovae** (SNe Ia): standard candles. Their magnitudes give the luminosity distance up to an unknown constant
  offset (the absolute magnitude together with H0), so only the shape of E(z) is tested.

What was done:
- `data/fetch.sh` downloads the data, pinned to fixed commits (see `data/README.md`): DESI DR2 BAO (13 points),
  DES-Dovekie (the recalibrated DES 5-year sample, 1820 SNe) and Pantheon+ (1590 SNe at z > 0.01).
- `stage4_data.py` follows Cobaya's conventions, the code DESI and DES themselves use. The SN offset is removed
  analytically. That is equivalent to fitting it, so each SN fit has only Ω_m left.
- `tests/test_data.py` checks flat ΛCDM posteriors against the published ones. Means must agree within 0.2σ and widths within 5%.

| Data | Ours | Published |
| --- | --- | --- |
| DESI DR2 BAO, Ω_m | 0.2978 ± 0.0086 | 0.2975 ± 0.0086 ([Eq. 17, p. 20](https://arxiv.org/pdf/2503.14738v2#page=20)) |
| DESI DR2 BAO, h·r_d (Mpc) | 101.52 ± 0.74 | 101.54 ± 0.73 |
| DES-Dovekie, Ω_m | 0.3308 ± 0.0153 | 0.330 ± 0.015 ([abstract](https://arxiv.org/abs/2511.07517)) |
| Pantheon+, Ω_m | 0.3323 ± 0.0182 | 0.334 ± 0.018 ([abstract](https://arxiv.org/abs/2202.04077)) |

- 27 tests pass. The data tests skip if `data/fetch.sh` has not been run.

## 2026-11-28 · Stage 2 pass/fail checks and the Λ scan (6535388)

**Overall: ~10%.** M0 is essentially done: stages 1–3 run on both published models with no skipped tests. The
numerical-floor fix carries over to later milestones.

**Idea.** Until now, stage 2 could only integrate a model. A search needs yes/no verdicts computed by code. These cover the
background part of README condition 2: a GR-like matter era, an approach to H_c from many starting points, and the same
behaviour whatever Λ is.

- `stage2_background.py` adds:
  - `matter_era`: start matter-dominated (the Fig. 3 setup) and pass if H·t stays within 1% of 2/3 over a factor of 10 in time.
    The Sec. 5 model passes (0.2% off). The Eq. 3.8 model fails, already 14% off at 2 t_i, as found in the entry below.
  - `attracts`: pass if every starting point reaches H_c by a set time, with the Friedmann constraint held to 1e-8 Λ.
    Running it across many decades of Λ is the Λ scan.
  - `reaches`, the stop-at-H_c event, moved from the tests into the module.
- **Λ scan of the Sec. 5 model** (start at H_i = 10 H_c, deadline 10/H_c; the universe is about 1/H_c old):
  - With M = 0, H_c is reached at the same time, H_c t ≈ 1.2, for Λ = 1e-2 to 1e12 (Λ/H_c² = 1e8 to 1e22).
  - With M = 1, the approach slows in proportion to Λ once Λ ≳ 1e5. It takes H_c t ≈ 740 at Λ = 1e6 and ~1e5 at
    Λ = 1e8. The Friedmann residual stays at machine precision, so this is physics, not numerics.
  - **Why, proven in SymPy:** the shift φ → φ − Λ/λ³ removes Λ from every equation except one, where the Planck mass
    becomes M_pl² + MΛ/|λ³|. The tadpole −λ³φ is what absorbs Λ, and because φ also sets the Planck mass, Λ leaks into it.
    So the model tunes Λ away only while MΛ/|λ³| ≪ M_pl². With M = 0 the shift removes Λ completely, so that scan mainly
    checks that the code keeps precision with φ up to 1e12.
  - The paper hints at this ("Hierarchical mass scales can appear in observed quantities",
    [Sec. 5.1, p. 14](https://arxiv.org/pdf/2009.01720v1#page=14)) but does not quantify it.
- New tests: `test_matter_era_check`, `test_lambda_only_shifts_planck_mass` (the SymPy proof) and `test_lambda_scan`.
  The Fig. 2 test now goes through `attracts`.

## 2026-11-28 · Linear G4 + K model (Eq. 3.8) through stages 2–3 (e49380a)

**Overall: ~9%.** M0 is about 90% done; the commit and the Stage 2 pass/fail checks are left.

**Idea.** [Eq. 3.8](https://arxiv.org/pdf/2009.01720v1#page=7) is the simplest well-tempered model. Its Planck mass is
M*² = M_pl² + Mφ, it has no G3, and its K is built so that Λ cancels. App. C of the paper already shows the model is not
viable because its Planck mass runs away. It is still a second known answer for testing our stage 2 (background) and
stage 3 (stability) code.

We use the Sec. 5 units (see glossary). The constant k enters K's kinetic term as M²X/(k − 2A), so k > 2A keeps that term
positive, which means no ghost ([App. A, p. 20](https://arxiv.org/pdf/2009.01720v1#page=20)). A grows to about Λ/(9H_c²)
(see below), so we need k > 2Λ/(9H_c²) ≈ 2.2e9. We take k = 3e9.

- Reproduced in tests ([App. C, p. 22](https://arxiv.org/pdf/2009.01720v1#page=22)):
  - On shell, 3H_c√(k − 2A) relaxes as e^{−3H_c t} to the constant fixed by Eq. C.8, to within 1e-9 (Eq. C.7).
  - As a result, M*² → 2M_pl²/3 + Λ/(9H_c²) ≈ 1e5 M_pl², to within 1e-6 (Eq. C.9). Gravity ends up 1e5 times weaker here,
    and far weaker for a realistic Λ. This runaway Planck mass is why the model fails condition 4.
  - Starting from faster expansion (H_i = 3 and 30 H_c), it settles at H_c with no ghost and no Laplace instability on the way.
  - Our no-ghost expression equals [Eq. A.9](https://arxiv.org/pdf/2009.01720v1#page=20) at r = 0 exactly.
- **Not reproduced: the matter era.** App. C says the model "responds appropriately to dust", which means H·t ≈ 2/3 as in GR,
  but it gives no parameters. We used the Fig. 3 setup, where matter dominates at the start (ρ_m,i = 3M_pl²H_i²).
  - By t = 10 t_i, A reaches about M_pl², so the Planck mass has already doubled.
  - H·t sits near 0.51 instead of 2/3. The run still stays stable and reaches H_c.
  - The result is the same for k = −1e10, 3e9, 1e11 and 1e13, and for M_pl = 1e2, 1e3 and 1e4. So the cause is the model
    itself: App. C's Planck-mass growth already starts during the matter era.
  - We wrote no test for this, because the paper makes no quantitative claim.
- **Numerical floor.** On shell, the φ terms cancel Λ almost exactly, and only the small remainder drives the evolution.
  Once φ̇ ≲ 1e-3, that remainder is ~1e-9 of the cancelling terms. The solver's step size then collapses, and runs past
  H_c t ≈ 5 take minutes, so the tests stop at H_c t = 4. CLAUDE.md warns that numerics cannot reach Nature's
  Λ/H_c² ~ 1e120. The problem already appears at our 1e10.

## 2026-11-28 · Stage 3 stability (e49380a)

**Idea.** A background solution can look fine yet be useless if small fluctuations around it blow up. Stage 3 checks two
conditions at every time step of a stage 2 run: no ghost and no Laplace instability. The paper writes both in terms of
the α functions, which summarise a Horndeski model's effect on perturbations in a few functions of time.

- `stage3_stability.py` contains:
  - α_M, α_B and α_K from [Eqs. A.1–A.4](https://arxiv.org/pdf/2009.01720v1#page=19);
  - the no-ghost condition, [Eq. A.7](https://arxiv.org/pdf/2009.01720v1#page=20), and the Laplace condition;
  - `stability()`, which evaluates both conditions along a stage 2 run.
- **Deviation from the paper.** The paper's Laplace condition, [Eq. A.10](https://arxiv.org/pdf/2009.01720v1#page=20), is the
  general formula of [Bellini & Sawicki Eq. 3.13](https://arxiv.org/abs/1404.3713) evaluated on exact de Sitter (Ḣ = 0) with no matter.
  - Away from de Sitter it is missing the term −(2Ḣ + (ρ+P)/M*²)/H², where ρ and P are the total energy density and pressure.
  - As written, A.10 gives c_s² = 0 for quintessence, which should have c_s² = 1.
  - We use the full formula, which reduces to A.10 on de Sitter. We rewrite the extra term with the Ḣ field equation.
- `run_background` now also returns `sol.ydot`, since the Laplace condition needs φ̈.
- `tests/test_stability.py` reproduces:
  - the α functions of the Sec. 5 model ([Eqs. 5.11, 5.12, 5.14](https://arxiv.org/pdf/2009.01720v1#page=16)) and
    [Eq. A.8](https://arxiv.org/pdf/2009.01720v1#page=20), exactly;
  - the late-time Laplace window ([Sec. 5.4](https://arxiv.org/pdf/2009.01720v1#page=17)): the Sec. 5 model stays stable at
    late times only if λ³ ∈ [−3, 21] H_c²M;
  - the Fig. 1 run ([Secs. 5.1–5.2](https://arxiv.org/pdf/2009.01720v1#page=14)): it is ghost-free throughout, and Laplace-stable
    at the start but unstable at the end. That is expected, since its λ³ = −1e10 H_c²M lies far outside the window;
  - a control that is not in the paper: k-essence with K = X + cX² has the known c_s² = (1+2cX)/(1+6cX). This tests the
    off-de-Sitter term that A.10 lacks.
- Fig. 3 matter-era run (checked by hand, not a test): it is ghost-free throughout. It stays Laplace-stable until H reaches H_c
  at H_c t ≈ 1235, then becomes unstable, as the paper expects for |λ³| ≫ H_c²M.

## 2026-11-27 · Λ step (bc52ed2)

- `lambda_step` (smooth tanh) and `survives_lambda_step` added to stage 2.
- Test reproduces [arXiv:1805.00470 Fig. 4](https://arxiv.org/pdf/1805.00470v1#page=13): Λ goes from 1e6 to 1e4, H dips by about 0.8e-5, then returns to H_c.
- Controls: flipping the sign of s leaves H stuck 18% below H_c; flipping both s and λ³ makes the 2×2 system singular.

## 2026-11-26 · Stage 2 background (753d33f)

- `run_background` integrates Eqs. 2.3–2.4 with dust and radiation ([Eqs. 5.15–5.16](https://arxiv.org/pdf/2009.01720v1#page=17)).
  The Friedmann constraint fixes φ_i and is kept as a residual check.
- Reproduces [Fig. 1](https://arxiv.org/pdf/2009.01720v1#page=15) (exact de Sitter), [Fig. 2](https://arxiv.org/pdf/2009.01720v1#page=16)
  (30 random starts all reach H_c) and [Fig. 3](https://arxiv.org/pdf/2009.01720v1#page=18) (matter era, then H_c at H_c t ≈ 1.2e3).
  It also passes the GR radiation limit H = 1/(2t).

## 2026-11-26 · Field equations from the action (0f5681f)

- `field_equations` holds [Eqs. 2.2–2.4](https://arxiv.org/pdf/2009.01720v1#page=4) off shell; F, Y, Z, C, D are read off them.
- `test_field_equations.py` derives them from the action ([Eq. 2.1](https://arxiv.org/pdf/2009.01720v1#page=3)) by
  minisuperspace Euler–Lagrange in SymPy and checks they match.

## 2026-11-26 · Stage 1 symbolic checks (f4a0275)

- Degeneracy [Eq. 2.11](https://arxiv.org/pdf/2009.01720v1#page=5), Λ cancellation Eq. 2.12 and non-degeneracy Eqs. 2.13–2.14.
- Closure verdicts match the paper for 5 models. Two pass: the linear G4 + K model (Eq. 3.8) and the Sec. 5 model.
  Three fail: G4(φ) alone, no G4(φ) with no G3(X), and g = rM. The last is degenerate but fails Eq. 2.12
  ([Table 1](https://arxiv.org/pdf/2009.01720v1#page=12), [App. B](https://arxiv.org/pdf/2009.01720v1#page=21)).

## 2026-11-26 · Skeleton (739902b)

Repo layout, agent role prompts, literature PDFs and planning doc.

## Open items

- M1 leftovers (optional): a posterior for the M = 0 model, and more Dovekie mocks, since p = 0.005 rests on one mock.
- Before M2: since data fits cannot separate well-tempered candidates, rank them by the theory conditions. One way is to
  add the early-time Laplace check and a fine-tuning measure, such as the χ² sensitivity to φ̇_i, as stage 3 and 4 outputs.
- Before claiming the first DESI DR2 fit of a well-tempered model, check arXiv (Appleby, Linder, Bernardo).
- Stage 2 settings for candidates in M2: starting points, deadline and matter-era span. A realistic matter era spans far
  more than the factor of 10 in time used here.
- Fix the numerical floor before scanning models whose φ̇ decays on shell, like Eq. 3.8. Either work in variables measured
  relative to the Λ-cancelling solution, or use higher precision (mpmath).
- Condition 4 should test the Planck-mass shift by Λ (MΛ/|λ³| in the Sec. 5 model), not only α_M today.
- SciPy prints harmless overflow warnings from its numerical Jacobian (atol = 1e-30). An analytic Jacobian would remove them.
- Stage 1d canonicalize (M2): map equivalent models, for example ones related by a field redefinition, to a single form.
  `agents/memory/tried.jsonl` is still empty because no search has run.

## Glossary

- **Λ**: the bare vacuum energy density (QFT zero-point energy, phase transitions, ...). In GR it sets H = √(Λ/3)/M_pl.
  For a Planck-scale Λ, that overshoots the observed dark energy density by ~120 orders of magnitude. This is the
  cosmological constant problem.
- **a, H, Ḣ**: a is the scale factor (the size of the universe), H = ȧ/a is the expansion rate, and Ḣ is its time derivative.
  The subscript i means initial.
- **H_c**: the small late-time expansion rate a model is built to reach, whatever Λ is. It plays the role of today's dark energy.
- **de Sitter**: constant H (Ḣ = 0), so a ∝ e^{Ht}.
- **Matter (dust) and radiation eras**: in GR, a ∝ t^{2/3} (H·t = 2/3) and a ∝ t^{1/2} (H·t = 1/2). A viable model must
  reproduce both.
- **Self-tuning**: a scalar φ absorbs Λ, so the expansion no longer feels it. **Well-tempered** (Appleby & Linder):
  self-tuning that ends in de Sitter at H_c instead of in flat space.
- **Horndeski**: the most general theory of the metric plus one scalar whose equations of motion stay second order.
  It has four free functions of φ and X:
  - K: kinetic terms and potential;
  - G3: multiplies □φ;
  - G4: multiplies the Ricci scalar, so it sets the Planck mass;
  - G5: set to 0 here.
- **X = φ̇²/2**: the kinetic variable −½∂_μφ∂^μφ on a homogeneous background.
- **M_pl, M*², A**: M_pl is the reduced Planck mass. The effective Planck mass is M*² = 2G4 = M_pl² + A(φ), and Newton's G ∝ 1/M*².
  A runaway Planck mass (M*² ≫ M_pl²) switches gravity off, which bounds on Ġ/G forbid (README condition 4).
- **Friedmann constraint**: the 00 Einstein equation. It has no second time derivatives, so it constrains the initial data:
  given H_i and φ̇_i, it fixes φ_i.
- **Degeneracy** (stage 1): on de Sitter at H_c, the space–space Einstein equation and the scalar equation become the same
  equation. This is what lets φ absorb any Λ while H stays at H_c.
- **On shell** (in this log): on the self-tuning solution H = H_c, with φ already cancelling Λ.
- **Attractor**: a solution that many different starting conditions converge to.
- **Loitering**: H hovers at an intermediate value for many Hubble times before falling to H_c (Fig. 3).
- **Λ scan**: rerunning one model with many values of Λ to check that H_c, and the approach to it, do not change.
- **Tadpole**: a term linear in the field, here the potential −λ³φ (the same meaning as in QFT).
- **ΛCDM**: the standard cosmological model, a cosmological constant plus cold dark matter. Ω_m is today's matter density
  as a fraction of the critical density 3M_pl²H0².
- **w, w0wa**: w = P/ρ of the dark energy; w = −1 is a cosmological constant, and w > −1 means its density falls with time.
  w0wa (CPL) is the fit w(a) = w0 + wa(1 − a) that DESI uses to test evolving dark energy.
- **Mock / null test**: simulated data drawn from a model assumed true (here ΛCDM), used to measure how often a fit
  improves by chance. It is the cosmology version of toy Monte Carlo.
- **Random-search control**: fit models drawn at random from the same grammar, with the same procedure, to see whether
  the model of interest does better than chance would.
- **Coincidence problem**: why a transition between eras happens to occur now, of all times.
- **AIC, BIC**: model comparison scores, χ²_min + 2k and χ²_min + k ln N, for k fitted parameters and N data points.
  Lower is better; both penalise extra parameters, like a look-elsewhere correction.
- **α functions** (Bellini & Sawicki): dimensionless functions of time that summarise how a background affects perturbations.
  - α_M = d ln M*²/d ln a: how fast the Planck mass runs.
  - α_B ("braiding"): kinetic mixing between the scalar and the metric.
  - α_K ("kineticity"): the scalar's own kinetic term.
  - α_T: the excess speed of gravitational waves. It is 0 here because G4 depends only on φ and G5 = 0.
- **Ġ/G, LLR**: the fractional drift of Newton's G per year. Lunar laser ranging (LLR) times laser pulses bounced off
  reflectors on the Moon, and a drifting G would show up in the Moon's orbit over the 50 years of data.
- **Screening**: a nonlinear effect that hides the scalar's extra force near dense bodies such as the Earth. In Horndeski
  models it comes from terms like G3(X) (the Vainshtein mechanism), so local tests see GR with G ∝ 1/M*².
- **Ghost**: a physical mode with a wrong-sign kinetic term, so it carries negative energy and the vacuum is unstable.
  This is not a Faddeev–Popov ghost. The no-ghost condition is α_K + 3α_B²/2 ≥ 0.
- **Laplace (gradient) instability**: the sound speed squared c_s² is negative, so ω² = c_s²k² < 0 and short-wavelength
  perturbations grow exponentially.
- **Quintessence**: a canonical scalar with a potential, which has c_s² = 1. **k-essence**: a scalar with a non-canonical
  kinetic term K(X).
- **Model parameters**:
  - M: sets A = Mφ;
  - k: the constant in K of the Eq. 3.8 model;
  - λ³: the coefficient of the linear potential −λ³φ in the Sec. 5 model;
  - s: a G3 coefficient in the Sec. 5 model.
- **Units (Sec. 5)**: Λ = 1, H_c = 1e-5, M_pl = 1e2, M = 1. In these units GR would give H ≈ 580 H_c.
  Here Λ/H_c² = 1e10, compared with ~1e120 in Nature.
