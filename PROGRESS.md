# Progress log

M0, the closure test, means reproducing published results before trusting the pipeline on new models. Both published
well-tempered models now go through stages 1–3 and reproduce arXiv:2009.01720, except one qualitative matter-era claim
for the Eq. 3.8 model (below). 24 tests pass, with no skips. No search has run yet.
Newest entries first. Paper links point to the physical PDF page. Jargon and symbols are defined in the [glossary](#glossary).
Each entry gives an approximate overall progress toward the finished project and paper. It is weighted
M0 10%, M1 15%, M2 35%, M3 15%, M4 10%, paper 15%. It measures work done; it does not promise that the search finds a model.

| Stage | State |
| --- | --- |
| 1a–1c symbolic (Λ cancels, degeneracy, non-degeneracy) | done, matches the paper |
| 1d canonicalize | not started (M2) |
| 2 background | done: integrator and pass/fail checks (matter era, attractor, Λ step, Λ scan) |
| 3 stability | done; α_M bound today left for M1 |
| 4 data | not started (M1) |

## 2026-11-28 · Stage 2 pass/fail checks and the Λ scan (not committed yet)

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

- Commit the stage 2 checks.
- Stage 2 settings for candidates in M2: starting points, deadline and matter-era span. A realistic matter era spans far
  more than the factor of 10 in time used here.
- Fix the numerical floor before scanning models whose φ̇ decays on shell, like Eq. 3.8. Either work in variables measured
  relative to the Λ-cancelling solution, or use higher precision (mpmath).
- Condition 4 should test the Planck-mass shift by Λ (MΛ/|λ³| in the Sec. 5 model), not only α_M today.
- SciPy prints harmless overflow warnings from its numerical Jacobian (atol = 1e-30). An analytic Jacobian would remove them.
- M1:
  - the α_M bound today, from limits on Ġ/G;
  - stage 4 data loaders;
  - a null test: fit mock ΛCDM data and check that nothing is "discovered";
  - a random-search control: how often random models improve the fit by chance.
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
- **α functions** (Bellini & Sawicki): dimensionless functions of time that summarise how a background affects perturbations.
  - α_M = d ln M*²/d ln a: how fast the Planck mass runs.
  - α_B ("braiding"): kinetic mixing between the scalar and the metric.
  - α_K ("kineticity"): the scalar's own kinetic term.
  - α_T: the excess speed of gravitational waves. It is 0 here because G4 depends only on φ and G5 = 0.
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
