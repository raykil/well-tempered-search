# well-tempered-search

AI-agent search for new **well-tempered self-tuning** scalar–tensor models that cancel an arbitrary
vacuum energy (the "old" cosmological constant problem, at classical level) and survive stability and data tests.

Planning doc: https://claude.ai/artifact/AvbUuhkghbnPN1oggFx3cS

## The question

Find shift-symmetric Horndeski theories with K(φ,X), G3(φ,X), G4(φ), G5 = 0 (so c_T = 1) that satisfy:

1. **Self-tuning** – on de Sitter H = H_c the Friedmann constraint depends explicitly on φ or φ̇, and the
   space–space Einstein and scalar equations are degenerate, so H_c is independent of the bare Λ.
2. **Matter survives** – radiation and matter eras (H ≈ 2/(3t)), then approach to H_c; survives a step in Λ.
3. **Stability** – no-ghost and Laplace conditions along the whole history, including the attractor.
4. **Bounded Planck mass** – within local bounds on the time variation of G.
5. **Data** – DESI DR2 BAO + supernovae at least as good as ΛCDM (ΔAIC ≤ 0); later perturbations.

A "yes" is a new classical model. It does **not** settle quantum stability of the tuning.

## Pipeline

| Stage | Check | Tool |
| --- | --- | --- |
| 0 | Generate (K, G3, G4) ansätze | LLM proposers / solver |
| 1a–1d | Λ cancels · degeneracy · non-degeneracy · canonicalize | SymPy, mpmath |
| 2 | Background: matter era, attractor, Λ step, Λ/H_c² scan | SciPy |
| 3 | Stability: no-ghost, Laplace, α_M bound | NumPy |
| 4 | DESI DR2 BAO + SNe, AIC/BIC, mock null test | Cobaya or custom |
| 5 | Perturbations, Solar System | hi_class |

Only deterministic code decides pass/fail. Every failure is logged to `agents/memory/tried.jsonl`.

## Milestones

- **M0 closure test** – stages 1–3 reproduce Appleby & Linder (2020) [arXiv:2009.01720]: known models pass,
  known non-examples fail (`tests/test_closure.py`).
- **M1** – fit the published well-tempered models to DESI DR2 + SNe.
- **M2** – agent search for new solution families.
- **M3** – bounded Planck mass *and* full stability.
- **M4** – perturbations, Solar System, theorist review.

## Layout

```
wtsearch/        verifier stages (deterministic code only)
agents/prompts/  role prompts: proposer, solver, critic, librarian
agents/memory/   log of every ansatz tried and why it failed
data/            datasets (not committed; see data/README.md)
literature/      reading list and notes
tests/           closure tests on published models
runs/            run outputs (git-ignored)
```

## Setup (on the Mac)

```bash
cd ~/well-tempered-search
conda env create -f environment.yml
conda activate wtsearch
pip install -e .
pytest            # closure tests are skipped until stage 1 is implemented
```
