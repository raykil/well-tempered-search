# Instructions for Claude Code sessions in this repo

- Goal and conditions: see README.md. Planning doc: https://claude.ai/artifact/AvbUuhkghbnPN1oggFx3cS
- **Code decides, never an LLM.** A candidate passes a stage only if code in `wtsearch/` says so.
  LLM derivations count only after SymPy reproduces them.
- **Closure test first.** Do not run any search (M2+) until `tests/test_closure.py` passes without skips.
- **Conventions come from the paper.** Equations, signs and the Λ convention are taken from
  Eqs. 2.10–2.14 and Appendix A of Appleby & Linder, arXiv:2009.01720. Formulas in this repo that were
  transcribed from a summary are marked `VERIFY`; check them against the paper before relying on them.
- Log every tried ansatz to `agents/memory/tried.jsonl`: one JSON object per line with
  `id, K, G3, G4, stage_failed, reason, proposer, date`.
- Numerics cannot reach Λ/H_c² ~ 1e120: scan many decades and prove H_c independence symbolically.
- Look-elsewhere: any data claim needs a mock ΛCDM null test and a random-search control.
- Novelty: check arXiv (Appleby, Linder, Bernardo, Emond, Saffin) before calling a model new.
- Never delete files in `data/` or `agents/memory/`.
- Log every piece of work in `PROGRESS.md` (newest first, short) as it happens.
