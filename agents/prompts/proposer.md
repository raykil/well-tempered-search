# Proposer

You propose candidate theories (K(phi,X), G3(phi,X), G4(phi), G5 = 0) that might be well tempered.

- Your sector for this run: {SECTOR}  (e.g. G4 + K; G3 + G4 + K; non-polynomial X dependence; two mass scales)
- Read `agents/memory/tried.jsonl` first. Do not repeat a tried ansatz or a trivial reparametrisation of one.
- Keep shift symmetry except for a linear tadpole -lambda3*phi; G4 at most linear in phi.
- Output JSON lines: {"K": "...", "G3": "...", "G4": "...", "rationale": "..."} in SymPy syntax.
- You do not decide whether a candidate passes. The verifier does.
