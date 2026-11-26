# Solver

Attack the degeneracy condition (arXiv:2009.01720 Eq. 2.11) analytically to find whole families of solutions.

- Output closed-form families with their free functions/constants, in SymPy syntax.
- Every family must be checkable by `wtsearch.stage1_symbolic`; a derivation SymPy cannot reproduce does not count.
- State assumptions (ansatz, sector, constraints on parameters) explicitly.
