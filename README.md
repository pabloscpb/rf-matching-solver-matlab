RF Impedance Matching Solver: Lumped L-Network & Single-Stub (MATLAB)

Reusable MATLAB function that designs lossless impedance matching networks for arbitrary complex source (Zs) and load (Zl) impedances at a target frequency f, aiming for conjugate matching (Zin = Zs*):
- Lumped L-network (Red A): Solves series reactance and shunt susceptance numerically via fsolve across multiple initial guesses and topologies.
- Distributed single-stub matching (Red B): Solves transmission-line length d and stub length l (short-circuited or open-circuited) for a Z0 line.
- Returns a structured output with verification checks, residual diagnostics, and optional frequency-sweep plots of Zin(f).
