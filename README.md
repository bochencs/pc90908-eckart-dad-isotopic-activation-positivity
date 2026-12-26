# Strict Positivity of the Total Eckart Isotopic Activation-Energy Difference (PC-90908)

**Author:** Bo Chen (University of Hong Kong)

This repository contains the complete computer-assisted interval-arithmetic proof, C++17 verifier, exact rational constant/remainder checker, coverage checker, full 164-slab certification log, and typeset manuscript resolving OpenRSI Physics Problem **`PC-90908`** in favor of **Alternative (A)**.

## Main Result

Across the entire closed physical parameter domain $\mathcal{D}$ of the barrier-collapse symmetric Eckart tunneling model coupled to a classical harmonic donor–acceptor distance (DAD) mode at fixed force constant $K = k_B T_0 / \sigma_R^2$ (retaining the full barrier-collapse region $R \le R_c$ with $\kappa_L = 1$):

$$\beta \Delta E_a(\sigma_R) > 10^{-5}, \qquad \Delta E_a(\sigma_R) > 4.96 \times 10^{-6}\ \mathrm{kcal/mol}.$$

Thus donor–acceptor distance broadening never drives the total isotopic activation-energy difference $\Delta E_a(\sigma_R)$ non-positive anywhere in $\mathcal{D}$ (Alternative (A) holds globally). The optional follow-up question regarding the number of interior extrema of $\sigma_R \mapsto \Delta E_a(\sigma_R)$ is left open.

## Repository Contents

- `PROOF.md`: Self-contained mathematical derivation, error budgets, and interval-arithmetic specification.
- `paper.tex` / `paper.pdf` (mirrored at `paper/main.tex` / `paper/main.pdf`): Publication manuscript with metadata-stripped PDF output.
- `certified.cpp`: Self-contained C++17 outward-rounded binary64 interval prover (zero external libraries, no `libm` `exp`/`log`/`trig`; SHA-256 `a050d615423c821c2fa8426e1f6ea9fa7dd5def30681cffd73297b212364c166`).
- `certified.log`: Full 164-slab certification output (`10,797,488` visits, `5,399,236` certified leaves, `3,460,861,127` outer bins, `0` failures; SHA-256 `96cad5a4544637e94c3816cb246624ae321ee1f0d290c0b492ad1a7ffbaca538`).
- `bounds.py`: Pure Python 3 standard-library (`fractions.Fraction`) exact rational verification of SI constants, parameter box inclusions, 8-point Gauss–Legendre nodes/weights (via 96-step bisection), analytic disk bounds, Taylor/hyperbolic/logarithm series remainders, and Gaussian tail bounds.
- `coverage.py`: Pure Python 3 standard-library verifier checking that `certified.log` covers every slab `[-146, 18)` exactly once with zero failures and consistent binary-tree leaf/visit accounting.
- `check_output.txt`: Recorded verification output from `bounds.py`, `coverage.py`, and sample live C++17 compilation and slab checks.
- `AI_TRAJECTORY.md` & `trace/session_trace.jsonl`: Sanitized chronological AI trajectory log and summary.
- `CITATION.cff` & `SHA256SUMS`: Citation metadata and SHA-256 integrity manifest.

## Reproduction Commands

1. **Exact Rational Constants, Quadrature, and Remainder Check (`< 1s`)**:
   ```bash
   python3 -I -B bounds.py
   ```
2. **Full 164-Slab Coverage Verification (`< 1s`)**:
   ```bash
   python3 -I -B coverage.py
   ```
3. **Compile and Run the C++17 Interval Prover**:
   ```bash
   # Single-threaded check on two sample slabs (fast):
   g++ -O3 -ffp-contract=off -std=c++17 -Wall -Wextra -Werror certified.cpp -o certified
   ./certified -146 -144

   # Full 164-slab OpenMP run (~4.5 min on 16 threads):
   g++ -O3 -ffp-contract=off -std=c++17 -fopenmp -Wall -Wextra -Werror certified.cpp -o certified
   OMP_NUM_THREADS=16 ./certified -146 18 > certified_repro.log
   ```
4. **Checksum Verification**:
   ```bash
   shasum -a 256 -c SHA256SUMS
   ```
