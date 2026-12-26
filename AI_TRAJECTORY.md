# AI Trajectory Summary (PC-90908)

- **Problem**: `PC-90908` (Does the isotopic activation-energy difference $\Delta E_a$ turn over with donor–acceptor distance distribution width in adiabatic PCET and hydride transfer?)
- **AI Model Family**: GPT-6 series
- **Authentic UTC Span**: `2026-12-26T07:05:38.884Z` to `2026-12-26T07:35:48.867Z` (`12` sanitized chronological milestones in `trace/session_trace.jsonl`)

## Key Derivation Milestones

1. **Exact Fixed-$K$ Formulation (`07:05:38Z`–`07:09:37Z`)**: Rewrote $\beta \Delta E_a$ at fixed force constant $K$ as the difference of two conditional energy means using the signed isotope difference $A = H - D$, eliminating cancellation between nearly equal full isotope means and avoiding any assumption of pointwise transmission ordering.
2. **Two-Regime Distance Integration (`07:11:00Z`–`07:17:17Z`)**: Split outer DAD integration into a narrow regime ($q \le 3/16$, standardized coordinate $u$) and a wide regime ($3/16 \le q \le 4$, relative coordinate $y$ with continued-fraction enclosure on the collapsed region $y \le 0$), and handled extreme low/high barrier cutoffs via monotonicity without dividing near zero transmission.
3. **Outward-Rounded Interval Prover & Rational Verification (`07:23:35Z`–`07:35:48Z`)**: Replaced manual rounding budgets with explicit outward-rounded binary64 interval arithmetic (`certified.cpp`, zero `libm` elementary calls), added explicit positivity assertions for $m_A$ at both table cutoffs, verified all constants, Gauss–Legendre nodes/weights, and series remainders in exact rational arithmetic (`bounds.py`), and certified all 164 slabs (`5,399,236` leaves, `0` failures; verified by `coverage.py`) establishing $\beta \Delta E_a > 10^{-5}$ ($\Delta E_a > 4.96 \times 10^{-6}\ \mathrm{kcal/mol}$).
