# Companion checks: large values and zero density for unramified Hecke characters over number fields

This repository re-checks the exponent arithmetic in the paper
*Large values and zero density for unramified Hecke characters over
number fields*: the density exponent A(σ), the covering table behind
the density theorems, the comparison with the classical curve, and the
degree-independence of the exponents over an arbitrary fixed number
field. It does not check the analytic proofs; those are in the paper.

## Run

```
pip install -r requirements.txt
python checks/verify_exponents.py
```

Tested with Python 3.14 and the pinned sympy. It finishes in well under
a minute and prints one PASS/FAIL line per check, then
`ALL CHECKS PASSED` (exit status 0) or the list of failures (exit
status 1).

## What is checked

1. **The exponent A(σ)** of Theorems 1.3 and B. Its four pieces join
   continuously at 7/10, 4/5 and 5/6; A increases up to 7/10 and
   decreases after, so sup A = A(7/10) = 30/13.
2. **The covering table** (Section 11). For each of the four σ-ranges:
   the interval [l, u] satisfies 0 < l ≤ 1 ≤ u and u ≥ 3l/2, and the
   large-value exponents B₁, B₂, B₃ equal D(σ) = (1−σ)A(σ) at the
   endpoints, as the proof claims. In the range [7/10, 4/5] it also
   checks the switch point a, l ≤ a ≤ u, and the identity
   5(3+5σ)[D(2σ−1) − (1−D)(18/5−4σ)] = 250(σ−3/4)² + 3/8.
3. **The classical comparison.** The classical curve has supremum 12/5
   at σ = 3/4, and 30/13 < 12/5. The gain is positive exactly on
   (7/10, 4/5), with largest value 2/45 at σ = 3/4: the exponent there
   drops from 3/5 to 5/9. The factorisations
   (4σ−3)(335σ−319) and (4σ−3)(362−330σ) are confirmed.
4. **The large-values bound** (Theorem 1.1, and its general-field form
   Theorem A). The two slopes of B₃ match the two terms
   N^{18/5−4σ} and H·N^{12/5−4σ}.
5. **An independent sweep** in exact rational arithmetic over 600 values
   of σ and 400 values of z per row, confirming that no exponent in the
   table exceeds D(σ).
6. **Arbitrary fixed number fields** (Section 13, Theorems A and B). For
   a field of degree n with H = (1+U)^n:
   - the three cubic-trace alternatives solve to the stated bounds;
   - with X = N^{6/5}, the four (N, F) exponent pairs have shortfalls
     8/5−2σ, 0, 0, (4/3)(σ−7/10) from 18/5−4σ, all ≥ 0 on [7/10, 4/5],
     with powers of F at most 6;
   - the cube cover gives 18/5 − 6/5 = 12/5;
   - the coordinate floor has exponent (6d−n)/(5nd);
   - A(σ) does not depend on n. For degree 4 the coefficient in powers
     of U is 120/13, against the classical 48/5.

Sections 1–4 and 6 are exact symbolic computations (sympy); section 5
re-derives the same facts without symbolic algebra.

Not checked here: the Gaussian sector and disc ranges and the
angular-twist curve (Sections 14 and 15 of the paper).

## Licence

MIT; see LICENSE.
