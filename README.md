# The Berry–Shukla connection constant at rest and its two zeros

[Read the research draft](berry-shukla-constant.pdf) · [LaTeX source](berry-shukla-constant.tex) · Archived at [10.5281/zenodo.25142993](https://doi.org/10.5281/zenodo.25142993)

For a particle driven by a changing localized flux, M. V. Berry and P. Shukla found a connection constant K_B in the long-time expansion of the radius ([J. Phys. A 45, 305201](https://doi.org/10.1088/1751-8113/45/30/305201), §8). After their equation (8.33) they conjectured that K_B(0) = 0 for a particle starting from rest.

## Results

- **The conjecture fails.** −0.00664305551 < K_B(0) < −0.00664305549.
- **Shape.** As a function of the signed initial velocity v, K_B is continuously differentiable, increases strictly up to its only critical point and then decreases strictly.
- **Two zeros.** 0.0017744138 < α < 0.0017744140 and 1.9849609734 < β < 1.9849609735, so K_B > 0 exactly on (α, β).
- **Revolution times.** The first three revolution times from rest are enclosed rigorously.

## Checking the computations

~~~sh
python3 -I certify.py   # standard library only, about 10 seconds
python3 -I turns.py     # standard library only, about 6 seconds
python3 -I figure1.py   # standard library only; rewrites figure1-data.tex
~~~

`certify.py` uses interval Taylor integration with endpoints in 2^−160 ℤ, outward rounding and a mean-value step, then an analytic bound on the infinite tail. It checks every bound in the note's table, the short certificate at s = 100 and a repeat run with different parameters, and exits with code 0 when all pass. `turns.py` encloses the first three revolution times with the same arithmetic. `figure1.py` only draws Figure 1 in floating point; the proof does not depend on it.

Outputs are in `*-output.txt`, `SHA256SUMS` lists checksums of every file, and `CHANGES.md` lists the changes from the first draft. Build the PDF with `pdflatex berry-shukla-constant.tex` (run twice).

## Status

This is a research draft prepared with AI assistance. Independent review is pending.
