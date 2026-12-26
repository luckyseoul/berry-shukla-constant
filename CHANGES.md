# Berry–Shukla connection-constant note: changes

## Version 1.1 (26 December 2026)

The note's archive link now uses the all-versions DOI [10.5281/zenodo.25142992](https://doi.org/10.5281/zenodo.25142992), which always resolves to the newest version, in place of the version-specific DOI it carried before. The mathematics, scripts and recorded outputs are unchanged. The checks were rerun on 26 December 2026 and reproduce the recorded outputs.

## Version 1.0 (13 December 2026): changes from the first draft

The note now names its repository (github.com/luckyseoul/berry-shukla-constant) and its Zenodo record, published under DOI 10.5281/zenodo.25142992.

## Required fix: §3 now describes the method that works

The original §3 said "Lower orders use the starting intervals", meaning the Taylor polynomial was evaluated directly on the interval state. Done that way, the enclosure grows by about a factor e per unit of s, and at v = 0 the a priori check fails at s = 43, before S = 48.

The revised §3 has three labeled paragraphs: Interval calculation, Remainder and Mean-value step.
- The mean-value paragraph states T(Ω) ⊂ T(c) + DT(Ω)(Ω − c).
- It says that T(c) is evaluated at the midpoint and that the Jacobian comes from running the same recurrences on (value, ∂/∂x, ∂/∂V) triples.
- It explains in one sentence why direct evaluation fails.
- A new sentence says that B, P(q*), Q(q*), R[Q](q*), T(P) and T(Q) are evaluated in the same interval arithmetic, with q* an interval.
- The step-size table is now one sentence, to keep §3 on one page.

`certify.py` implements exactly this description. Every number in the note holds:

| Item | certify.py | Note |
|---|---|---|
| K_B(0) | [−0.006643055508566, −0.006643055497816] | (−0.00664305551, −0.00664305549) |
| v = 0.0017744138 | [−3.2995, −3.1919]e−10 | [−3.31, −3.19]e−10 |
| v = 0.0017744140 | [4.1829, 4.2905]e−10 | [4.18, 4.30]e−10 |
| v = 1 | [2.342597654026, 2.342597654043] | [2.34259, 2.34260] |
| v = 1.9849609734 | [3.8386, 3.9492]e−10 | [3.83, 3.96]e−10 |
| v = 1.9849609735 | [−2.9931, −2.8825]e−10 | [−3.00, −2.87]e−10 |
| v = 2 | [−0.1041375623935, −0.1041375623826] | [−0.10414, −0.10413] |
| s = 100, v = 0: w | [1.00735422034164, 1.00735422034165] | (1.00735, 1.00736) |
| s = 100, v = 0: B | [−0.00119526038153, −0.00119526038119] | (−0.001196, −0.001195) |
| (28, 64, 12) repeat | [−0.006643055500988, −0.006643055500966] | (−0.006643055500989, −0.006643055500965) |

The comparison hypotheses for (5) hold in every row.

The turn times from `turns.py` all fall inside the note's enclosures:
- t1 ∈ (7.138398, 7.138399)e14
- t2 ∈ (6.747262, 6.747263)e65
- t3 ∈ (1.948653, 1.948654)e151

## Smaller fixes

2. **§2, "A single maximum".** The Sturm step is now written out: "While Y₂ > 0, the Wronskian Y₁Y₂′ − Y₁′Y₂ vanishes at t = 0 and has derivative 3t²(r₁⁻⁴ − r₂⁻⁴)Y₁Y₂ > 0, so Y₂/Y₁ increases strictly from one. Hence Y₂ cannot vanish, Y₂ > 0 for all t > 0, and K_B′(v₂) ≤ 0."
3. **§1, local uniformity.** There is now one common entry time T₀ = T₀(K, L) for a compact velocity interval K and a level L, after which the comparisons hold with constants that depend only on K and L.
4. **§2, "Comparison".** New sentence: every a_j is positive, so P > 1 on q > 0, and P(q*) < w(S) already gives w(S) > 1. So B(S) is a strict upper bound before the tail is used.
5. **§4.** Machin's series are summed through degrees 75 and 23. The evaluation of R[Q](q*) is covered in §3, as above.
6. **(2).** The formula is now cited to [1, (8.33)], and (8.29) is called an equivalent integral form.
7. **§4, "A separate calculation at rest".** New paragraph: the published values for n = 2 and 3 are low by 1.9·10⁻⁴ and 1.4·10⁻³ relative. That is far smaller than e^{K_B(0)}, which differs from one by 0.66%, so the conjecture does not explain them, and they most likely come from integration error in [1]. `turns.py` prints these relative differences.

## Other changes

- The header date is now 13 December 2026.
- Page references such as "page 4" are now automatic, because the rebuilt layout moves some content to a different page.
- Section 4 no longer starts on a new page, so the note runs to 6 pages.
- A new "Files" line lists the three scripts and says that only `certify.py` and `turns.py` enter the proof.
- The theorem, the table, the corollary and the closing AI-assistance line are unchanged.
