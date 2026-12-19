# Separable rank at the Wigner bound

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), proposers, 50% each including equal supervision and computational resources.

Does compressing a resonant Gaussian contact interaction of total derivative order $2n$ to $2\lfloor n^{1/3}\rfloor$ separable terms reduce the best attainable dimensionless effective range by a positive constant times $n^{-1/2}$, with an actual asymptotic coefficient? All nonresonant Weinberg eigenvalues at zero energy must lie between −1/2 and 1/2 in both optimizations.

[Proof for review](proof.pdf) · [Text source](proof.md) · [Work log](log.md) · [Selected research events](trace.jsonl)

We derive the unrestricted coefficients conjectured in Beck, Bazak and Barnea (2020) for the regular threshold class specified in the note. The new problem is the rank penalty under a simultaneous spectral restriction. Our first-order result for this restriction cancels out of the proposed limit. **We have neither proved that the proposed scale is correct nor evaluated the limit.**

![A four-dimensional example and its two necessary prefix inequalities](rank.png)

## Running the checks

The cut verifier needs only Python 3. The other scripts were run with Python 3.12.3, SymPy 1.14.0, mpmath 1.3.0 and Matplotlib 3.11.2.

```sh
python3 -B verify.py example.json
python3 -B verify.py excluded.json
python3 -B audit.py
python3 -B packet.py
python3 -B figure.py
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily=newtxtext
```

- [verify.py](verify.py) takes a nonempty JSON list of nonnegative integers with positive sum. They specify the squared components of a resonant direction up to common normalization, in increasing polynomial degree. The result is an exact full-rank-budget feasibility decision (choose nonnegative square roots), and, when feasible, a necessary rank lower bound. A signed direction also needs nonzero overlap with the evaluation vector. The output does not certify sufficiency at the reported rank or optimize the objective. [example.json](example.json) is feasible with rank at least 4, attained on p. 9. [excluded.json](excluded.json) fails the first cut. Infeasibility is reported in the JSON, not by exit status.
- [audit.py](audit.py) checks the explicit matrix, exact moment problems and small cut schedules, then solves the complex scattering system at positive energy. Compare [check_output.txt](check_output.txt). Exact checks use rational or symbolic arithmetic; the on-shell calculation is a high-precision comparison, not an interval proof.
- [packet.py](packet.py) evaluates a particular rank-two family by summing over the active indices. See [trial.txt](trial.txt). No gigantic matrix is allocated. These are trial values, not optimal values. [figure.py](figure.py) reproduces the illustrative figure. PDF building uses Pandoc, pdfLaTeX and [layout.tex](layout.tex).

For review, check the outgoing-wave sign and singular-coupling case on pp. 2–3, the two polynomial norms on p. 4, the rectangular positivity test on p. 5, the scale and constants on p. 6, and the nonuniform widths in the construction on p. 7. The fixed-rank obstruction on p. 8 does not supply a rate for increasing rank. A proof of the new limit would need that extra precision or a different method.

OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, derivation, writing and checks. Original text, figure and data: CC BY 4.0. Code: Apache-2.0. Third-party references retain their own terms.
