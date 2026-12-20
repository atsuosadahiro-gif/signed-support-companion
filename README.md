# Moving the negative support of a signed measure

Verification package v1.0.0 for Atsuo Sadahiro, [Linear and quadratic costs of moving the negative support of a signed measure](https://hexagonmath.org/2612.04529v1), Hexagon 2612.04529v1 (2026).

## Reproduce the finite bounds

Use Python 3.12 in a clean environment. Run these commands from the directory containing main.tex.

    python -m pip install -r requirements.txt
    python verify.py

Compare the three rows with expected.txt. The two depths report the maximum bisection levels for the upper and lower polynomial constraints. A failed check raises an exception.

The script reads the rational node numerators and printed bounds from the unmodified submission source. It checks moment interpolation through degree six, the sign beyond the cut, both polynomial inequalities by rational Bernstein subdivision, and outward rounding. It checks the finite table in Section 6 only. It does not prove the asymptotic theorem. To typeset the paper, run pdflatex main.tex twice with TeX Live.

## Provenance

The verification script was added after submission. The original Hexagon submission contained only main.tex. ChatGPT led development of the mathematical arguments, text and verification code. The author reviewed the purpose and main conclusions, with partial understanding of the details.

Atsuo Sadahiro (ORCID 0009-0007-0245-0426). Distributed under CC BY 4.0. See LICENSE.
