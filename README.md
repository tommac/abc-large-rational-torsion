# The abc Conjecture on Semistable Elliptic Curves with Large Rational Torsion

Revision draft for the December 2026 preprint by Tom Maciejewski

The paper reduces the integer abc conjecture to a sharp j-invariant height bound in either of two explicit semistable elliptic-curve families. Their rational torsion groups are C12 and C2 × C8. The construction permits prescribed split multiplicative reduction and lower bounds on Tamagawa numbers. The remaining height inequality is open.

- [Revised manuscript PDF](abc-torsion.pdf)
- [LaTeX source](abc-torsion.tex)
- [Exact verification script](check_models.py)
- [Public first version](https://certxiv.org/abs/certxiv:2612.00089)
- [Response to the review](review-response.md)
- [Earlier paper on congruence certificates and prime supports](https://certxiv.org/abs/certxiv:2612.00031v3)

## Reproducing the checks

Use Python 3, SymPy 1.14.0, and PARI/GP 2.17.3. Install the Python dependency and put `gp` on your path, then run:

```sh
python3 -m pip install -r requirements.txt
python3 check_models.py --symbolic-only
python3 check_models.py
```

The script checks polynomial and doubling identities symbolically and uses PARI/GP to verify sample torsion groups and local reduction data. The general theorems are established by the written proofs. They have not been formalized in Lean.

To build the PDF with LaTeX, run `pdflatex abc-torsion.tex` twice. The manuscript uses standard AMS LaTeX packages and has no external bibliography file.

The certXiv replay runs `python3 check_models.py --symbolic-only`. This mode verifies the symbolic identities and needs neither PARI/GP nor network access during the check.

The full run checks 144 model specializations and 360 local places. See \`verification.txt\` for the observed exit statuses, tool versions and source-commit identifier. The local source commit can be retrieved from \`source.bundle\`.
