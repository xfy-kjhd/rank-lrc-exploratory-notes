# Binary i-clubs and local checks

**AI-assisted draft; awaiting full line-by-line human/Lean audit**

[PDF](note/binary_clubs.pdf) · [TeX](note/binary_clubs.tex) · Tier B · Open for audit

The defining binary subspace meets one distinguished line in higher dimension. How much does this determine about the other intersections? The note extracts §§5.4–5.8 of paper-v3. It recalls the local map and the §5.2 criterion with its supporting argument. The local map notation comes from the opening of §5. Numbered references explicitly marked “source draft” refer to the parity construction (5.1), the rounded construction (5.4) and the minimal-span obstruction (5.10). These external inputs to coding consequences are not proved again here.

## Reproduce the finite checks

From this directory, with CPython 3.11.9 and the standard library, run `python scripts/verify.py`. It regenerates all four JSON files in a temporary directory, compares decoded JSON values and exits on a mismatch. The first three lists come from incidence.py. The fourth comes from normal_forms.py. They cover selected mixed rows, small weight-two cases, the bounded scan and normal-form examples. The scan does not settle the classification for arbitrary dimension.

Actual output

```text
[(3, 8, 504, 8), (4, 26, 4080, 26)]
[(5, 1), (6, 4), (7, 3), (8, 8), (9, 11)]
[(5, 3, 55, 0), (6, 3, 294, 1), (6, 4, 1607, 0), (7, 3, 1023, 0), (7, 4, 2057, 0), (7, 5, 85149, 0), (8, 3, 4196, 1), (8, 4, 23552, 1), (8, 5, 268145, 0), (8, 6, 17023067, 0)]
[(6, 3, 3, 2), (8, 4, 4, 2), (8, 3, 4, 2), (10, 5, 5, 4), (10, 4, 5, 4), (12, 3, 3, 2), (12, 3, 4, 2), (12, 4, 4, 2), (12, 6, 6, 2), (12, 5, 6, 2)]
Matched normal_forms.json
Matched clubscan.json
Matched twoclubs.json
Matched incidence.json
```

For a counterexample please include the field polynomial, bases of the defining spaces, the exceptional line and intersection dimensions. Pull requests with proof corrections or Lean 4 formalizations are welcome.
