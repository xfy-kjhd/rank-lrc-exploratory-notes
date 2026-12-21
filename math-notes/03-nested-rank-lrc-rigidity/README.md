# Rigidity of nested rank-local codes

[PDF](note/rigidity.pdf) · [TeX](note/rigidity.tex) · Tier A/B

Fix the evaluation groups and the local equations while the rate varies. The four-layer hypothesis is essential to the rigidity statement. In the small counterexample the first three scalar tests succeed and the fourth fails.

| Source | Material retained |
|---|---|
| nested, §§1–2 | Notation and supporting interpolation arguments, Theorem 2.1 and Example 2.2 |
| nested, §§3–4 | Theorem 3.1 and the binary gap and arithmetic tests |
| extensions, §§1–4 | Coprime gap bound, necessary reductions, multi-norm obstruction, single-norm criterion and the corollary used to prove sharpness |
| extensions, §5 | Obstruction to a complete local system over a proper intermediate field and systematic encoding with the stated cubic cost |

The latter part restates the flag hypothesis and changes notation to match the extension arguments. The gap bound assumes coprimality and more than q+1 groups. The obstruction concerns the specified local equations. The encoder can still use smaller coefficients between groups. No universal obstruction to rank locality is claimed.

## Reproduce

From `scripts/` use CPython 3.11.9. Install `python -m pip install python-flint==0.9.0` for the polynomial scripts. Keep assertions enabled. The integer-only audit is the original independent.py with its entry point restricted to the three bundled certificates. It checks the scalar conditions and the ranks of successive annihilator images. The comparison script old_test.py tests a bounded list of divisors. It does not certify novelty or an impossibility result for other constructions.

### `python independent.py`

```text
[
 {
  "q": 2,
  "m": 120,
  "R": 11,
  "n": 110,
  "scalar_tests": [
   true,
   true,
   true,
   true,
   true,
   true,
   true,
   true,
   true,
   true
  ],
  "annihilator_image_ranks": 100
 },
 {
  "q": 2,
  "m": 104,
  "R": 25,
  "n": 100,
  "scalar_tests": [
   true,
   true,
   true,
   true
  ],
  "annihilator_image_ranks": 96
 },
 {
  "q": 2,
  "m": 12,
  "R": 3,
  "n": 12,
  "scalar_tests": [
   true,
   true,
   true,
   false
  ],
  "annihilator_image_ranks": 8
 }
]
```
### `python polynomial_checks.py`

```text
{
 "tests": [
  {
   "q": 2,
   "norm_tests": 1323,
   "passed": 60,
   "composition_tests": 0
  },
  {
   "q": 3,
   "norm_tests": 1290,
   "passed": 38,
   "composition_tests": 0
  },
  {
   "q": 4,
   "norm_tests": 1238,
   "passed": 27,
   "composition_tests": 45
  },
  {
   "q": 5,
   "norm_tests": 1217,
   "passed": 31,
   "composition_tests": 116
  },
  {
   "q": 7,
   "norm_tests": 1132,
   "passed": 28,
   "composition_tests": 852
  },
  {
   "q": 8,
   "norm_tests": 1092,
   "passed": 22,
   "composition_tests": 1799
  },
  {
   "q": 9,
   "norm_tests": 1068,
   "passed": 11,
   "composition_tests": 3968
  },
  {
   "q": 11,
   "norm_tests": 996,
   "passed": 17,
   "composition_tests": 0
  },
  {
   "q": 16,
   "norm_tests": 815,
   "passed": 6,
   "composition_tests": 0
  }
 ],
 "outside": {
  "q": 64,
  "c": 5,
  "R": 4,
  "h": 3,
  "groups": 15,
  "split": true
 }
}
```
### `python old_test.py`

```text
[
 {
  "q": 2,
  "pairs": 75,
  "divisors_tested": 773,
  "old_pass": 3,
  "new_only": 11
 },
 {
  "q": 3,
  "pairs": 75,
  "divisors_tested": 2700,
  "old_pass": 3,
  "new_only": 9
 },
 {
  "q": 4,
  "pairs": 75,
  "divisors_tested": 6849,
  "old_pass": 3,
  "new_only": 5
 },
 {
  "q": 5,
  "pairs": 75,
  "divisors_tested": 14672,
  "old_pass": 3,
  "new_only": 8
 }
]
```
