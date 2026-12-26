# How Few Different Triangles Can Thirteen Points Make? Programs and certificates

In this folder "the paper" means the complete proof, `../proof/triangles-proof.pdf`. Numbers of lemmas and propositions are those of that text.

This folder belongs to the paper of the same name by Hanyu Yang. It holds everything that the computer part of the proof needs. The definitions, the lemmas and the proofs are in the paper; the programs call its Lemmas 1, 2, 3, 8 and 9 L1, L2, L3, L8 and L9. In this folder a *kind* is a congruence class of triples, a *flat* triple is a degenerate one, a *proper* triple is a nondegenerate one, and a *part* is a subset.

The programs, the proof and this text were produced by large language models (Claude, by Anthropic), directed by the author. At the time of writing no person has checked them.

## Repeat the computer part
```
./verify.sh WORKDIR quick      # all but the run for 13 kinds; about a quarter of an hour
./verify.sh WORKDIR            # everything; about an hour more on 4 cores
```
Needed are `g++` and Python 3, standard library only. (The programs in `second/` need the GNU compiler, because they include `bits/stdc++.h`.) Use a new, empty WORKDIR for a check: a run that was stopped goes on from the files it finds there. The last line must be `ALL OK`. The output of a full run is in `results/verify.txt`, the logs of its list runs are in `results/logs/`.

| step of `verify.sh` | program | what it does |
|---|---|---|
| 1 | `check_certificates.py` | checks the 6,592 certificates for patterns of four and five points and the three for patterns of twelve points |
| 2 | `check_lists.cpp` | for each number t of kinds builds the lists of all patterns, point by point, until a list is empty; drops a pattern only for the reasons given in the paper |
| 3 | `last_patterns.py` | names every pattern that is left with the greatest number of points |
| 4 | `check_lists.cpp` | two runs for the table "exactly t kinds" |
| 5 | `examples.py` | counts the kinds of triangle in the point sets of the paper, in whole numbers |

These four programs, a C++ compiler and Python are what the proof trusts. Nothing in `second/`, `tests/` and `making/` is needed for it.

## Contents
- `certificates/`: the certificates, one per line.
- `results/`: stored output. `verify.txt` and the files `N*` and `C6_7` in `logs/`: a full run of `verify.sh`; the other files `C*`: a run of `second/flat.sh`. `second_lists_11.txt`, `second_lists_13.txt`: comparison of the two list programs. `certificates_second.txt`, `flat.txt`, `damaged.txt`, `real_sets.txt`: the other second programs and tests.
- `second/certificates_second.py`: a second checker for the certificates, with other formulas and another way to isolate real roots. It needs `python-flint` (0.7 or newer): `python3 second/certificates_second.py 0/1 certificates/*.xz`.
- `second/search.cpp`, `canon.cpp`, `compare.sh`: a second program for the lists. `second/compare.sh WORKDIR N 11 11` makes the lists of the run for 11 kinds again and compares them with those of `check_lists`; `N 13 12` does it for 13 kinds (an hour or more).
- `second/flat.sh WORKDIR`: the list runs once more with flat triples counted.
- `tests/damaged.py`: damages certificates and lists on purpose; every damage must be noticed. `tests/real_sets.py`: point sets that exist must pass Lemmas 8 and 9, and none of their parts may be on the list of excluded patterns. Both take the output of `verify.sh` as input; the opening lines of each file say how to call it.
- `making/`: the programs that wrote the certificates. They need `python-flint` (0.7 or newer) and Singular.

## Patterns
A pattern of n points is one line: `n`, then the colours of the pairs 01, 02, 12, 03, 13, 23, 04, ..., then `|`, then the flat colour triples, such as `0.1.1`. Equal colours mean equal distances. Example: `5 0 0 1 0 1 2 0 2 1 1 | 0.0.2` is a square (points 1 to 4) with its centre (point 0).

Colour 0 stands for the squared distance 1, colour i for the squared distance `xi`.

## Certificates
A line is `[pattern, steps]`. All numbers are whole numbers or fractions. The *facts* are polynomials in `x1, x2, ...` that are zero at every point set with this pattern. Each step adds a fact, splits into cases, or ends in a contradiction. Lists such as `[[0, "x2-1/4"], [1, "-2"]]` stand for the sum of (fact 0) times `x2-1/4` and (fact 1) times `-2`.
- `["eq", ["F", a, b, c]]`, `["eq", ["G", o, a, b, c]]`, `["eq", ["M", o, a, b, p, r]]`: the equations (F), (G), (M) of Lemma 7. The checker computes them from the pattern.
- `["nz", sum, p, c, [[f, e], ...], [h, ...], cases]`: p is the given sum of facts, and p is c times the product of the f^e and of the h. Every h is one of the quantities that cannot be zero. So one of the f is zero: a contradiction if there is none, a new fact if there is one, and otherwise one case for each.
- `["ch", s, r, powers, sums, factors, cases]`: r is a quantity that cannot be zero (positive, if s is 1). The sums prove that the powers of r equal the given polynomials. So r is a root of a polynomial in one variable, which is the product of the factors. A factor without a suitable real root drops out (Sturm's theorem); each of the others is a case.

Licence: MIT.
