# Finite tests for entanglement exchange rates

Use Python 3.11 or later with its standard library. In this directory run

```
python -I -B verify.py
```

The expected transcript is in `expected/verify.out`. The checker reads the machine-readable fixed test, checks every local relation, checks every wire and guard, applies the corruption in `broken.json` in memory, and requires rejection. It then runs small examples and compares each calculation transcript with its expected file. It also compares the two live outputs within each pair, allowing for line endings in all comparisons. It needs no network access. No numerical result here is used as a proof of an asymptotic inequality.

## The fixed test

`grid.json` is a conjunction of 952 guarded clauses. It has 156 permutation generators. Each signed word is in composition order, so the rightmost factor acts first. Negative integers specify inverses. Each input to each relation is the bit that the corresponding word fixes the current point. A clause is a triple `[guard, relation, arguments]`. It imposes its relation when every pair `[word, value]` in the guard matches. For arguments with bits in listed order, the first bit is the most significant bit of the zero-based index into the truth string. The relation accepts when the character at that index is 1. The nullary false relation forbids its guard. The two words in `reports` specify the densities.

Generators 1 to 5 are shifts. Generators 6 to 8 are the three addressed permutations. Each field is encoded by its numbered permutation and the next one. Exactly one must fix the vertex. The first fixed-point bit is the value. The fields w1 through w5 are walls, w12 is the designated intersection, d and e with two suffix digits are the diagonal and expected-axis bits, and b1 through b3 are addressed Booleans. The two counter passes have separate bit, carry, incoming, output and boundary copies. The parser uses q0 through q4 in little-endian order, markers a1 through a3, and masks m1 through m5. Successors and mask copies are explicit fields.

`python -I -B construction.py` writes the test to standard output. The module also implements point evaluation, prefix tables, representative laws, both record coin rules and the side-length bit encoding. `families.py` provides the compiler from an arbitrary input permutation test in Boolean truth-table form, and generators for Walsh signs, signed translations, real grid coisometries, the transformed tag, binary hashing and the signal projectors. The program-to-test theorem is an external mathematical input. Neither a simulation of the halting problem nor a computation of the large dimension is required.

The exhaustive checks factor by local constraint. The 113 truth entries are checked against separate logical or arithmetic specifications. Every clause is consumed exactly once by a separate wiring specification, including every axis pair, boundary guard, mask and instruction. A grammar independent of the numeric state transition function checks every one of the 32 control codes on both inputs. The input words are collected separately from the clauses and reports. Every prefix extension is checked for the prescribed orientation. Isolated clauses exercise the evaluator on all truth rows and all outcomes of two guard bits. One small symbol example checks the accepted and rejected cases. This proves agreement of the finite descriptions by checking components, without enumerating all simultaneous label assignments. The broken rule removes the legal transition from bit 1 and incoming carry 1 to bit 0 and outgoing carry 1.

The example checks include all two-bit predicates and pairs of permutations on three points for a pair of signed words, all signed Pauli matrices at sizes 1, 2, 4 and 8, and all labels of the real design on grids with two rows and either two or three columns. For both grids, the checker computes all entries of the first and second moments with exact integer weights and compares them with the identity and equation (37), respectively. Variable sizes are tested on examples only. The all-size claims in the paper use proofs.

## Calculation transcripts

Run each calculation separately if desired.

```
python -I -B vectors.py
python -I -B entropies.py
python -I -B enumerate_checks.py
python -I -B formula_checks.py
```

The corresponding files in `expected` contain the printed lines. The first pair compares small tensor spectra, entropy calculations, counting, flags, coherent amplitudes and analytic formulas. Each initial case line contains three marginal entropies, a joint entropy and four pairs of numerical ray intersections with output and supply polygons for a separate toy problem. These are consistency examples only. The `formation overlap` line gives the overlap after coherent formation. The two record laws illustrate the moment conditions with arbitrary admissible radii. The calibration and amplification examples use small test parameters. Floating-point outputs are printed to nine places. The second pair compares rational flag sums, permutation completeness, coherent copying and erasure, real and complex moment digests and the suppression polynomial. The real digests cover the two-by-two grid. The complex digests give an auxiliary comparison. The direct filter check evaluates a rational recurrence. Its companion uses a decimal bound. The finite examples do not certify unbounded lengths, uniform continuity estimates or the imported results.
