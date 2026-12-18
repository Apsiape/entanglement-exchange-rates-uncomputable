# Entanglement exchange rates are uncomputable, already in fixed dimension

Seth Douglas and Nidhal Mghirbi. Version 1.0.0 (2026-12-16). [All versions on Zenodo (DOI 10.5281/zenodo.25266263)](https://doi.org/10.5281/zenodo.25266263).

**This is a preprint. It has not been peer reviewed.**

## Abstract

At what rate can local operations and classical communication convert one shared pure state into another with vanishing trace distance to the whole output? For two parties and an entangled target, the asymptotic rate is a ratio of entropies. For three parties, no algorithm computes the rate on all pairs, even in one fixed finite dimension with strictly positive rational amplitudes and full local ranks. Gu, Wang and Qiu ruled out a finite reversible generating set for three qubits. This leaves open whether one can compute rates directly. In large fixed dimension no algorithm works at every requested precision even for rates near one. On a different family with unbounded finite rates, absolute error one is impossible. No uniform procedure gives convergent certified upper bounds, and no uniformly computable list of monotones in Vrana's class gives every rate as an infimum of ratios. Xiao proved that quantum capacity is uncomputable for channels of variable dimension. We keep state dimensions fixed by encoding Xiao's permutation test in two frequencies of a single rule and adapting his weak-signal converse to LOCC. With growing dimensions, halting reduces to a finite list of rate queries chosen in advance, each with absolute error one. We exhibit no individual noncomputable rate. Computability for three qubits remains open.

## Contents

- `entanglement-exchange-rates-uncomputable.pdf`: the paper.
- `paper/`: the LaTeX source and, in `paper/anc/`, the programs it describes.
- `README.txt`: the archive's own description, with build and run instructions.

## Licensing

Text and figures: CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/). Programs in paper/anc/: MIT License, as follows. Licence texts: `LICENSE-CC-BY-4.0.txt`, `LICENSE-MIT.txt`.

## Citation

Please cite the paper through its Zenodo record, [doi:10.5281/zenodo.25266263](https://doi.org/10.5281/zenodo.25266263). `CITATION.cff` gives the same in machine-readable form.
