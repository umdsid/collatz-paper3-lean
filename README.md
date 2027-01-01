# Ancestry among long Collatz survivors

**Siddharth Sharma**

Part III of a series on the statistical mechanics of Collatz trajectories on the positive integers. Status: in preparation (working title).

| Part | Title | Code and Lean |
|---|---|---|
| I | A denominator-weighted thermodynamic formalism for the Collatz map ([arXiv:2612.19161](https://arxiv.org/abs/2612.19161)) | [collatz-paper1-lean](https://github.com/umdsid/collatz-paper1-lean) |
| II | Collatz survivor histories as a random walk with a wall ([arXiv:2612.47507](https://arxiv.org/abs/2612.47507)) | [collatz-paper2-lean](https://github.com/umdsid/collatz-paper2-lean) |
| III | this repository | |

## What this part is about

Part II describes a starting value n through its 2-adic digits: the first K binary digits of n fix the first r valuations, and the survivor words are the cylinders that stay above the wall. Reading the same relation 3^r n + C = 2^K x from the other end, the terminal value x is fixed modulo 3^r by the word, which is a 3-adic statement. This part develops that second reading. The objects are the ancestors of an integer (integers whose orbit passes through it) and the trees and families that ancestry produces among long survivors.

## Results in the current draft

* An exact ancestor criterion: an odd x has an ancestor with valuation word w if and only if x lies in an explicit 3-adic ball B(w) of Haar measure 3^(-s), with a positivity condition that removes a negligible set.
* An exact factorization of survivor words at their suffix records, which gives the mean number of immediate predecessors m = G/(1+G) = 0.51716, where G = sum over s of 3^(-s) times the number of survivor words of length s (G = 1.07108).
* The complete offspring law and tree-size law, as the multiplicity of a covering of the 3-adic integers by primitive balls. The expected tree size is exactly 1/(1-m) by linearity of expectation, and the full laws are computed by recursion on 3-adic digits.
* Agreement with all 21,995 odd integers below 2^35 whose orbits survive more than 150 steps, with no fitted parameter: ancestors per element 1.0627 against 1.0711 predicted, proportion of roots 0.4825 against 0.4828, mean tree size 2.073 against 2.071, and the full tree-size distribution against the covering model (chi-squared 16.2 on 10 degrees of freedom, against 401.5 for the Borel law).
* The leaves of the ancestry forest: an odd integer has a smaller ancestor exactly when it lies in a 3-adic ball of a survivor word, so the odd integers with no smaller ancestor have a natural density (0.5313, by class: 1, 0.594 and 0 for the residues 0, 1, 2 modulo 3), given by the Haar measure of the complement of the union of the balls. The smallest counterexample to the conjecture, if one exists, is such a leaf, with explicit congruence restrictions modulo 3, 9, 81 and 729.
* The 2-adic entrance law of long survivors is exact (cylinder occupation chi-squared per degree of freedom between 0.6 and 1.0), and the excess of the sieve tail at large r is carried by a few orbit families.

The draft section is `paper/sections/s_families.tex`. The 3-adic transfer input is stated explicitly as a hypothesis in the text.

## Reproducing the numbers

Requirements: Python 3 with numpy, a C++17 compiler, and for the draft pdflatex.

```
bash scripts/run_boundary.sh 34 150 4000000
bash scripts/build_draft.sh
```

The first command builds the threaded sieve (`code/longsurv.cpp`), lists the odd n below 2^35 whose orbit survives more than 150 steps (about 90 seconds), runs the comparison with the importance-sampled ensemble of Part II (`n8`), the diagnostics (`n9`), the orbit-family statistics (`n10`), and the 3-adic covering model of the offspring and tree-size laws (`treelaw.cpp`, `n11`). Reports are written to `build/` and copied to `results/`. The second command compiles the draft section.

## Layout

* `code/` the sieve, the analysis scripts and the covering-model simulator; `bj.h` is the integer arithmetic header shared with Part II
* `paper/` the LaTeX draft
* `scripts/` run and build scripts
* `results/` reports from the runs quoted above
* `data/` the list of long survivors used for them, and the two tables of the Part II sieve (`sieve_small.csv`, `sieve_34.csv`) that the window-edge counts are compared with

## License

See `LICENSE`.
