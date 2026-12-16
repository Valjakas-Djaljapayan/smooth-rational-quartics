# Smooth rational quartics and set-theoretic complete intersections

**Valjakas Djaljapayan**  
Department of Mathematics, National Central University, Taiwan

[Read the paper (PDF)](paper.pdf) · [LaTeX source](paper.tex) · [Download the full Lean project](Quartic-Lean.zip)

Let $C$ be a smooth rational quartic in projective three-space over an algebraically closed field of characteristic zero. If two homogeneous equations of positive degree cut out $C$ set-theoretically, then each has degree at least five. This leaves open whether two such equations exist for Macaulay's curve.

## Formalization

The source archive contains all 1,582 project modules, the pinned toolchain and mathlib manifest, proof entry points, an audit program, verification logs and checksums. The main theorem appears in `Quartic/RationalIdeal.lean` as `Quartic.RationalCurve.quartic_complete` and `quartic_complete_radical`. It uses an independent algebraic argument.

The [statement index](coverage.csv) records a corresponding formal result for 21 of the 28 numbered results, including some obtained by stronger theorems. Entries 3.1, 3.2, 3.3, 3.6, 3.7, 3.8 and 8.3 remain partial. For example, the strict numerical estimate in Propositions 3.6 and 3.7 is verified given the extraction data. Constructing all those data from the geometric hypotheses remains open in the formalization.

The [axiom audit](lean-audit.txt) covers 21,143 safe declarations, including definitions. It found only `propext`, `Classical.choice` and `Quot.sound`. This check reused compiled modules. To rebuild from source with Lean 4.19.0, extract the archive and run

```sh
cd Quartic-Lean
lake exe cache get
lake build Quartic
lake env lean Audit.lean
```

The archive documents the scope of the checks and the use of AI assistance. 
## Reconstructed supplementary calculations

These four Python 3 scripts were reconstructed from the formulas and case descriptions in the manuscript. The original script files were unavailable. The checks use exact arithmetic and require only the standard library. They verify specified numerical and algebraic steps, with the geometric hypotheses supplied by the paper. [Test output](python-checks.txt)

- [Marked Du Val inequalities](verify_local_identities.py)
- [Ribbon derivatives and matrices](verify_ribbon.py)
- [Two contracted curves](verify_two_fibres.py)
- [Quintic indices and bound](verify_quintic_indices.py)
