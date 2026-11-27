# Singular values of four continued fractions of order ten

**Sumit Kumar Jha**, Greater Noida, Uttar Pradesh, India (sumitkumarjha75@gmail.com)

This repository holds the manuscript *Singular values of four continued fractions of order ten: genus characters and class polynomials* (LaTeX source and PDF), an audit of the earlier version, and pure-Python scripts that reproduce every computation used in the proofs.

## The paper in brief

Aricheta and Guadalupe showed that Ramanujan's four continued fractions of order ten, I, J, T₁, T₂, are all governed by one modular function for Γ₀(10). We evaluate all four exactly at the nine points τ = i√(m/10), m ∈ {1, 3, 7, 13, 19, 21, 31, 33, 39}: thirty-six explicit algebraic numbers.

* **Common reduction (Theorem A).** Everything is determined by the eta quotient Cₘ = (η(τ)/η(5τ))⁶ at τ = i√(m/10): one solves Cx³ − Cx² − 5x + 1 = 0 for its root x > 1 and takes square roots. Every choice of root is fixed.
* **Seven unit products (Theorem B).** For m = 1, 3, 7, 13, 19, 21, 33 each genus of forms of discriminant −40m has one class. Fourier inversion of Kronecker's limit formula over the class group then gives Cₘ as a product of powers of real quadratic fundamental units, e.g. C₁ = 5√5/ε₅³ and C₁₉ = 5√5 ε₈¹²/ε₅⁹.
* **Two radical evaluations (Theorem C).** For m = 31, 39 the class groups are C₄×C₂ and C₄×C₂×C₂. There Cₘ is the larger root of an explicit quadratic X² − SₘX + Bₘ over Q(√2,√5), respectively Q(√2,√5,√13), of degree 8, respectively 16, over Q. The proof uses Hilbert class polynomials, exact polynomial division, and rigorous root isolation.

## Repository layout

| Path | Contents |
|---|---|
| `paper/main.tex`, `paper/main.pdf` | The rewritten manuscript (15 pages) |
| `AUDIT.md` | Audit of the earlier version: closed gaps, corrections, notation changes, independent confirmations |
| `original/J26-0380.pdf` | The earlier version that was audited |
| `verification/` | Verification scripts (Python standard library only) |
| `verification/data/` | Hilbert class polynomials H₋₁₂₄₀, H₋₁₅₆₀, the norm polynomials P₃₁, P₃₉, and the 36 values to 60 digits |

## Reproducing the computations

```bash
python3 verification/run_all.py
```

This runs 173 checks in about 3 seconds and needs no third-party packages. The checks use exact integer and rational arithmetic, plus the `decimal` module for high-precision numerics.

| Script | What it checks |
|---|---|
| `check_A_reduction.py` | the modular identities behind Theorem A as q-series (400 terms), the j–C relation, the branch choices, and Theorem A against the defining products |
| `check_B_genus.py` | reduced forms, fundamental units, genus-character values, every entry of the exponent table, Kronecker's limit formula for all genus characters, and the seven unit products to 100 digits |
| `check_C_radicals.py` | class groups of −1240 and −1560 by composition of forms, Hilbert class polynomials, exact divisibility Pₘ \| Ψ_D, and the root isolation in exact rational arithmetic |
| `check_D_values.py` | all 36 values from the closed forms, compared with the infinite products to 120 digits |

## Building the PDF

```bash
cd paper && latexmk -pdf main.tex
```
