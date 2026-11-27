# Audit of the original manuscript

**Original:** *Singular Values of Four Order-Ten Continued Fractions: Genus Characters and Higher Class Groups*, by Sumit Kumar Jha, 16 pages (`original/J26-0380.pdf`).
**Rewrite:** `paper/main.tex` (compiled to `paper/main.pdf`, 15 pages).
**Checks:** `verification/`. There are 173 automated checks and all pass; run `python3 verification/run_all.py`.

Every displayed formula, table entry, polynomial, interval and numerical claim in the original was recomputed independently. **No mathematical result of the original turned out to be false.** All seven unit products, both radical evaluations, and all thirty-six continued-fraction values agree with the defining infinite products to more than 120 digits. The problems were unjustified steps in proofs, a certificate that was cited but not supplied, and notation. Equation and section numbers below refer to the original.

## A. Gaps in proofs, now closed

| # | Location | Issue | Resolution |
|---|----------|-------|------------|
| A1 | Prop. 2.1, eq. (12) | "Since g(iy) > 1" was asserted without proof. Everything later depends on it (the choice of root of the cubic, positivity of u). | Proved: each factor of the product for g is ((1+x)(1−x⁵)/((1−x)(1+x⁵)))², and (1+x)(1−x⁵) − (1−x)(1+x⁵) = 2x(1−x⁴) > 0. |
| A2 | Prop. 2.1, eq. (7) | "G > 1 be the **unique real root**" of C G³ − C G² − 5G + 1. The cubic also has a real root in (0, 1) (its value is 1 at 0 and −4 at 1). | Restated as "the unique root in (1, ∞)". Same fix in Thm 7.1. |
| A3 | Prop. 2.1, choice of J⁴ | "The solution satisfying J(q) → 0 as q → 0⁺" picks a root by a limit, which is valid only if the two roots never cross. | Added: Y − 2u = (1−u)²/u > 0, so the roots are always distinct; by continuity J⁴ stays on one root, which the limit identifies. |
| A4 | Prop. 2.1, choice of sign for h₁² − h₂² | "The product definitions show h₁ > h₂ > 0" is not evident from the products. | Replaced by a continuity argument: h₁² − h₂² = ±W with W = (g−1)/√g > 0, so its sign is constant on (0,1); near q = 0 it is 4q + O(q²) > 0. |
| A5 | Lemma 6.1 | Irreducibility of P₃₁, P₃₉ rested on "exact factorizations" in a supplementary certificate that was not included. | Replaced by a short proof needing no factoring: j(τₘ) ∈ Q(Cₘ) by the j–C relation, j(τₘ) has degree h(D) over Q, and Cₘ is a root of Pₘ of degree h(D). So Pₘ is the minimal polynomial of Cₘ. This also yields Q(Cₘ) = Q(j(τₘ)) ⊇ Fₘ and [Fₘ(Cₘ):Fₘ] = 2 (previously stated without argument). |
| A6 | §6, "Cₘ satisfies E_D" | The reason j(τₘ) is a root of H_D was not given. | Added: τₘ = z of the reduced form [10, 0, m]. |
| A7 | Lemmas 6.1–6.2 | Cited "supplementary certificates" for H_D, the divisions and the interval bounds were not part of the submission. | Supplied: `check_C_radicals.py` computes all of them; coefficients are stored in `verification/data/`. |

## B. Points that needed correction or precision

| # | Location | Issue | Resolution |
|---|----------|-------|------------|
| B1 | Eq. (16) (Kronecker's limit formula) | Stated "for D < 0 fundamental", but the normalization √\|D\|/(2π) is only right when K has 2 roots of unity; for D = −3, −4 there is an extra factor w_D/2. | Stated for D < −4, with a note on D = −3, −4 (not needed here). |
| B2 | Proof of Thm 4.1 | "Genus characters are evaluated by Kronecker symbols at integers represented by the classes" — no recipe given. | Added the explicit rule (4.3): χ(𝔟₅) = (d⁺/5) or (d⁻/5), χ(𝔟₂) = (d⁺/2) or (d⁻/2), according to divisibility. Checked against a direct computation for every row. Table 2 now also lists h(d⁻), h(d⁺), w, so each exponent can be recomputed by hand. |
| B3 | Eq. (21) justification | "the corresponding basis quotients are i√(10m)/10 = τₘ and i√(10m)/2 = 5τₘ" was garbled. | Rewritten: z_{𝔟₁₀} = τₘ, z_{𝔟₂} = 5τₘ, and the √a factors give 5^{3/2}. Also 𝔟₂𝔟₅ = 𝔟₁₀ verified by composition. |
| B4 | Lemma 6.2, truncation | N = 80, r = 1/60000 (m = 31) and N = 9, r = 1/200000 (m = 39): correct but uneven and unexplained. | Uniform choice N = 10, r = 1/60000 for both, with the tail bound derived in the text (bound < 10⁻⁵⁰). |
| B5 | Lemma 6.2, H_D coefficients | The original claimed rigorous interval enclosures of the H_D coefficients with "explicit bounds" recorded in a supplement. | The scripts compute H_D at 300 digits; every coefficient is within 10⁻¹²⁹ of an integer. The paper states exactly this (it is a high-precision floating-point computation with a large margin, not interval arithmetic). The exact divisibility Pₘ \| Ψ_D is an independent consistency check. |
| B6 | Lemma 5.1 | "maximal real subfields of their genus fields" was asserted without saying what the genus field is. | Genus field defined (adjoin square roots of the prime discriminants). |

## C. Presentation and notation

* **Overloaded symbols.** The original reused letters for unrelated objects. The rewrite separates them:

  | Object | Original | Rewrite |
  |---|---|---|
  | product (q^r;q⁵)(q^{5−r};q⁵) | P_r | Θ_r |
  | norm polynomial | P_m | P_m (kept) |
  | u⁻¹ − 2 + 3u | H | Y |
  | Hilbert class polynomial | H_D | H_D (kept) |
  | (G−1)/√G | E | W |
  | X^{5h} H_D(…) | E_D | Ψ_D |
  | isolating intervals | J₃₁, J₃₉ | 𝓘₃₁, 𝓘₃₉ |
  | ideal classes in Lemma 3.1 | B, C | 𝔟, 𝔠 (C is the eta quotient) |
  | classes above 2, 5, 10 | B₂, B₅, B₁₀ | 𝔟₂, 𝔟₅, 𝔟₁₀ |
  | Kronecker invariant | F(A) | Φ(𝔞) (F_m is a field) |
  | root of the cubic | G (= g) | g directly |
  | fundamental units | both ε_d and e_d | ε_d only |

* **Definitions added.** Fundamental and prime discriminants, reduced forms (with the boundary convention spelled out), Gauss composition, genus, genus character (via a factorization D = d⁻d⁺), the Kronecker symbol at 2, w_d, ε_d, the genus field, and Γ₀(10).
* **Jargon removed.** "Higher class groups" (which also suggests algebraic K-theory) dropped from the title, which now reads "…genus characters and class polynomials", and replaced in the text by "class groups with elements of order four"; "Hauptmodul" explained as "generates the field of modular functions for Γ₀(10)"; "basis quotients", "usual boundary convention" and "certified root isolation" replaced by the actual statements.
* **Main results up front.** The introduction now states Theorems A, B, C explicitly.
* **New material.** A numerical table of all 36 values; P₃₉ written out in an appendix (the original said only that the norm "specifies it more economically"); a description of the verification scripts.
* **References.** Added Rajkhowa–Saikia (who introduced I and J) and the arXiv number of Aricheta–Guadalupe. Cohen's book, listed but never cited in the original, is now cited for reduction and composition algorithms.
* **Author information.** Full postal address and e-mail, and an author-contributions statement, added.

## D. Independent confirmations

* The product definitions of I, J, T₁, T₂ and g match those of Aricheta–Guadalupe (arXiv:2404.05756); for T_r this uses (−x;q⁵)(x;q⁵) = (x²;q¹⁰). Checked as q-series.
* Identities (11), (13), (14) and the j–C relation: checked as q-series to 400 terms.
* Table 1 (reduced forms) and Table 2 (all signs and exponents) recomputed from scratch. Real-quadratic class numbers h(d⁺) were recomputed from L(1, χ) and the fundamental unit, not looked up.
* All twelve units in (23) are fundamental (smallest solution of X² − dY² = ±4). Also e₅⁶ = 9 + 4√5 and e₁₆₅³ = 1079 + 84√165.
* Kronecker's limit formula (16): checked numerically for all 27 nontrivial genus characters of the seven discriminants.
* Lemma 5.1: class groups confirmed by explicit composition of forms (element orders {1:1, 2:3, 4:4} and {1:1, 2:7, 4:8}).
* P₃₁ coefficients exactly as printed; P₃₁ \| Ψ₋₁₂₄₀ and P₃₉ \| Ψ₋₁₅₆₀ exactly, quotients of degree 40 and 80.
* Lemma 6.2: all four claims checked in exact rational arithmetic.
* The m = 1 values are consistent with the original's statement that they appear in Aricheta–Guadalupe, Example 5.10; that example itself was not consulted.
