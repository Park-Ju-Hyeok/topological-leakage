# Quantifying and preventing topological leakage in discrete cochain dynamics

*(AI-assisted working draft, not peer reviewed)*

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25341178.svg)](https://doi.org/10.5281/zenodo.25341178)

**Author:** Park JuHyeok ([ORCID 0009-0003-7180-273X](https://orcid.org/0009-0003-7180-273X))  
**Status:** working draft · 2026-12-18 (before peer review)  
**Document:** [`paper/main.pdf`](paper/main.pdf) (source: [`paper/main.tex`](paper/main.tex), Markdown version: [`docs/summary_en.md`](docs/summary_en.md))

## Summary

When linear dynamics `A` are iterated on cochains of a mesh or simplicial complex, a harmonic (topological) component may arise from the exact component; this is called "leakage".
This repository has two parts:

1. **Preventing leakage (Sections 2–4).** The smallest modification `E` that blocks leakage permanently, with numerical experiments on 1-cochains of triangle meshes.
2. **Quantifying leakage (Section 5).** How much of the mismatch between dimensions is harmonic, through the mismatch operator `D_k` and the topological leakage ratio `L_k`, with a closed-form worst case and an exact suppression condition.

```math
\eta^*=\min\{\|E\|:\ H(A+E)^nP_B=0\ \forall n\ge 0\}\;=\;\min_{B\subseteq V\subseteq K}\|(I-P_V)AP_V\|
```

Here `B` is the gradient component, `K = B ⊕ Z` is the subspace orthogonal to the harmonic component, and `H` is the orthogonal projection onto the harmonic component. The one-step leakage is `β = ‖H A P_B‖`.

## Part I: Preventing leakage (Sections 2–4)

| | |
|---|---|
| Theorems 1–2 | Leakage is blocked ⇔ there is an invariant subspace `V` with `B ⊆ V ⊆ K`. Hence `η*` is a problem of choosing `V`. |
| Theorem 3 | `β ≤ η* ≤ min(ε_B, a)`. If `dim Z ≤ 1`, then `η* = min(ε_B, a)`. `η* > 0` is possible even when `β = 0` (two-step leakage example). |
| Theorem 4 | If `dim Z ≥ 2`, an intermediate subspace can give `η*` smaller than `min(ε_B, a)` (example with `η* = 0`). |
| Theorem 5 | If `A` is self-adjoint, restricting `E` to be self-adjoint gives the same operator-norm minimum, and PSD is preserved. |
| Implementation | `V = K` is a modification of rank at most `q`, with extra cost `O(Nq)`. It does not increase the one-step error (no multi-step guarantee is proved). |
| Numerical experiments | Restricting to a local stencil makes the modification much larger and can push the spectral radius above 1. Zero leakage improves accuracy only slightly, and if circulation generation is physical, projection increases the error. |

The full experiment tables are in Section 4 of [`paper/main.pdf`](paper/main.pdf).

## Part II: Quantifying leakage (Section 5)

Setting: a cochain complex `C⁰ → C¹ → C² → ⋯` with dynamics `ẋ_k = A_k x_k` in each degree.

- **Mismatch operator:** `D_k = δ_k A_k − A_{k+1} δ_k`, which measures how far `A` is from commuting with the coboundary `δ_k`.
- **Topological leakage ratio** (for `D_k x ≠ 0`): `L_k(x) = ‖P_{H^{k+1}} D_k x‖ / ‖D_k x‖`.
- With `T = P_H A_{k+1}|_B` and `S = P_Z A_{k+1}|_B`, put `R(u) = ‖Tu‖ / √(‖Tu‖² + ‖Su‖²)`. Then `L_k(x) ≤ R(δ_k x)`.

| | |
|---|---|
| Proposition 1 | Mismatch evolution `ṙ_k = A_{k+1} r_k + D_k x_k`, defect identity `δ_{k+1} D_k + D_{k+1} δ_k = 0`, and a nonlinear Grönwall bound. |
| Proposition 2 | Formula for `L_k`, the bound `‖h‖/√(‖c‖²+‖h‖²)` with equality iff `q = b`, the harmonic identity, and `L_k ≡ 0` for self-adjoint `A_{k+1}` that preserves `H`. |
| Example (4-cycle) | `L_0 = 1` is possible; a symmetric PSD family gives `L_0 = 1/√(1+μ) → 1`, so symmetry and PSD alone do not bound `L_k` away from 1. |
| Proposition 3 | If `‖T‖ ≤ τ` and `S` is injective with smallest singular value `σ`, then `R ≤ τ/√(τ²+σ²)`. |
| Theorem 6 | `R_max = √λ_max(W^{-1/2} G W^{-1/2})`, with `G = T*T`, `F = S*S`, `W = (G+F)|_{N^\perp}`|_{N^⊥}`, `N = ker T ∩ ker S` (a generalized eigenvalue formula). |
| Theorem 7 | If `T ≠ 0`: `R_max < 1 ⇔ ker S ⊆ ker T`. |
| Remark 1 | `R_max` is sharp: for a given `A_{k+1}` some `x` and `A_k` attain it. **Added when merging; not in the original A-01 note.** |

Notation changes from the A-01 note, to avoid clashes with Part I: Theorems 8 and 9 of the note are Theorems 6 and 7 here; `Z^{k+1}` was written `B*_{k+1}`; `F = S*S` was written `H`; `W = (G+F)|_{N^⊥}` was written `K`; the Lipschitz constant `L` is `Λ`; the example parameter `ε` of Examples 6.1/6.2 is `μ` (`ε_B` is used in Part I). Two things were made explicit during the merge: why `G` and `F` map into `N^⊥` (needed in the proof of Theorem 6), and a short proof of the nonlinear bound of Proposition 1(c).

There is no mesh-level experiment for Part II. It has only the numerical checks in `code/check_leakage_ratio.py` (below).

## Proof status — read this first

| Tag | Meaning | Applies to |
|---|---|---|
| **[A]** | Analytic proof written in the document (standard linear algebra) | Theorems 1–7, Propositions 1–3, Remarks 1–2, and the one-step guarantee of Section 3.3. Not machine-verified |
| **[N]** | Floating-point numerical experiment. Fixed seeds, rerunnable by script | All tables in Sections 4.1–4.3. The `η*` values in Section 4.1 are **upper bounds** from local optimization, not minima |
| **[N]** example check | Small explicit examples checked by computation | Examples of Sections 2.3 and 2.4 (`check_examples.py`); the 4-cycle examples, Propositions 1–3, Theorems 6–7 and Remark 1 on a 12-edge triangulated annulus and on 600 random `(T, S)` (`check_leakage_ratio.py`). These are checks, not proofs |
| **[H]** | Observation without proof | "Local V=K may be unstable in long-time integration"; no intermediate-dimensional `V` better than local V=K was found (not a proof that none exists) |
| **[Open]** | Not checked | See "Limitations" below |

Rerun status: `bash run_all.sh` was run in the environment of `logs/environment.txt` (Python 3.12.3, NumPy 2.5.4, SciPy 1.18.1) and the logs were saved in `logs/`.
`check_examples.py` passed, and the output of the three experiments matched the numbers in the Section 4 tables to rounding. The comparison was made by reading the numbers; there is no automatic comparison script.
`check_leakage_ratio.py` was added later and run in an environment with the same versions; its log is `logs/check_leakage_ratio_py.log` (all checks passed). The other four scripts were not changed and were not rerun after Part II was added; `run_all.sh` now also runs the new script. The PDF was rebuilt with XeLaTeX.

Limitations (summary of Section 7): the novelty of the theorems in the literature has not been investigated. No actually trained SNN or fluid surrogate was tested (surrogate errors are artificial random noise), and nonlinear Navier–Stokes is not treated. The locality experiments cover only one direction of refinement of the annulus mesh and one set of random weights. Non-uniform cells with mass matrices, local optimization with stability constraints, and low-dimensional bases for large meshes were not tested. For Part II: no mesh-level experiment relates `L_k` or `R_max` to the accuracy of a real surrogate; `L_k` is a relative measure (a mismatch with ratio 1 can be harmless if it is tiny); the nonlinear case has only the Grönwall bound.

## Repository layout

```
paper/main.tex             manuscript (XeLaTeX)
paper/main.pdf             compiled document
docs/summary_en.md         Markdown version (includes code appendix of Sec. 4)
code/exp1_dense_correction.py   Sec. 4.1, dense correction
code/exp2_local_stencil.py      Sec. 4.2, local stencil restriction, circumferential refinement
code/exp3_accuracy.py           Sec. 4.3, accuracy (Cases 1, 2)
code/check_examples.py          checks of the Sec. 2.3, 2.4 examples
code/check_leakage_ratio.py     checks of Sec. 5 (examples, Propositions 1-3, Theorems 6-7, Remark 1)
logs/                      run logs and environment
run_all.sh                 rerun everything (about 2 minutes on 1 core)
requirements.txt           numpy, scipy
CHECKSUMS.sha256           SHA-256 of the main files
```

## Reproduction

```bash
pip install -r requirements.txt

# run everything (logs are written to logs/)
bash run_all.sh

# one at a time
cd code
python3 check_examples.py
python3 check_leakage_ratio.py
python3 exp1_dense_correction.py
python3 exp2_local_stencil.py
python3 exp3_accuracy.py

# build the document (XeLaTeX)
cd paper && latexmk -xelatex main.tex
```

After any change to `paper/`, `docs/` or `code/`, regenerate `CHECKSUMS.sha256`.

## Citation

DOI: [10.5281/zenodo.25341178](https://doi.org/10.5281/zenodo.25341178) (Zenodo). See [`CITATION.cff`](CITATION.cff) (GitHub's *Cite this repository* button).

## AI assistance statement

This work was produced with substantial help from Claude (Anthropic). Claude also prepared the repository structure, the LaTeX conversion of the manuscript, and the merge of the quantification part (Section 5).
The document has **not been peer reviewed.** Please re-check the proofs and numbers yourself, and report any errors as an issue.

## License

- **Code** (`code/`): MIT — [`LICENSE`](LICENSE)
- **Document text** (`paper/`, `docs/`): CC BY 4.0 — https://creativecommons.org/licenses/by/4.0/ (sharing and adaptation allowed with attribution to Park JuHyeok)

## Integrity

`CHECKSUMS.sha256` holds the SHA-256 of the compiled document, the Markdown version and the code. Check with `sha256sum -c CHECKSUMS.sha256` (Linux/macOS) or
`Get-FileHash paper\main.pdf -Algorithm SHA256` (PowerShell).
