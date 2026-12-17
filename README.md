# Quantifying and preventing topological leakage in discrete cochain dynamics

*(AI-assisted working draft, not peer reviewed)*

**Author:** Park JuHyeok ([ORCID 0009-0003-7180-273X](https://orcid.org/0009-0003-7180-273X))  
**DOI:** [10.5281/zenodo.25341178](https://doi.org/10.5281/zenodo.25341178)  
**Status:** working draft · 2026-12-18 (before peer review)  
**Document:** [`paper/main.pdf`](paper/main.pdf) (source: [`paper/main.tex`](paper/main.tex), Markdown version: [`docs/summary_en.md`](docs/summary_en.md))

## Summary

When linear dynamics `A` are iterated on cochains of a mesh or simplicial complex, a harmonic (topological) component may arise from the exact component; this is called "leakage".
This project has two parts:

1. **Preventing leakage (Part I, in the current draft).** The smallest modification `E` that blocks leakage permanently, with numerical experiments on 1-cochains of triangle meshes.
2. **Quantifying leakage (Part II, planned, not yet in the manuscript).** How much leakage a given `A` produces across dimensions, defined through the inter-dimensional mismatch operator and a topological leakage ratio (see "Part II" below).

```math
\eta^*=\min\{\|E\|:\ H(A+E)^nP_B=0\ \ \forall n\ge 0\}\;=\;\min_{B\subseteq V\subseteq K}\|(I-P_V)AP_V\|
```

Here `B` is the gradient component, `K = B ⊕ Z` is the subspace orthogonal to the harmonic component, and `H` is the orthogonal projection onto the harmonic component. The one-step leakage is `β = ‖H A P_B‖`.

## Part I: Preventing leakage (in the current draft)

| | |
|---|---|
| Theorems 1–2 | Leakage is blocked ⇔ there is an invariant subspace `V` with `B ⊆ V ⊆ K`. Hence `η*` is a problem of choosing `V`. |
| Theorem 3 | `β ≤ η* ≤ min(ε_B, a)`. If `dim Z ≤ 1`, then `η* = min(ε_B, a)`. `η* > 0` is possible even when `β = 0` (two-step leakage example). |
| Theorem 4 | If `dim Z ≥ 2`, an intermediate subspace can give `η*` smaller than `min(ε_B, a)` (example with `η* = 0`). |
| Theorem 5 | If `A` is self-adjoint, restricting `E` to be self-adjoint gives the same operator-norm minimum, and PSD is preserved. |
| Implementation | `V = K` is a modification of rank at most `q`, with extra cost `O(Nq)`. It does not increase the one-step error (no multi-step guarantee is proved). |
| Numerical experiments | Restricting to a local stencil makes the modification much larger and can push the spectral radius above 1. Zero leakage improves accuracy only slightly, and if circulation generation is physical, projection increases the error. |

The full experiment tables are in Section 4 of [`paper/main.pdf`](paper/main.pdf).

## Part II: Quantifying leakage (planned, not yet in `main.tex` / `summary_en.md`)

These definitions come from the separate A-01 note and have **not yet been integrated** into the manuscript, the code or the experiments of this repository. Nothing below is covered by the proof-status tags in the next section until it is added.

- **Inter-dimensional mismatch operator:** `D_k = δ_k A_k − A_{k+1} δ_k`, which measures how far `A` is from commuting with the coboundary `δ_k`.
- **Topological leakage ratio** (for `D_k x ≠ 0`):

```math
\mathcal{L}_k(x)=\frac{\|P_{\mathcal{H}^{k+1}}D_kx\|}{\|D_kx\|}
```

- **Maximum leakage ratio:** Theorem 8 (generalized eigenvalue formula).
- **Suppression condition:** Theorem 9 (`ker S ⊆ ker T`).

The theorem numbers 8–9 follow the A-01 note and will be renumbered when merged. The definitions of `S` and `T` and the proofs are to be taken from A-01.

## Proof status — read this first

| Tag | Meaning | Applies to |
|---|---|---|
| **[A]** | Analytic proof written in the document (standard linear algebra) | Theorems 1–5 and the one-step guarantee of Section 3.3. Not machine-verified |
| **[N]** | Floating-point numerical experiment. Fixed seeds, rerunnable by script | All tables in Sections 4.1–4.3. The `η*` values in Section 4.1 are **upper bounds** from local optimization, not minima |
| **[N]** example check | Small explicit examples checked by computation | Examples of Sections 2.3 and 2.4 (`check_examples.py`) |
| **[H]** | Observation without proof | "Local V=K may be unstable in long-time integration"; no intermediate-dimensional `V` better than local V=K was found (not a proof that none exists) |
| **[Open]** | Not checked | See "Limitations" below. Part II (`D_k`, `L_k`, Theorems 8–9) is not yet in the repository |

Rerun status: `bash run_all.sh` was run in the environment of `logs/environment.txt` (Python 3.12.3, NumPy 2.5.4, SciPy 1.18.1) and the logs were saved in `logs/`.
`check_examples.py` passed, and the output of the three experiments matched the numbers in the Section 4 tables to rounding. The comparison was made by reading the numbers; there is no automatic comparison script. This applies to Part I only.

Limitations (summary of Section 6): the novelty of the theorems in the literature has not been investigated. No actually trained SNN or fluid surrogate was tested (surrogate errors are artificial random noise), and nonlinear Navier–Stokes is not treated. The locality experiments cover only one direction of refinement of the annulus mesh and one set of random weights. Non-uniform cells with mass matrices, local optimization with stability constraints, and low-dimensional bases for large meshes were not tested. Part II has no numerical experiments yet.

## Repository layout

```
paper/main.tex             manuscript (XeLaTeX)
paper/main.pdf             compiled document
docs/summary_en.md         Markdown version (includes code appendix)
code/exp1_dense_correction.py   Sec. 4.1, dense correction
code/exp2_local_stencil.py      Sec. 4.2, local stencil restriction, circumferential refinement
code/exp3_accuracy.py           Sec. 4.3, accuracy (Cases 1, 2)
code/check_examples.py          checks of the Sec. 2.3, 2.4 examples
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
python3 exp1_dense_correction.py
python3 exp2_local_stencil.py
python3 exp3_accuracy.py

# build the document (XeLaTeX)
cd paper && latexmk -xelatex main.tex
```

After any change to `paper/` or `docs/`, regenerate `CHECKSUMS.sha256`.

## Citation

DOI: [10.5281/zenodo.25341178](https://doi.org/10.5281/zenodo.25341178) (Zenodo).

See [`CITATION.cff`](CITATION.cff) (GitHub's *Cite this repository* button). Update its `title` to match this README and add the DOI:

```yaml
doi: 10.5281/zenodo.25341178
```

## AI assistance statement

This work was produced with substantial help from Claude (Anthropic). Claude also prepared the repository structure and the LaTeX conversion of the manuscript.
The document has **not been peer reviewed.** Please re-check the proofs and numbers yourself, and report any errors as an issue.

## License

- **Code** (`code/`): MIT — [`LICENSE`](LICENSE)
- **Document text** (`paper/`, `docs/`): CC BY 4.0 — https://creativecommons.org/licenses/by/4.0/ (sharing and adaptation allowed with attribution to Park JuHyeok)

## Integrity

`CHECKSUMS.sha256` holds the SHA-256 of the compiled document, the Markdown version and the code. Check with `sha256sum -c CHECKSUMS.sha256` (Linux/macOS) or
`Get-FileHash paper\main.pdf -Algorithm SHA256` (PowerShell).
