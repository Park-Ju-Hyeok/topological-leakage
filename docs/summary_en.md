# Minimal modifications that prevent harmonic leakage on meshes and simplicial complexes

## Abstract

When linear dynamics are iterated, a harmonic component may arise from the exact component; we call this "leakage". This document sets out the theory of the smallest modification that blocks leakage permanently, together with numerical experiments on triangle meshes and simplicial neural networks (SNNs).

- The size of the minimal modification is equivalent to the problem of choosing one invariant subspace.
- Removing only the harmonic component (V=K) is cheap because it is low-rank.
- Restricting the modification to the local stencil of the mesh makes it much larger, and in the experiments stability could also be lost.
- Driving leakage to zero often did not improve accuracy much. If circulation generation is genuine physics, projection is harmful.

## 1. Setting

### 1.1 Hodge decomposition on a mesh

Let \(C^1=\mathbb R^N\) be the space of values on edges (1-cochains). \(\delta_0\) is the vertex-to-edge difference, \(\delta_1\) is the edge-to-triangle curl, and \(\delta_1\delta_0=0\). Then the orthogonal decomposition
\[
C^1=B\oplus Z\oplus\mathcal H,\quad B=\operatorname{im}\delta_0,\ Z=\operatorname{im}\delta_1^*,\ \mathcal H=\ker\delta_0^*\cap\ker\delta_1
\]
holds. Here \(K=B\oplus Z=\mathcal H^\perp\), \(L_1=\delta_0\delta_0^*+\delta_1^*\delta_1\), and \(H,P_V\) are orthogonal projections. In a two-dimensional domain, \(q=\dim\mathcal H\) is the number of holes.

| Symbol | Fluids and meshes | SNN |
|---|---|---|
| \(B\) | potential (gradient) flow | signal coming up from nodes |
| \(Z\) | rotational part | signal coming down from faces |
| \(\mathcal H\) | circulation around holes | topological features |
| \(A\) | (linearization of) the time-stepping operator | (Jacobian of) a layer operator |

The theory uses only the orthogonal decomposition \(B\oplus Z\oplus\mathcal H\), so it applies unchanged to a general degree \(k\).

If cell sizes are non-uniform and the inner product is given by a mass matrix \(M\), apply the theory after replacing \(A\) with \(\tilde A=M^{1/2}AM^{-1/2}\).

### 1.2 Problem

\[
\eta^*=\min\{\|E\|:\ H(A+E)^nP_B=0\ \ \forall n\ge0\}
\]
We use the following three quantities:
\[
\beta=\|HAP_B\|,\qquad\varepsilon_B=\|(I-P_B)AP_B\|,\qquad a=\|HAP_K\|
\]
\(\beta\) is the amount leaking in a single step from now. Unless stated otherwise, the norm is the operator norm.

## 2. Theory

### 2.1 Invariant subspace condition

**Theorem 1.** \(H(A+E)^nP_B=0\) for all \(n\) if and only if there is a \(V\) with \(B\subseteq V\subseteq K\) and \((A+E)V\subseteq V\).

**Proof.** If the condition holds, then \(V=\operatorname{span}\{(A+E)^nB:n\ge0\}\) contains \(B\), is invariant, and is orthogonal to \(\mathcal H\). Conversely, if such a \(V\) exists, then \((A+E)^nB\subseteq V\subseteq K\). \(\square\)

### 2.2 Geometric form

Let \(\mathcal V=\{V:B\subseteq V\subseteq K\}\).

**Theorem 2.** \(\eta^*=\min_{V\in\mathcal V}\|(I-P_V)AP_V\|\).

**Proof.** If \((A+E)V\subseteq V\), then \((I-P_V)(A+E)P_V=0\), so \(\|E\|\ge\|(I-P_V)AP_V\|\). The choice \(E=-(I-P_V)AP_V\) attains equality. The family of \(V=B\oplus W\) (\(W\subseteq Z\)) is compact and the objective is continuous, so the minimum exists. \(\square\)

This proof also holds verbatim for the Frobenius norm.

### 2.3 Upper and lower bounds

**Theorem 3.** \(\beta\le\eta^*\le\min(\varepsilon_B,a)\).

**Proof.** If \(V\in\mathcal V\), then \(H(I-P_V)=H\) and \(P_VP_B=P_B\), so \(HAP_B=H[(I-P_V)AP_V]P_B\). The upper bound follows by substituting \(V=B\) and \(V=K\). \(\square\)

If \(\dim Z\le1\), then \(\mathcal V=\{B,K\}\), so \(\eta^*=\min(\varepsilon_B,a)\).

**\(\eta^*>0\) is possible even when \(\beta=0\).** Let \(B,Z,\mathcal H\) each be one-dimensional with unit vectors \(b,z,h\). If \(A=t(zb^T+hz^T)\) with \(t\ne0\), then \(\beta=0\), but \(\varepsilon_B=a=|t|\), so \(\eta^*=|t|\). This is because it leaks in two steps, \(b\to z\to h\).

### 2.4 An intermediate subspace can be better

**Theorem 4.** If \(\dim Z\ge2\), it is possible that \(\eta^*<\min(\varepsilon_B,a)\).

**Example.** On the disjoint union of two filled triangles and one hollow triangle, \(\dim Z=2\) and \(\dim\mathcal H=1\). For a unit vector \(b\in B\), orthonormal \(z_1,z_2\in Z\), \(h\in\mathcal H\) and \(s>0\), let \(A=s(z_1b^T+hz_2^T)\). Then \(\varepsilon_B=a=s\), but \(\eta^*=0\). Since \(Ab=sz_1\), \(Az_1=0\), and vectors of \(B\) orthogonal to \(b\) are mapped to 0, the subspace \(V=B\oplus\operatorname{span}\{z_1\}\) is invariant. Note that this \(A\) is a nonlocal operator connecting separate components.

For \(\dim Z\ge2\) there is no general algorithm for computing \(\eta^*\). Here an upper bound is obtained by nonconvex optimization.

### 2.5 Self-adjoint dynamics

**Theorem 5.** If \(A=A^*\), then in the operator norm the minimum remains \(\eta^*\) even when restricted to \(E=E^*\). If \(A\) is PSD, it remains PSD after the modification.

**Proof.** With \(P=P_V\), \(Q=I-P\) and \(E=-(QAP+PAQ)\), we have \(A+E=PAP+QAQ\). Since \(E\) consists only of two mutually adjoint off-diagonal blocks, \(\|E\|=\|QAP\|\). \(\square\)

In the Frobenius norm this symmetric modification has size \(\sqrt2\|QAP\|_F\), so the "no extra cost" statement does not hold.

## 3. How to apply

### 3.1 Meshes and fluids

- Uniform diffusion \(I-\Delta t\,L_1\) preserves the decomposition, so \(\eta^*=0\).
- Heterogeneous viscosity, distorted grids and learned surrogate models can mix the components.
- Incompressible flow removes \(B\) by pressure projection. To see "rotation to circulation" leakage, the source must be taken as \(Z\). If the state space is only \(Z\oplus\mathcal H\), there is no intermediate space and \(\eta^*=\|HAP_Z\|\).
- Circulation created by no-slip boundaries or external forces is legitimate physics and must not be blocked.

### 3.2 SNN

- A linear layer whose filter is \(h_0I+\sum a_iL_{down}^i+\sum b_iL_{up}^i\) and which only mixes channels automatically has \(\eta^*=0\).
- Leakage mainly arises from elementwise nonlinear activations, per-edge weights and attention.
- If \(A_\ell\) differs between layers, choose the subspaces layer by layer so that \(V_0=B\) and \(A_\ell V_{\ell-1}\subseteq V_\ell\subseteq K\).
- \(\|(I-P_V)AP_V\|_F^2\) can be used as a training penalty.
- For nonlinear layers, subtracting the harmonic component from the output is the reliable option. A Jacobian correction is valid only near one state.

### 3.3 Low-rank implementation of V=K

The modification \(E=-HA(I-H)\) is dense but has rank at most \(q\). Let \(U\) be the matrix whose columns are an orthonormal basis of the range of \(H\). After computing \(y=Ax\), it suffices to apply
\[
y\leftarrow y-U\big(U^T(y-AUU^Tx)\big)
\]
If \(AU\) is precomputed, the extra cost is \(O(Nq)\). Pre-existing circulation is left as \(A\) gives it, and only newly created circulation is removed.

**One-step guarantee.** If the true value \(y^*\) has no harmonic component, then
\[
\|(I-H)y-y^*\|^2=\|y-y^*\|^2-\|Hy\|^2
\]
so removing the harmonic component does not increase the one-step error. No guarantee over multiple steps has been proved.

### 3.4 Closed form of the local correction (V=K, Frobenius)

Suppose column \(j\) of \(E\) is nonzero only on the neighborhood \(N(j)\). The condition is \(U^T(A+E)=\Lambda U^T\) (\(\Lambda\) is \(q\times q\)). Let \(U_N\) be the rows \(N(j)\) of \(U\), and \(u_j\) the column vector formed from row \(j\) of \(U\). Then
\[
t_j=\Lambda u_j-U^TAe_j,\qquad (Ee_j)_{N(j)}=U_N(U_N^TU_N)^+t_j
\]
and \(\Lambda\) is the least-squares solution minimizing \(\sum_j t_j^T(U_N^TU_N)^+t_j\). Every \(t_j\) must lie in the range of \(U_N^T\) (it suffices that the columns of \(U_N\) are linearly independent).

## 4. Experiments

All experiments use 1-cochains on two-dimensional triangle meshes. The code is in the appendix.

### 4.1 Dense correction (annulus mesh: 32 edges, dim B=15, dim Z=16, q=1)

Operators: uniform diffusion \(I-0.1L_1\); heterogeneous diffusion \(I-0.1\,\mathrm{diag}(c/\bar c)L_1\) with \(c=e^{0.8\xi}\), \(\xi\) standard normal; Jacobian of a tanh layer \(D(I-0.1L_1)\).

Operator norm:

| Operator | β | η* upper bound found | ε_B (V=B) | a (V=K) |
|---|---|---|---|---|
| uniform diffusion | 0 | 0 | 0 | 0 |
| heterogeneous diffusion | 0.260 | 0.278 | 0.819 | 0.306 |
| tanh layer Jacobian | 0.096 | 0.117 | 0.209 | 0.150 |

Frobenius norm:

| Operator | β | η* upper bound found | ε_B | a |
|---|---|---|---|---|
| heterogeneous diffusion | 0.260 | 0.306 | 0.989 | 0.306 |
| tanh layer Jacobian | 0.096 | 0.147 | 0.374 | 0.150 |

The gain from an intermediate subspace depends on the norm and the operator. Operator-norm optimization was approximated by the Schatten-24 norm, and the values are upper bounds obtained by local optimization.

### 4.2 Local stencil restriction (same mesh, heterogeneous diffusion)

The stencil consists of edges sharing a vertex (7 per column on average).

| Modification | Frobenius | Operator norm | Spectral radius |
|---|---|---|---|
| dense V=K | 0.306 | 0.306 | 1.000 |
| local V=K | 0.675 | 0.569 | **1.0095** |
| local V=B | 1.114 | 0.890 | 0.999 |

- The maximum leakage over 200 steps is 0.78 without modification; for the three modifications it is at the level of numerical error.
- Local V=K has spectral radius above 1 and may grow in long-time integration.
- The best over intermediate dimensions dim W=1–15 was 0.689; nothing better than local V=K (0.675) was found. This is not a proof that none exists.

Circumferential refinement:

| Edges | dense a (Frobenius) | local Frobenius | local operator norm |
|---|---|---|---|
| 32 | 0.306 | 0.675 | 0.569 |
| 64 | 0.282 | 0.856 | 0.503 |
| 128 | 0.331 | 1.448 | 0.829 |
| 256 | 0.347 | 2.128 | 0.910 |
| 512 | 0.340 | 2.953 | 0.878 |

### 4.3 Accuracy (1 or 3 holes, 50 steps, mean relative error over 5 random draws)

The initial value has zero harmonic component. "Hodge" is the method \(P_BAP_B+P_ZAP_Z+HAH\), which blocks all mixing among the three components.

**Case 1.** The truth is uniform diffusion \(I-0.05L_1\); the surrogate adds normal random noise of size σ on the stencil.

σ = 0.002:

| Edges, holes | no modification | V=K | V=B | Hodge |
|---|---|---|---|---|
| 448, 1 | 0.205 | 0.200 | 0.186 | 0.169 |
| 422, 3 | 0.201 | 0.166 | 0.174 | 0.132 |
| 1680, 1 | 0.232 | 0.230 | 0.211 | 0.187 |
| 1522, 3 | 0.222 | 0.214 | 0.203 | 0.170 |

σ = 0.0005:

| Edges, holes | no modification | V=K | V=B | Hodge |
|---|---|---|---|---|
| 448, 1 | 0.051 | 0.050 | 0.047 | 0.042 |
| 422, 3 | 0.049 | 0.041 | 0.043 | 0.033 |
| 1680, 1 | 0.057 | 0.057 | 0.052 | 0.047 |
| 1522, 3 | 0.055 | 0.053 | 0.050 | 0.042 |

The improvement was about 1–17% for V=K and about 17–34% for Hodge. (σ=0.01 was excluded from the comparison because errors exceeded 100%.)

**Case 2.** The truth itself has heterogeneous viscosity \(I-0.05\,\mathrm{diag}(2c/\max c)L_1\), and the surrogate equals the truth. Here circulation generation is physical, and the errors introduced by the modification are as follows.

| Edges, holes | V=K | V=B | Hodge |
|---|---|---|---|
| 448, 1 | 0.071 | 0.578 | 0.615 |
| 422, 3 | 0.112 | 0.552 | 0.601 |
| 1680, 1 | 0.026 | 0.479 | 0.519 |
| 1522, 3 | 0.068 | 0.520 | 0.567 |

## 5. Recommended procedure

1. First check which component couplings the true dynamics forbids. If circulation generation is physical, do not block it.
2. Compute \(\beta\). No modification can be smaller than this.
3. If only circulation generation is forbidden, use the low-rank projection of Section 3.3.
4. If all three components separate in your problem, consider the Hodge block projection. Projecting onto \(B,Z\) requires solving linear systems and is more expensive.
5. Optimize \(V\) only when the original dynamics must be changed as little as possible.
6. If locality is essential, impose a stability condition as well.

\(\eta^*\) is the minimal modification cost for blocking leakage, not a measure of accuracy.

## 6. Limitations and open problems

- The theorems are standard linear algebra on invariant subspaces; their novelty in the literature has not been investigated.
- No actually trained SNN or fluid surrogate was tested. The surrogate errors are artificial random noise.
- Nonlinear Navier–Stokes is not treated.
- The locality experiments cover only one direction of refinement of the annulus mesh and one set of random weights.
- Non-uniform cells with mass matrices, local optimization with stability constraints, and low-dimensional bases for large meshes (low-frequency, Krylov) were not tested.
- Next step: train a small SNN and compare the four methods of Section 4.3.

## Appendix. Reproduction code

Required packages are NumPy and SciPy.

### A. Dense correction (4.1)

```python
"""Apply A-04 Theorems 22/23 to 1-cochains on a triangle mesh with a hole."""
import numpy as np
from scipy.linalg import null_space, orth
from scipy.optimize import minimize

# 1) Annulus mesh: n vertices on each of the inner and outer circles -> 1-dim harmonic part
n = 8
tris = []
for i in range(n):
    j = (i + 1) % n
    tris += [(i, j, n+i), (j, n+j, n+i)]
tris = [tuple(sorted(t)) for t in tris]
edges = sorted({e for a, b, c in tris for e in [(a, b), (a, c), (b, c)]})
eid = {e: i for i, e in enumerate(edges)}
d0 = np.zeros((len(edges), 2*n)); d1 = np.zeros((len(tris), len(edges)))
for i, (a, b) in enumerate(edges):
    d0[i, a], d0[i, b] = -1, 1
for t, (a, b, c) in enumerate(tris):
    d1[t, eid[b, c]], d1[t, eid[a, c]], d1[t, eid[a, b]] = 1, -1, 1
B, Z = orth(d0), orth(d1.T)
H = null_space(np.vstack([d0.T, d1]))
L1 = d0 @ d0.T + d1.T @ d1
N, m = len(edges), Z.shape[1]
print(f"edges={N}, dim B={B.shape[1]}, dim Z={m}, dim H={H.shape[1]}")

def norm(M, kind):
    return np.linalg.norm(M, 2 if kind == "op" else "fro")

def leak(V, A):                      # (I-P_V) A V
    AV = A @ V
    return AV - V @ (V.T @ AV)

def solve(A, kind, starts=2, seed=0):
    """Search V = B + W (W ⊂ Z). Local optimization, so the result is an upper bound on eta*."""
    rng = np.random.default_rng(seed)
    p = 2 if kind == "fro" else 24   # operator norm smoothly approximated by Schatten-p
    best = min(norm(leak(V, A), kind) for V in (B, np.hstack([B, Z])))
    for r in range(1, m):
        def f(x):
            X = x.reshape(m, r)
            Q, R = np.linalg.qr(X)
            V = np.hstack([B, Z @ Q])
            M = leak(V, A)
            U, s, Wt = np.linalg.svd(M, full_matrices=False)
            val = np.linalg.norm(s, p)
            G = (U * (s / val)**(p-1)) @ Wt          # d val / d M
            P = V @ V.T
            gV = (A.T @ (G - P @ G)) - (G @ (V.T @ A.T @ V) + A @ V @ (G.T @ V))
            gQ = Z.T @ gV[:, B.shape[1]:]
            gX = (gQ - Q @ (Q.T @ gQ)) @ np.linalg.inv(R).T
            return val, gX.ravel()
        for _ in range(starts):
            res = minimize(f, rng.standard_normal(m*r), jac=True, method="L-BFGS-B",
                           options={"maxiter": 300})
            Q = np.linalg.qr(res.x.reshape(m, r))[0]
            best = min(best, norm(leak(np.hstack([B, Z @ Q]), A), kind))
    return best

def report(name, A):
    K = np.hstack([B, Z])
    for kind in ("op", "fro"):
        beta = norm(H.T @ A @ B, kind)
        epsB = norm(leak(B, A), kind)
        a = norm(H.T @ A @ K, kind)
        eta = solve(A, kind)
        print(f"{name:28s} {kind:3s} beta={beta:.4f} eta<={eta:.4f} eps_B={epsB:.4f} a={a:.4f}")

rng = np.random.default_rng(1)
dt = 0.1
I = np.eye(N)
report("uniform diffusion", I - dt*L1)
c = np.exp(0.8*rng.standard_normal(N))          # per-edge viscosity / learned weights
report("heterogeneous diffusion", I - dt*np.diag(c/c.mean()) @ L1)
x = d0 @ rng.standard_normal(2*n)
D = np.diag(1 - np.tanh((I - dt*L1) @ x)**2)     # Jacobian of one SNN layer
report("tanh layer Jacobian", D @ (I - dt*L1))
```

### B. Local stencil (4.2)

```python
"""Restrict the leakage-blocking correction E to a local stencil (edges sharing a vertex)."""
import numpy as np
from scipy.linalg import null_space, orth
from scipy.optimize import minimize

def mesh(n, seed=1):
    T = []
    for i in range(n):
        j = (i+1) % n
        T += [tuple(sorted((i, j, n+i))), tuple(sorted((j, n+j, n+i)))]
    Ed = sorted({e for a,b,c in T for e in [(a,b),(a,c),(b,c)]})
    k = {e:i for i,e in enumerate(Ed)}
    d0 = np.zeros((len(Ed), 2*n)); d1 = np.zeros((len(T), len(Ed)))
    for i,(a,b) in enumerate(Ed): d0[i,a], d0[i,b] = -1, 1
    for t,(a,b,c) in enumerate(T):
        d1[t,k[b,c]], d1[t,k[a,c]], d1[t,k[a,b]] = 1, -1, 1
    H = null_space(np.vstack([d0.T, d1]))
    S = (np.abs(d0) @ np.abs(d0).T) > 0                      # local stencil
    c = np.exp(0.8*np.random.default_rng(seed).standard_normal(len(Ed)))
    A = np.eye(len(Ed)) - 0.1*np.diag(c/c.mean()) @ (d0@d0.T + d1.T@d1)
    return A, orth(d0), orth(d1.T), H, S

def local_K(A, H, S):
    """Closed form of the Frobenius-minimal local correction for V=K: H^T(A+E) = Lam H^T."""
    N, q = H.shape
    R = H.T @ A                                             # q x N
    Gs = [np.linalg.pinv(H[S[:,j]].T @ H[S[:,j]], rcond=1e-12) for j in range(N)]
    M = sum(np.kron(np.outer(H[j], H[j]), Gs[j]) for j in range(N))
    b = sum(np.kron(H[j], Gs[j] @ R[:,j]) for j in range(N))
    Lam = np.linalg.lstsq(M, b, rcond=None)[0].reshape(q, q, order="F")
    E = np.zeros((N, N))
    for j in range(N):
        E[S[:,j], j] = H[S[:,j]] @ Gs[j] @ (Lam @ H[j] - R[:,j])
    return E

def ridge(V, A, S, mu):
    """min |E|^2 + mu |(I-P_V)(A+E)P_V|^2  (E supported on the stencil)."""
    N = len(A); Q = null_space(V.T); rows, cols = np.nonzero(S)
    M = np.einsum("ik,jk->ijk", Q[rows].T, V[cols].T).reshape(-1, len(rows))
    t = (Q.T @ A @ V).ravel()
    y = np.linalg.solve(M @ M.T + np.eye(len(t))/mu, -t)
    E = np.zeros((N, N)); E[rows, cols] = M.T @ y
    res = Q.T @ (A+E) @ V
    val = np.sum(E**2) + mu*np.sum(res**2)
    G = mu * Q @ res @ V.T
    F = A + E
    return val, E, 2*(F.T @ G @ V - G @ F.T @ V), np.linalg.norm(res)

def search_mid(A, B, Z, S, seed):
    m, nb = Z.shape[1], B.shape[1]; rng = np.random.default_rng(seed); out = []
    for r in range(1, m):
        x = rng.standard_normal(m*r)
        for mu in (1e1, 1e3, 1e5, 1e7):
            def f(x):
                Qw, R = np.linalg.qr(x.reshape(m, r))
                val, _, gV, _ = ridge(np.hstack([B, Z@Qw]), A, S, mu)
                gQ = Z.T @ gV[:, nb:]
                return val, ((gQ - Qw@(Qw.T@gQ)) @ np.linalg.inv(R).T).ravel()
            x = minimize(f, x, jac=True, method="L-BFGS-B", options={"maxiter":60}).x
        V = np.hstack([B, Z @ np.linalg.qr(x.reshape(m, r))[0]])
        _, E, _, res = ridge(V, A, S, 1e9)
        out.append((r, np.linalg.norm(E), res))
    return out

def stats(name, A, E, B, H):
    F = A + E; X = B.copy(); leak = 0
    for _ in range(200):
        X = F @ X; leak = max(leak, np.linalg.norm(H.T @ X, 2))
    print(f"  {name:10s} fro={np.linalg.norm(E):.4f} op={np.linalg.norm(E,2):.4f} "
          f"max_leak200={leak:.1e} rho={max(abs(np.linalg.eigvals(F))):.4f}")

A, B, Z, H, S = mesh(8)
print("n=8, nnz per column =", S.sum()/len(A))
stats("none", A, 0*A, B, H)
stats("local V=K", A, local_K(A, H, S), B, H)
stats("local V=B", A, ridge(B, A, S, 1e10)[1], B, H)
stats("dense V=K", A, -H @ (H.T @ A @ (np.eye(len(A)) - H@H.T)), B, H)
print("mid V (r, fro, residual):")
for r, e, res in search_mid(A, B, Z, S, 0):
    print(f"  r={r:2d} fro={e:.4f} res={res:.1e}")
print("refinement:")
for n in (8, 16, 32, 64, 128):
    A, B, Z, H, S = mesh(n)
    E = local_K(A, H, S)
    a = np.linalg.norm(H.T @ A @ (np.eye(len(A)) - H@H.T))
    print(f"  n={n:3d} N={len(A):4d} dense a={a:.4f} local fro={np.linalg.norm(E):.4f} "
          f"local op={np.linalg.norm(E,2):.4f} check={np.linalg.norm(H.T@(A+E)@(np.eye(len(A))-H@H.T)):.1e}")
```

### C. Accuracy (4.3)

```python
"""Does blocking leakage improve accuracy? 2D triangle meshes with several holes."""
import numpy as np
from scipy.linalg import null_space, orth

def mesh(n, holes):
    removed = set()
    for cx, cy in holes:
        for i in range(n):
            for j in range(n):
                if abs((i+.5)/n-cx) < .11 and abs((j+.5)/n-cy) < .11: removed.add((i,j))
    v = lambda i,j: i*(n+1)+j
    T = []
    for i in range(n):
        for j in range(n):
            if (i,j) not in removed:
                T += [(v(i,j), v(i+1,j), v(i+1,j+1)), (v(i,j), v(i,j+1), v(i+1,j+1))]
    T = [tuple(sorted(t)) for t in T]
    Ed = sorted({e for a,b,c in T for e in [(a,b),(a,c),(b,c)]})
    V = sorted({x for e in Ed for x in e}); vi = {x:i for i,x in enumerate(V)}
    k = {e:i for i,e in enumerate(Ed)}
    d0 = np.zeros((len(Ed), len(V))); d1 = np.zeros((len(T), len(Ed)))
    for i,(a,b) in enumerate(Ed): d0[i,vi[a]], d0[i,vi[b]] = -1, 1
    for t,(a,b,c) in enumerate(T):
        d1[t,k[b,c]], d1[t,k[a,c]], d1[t,k[a,b]] = 1, -1, 1
    return d0, d1

one = [(.5,.5)]
three = [(.25,.25), (.75,.35), (.45,.75)]
STEPS, DT = 50, 0.05
for NOISE in (0.0005, 0.002):
  print('NOISE', NOISE)
  for n, holes in [(12,one), (12,three), (24,one), (24,three)]:
      d0, d1 = mesh(n, holes)
      N = len(d0)
      H = null_space(np.vstack([d0.T, d1])); B, Z = orth(d0), orth(d1.T)
      L = d0@d0.T + d1.T@d1; A0 = np.eye(N) - DT*L
      S = (np.abs(d0) @ np.abs(d0).T) > 0
      PH, PB, PZ = H@H.T, B@B.T, Z@Z.T
      res = {}
      for seed in range(5):
          rng = np.random.default_rng(seed)
          x0 = d0 @ rng.standard_normal(d0.shape[1]) + d1.T @ rng.standard_normal(len(d1))
          x0 /= np.linalg.norm(x0)                       # initial value with zero harmonic part
          # Case 1: the truth is A0, the surrogate is F with local errors
          F = A0 + NOISE*S*rng.standard_normal((N,N))
          # Case 2: the truth itself has heterogeneous viscosity (circulation generation is physical)
          c = np.exp(0.8*rng.standard_normal(N)); G = np.eye(N) - DT*np.diag(c/c.max()*2) @ L
          for tag, truth, model in [("surrogate", A0, F), ("physical", G, G)]:
              steps = {
                "none":  lambda x: model@x,
                "V=K":   lambda x: (y:=model@x) - PH@(y - model@(PH@x)),
                "V=B":   lambda x: (y:=model@x) - (np.eye(N)-PB)@(model@(PB@x)),
                "hodge": lambda x: PB@(model@(PB@x)) + PZ@(model@(PZ@x)) + PH@(model@(PH@x)),
              }
              for name, f in steps.items():
                  x, t = x0.copy(), x0.copy()
                  for _ in range(STEPS): x, t = f(x), truth@t
                  res.setdefault((tag,name), []).append(
                      (np.linalg.norm(x-t)/np.linalg.norm(t), np.linalg.norm(H.T@x)/np.linalg.norm(t)))
      print(f"n={n} holes={H.shape[1]} edges={N}")
      for (tag,name), v in res.items():
          v = np.array(v)
          print(f"  {tag:9s} {name:5s} err={v[:,0].mean():.4f} (max {v[:,0].max():.4f}) harm={v[:,1].mean():.4f}")
```
