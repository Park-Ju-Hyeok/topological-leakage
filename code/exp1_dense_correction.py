"""Apply Theorems 2-4 (minimal invariant-subspace correction) to 1-cochains on a triangle mesh with a hole (Section 4.1)."""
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
