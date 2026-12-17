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
