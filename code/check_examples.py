"""Numerically check the explicit examples of Sections 2.3-2.4 (a computational check, not a proof).

- Section 2.3: B, Z, H all one-dimensional, A = t(z b^T + h z^T)  ->  beta = 0, eps_B = a = |t|, eta* = |t|
- Section 2.4: dim Z = 2, A = s(z1 b^T + h z2^T)            ->  eps_B = a = s, but V = B + span{z1} has zero leakage
- Theorem 3: beta <= eta* <= min(eps_B, a) must hold in the examples above.
"""
import numpy as np

def op(M):
    return np.linalg.norm(M, 2)

def leak(V, A):                      # (I - P_V) A P_V,  V has orthonormal columns
    AV = A @ V
    return AV - V @ (V.T @ AV)

ok = True
def check(name, cond):
    global ok
    ok &= bool(cond)
    print(f"  [{'OK' if cond else 'FAIL'}] {name}")

# ---- Section 2.3 ----
t = 0.7
b, z, h = np.eye(3)
A = t * (np.outer(z, b) + np.outer(h, z))
B = b[:, None]; K = np.stack([b, z], axis=1); H = h[:, None]
beta, epsB, a = op(H.T @ A @ B), op(leak(B, A)), op(H.T @ A @ K)
eta = min(op(leak(B, A)), op(leak(K, A)))          # dim Z = 1, so V in {B, K}
print("Section 2.3 (two-step leakage b -> z -> h)")
print(f"  beta={beta:.4f} eps_B={epsB:.4f} a={a:.4f} eta*={eta:.4f} (t={t})")
check("beta = 0", np.isclose(beta, 0))
check("eps_B = a = eta* = |t|", np.allclose([epsB, a, eta], abs(t)))
check("Theorem 3: beta <= eta* <= min(eps_B, a)", beta <= eta + 1e-12 and eta <= min(epsB, a) + 1e-12)

# ---- Section 2.4 ----
s = 1.3
b, z1, z2, h = np.eye(4)
A = s * (np.outer(z1, b) + np.outer(h, z2))
B = b[:, None]; K = np.stack([b, z1, z2], axis=1); V = np.stack([b, z1], axis=1)
epsB, a, mid = op(leak(B, A)), op(np.outer(h, h) @ A @ K), op(leak(V, A))
print("Section 2.4 (intermediate subspace V = B + span{z1})")
print(f"  eps_B={epsB:.4f} a={a:.4f} leak(V)={mid:.2e} (s={s})")
check("eps_B = a = s", np.allclose([epsB, a], s))
check("(I-P_V)AP_V = 0 on V = B + span{z1}, i.e. eta* = 0", np.isclose(mid, 0))
check("B <= V <= K (V is a subspace of K)", np.allclose(K @ (K.T @ V), V))

print("ALL EXAMPLES OK" if ok else "SOME EXAMPLE FAILED")
raise SystemExit(0 if ok else 1)
