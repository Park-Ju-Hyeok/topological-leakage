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
