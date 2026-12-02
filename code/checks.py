import sys, time
import numpy as np
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from ros_rp import Pair, GAMMA_E, fibonacci, dipolar_tensor_mT, averaged_yields

def eig_formula(pair, B, d, k):
    """Independent check: equal rates, no relaxation, singlet-born."""
    H = pair.hamiltonian(B, d)
    w, V = np.linalg.eigh(H)
    P = V.conj().T @ pair.PS @ V
    dw = w[:, None] - w[None, :]
    return np.real(np.sum(np.abs(P) ** 2 * k ** 2 / (k ** 2 + dw ** 2))) / pair.Zn

# C1: one isotropic H (0.8 mT) + anisotropic N5, random direction
rng = np.random.default_rng(1)
A_N5 = np.diag([-0.093, -0.093, 1.756])
p = Pair([(0.5, -0.769), (1, A_N5)], [])
for B in (0.0, 0.05, 1.0):
    d = rng.normal(size=3)
    k = 1e6
    s, t = p.yields(B, d, k, k, born="S")
    e = eig_formula(p, B, d, k)
    print(f"C1 B={B}: Liouville {s:.12f}  eigen {e:.12f}  diff {abs(s-e):.2e}  sum-1 {s+t-1:.1e}")

# C2: conservation with asymmetric rates, relaxation, triplet-born
s, t = p.yields(0.05, (0.3, 0.2, 0.9), 3e6, 5e5, rA=1e5, rB=1e7)
print(f"C2 sum-1 = {s+t-1:.2e}")

# C3: isotropic couplings -> no orientation dependence
q = Pair([(0.5, -0.769), (1, 0.393)], [])
ys = [q.yields(0.05, d, 3e6, 5e5, rB=1e6)[1] for d in fibonacci(5)]
print(f"C3 spread over directions (isotropic) = {np.ptp(ys):.2e}")

# C4 (I4): Denton/Kattnig toy: N5 only, r = 0.456 nm, pair axis perpendicular to N5 axis, no relaxation,
# kS=3.74/us, kT=1e-3/us; S = (max-min)/mean of Phi_S over 300 field directions (Fibonacci).
D = dipolar_tensor_mT(0.456, (1, 0, 0))
pr = Pair([(1, A_N5)], [], D=D)
ph = np.array([pr.yields(0.05, f, 3.74e6, 1e3)[0] for f in fibonacci(300)])
print(f"C4 toy: S = {100*(ph.max()-ph.min())/ph.mean():.1f}% (paper 48.2%), dPhiS = {ph.max()-ph.min():.3f} (paper 0.246)")
# C5 (I5): direction grid 6x8 vs 12x16 on an anisotropic case
a = averaged_yields(pr, 0.05, 3.74e6, 1e3, 0, 1e6, grid=(6, 8))
b = averaged_yields(pr, 0.05, 3.74e6, 1e3, 0, 1e6, grid=(12, 16))
print(f"C5 grid difference = {np.abs(a-b).max():.1e}")
