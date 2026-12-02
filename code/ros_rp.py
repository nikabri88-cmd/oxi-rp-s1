"""ROS-RP-S1 reference code: flavin semiquinone / superoxide radical pair.

Liouville-space Haberkorn kinetics with random-field relaxation (RFR) on each electron.
Units: couplings in mT, rates in s^-1, fields in mT.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

GAMMA_E = 1.76085963023e11 * 1e-3   # rad s^-1 mT^-1 (free electron, |gamma_e|)
MU0_4PI = 1e-7
G_E = 2.00231930436
MU_B = 9.2740100783e-24

# ---------------- spin operators ----------------

def spin_ops(I):
    d = int(round(2 * I + 1))
    m = I - np.arange(d)
    sz = np.diag(m)
    sp_ = np.zeros((d, d))
    for k in range(1, d):
        sp_[k - 1, k] = np.sqrt(I * (I + 1) - m[k] * (m[k] + 1))
    sx = (sp_ + sp_.T) / 2
    sy = (sp_ - sp_.T) / (2j)
    return [sx.astype(complex), sy, sz.astype(complex)]


def embed(op, k, dims):
    mats = [np.eye(d) for d in dims]
    mats[k] = op
    out = mats[0]
    for m in mats[1:]:
        out = np.kron(out, m)
    return out


def dipolar_tensor_mT(r_nm, unit):
    """Electron-electron dipolar tensor D (mT) with H = gamma_e * S_A . D . S_B."""
    r = r_nm * 1e-9
    d = MU0_4PI * G_E * MU_B / r ** 3 * 1e3     # mT
    u = np.asarray(unit, float) / np.linalg.norm(unit)
    return d * (np.eye(3) - 3 * np.outer(u, u))


class Pair:
    """nucA / nucB: lists of (I, A) where A is a float (isotropic, mT) or 3x3 tensor (mT)."""

    def __init__(self, nucA, nucB, D=None, J=0.0):
        self.nucA, self.nucB, self.D, self.J = nucA, nucB, D, J
        dims = [2, 2] + [int(round(2 * I + 1)) for I, _ in nucA + nucB]
        self.dims = dims
        self.N = int(np.prod(dims))
        self.Zn = self.N // 4
        SA = [embed(o, 0, dims) for o in spin_ops(0.5)]
        SB = [embed(o, 1, dims) for o in spin_ops(0.5)]
        self.SA, self.SB = SA, SB
        Hhf = np.zeros((self.N, self.N), complex)
        for k, (I, A) in enumerate(nucA + nucB):
            Ik = [embed(o, 2 + k, dims) for o in spin_ops(I)]
            S = SA if k < len(nucA) else SB
            At = np.eye(3) * A if np.isscalar(A) else np.asarray(A, float)
            for a in range(3):
                for b in range(3):
                    if At[a, b] != 0:
                        Hhf += At[a, b] * S[a] @ Ik[b]
        Hint = np.zeros_like(Hhf)
        if D is not None:
            for a in range(3):
                for b in range(3):
                    if D[a, b] != 0:
                        Hint += D[a, b] * SA[a] @ SB[b]
        if J:
            Hint += -2 * J * sum(SA[a] @ SB[a] for a in range(3))
        self.H0 = GAMMA_E * (Hhf + Hint)          # rad/s
        SAB = sum(SA[a] @ SB[a] for a in range(3))
        self.PS = 0.25 * np.eye(self.N) - SAB
        self.PT = np.eye(self.N) - self.PS
        self.Zop = [GAMMA_E * (SA[a] + SB[a]) for a in range(3)]

    def hamiltonian(self, B_mT, direction):
        u = np.asarray(direction, float)
        u = u / np.linalg.norm(u)
        return self.H0 + B_mT * sum(u[a] * self.Zop[a] for a in range(3))

    def yields(self, B_mT, direction, kS, kT, rA=0.0, rB=0.0, born="T"):
        """Return (Phi_S, Phi_T). rA, rB: RFR rates (s^-1); T1 = T2 = 1/r for each electron."""
        N = self.N
        H = self.hamiltonian(B_mT, direction)
        K = 0.5 * kS * self.PS + 0.5 * kT * self.PT
        Id = sp.identity(N, format="csr", dtype=complex)
        Hs, Ks = sp.csr_matrix(H), sp.csr_matrix(K)
        # vec(X) column-stacked: vec(A X B) = (B^T kron A) vec(X)
        L = -1j * (sp.kron(Id, Hs) - sp.kron(Hs.T, Id)) - (sp.kron(Id, Ks) + sp.kron(Ks.T, Id))
        for r, S in ((rA, self.SA), (rB, self.SB)):
            if r:
                for a in range(3):
                    Sa = sp.csr_matrix(S[a])
                    S2 = sp.csr_matrix(S[a] @ S[a])
                    # -(r/2) [S,[S,rho]] = -(r/2)(S2 rho + rho S2 - 2 S rho S)
                    L = L - 0.5 * r * (sp.kron(Id, S2) + sp.kron(S2.T, Id) - 2 * sp.kron(Sa.T, Sa))
        P0 = (self.PT / (3 * self.Zn)) if born == "T" else (self.PS / self.Zn)
        rho_int = spla.spsolve(L.tocsc(), -P0.reshape(-1, order="F")).reshape(N, N, order="F")
        phiS = kS * np.real(np.trace(self.PS @ rho_int))
        phiT = kT * np.real(np.trace(self.PT @ rho_int))
        return phiS, phiT


# ---------------- orientation grids ----------------

def gl_hemisphere(n_theta, n_phi):
    """Gauss-Legendre in cos(theta) on [0,1] x uniform phi; weights sum to 1.
    Yields are symmetric under B -> -B, so the upper hemisphere suffices."""
    x, w = np.polynomial.legendre.leggauss(n_theta)
    c = 0.5 * (x + 1)
    wc = 0.5 * w
    dirs, wts = [], []
    for ci, wi in zip(c, wc):
        s = np.sqrt(1 - ci * ci)
        for j in range(n_phi):
            ph = 2 * np.pi * (j + 0.5) / n_phi
            dirs.append((s * np.cos(ph), s * np.sin(ph), ci))
            wts.append(wi / n_phi)
    return np.array(dirs), np.array(wts)


def fibonacci(n):
    k = np.arange(n) + 0.5
    z = 1 - 2 * k / n
    ph = np.pi * (1 + 5 ** 0.5) * k
    s = np.sqrt(1 - z * z)
    return np.stack([s * np.cos(ph), s * np.sin(ph), z], axis=1)


def averaged_yields(pair, B, kS, kT, rA=0.0, rB=0.0, grid=(6, 8), born="T", isotropic=False):
    if isotropic or B == 0:
        return np.array(pair.yields(B, (0, 0, 1), kS, kT, rA, rB, born))
    dirs, wts = gl_hemisphere(*grid)
    out = np.zeros(2)
    for d, w in zip(dirs, wts):
        out += w * np.array(pair.yields(B, d, kS, kT, rA, rB, born))
    return out
