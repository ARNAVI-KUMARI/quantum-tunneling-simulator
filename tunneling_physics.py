"""
tunneling_physics.py
--------------------
Physics engine for the Interactive Quantum Tunneling Simulator.

Model: 1-D rectangular potential barrier, electron (mass m_e) incident from the left.

    V(x) = 0    for x < -a/2          (Region I,   free particle)
    V(x) = V0   for |x| <= a/2        (Region II,  barrier)
    V(x) = 0    for x >  a/2          (Region III, free particle)

Units: energies in eV, lengths in nm.  hbar^2 / (2 m_e) = 0.0381 eV nm^2.

The time-independent Schroedinger equation is solved in each region analytically.
Continuity of psi and dpsi/dx at both boundaries gives a 4x4 complex linear system
for the unknown coefficients (B, C, D, F), which is solved numerically with NumPy.
"""

from dataclasses import dataclass

import numpy as np

HBAR2_OVER_2M = 0.0380998  # eV * nm^2   (electron)
_MIN_KAPPA = 1e-4          # avoids a singular matrix at exactly E == V0


@dataclass
class TunnelingResult:
    """Everything the GUI needs for one (E, V0, a) setting."""
    E: float
    V0: float
    a: float
    k: float            # wave number outside the barrier   [1/nm]
    kappa: complex      # decay constant (real if E<V0, imaginary if E>V0)
    A: complex          # incident amplitude (= 1)
    B: complex          # reflected amplitude
    C: complex          # barrier, growing exponential
    D: complex          # barrier, decaying exponential
    F: complex          # transmitted amplitude
    T: float            # transmission probability |F|^2
    R: float            # reflection probability  |B|^2

    @property
    def tunneling_regime(self) -> bool:
        return self.E < self.V0

    @property
    def penetration_depth(self):
        """1/kappa in nm, defined only for E < V0."""
        return 1.0 / self.kappa.real if self.tunneling_regime else None


def solve_barrier(E: float, V0: float, a: float) -> TunnelingResult:
    """Solve the three-region problem by boundary matching.

    Coordinates are shifted internally so the barrier occupies 0 <= x' <= a;
    use `wavefunction()` for evaluation on the centred axis.
    """
    k = np.sqrt(E / HBAR2_OVER_2M) + 0j
    kappa = np.sqrt(complex(V0 - E) / HBAR2_OVER_2M)
    if abs(kappa) < _MIN_KAPPA:
        kappa = _MIN_KAPPA + 0j

    ea, ema = np.exp(kappa * a), np.exp(-kappa * a)
    eka = np.exp(1j * k * a)

    # Unknown vector [B, C, D, F]; incident amplitude A = 1.
    #   x'=0:  1 + B = C + D                 ik(1 - B) = kappa (C - D)
    #   x'=a:  C e^{ka} + D e^{-ka} = F e^{ika}
    #          kappa (C e^{ka} - D e^{-ka}) = ik F e^{ika}
    M = np.array([
        [1,          -1,         -1,          0],
        [-1j * k,    -kappa,      kappa,      0],
        [0,           ea,         ema,       -eka],
        [0,           kappa * ea, -kappa * ema, -1j * k * eka],
    ], dtype=complex)
    rhs = np.array([-1, -1j * k, 0, 0], dtype=complex)

    B, C, D, F = np.linalg.solve(M, rhs)
    return TunnelingResult(E, V0, a, k.real, kappa, 1 + 0j, B, C, D, F,
                           T=float(abs(F) ** 2), R=float(abs(B) ** 2))


def wavefunction(res: TunnelingResult, x: np.ndarray) -> np.ndarray:
    """Complex psi(x) on the centred axis (barrier from -a/2 to +a/2)."""
    xp = x + res.a / 2.0                       # barrier -> [0, a]
    k, kap = res.k, res.kappa
    psi = np.empty_like(xp, dtype=complex)

    left, mid, right = xp < 0, (xp >= 0) & (xp <= res.a), xp > res.a
    psi[left] = res.A * np.exp(1j * k * xp[left]) + res.B * np.exp(-1j * k * xp[left])
    psi[mid] = res.C * np.exp(kap * xp[mid]) + res.D * np.exp(-kap * xp[mid])
    psi[right] = res.F * np.exp(1j * k * xp[right])
    return psi


def potential(res: TunnelingResult, x: np.ndarray) -> np.ndarray:
    """V(x) on the centred axis."""
    return np.where(np.abs(x) <= res.a / 2.0, res.V0, 0.0)


def transmission_curve(V0: float, a: float, E_values: np.ndarray) -> np.ndarray:
    """T(E) for fixed barrier, used for the T-vs-E panel."""
    return np.array([solve_barrier(float(E), V0, a).T for E in E_values])


def analytic_transmission(E: float, V0: float, a: float) -> float:
    """Closed-form textbook T, used to validate the numerical solver."""
    if abs(E - V0) < 1e-9:
        return 1.0 / (1.0 + (a ** 2) * V0 / (4.0 * HBAR2_OVER_2M))
    if E < V0:
        kap = np.sqrt((V0 - E) / HBAR2_OVER_2M)
        return 1.0 / (1.0 + V0 ** 2 * np.sinh(kap * a) ** 2 / (4 * E * (V0 - E)))
    q = np.sqrt((E - V0) / HBAR2_OVER_2M)
    return 1.0 / (1.0 + V0 ** 2 * np.sin(q * a) ** 2 / (4 * E * (E - V0)))


def self_test() -> None:
    """Validate: R + T = 1, numerical T == analytic T, psi continuous at boundaries."""
    worst_cons = worst_ana = worst_cont = 0.0
    for E in np.linspace(0.1, 10, 40):
        for V0 in (1.0, 4.0, 8.0):
            for a in (0.1, 0.5, 1.0, 2.0):
                r = solve_barrier(E, V0, a)
                worst_cons = max(worst_cons, abs(r.R + r.T - 1))
                worst_ana = max(worst_ana, abs(r.T - analytic_transmission(E, V0, a)))
                eps = 1e-9
                for xb in (-a / 2, a / 2):
                    pl = wavefunction(r, np.array([xb - eps]))[0]
                    pr = wavefunction(r, np.array([xb + eps]))[0]
                    worst_cont = max(worst_cont, abs(pl - pr))
    print(f"max |R+T-1|           = {worst_cons:.2e}")
    print(f"max |T_num - T_exact| = {worst_ana:.2e}")
    print(f"max psi jump at edges = {worst_cont:.2e}")


if __name__ == "__main__":
    self_test()