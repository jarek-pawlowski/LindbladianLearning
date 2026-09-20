"""
stochastic_lindblad_dephasing.py

Test of synthetic Lindblad dynamics using stochastic Rz rotations.

Hamiltonian:
    H = J/4 (XX + YY + ZZ)

Noise:
    gamma_phi_1 D[Z1]
    gamma_phi_2 D[Z2]
    gamma_c     D[Z1 + Z2]

One stochastic step:
    U_H(dt)
      ->
    Rz_1(xi_1 + xi_c)
    Rz_2(xi_2 + xi_c)

with
    xi_1 ~ N(0, 4 gamma_phi_1 dt)
    xi_2 ~ N(0, 4 gamma_phi_2 dt)
    xi_c ~ N(0, 4 gamma_c dt)

The script compares:
    (1) exact Lindblad evolution
    (2) stochastic Qiskit ensemble average
"""

import numpy as np
import matplotlib.pyplot as plt

from scipy.linalg import expm
from scipy.integrate import solve_ivp

from qiskit import QuantumCircuit
from qiskit.quantum_info import (
    DensityMatrix,
    Statevector,
    Operator,
    state_fidelity,
)

# ============================================================
# 1. Pauli matrices
# ============================================================

I = np.eye(2, dtype=complex)

X = np.array([
    [0, 1],
    [1, 0]
], dtype=complex)

Y = np.array([
    [0, -1j],
    [1j, 0]
], dtype=complex)

Z = np.array([
    [1, 0],
    [0, -1]
], dtype=complex)


# ============================================================
# 2. Model parameters
# ============================================================

# Work initially in dimensionless units:
# hbar = 1
#
# Then J, gamma and time are expressed in mutually
# consistent inverse-time units.

hbar = 1.0

J = 1.0

gamma_phi_1 = 0.08
gamma_phi_2 = 0.04

# Set to zero for the first test.
# Later e.g. gamma_c = 0.05
gamma_c = 0.00

dt = 0.1
n_steps = 50

# Number of stochastic trajectories.
# Increase to e.g. 500-2000 for convergence tests.
n_trajectories = 200

seed = 1234
rng = np.random.default_rng(seed)


# ============================================================
# 3. Hamiltonian from Sec. 3.1
# ============================================================

H = (J / 4.0) * (
    np.kron(X, X)
    + np.kron(Y, Y)
    + np.kron(Z, Z)
)

# Exact coherent propagator for one time step
U_H = expm(-1j * H * dt / hbar)

print("Hamiltonian:")
print(H)

print("\nU_H(dt):")
print(U_H)


# ============================================================
# 4. Initial states and noise scenarios
# ============================================================

# Basis convention used by NumPy below: |00>, |01>, |10>, |11>.
# Statevector initialization in Qiskit is used explicitly, so there is no
# ambiguity from applying X gates to little-endian qubit indices.

states = {
    "10": np.array([0, 0, 1, 0], dtype=complex),
    "Psi+": np.array([0, 1, 1, 0], dtype=complex) / np.sqrt(2),
    "Phi+": np.array([1, 0, 0, 1], dtype=complex) / np.sqrt(2),
}

# Four sanity-check cases. Values can be changed here independently of the
# default parameters above.
noise_scenarios = {
    "no noise": (0.0, 0.0, 0.0),
    "local": (gamma_phi_1, gamma_phi_2, 0.0),
    "correlated": (0.0, 0.0, 0.05),
    "local + correlated": (gamma_phi_1, gamma_phi_2, 0.05),
}


# ============================================================
# 5. Lindblad reference solver
# ============================================================

Z1 = np.kron(Z, I)
Z2 = np.kron(I, Z)
Zc = Z1 + Z2


def dissipator(rho, L):
    """D[L]rho = L rho L^dag - 1/2 {L^dag L, rho}."""
    LdL = L.conj().T @ L
    return L @ rho @ L.conj().T - 0.5 * (LdL @ rho + rho @ LdL)


def lindblad_trajectory(psi0, g1, g2, gc):
    rho0 = np.outer(psi0, psi0.conj())

    def rhs(t, rho_flat):
        rho = rho_flat.reshape((4, 4))
        drho = -1j / hbar * (H @ rho - rho @ H)
        if g1 != 0:
            drho += g1 * dissipator(rho, Z1)
        if g2 != 0:
            drho += g2 * dissipator(rho, Z2)
        if gc != 0:
            drho += gc * dissipator(rho, Zc)
        return drho.reshape(-1)

    sol = solve_ivp(
        rhs,
        t_span=(0, times[-1]),
        y0=rho0.reshape(-1),
        t_eval=times,
        rtol=1e-10,
        atol=1e-12,
    )
    return np.array([sol.y[:, k].reshape((4, 4)) for k in range(len(times))])


times = np.arange(n_steps + 1) * dt


# ============================================================
# 6. Qiskit stochastic trajectory
# ============================================================

def stochastic_trajectory_circuit(psi0, n_steps_here, g1, g2, gc, rng):
    qc = QuantumCircuit(2)
    qc.initialize(psi0, [0, 1])

    sigma1 = 2.0 * np.sqrt(g1 * dt)
    sigma2 = 2.0 * np.sqrt(g2 * dt)
    sigmac = 2.0 * np.sqrt(gc * dt)

    for _ in range(n_steps_here):
        # U_H is written in the same |00>,|01>,|10>,|11> ordering as the
        # two-qubit operator passed to Qiskit on [0,1].
        qc.unitary(Operator(U_H), [0, 1], label="U_H")

        xi1 = rng.normal(0.0, sigma1) if sigma1 > 0 else 0.0
        xi2 = rng.normal(0.0, sigma2) if sigma2 > 0 else 0.0
        xic = rng.normal(0.0, sigmac) if sigmac > 0 else 0.0

        # q0 corresponds to the right tensor factor, q1 to the left tensor
        # factor in the displayed |q1 q0> basis. Therefore Z1=Z⊗I -> q1,
        # Z2=I⊗Z -> q0.
        qc.rz(xi1 + xic, 1)
        qc.rz(xi2 + xic, 0)

    return qc


def stochastic_density_matrix_at_step(psi0, step, ntraj, g1, g2, gc, rng):
    rho_avg = np.zeros((4, 4), dtype=complex)
    for _ in range(ntraj):
        qc = stochastic_trajectory_circuit(psi0, step, g1, g2, gc, rng)
        psi = Statevector.from_instruction(qc).data
        rho_avg += np.outer(psi, psi.conj())
    return rho_avg / ntraj


def stochastic_trajectory_all_times(psi0, ntraj, g1, g2, gc, seed_here):
    """Compute ensemble rho(t) for all requested times.

    This keeps the original simple logic (fresh trajectories for each t),
    but isolates the RNG per state/scenario for reproducibility.
    """
    local_rng = np.random.default_rng(seed_here)
    out = []
    for n in range(n_steps + 1):
        out.append(stochastic_density_matrix_at_step(
            psi0, n, ntraj, g1, g2, gc, local_rng
        ))
        if n % max(1, n_steps // 5) == 0:
            print(f"    step {n:4d}/{n_steps}")
    return np.asarray(out)


# ============================================================
# 7. Diagnostics
# ============================================================

def populations(rhos):
    return np.real(np.stack([
        rhos[:, 0, 0], rhos[:, 1, 1], rhos[:, 2, 2], rhos[:, 3, 3]
    ], axis=1))


def coherence_for_state(rhos, state_name):
    # Pick the physically most useful coherence for each preparation.
    if state_name in ("10", "Psi+"):
        return np.abs(rhos[:, 1, 2]), r"$|\rho_{01,10}|$"
    if state_name == "Phi+":
        return np.abs(rhos[:, 0, 3]), r"$|\rho_{00,11}|$"
    raise ValueError(state_name)


def compare(rho_exact, rho_stoch):
    err = np.array([
        np.linalg.norm(rho_stoch[k] - rho_exact[k])
        for k in range(len(times))
    ])
    fid = np.array([
        state_fidelity(DensityMatrix(rho_exact[k]), DensityMatrix(rho_stoch[k]))
        for k in range(len(times))
    ])
    return err, fid


# ============================================================
# 8. Run all tests
# ============================================================

results = {}
run_id = 0

for state_name, psi0 in states.items():
    results[state_name] = {}
    for scenario_name, (g1, g2, gc) in noise_scenarios.items():
        run_id += 1
        print(f"\n[{state_name}] {scenario_name}: g1={g1}, g2={g2}, gc={gc}")

        rho_exact = lindblad_trajectory(psi0, g1, g2, gc)
        rho_stoch = stochastic_trajectory_all_times(
            psi0, n_trajectories, g1, g2, gc, seed + 1000 * run_id
        )
        err, fid = compare(rho_exact, rho_stoch)
        coh_exact, coh_label = coherence_for_state(rho_exact, state_name)
        coh_stoch, _ = coherence_for_state(rho_stoch, state_name)

        results[state_name][scenario_name] = {
            "rho_exact": rho_exact,
            "rho_stoch": rho_stoch,
            "error": err,
            "fidelity": fid,
            "coh_exact": coh_exact,
            "coh_stoch": coh_stoch,
            "coh_label": coh_label,
        }

        print(f"    final error    = {err[-1]:.4e}")
        print(f"    final fidelity = {fid[-1]:.8f}")


# ============================================================
# 9. Main comparison figure: coherence for 3 states x 4 noises
# ============================================================

fig, axes = plt.subplots(
    len(states), len(noise_scenarios),
    figsize=(16, 10),
    sharex=True,
)

for i, state_name in enumerate(states):
    for j, scenario_name in enumerate(noise_scenarios):
        ax = axes[i, j]
        r = results[state_name][scenario_name]

        ax.plot(times, r["coh_exact"], "-", linewidth=2, label="Lindblad")
        ax.plot(times, r["coh_stoch"], "--", linewidth=1.7, label="stochastic")

        if i == 0:
            ax.set_title(scenario_name)
        if j == 0:
            ax.set_ylabel(f"{state_name}\n{r['coh_label']}")
        if i == len(states) - 1:
            ax.set_xlabel("time")
        ax.grid(alpha=0.25)
        if i == 0 and j == 0:
            ax.legend()

fig.suptitle(
    rf"Stochastic Lindblad test: $J={J}$, $\Delta t={dt}$, "
    rf"$N_{{traj}}={n_trajectories}$",
    fontsize=14,
)
fig.tight_layout(rect=[0, 0, 1, 0.96])
fig.savefig("SL_multitest_coherences.png", dpi=300, bbox_inches="tight")


# ============================================================
# 10. Fidelity / error summary
# ============================================================

fig2, axes2 = plt.subplots(len(states), 2, figsize=(12, 10), sharex=True)

for i, state_name in enumerate(states):
    ax_f = axes2[i, 0]
    ax_e = axes2[i, 1]

    for scenario_name in noise_scenarios:
        r = results[state_name][scenario_name]
        ax_f.plot(times, r["fidelity"], label=scenario_name)
        ax_e.plot(times, r["error"], label=scenario_name)

    ax_f.set_ylabel(f"{state_name}\nfidelity")
    ax_e.set_ylabel(f"{state_name}\nFrobenius error")
    ax_f.grid(alpha=0.25)
    ax_e.grid(alpha=0.25)

    if i == 0:
        ax_f.set_title("Lindblad vs stochastic fidelity")
        ax_e.set_title("Density-matrix error")
    if i == len(states) - 1:
        ax_f.set_xlabel("time")
        ax_e.set_xlabel("time")

axes2[0, 0].legend(fontsize=8)
fig2.tight_layout()
fig2.savefig("SL_multitest_accuracy.png", dpi=300, bbox_inches="tight")


# ============================================================
# 11. Population diagnostic for |10>
# ============================================================

fig3, axes3 = plt.subplots(2, 2, figsize=(12, 9), sharex=True, sharey=True)
axes3 = axes3.ravel()

for ax, scenario_name in zip(axes3, noise_scenarios):
    r = results["10"][scenario_name]
    pe = populations(r["rho_exact"])
    ps = populations(r["rho_stoch"])

    ax.plot(times, pe[:, 1], "-", label=r"$P_{01}$ Lindblad")
    ax.plot(times, pe[:, 2], "-", label=r"$P_{10}$ Lindblad")
    ax.plot(times, ps[:, 1], "--", label=r"$P_{01}$ stochastic")
    ax.plot(times, ps[:, 2], "--", label=r"$P_{10}$ stochastic")
    ax.set_title(scenario_name)
    ax.set_xlabel("time")
    ax.set_ylabel("population")
    ax.grid(alpha=0.25)

axes3[0].legend(fontsize=8)
fig3.suptitle(r"Population exchange from $|10\rangle$")
fig3.tight_layout(rect=[0, 0, 1, 0.96])
fig3.savefig("SL_multitest_populations_10.png", dpi=300, bbox_inches="tight")


# ============================================================
# 12. Explicit DFS sanity check
# ============================================================

print("\n" + "=" * 68)
print("CORRELATED-DEPHASING SANITY CHECK")
print("=" * 68)

for state_name in ("Psi+", "Phi+"):
    r = results[state_name]["correlated"]
    print(
        f"{state_name:5s}: initial coherence={r['coh_exact'][0]:.6f}, "
        f"final Lindblad={r['coh_exact'][-1]:.6f}, "
        f"final stochastic={r['coh_stoch'][-1]:.6f}"
    )

print("\nExpected:")
print("  Psi+ : protected against collective Z1+Z2 dephasing")
print("  Phi+ : strongly dephased by collective Z1+Z2 noise")

plt.show()
