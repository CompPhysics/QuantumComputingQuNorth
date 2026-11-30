#!/usr/bin/env python3
"""Build (and optionally execute and check) QDKimplementations/PairingQDK.ipynb.

The notebook implements the simplest pairing case of paper I -- four particles
on four doubly degenerate levels, eight qubits -- with the Microsoft Quantum
Development Kit (the `qdk` Python package, Q#) and with QDK/Chemistry
(`qdk-chemistry`), and checks every building block against `pairinglib`.

As everywhere in this repository the notebook is a build artifact: the physics
is imported from `pairinglib`, the Q# code lives in `pairing_model.qs`, and the
notebook is assembled here with nbformat.

    python build_notebook_qdk.py              # write PairingQDK.ipynb
    python build_notebook_qdk.py --execute    # ... execute it in place and check it

Requirements: pip install qdk qdk-chemistry pandas nbformat nbconvert ipykernel
(developed with qdk 1.34.0 and qdk-chemistry 2.3.0), plus pairinglib (../src).
"""
import re
import sys
from pathlib import Path

import nbformat as nbf

HERE = Path(__file__).resolve().parent
QS = (HERE / "pairing_model.qs").read_text()
OUT = HERE / "PairingQDK.ipynb"


def qs_section(name):
    """The Q# source between the marker `// --- [name]` and the next marker."""
    m = re.search(r"// --- \[%s\] -+\n(.*?)(?=\n// --- \[|\Z)" % name, QS, re.S)
    return m.group(1).strip("\n")


def qs_block(name):
    return "```qsharp\n" + qs_section(name) + "\n```"


cells = []
md = lambda s: cells.append(("md", s.strip("\n")))
code = lambda s: cells.append(("code", s.strip("\n")))

# ---------------------------------------------------------------------------
md(r"""
# The pairing model with the Microsoft QDK: four particles on four levels

This notebook implements the simplest case of our pairing-model study, $N=4$ particles on
$k=4$ doubly degenerate levels (eight qubits), with the Microsoft Quantum Development Kit.
It was prepared for the workshop *QDK: Tools & Applications* (QuNorth and Microsoft,
9 December 2026) and has three aims:

1. to express the building blocks of the eigenstate-preparation pipeline of the paper
   (*Resolution refinement followed by the rodeo algorithm: a gate-level benchmark of
   eigenstate-preparation routes on the pairing Hamiltonian*) in **Q#**, driven from Python
   with the `qdk` package;
2. to use the QDK tools on them: the simulators, mid-circuit measurement, compilation to
   QIR, the resource estimator, the neutral-atom device model and noise;
3. to test how a many-body model that is not a molecule enters **QDK/Chemistry**
   (`qdk-chemistry`): integrals, the complete-active-space solver, the qubit mapping, state
   preparation, energy estimation and phase estimation.

The physics is not redefined here.  The reference results come from `pairinglib`, the
tested package behind the paper, and every Q# block is compared with it, so the QDK
implementation is an independent second implementation of the same circuits.

**Requirements.**  `pip install qdk qdk-chemistry pandas` (this notebook was developed with
`qdk` 1.34.0 and `qdk-chemistry` 2.3.0) and `pairinglib` from this repository
(`pip install -e ..`, or the notebook finds `../src` by itself).  The Q# code is in
`pairing_model.qs`, next to this notebook; the excerpts shown below are taken from that
file.  A full run takes a few minutes on a laptop.
""")

code(r"""
import os, sys, re, time, warnings
from pathlib import Path
from collections import Counter
from importlib.metadata import version

os.environ.setdefault("QSHARP_PYTHON_TELEMETRY", "none")   # no usage telemetry from this notebook
warnings.filterwarnings("ignore", category=DeprecationWarning)

import numpy as np
import matplotlib.pyplot as plt
from scipy.linalg import expm

try:
    import pairinglib as pl
except ImportError:                                         # run from QDKimplementations/ without installing
    sys.path.insert(0, str(Path.cwd().parent / "src"))
    import pairinglib as pl
import pairinglib.seniority as sz

import qdk
from qdk import qsharp

K, N, G = 4, 4, 1.0            # levels, particles, pairing strength (level spacing delta = 1)
QS_SOURCE = Path("pairing_model.qs").read_text()

qsharp.init()                  # the default interpreter: unrestricted target profile, sparse simulator
qsharp.eval(QS_SOURCE)         # load every Q# operation of pairing_model.qs
print("qdk", version("qdk"), "| qdk-chemistry", version("qdk-chemistry"), "| pairinglib", pl.__version__)
""")

# ---------------------------------------------------------------------------
md(r"""
## 1&nbsp; The model and the exact reference

The constant-pairing Hamiltonian is
$$
H=\delta\sum_{p=0}^{k-1}p\sum_{\sigma}n_{p\sigma}
 -\frac{g}{2}\sum_{p,q=0}^{k-1}A^\dagger_pA_q,\qquad
 A^\dagger_p=a^\dagger_{p\uparrow}a^\dagger_{p\downarrow},
$$
with $\delta=1$.  Level $p$ with spin $\sigma$ is mapped to qubit $2p+\sigma$ by the
Jordan-Wigner transformation, so four levels use eight qubits, and qubit 0 is the most
significant bit of a basis-state label, in `pairinglib` and in the state dumps of the QDK
alike.  The reference numbers of the paper for $N=4$, $k=4$, $g=1$ follow from exact
diagonalization in the 70-dimensional $N=4$ sector.
""")

code(r"""
nq, states, index = pl.build_sector(K, N)                  # the N = 4 sector: 70 determinants
SECTOR = np.array(states)                                   # their labels as integers (qubit 0 = most significant bit)
H = pl.H_pairing_sparse(K, G, N, states, index).toarray()
evals, evecs = np.linalg.eigh(H)
E0, GS = evals[0], evecs[:, 0]

I_HF = int("11110000", 2)                                   # the two lowest levels doubly occupied
hf = np.zeros(len(states)); hf[index[I_HF]] = 1.0
p_HF = abs(GS @ hf) ** 2
n_strings, max_weight = pl.pauli_count(pl.build_H_full(K, G), drop_identity=True)

print(f"sector dimension            {len(states)}")
print(f"exact ground-state energy   {E0:.6f}   (paper: 0.635548)")
print(f"Hartree-Fock energy         {pl.E_HF(N, G):.6f}")
print(f"correlation energy          {E0 - pl.E_HF(N, G):.6f}")
print(f"overlap of the determinant  {p_HF:.4f}     (paper: 0.868)")
print(f"Pauli strings of H          {n_strings} of weight up to {max_weight}")
assert abs(E0 - 0.635548) < 1e-6 and abs(p_HF - 0.868) < 1e-3
""")

# ---------------------------------------------------------------------------
md(r"""
## 2&nbsp; The Hamiltonian in Q#

Under the Jordan-Wigner transformation the Hamiltonian splits into the pieces that the gate
compilation of the paper uses:

* a diagonal term $D=\sum_p[\,p\,(n_{p\uparrow}+n_{p\downarrow})-\tfrac g2 n_{p\uparrow}n_{p\downarrow}]$:
  eight single-qubit $Z$ rotations and four $ZZ$ rotations;
* one pair-hopping term $h_{pq}=-\tfrac g2(A^\dagger_pA_q+A^\dagger_qA_p)$ for each of the six
  level pairs.  On the four qubits of the two levels it is
  $-\tfrac{g}{16}\,[XXXX-XXYY+XYXY+XYYX+YXXY+YXYX-YYXX+YYYY]$, eight strings that commute, so
  $e^{-i\tau h_{pq}}$ is realized exactly by eight Pauli rotations.

In Q# a Pauli rotation is the library operation `Exp(paulis, theta, qubits)`, which applies
$e^{+i\theta P}$.  Declaring an operation `is Adj + Ctl` makes the compiler generate its
adjoint and its controlled version; the controlled time evolution that the rodeo algorithm
needs therefore costs no extra code.

""" + qs_block("hamiltonian"))

code(r"""
# The Pauli-rotation primitive as the QDK draws it: basis changes, a CNOT ladder and one ZZ rotation.
print(qsharp.circuit("{ use qs = Qubit[4]; Exp([PauliX, PauliX, PauliX, PauliY], 0.3, qs); }"))
""")

md(r"""
**Validation.**  `qsharp.dump_operation` returns the unitary matrix of a Q# operation.  We
restrict it to the $N=4$ sector and compare with the corresponding matrices of `pairinglib`:
the exponential of one pair-hopping term, of the diagonal term, one second-order
product-formula step, a four-step evolution, and the controlled evolution on nine qubits.
""")

code(r"""
D, hops = pl.pairing_terms(K, G, N)                        # sector matrices of D and of the six h_pq
PAIRS = [(p, q) for p in range(K) for q in range(p + 1, K)]

def qdk_unitary(body, n=8):
    "Unitary of a Q# block acting on `qs`, as a full 2^n x 2^n matrix."
    qsharp.eval(f"operation _Block(qs : Qubit[]) : Unit {{ {body} }}")
    return np.array(qsharp.dump_operation("_Block", n))

in_sector = lambda U: U[np.ix_(SECTOR, SECTOR)]
tau = 0.37
checks = [
    ("pair hop exp(-i tau h_13)",  in_sector(qdk_unitary(f"PairHop({tau}, {G}, 1, 3, qs);")), expm(-1j * tau * hops[PAIRS.index((1, 3))])),
    ("diagonal term exp(-i tau D)", in_sector(qdk_unitary(f"Diagonal({tau}, {G}, qs);")),      expm(-1j * tau * D)),
    ("second-order step, dt = 0.25", in_sector(qdk_unitary(f"TrotterStep(0.25, {G}, qs);")),  pl.trotter_U(K, G, N, 0.25, 1)),
    ("evolution t = 1, four steps",  in_sector(qdk_unitary(f"Evolve(1.0, 4, {G}, qs);")),     pl.trotter_U(K, G, N, 1.0, 4)),
]
UC = qdk_unitary(f"Controlled Evolve([qs[0]], (0.5, 2, {G}, qs[1...]));", n=9)   # control = qubit 0
checks += [
    ("controlled evolution, control = 1", UC[np.ix_(256 + SECTOR, 256 + SECTOR)], pl.trotter_U(K, G, N, 0.5, 2)),
    ("controlled evolution, control = 0", UC[np.ix_(SECTOR, SECTOR)],             np.eye(len(SECTOR))),
]
print(f"{'Q# block':36s} max |U_QDK - U_pairinglib|")
for label, U_qdk, U_ref in checks:
    err = np.abs(U_qdk - U_ref).max()
    print(f"{label:36s} {err:.1e}")
    assert err < 1e-5                                       # dump_operation returns about seven digits

U4 = in_sector(qdk_unitary(f"Evolve(1.0, 4, {G}, qs);"))
print(f"\nproduct-formula error of the four-step evolution, ||U - exp(-iH)||: "
      f"{np.linalg.norm(U4 - expm(-1j * H), 2):.3e}  (pairinglib: {pl.trotter_error(K, G, N, 1.0, 4):.3e})")
""")

# ---------------------------------------------------------------------------
md(r"""
## 3&nbsp; A variational input: the four-pair ansatz

The cheapest good input for this model is the pair ansatz of the paper, the product of the
four occupied-pair to virtual-pair rotations $e^{\theta_{ia}(A^\dagger_aA_i-\mathrm{h.c.})}$
applied to the Hartree-Fock determinant.  Each rotation is again eight commuting Pauli
rotations, 48 CNOTs, so the circuit has four parameters and 192 CNOTs.  It reproduces the
unitary coupled-cluster state (energy $0.636987$, infidelity $1.8\times10^{-4}$).  The
angles are optimized classically by `pairinglib`; the circuit is run by the QDK.

""" + qs_block("ansatz"))

code(r"""
ansatz = sz.pair_double_ansatz(K, N // 2, G)               # angles from the tested library
THETA = [float(x) for x in ansatz["theta"]]

# Qubits allocated at the top level stay alive between calls: the interactive way of working.
qsharp.eval("use qs = Qubit[8]; use anc = Qubit[4];")

def register_state():
    "Amplitudes of the eight-qubit register in the N = 4 sector, with all ancillas in |0>."
    amp = np.array(qsharp.dump_machine().as_dense_state()).reshape(2**8, 2**4)
    return amp[SECTOR, 0]

def reset():
    qsharp.eval("ResetAll(qs + anc);")

qsharp.eval(f"PairAnsatz({THETA}, 2, qs);")
psi_ansatz = register_state()
E_ansatz = np.vdot(psi_ansatz, H @ psi_ansatz).real
infid_ansatz = 1 - abs(np.vdot(GS, psi_ansatz)) ** 2
reset()

print("angles theta_ia:", np.round(THETA, 5))
print(f"weight of the QDK state in the N = 4 sector  {np.vdot(psi_ansatz, psi_ansatz).real:.12f}")
print(f"energy     QDK {E_ansatz:.6f}   pairinglib {ansatz['E']:.6f}   (paper: 0.636987)")
print(f"infidelity QDK {infid_ansatz:.3e}                         (paper: 1.8e-4)")
assert abs(E_ansatz - ansatz["E"]) < 1e-9 and abs(infid_ansatz - 1.78e-4) < 5e-6
""")

md(r"""
A first observable from shots: the level occupation numbers.  `qsharp.run` executes a
complete Q# program for a number of shots; here the ansatz followed by a measurement of all
eight qubits.  Pairing depletes the two filled levels by about $0.07$ and $0.20$ particles.
""")

code(r"""
shots = 2000
samples = qsharp.run(qdk.code.SampleAnsatz, shots, THETA, seed=1)
bits = np.array([[r == qsharp.Result.One for r in shot] for shot in samples], dtype=float)
n_sampled = bits.reshape(shots, K, 2).sum(axis=2).mean(axis=0)

sector_bits = np.array([[(I >> (2 * K - 1 - j)) & 1 for j in range(2 * K)] for I in states], dtype=float)
occupation = lambda psi: (np.abs(psi) ** 2) @ sector_bits.reshape(len(states), K, 2).sum(axis=2)
print("level p                    0       1       2       3")
print("exact ground state     " + "  ".join(f"{x:.4f}" for x in occupation(GS)))
print("pair ansatz (state)    " + "  ".join(f"{x:.4f}" for x in occupation(psi_ansatz)))
print(f"pair ansatz ({shots} shots)" + "  ".join(f"{x:.4f}" for x in n_sampled))
""")

# ---------------------------------------------------------------------------
md(r"""
## 4&nbsp; Resolution refinement $k=2\to4$ in Q#

Resolution refinement transports an eigenstate of a coarse Hamiltonian adiabatically to the
fine one along
$$
H(s)=\cos^2\!\Big(\frac{\pi s}{2}\Big)\,P(H_{\rm low}-\mu)P^\dagger
    +\sin^2\!\Big(\frac{\pi s}{2}\Big)\,(H_{\rm high}-\mu),\qquad s=t/T,\quad \mu=E_{\rm low}+\mu_{\rm buf}.
$$
For $N=4$ the coarse space $k=2$ is the single filled determinant, the prolongation is
gate-free, and the embedded coarse term is $-\mu_{\rm buf}$ times the projector on the states
in which the four appended qubits are empty: a phase conditioned on four qubits.  We give two
compilations of it.  `CoarseTerm` uses the library's multi-controlled gate; `PhaseOnAllZero`
is the phase polynomial of the paper, fifteen $Z$-parity rotations ordered along a Gray code
with fourteen CNOTs and no auxiliary qubit.  `Refine` is the second-order product formula
along the path, the Q# counterpart of `pairinglib.refine_state_trotter`.

""" + qs_block("refinement"))

code(r"""
# The two compilations of the coarse term agree up to the global phase that PhaseOnAllZero drops.
A = qdk_unitary("CoarseTerm(0.37, 0.6, qs);", n=4)
B = qdk_unitary("PhaseOnAllZero(0.37 * 0.6, qs);", n=4)
phase = A[0, 0] / B[0, 0]
print(f"coarse term, two compilations: max difference {np.abs(A - phase * B).max():.1e}, "
      f"global phase {np.angle(phase):.6f} = phi/16 = {0.37 * 0.6 / 16:.6f}")

def qdk_refine(T, n_steps, mu_buf=0.6):
    "Refinement 2 -> 4 in the QDK simulator; returns the state in the N = 4 sector."
    reset()
    qsharp.eval(f"PrepareHF(2, qs); Refine({float(T)}, {n_steps}, {mu_buf}, {G}, 2, qs);")
    return register_state()

print(f"\n{'T':>4} {'steps':>6} {'p (QDK)':>10} {'p (pairinglib)':>15} {'|<pl|QDK>|':>12} {'energy':>9}   paper")
for (T, n_s), p_paper in zip([(16, 43), (30, 80)], [0.9922, 0.9977]):
    psi = qdk_refine(T, n_s)
    ref, _ = pl.refine_state_trotter(N, K, T, n_s)
    p_qdk, p_ref = abs(np.vdot(GS, psi)) ** 2, abs(np.vdot(GS, ref)) ** 2
    print(f"{T:4d} {n_s:6d} {p_qdk:10.6f} {p_ref:15.6f} {abs(np.vdot(ref, psi)):12.9f} "
          f"{np.vdot(psi, H @ psi).real:9.5f}   p = {p_paper}")
    assert abs(p_qdk - p_ref) < 1e-8 and abs(p_qdk - p_paper) < 1e-4
psi_refined = psi                                           # T = 30, 80 steps: the input of the filter below
reset()
""")

code(r"""
# Overlap against the adiabatic time: product formula in the QDK against exact time slices in pairinglib.
Ts = [2, 4, 6, 8, 12, 16, 20, 25, 30]
p_qdk = [abs(np.vdot(GS, qdk_refine(T, int(np.ceil(T / 0.375))))) ** 2 for T in Ts]
reset()
exact = pl.refine_NK(N, K, Ts)                              # exact slices; 'ov' is the squared overlap

fig, ax = plt.subplots(figsize=(5.6, 3.8))
ax.semilogy(Ts, 1 - np.array(exact["ov"]), "-", color="0.4", label="pairinglib, exact time slices")
ax.semilogy(Ts, 1 - np.array(p_qdk), "o", color="C3", label="QDK, second-order steps of 0.375")
ax.axhline(1 - p_HF, ls=":", color="C0"); ax.text(2, (1 - p_HF) * 1.12, "Hartree-Fock determinant", color="C0", fontsize=8)
ax.set_ylim(1e-3, 0.3)
ax.set_xlabel("adiabatic time $T$"); ax.set_ylabel("infidelity $1-p$")
ax.set_title("Resolution refinement $k=2\\to4$, $N=4$, $g=1$", fontsize=10)
ax.legend(fontsize=8); ax.grid(alpha=0.3, which="both")
plt.tight_layout(); plt.show()
print("T        ", "  ".join(f"{T:7d}" for T in Ts))
print("p (QDK)  ", "  ".join(f"{p:7.4f}" for p in p_qdk))
print("p (exact)", "  ".join(f"{p:7.4f}" for p in exact["ov"]))
""")

# ---------------------------------------------------------------------------
md(r"""
## 5&nbsp; The rodeo cycle: mid-circuit measurement and reset

One rodeo cycle acts on the register and a single ancilla: a Hadamard, the controlled
evolution $e^{-iHt_k}$, the phase $E\,t_k$ on the ancilla, a second Hadamard, and a
measurement of the ancilla, which is reset and reused.  The outcome `Zero` applies the filter
$\tfrac12(\mathbb 1+e^{iEt_k}e^{-iHt_k})$.  The controlled evolution is the digital one: a
time $t$ uses $\lceil t/\delta t\rceil$ second-order steps, with $\delta t=0.25$ as in the
paper, and the cycle times are $t_k=|z_k|$ with $z_k$ Gaussian of width $\sigma=4$.

""" + qs_block("rodeo"))

code(r"""
SIGMA, DT = 4.0, 0.25
TIMES = np.abs(np.random.default_rng(7).normal(0.0, SIGMA, 6))        # six cycle times, half-normal
Ufun = sz.fixed_step_evolution(pl.model_terms(K, G, N), DT)           # the same digital evolution in pairinglib

def qdk_rodeo(prepare, times, E, max_attempts=100):
    '''Run rodeo cycles in the QDK simulator on the state made by the Q# statement `prepare`.
    A cycle that returns One rejects the run, which is then restarted.  Returns the
    infidelity after each cycle of the first accepted run and the number of attempts.'''
    for attempt in range(1, max_attempts + 1):
        reset(); qsharp.eval(prepare)
        infidelity = []
        for t in times:
            outcome = qsharp.eval(f"RodeoCycle({t}, {E}, {DT}, {G}, anc[0], qs)")
            if outcome != qsharp.Result.Zero:
                break
            infidelity.append(1 - abs(np.vdot(GS, register_state())) ** 2)
        else:
            reset()
            return np.array(infidelity), attempt
    raise RuntimeError("no accepted run")

qsharp.set_quantum_seed(7)
inputs = {
    "refined, T = 30":           ("PrepareHF(2, qs); Refine(30.0, 80, 0.6, 1.0, 2, qs);", pl.refine_state_trotter(N, K, 30, 80)[0]),
    "Hartree-Fock determinant":  ("PrepareHF(2, qs);", hf.astype(complex)),
}
results = {}
for label, (prepare, vec) in inputs.items():
    infid_qdk, attempts = qdk_rodeo(prepare, TIMES, E0)
    F_ref, A_ref = pl.rodeo_track_U(vec, Ufun, TIMES, E0, GS)          # post-selected fidelity, cumulative acceptance
    results[label] = (infid_qdk, 1 - F_ref, A_ref)
    print(f"{label}: accepted at attempt {attempts}; probability that all six cycles accept {A_ref[-1]:.4f}")
    print("   cycle time t_k    " + "  ".join(f"{t:8.3f}" for t in TIMES))
    print("   1-F  QDK          " + "  ".join(f"{x:8.2e}" for x in infid_qdk))
    print("   1-F  pairinglib   " + "  ".join(f"{x:8.2e}" for x in 1 - F_ref))
    assert np.allclose(infid_qdk, 1 - F_ref, rtol=1e-5, atol=1e-10)

fig, ax = plt.subplots(figsize=(5.6, 3.8))
for (label, (iq, ir, _)), col in zip(results.items(), ["C3", "C0"]):
    M = np.arange(1, len(iq) + 1)
    ax.semilogy(M, ir, "-", color=col, alpha=0.6)
    ax.semilogy(M, iq, "o", color=col, label=label)
ax.set_xlabel("number of rodeo cycles $M$"); ax.set_ylabel("infidelity of the accepted state")
ax.set_title("Rodeo filter, one time set: QDK (points), pairinglib (lines)", fontsize=10)
ax.legend(fontsize=8); ax.grid(alpha=0.3, which="both")
plt.tight_layout(); plt.show()
""")

md(r"""
The curves above are for one set of cycle times, and they level off at about $2\times10^{-4}$:
this is the accuracy floor of the digital filter at $\delta t=0.25$, which the paper
characterizes by the averaged post-selection map ($1.1\times10^{-4}$ for the ensemble of time
sets).  With shots the quantity one measures on a device is the **acceptance**.  For the
Hartree-Fock determinant it tends to the overlap $p=0.868$ as the off-resonant weight is
filtered out.
""")

code(r"""
shots, t3 = 200, [float(t) for t in TIMES[:3]]
t0 = time.time()
batches, SEEDS = [], (1000, 2000, 3000)                     # shot i of a seeded run uses seed + i, so
for seed in SEEDS:                                          # independent batches need well-separated seeds
    runs = qsharp.run(qdk.code.HFAndFilter, shots, t3, float(E0), DT, G, seed=seed)
    accepted = np.array([[r == qsharp.Result.Zero for r in shot] for shot in runs])
    batches.append(np.cumprod(accepted, axis=1).mean(axis=0))
pooled = np.mean(batches, axis=0)
_, A_exact = pl.rodeo_track_U(hf.astype(complex), Ufun, TIMES[:3], E0, GS)
print(f"3 x {shots} shots of HFAndFilter with three cycles ({time.time() - t0:.0f} s)")
print("cycles                           1       2       3")
for seed, b in zip(SEEDS, batches):
    print(f"acceptance, seed {seed:<5d}       " + "  ".join(f"{x:.4f}" for x in b))
print("acceptance, pooled           " + "  ".join(f"{x:.4f}" for x in pooled))
print("acceptance, exact            " + "  ".join(f"{x:.4f}" for x in A_exact))
print(f"binomial standard error of the pooled value {np.sqrt(A_exact[-1] * (1 - A_exact[-1]) / (3 * shots)):.3f};  "
      f"overlap of the determinant p = {p_HF:.4f}")
assert abs(pooled[-1] - A_exact[-1]) < 4 * np.sqrt(A_exact[-1] * (1 - A_exact[-1]) / (3 * shots))
""")

md(r"""
**Energy scan.**  Scanning the target energy $E$ turns the filter into a spectrometer.  For
the scan we use deferred measurement: four cycles with four ancillas and no measurement,
after which the probability that all ancillas read zero is taken from the simulator state.
This gives the exact acceptance for each $E$ from a single simulation.  The input is the
Hartree-Fock determinant and the times are four of the cycle times used above.  The peaks
sit at the eigenvalues that carry weight in the determinant, with heights close to those
weights; the small bumps in between belong to this one time set and average out over
random schedules.
""")

code(r"""
SCAN_T = [float(t) for t in TIMES[1:5]]
def qdk_all_zero(E):
    "Probability that the four ancillas all read zero, from the simulator state."
    reset(); qsharp.eval("PrepareHF(2, qs);")
    for j, t in enumerate(SCAN_T):
        qsharp.eval(f"RodeoUnitary({t}, {E}, {DT}, {G}, anc[{j}], qs);")
    amp = np.array(qsharp.dump_machine().as_dense_state()).reshape(2**8, 2**4)
    return float(np.sum(np.abs(amp[:, 0]) ** 2))

t0 = time.time()
E_scan = np.linspace(-0.5, 4.5, 41)
P_qdk = np.array([qdk_all_zero(E) for E in E_scan]); reset()
E_fine = np.linspace(-0.5, 4.5, 401)
P_ref = np.array([pl.rodeo_track_U(hf.astype(complex), Ufun, SCAN_T, E, GS)[1][-1] for E in E_fine])
assert np.abs(P_qdk - np.interp(E_scan, E_fine, P_ref)).max() < 2e-3

weights = np.abs(evecs.T @ hf) ** 2
fig, ax = plt.subplots(figsize=(5.6, 3.8))
ax.plot(E_fine, P_ref, "-", color="0.4", label="pairinglib")
ax.plot(E_scan, P_qdk, "o", ms=4, color="C3", label="QDK simulator state")
for E_k, w_k in zip(evals, weights):
    if w_k > 1e-3 and E_k < 4.5:
        ax.axvline(E_k, ls=":", color="C0", lw=0.8)
ax.set_xlabel("target energy $E$"); ax.set_ylabel("probability of four accepted cycles")
ax.set_title("Rodeo energy scan from the Hartree-Fock determinant", fontsize=10)
ax.legend(fontsize=8); ax.grid(alpha=0.3)
plt.tight_layout(); plt.show()
print(f"scan of {len(E_scan)} energies in {time.time() - t0:.0f} s; maximum at E = {E_scan[P_qdk.argmax()]:.3f} "
      f"(exact ground-state energy {E0:.4f}, grid spacing {E_scan[1] - E_scan[0]:.3f})")
print("eigenvalues carrying weight in the determinant (dotted):",
      ", ".join(f"{E_k:.3f} ({w_k:.3f})" for E_k, w_k in zip(evals, weights) if w_k > 1e-3))
""")

# ---------------------------------------------------------------------------
md(r"""
## 6&nbsp; Compilation, gate counts and resource estimates

### Gate counts from the compiled QIR

`compile` turns a Q# program into QIR for a target profile.  With the base profile the
program is a flat list of native gates, which we count.  The QDK compiles a Pauli rotation
of weight $w$ into $2(w-2)$ CNOTs and one $ZZ$ rotation; counting a $ZZ$ rotation as two
CNOTs gives $2(w-1)$, the convention of the paper, so the two counts can be compared
directly.  A second interpreter context holds the base-profile compilation; the simulator
context above is left untouched.
""")

code(r"""
base = qdk.Context(target_profile=qsharp.TargetProfile.Base)
base.eval(QS_SOURCE)

def gate_counts(name, *args):
    "Native-gate counts of the base-profile QIR of a Q# program of pairing_model.qs."
    qir = str(base.compile(getattr(base.code, name), *args))
    c = Counter(re.findall(r"call void @__quantum__qis__(\w+?)__(?:body|adj)", qir))
    c["cnot_eq"] = c["cx"] + c["cz"] + 2 * c["rzz"]
    return c

rows = [
    ("pair ansatz (four parameters)",            gate_counts("SampleAnsatz", THETA),       192),
    ("first-order step of exp(-iH dt)",          gate_counts("CountFirstOrderStep"),       296),
    ("controlled first-order step",              gate_counts("CountControlledStep"),       416),
    ("coarse term, Gray-code phase polynomial",  gate_counts("CountCoarseGray"),            14),
    ("refinement T = 16, 43 steps",              gate_counts("CountRefine", 16.0, 43),   26660),
    ("refinement T = 30, 80 steps",              gate_counts("CountRefine", 30.0, 80),   49600),
]
print(f"{'program':42s} {'CNOT':>6} {'Rzz':>6} {'Rz':>6}   {'CNOT-equivalents':>16} {'paper':>7}")
for label, c, paper in rows:
    print(f"{label:42s} {c['cx']:6d} {c['rzz']:6d} {c['rz']:6d}   {c['cnot_eq']:16d} {paper:7d}")
    assert c["cnot_eq"] == paper
c = gate_counts("CountCoarseControlled")
print(f"\ncoarse term with the library's multi-controlled phase gate: {c['ccx']} Toffoli and {c['cx']} CNOT gates, "
      f"{qsharp.logical_counts(qdk.code.CountCoarseControlled)['numQubits'] - 4} auxiliary qubits")
""")

md(r"""
The compiled circuits reproduce the CNOT counts of the paper block by block: 192 for the
ansatz, 296 and 416 for the plain and the controlled step, 14 for the coarse term, and
$2n_s(296+14)$ for the refinement.  The coarse term shows how much a compilation choice
matters: the generic multi-controlled gate costs six Toffoli gates and two auxiliary qubits
where the phase polynomial needs fourteen CNOTs and none.

### Logical counts and resource estimates

For a fault-tolerant machine the cost is set by the non-Clifford content.  `logical_counts`
reports the logical qubits, the arbitrary-angle rotations, the CCZ gates and the
measurements of a program; the resource estimator `qdk.qre` turns them into physical qubits
and runtime for a hardware model, an error-correcting code and a magic-state factory.  We
estimate two complete programs, each with two rodeo cycles: the pair ansatz as input, and
the refinement pipeline of the paper ($T=30$, 80 steps).  The two hardware models are a
generic gate-based machine with error rate $10^{-4}$ and the neutral-atom model of the QDK
with its low-move surface code, both with default parameters; the numbers are an
illustration of the tool on our circuits, not a statement about a specific device.
""")

code(r"""
T2 = [float(t) for t in TIMES[1:3]]                         # two cycle times
programs = {
    "pair ansatz + 2 rodeo cycles":         (qdk.code.AnsatzAndFilter, (THETA, T2, float(E0), DT, G)),
    "refinement (T=30) + 2 rodeo cycles":   (qdk.code.RefineAndFilter, (30.0, 80, 0.6, T2, float(E0), DT, G)),
}
print(f"{'program':38s} {'qubits':>7} {'rotations':>10} {'rot. depth':>11} {'CCZ':>5} {'measurements':>13}")
for label, (op, args) in programs.items():
    lc = qsharp.logical_counts(op, *args)
    print(f"{label:38s} {lc['numQubits']:7d} {lc['rotationCount']:10d} {lc['rotationDepth']:11d} {lc['cczCount']:5d} {lc['measurementCount']:13d}")
""")

code(r"""
from qdk.qre import estimate
from qdk.qre.application import QSharpApplication
from qdk.qre.models import GateBased, NeutralAtom, SurfaceCode, SurfaceCodeLowMove, RoundBasedFactory

machines = {
    "gate-based, error 1e-4, 100 ns gates": (GateBased(error_rate=1e-4, gate_time=100, measurement_time=500),
                                             SurfaceCode.q() * RoundBasedFactory.q()),
    "neutral atoms, low-move surface code": (NeutralAtom(), SurfaceCodeLowMove.q() * RoundBasedFactory.q()),
}
estimates = {}
print(f"{'program':38s} {'hardware model':38s} {'physical qubits':>16} {'runtime':>12}")
for plabel, (op, args) in programs.items():
    app = QSharpApplication(op, args=args)
    for mlabel, (arch, isa) in machines.items():
        table = estimate(app, arch, isa_query=isa, max_error=0.01).as_frame()
        best = table.sort_values("qubits").iloc[0]            # the point of the Pareto front with fewest qubits
        seconds = best["runtime"].total_seconds()
        estimates[(plabel, mlabel)] = (int(best["qubits"]), seconds)
        runtime = f"{seconds:.2f} s" if seconds < 120 else f"{seconds / 60:.0f} min"
        print(f"{plabel:38s} {mlabel:38s} {int(best['qubits']):16d} {runtime:>12}")
print("\nTotal error budget 1 %; for each case the entry of the estimator's Pareto front with the fewest physical qubits.")
""")

md(r"""
### The neutral-atom device model

`qdk.simulation.NeutralAtomDevice` compiles QIR to the native gates of a zoned neutral-atom
machine (CZ, $\sqrt X$ and virtual $Z$ rotations), schedules the atom moves and simulates the
result.  The ansatz needs exactly 192 CZ gates, its CNOT count.  Sampling the compiled
program returns the determinant probabilities of the state.
""")

code(r"""
from qdk.simulation import NeutralAtomDevice

device = NeutralAtomDevice()
qir_ansatz = base.compile(base.code.SampleAnsatz, THETA)
native = Counter(re.findall(r"call void @__quantum__qis__(\w+?)__(?:body|adj)", str(device.compile(qir_ansatz))))
print("native gates of the pair ansatz on the neutral-atom device:",
      ", ".join(f"{native[g]} {g.upper()}" for g in ("cz", "sx", "rz", "mresetz")))

shots = 1000
samples = device.simulate(qir_ansatz, shots=shots, seed=1)
labels = Counter("".join("1" if r == qsharp.Result.One else "0" for r in shot) for shot in samples)
prob = {format(I, "08b"): abs(a) ** 2 for I, a in zip(states, psi_ansatz)}
print(f"\ndeterminant   sampled ({shots} shots)   |amplitude|^2 of the ansatz")
for label, count in labels.most_common():
    print(f"  {label}        {count / shots:.3f}               {prob.get(label, 0.0):.3f}")
""")

md(r"""
### A first look at noise

The simulator accepts a noise model in `qsharp.run`.  As an illustration we run the pair
ansatz followed by two rodeo cycles with depolarizing noise of strength $p$ and record two
diagnostics that a device also delivers: the acceptance of the filter, and the fraction of
accepted runs whose final measurement lies in the right symmetry sector (four particles, all
pairs intact).  The circuit has about $8.5\times10^{3}$ CNOTs, so the acceptance falls once
$p$ approaches the inverse gate count.  This is a generic noise model with few shots, meant
to show the mechanics; a matched study with a device noise model is among the open points
of the paper.
""")

code(r"""
def seniority_zero(bits):
    return sum(bits) == N and all(bits[2 * p] == bits[2 * p + 1] for p in range(K))

noise_levels, shots = [0.0, 1e-5, 1e-4, 3e-4, 1e-3], 100
acceptance, in_sector_fraction = [], []
t0 = time.time()
for p in noise_levels:
    kwargs = {} if p == 0 else {"noise": qsharp.DepolarizingNoise(p)}
    runs = qsharp.run(qdk.code.AnsatzAndFilter, shots, THETA, T2, float(E0), DT, G, seed=5, **kwargs)
    ok = [all(r == qsharp.Result.Zero for r in anc_bits) for anc_bits, _ in runs]
    good = [seniority_zero([r == qsharp.Result.One for r in reg]) for (_, reg), a in zip(runs, ok) if a]
    acceptance.append(np.mean(ok)); in_sector_fraction.append(np.mean(good) if good else np.nan)
print(f"{len(noise_levels)} noise levels x {shots} shots in {time.time() - t0:.0f} s")
print("depolarizing strength p     " + "  ".join(f"{p:8.0e}" for p in noise_levels))
print("acceptance of two cycles    " + "  ".join(f"{x:8.2f}" for x in acceptance))
print("accepted runs in the sector " + "  ".join(f"{x:8.2f}" for x in in_sector_fraction))

fig, ax = plt.subplots(figsize=(5.6, 3.6))
x = np.arange(len(noise_levels))
ax.plot(x, acceptance, "o-", color="C3", label="acceptance of two rodeo cycles")
ax.plot(x, in_sector_fraction, "s--", color="C0", label="accepted runs in the $N=4$, paired sector")
ax.set_xticks(x); ax.set_xticklabels(["0"] + [f"{p:.0e}" for p in noise_levels[1:]])
ax.set_xlabel("depolarizing strength $p$"); ax.set_ylim(0, 1.05)
ax.set_title(f"Pair ansatz + two rodeo cycles with noise ({shots} shots each)", fontsize=10)
ax.legend(fontsize=8); ax.grid(alpha=0.3)
plt.tight_layout(); plt.show()
""")

# ---------------------------------------------------------------------------
md(r"""
## 7&nbsp; The pairing model in QDK/Chemistry

QDK/Chemistry takes a Hamiltonian as one- and two-electron integrals in an orbital basis,
$$
H=\sum_{pq}h_{pq}\,E_{pq}+\frac12\sum_{pqrs}(pq|rs)\sum_{\sigma\tau}
a^\dagger_{p\sigma}a^\dagger_{r\tau}a_{s\tau}a_{q\sigma},
$$
and `ModelOrbitals` allows a model without a molecule or a basis set.  In this language the
four levels are four spatial orbitals with $h_{pp}=p$, and the pair-transfer term
$A^\dagger_pA_q$ is the integral $(pq|pq)=-g/2$, an **exchange integral**.  A real-orbital
two-electron tensor has the eight-fold permutation symmetry, so $(pq|qp)=(pq|pq)$: the
pair-transfer term necessarily comes with its exchange partner
$-\tfrac g2\sum_{\sigma\tau}a^\dagger_{p\sigma}a^\dagger_{q\tau}a_{p\tau}a_{q\sigma}
=\tfrac g2\,(2\,\mathbf S_p\!\cdot\!\mathbf S_q+\tfrac12 n_pn_q)$.  Its density part is removed
by the Coulomb integral $(pp|qq)=-g/4$, and the spin part vanishes on paired states.  With
$$
(pp|pp)=-\frac g2,\qquad (pq|pq)=(pq|qp)=-\frac g2,\qquad (pp|qq)=-\frac g4\qquad(p\neq q)
$$
the chemistry Hamiltonian is $H_{\rm pairing}+g\sum_{p<q}\mathbf S_p\!\cdot\!\mathbf S_q$.  It
conserves seniority, equals the pairing Hamiltonian on the seniority-zero states, and has the
same ground state.
""")

code(r"""
import qdk_chemistry.data as qcd
from qdk_chemistry.algorithms import create
from qdk_chemistry.data import AlgorithmRef
from qdk_chemistry.utils import Logger
Logger.set_global_level("warn")

def pairing_integrals(k, g, exchange_partner=True):
    '''One- and two-electron integrals (chemists' notation) of the pairing model.  With
    exchange_partner=False only (pq|pq) is set and the tensor is not eight-fold symmetric.'''
    h1 = np.diag(np.arange(k, dtype=float))
    h2 = np.zeros((k,) * 4)
    for p in range(k):
        h2[p, p, p, p] = -g / 2
        for q in range(k):
            if p != q:
                h2[p, q, p, q] = -g / 2
                if exchange_partner:
                    h2[p, q, q, p] = -g / 2
                    h2[p, p, q, q] = -g / 4
    return h1, h2

def chemistry_hamiltonian(h1, h2):
    container = qcd.CanonicalFourCenterHamiltonianContainer(
        h1, h2.reshape(-1), qcd.ModelOrbitals(len(h1)), 0.0, np.zeros_like(h1))
    return qcd.Hamiltonian(container)

h1, h2 = pairing_integrals(K, G)
assert all(np.allclose(h2, h2.transpose(t)) for t in [(1, 0, 2, 3), (0, 1, 3, 2), (2, 3, 0, 1)])   # eight-fold symmetry
hamiltonian = chemistry_hamiltonian(h1, h2)

cas = create("multi_configuration_calculator", "macis_cas")                 # exact diagonalization (MACIS)
E_cas, wfn_cas = cas.run(hamiltonian, n_active_alpha_electrons=N // 2, n_active_beta_electrons=N // 2)
print(f"MACIS complete-active-space energy  {E_cas:.10f}")
print(f"pairinglib exact energy             {E0:.10f}")
print("leading determinants (2 = doubly occupied level):",
      {det.to_string(): round(c, 4) for det, c in wfn_cas.get_top_determinants(max_determinants=6).items()})
assert abs(E_cas - E0) < 1e-9
""")

md(r"""
The complete-active-space solver returns the exact energy of the paper, and the six leading
determinants are the six seniority-zero states.  The **qubit mapper** then gives the
Jordan-Wigner qubit operator.  Its conventions differ from ours in two ways that matter when
circuits are exchanged: the spin orbitals are ordered in blocks (all up, then all down;
`to_interleaved` converts), and qubit 0 is the rightmost character of a Pauli string.
""")

code(r"""
mapper = create("qubit_mapper", "qdk")
qubit_op = mapper.run(hamiltonian, qcd.MajoranaMapping.jordan_wigner(num_modes=2 * K))
print(qubit_op.get_summary())

PAULI = {"I": np.eye(2), "X": np.array([[0, 1], [1, 0]]), "Y": np.array([[0, -1j], [1j, 0]]), "Z": np.diag([1.0, -1.0])}
def pauli_matrix(strings, coefficients):
    "Dense matrix of a sum of Pauli strings, first character = most significant qubit."
    M = np.zeros((2 ** len(strings[0]),) * 2, dtype=complex)
    for s, c in zip(strings, coefficients):
        m = np.array([[1.0]])
        for ch in s:
            m = np.kron(m, PAULI[ch])
        M += c * m
    return M

interleaved = qubit_op.to_interleaved(K)                                    # our ordering: (level, spin)
H_chem = pauli_matrix([s[::-1] for s in interleaved.pauli_strings], np.array(interleaved.coefficients))
H_chem = H_chem[np.ix_(SECTOR, SECTOR)].real                                # N = 4 sector, pairinglib labels
paired = pl.seniority_zero_mask(K, states)
print(f"seniority-zero block: max |H_chemistry - H_pairing| = {np.abs(H_chem[np.ix_(paired, paired)] - H[np.ix_(paired, paired)]).max():.1e}")
print(f"coupling between paired and broken-pair states:      {np.abs(H_chem[np.ix_(paired, ~paired)]).max():.1e}")
print("lowest levels, chemistry form:", np.round(np.linalg.eigvalsh(H_chem)[:4], 6))
print("lowest levels, pairing model: ", np.round(evals[:4], 6))
assert np.abs(H_chem[np.ix_(paired, paired)] - H[np.ix_(paired, paired)]).max() < 1e-12
""")

md(r"""
The paired block is identical and decoupled; only the broken-pair levels move, by the spin
exchange.  **A point to raise with the developers:** if only $(pq|pq)$ is supplied, without
the symmetry partners, the components of the toolkit read the tensor differently.
""")

code(r"""
bare = chemistry_hamiltonian(*pairing_integrals(K, G, exchange_partner=False))
E_bare, _ = cas.run(bare, n_active_alpha_electrons=N // 2, n_active_beta_electrons=N // 2)
op_bare = mapper.run(bare, qcd.MajoranaMapping.jordan_wigner(num_modes=2 * K)).to_interleaved(K)
H_bare = pauli_matrix([s[::-1] for s in op_bare.pauli_strings], np.array(op_bare.coefficients))[np.ix_(SECTOR, SECTOR)].real
print("two-electron tensor with (pq|pq) only (not eight-fold symmetric):")
print(f"   MACIS solver, lowest energy          {E_bare:.6f}   (the pairing model: {E0:.6f})")
print(f"   qubit mapper, lowest N = 4 level     {np.linalg.eigvalsh(H_bare)[0]:.6f}")
""")

md(r"""
With symmetric integrals the two agree, so the symmetric form is the one to use.  The rest of
the chemistry workflow then runs unchanged: a **state-preparation** circuit for a
wavefunction given by its determinants (here the six paired determinants, i.e. the exact
ground state), the **energy estimator** with shots on that circuit, and **iterative phase
estimation** with a Trotterized evolution from the Hartree-Fock determinant, which like the
rodeo algorithm uses a single ancilla with mid-circuit measurement.
""")

code(r"""
projected = create("projected_multi_configuration_calculator")
top6 = wfn_cas.get_top_determinants(max_determinants=6)
E_six, wfn_six = projected.run(hamiltonian, list(top6.keys()))               # the six paired determinants
E_det, wfn_det = projected.run(hamiltonian, list(wfn_cas.get_top_determinants(max_determinants=1).keys()))
print(f"energy in the space of the six paired determinants {E_six:.10f};  single determinant {E_det:.4f}")

state_prep = create("state_prep", "sparse_isometry")
circuit_six, circuit_det = state_prep.run(wfn_six), state_prep.run(wfn_det)

estimator = create("expectation_estimator", "qdk")
estimator.settings().set("circuit_executor", AlgorithmRef("circuit_executor", "qdk_full_state_simulator"))
grouped = create("term_grouper", "qubit_wise_commuting").run(qubit_hamiltonian=qubit_op)
t0 = time.time()
energy, _ = estimator.run(circuit=circuit_six, qubit_hamiltonian=grouped, total_shots=50000)
print(f"energy estimator, 50 000 shots: {energy.energy_expectation_value:.4f} +- {np.sqrt(energy.energy_variance):.4f}"
      f"   (exact {E0:.4f}; {time.time() - t0:.0f} s)")
""")

code(r"""
bits, t_evolve = 8, 0.5
qpe = create("phase_estimation", "qdk_iterative")
qpe.settings().set("qpe_circuit_builder", AlgorithmRef(
    "qpe_circuit_builder", "qdk_iterative", num_bits=bits,
    unitary_builder=AlgorithmRef("hamiltonian_unitary_builder", "trotter", time=t_evolve, order=2, num_divisions=2)))
t0 = time.time()
result = qpe.run(state_preparation=circuit_det, qubit_hamiltonian=qubit_op)
print(f"iterative phase estimation from the Hartree-Fock determinant ({time.time() - t0:.0f} s)")
print(f"   bits {result.bitstring_msb_first}, energy {result.raw_energy:.4f}   (exact {E0:.4f}, "
      f"resolution 2 pi / (t 2^bits) = {2 * np.pi / (t_evolve * 2 ** bits):.3f})")
assert abs(result.raw_energy - E0) < 2 * np.pi / (t_evolve * 2 ** bits)
""")

# ---------------------------------------------------------------------------
md(r"""
## 8&nbsp; Summary

**What was checked** (QDK against `pairinglib` and the paper, $N=4$, $k=4$, $g=1$):

| stage | quantity | QDK | reference |
|---|---|---|---|
| Hamiltonian blocks | unitaries of $e^{-i\tau h_{pq}}$, $e^{-i\tau D}$, Trotter step, controlled evolution | agree to the seven digits of `dump_operation` | `pairinglib` |
| pair ansatz | energy, infidelity | $0.636987$, $1.8\times10^{-4}$ | same |
| refinement $2\to4$ | overlap at $T=16$ (43 steps) and $T=30$ (80 steps) | $0.9922$, $0.9977$ | same |
| rodeo cycles | infidelity after each accepted cycle; acceptance from shots | agree to all digits; within the binomial error | `pairinglib` |
| compiled QIR | CNOT-equivalents: ansatz, step, controlled step, coarse term, refinement | $192$, $296$, $416$, $14$, $26\,660$ and $49\,600$ | the counts of the paper |
| QDK/Chemistry | complete-active-space energy; paired block of the qubit operator | $0.6355484736$; identical | exact diagonalization |

**What the QDK added** to what the paper has: compiled QIR for a target profile, logical
counts and physical resource estimates for two hardware models, native-gate compilation and
sampling on the neutral-atom device model, and a first noisy run of the filter.

**Points for the discussion with the QDK team**

1. *Model Hamiltonians beyond molecules.*  The pairing force is an exchange integral, and an
   eight-fold symmetric tensor carries the spin-exchange partner.  A two-body tensor without
   that symmetry is read differently by the solver and by the qubit mapper.  Is a general
   fermionic two-body operator (nuclear pairing, effective interactions with complex or
   non-symmetric matrix elements) a supported input, and through which container?
2. *Bringing our own circuits.*  The refinement path and the rodeo cycle are written in Q#
   here; how should they be registered so that QDK/Chemistry state preparation, unitary
   builders and executors can be combined with them, given the different orbital ordering
   and bit-order conventions?
3. *Post-selection and randomized schedules.*  The rodeo filter draws new evolution times
   for every attempt and discards runs on an ancilla outcome.  How should such a program be
   handed to the resource estimator (expected cost per accepted run) and to a device?
4. *Arbitrary-angle rotations.*  Our circuits are dominated by small-angle rotations
   ($10^{4}$ for the refinement).  What is the recommended treatment on the logical level
   for the neutral-atom architecture?
5. *Noise.*  Which noise model of the QDK is closest to the Magne machine, so that the
   acceptance statistics above can be turned into a prediction?

**Next steps on our side:** the larger pairing case (four pairs on eight levels, sixteen
qubits), the Hubbard chain (QDK/Chemistry has Hubbard builders), the energy scan and the
calibration of the refinement controls as a device-level protocol, and the comparison with
the phase-estimation tools of QDK/Chemistry at matched cost.
""")

# ---------------------------------------------------------------------------
def build():
    nb = nbf.v4.new_notebook()
    nb.metadata["kernelspec"] = {"display_name": "Python 3 (ipykernel)", "language": "python", "name": "python3"}
    nb.metadata["language_info"] = {"name": "python"}
    nb.cells = [nbf.v4.new_markdown_cell(s) if kind == "md" else nbf.v4.new_code_cell(s) for kind, s in cells]
    nbf.write(nb, OUT)
    print(f"wrote {OUT.name}: {len(nb.cells)} cells")


def execute_and_check():
    from nbconvert.preprocessors import ExecutePreprocessor
    nb = nbf.read(OUT, as_version=4)
    ExecutePreprocessor(timeout=1800, kernel_name="python3").preprocess(nb, {"metadata": {"path": str(HERE)}})
    nbf.write(nb, OUT)
    text, figures = "", 0
    for c in nb.cells:
        for o in c.get("outputs", []):
            assert o.output_type != "error", f"cell failed: {o.get('evalue')}"
            if o.output_type == "stream":
                text += o.text
            figures += "image/png" in o.get("data", {})
    for anchor in ["0.635548", "0.636987", "0.992215", "0.997721", "49600", "26660", "0.6355484736"]:
        assert anchor in text, f"anchor {anchor} missing from the outputs"
    assert figures == 4, f"expected 4 figures, found {figures}"
    print(f"executed and checked: no errors, {figures} figures, anchors present")


if __name__ == "__main__":
    build()
    if "--execute" in sys.argv:
        execute_and_check()
