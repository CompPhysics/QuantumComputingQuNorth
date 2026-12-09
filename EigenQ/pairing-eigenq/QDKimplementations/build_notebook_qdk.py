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

Requirements: pip install "qdk[ec,azure]" qdk-chemistry pandas nbformat nbconvert ipykernel
(developed with qdk 1.34.0, qodec 0.2.2 and qdk-chemistry 2.3.0; qdk[ec] needs
Python >= 3.11), plus pairinglib (../src).  The Q# code is in pairing_model.qs and
pairing_logical_c4.qs; the notebook writes the QIR files and the qodec for a later
submission to Azure Quantum into azure_submission/ and submits nothing.
"""
import re
import sys
from pathlib import Path

import nbformat as nbf

HERE = Path(__file__).resolve().parent
QS = (HERE / "pairing_model.qs").read_text()
QS_C4 = (HERE / "pairing_logical_c4.qs").read_text()
OUT = HERE / "PairingQDK.ipynb"


def qs_section(name, source=QS):
    """The Q# source between the marker `// --- [name]` and the next marker."""
    m = re.search(r"// --- \[%s\] -+\n(.*?)(?=\n// --- \[|\Z)" % name, source, re.S)
    return m.group(1).strip("\n")


def qs_block(name, source=QS):
    return "```qsharp\n" + qs_section(name, source) + "\n```"


cells = []
md = lambda s: cells.append(("md", s.strip("\n")))
code = lambda s: cells.append(("code", s.strip("\n")))

# ---------------------------------------------------------------------------
md(r"""
# The pairing model with the Microsoft QDK: four particles on four levels

This notebook implements the simplest case of our pairing-model study, $N=4$ particles on
$k=4$ doubly degenerate levels (eight qubits), with the Microsoft Quantum Development Kit.
It was prepared for the workshop *QDK: Tools & Applications* (QuNorth and Microsoft,
9 December 2026) and has four aims:

1. to express the building blocks of the eigenstate-preparation pipeline of the paper
   (*Resolution refinement followed by the rodeo algorithm: a gate-level benchmark of
   eigenstate-preparation routes on the pairing Hamiltonian*) in **Q#**, driven from Python
   with the `qdk` package;
2. to use the QDK tools on them: the simulators, mid-circuit measurement, compilation to
   QIR, the resource estimator, the neutral-atom device model and noise;
3. to test how a many-body model that is not a molecule enters **QDK/Chemistry**
   (`qdk-chemistry`): integrals, the complete-active-space solver, the qubit mapping, state
   preparation, energy estimation and phase estimation;
4. to take the first steps towards error-corrected runs in the cloud: the QDK tools for
   quantum error correction (`qdk.ec` and `qodec`) applied to the reference state of the
   model, and the programs compiled and stored for submission to Azure Quantum.

The physics is not redefined here.  The reference results come from `pairinglib`, the
tested package behind the paper, and every Q# block is compared with it, so the QDK
implementation is an independent second implementation of the same circuits.

**Requirements.**  `pip install "qdk[ec,azure]" qdk-chemistry pandas` (this notebook was
developed with `qdk` 1.34.0, `qodec` 0.2.2 and `qdk-chemistry` 2.3.0; the error-correction
tools need Python 3.11 or later) and `pairinglib` from this repository
(`pip install -e ..`, or the notebook finds `../src` by itself).  The Q# code is in
`pairing_model.qs` and `pairing_logical_c4.qs`, next to this notebook; the excerpts shown
below are taken from these files.  A full run takes a few minutes on a laptop.  Nothing is
sent to the cloud: the last section only prepares the submission.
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
### The instruction-set view: gate resources in the ISA of `qdk.qre`

The estimator is organized around *instruction set architectures* (ISAs), and the numbers
above can be taken apart along that structure.  Three objects enter an estimate:

* the **trace** of the application: the sequence of logical instructions the program
  executes, together with the ISA it *requires*;
* the **architecture**, which *provides* a physical ISA: each instruction with the qubits
  it occupies, its duration and its error rate;
* **ISA transforms**, the error-correcting code and the magic-state factory, which build
  logical instructions from physical ones.  An *ISA query* such as
  `SurfaceCode.q() * RoundBasedFactory.q()` enumerates the transforms over their parameters
  (code distance, distillation pipelines), and a *trace query* does the same for the
  rewriting of the trace.

An estimate is the match of one transformed trace with one logical ISA; the estimator keeps
the matches that are optimal in qubits and runtime.

**Gate resources.**  We start with the traces.  With `use_trace_backend=True` the Q# program
is recorded gate by gate in ISA instructions, without the reduction to rotation counts that
`logical_counts` makes.  This is a third, independent count of our circuits, next to the
paper and to the compiled QIR above: CNOT $+\,2\times$RZZ must again give the
CNOT-equivalents of the paper, and RZ $+$ RZZ the rotation count of `logical_counts`.
""")

code(r"""
from qdk.qre import PSSPC, LatticeSurgery, instruction_name

def isa_trace(op, args=()):
    "The trace of a Q# program: the logical instructions it executes, gate by gate."
    return QSharpApplication(op, args=args, use_trace_backend=True).get_trace()

def isa_counts(trace):
    return Counter({instruction_name(i): n for i, n in trace.gate_counts.items()})

trace_rows = [
    ("pair ansatz (four parameters)",        qdk.code.SampleAnsatz,        (THETA,),       192),
    ("first-order step of exp(-iH dt)",      qdk.code.CountFirstOrderStep, (),             296),
    ("controlled first-order step",          qdk.code.CountControlledStep, (),             416),
    ("coarse term, Gray-code polynomial",    qdk.code.CountCoarseGray,     (),              14),
    ("refinement T = 30, 80 steps",          qdk.code.CountRefine,         (30.0, 80),   49600),
] + [(label, op, args, None) for label, (op, args) in programs.items()]
TRACES = {}
print(f"{'program':36s} {'qubits':>6} {'H':>6} {'S,S+':>6} {'CNOT':>6} {'RZZ':>5} {'RZ':>5} {'X':>3} {'meas':>5} "
      f"{'gates':>7} {'depth':>6}   {'CNOT-eq.':>8} {'paper':>6}")
for label, op, args, paper in trace_rows:
    trace = TRACES[label] = isa_trace(op, args)
    c = isa_counts(trace)
    cnot_eq = c["CNOT"] + 2 * c["RZZ"]
    print(f"{label:36s} {trace.total_qubits:6d} {c['H']:6d} {c['S'] + c['S_DAG']:6d} {c['CNOT']:6d} {c['RZZ']:5d} {c['RZ']:5d} "
          f"{c['PAULI_X']:3d} {c['MEAS_RESET_Z']:5d} {trace.num_gates:7d} {trace.depth:6d}   {cnot_eq:8d} {paper if paper else '':>6}")
    assert sum(c.values()) == trace.num_gates and (paper is None or cnot_eq == paper)
    assert c["RZ"] + c["RZZ"] == qsharp.logical_counts(op, *args)["rotationCount"]
""")

md(r"""
The traces reproduce the counts of the paper once more.  They also show what the two
complete programs are made of: about $8.5\times10^{3}$ and $5.8\times10^{4}$
CNOT-equivalents, and Clifford gates (H, S, CNOT) that outnumber the rotations by an order
of magnitude.

**From the required ISA to a fault-tolerant one.**  As written, the program asks the machine
for H, S, CNOT, Pauli X, measurement with reset, and arbitrary-angle RZ and RZZ rotations.
No error-corrected machine offers the rotations directly.  The default trace query applies
two transforms.  `PSSPC` (Pauli-based computation) absorbs the Clifford gates into
multi-qubit Pauli measurements and synthesizes each rotation from a fixed number of T
states; `LatticeSurgery` turns the Pauli measurements into lattice-surgery steps.  After
them the program requires only two logical instructions: a lattice-surgery step on all
logical qubits and a supply of T states.  The nine algorithm qubits become 28 logical
qubits, $2n+\lceil\sqrt{8n}\,\rceil+1$ for the layout of Beverland *et al.*
(arXiv:2211.07629).
""")

code(r"""
plabel = "pair ansatz + 2 rodeo cycles"
trace = TRACES[plabel]
n_rotations = isa_counts(trace)["RZ"] + isa_counts(trace)["RZZ"]
print(f"ISA required by '{plabel}' as written:\n{trace.required_isa.as_frame().sort_index().to_string()}\n")
for n_t in (16, 20):
    pbc = PSSPC(num_ts_per_rotation=n_t).transform(trace)          # rotations -> T states, Cliffords absorbed
    surgery = LatticeSurgery().transform(pbc)                       # Pauli measurements -> lattice-surgery steps
    steps = isa_counts(surgery)["LATTICE_SURGERY"]
    t_states = {instruction_name(i): n for i, n in surgery.resource_states.items()}["T"]
    print(f"{n_t} T states per rotation: {surgery.total_qubits} logical qubits, {steps} lattice-surgery steps, "
          f"{t_states} T states (= {n_rotations} rotations x {n_t})")
    assert t_states == n_t * n_rotations and surgery.total_qubits == 28
print(f"\nISA required after the two transforms:\n{surgery.required_isa.as_frame().to_string()}")
""")

md(r"""
**What the machines provide.**  The architecture models list their physical instructions
with space (qubits), time (ns) and error rate; these tables are the place where the
parameters of a real device would be entered (a custom model is a subclass of
`qdk.qre.Architecture` with its own `provided_isa`).  The ISA query then builds the logical
ISAs.  For the gate-based model, the surface code over its range of distances combined with
the round-based distillation factories gives more than a thousand candidates, from a T state
taken almost directly from the hardware to one distilled to an error of $10^{-27}$.
""")

code(r"""
gate_based, atoms = machines["gate-based, error 1e-4, 100 ns gates"][0], machines["neutral atoms, low-move surface code"][0]
print("physical ISA of the neutral-atom model (space in qubits, time in ns):")
print(atoms.provided_isa(atoms.context()).as_frame().sort_index().to_string())
frame = gate_based.provided_isa(gate_based.context()).as_frame()
print(f"\nphysical ISA of the gate-based model: {len(frame)} instructions, among them")
print(frame.loc[["H", "CNOT", "T", "MEAS_Z"]].to_string())

logical_isas = list((SurfaceCode.q() * RoundBasedFactory.q()).enumerate(gate_based.context()))
by_space = sorted(logical_isas, key=lambda isa: isa.as_frame().loc["T", "space"])
print(f"\nSurfaceCode x RoundBasedFactory on the gate-based model: {len(logical_isas)} logical ISAs, each a")
print("LATTICE_SURGERY instruction at one code distance and a T-state instruction; the smallest, median and largest factory:")
for isa in (by_space[0], by_space[len(by_space) // 2], by_space[-1]):
    row = isa.as_frame().loc["T"]
    print(f"   T state: {int(row['space']):7d} physical qubits, {row['time'] / 1e3:7.1f} us, error {row['error']:.1e}")
""")

md(r"""
**The estimate, point by point.**  We now repeat the estimates and keep the complete Pareto
fronts.  The trace query is widened by a slow-down factor of the logical clock: running the
algorithm more slowly lets fewer factories deliver the same number of T states, which trades
runtime for qubits.  For every point the result carries the logical ISA that realizes it: the
code distance, the split of the physical qubits between computation and factories, the
number of T states per rotation chosen within the error budget, and the *instruction source
graph*, which records from which physical instructions each logical instruction was built.
""")

code(r"""
import pandas as pd
from qdk.qre.instruction_ids import T, LATTICE_SURGERY
from qdk.qre.property_keys import (DISTANCE, CODE_CYCLE_TIME, NUM_TS_PER_ROTATION, LOGICAL_COMPUTE_QUBITS,
                                   PHYSICAL_COMPUTE_QUBITS, PHYSICAL_FACTORY_QUBITS)

def fmt_time(seconds):
    return f"{seconds:.2f} s" if seconds < 120 else f"{seconds / 60:.0f} min"

def describe(entry):
    "One point of a Pareto front: the resources and the logical ISA behind them."
    code_node, factory = entry.source[LATTICE_SURGERY].instruction, entry.factories[T]
    return {"qubits": entry.qubits, "runtime": fmt_time(entry.runtime / 1e9), "error": round(entry.error, 4),
            "logical qubits": entry.properties[LOGICAL_COMPUTE_QUBITS], "distance": code_node.get_property(DISTANCE),
            "code cycle (us)": code_node.get_property(CODE_CYCLE_TIME) / 1e3,
            "compute qubits": entry.properties[PHYSICAL_COMPUTE_QUBITS],
            "factory qubits": entry.properties[PHYSICAL_FACTORY_QUBITS], "factory copies": factory.copies,
            "T per rotation": entry.properties[NUM_TS_PER_ROTATION], "T states": factory.states,
            "T error": f"{entry.source[T].instruction.error_rate():.1e}"}

def isa_source(entry):
    "The instruction source graph of an estimate, without the parameter lists of the models."
    lines = []
    for line in str(entry.source).splitlines():
        head, _, transform = line.partition(" @ ")
        d = re.search(r"distance=(\d+)", transform)
        lines.append(f"   {head} @ {transform.split('(')[0]}" + (f"(distance={d.group(1)})" if d else ""))
    return "\n".join(lines)

trace_query = PSSPC.q() * LatticeSurgery.q(slow_down_factor=[1.0, 1.5, 2.0, 3.0, 4.0])
frontiers = {}
for plabel, (op, args) in programs.items():
    for mlabel, (arch, isa_query) in machines.items():
        app = QSharpApplication(op, args=args)
        table = estimate(app, arch, isa_query, trace_query, max_error=0.01)
        frontiers[(plabel, mlabel)] = sorted(table, key=lambda entry: entry.qubits)
        # without the slow-down the cheapest point is the entry of the table above
        fastest = min(estimate(app, arch, isa_query, max_error=0.01), key=lambda entry: entry.qubits)
        assert fastest.qubits == estimates[(plabel, mlabel)][0] and abs(fastest.runtime / 1e9 - estimates[(plabel, mlabel)][1]) < 1e-6
        print(f"\n{plabel} | {mlabel}")
        print(f"{table.stats.num_isas} ISAs x {table.stats.num_traces} traces, {table.stats.successful_estimates} "
              f"within the error budget, {len(table)} on the Pareto front:")
        print(pd.DataFrame([describe(entry) for entry in frontiers[(plabel, mlabel)]]).to_string(index=False))

entry = frontiers[("pair ansatz + 2 rodeo cycles", "neutral atoms, low-move surface code")][0]
print(f"\ninstruction source graph of the neutral-atom estimate ({entry.qubits} qubits):\n{isa_source(entry)}")
""")

md(r"""
Three observations on these tables.

* *The factories set the size.*  With the round-based distillation factories, the
  production of T states takes 30 to 91 per cent of the physical qubits along the gate-based
  front of the ansatz program, and 63 to 93 per cent for the refinement program.  The
  computation itself occupies 28 logical qubits at distance 7 to 11, at most 6748 physical
  qubits.  Our circuits contain no Toffoli gates: every T state is spent on the synthesis
  of an arbitrary-angle rotation, 15 to 17 of them per rotation.
* *Time can be traded for qubits.*  Slowing the logical clock by a factor of four halves the
  qubit count of the ansatz program on the gate-based model, and reduces the refinement
  program from about 29 000 to about 12 000 qubits at three times the runtime.
* *The neutral-atom estimates are limited by the code cycle*, about a millisecond with atom
  transport against a microsecond for the gate-based model.  One factory then keeps up with
  the computation, and the fronts shrink to one or two points.

The ISA query is the place to exchange the error-correction ingredients.  As an example we
replace the round-based factory by the two other T-state models of the estimator, the
distillation factories of Litinski (`Litinski19Factory`) and magic-state cultivation
(`GSJ24Factory`), for the ansatz program on both machines.
""")

code(r"""
from qdk.qre.models import Litinski19Factory, GSJ24Factory

factory_models = {"round-based distillation": RoundBasedFactory, "Litinski distillation": Litinski19Factory,
                  "magic-state cultivation": GSJ24Factory}
plabel = "pair ansatz + 2 rodeo cycles"
op, args = programs[plabel]
alternatives = {}
print(f"{plabel}: the point with the fewest qubits for three T-state models\n")
print(f"{'hardware model':38s} {'T states from':26s} {'physical qubits':>15} {'in factories':>13} {'runtime':>10}")
for mlabel, code_model in [("gate-based, error 1e-4, 100 ns gates", SurfaceCode), ("neutral atoms, low-move surface code", SurfaceCodeLowMove)]:
    arch = machines[mlabel][0]
    for flabel, factory_model in factory_models.items():
        table = estimate(QSharpApplication(op, args=args), arch, code_model.q() * factory_model.q(), max_error=0.01)
        best = alternatives[(mlabel, flabel)] = min(table, key=lambda entry: entry.qubits)
        print(f"{mlabel:38s} {flabel:26s} {best.qubits:15d} {best.properties[PHYSICAL_FACTORY_QUBITS]:13d} {fmt_time(best.runtime / 1e9):>10}")
    assert alternatives[(mlabel, "round-based distillation")].qubits == estimates[(plabel, mlabel)][0]

fig, ax = plt.subplots(figsize=(7.6, 4.4))
styles = {"gate-based, error 1e-4, 100 ns gates": "o-", "neutral atoms, low-move surface code": "s-"}
for i, ((pl_, ml_), front) in enumerate(frontiers.items()):
    ax.plot([e.runtime / 1e9 for e in front], [e.qubits for e in front], styles[ml_], color=f"C{i // 2}", ms=5, lw=1,
            mfc="none" if "neutral" in ml_ else None, label=f"{pl_.split(' + ')[0]}, {ml_.split(',')[0]}")
for (ml_, fl_), e in alternatives.items():
    if fl_ == "magic-state cultivation":
        ax.plot(e.runtime / 1e9, e.qubits, "*", color="C3", ms=11, label="pair ansatz, cultivated T states" if "gate" in ml_ else None)
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlabel("runtime (s)"); ax.set_ylabel("physical qubits")
ax.set_title("Pareto fronts of the resource estimates (two rodeo cycles, error budget 1 %)", fontsize=10)
ax.legend(fontsize=8); ax.grid(alpha=0.3, which="both")
plt.tight_layout(); plt.show()
""")

md(r"""
With cultivated T states the gate-based estimate of the ansatz program falls from about
12 000 to about 3000 physical qubits, almost all of them in the 28 logical qubits of the
computation.  The estimates therefore depend more on how T states are produced, and on how
many of them a small-angle rotation costs, than on the size of our register.  This is the
quantitative form of point 4 of the discussion list in the summary.  All numbers are for
the models as shipped with `qdk` and their default parameters; they illustrate the method on
our circuits and are not statements about a specific device.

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
## 8&nbsp; Quantum error correction with the QDK

The resource estimates of section 6 assume surface codes of distance 7 to 15, far beyond
what can be run today.  The error-correction tools of the QDK start at the other end, with
small codes that can be executed now.  Their central object is the **qodec** (package
`qodec`): the formal description of an executable protocol.  It contains a code, a *logical
instruction set*, and for every logical instruction a *gadget*, the physical circuit that
implements it, with the parity checks and readout equations that belong to it.  The module
`qdk.ec` analyzes codes and gadgets and audits a qodec, and
`qdk.simulation.run_qir(..., qodec=...)` runs a logical program through the protocol, with
noise and a decoder.  In the language of section 6 a qodec is a logical ISA together with
its implementation.

**The code.**  We use the smallest one, the $[[4,2,2]]$ code C4: four physical qubits, two
logical qubits, distance two.  It detects every single-qubit error and corrects none.  It
fits the pairing model in a specific way: one block holds the two spin states of one level
$p$.  With that assignment the product of the two logical $X$ operators, the physical
operator $X_1X_2$ of weight two, creates or removes the pair of the level, and the product
of the two logical $Z$ operators, $Z_1Z_2$, is the seniority parity of the level.  A model
with $k$ levels uses $k$ blocks: $4k$ data qubits instead of $2k$.
""")

code(r"""
import qodec
from qdk import ec

c4 = qodec.Code(
    "C4",
    stabilizers=["X_0 X_1 X_2 X_3", "Z_0 Z_1 Z_2 Z_3"],
    x=["X_0 X_1", "X_0 X_2"],            # logical X of (p, up) and of (p, down)
    z=["Z_0 Z_2", "Z_0 Z_1"],            # logical Z of (p, up) and of (p, down)
)
profile = ec.CodeProfile(c4)
distance = profile.distance()
print(f"qodec {version('qodec')}:  C4 is a [[{profile.length}, {profile.logical_qubit_count}, {distance.value}]] code;  "
      f"stabilizers {profile.stabilizers}, logical X {profile.x}, logical Z {profile.z}")
print(f"an undetected error of minimal weight: {distance.witness.product} (syndrome {sorted(profile.syndrome_of(distance.witness.product))})")
for label, operator in [("pair creation / removal", "X_1 X_2"), ("seniority parity", "Z_1 Z_2"), ("a single bit flip", "X_0"), ("a single phase flip", "Z_3")]:
    pauli = ec.Pauli(operator)
    effect = f"logical operator {profile.logical_effect_of(pauli)}" if profile.is_logical(pauli) else \
             f"detected, syndrome {sorted(profile.syndrome_of(pauli))}"
    print(f"   {operator:8s} {label:24s} {effect}")
assert distance.value == 2 and str(profile.logical_effect_of(ec.Pauli("X_1 X_2"))) == "XX"
""")

md(r"""
**A baseline protocol.**  `ec.build_qodec` builds a two-layer qodec from the code: the
logical C4 instructions on top, physical operations (reset, H, CX, CZ, measurement) below.
The builder tries seven logical instructions and verifies the action of every gadget.  For
C4 it omits the transversal Hadamard, which in this code also exchanges the two logical
qubits and therefore does not match the declared instruction; with `strict=False` the
remaining six are kept.  `ec.audit` checks that all circuits, checks and readout equations
are consistent.  The audit says nothing about faults.  That is the task of the *gadget
distance*: the smallest number of circuit faults that changes the logical action while
every check stays silent.
""")

code(r"""
def gadget_distances(protocol):
    return {name: ec.GadgetProfile(gadget).distance().value for name, gadget in sorted(protocol.layers[0].gadgets.items())}

baseline = ec.build_qodec(c4, strategy="bare-css/v1", strict=False)
print("logical instructions :", ", ".join(baseline.layers[0].instruction_set.instructions))
print("physical instructions:", ", ".join(baseline.layers[1].instruction_set.instructions))
print("omitted by the builder:", ", ".join(baseline.metadata["qdk.ec"]["build"]["omitted"]))
print(ec.audit(baseline))
print("gadget distances:", gadget_distances(baseline))
""")

md(r"""
The measurements and the transversal CNOT have distance two, but the preparations and the
stabilizer measurement have distance one: a single fault on an ancilla spreads to two data
qubits and goes unnoticed.  We make two changes.

1. *Distance two for every gadget.*  We take the circuits of the QDK walkthrough for this
   code (`samples/notebooks/qdk_ec` in the `microsoft/qdk` repository): Reichardt's
   stabilizer measurement (arXiv:1804.06995), in which the two ancillas check each other,
   and an encoding circuit with one flag qubit for the preparations.  The flag is returned
   to the program, and a raised flag means that the shot is rejected.
2. *The pair operator.*  We add the logical instruction `x_all`, the Pauli $X$ on both
   logical qubits, with the gadget $X_1X_2$, and the physical $X$ instruction it needs.
   Instruction and gadget are added to the YAML representation of the qodec, its exchange
   format.

`ec.filled` derives the parity checks of the changed gadgets, `ec.audit` verifies the
result, and `GadgetProfile` compares the action computed from each circuit with the
declared one.  The finished qodec is saved for later use.
""")

code(r"""
def with_pair_operator(protocol):
    "Add the logical instruction x_all (X on both logical qubits) and a physical X to a C4 qodec."
    text = protocol.dumps()
    anchors = ("  - mnemonic: cx_all\n", "  - mnemonic: M\n", "      syndrome: syndrome.gadget.yaml\n")
    assert all(text.count(anchor) == 1 for anchor in anchors)
    text = text.replace(anchors[0], '''  - mnemonic: x_all
    description: Pauli X on both logical qubits, the pair creation or removal of a level.
    in: [C4]
    out: [C4]
    action:
    - pauli: X_0 X_1
''' + anchors[0])
    text = text.replace(anchors[1], '''  - mnemonic: X
    description: Pauli X.
    in: [qubit]
    out: [qubit]
    action:
    - pauli: X_0
''' + anchors[1])
    text = text.replace(anchors[2], anchors[2] + "      x_all: x_all.gadget.yaml\n")
    text += '''---
x_all.gadget.yaml:
  implements: C4.isa.yaml#x_all
  circuit:
    instruction_set: stim.isa.yaml
    source: |
      X 1 2
    format: stim
  in:
  - C4: [0, 1, 2, 3]
  out:
  - C4: [0, 1, 2, 3]
'''
    return qodec.Qodec.loads(text)

protocol = with_pair_operator(baseline)
gadgets = protocol.layers[0].gadgets

# Reichardt's stabilizer measurement: eight CNOTs, two ancillas (qubits 4 and 5) that check each other
gadgets["syndrome"].circuit.source = "R 4 5\nH 4\nCX 4 0\nCX 2 5\nCX 0 5\nCX 1 5\nCX 4 2\nCX 4 3\nCX 4 1\nCX 3 5\nH 4\nM 4 5\n"
gadgets["syndrome"] = ec.filled(gadgets["syndrome"])

# encoding circuit with one flag qubit (qubit 4) for |00> and |++>
flagged_preparation = "R 0 1 2 3 4\nH 0\nCX 0 4\nCX 0 1\nCX 0 2\nCX 0 3\nCX 0 4\n"
for name, suffix in {"prepare_z_all": "M 4\n", "prepare_x_all": "H 0 1 2 3\nM 4\n"}.items():
    gadget = gadgets[name]
    gadget.implements.flags = ["reject"]
    gadget.circuit.source = flagged_preparation + suffix
    gadget.readouts = [{"reject": ["circuit.readouts[0]"]}]
    gadgets[name] = ec.filled(gadget)

protocol = ec.filled(protocol)                        # the checks of the new x_all gadget
protocol.name = "C4-pairing"
protocol.description = ("C4, one block per level of the pairing model: bare-css/v1 with self-checking stabilizer "
                        "measurement, flagged preparations and the pair operator x_all.")
report = ec.audit(protocol)
print(report)
assert not report.errors and not report.warnings

pair_gadget = ec.GadgetProfile(protocol.layers[0].gadgets["x_all"])
assert pair_gadget.action.is_equivalent_to(pair_gadget.objective)
print("x_all: the circuit 'X 1 2' acts on the logical operators as", str(pair_gadget.action).replace("mapping:\n", "").replace("\n", ","))
distances = gadget_distances(protocol)
print("gadget distances:", distances)
assert set(distances.values()) == {2}

QODEC_DIR = Path("azure_submission") / "c4_pairing_qodec"
QODEC_DIR.mkdir(parents=True, exist_ok=True)
saved = protocol.save(str(QODEC_DIR), single_file=True)
assert qodec.Qodec.load(saved) == protocol
print(f"saved and reloaded: {saved} ({Path(saved).stat().st_size} bytes)")
""")

md(r"""
**A logical program.**  A logical program is written in Q# like any other, with one
difference: its operations are the logical instructions of the qodec, declared as
intrinsics without a body, and one Q# `Qubit` stands for one block.  The file
`pairing_logical_c4.qs` contains the declarations and a first program for our model, the
Hartree-Fock determinant: every level is prepared empty, the pair operator fills the two
lowest levels, one round of stabilizer measurements follows, and all occupation numbers are
read out.
""" + "\n" + qs_block("programs", QS_C4) + r"""

The program is compiled to QIR with the adaptive target profile, in an interpreter context
of its own, and `run_qir` expands each call into its gadget.  For comparison we use the
same state on eight unencoded qubits (`SampleHF` of `pairing_model.qs`).
""")

code(r"""
from qdk import TargetProfile
from qdk.simulation import run_qir, NoiseConfig, decoders

adaptive = qdk.Context(target_profile=TargetProfile.Adaptive_RI)      # mid-circuit measurement and reset
adaptive.eval(QS_SOURCE)
logical = qdk.Context(target_profile=TargetProfile.Adaptive_RI)       # the logical C4 instructions
logical.eval(Path("pairing_logical_c4.qs").read_text())

encoded_hf = logical.compile(logical.code.EncodedHF, K, N // 2, 1)
physical_hf = adaptive.compile(adaptive.code.SampleHF)
calls = Counter(re.findall(r"call \w+ @(\w+)\(", str(encoded_hf)))
print("logical calls of EncodedHF:", ", ".join(f"{calls[name]} {name}" for name in ("prepare_z_all", "x_all", "syndrome", "measure_z_all")))

def physical_operations(source):
    "Number of physical operations of a gadget circuit (a two-qubit gate counts once)."
    return sum(len(targets) // 2 if name in ("CX", "CZ") else len(targets)
               for name, *targets in (line.split() for line in source.strip().splitlines()))

n_ops = sum(calls[name] * physical_operations(gadget.circuit.source) for name, gadget in protocol.layers[0].gadgets.items())
n_ops_unencoded = len(re.findall(r"call void @__quantum__qis__\w+\(", str(physical_hf)))
print(f"physical operations: {n_ops} in the encoded program (four data qubits per level plus one or two ancillas per gadget), "
      f"{n_ops_unencoded} in the unencoded one")

ONE = qsharp.Result.One
HF_BITS = [1] * N + [0] * (2 * K - N)
shots = 200
noiseless = run_qir(str(encoded_hf), qodec=protocol, shots=shots, seed=1, type="stabilizer")
assert len(noiseless) == shots and all([int(r == ONE) for r in occ] == HF_BITS and ONE not in flags for flags, occ in noiseless)
print(f"without noise: {shots} of {shots} shots return the Hartree-Fock determinant", "".join(map(str, HF_BITS)), "and no flag")
""")

md(r"""
**Noise.**  We now add circuit noise of strength $p$: a depolarizing error after every H, CX
and X gate, and a bit flip after every reset.  The same model is applied to the unencoded
program.  Four ways of reading the result are compared:

* *unencoded*: the fraction of shots that do not return the determinant;
* *unencoded, symmetry filter*: only shots with $N=4$ and seniority zero are kept, the
  post-selection we already used in section 6;
* *encoded, error detection*: the frame decoder of `qdk.simulation.decoders` infers no
  faults, so a shot in which any parity check fires is inconsistent and is discarded, as is
  a shot with a raised preparation flag;
* *encoded, default decoder*: the built-in decoder applies a minimum-weight correction for
  every syndrome.
""")

code(r"""
def noise_model(p):
    noise = NoiseConfig()
    for gate in (noise.h, noise.cx, noise.x):
        gate.set_depolarizing(p)
    noise.mresetz.x = p                                # a bit flip after reset (and after measurement, where it is harmless)
    return noise

def as_bits(results):
    return [int(r == ONE) for r in results]

def encoded_run(p, decoder, shots, seed):
    "Accepted shots of the encoded program: no failed decoding and no raised preparation flag."
    runs = run_qir(str(encoded_hf), qodec=protocol, shots=shots, seed=seed, noise=noise_model(p), type="stabilizer",
                   decoder=decoder, on_shot_failure="discard")
    return [as_bits(occ) for flags, occ in runs if ONE not in flags]

noise_strengths, shots = [1e-3, 3e-3, 1e-2, 3e-2], 10000
sweep, t0 = [], time.time()
for p in noise_strengths:
    unencoded = [as_bits(shot) for shot in run_qir(str(physical_hf), shots=shots, seed=11, noise=noise_model(p), type="stabilizer")]
    filtered = [bits for bits in unencoded if seniority_zero(bits)]
    detected = encoded_run(p, decoders.prepare_frame_decoder, shots, 11)
    corrected = encoded_run(p, None, shots, 11)
    wrong = lambda runs: sum(bits != HF_BITS for bits in runs)
    sweep.append({"p": p, "unencoded": (wrong(unencoded), shots), "symmetry filter": (wrong(filtered), len(filtered)),
                  "detection": (wrong(detected), len(detected)), "default decoder": (wrong(corrected), len(corrected)),
                  "detection + symmetry filter": (wrong([b for b in detected if seniority_zero(b)]), sum(map(seniority_zero, detected)))})

columns = ["unencoded", "symmetry filter", "detection", "detection + symmetry filter", "default decoder"]
print(f"{shots} shots per point ({time.time() - t0:.0f} s); entries: wrong determinants / accepted shots\n")
print(f"{'p':>6}   " + "".join(f"{c:>30s}" for c in columns))
for row in sweep:
    print(f"{row['p']:6.0e}   " + "".join(f"{f'{row[c][0]} / {row[c][1]}':>30s}" for c in columns))
print("\nfraction of shots kept:")
for row in sweep:
    print(f"{row['p']:6.0e}   " + "".join(f"{row[c][1] / shots:>30.3f}" for c in columns))

fig, axes = plt.subplots(1, 2, figsize=(9.6, 3.9))
P = np.array(noise_strengths)
for c, style in zip(columns, ["k^-", "C2D-", "C0o-", "C0o:", "C3s-"]):
    wrong, kept = np.array([row[c][0] for row in sweep]), np.array([row[c][1] for row in sweep])
    rate = np.where(wrong > 0, wrong, 1) / kept                  # no event observed: the bound 1 / accepted shots
    seen = wrong > 0
    axes[0].loglog(P, rate, style, lw=1, ms=5, mfc="none", label=c)
    axes[0].loglog(P[seen], rate[seen], style[:-1], ms=5)        # filled symbols where events were observed
    axes[1].semilogx(P, kept / shots, style, lw=1, ms=5, label=c)
axes[0].loglog(P, P, "--", color="gray", lw=0.8)
axes[0].text(P[0] * 1.15, P[0] * 1.5, "$p$", color="gray", fontsize=9)
axes[0].set_xlabel("physical error rate $p$"); axes[0].set_ylabel("probability of a wrong determinant")
axes[0].set_title("Hartree-Fock determinant: error among accepted shots", fontsize=10)
axes[0].grid(alpha=0.3, which="both")
axes[1].set_xlabel("physical error rate $p$"); axes[1].set_ylabel("fraction of shots kept")
axes[1].set_title("Cost of the post-selection", fontsize=10); axes[1].grid(alpha=0.3, which="both")
axes[1].legend(fontsize=8, loc="lower left")
plt.tight_layout(); plt.show()
print("Open symbols: no wrong determinant observed, the point is the bound 1 / (accepted shots).")
""")

md(r"""
What this first experiment shows:

* *Detection works as a distance-two code should.*  Among the accepted shots the error of
  the encoded determinant is well below the unencoded one, by an order of magnitude or more
  up to $p=10^{-2}$, at the price of discarding the shots in which a check fired.  The
  encoded circuit has 124 physical operations against 20, and the discarded fraction grows
  accordingly.
* *A distance-two code must not be asked to correct.*  With the default decoder a detected
  fault is answered by a guess, and the result is worse than without encoding.
* *For this state the symmetries of the model are the stronger filter.*  The determinant is
  a computational-basis state, and particle number together with seniority detects every
  pattern of fewer than four bit flips at no cost in qubits.  The encoding becomes
  necessary where the symmetry filter is blind: for phase errors, which do not change the
  determinant but corrupt the superpositions created by the ansatz, the refinement and the
  controlled evolution.  The two filters combine: in this run every wrong determinant that
  passed the code was removed by the symmetry filter.

**What is missing for the complete pipeline.**  The logical instruction set of this qodec
is Clifford: preparations, measurements, the pair operator and a block-wise CNOT.  Our
circuits require H, S and CNOT on individual logical qubits and, above all, arbitrary-angle
rotations (section 6).  The `qodec` data model can declare a rotation as an instruction;
what a baseline protocol does not provide is a fault-tolerant gadget for it, be it
magic-state injection or, for a distance-two code, a physical rotation about a logical
Pauli operator, which preserves the code space.  In this encoding the Pauli strings of the
pair hopping and of the pair ansatz have physical weight four to six, against four without
encoding, because $X_1X_2$ and $Z_1Z_2$ act on whole levels.  This is the next step, and a
question for the QDK team.
""")

code(r"""
provided = list(protocol.layers[0].instruction_set.instructions)
required = sorted(isa_counts(TRACES["pair ansatz (four parameters)"]))
print("logical instructions of the C4 qodec     :", ", ".join(provided))
print("instructions required by the pair ansatz :", ", ".join(required))
print("action classes of the qodec data model   :", ", ".join(qodec.actions.__all__))
""")

# ---------------------------------------------------------------------------
md(r"""
## 9&nbsp; Towards Azure Quantum

A job for Azure Quantum is a QIR program compiled for the target profile of the chosen
target, sent with `qdk.azure.Workspace`.  We prepare three programs, in the order in which
they can be run:

1. the **pair ansatz**, measured in the computational basis: base profile, eight qubits,
   192 CNOT-equivalents.  It is the least demanding of the three and needs no mid-circuit
   measurement;
2. the **Hartree-Fock determinant with one rodeo cycle** of one product-formula step,
   $t=\delta t=0.25$: adaptive profile, because the ancilla is measured in mid-circuit; nine
   qubits and 832 CNOTs.  Longer cycles follow by changing the arguments;
3. the **encoded Hartree-Fock determinant** of section 8: a logical program whose calls are
   the instructions of our C4 qodec.  It can be run by a service that accepts the program
   together with the protocol, or implements the same logical instructions; the saved qodec
   is the specification.

Each file is validated before it is stored: the gate counts of the QIR are compared with
the trace of section 6, and the file itself is executed on the local simulator and compared
with the exact result.  What is stored is what was tested.
""")

code(r"""
from qdk.qre.application import QIRApplication

SUBMISSION_DIR = Path("azure_submission")
SUBMISSION_DIR.mkdir(exist_ok=True)
SUBMISSIONS = {
    "pair-ansatz":        {"program": base.compile(base.code.SampleAnsatz, THETA), "profile": "Base",
                           "file": "pair_ansatz.base.ll"},
    "hf-one-rodeo-cycle": {"program": adaptive.compile(adaptive.code.HFAndFilter, [DT], float(E0), DT, G), "profile": "Adaptive_RI",
                           "file": "hf_one_rodeo_cycle.adaptive_ri.ll"},
    "encoded-hf-c4":      {"program": encoded_hf, "profile": "Adaptive_RI + C4 qodec",
                           "file": "encoded_hf_c4.adaptive_ri.ll"},
}
print(f"{'job':20s} {'target profile':24s} {'qubits':>6} {'results':>7}   {'calls in the QIR':58s} file")
for name, job in SUBMISSIONS.items():
    qir = str(job["program"])
    (SUBMISSION_DIR / job["file"]).write_text(qir)
    job["qubits"], job["results"] = (int(re.search(rf'"required_num_{what}"="(\d+)"', qir).group(1)) for what in ("qubits", "results"))
    job["calls"] = Counter(re.findall(r"call \w+ @(?:__quantum__qis__)?(\w+?)(?:__body|__adj)?\(", qir))
    for runtime_call in [c for c in job["calls"] if c.startswith("__quantum__rt")]:
        del job["calls"][runtime_call]
    summary = ", ".join(f"{n} {c}" for c, n in job["calls"].most_common())
    print(f"{name:20s} {job['profile']:24s} {job['qubits']:6d} {job['results']:7d}   {summary:58s} {SUBMISSION_DIR / job['file']}")
print("(in the encoded program a qubit is a C4 block: four levels, sixteen data qubits)")

# 1. the gate counts of the stored QIR are those of the traces of section 6
c = isa_counts(QIRApplication(str(SUBMISSIONS["pair-ansatz"]["program"])).get_trace())
assert all(c[g] == isa_counts(TRACES["pair ansatz (four parameters)"])[g] for g in ("H", "S", "S_DAG", "CNOT", "RZZ", "PAULI_X"))
assert c["CNOT"] + 2 * c["RZZ"] == 192
c = isa_counts(QIRApplication(str(SUBMISSIONS["hf-one-rodeo-cycle"]["program"])).get_trace())
assert c["CNOT"] == 2 * 416                             # one second-order step = two controlled first-order steps
print(f"\ngate counts: pair ansatz 192 CNOT-equivalents, one rodeo cycle {c['CNOT']} CNOT and {c['RZ']} RZ")

# 2. the stored files, executed on the local simulator
shots = 4000
samples = run_qir((SUBMISSION_DIR / "pair_ansatz.base.ll").read_text(), shots=shots, seed=5, type="cpu")
p_hf_sampled = sum(as_bits(shot) == HF_BITS for shot in samples) / shots
p_hf_exact = abs(psi_ansatz[states.index(int("".join(map(str, HF_BITS)), 2))]) ** 2
in_sector = sum(seniority_zero(as_bits(shot)) for shot in samples) / shots
print(f"pair_ansatz.base.ll, {shots} shots: weight of the Hartree-Fock determinant {p_hf_sampled:.3f} "
      f"(ansatz {p_hf_exact:.3f}), seniority-zero fraction {in_sector:.3f}")
assert abs(p_hf_sampled - p_hf_exact) < 4 * np.sqrt(p_hf_exact * (1 - p_hf_exact) / shots) and in_sector == 1.0

samples = run_qir((SUBMISSION_DIR / "hf_one_rodeo_cycle.adaptive_ri.ll").read_text(), shots=shots, seed=5, type="cpu")
accepted = sum(shot[0] == qsharp.Result.Zero for shot in samples) / shots
_, A_one = pl.rodeo_track_U(hf.astype(complex), Ufun, [DT], E0, GS)
print(f"hf_one_rodeo_cycle.adaptive_ri.ll, {shots} shots: acceptance {accepted:.3f} (exact {A_one[-1]:.3f})")
assert abs(accepted - A_one[-1]) < 4 * np.sqrt(A_one[-1] * (1 - A_one[-1]) / shots)

samples = run_qir((SUBMISSION_DIR / "encoded_hf_c4.adaptive_ri.ll").read_text(), qodec=qodec.Qodec.load(saved), shots=200, seed=5, type="stabilizer")
assert all(as_bits(occ) == HF_BITS for _, occ in samples)
print(f"encoded_hf_c4.adaptive_ri.ll with the saved qodec, 200 shots: all return the Hartree-Fock determinant")
""")

md(r"""
**Submission.**  The cell below connects to an Azure Quantum workspace and lists its
targets; with `SUBMIT = True` it sends one of the prepared programs.  It reads the
workspace from the environment and does nothing when no workspace is configured, which is
the state in which this notebook was built: **no job has been submitted from it.**  Before
the first submission one has to choose a target whose QIR profile matches the program (the
base profile for the pair ansatz, an adaptive profile for the rodeo cycle), and check the
price of the job, which depends on the provider and on the number of shots and gates.
Authentication is that of the Azure SDK (`az login`, or a connection string passed to
`Workspace.from_connection_string`).
""")

code(r"""
RESOURCE_ID = os.environ.get("AZURE_QUANTUM_RESOURCE_ID", "")      # /subscriptions/.../Workspaces/<name>, from the Azure portal
TARGET_NAME = os.environ.get("AZURE_QUANTUM_TARGET", "")           # one of the target names listed below
JOB, SHOTS = "pair-ansatz", 1000                                   # a key of SUBMISSIONS
SUBMIT = False                                                     # set to True to send the job; it may be billed

if not RESOURCE_ID:
    print("No workspace configured (AZURE_QUANTUM_RESOURCE_ID is not set): nothing was sent.")
    print(f"Prepared in {SUBMISSION_DIR}/:", ", ".join(job["file"] for job in SUBMISSIONS.values()), "and", Path(saved).relative_to(SUBMISSION_DIR))
else:
    from qdk.azure import Workspace
    workspace = Workspace(resource_id=RESOURCE_ID)
    print("targets of the workspace:")
    for target in workspace.get_targets():
        print(f"   {target.name:36s} {getattr(target, 'current_availability', '')}")
    if SUBMIT and TARGET_NAME:
        job = SUBMISSIONS[JOB]
        azure_job = workspace.get_targets(TARGET_NAME).submit(job["program"], f"pairing-{JOB}", shots=SHOTS)
        print(f"submitted {JOB} ({job['profile']} profile, {job['qubits']} qubits) to {TARGET_NAME}: job id {azure_job.id}")
        # azure_job.wait_until_completed(); results = azure_job.get_results()
    else:
        print("SUBMIT is False or AZURE_QUANTUM_TARGET is not set: nothing was sent.")
""")

# ---------------------------------------------------------------------------
md(r"""
## 10&nbsp; Summary

**What was checked** (QDK against `pairinglib` and the paper, $N=4$, $k=4$, $g=1$):

| stage | quantity | QDK | reference |
|---|---|---|---|
| Hamiltonian blocks | unitaries of $e^{-i\tau h_{pq}}$, $e^{-i\tau D}$, Trotter step, controlled evolution | agree to the seven digits of `dump_operation` | `pairinglib` |
| pair ansatz | energy, infidelity | $0.636987$, $1.8\times10^{-4}$ | same |
| refinement $2\to4$ | overlap at $T=16$ (43 steps) and $T=30$ (80 steps) | $0.9922$, $0.9977$ | same |
| rodeo cycles | infidelity after each accepted cycle; acceptance from shots | agree to all digits; within the binomial error | `pairinglib` |
| compiled QIR | CNOT-equivalents: ansatz, step, controlled step, coarse term, refinement | $192$, $296$, $416$, $14$, $26\,660$ and $49\,600$ | the counts of the paper |
| QDK/Chemistry | complete-active-space energy; paired block of the qubit operator | $0.6355484736$; identical | exact diagonalization |
| ISA traces of `qdk.qre` | CNOT-equivalents and rotation counts, gate by gate | the same six numbers; rotations as in `logical_counts` | the counts of the paper |
| C4 qodec | audit; gadget distances; encoded Hartree-Fock determinant without noise | no errors or warnings; all equal to 2; every shot correct | the determinant |
| files for Azure Quantum | gate counts of the stored QIR; the files run on the local simulator | $192$ and $832$; within the binomial error | traces of section 6; `pairinglib` |

**What the QDK added** to what the paper has: compiled QIR for a target profile, logical
counts and physical resource estimates for two hardware models, resolved into instruction
sets (the gate content of the traces, the T states per rotation, the code distances and the
share of the factories), native-gate compilation and sampling on the neutral-atom device
model, a first noisy run of the filter, an error-detecting protocol for the reference state
with one C4 block per level, and three validated QIR programs ready for Azure Quantum.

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
   ($10^{4}$ for the refinement), and in the estimates of section 6 every T state is spent
   on their synthesis, 15 to 17 per rotation.  What is the recommended treatment on the
   logical level for the neutral-atom architecture?
5. *Noise.*  Which noise model of the QDK is closest to the Magne machine, so that the
   acceptance statistics above can be turned into a prediction?
6. *Rotations in a qodec.*  The baseline protocols are Clifford.  How should a rotation
   about a logical Pauli operator be added to a qodec (instruction, gadget, audit and
   decoding), and which codes and logical instructions will a logical-qubit service accept:
   a qodec supplied by the user, or a fixed logical instruction set?

**Next steps on our side:** the larger pairing case (four pairs on eight levels, sixteen
qubits), the Hubbard chain (QDK/Chemistry has Hubbard builders), the energy scan and the
calibration of the refinement controls as a device-level protocol, the comparison with
the phase-estimation tools of QDK/Chemistry at matched cost, the encoded pair ansatz
(rotations about logical Pauli operators of the C4 blocks), and a first job on Azure Quantum
with the files of section 9.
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
    for anchor in ["0.635548", "0.636987", "0.992215", "0.997721", "49600", "26660", "0.6355484736",
                   "12348", "39264", "audit: ok", "nothing was sent"]:
        assert anchor in text, f"anchor {anchor} missing from the outputs"
    assert figures == 6, f"expected 6 figures, found {figures}"
    print(f"executed and checked: no errors, {figures} figures, anchors present")


if __name__ == "__main__":
    build()
    if "--execute" in sys.argv:
        execute_and_check()
