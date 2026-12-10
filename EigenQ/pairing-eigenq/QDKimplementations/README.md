# QDKimplementations

The simplest pairing case of paper I (four particles on four doubly degenerate
levels, eight qubits) implemented with the Microsoft Quantum Development Kit,
prepared for the workshop *QDK: Tools & Applications* (QuNorth and Microsoft,
9 December 2026).

| file | content |
|---|---|
| `PairingQDK.ipynb` | the executed notebook: Q# blocks checked against `pairinglib`, simulation, QIR gate counts, resource estimates and their instruction-set (ISA) analysis, neutral-atom device model, noise, QDK/Chemistry, quantum error correction with `qdk.ec`/`qodec`, preparation of the Azure Quantum jobs |
| `pairing_model.qs` | the Q# source (Hamiltonian blocks, pair ansatz, refinement, rodeo cycle); loaded by the notebook, opens in VS Code with the QDK extension |
| `pairing_logical_c4.qs` | logical Q# program on blocks of the [[4,2,2]] code C4 (one block per level): the encoded Hartree-Fock determinant |
| `build_notebook_qdk.py` | builds the notebook with nbformat; `--execute` runs and checks it (no errors, 6 figures, anchors) |
| `azure_submission/` | written by the notebook: the validated QIR programs (`pair_ansatz.base.ll`, `hf_one_rodeo_cycle.adaptive_ri.ll`, `encoded_hf_c4.adaptive_ri.ll`) and the C4 qodec (`c4_pairing_qodec/qodec.yaml`) |
| `qdk_pairing_workshop.tex` / `.pdf` | beamer slides (28 frames since 10 December 2026: the 17 frames of the workshop plus the three gate counts and how to obtain them, the instruction-set (ISA) view of `qdk.qre`, our counting against the estimator's, three frames on the Pareto fronts, three on error correction with `qdk.ec`/`qodec`, and a recipe for Azure Quantum); needs `pgfplots`; `figs/` holds their figures |
| `qdk_pairing_workshop_v1_backup.tex` | the 17-frame deck as shown on 9 December 2026 |

Run:

    pip install "qdk[ec,azure]" qdk-chemistry pandas nbformat nbconvert ipykernel
    pip install -e ..                      # pairinglib (or let the notebook find ../src)
    python build_notebook_qdk.py --execute # about six minutes

Developed with `qdk` 1.34.0, `qodec` 0.2.2 and `qdk-chemistry` 2.3.0 (Python 3.13; the
`ec` extra needs Python 3.11 or later).  As everywhere in this repository the notebook is
a build artifact: change the builder or the `.qs` files, not the `.ipynb`.  The figures in
`figs/qdk_*.png` are the six figures of the notebook; `figs/paper_rodeo_convergence.png`
is a copy of `paper/figs/fig8.png`.

Submission to Azure Quantum: the notebook submits nothing.  Its last code cell connects to
a workspace only if `AZURE_QUANTUM_RESOURCE_ID` is set, lists the targets, and sends the
program chosen by `JOB` to `AZURE_QUANTUM_TARGET` only when `SUBMIT = True` is set in the
cell.  That branch has not been run (no workspace was available when the notebook was
built).
