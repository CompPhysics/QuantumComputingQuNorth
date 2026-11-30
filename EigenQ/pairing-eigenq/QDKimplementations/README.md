# QDKimplementations

The simplest pairing case of paper I (four particles on four doubly degenerate
levels, eight qubits) implemented with the Microsoft Quantum Development Kit,
prepared for the workshop *QDK: Tools & Applications* (QuNorth and Microsoft,
9 December 2026).

| file | content |
|---|---|
| `PairingQDK.ipynb` | the executed notebook: Q# blocks checked against `pairinglib`, simulation, QIR gate counts, resource estimates, neutral-atom device model, noise, QDK/Chemistry |
| `pairing_model.qs` | the Q# source (Hamiltonian blocks, pair ansatz, refinement, rodeo cycle); loaded by the notebook, opens in VS Code with the QDK extension |
| `build_notebook_qdk.py` | builds the notebook with nbformat; `--execute` runs and checks it (no errors, 4 figures, anchors) |
| `qdk_pairing_workshop.tex` / `.pdf` | beamer slides (17 frames); `figs/` holds their figures |

Run:

    pip install qdk qdk-chemistry pandas nbformat nbconvert ipykernel
    pip install -e ..                      # pairinglib (or let the notebook find ../src)
    python build_notebook_qdk.py --execute # about three minutes

Developed with `qdk` 1.34.0 and `qdk-chemistry` 2.3.0 (Python 3.13).  As
everywhere in this repository the notebook is a build artifact: change the
builder or `pairing_model.qs`, not the `.ipynb`.  The figures in `figs/qdk_*.png`
are the four figures of the notebook; `figs/paper_rodeo_convergence.png` is a copy of
`paper/figs/fig8.png`.
