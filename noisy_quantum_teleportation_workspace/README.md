# Noisy Quantum Teleportation Workspace

This workspace contains a noisy quantum teleportation experiment implemented with Qiskit and simulated with `qiskit-aer` from the parent `.qmenv` environment.

It performs:

- quantum teleportation of `|0>`, `|1>`, `|+>`, `|->`, `|R>`, and `|L>`
- single-qubit state tomography on Bob's output qubit
- fidelity estimation from reconstructed density matrices
- histogram and density-matrix plotting

## Local run

From the repository root:

```bash
./.qmenv/bin/python noisy_quantum_teleportation_workspace/run_noisy_teleportation_experiment.py
```

To re-execute the notebook:

```bash
XDG_CACHE_HOME=.cache MPLCONFIGDIR=.matplotlib-cache MPLBACKEND=Agg ../.qmenv/bin/jupyter nbconvert --to notebook --execute --inplace noisy_quantum_teleportation.ipynb
```

## Files

- `noisy_quantum_teleportation.ipynb`: executed notebook
- `src/noisy_teleportation_tomography.py`: noisy teleportation and tomography code
- `results/`: generated CSV, JSON, and figures
