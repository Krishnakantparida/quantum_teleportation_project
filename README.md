# Quantum Teleportation Project

This project studies quantum teleportation with Qiskit using `qiskit-aer` and two complementary simulation settings:

- an ideal teleportation experiment
- a noisy teleportation experiment in a separate workspace

Both experiments teleport six input states written in computational-basis convention:

- `|0>`
- `|1>`
- `|+> = (|0> + |1>)/sqrt(2)`
- `|-> = (|0> - |1>)/sqrt(2)`
- `|R> = (|0> + i|1>)/sqrt(2)`
- `|L> = (|0> - i|1>)/sqrt(2)`

The project then performs single-qubit state tomography on Bob's output qubit, reconstructs the teleported density matrix, computes state fidelities, and saves histogram-style plots inspired by `qtumteleportationNature2012.pdf`. Following the project convention, the analysis is reported in the computational basis rather than with `H` and `V` polarization labels.

## Experiment gist

Quantum teleportation transfers an unknown qubit state from Alice to Bob by consuming shared entanglement and two bits of classical communication.

In this project:

1. Alice prepares one of the six test states.
2. Charlie and Bob share a Bell pair.
3. Alice performs the Bell-basis part of the teleportation circuit and measures her qubits.
4. Bob applies conditional Pauli corrections.
5. Bob's output qubit is measured in the `X`, `Y`, and `Z` bases.
6. Those Pauli-basis expectation values are used to reconstruct a physical one-qubit density matrix.
7. The reconstructed state is compared with the ideal target state to obtain the fidelity.

## Project structure

- `quantum_teleportation.ipynb`
  Ideal teleportation notebook with executed outputs.
- `src/teleportation_tomography.py`
  Shared code for the ideal teleportation circuit, tomography, reconstruction, fidelity calculation, and plotting.
- `results/`
  Ideal-simulation CSV, JSON, and figures.
- `noisy_quantum_teleportation_workspace/`
  Self-contained noisy teleportation workspace with its own notebook, source code, README, and results.

## Main outputs

Ideal workspace:

- `results/teleportation_fidelity_histogram.png`
- `results/teleportation_density_matrices.png`
- `results/teleportation_fidelities.csv`
- `results/teleportation_tomography.json`

Noisy workspace:

- `noisy_quantum_teleportation_workspace/results/noisy_teleportation_fidelity_histogram.png`
- `noisy_quantum_teleportation_workspace/results/noisy_teleportation_density_matrices.png`
- `noisy_quantum_teleportation_workspace/results/noisy_teleportation_fidelities.csv`
- `noisy_quantum_teleportation_workspace/results/noisy_teleportation_tomography.json`

## Representative results

Ideal Aer simulation:

- average fidelity `0.99980130`

Noisy Aer simulation:

- average fidelity `0.912089`

The noisy model includes:

- single-qubit depolarizing noise
- two-qubit depolarizing noise on `cx`
- asymmetric readout error

This gives a more realistic histogram with fidelities still above the classical benchmark of `2/3`.

## Running the code

The project uses the local virtual environment `.qmenv`.

Run the ideal experiment:

```bash
./.qmenv/bin/python run_teleportation_experiment.py
```

Run the noisy experiment:

```bash
./.qmenv/bin/python noisy_quantum_teleportation_workspace/run_noisy_teleportation_experiment.py
```

Re-execute the ideal notebook:

```bash
XDG_CACHE_HOME=.cache MPLCONFIGDIR=.matplotlib-cache MPLBACKEND=Agg ./.qmenv/bin/jupyter nbconvert --to notebook --execute --inplace quantum_teleportation.ipynb
```

Re-execute the noisy notebook:

```bash
cd noisy_quantum_teleportation_workspace
XDG_CACHE_HOME=.cache MPLCONFIGDIR=.matplotlib-cache MPLBACKEND=Agg ../.qmenv/bin/jupyter nbconvert --to notebook --execute --inplace noisy_quantum_teleportation.ipynb
```
