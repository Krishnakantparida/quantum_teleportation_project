from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import csv
import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from qiskit import ClassicalRegister, QuantumCircuit, QuantumRegister, transpile
from qiskit.quantum_info import DensityMatrix, state_fidelity
from qiskit_aer import AerSimulator
from qiskit_aer.noise import NoiseModel, ReadoutError, depolarizing_error


STATE_ORDER = ["0", "1", "+", "-", "R", "L"]
STATE_LABELS = {
    "0": r"$|0\rangle$",
    "1": r"$|1\rangle$",
    "+": r"$|+\rangle$",
    "-": r"$|-\rangle$",
    "R": r"$|R\rangle$",
    "L": r"$|L\rangle$",
}
MEASUREMENT_BASES = ("X", "Y", "Z")
PAULI_MATRICES = {
    "I": np.array([[1, 0], [0, 1]], dtype=complex),
    "X": np.array([[0, 1], [1, 0]], dtype=complex),
    "Y": np.array([[0, -1j], [1j, 0]], dtype=complex),
    "Z": np.array([[1, 0], [0, -1]], dtype=complex),
}


@dataclass
class TomographyResult:
    state_key: str
    state_label: str
    bloch_vector: dict[str, float]
    fidelity: float
    counts: dict[str, dict[str, int]]
    density_matrix: np.ndarray
    ideal_density_matrix: np.ndarray


def build_noise_model() -> NoiseModel:
    noise_model = NoiseModel()
    noise_model.add_all_qubit_quantum_error(
        depolarizing_error(0.006, 1),
        ["h", "x", "z", "s", "sdg"],
    )
    noise_model.add_all_qubit_quantum_error(
        depolarizing_error(0.035, 2),
        ["cx"],
    )
    noise_model.add_all_qubit_readout_error(
        ReadoutError([[0.985, 0.015], [0.025, 0.975]])
    )
    return noise_model


def prepare_input_state(qc: QuantumCircuit, qubit: int, state_key: str) -> None:
    if state_key == "0":
        return
    if state_key == "1":
        qc.x(qubit)
        return
    if state_key == "+":
        qc.h(qubit)
        return
    if state_key == "-":
        qc.x(qubit)
        qc.h(qubit)
        return
    if state_key == "R":
        qc.h(qubit)
        qc.s(qubit)
        return
    if state_key == "L":
        qc.h(qubit)
        qc.sdg(qubit)
        return
    raise ValueError(f"Unsupported input state: {state_key}")


def ideal_density_matrix(state_key: str) -> np.ndarray:
    qc = QuantumCircuit(1)
    prepare_input_state(qc, 0, state_key)
    return DensityMatrix.from_instruction(qc).data


def add_measurement_rotation(qc: QuantumCircuit, qubit: int, basis: str) -> None:
    if basis == "Z":
        return
    if basis == "X":
        qc.h(qubit)
        return
    if basis == "Y":
        qc.sdg(qubit)
        qc.h(qubit)
        return
    raise ValueError(f"Unsupported basis: {basis}")


def build_teleportation_tomography_circuit(state_key: str, basis: str) -> QuantumCircuit:
    alice = QuantumRegister(1, "alice")
    charlie = QuantumRegister(1, "charlie")
    bob = QuantumRegister(1, "bob")
    m_alice = ClassicalRegister(1, "m_alice")
    m_charlie = ClassicalRegister(1, "m_charlie")
    m_bob = ClassicalRegister(1, "m_bob")

    qc = QuantumCircuit(alice, charlie, bob, m_alice, m_charlie, m_bob)
    prepare_input_state(qc, alice[0], state_key)
    qc.barrier()

    qc.h(charlie[0])
    qc.cx(charlie[0], bob[0])
    qc.barrier()

    qc.cx(alice[0], charlie[0])
    qc.h(alice[0])
    qc.barrier()

    qc.measure(alice[0], m_alice[0])
    qc.measure(charlie[0], m_charlie[0])

    with qc.if_test((m_charlie[0], 1)):
        qc.x(bob[0])
    with qc.if_test((m_alice[0], 1)):
        qc.z(bob[0])

    qc.barrier()
    add_measurement_rotation(qc, bob[0], basis)
    qc.measure(bob[0], m_bob[0])
    return qc


def counts_for_bob_only(counts: dict[str, int]) -> dict[str, int]:
    bob_counts = {"0": 0, "1": 0}
    for bitstring, count in counts.items():
        bob_bit = bitstring.split()[0]
        bob_counts[bob_bit] += count
    return bob_counts


def expectation_value_from_counts(counts: dict[str, int], shots: int) -> float:
    return (counts.get("0", 0) - counts.get("1", 0)) / shots


def project_to_physical_density_matrix(rho: np.ndarray) -> np.ndarray:
    rho = (rho + rho.conj().T) / 2.0
    eigenvalues, eigenvectors = np.linalg.eigh(rho)
    eigenvalues = np.clip(eigenvalues, 0.0, None)
    if np.isclose(eigenvalues.sum(), 0.0):
        return np.eye(2, dtype=complex) / 2.0
    eigenvalues /= eigenvalues.sum()
    return eigenvectors @ np.diag(eigenvalues) @ eigenvectors.conj().T


def reconstruct_density_matrix(bloch_vector: dict[str, float]) -> np.ndarray:
    rho = 0.5 * (
        PAULI_MATRICES["I"]
        + bloch_vector["X"] * PAULI_MATRICES["X"]
        + bloch_vector["Y"] * PAULI_MATRICES["Y"]
        + bloch_vector["Z"] * PAULI_MATRICES["Z"]
    )
    return project_to_physical_density_matrix(rho)


def run_noisy_tomography_experiment(
    shots: int = 8192,
    seed_simulator: int = 1234,
    seed_transpiler: int = 1234,
) -> list[TomographyResult]:
    backend = AerSimulator(
        noise_model=build_noise_model(),
        seed_simulator=seed_simulator,
    )
    circuits = []
    circuit_keys = []

    for state_key in STATE_ORDER:
        for basis in MEASUREMENT_BASES:
            circuits.append(build_teleportation_tomography_circuit(state_key, basis))
            circuit_keys.append((state_key, basis))

    transpiled_circuits = transpile(
        circuits,
        backend=backend,
        optimization_level=0,
        seed_transpiler=seed_transpiler,
    )
    result = backend.run(transpiled_circuits, shots=shots).result()

    grouped_counts: dict[str, dict[str, dict[str, int]]] = {
        state_key: {} for state_key in STATE_ORDER
    }
    for circuit_index, (state_key, basis) in enumerate(circuit_keys):
        counts = result.get_counts(circuit_index)
        grouped_counts[state_key][basis] = counts_for_bob_only(counts)

    tomography_results = []
    for state_key in STATE_ORDER:
        bloch_vector = {
            basis: expectation_value_from_counts(grouped_counts[state_key][basis], shots)
            for basis in MEASUREMENT_BASES
        }
        rho_reconstructed = reconstruct_density_matrix(bloch_vector)
        rho_ideal = ideal_density_matrix(state_key)
        fidelity = float(
            state_fidelity(DensityMatrix(rho_reconstructed), DensityMatrix(rho_ideal))
        )
        tomography_results.append(
            TomographyResult(
                state_key=state_key,
                state_label=STATE_LABELS[state_key],
                bloch_vector=bloch_vector,
                fidelity=fidelity,
                counts=grouped_counts[state_key],
                density_matrix=rho_reconstructed,
                ideal_density_matrix=rho_ideal,
            )
        )

    return tomography_results


def average_fidelity(results: list[TomographyResult]) -> float:
    return float(np.mean([result.fidelity for result in results]))


def plot_fidelity_histogram(
    results: list[TomographyResult],
    output_path: str | Path,
    classical_limit: float = 2.0 / 3.0,
) -> Path:
    output_path = Path(output_path)
    labels = [result.state_label for result in results]
    fidelities = [result.fidelity for result in results]
    mean_fidelity = average_fidelity(results)

    fig, ax = plt.subplots(figsize=(10, 5.5))
    colors = ["#234e70", "#c05621", "#2f855a", "#b83280", "#805ad5", "#718096"]
    bars = ax.bar(labels, fidelities, color=colors, edgecolor="black", linewidth=1.0)

    for bar, fidelity in zip(bars, fidelities):
        ax.text(
            bar.get_x() + bar.get_width() / 2.0,
            fidelity + 0.01,
            f"{fidelity:.4f}",
            ha="center",
            va="bottom",
            fontsize=10,
        )

    ax.axhline(
        classical_limit,
        color="black",
        linestyle="--",
        linewidth=1.5,
        label="Classical limit (2/3)",
    )
    ax.axhline(
        mean_fidelity,
        color="#6b46c1",
        linestyle="-.",
        linewidth=1.5,
        label=f"Average fidelity = {mean_fidelity:.4f}",
    )

    ax.set_ylim(0.0, 1.05)
    ax.set_ylabel("State fidelity")
    ax.set_xlabel("Teleported input state")
    ax.set_title("Noisy Quantum Teleportation Fidelities from State Tomography")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(frameon=False, loc="lower right")
    fig.tight_layout()
    fig.savefig(output_path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return output_path


def plot_density_matrix_panels(
    results: list[TomographyResult],
    output_path: str | Path,
) -> Path:
    output_path = Path(output_path)
    fig, axes = plt.subplots(
        nrows=len(results),
        ncols=2,
        figsize=(7.5, 2.5 * len(results)),
        constrained_layout=True,
    )
    if len(results) == 1:
        axes = np.array([axes])

    for row_index, result in enumerate(results):
        for col_index, (matrix, part_name) in enumerate(
            (
                (np.real(result.density_matrix), "Real"),
                (np.imag(result.density_matrix), "Imag"),
            )
        ):
            ax = axes[row_index, col_index]
            image = ax.imshow(matrix, vmin=-1.0, vmax=1.0, cmap="coolwarm")
            ax.set_xticks([0, 1], [r"$|0\rangle$", r"$|1\rangle$"])
            ax.set_yticks([0, 1], [r"$|0\rangle$", r"$|1\rangle$"])
            ax.set_title(f"{result.state_label} reconstructed {part_name.lower()} part")
            for i in range(2):
                for j in range(2):
                    ax.text(j, i, f"{matrix[i, j]:.3f}", ha="center", va="center", fontsize=9)

    fig.colorbar(image, ax=axes.ravel().tolist(), shrink=0.92, label="Matrix element")
    fig.savefig(output_path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return output_path


def save_fidelities_csv(results: list[TomographyResult], output_path: str | Path) -> Path:
    output_path = Path(output_path)
    with output_path.open("w", newline="") as csv_file:
        writer = csv.writer(csv_file)
        writer.writerow(["state_key", "state_label", "fidelity", "bloch_x", "bloch_y", "bloch_z"])
        for result in results:
            writer.writerow(
                [
                    result.state_key,
                    result.state_label,
                    f"{result.fidelity:.8f}",
                    f"{result.bloch_vector['X']:.8f}",
                    f"{result.bloch_vector['Y']:.8f}",
                    f"{result.bloch_vector['Z']:.8f}",
                ]
            )
    return output_path


def save_tomography_json(results: list[TomographyResult], output_path: str | Path) -> Path:
    output_path = Path(output_path)
    serializable = []
    for result in results:
        serializable.append(
            {
                "state_key": result.state_key,
                "state_label": result.state_label,
                "fidelity": result.fidelity,
                "bloch_vector": result.bloch_vector,
                "counts": result.counts,
                "density_matrix_real": np.real(result.density_matrix).tolist(),
                "density_matrix_imag": np.imag(result.density_matrix).tolist(),
            }
        )
    output_path.write_text(json.dumps(serializable, indent=2))
    return output_path


def generate_all_outputs(
    results_dir: str | Path,
    shots: int = 8192,
    seed_simulator: int = 1234,
    seed_transpiler: int = 1234,
) -> list[TomographyResult]:
    results_dir = Path(results_dir)
    results_dir.mkdir(parents=True, exist_ok=True)

    results = run_noisy_tomography_experiment(
        shots=shots,
        seed_simulator=seed_simulator,
        seed_transpiler=seed_transpiler,
    )
    save_fidelities_csv(results, results_dir / "noisy_teleportation_fidelities.csv")
    save_tomography_json(results, results_dir / "noisy_teleportation_tomography.json")
    plot_fidelity_histogram(results, results_dir / "noisy_teleportation_fidelity_histogram.png")
    plot_density_matrix_panels(results, results_dir / "noisy_teleportation_density_matrices.png")
    return results
