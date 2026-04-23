from __future__ import annotations

import os
from pathlib import Path


def main() -> None:
    workspace_root = Path(__file__).resolve().parent
    os.environ.setdefault("XDG_CACHE_HOME", str(workspace_root / ".cache"))
    os.environ.setdefault("MPLCONFIGDIR", str(workspace_root / ".matplotlib-cache"))
    os.environ.setdefault("MPLBACKEND", "Agg")

    from src.noisy_teleportation_tomography import average_fidelity, generate_all_outputs

    results_dir = workspace_root / "results"
    results = generate_all_outputs(results_dir=results_dir, shots=8192)

    print("Noisy quantum teleportation tomography completed.")
    print(f"Average fidelity: {average_fidelity(results):.6f}")
    print(f"Results saved in: {results_dir}")


if __name__ == "__main__":
    main()
