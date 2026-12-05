"""Thin wrapper (bands, open-chain spectra, winding number) so the tests can poke the model with any parameters.
The experiments use the same functions."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ssh import bands, open_hamiltonian, winding_phase  # noqa: E402


def bloch_energies(k: np.ndarray, v: float, w: float) -> np.ndarray:
    return bands(np.asarray(k, float), float(v), float(w))


def winding_number(v: float, w: float) -> int:
    return int(round(winding_phase(float(v), float(w))))


def open_chain_energies(n_cells: int, v: float, w: float) -> np.ndarray:
    return np.linalg.eigvalsh(open_hamiltonian(int(n_cells), float(v), float(w)))
