"""Hermiticity and unitarity of the project's propagators. Unlike check_independent.py this
script deliberately imports the operators under test from src/: it tests the implementation, not the physics."""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path("src").resolve()))
from crank_nicolson import CrankNicolson, hamiltonian  # noqa: E402
from split_operator import SplitOperator  # noqa: E402
from wavepacket import double_barrier, make_grid  # noqa: E402


def run():
    x, _, dx = make_grid(1024, 102.4)
    v = double_barrier(x, 2.0, 0.8, 6.0)
    h = hamiltonian(len(x), dx, v).toarray()
    herm = float(np.abs(h - h.conj().T).max())
    rng = np.random.default_rng(3)
    a, b = (rng.normal(size=(2, len(x))) + 1j * rng.normal(size=(2, len(x))))
    out = [{"name": "cn_hamiltonian_hermitian", "category": "hermiticity", "metric": "max |H - H^dagger| (FD Hamiltonian, double barrier)",
            "measured": herm, "threshold": 1e-14, "passed": bool(herm < 1e-14)}]
    for name, prop in (("split", SplitOperator(x, v, 0.01)), ("cn", CrankNicolson(x, v, 0.01))):
        ua, ub = prop.step(a.copy()), prop.step(b.copy())
        err = abs(np.vdot(ua, ub) - np.vdot(a, b)) / (np.linalg.norm(a) * np.linalg.norm(b))
        out.append({"name": f"{name}_step_unitary", "category": "hermiticity",
                    "metric": "|<Ua|Ub> - <a|b>| / (|a||b|), random complex states, real V",
                    "measured": float(err), "threshold": 1e-12, "passed": bool(err < 1e-12)})
    return out


if __name__ == "__main__":
    import json

    print(json.dumps(run(), indent=1))
