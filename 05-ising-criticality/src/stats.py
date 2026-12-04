"""Error analysis for correlated Monte Carlo series: integrated autocorrelation time, blocking, jackknife."""

from __future__ import annotations

import math
from collections.abc import Callable

import numpy as np


def autocorrelation(x: np.ndarray) -> np.ndarray:
    """Normalized autocorrelation function rho(t) by FFT (zero padded, so no wrap-around)."""
    x = np.asarray(x, float) - np.mean(x)
    n = len(x)
    f = np.fft.rfft(x, 2 * n)
    acf = np.fft.irfft(f * np.conj(f))[:n]
    return acf / acf[0] if acf[0] > 0 else np.zeros(n)


def tau_int(x: np.ndarray, c: float = 6.0) -> tuple[float, int]:
    """tau_int = 1/2 + sum_{t=1}^{W} rho(t) with Sokal's automatic window W = min{W : W >= c tau_int(W)}.
    Returns (tau, W). Statistical error of tau is about tau sqrt(2(2W+1)/n)."""
    rho = autocorrelation(x)
    tau = 0.5
    for w in range(1, len(rho)):
        tau += rho[w]
        if w >= c * tau:
            return float(tau), w
    return float(tau), len(rho) - 1


def blocks(x: np.ndarray, n_blocks: int) -> np.ndarray:
    """Block means; the tail that does not fill a block is dropped."""
    x = np.asarray(x)
    b = len(x) // n_blocks
    return x[: b * n_blocks].reshape(n_blocks, b, *x.shape[1:]).mean(axis=1)


def blocking_curve(x: np.ndarray, min_blocks: int = 16) -> list[tuple[int, float]]:
    """Naive standard error of the mean of block averages for block sizes 1, 2, 4, ...: it rises and plateaus
    once blocks are longer than the autocorrelation time (Flyvbjerg-Petersen)."""
    out = []
    b = 1
    while len(x) // b >= min_blocks:
        m = blocks(x, len(x) // b)
        out.append((b, float(m.std(ddof=1) / math.sqrt(len(m)))))
        b *= 2
    return out


def jackknife(block_means: dict[str, np.ndarray], f: Callable[[dict[str, float]], float]) -> tuple[float, float]:
    """Jackknife estimate and error of a nonlinear function f of means, from block means (one row per block)."""
    keys = list(block_means)
    nb = len(block_means[keys[0]])
    tot = {k: block_means[k].sum() for k in keys}
    full = f({k: tot[k] / nb for k in keys})
    loo = np.array([f({k: (tot[k] - block_means[k][i]) / (nb - 1) for k in keys}) for i in range(nb)])
    bias_corrected = nb * full - (nb - 1) * loo.mean()
    err = math.sqrt((nb - 1) / nb * np.sum((loo - loo.mean()) ** 2))
    return float(bias_corrected), float(err)


def weighted_linear_fit(x: np.ndarray, y: np.ndarray, sy: np.ndarray) -> dict:
    """y = a + b x with weights 1/sy^2. Returns a, b, their errors, chi^2/dof."""
    w = 1 / np.asarray(sy) ** 2
    A = np.vstack([np.ones_like(x), x]).T
    cov = np.linalg.inv(A.T @ (A * w[:, None]))
    p = cov @ (A.T @ (w * y))
    r = y - A @ p
    dof = max(len(x) - 2, 1)
    return {"a": float(p[0]), "b": float(p[1]), "sa": float(math.sqrt(cov[0, 0])), "sb": float(math.sqrt(cov[1, 1])),
            "chi2_dof": float(np.sum(w * r**2) / dof), "dof": dof}


def bootstrap_fit(x: np.ndarray, y: np.ndarray, sy: np.ndarray, fit: Callable, n: int, rng: np.random.Generator) -> np.ndarray:
    """Parametric bootstrap: refit with y + sy * N(0, 1). Returns the array of fitted parameter vectors."""
    return np.array([fit(x, y + sy * rng.standard_normal(len(y))) for _ in range(n)])
