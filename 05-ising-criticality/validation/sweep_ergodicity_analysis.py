"""Usage: python validation/sweep_ergodicity_analysis.py L   (L = 3 takes seconds, L = 4 about 1.5 minutes)

Closed communicating classes of the checkerboard Metropolis sweep (h = 0, 0 < T < inf) by exact graph analysis.
This analyses the FIXED-ORDER (checkerboard) sweep of the project's first version, kept here as the record of why the
production sampler chooses sites at random. A move with dE <= 0 is always made; a move with dE > 0 may or may not be made. Successors of each state in one
sweep are enumerated by branching only on the optional moves; closed classes = SCCs with no outgoing edges."""
import sys
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

L = int(sys.argv[1]); N = L * L
order = [(i, j) for par in range(2) for i in range(L) for j in range((i + par) % 2, L, 2)]
rows, cols = [], []
for code in range(1 << N):
    s0 = [1 if (code >> (N - 1 - k)) & 1 else -1 for k in range(N)]
    stack = [(0, s0)]
    succ = set()
    while stack:
        pos, s = stack.pop()
        if pos == N:
            succ.add(sum((1 << (N - 1 - k)) for k in range(N) if s[k] > 0)); continue
        i, j = order[pos]
        k = i * L + j
        nb = s[((i + 1) % L) * L + j] + s[((i - 1) % L) * L + j] + s[i * L + (j + 1) % L] + s[i * L + (j - 1) % L]
        t = s.copy(); t[k] = -t[k]
        if 2 * s[k] * nb <= 0:
            stack.append((pos + 1, t))
        else:
            stack.append((pos + 1, s)); stack.append((pos + 1, t))
    for b in succ:
        rows.append(code); cols.append(b)
n = 1 << N
G = coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n)).tocsr()
nc, lab = connected_components(G, directed=True, connection="strong")
closed = []
for c in range(nc):
    members = np.where(lab == c)[0]
    out = G[members].indices
    if np.all(lab[out] == c):
        closed.append(len(members))
print(f"L={L}: {nc} strongly connected components, closed classes sizes {sorted(closed, reverse=True)[:10]} (count {len(closed)})")
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[1] / "src"))
import exact
e, m = exact.enumerate_states(L)
main = np.argmax(np.bincount(lab))
trapped = np.where(lab != main)[0]
print("trapped states: energies", sorted(set(e[trapped].tolist())), "|M|", sorted(set(np.abs(m[trapped]).tolist())))
for T in (2.0, 2.269, 2.5, 4.0):
    print(f"  T={T}: Boltzmann mass of trapped states = {exact.state_probabilities(L, T)[trapped].sum():.3e}")
