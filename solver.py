"""
heat_solver.solver
------------------

Finite‑difference solver for the 1‑D heat equation
    u_t = α u_xx
with Dirichlet boundary conditions.

The function `solve` reads a dictionary of parameters (as loaded from the
YAML file), advances the solution in time with an explicit scheme
(Courant number must satisfy α·Δt/Δx² ≤ 0.5 for stability) and returns
the temperature field at the saved time steps together with the
corresponding x‑grid.
"""

import numpy as np
import csv
import yaml
import math
from typing import Tuple, Dict

def _initial_profile(x: np.ndarray, expr: str, params: Dict) -> np.ndarray:
    """Eval a simple mathematical expression on the grid `x`."""
    # expose only safe names
    safe = {"np": np, "math": math, "sin": np.sin, "cos": np.cos,
            "exp": np.exp, "pi": np.pi, **params}
    return eval(expr, {"__builtins__": {}}, {"x": x, **safe})

def solve(cfg: Dict) -> Tuple[np.ndarray, np.ndarray]:
    """Solve the heat equation with the given configuration.

    Returns
    -------
    x : ndarray (Nx,)
        Spatial grid (including boundary points).
    u_saved : ndarray (nsave, Nx)
        Temperature field saved every `output_interval` steps.
    """
    α = cfg["alpha"]
    L = cfg["L"]
    T_end = cfg["T_end"]
    Nx = cfg["Nx"]
    Nt = cfg["Nt"]
    out_int = cfg["output_interval"]

    dx = L / (Nx - 1)
    dt = T_end / Nt
    # stability check for the explicit scheme
    if α * dt / dx**2 > 0.5:
        raise ValueError("Stability condition violated: α·dt/dx² ≤ 0.5")

    x = np.linspace(0, L, Nx)
    u = _initial_profile(x, cfg["initial_condition"], {"L": L})
    u[0] = cfg["boundary_left"]
    u[-1] = cfg["boundary_right"]

    u_saved = []
    for n in range(1, Nt + 1):
        # interior update
        u[1:-1] += α * dt / dx**2 * (u[2:] - 2 * u[1:-1] + u[:-2])

        # enforce Dirichlet boundaries at each step (in case they change)
        u[0] = cfg["boundary_left"]
        u[-1] = cfg["boundary_right"]

        if n % out_int == 0 or n == Nt:
            u_saved.append(u.copy())

    return x, np.array(u_saved)

def write_csv(x: np.ndarray, u_saved: np.ndarray, filename: str) -> None:
    """Write results to a CSV file: first column = x, then one column per saved time step."""
    header = ["x"] + [f"t{idx}" for idx in range(u_saved.shape[0])]
    with open(filename, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(header)
        for i, xi in enumerate(x):
            row = [xi] + list(u_saved[:, i])
            writer.writerow(row)

def load_config(path: str) -> Dict:
    with open(path, "r") as f:
        return yaml.safe_load(f)

# ----------------------------------------------------------------------
# The module can be executed directly for a quick test
if __name__ == "__main__":
    cfg = load_config("config.yaml")
    x, u_saved = solve(cfg)
    write_csv(x, u_saved, cfg["output_file"])
    print(f"Results written to {cfg['output_file']}")