import numpy as np
import math
from solver import solve, load_config

def test_convergence_to_analytic():
    """
    For α=1, L=1, initial condition sin(πx/L) and homogeneous Dirichlet
    boundaries the exact solution is
        u(x,t) = exp(-π²α t) sin(πx/L).
    The test checks that the numerical solution at the final time differs
    from the analytic one by less than 2 % when the grid is sufficiently
    refined.
    """
    cfg = {
        "alpha": 1.0,
        "L": 1.0,
        "T_end": 0.02,
        "Nx": 101,
        "Nt": 2000,
        "output_interval": 2000,
        "initial_condition": "np.sin(math.pi*x/L)",
        "boundary_left": 0.0,
        "boundary_right": 0.0,
        "output_file": "tmp.csv",   # not written in the test
    }
    x, u_saved = solve(cfg)
    u_num = u_saved[-1]
    u_exact = np.exp(-math.pi**2 * cfg["alpha"] * cfg["T_end"]) * np.sin(math.pi * x / cfg["L"])
    error = np.linalg.norm(u_num - u_exact, ord=np.inf)
    assert error < 0.02, f"Maximum error {error:.4f} exceeds tolerance"