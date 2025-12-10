# Heat‑Equation Solver (Python)

A small, configuration‑driven package that solves the 1‑D heat (diffusion) equation  

\[
u_t = \alpha\,u_{xx},
\]

with Dirichlet boundary conditions using an explicit finite‑difference scheme.

---

## Overview

This solver simulates heat diffusion (or any analogous diffusion process) along a one‑dimensional rod. It numerically solves the partial differential equation above, where:
- **u(x,t)** is the temperature at position x and time t
- **α** (alpha) is the thermal diffusivity coefficient
- **u_t** is the time derivative (rate of temperature change)
- **u_xx** is the second spatial derivative (curvature of temperature profile)

**Use cases:**
- Understanding heat conduction in materials
- Educational demonstrations of numerical PDEs
- Prototyping more complex diffusion models
- Validating analytical solutions

---

## Prerequisites

- **Python 3.7+** (tested with 3.8, 3.9, 3.10, 3.11)
- Basic familiarity with the command line
- (Optional) Understanding of finite‑difference methods and PDEs

---

## Installation

```bash
# create a virtual environment (optional but recommended)
python -m venv .venv
source .venv/bin/activate   # on Windows: .venv\Scripts\activate

# install required packages
pip install numpy pyyaml pytest
```

## Configuration

The solver is controlled via a YAML configuration file. The default `config.yaml` contains:

| Parameter | Description | Example |
|-----------|-------------|---------|
| `alpha` | Thermal diffusivity (m²/s or similar units) | `1.0` |
| `L` | Length of the spatial domain | `1.0` |
| `T_end` | Final simulation time | `0.1` |
| `Nx` | Number of spatial grid points (including boundaries) | `51` |
| `Nt` | Number of time steps | `5000` |
| `output_interval` | Save solution every n‑th step | `500` |
| `initial_condition` | Python expression for u(x,0) | `"sin(pi*x/L)"` |
| `boundary_left` | Temperature at x=0 (Dirichlet) | `0.0` |
| `boundary_right` | Temperature at x=L (Dirichlet) | `0.0` |
| `output_file` | Path to output CSV file | `"results.csv"` |

**Stability note:** The explicit finite‑difference scheme requires `α·Δt/Δx² ≤ 0.5` for stability. The solver will raise an error if this condition is violated. Increase `Nt` or decrease `Nx` if you encounter this issue.

## Running the solver

### one‑off execution
```bash
python run.py config.yaml
```

### or directly
```bash
python solver.py   # uses the default config.yaml
```

The program writes results to the specified output file (default: `results.csv`).

## Output Format

The output CSV file has the following structure:
- **First column (`x`):** spatial coordinates along the rod
- **Subsequent columns (`t0`, `t1`, ...):** temperature profile at each saved time step

Each row corresponds to a spatial point, and each column (after `x`) shows the temperature distribution at a particular time. You can plot this data using matplotlib, gnuplot, Excel, or any CSV‑compatible tool.

**Example visualization (Python):**
```python
import pandas as pd
import matplotlib.pyplot as plt

df = pd.read_csv("results.csv")
x = df["x"]
for col in df.columns[1:]:
    plt.plot(x, df[col], label=col)
plt.xlabel("Position x")
plt.ylabel("Temperature u")
plt.legend()
plt.show()
```

## Testing

A regression test validates numerical accuracy by comparing against the analytical solution for a simple case:

**Test case:** For initial condition u(x,0) = sin(πx/L) with homogeneous Dirichlet boundaries, the exact solution is:

u(x,t) = e^{-π²αt} sin(πx/L)

The test verifies that the numerical solution converges to within 2% of the analytical solution on a refined grid.

**Run tests:**
```bash
pytest tests/
```

Expected output: All tests pass, confirming the solver produces accurate results.

## Project Structure

```
heat-solver/
├── README.md           # This documentation
├── config.yaml         # Default configuration file
├── run.py             # Command‑line entry point
├── solver.py          # Core solver implementation
└── tests/
    └── test_solver.py # Regression tests
```

**Key components:**
- **`solver.py`:** Contains the finite‑difference implementation, initial condition parser, CSV writer, and configuration loader
- **`run.py`:** Provides a command‑line interface accepting a config file path
- **`config.yaml`:** Example configuration demonstrating typical parameters

## Troubleshooting

### Stability Error
**Error:** `ValueError: Stability condition violated: α·dt/dx² ≤ 0.5`

**Solution:** The explicit scheme has a stability limit. Either:
- Increase `Nt` (more time steps → smaller Δt)
- Decrease `Nx` (fewer spatial points → larger Δx)
- Use a smaller `T_end`
- Reduce `alpha` value

**Example:** If `Nt=1000` fails, try `Nt=5000`.

### Initial Condition Syntax
The `initial_condition` field accepts Python expressions. Available functions:
- `sin`, `cos`, `exp` from NumPy
- `pi` constant
- Variables: `x` (spatial array), `L` (domain length)

**Valid examples:**
- `"sin(pi*x/L)"`
- `"exp(-((x-L/2)**2)/0.1)"`  (Gaussian)
- `"1.0 - x/L"`  (linear ramp)

## Extending the code

**Implicit schemes:** Replace the explicit update in `solve()` with a Crank–Nicolson or backward‑Euler matrix solve (use `scipy.sparse`).

**Neumann / Robin boundaries:** Modify the boundary handling in the time loop to implement flux or mixed conditions.

**Higher dimensions:** Generalise the spatial grid to 2‑D/3‑D and adjust the finite‑difference stencil.

All changes should keep the same `config.yaml`‑driven interface to remain user‑friendly.

## Mathematical Background

The heat equation describes how temperature diffuses over time:

∂u/∂t = α ∂²u/∂x²

This solver uses the **explicit (forward Euler)** finite‑difference method:

u[i]^(n+1) = u[i]^n + (α·Δt/Δx²) · (u[i+1]^n - 2u[i]^n + u[i-1]^n)

where:
- Superscript n denotes the time step
- Subscript i denotes the spatial grid point
- Δt = T_end / Nt
- Δx = L / (Nx - 1)

**Stability:** For convergence, the Courant number α·Δt/Δx² must satisfy α·Δt/Δx² ≤ 0.5.

## Credits & License

This project was implemented with assistance from RAI (https://rai.uni-stuttgart.de/).

The code is provided as‑is for educational and research purposes. No explicit license is declared; please contact the repository owner for usage terms.