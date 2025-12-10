# Heat‑Equation Solver (Python)

A small, configuration‑driven package that solves the 1‑D heat (diffusion) equation  

\[
u_t = \alpha\,u_{xx},
\]

with Dirichlet boundary conditions using an explicit finite‑difference scheme.

---

## Installation

```bash
# create a virtual environment (optional but recommended)
python -m venv .venv
source .venv/bin/activate   # on Windows: .venv\Scripts\activate

# install required packages
pip install numpy pyyaml pytest
```

## Running the solver

### one‑off execution
python run.py config.yaml
### or directly
python solver.py   # uses the default config.yaml

The program writes results.csv. Each column after the first (x) corresponds to a saved time step; the header indicates the column index.

## Testing

A regression test checks convergence against the analytical solution

(u(x,t)=e^{-\pi^2\alpha t}\sin(\pi x/L)).

pytest tests/

## Extending the code

Implicit schemes – replace the explicit update in solve() with a Crank–Nicolson or backward‑Euler matrix solve (use scipy.sparse).

Neumann / Robin boundaries – modify the boundary handling in the time loop.

Higher dimensions – generalise the spatial grid to 2‑D/3‑D and adjust the finite‑difference stencil.


All changes should keep the same config.yaml‑driven interface to remain user‑friendly.