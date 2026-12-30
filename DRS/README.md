# DRS Dynamic Investment/Cash Model

Fortran implementation of a decreasing-returns-to-scale (DRS) dynamic investment model with cash holdings. It is the decreasing-returns counterpart of the CRS model: the same pure cash setup, with curvature in the profit function instead of a drift in profitability.

## Model Overview

The state is capital `k`, cash as a fraction of capital `b`, and a profitability shock `z`. Each period the firm chooses next period's capital `k'` and cash `b'`:

```
v(z,k,b) = max  d + beta * E[ v(z',k',b') | z ]

d = skale*z*k^alpha + b*k*(1 + rf) - b'*k' - I - 0.5*psi*I^2/k
I = k' - (1 - delta)*k
```

- Negative `d` is equity issuance and costs an extra `lambda` per unit.
- Cash earns `rf` but the firm discounts at `rf*(1 + tau)`, so cash is costly to hold.
- There is no debt: `b` runs from 0 to `xi`.
- `log z` is an AR(1) with persistence `rho` and innovation standard deviation `sigma`, discretized by Tauchen's method.
- `skale` is the scale of the profit function implied by a production function with capital share `share`, labor hired at a fixed real wage `wage`, and labor optimized out.

The model is solved by value function iteration with Howard policy steps. The value function lives on a coarse state grid and the choices on a fine grid, with linear interpolation in between (in logs for capital, in levels for cash). The solved model is simulated to produce moments, and its stationary distribution is computed.

## Folder Structure

```
fortran/
├── Input/
│   └── estfil.txt           # Optional: parameter values, one per line
├── Outputcomp/              # Model output
│   ├── moments.txt          # Parameters and simulated moments
│   ├── dist.asc             # Stationary distribution
│   ├── v.asc                # Value function
│   ├── k.asc, b.asc, d.asc  # Capital, cash and distribution policies
│   ├── statespaces.txt      # Grids and transition matrix
│   ├── dist.txt             # Stationary distribution
│   └── simdata.txt          # Simulated panel
└── *.f90                    # Source files (see below)
```

`Outputcomp/` must exist before the program is run.

## Source Files

### Modules (`drs_mod.f90`)
- `datatype`: Double precision and derived types
- `sizes`: Grid sizes, simulation sizes, output switches
- `globals`: Simulated panel, random draws, fixed parameters
- `pickmoments`: Moment and parameter names
- `myseed`: Fixed seed for the random number generator

### Model Files

| File | Description |
|------|-------------|
| `drs_solve.f90` | `valfun`: sets up the problem, iterates on the value function, then simulates and computes moments |
| `modelfunctions.f90` | Grids, profit scale, shock process (`markov`), expected value, Bellman maximization, Howard step, stationary distribution, output |
| `simmodel.f90` | Panel simulation from the solved policy functions |
| `makemoments.f90` | Moments from the simulated panel |
| `shock_draw.f90` | Random draws for the simulation |
| `evaluate_drs.f90` | Driver: solves the model once and reports the results |

## Compilation

```bash
./compile.sh            # Release build
./compile.sh debug      # Debug build with bounds checking
```

Requires `gfortran` with OpenMP. The executable is named `drs_model` (`drs_model_debug` for the debug build).

## Usage

```bash
export OMP_NUM_THREADS=8     # optional
./drs_model
```

Parameters are read from `Input/estfil.txt` if it exists (one value per line, in the order below). Otherwise the defaults in `evaluate_drs.f90` are used.

## Parameters

| Parameter | Description |
|-----------|-------------|
| `psi` | Investment adjustment cost |
| `delta` | Depreciation rate |
| `alpha` | Curvature of the profit function |
| `rho` | Persistence of log profitability |
| `sigma` | Std. dev. of the profitability innovation |

Fixed parameters, set in the `globals` module and in `drs_solve.f90`:

| Parameter | Value | Description |
|-----------|-------|-------------|
| `lambda` | 0.0542355 | Equity issuance cost |
| `xi` | 0.7 | Top of the cash-to-capital grid |
| `share` | 0.3 | Capital share in the production function |
| `wage` | 1.0 | Real wage |
| `rf` | 0.02 | Risk-free rate |
| `tau` | 0.10 | Tax wedge on cash |

## Configuration (`drs_mod.f90`)

Settings in the `sizes` module:
- `nz = 9`: Shock grid points
- `nk = 15`, `nb = 15`: Capital and cash state grid points
- `npk = 150`, `npb = 150`: Capital and cash choice grid points
- `nhoward = 50`: Howard policy steps per iteration
- `nFirms = 100`, `nYears = 1600`: Simulated panel; the first `sim_ind = 100` years are dropped
- `printfiles = 0/1`: Write grids, policies and the simulated panel to `Outputcomp/`
- `verbose = 0/1`: Report every value function iteration

## Output

On screen and in `Outputcomp/moments.txt`: the mean and variance of cash, investment and profits (all scaled by capital), and the autocorrelation of profits.

The stationary distribution is reported on screen (mean and variance of cash, mean capital, mass at the edges of the grids) and written to `Outputcomp/dist.asc`. It lives on the fine grid: each row is a `(k, b)` point, followed by one column per shock state.

When `printfiles = 1`:
- `v.asc`, `k.asc`, `b.asc`, `d.asc`: each row is a `(k, b)` state, followed by one column per shock state
- `statespaces.txt`: shock grid, transition matrix (row = from, column = to), capital and cash grids
- `simdata.txt`: firm, year, value, capital, cash, distributions, shock
- `dist.txt`: stationary distribution
