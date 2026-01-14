# Temporal Convergence Study

## Overview

Tests convergence rate of the time integration scheme by running simulations with decreasing time steps at a fixed spatial resolution of 30×30.

## Running the convergence study

From the parent directory:

```bash
cd /home/ps1639/2Ddroplet
python3 time_converge/time_converge.py
```

## What it does

- Runs simulations at time steps: 1e-4, 5e-5, 2e-5, 1e-5, 5e-6, 2e-6, 1e-6
- Fixed spatial resolution: 30×30
- Compares radial velocity at midpoint against finest time step (dt=1e-6)
- Fits convergence order (expected ~1.0 for forward Euler)
- Saves results to `convergence_results/` directory
- Generates convergence plot showing error vs time step

## Expected Results

Since the code uses forward Euler time integration (1st order), the temporal convergence order should be approximately 1.0.
