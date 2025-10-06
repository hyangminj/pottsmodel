# Potts Model Simulations

Monte Carlo simulations of the q-state Potts model in 1D, 2D, and 3D using the Metropolis algorithm.

## Overview

The Potts model is a generalization of the Ising model where each spin can take **q** discrete states (s = 1, 2, ..., q) instead of just two. It's used to study phase transitions, grain growth, and multicomponent systems.

### Hamiltonian

```
H = -J Σ δ(s_i, s_j)
```

where δ is the Kronecker delta (1 if states are equal, 0 otherwise).

### Key Features

- **q = 2**: Equivalent to Ising model
- **q = 3**: 3-state Potts (triple point systems)
- **q = 4**: 4-state Potts (surface adsorption)
- **Larger q**: First-order phase transitions

## Implementations

- **potts1d.c**: 1D Potts model (no phase transition at T > 0)
- **potts2d.c**: 2D Potts model with periodic boundary conditions
- **potts3d.c**: 3D Potts model with periodic boundary conditions
- **potts2d_fss.c**: 2D finite-size scaling analysis
- **potts3d_fss.c**: 3D finite-size scaling analysis

## Critical Temperatures (q=3)

| Dimension | T_c (q=3) | Transition Type |
|-----------|-----------|-----------------|
| 1D | 0 | None |
| 2D | ~1.005 | Continuous |
| 3D | ~1.816 | First-order |

## Compilation

```bash
gcc -o potts1d potts1d.c -lm
gcc -o potts2d potts2d.c -lm
gcc -o potts3d potts3d.c -lm
gcc -o potts2d_fss potts2d_fss.c -lm
gcc -o potts3d_fss potts3d_fss.c -lm
```

## Usage

```bash
# 1D simulation with N=100 spins, q=3 states
./potts1d 100 3

# 2D simulation with 100×100 lattice, q=3 states
./potts2d 100 3

# 3D simulation with 20×20×20 lattice, q=3 states
./potts3d 20 3

# FSS analysis (outputs to stdout)
./potts2d_fss 3 > fss_data_q3.txt
./potts3d_fss 3 > fss_data_3d_q3.txt
```

## Output Format

Tab-separated values:
```
Temperature  Magnetization  Energy  Susceptibility  Heat_Capacity  [Binder_Cumulant]
```

## Visualization

```bash
python3 plot_potts.py fss_data_q3.txt 3
```

## Physics Notes

- **Order Parameter**: Fraction of spins in the majority state
- **q=2**: Identical to Ising model (continuous transition in 2D)
- **q>4 (2D)** or **q≥3 (3D)**: First-order phase transition (discontinuous)
- **Binder Cumulant**: Shows crossing at T_c for continuous transitions

## References

- R.B. Potts, "Some generalized order-disorder transformations", Proc. Cambridge Phil. Soc. 48, 106 (1952)
- F.Y. Wu, "The Potts model", Rev. Mod. Phys. 54, 235 (1982)
