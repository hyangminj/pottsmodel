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

## Simulation Results

### 2D Potts Model (q=3)

The 2D q=3 Potts model exhibits a continuous (second-order) phase transition at T_c ≈ 1.005.

#### Binder Cumulant Analysis

![2D Binder Cumulant](binder_crossing_potts_2d.png)

The Binder cumulant U_L = 1 - ⟨M⁴⟩/(3⟨M²⟩²) shows characteristic crossing behavior at the critical temperature for different system sizes (L = 8, 16, 24, 32, 48, 64). The curves converge at T_c, providing a precise method to locate the phase transition. The zoomed view clearly shows the crossing point near T ≈ 1.0-1.1, consistent with the theoretical prediction.

#### Complete FSS Analysis

![2D FSS Complete Analysis](fss_complete_potts_2d.png)

**Top Left - Magnetization (Order Parameter):** Shows the transition from ordered (high M) to disordered (low M) phase. Larger systems exhibit sharper transitions, converging toward a step function at T_c in the thermodynamic limit.

**Top Right - Energy per Spin:** Smooth increase from low-energy ordered state to high-energy disordered state. The continuous nature indicates a second-order phase transition.

**Bottom Left - Magnetic Susceptibility χ:** Sharp peaks near T_c that grow with system size (χ_max ∝ L^(γ/ν)). The peak position shifts toward T_c as L increases, characteristic of finite-size scaling.

**Bottom Right - Heat Capacity C:** Similar behavior to susceptibility, with peaks that sharpen and grow with system size, indicating strong thermal fluctuations at the critical point.

### 3D Potts Model (q=3)

The 3D q=3 Potts model exhibits a first-order (discontinuous) phase transition at T_c ≈ 1.816.

#### Binder Cumulant Analysis

![3D Binder Cumulant](binder_crossing_potts_3d.png)

For first-order transitions, the Binder cumulant still shows crossing behavior, though less sharp than continuous transitions. System sizes L = 4, 6, 8, 10, 12 show curves converging near T ≈ 1.8-2.0. The crossing is broader due to the coexistence of ordered and disordered phases characteristic of first-order transitions.

#### Complete FSS Analysis

![3D FSS Complete Analysis](fss_complete_potts_3d.png)

**Top Left - Magnetization:** Shows steeper drop compared to 2D, characteristic of first-order transitions. Less finite-size dependence in the transition region.

**Top Right - Energy per Spin:** More abrupt change compared to 2D, reflecting the latent heat associated with first-order transitions. Energy curves for different sizes are more separated.

**Bottom Left - Magnetic Susceptibility χ:** Peaks are less pronounced and broader than in 2D continuous transitions. The peak height scaling differs from continuous transitions.

**Bottom Right - Heat Capacity C:** Shows similar behavior to susceptibility, with broader peaks. In first-order transitions, C peaks relate to latent heat fluctuations rather than critical fluctuations.

## Physics Notes

- **Order Parameter**: Fraction of spins in the majority state
- **q=2**: Identical to Ising model (continuous transition in 2D)
- **q>4 (2D)** or **q≥3 (3D)**: First-order phase transition (discontinuous)
- **Binder Cumulant**: Shows crossing at T_c for continuous transitions

## References

- R.B. Potts, "Some generalized order-disorder transformations", Proc. Cambridge Phil. Soc. 48, 106 (1952)
- F.Y. Wu, "The Potts model", Rev. Mod. Phys. 54, 235 (1982)
