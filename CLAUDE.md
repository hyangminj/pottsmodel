# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

This repository implements the q-state Potts model, a generalization of the Ising model used in statistical physics. Each spin can take q discrete states (1, 2, ..., q), allowing study of multi-component systems and different universality classes.

## Architecture

### Core Programs

- **potts1d.c**: 1D Potts model (N spins, q states)
- **potts2d.c**: 2D Potts model (N×N lattice, q states)
- **potts3d.c**: 3D Potts model (N×N×N lattice, q states)
- **potts2d_fss.c**: 2D finite-size scaling with Binder cumulant
- **potts3d_fss.c**: 3D finite-size scaling with Binder cumulant

### Data Structure

```c
typedef struct {
    int state;           // Spin state (1 to q)
    struct Potts *neighbors[MAX_NEIGHBORS];
} Potts;
```

- **1D**: 2 neighbors (left, right)
- **2D**: 4 neighbors (up, down, left, right)
- **3D**: 6 neighbors (up, down, left, right, front, back)

## Physics

### Hamiltonian

```
H = -J Σ δ(s_i, s_j)
```

Energy contribution: +J for each pair of different states, 0 for same states.

### Order Parameter

The "magnetization" for Potts model is the fraction of spins in the majority state:
```
M = (N_max - N/q) / (N - N/q)
```
where N_max is the number of spins in the most populated state.

### Phase Transitions

| q | 2D Behavior | 3D Behavior |
|---|-------------|-------------|
| 2 | Continuous (Ising) | Continuous |
| 3 | Continuous, T_c ≈ 1.005 | First-order, T_c ≈ 1.816 |
| 4 | Continuous, T_c ≈ 0.910 | First-order |
| ≥5 | First-order | First-order |

## Implementation Details

### Metropolis Algorithm

1. Pick random spin and random new state (different from current)
2. Calculate energy change:
   ```
   ΔE = J × (n_same_old - n_same_new)
   ```
   where n_same_old/new are counts of neighbors in old/new state
3. Accept with probability min(1, exp(-βΔE))

### Random State Selection

Use `pcg32_random_range(q)` to generate uniform random state in [1, q].

### Thermalization

- **Basic simulations**: 200,000 MC steps
- **FSS analysis**: 200,000 MC steps for thermalization + 200,000 for measurement

## Compilation and Execution

```bash
# Compile any program
gcc -o potts1d potts1d.c -lm
gcc -o potts2d potts2d.c -lm
gcc -o potts3d potts3d.c -lm
gcc -o potts2d_fss potts2d_fss.c -lm
gcc -o potts3d_fss potts3d_fss.c -lm

# Basic simulations: ./potts{1d,2d,3d} N q
./potts1d 100 3      # 100 spins, q=3
./potts2d 100 3      # 100×100 lattice, q=3
./potts3d 20 3       # 20×20×20 lattice, q=3

# FSS analysis: ./potts{2d,3d}_fss q [> output_file]
./potts2d_fss 3 > fss_data_q3.txt
./potts3d_fss 3 > fss_data_3d_q3.txt
```

## Output Format

```
T  M  E  χ  C  [U_L]
```

where:
- T: Temperature
- M: Order parameter (majority fraction)
- E: Energy per spin
- χ: Susceptibility
- C: Heat capacity
- U_L: Binder cumulant (FSS only)

## Temperature Ranges

- **Basic**: T = 3.0 → 0.01 (step 0.01)
- **2D FSS (q=3)**: T = 1.5 → 0.5 (step 0.005, near T_c ≈ 1.005)
- **3D FSS (q=3)**: T = 2.5 → 1.0 (step 0.01, near T_c ≈ 1.816)

## Binder Cumulant

For continuous transitions, the Binder cumulant crosses at T_c:
```
U_L = 1 - <M⁴> / (3<M²>²)
```

For first-order transitions (q≥3 in 3D, q>4 in 2D), the crossing method may not work well.

## Key Differences from Ising Model

1. **State selection**: Random choice from q states (not just flip)
2. **Energy calculation**: Count neighbors in same state (Kronecker delta)
3. **Order parameter**: Majority fraction (not average magnetization)
4. **Phase transitions**: Can be first-order for larger q

## Visualization

```bash
python3 plot_potts.py fss_data_q3.txt 3
```

Generates:
- `binder_crossing_potts.png`: Binder cumulant vs T for different system sizes
- `fss_complete_potts.png`: Complete FSS analysis (M, E, χ, C)

## Random Number Generator

All programs use PCG (Permuted Congruential Generator) from `pcg_random.h`:
- `pcg32_random()`: Generate random uint32_t
- `pcg32_srandom(seed)`: Initialize with seed (default: time-based)
- `pcg32_random() % q`: Random state in [0, q-1]
- `(pcg32_random() % q) + 1`: Random state in [1, q]

## Testing

Test suite should verify:
- Correct neighbor connectivity (periodic boundaries)
- Energy calculation accuracy
- High-T limit: Equal state distribution (1/q each)
- Low-T limit: Single-state dominance
- q=2 equivalence to Ising model
