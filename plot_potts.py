#!/usr/bin/env python3
"""
Visualization for Potts model FSS analysis
"""

import numpy as np
import matplotlib.pyplot as plt
import sys

def load_data(filename):
    """Load FSS data from file"""
    data = {}
    with open(filename, 'r') as f:
        for line in f:
            if line.startswith('#'):
                continue
            parts = line.strip().split()
            if len(parts) < 7:
                continue

            N = int(parts[0])
            T = float(parts[1])
            M = float(parts[2])
            E = float(parts[3])
            chi = float(parts[4])
            C = float(parts[5])
            U_L = float(parts[6])

            if N not in data:
                data[N] = {'T': [], 'M': [], 'E': [], 'chi': [], 'C': [], 'U_L': []}

            data[N]['T'].append(T)
            data[N]['M'].append(M)
            data[N]['E'].append(E)
            data[N]['chi'].append(chi)
            data[N]['C'].append(C)
            data[N]['U_L'].append(U_L)

    # Convert to numpy arrays
    for N in data:
        for key in data[N]:
            data[N][key] = np.array(data[N][key])

    return data

def plot_binder_crossing(data, q, output='binder_crossing_potts.png'):
    """Plot Binder cumulant crossing"""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

    colors = plt.cm.viridis(np.linspace(0, 1, len(data)))

    for i, N in enumerate(sorted(data.keys())):
        ax1.plot(data[N]['T'], data[N]['U_L'], 'o-', label=f'L={N}',
                color=colors[i], markersize=3)

    ax1.set_xlabel('Temperature T')
    ax1.set_ylabel('Binder Cumulant $U_L$')
    ax1.set_title(f'{q}-state Potts Model: Binder Cumulant')
    ax1.legend()
    ax1.grid(True, alpha=0.3)

    # Zoomed view
    T_min = min([data[N]['T'].min() for N in data])
    T_max = max([data[N]['T'].max() for N in data])
    T_range = T_max - T_min
    zoom_center = (T_min + T_max) / 2
    zoom_width = T_range * 0.3

    for i, N in enumerate(sorted(data.keys())):
        mask = (data[N]['T'] >= zoom_center - zoom_width) & (data[N]['T'] <= zoom_center + zoom_width)
        ax2.plot(data[N]['T'][mask], data[N]['U_L'][mask], 'o-',
                label=f'L={N}', color=colors[i], markersize=4)

    ax2.set_xlabel('Temperature T')
    ax2.set_ylabel('Binder Cumulant $U_L$')
    ax2.set_title('Zoomed View Near Critical Point')
    ax2.legend()
    ax2.grid(True, alpha=0.3)

    plt.tight_layout()
    plt.savefig(output, dpi=150, bbox_inches='tight')
    print(f"Saved {output}")
    plt.close()

def plot_complete_analysis(data, q, output='fss_complete_potts.png'):
    """Plot complete FSS analysis"""
    fig, axes = plt.subplots(2, 2, figsize=(12, 10))

    colors = plt.cm.viridis(np.linspace(0, 1, len(data)))

    for i, N in enumerate(sorted(data.keys())):
        axes[0, 0].plot(data[N]['T'], data[N]['M'], 'o-',
                       label=f'L={N}', color=colors[i], markersize=2)
        axes[0, 1].plot(data[N]['T'], data[N]['E'], 'o-',
                       label=f'L={N}', color=colors[i], markersize=2)
        axes[1, 0].plot(data[N]['T'], data[N]['chi'], 'o-',
                       label=f'L={N}', color=colors[i], markersize=2)
        axes[1, 1].plot(data[N]['T'], data[N]['C'], 'o-',
                       label=f'L={N}', color=colors[i], markersize=2)

    axes[0, 0].set_xlabel('Temperature T')
    axes[0, 0].set_ylabel('Order Parameter')
    axes[0, 0].set_title('Magnetization')
    axes[0, 0].legend()
    axes[0, 0].grid(True, alpha=0.3)

    axes[0, 1].set_xlabel('Temperature T')
    axes[0, 1].set_ylabel('Energy per Spin')
    axes[0, 1].set_title('Energy')
    axes[0, 1].legend()
    axes[0, 1].grid(True, alpha=0.3)

    axes[1, 0].set_xlabel('Temperature T')
    axes[1, 0].set_ylabel('Susceptibility χ')
    axes[1, 0].set_title('Magnetic Susceptibility')
    axes[1, 0].legend()
    axes[1, 0].grid(True, alpha=0.3)

    axes[1, 1].set_xlabel('Temperature T')
    axes[1, 1].set_ylabel('Heat Capacity C')
    axes[1, 1].set_title('Heat Capacity')
    axes[1, 1].legend()
    axes[1, 1].grid(True, alpha=0.3)

    fig.suptitle(f'{q}-state Potts Model: Complete FSS Analysis', fontsize=14, y=0.995)
    plt.tight_layout()
    plt.savefig(output, dpi=150, bbox_inches='tight')
    print(f"Saved {output}")
    plt.close()

if __name__ == '__main__':
    if len(sys.argv) != 3:
        print("Usage: python3 plot_potts.py <data_file> <q>")
        print("Example: python3 plot_potts.py fss_data_q3.txt 3")
        sys.exit(1)

    filename = sys.argv[1]
    q = int(sys.argv[2])

    print(f"Loading data from {filename}...")
    data = load_data(filename)

    print(f"Found data for system sizes: {sorted(data.keys())}")

    plot_binder_crossing(data, q)
    plot_complete_analysis(data, q)

    print("Done!")
