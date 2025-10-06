#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "pcg_random.h"

typedef struct Potts {
    int state;
    struct Potts *left, *right;
} Potts;

Potts *spin;
int N, q;

void initialize() {
    spin = (Potts *)malloc(N * sizeof(Potts));

    // Random initial states
    for (int i = 0; i < N; i++) {
        spin[i].state = (pcg32_random() % q) + 1;  // states: 1 to q
    }

    // Periodic boundary conditions
    for (int i = 0; i < N; i++) {
        spin[i].left = &spin[(i - 1 + N) % N];
        spin[i].right = &spin[(i + 1) % N];
    }
}

void mcstep(double beta) {
    for (int i = 0; i < N; i++) {
        int idx = pcg32_random() % N;
        Potts *s = &spin[idx];
        int old_state = s->state;

        // Choose new state (different from current)
        int new_state = (pcg32_random() % (q - 1)) + 1;
        if (new_state >= old_state) new_state++;

        // Count neighbors in old and new states
        int n_same_old = 0, n_same_new = 0;
        if (s->left->state == old_state) n_same_old++;
        if (s->right->state == old_state) n_same_old++;
        if (s->left->state == new_state) n_same_new++;
        if (s->right->state == new_state) n_same_new++;

        // ΔE = J * (n_same_old - n_same_new), with J = 1
        int dE = n_same_old - n_same_new;

        // Metropolis acceptance
        if (dE <= 0 || drnd() < exp(-beta * dE)) {
            s->state = new_state;
        }
    }
}

double order_parameter() {
    // Count spins in each state
    int *count = (int *)calloc(q + 1, sizeof(int));
    for (int i = 0; i < N; i++) {
        count[spin[i].state]++;
    }

    // Find maximum count
    int max_count = 0;
    for (int s = 1; s <= q; s++) {
        if (count[s] > max_count) max_count = count[s];
    }
    free(count);

    // Order parameter: (N_max - N/q) / (N - N/q)
    double expected = (double)N / q;
    return (max_count - expected) / (N - expected);
}

double energy() {
    double E = 0.0;
    for (int i = 0; i < N; i++) {
        if (spin[i].state == spin[i].right->state) E -= 1.0;
    }
    return E / N;
}

int main(int argc, char *argv[]) {
    if (argc != 3) {
        fprintf(stderr, "Usage: %s N q\n", argv[0]);
        return 1;
    }

    N = atoi(argv[1]);
    q = atoi(argv[2]);

    if (N <= 0 || q < 2) {
        fprintf(stderr, "Error: N must be positive, q must be >= 2\n");
        return 1;
    }

    init_rnd(gus());
    initialize();

    printf("# 1D Potts Model: N=%d, q=%d\n", N, q);
    printf("# T\tM\tE\tchi\tC\n");

    for (double T = 3.0; T >= 0.01; T -= 0.01) {
        double beta = 1.0 / T;

        // Thermalization
        for (int step = 0; step < 200000; step++) {
            mcstep(beta);
        }

        // Measurement
        double sum_m = 0, sum_m2 = 0;
        double sum_e = 0, sum_e2 = 0;

        for (int step = 0; step < 200000; step++) {
            mcstep(beta);
            double m = order_parameter();
            double e = energy();
            sum_m += fabs(m);
            sum_m2 += m * m;
            sum_e += e;
            sum_e2 += e * e;
        }

        double M = sum_m / 200000;
        double E = sum_e / 200000;
        double chi = N * beta * (sum_m2 / 200000 - M * M);
        double C = N * beta * beta * (sum_e2 / 200000 - E * E);

        printf("%.4f\t%.6f\t%.6f\t%.6f\t%.6f\n", T, M, E, chi, C);
    }

    free(spin);
    return 0;
}
