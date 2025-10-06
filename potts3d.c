#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "pcg_random.h"

typedef struct Potts {
    int state;
    struct Potts *up, *down, *left, *right, *front, *back;
} Potts;

Potts *spin;
int N, q;

void initialize() {
    spin = (Potts *)malloc(N * N * N * sizeof(Potts));

    // Random initial states
    for (int i = 0; i < N * N * N; i++) {
        spin[i].state = (pcg32_random() % q) + 1;
    }

    // Periodic boundary conditions
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            for (int k = 0; k < N; k++) {
                int idx = i * N * N + j * N + k;
                spin[idx].up = &spin[((i - 1 + N) % N) * N * N + j * N + k];
                spin[idx].down = &spin[((i + 1) % N) * N * N + j * N + k];
                spin[idx].left = &spin[i * N * N + ((j - 1 + N) % N) * N + k];
                spin[idx].right = &spin[i * N * N + ((j + 1) % N) * N + k];
                spin[idx].front = &spin[i * N * N + j * N + (k - 1 + N) % N];
                spin[idx].back = &spin[i * N * N + j * N + (k + 1) % N];
            }
        }
    }
}

void mcstep(double beta) {
    for (int i = 0; i < N * N * N; i++) {
        int idx = pcg32_random() % (N * N * N);
        Potts *s = &spin[idx];
        int old_state = s->state;

        // Choose new state (different from current)
        int new_state = (pcg32_random() % (q - 1)) + 1;
        if (new_state >= old_state) new_state++;

        // Count neighbors in old and new states
        int n_same_old = 0, n_same_new = 0;
        Potts *neighbors[6] = {s->up, s->down, s->left, s->right, s->front, s->back};

        for (int k = 0; k < 6; k++) {
            if (neighbors[k]->state == old_state) n_same_old++;
            if (neighbors[k]->state == new_state) n_same_new++;
        }

        int dE = n_same_old - n_same_new;

        if (dE <= 0 || drnd() < exp(-beta * dE)) {
            s->state = new_state;
        }
    }
}

double order_parameter() {
    int *count = (int *)calloc(q + 1, sizeof(int));
    for (int i = 0; i < N * N * N; i++) {
        count[spin[i].state]++;
    }

    int max_count = 0;
    for (int s = 1; s <= q; s++) {
        if (count[s] > max_count) max_count = count[s];
    }
    free(count);

    double expected = (double)(N * N * N) / q;
    return (max_count - expected) / (N * N * N - expected);
}

double energy() {
    double E = 0.0;
    for (int i = 0; i < N * N * N; i++) {
        if (spin[i].state == spin[i].right->state) E -= 1.0;
        if (spin[i].state == spin[i].down->state) E -= 1.0;
        if (spin[i].state == spin[i].back->state) E -= 1.0;
    }
    return E / (N * N * N);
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

    printf("# 3D Potts Model: N=%d, q=%d\n", N, q);
    printf("# T\tM\tE\tchi\tC\n");

    for (double T = 3.0; T >= 0.01; T -= 0.01) {
        double beta = 1.0 / T;

        for (int step = 0; step < 200000; step++) {
            mcstep(beta);
        }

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

        int nsites = N * N * N;
        double M = sum_m / 200000;
        double E = sum_e / 200000;
        double chi = nsites * beta * (sum_m2 / 200000 - M * M);
        double C = nsites * beta * beta * (sum_e2 / 200000 - E * E);

        printf("%.4f\t%.6f\t%.6f\t%.6f\t%.6f\n", T, M, E, chi, C);
    }

    free(spin);
    return 0;
}
