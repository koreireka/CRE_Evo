/*
 * gpmap_activation.h -- genotype-phenotype map for non-cooperative or
 * synergistic binding (paper Eqs. 1-2 and 9).
 *
 *   rho_ij  = c_j / (c_j + exp(eps * k_ij))      occupancy of window i by TF j (Eq. 1)
 *   rho_j   = ( sum_i rho_ij )^eta               total regulatory input of TF j
 *                                                (eta = 1: no cooperativity;
 *                                                 eta > 1: synergistic activation, Eq. 9)
 *   g       = 1 / (1 + exp(-delta * (sum_j rho_j - mu)))     (Eq. 2)
 *
 * The same code covers
 *   - the sharp-threshold / small-concentration (STLC) limit: delta = 1e7, small cmax
 *   - smooth activation:                                      delta = 4
 *   - synergy:                                                eta = 3
 *   - k repressors (NREP = k):                                TFs 1..k enter the sum with a negative sign
 *
 * The final argument of run_network()/calc_rho() is eta.
 */
#ifndef GPMAP_ACTIVATION_H
#define GPMAP_ACTIVATION_H

#ifndef NREP
#define NREP 0   /* number of repressors: TFs 1..NREP act with negative sign */
#endif

/* d[n] += 1 for every window of the CRE with n mismatches to motif c */
static void mismatches(const char *x, const char *c, int *d)
{
    for (int i = 0; i <= LX - LC; i++) {
        int n = 0;
        for (int j = 0; j < LC; j++)
            if (x[i + j] != c[j]) n++;
        d[n]++;
    }
}

static double calc_rho(int indexTF, double epsilon, double eta, double c)
{
    int d[LC + 1];
    for (int i = 0; i < LC + 1; i++) d[i] = 0;

    mismatches(X, C[indexTF], d);

    double sum = 0.0;
    for (int n = 0; n < LC + 1; n++) sum += d[n] * (c / (c + exp(epsilon * n)));

    double rho = pow(sum, eta);

#if NREP > 0
    if (indexTF >= 1 && indexTF <= NREP) rho *= (-1);
#endif

    return rho;
}

static double sigmoid(double sum, double offset, double d0)
{
    return 1.0 / (1.0 + exp(-d0 * sum + d0 * offset));
}

static void run_network(double rho[NE][NT], double g[NE], double d0, double epsilon, double offset, double eta)
{
    for (int j = 0; j < NE; j++) g[j] = 0.0;

    for (int j = 0; j < NE; j++) {
        double sum = 0.0;
        for (int k = 0; k < NT; k++) {
            rho[j][k] = calc_rho(k, epsilon, eta, input_table[k][j]);
            sum += rho[j][k];
        }
        g[j] = sigmoid(sum, offset, d0);
    }
}

#endif /* GPMAP_ACTIVATION_H */
