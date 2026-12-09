/*
 * gpmap_dimer.h -- genotype-phenotype map with dimerization cooperativity
 * (paper Eq. 8 and the SI heterodimer comparison).
 *
 * The motif is a compound site of LC = 2 * (LC/2) letters made of two
 * half-sites, each bound by one TF molecule.  Both TF molecules bind with
 * an additional cooperative energy ec (< 0 favours dimers).
 *
 * homo- vs hetero-dimer is NOT a property of this code: it is decided by the
 * start-sequence file.  For a homodimer the second half of each motif is a
 * copy of the first half (tools/generate_start_sequences --homodimer); motifs
 * never mutate, so this is preserved during evolution.
 *
 * Select the binding equation at compile time:
 *   MODEL_DIMER_APPROX  rho_i = c^2 / (c^2 + exp(eps*k + ec)),  k = total mismatches
 *                       (approximation valid for |ec| << mu - eps, "Ec << mu-eps")
 *   MODEL_DIMER_FULL    full partition function with half-site mismatches k1, k2:
 *                       rho_i = c^2 / (c^2 + exp(eps*(k1+k2)+ec) + c*exp(eps*k1+ec) + c*exp(eps*k2+ec))
 *
 * Activation is the same as in gpmap_activation.h:
 *   g = 1 / (1 + exp(-delta * (sum_j rho_j - mu)))
 *
 * The final argument of run_network()/calc_rho() is ec.
 */
#ifndef GPMAP_DIMER_H
#define GPMAP_DIMER_H

#if (LC % 2) != 0
#error "Dimer models need an even motif length LC (two equal-length half-sites)"
#endif

#if defined(MODEL_DIMER_APPROX)

static void mismatches(const char *x, const char *c, int *d)
{
    for (int i = 0; i <= LX - LC; i++) {
        int n = 0;
        for (int j = 0; j < LC; j++)
            if (x[i + j] != c[j]) n++;
        d[n]++;
    }
}

static double calc_rho(int indexTF, double epsilon, double ec, double c)
{
    int d[LC + 1];
    for (int i = 0; i < LC + 1; i++) d[i] = 0;

    mismatches(X, C[indexTF], d);

    double sum = 0.0;
    for (int n = 0; n < LC + 1; n++) sum += d[n] * ((c * c) / ((c * c) + exp(epsilon * n + ec)));

    return sum;
}

#elif defined(MODEL_DIMER_FULL)

static double calc_rho(int indexTF, double epsilon, double ec, double c)
{
    double sum = 0.0;
    const int LCper2 = LC / 2;

    for (int i = 0; i <= LX - LC; i++) {

        int k1 = 0;   /* mismatches in the first half-site  */
        for (int j = 0; j < LCper2; j++)
            if (X[i + j] != C[indexTF][j]) k1++;

        int k2 = 0;   /* mismatches in the second half-site */
        for (int j = LCper2; j < LC; j++)
            if (X[i + j] != C[indexTF][j]) k2++;

        sum += ((c * c) / ((c * c) + exp(epsilon * (k1 + k2) + ec) + c * exp(epsilon * k1 + ec) + c * exp(epsilon * k2 + ec)));
    }

    return sum;
}

#else
#error "gpmap_dimer.h needs MODEL_DIMER_APPROX or MODEL_DIMER_FULL"
#endif

static double sigmoid(double sum, double offset, double d0)
{
    return 1.0 / (1.0 + exp(-d0 * sum + d0 * offset));
}

static void run_network(double rho[NE][NT], double g[NE], double d0, double epsilon, double offset, double ec)
{
    for (int j = 0; j < NE; j++) g[j] = 0.0;

    for (int j = 0; j < NE; j++) {
        double sum = 0.0;
        for (int k = 0; k < NT; k++) {
            rho[j][k] = calc_rho(k, epsilon, ec, input_table[k][j]);
            sum += rho[j][k];
        }
        g[j] = sigmoid(sum, offset, d0);
    }
}

#endif /* GPMAP_DIMER_H */
