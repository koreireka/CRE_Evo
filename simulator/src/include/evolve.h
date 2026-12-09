/*
 * evolve.h -- adaptive evolution of the CRE in the weak-mutation regime.
 *
 * Fixed-state ("origin-fixation") dynamics simulated with a Gillespie-type
 * algorithm: mutation proposals arrive with total rate N*LX (time is in units
 * of 1/u, u = mutation rate per bp), each proposed point mutation fixes with
 * Kimura's probability
 *        pfix = (1 - exp(-2 s)) / (1 - exp(-2 N s)),   s = (F' - F) / F
 * (pfix = 1/N for s = 0).
 *
 * The simulation stops at time T or when fitness first reaches fitLevel,
 * whichever comes first (use fitLevel > 1 to run until T).
 *
 * Optional outputs (compile-time switches):
 *   SAVE_RHO            also write the regulatory input rho of every TF/environment
 *   SAVE_ALL_SELECTION  write the scaled selection coefficient N*s of every
 *                       *proposed* mutation, not only of fixed ones
 *   SAVE_FINAL_ONLY     only write the initial and the final state (saves disk space)
 *   SAVE_FITNESS_ONLY   write the fitness trajectory only (no sequences, gene expression or selection
 *                       coefficients); for long runs of which only the fitness values are needed
 *
 * Legacy switch (see src/README.md, "Relation to the original programs"):
 *   LEGACY_GENE_DRAW    consume one rand() per proposal that used to pick which
 *                       of N promoters to mutate (N was 1). Keeps the random
 *                       stream of the original activation-model runs unchanged.
 */
#ifndef EVOLVE_H
#define EVOLVE_H

#ifndef LEGACY_GENE_DRAW
#  if defined(MODEL_ACTIVATION)
#    define LEGACY_GENE_DRAW 1
#  else
#    define LEGACY_GENE_DRAW 0
#  endif
#endif

static double fitness(double alpha, double g[NE])
{
    double f = 0.0;

    for (int j = 0; j < NE; j++) f += pow(desired_output[j] - g[j], 2);

    f *= alpha;
    f /= (double)(NE);

    f = exp(-f);

    return f;
}

/* Point mutation at a random position; m records what is needed to undo it. */
static void propose_mutation(int *m)
{
#if LEGACY_GENE_DRAW
    (void)rand();   /* was: gene = rand() % N, with N = 1 */
#endif
    int loc = rand() % LX;
    int new_letter = rand() % 4;

    while (new_letter == X[loc]) new_letter = rand() % 4;

    m[0] = loc;        /* where */
    m[1] = X[loc];     /* previous letter */

    X[loc] = (char)new_letter;
}

static void reject_mutation(const int *m)
{
    X[m[0]] = m[1];
}

static double rand_exp(double lambda)
{
    double u = drand48();
    return -log(u) / lambda;
}

typedef struct {
    const char *fitness;
    const char *gene_exp;
    const char *selection;
    const char *sequences;
    const char *rho;        /* only used with SAVE_RHO */
} OutputFiles;

/* par = eta (activation models) or ec (dimer models) */
static void evolve(double T, double alpha, double Npop, double d0, double epsilon, double offset,
                   double par, double fitLevel, const OutputFiles *files)
{
    FILE *f_fitness_out   = xfopen(files->fitness, "w");
    FILE *f_g_out         = xfopen(files->gene_exp, "w");
    FILE *f_selection_out = xfopen(files->selection, "w");
    FILE *f_sequences_out = xfopen(files->sequences, "w");
#ifdef SAVE_RHO
    FILE *f_rho_out       = xfopen(files->rho, "w");
#endif

    int mutation[2];                 /* where on the CRE, old letter */
    long double s, f0, f1, pfix;
    double rho[NE][NT];              /* regulatory input of each TF in each environment */
    double g[NE];                    /* gene expression in each environment */

    double tau;
    double lambda = Npop * LX;       /* time unit = 1/u */

    for (int j = 0; j < NE; j++) g[j] = 0.0;

    tau = 0.0;

    run_network(rho, g, d0, epsilon, offset, par);
    f0 = fitness(alpha, g);

#ifdef SAVE_RHO
    print_rho(f_rho_out, tau, rho);
#endif
    print_fitness(f_fitness_out, tau, f0);
    print_sequences(f_sequences_out);
    print_gene_expression(f_g_out, tau, g);

    while ((tau < T) && (f0 < fitLevel)) {

        tau += rand_exp(lambda);

        propose_mutation(mutation);

        run_network(rho, g, d0, epsilon, offset, par);
        f1 = fitness(alpha, g);

        if (f0 == 0.0) f0 = 0.000000000000001;   /* avoid division by zero */
        s = (f1 - f0) / f0;

        if (s == 0) {
            pfix = 1.0 / Npop;
        } else {
            pfix = (1.0 - exp(-2.0 * s)) / (1.0 - exp(-2.0 * Npop * s));
        }

        double u = drand48();

        if (u < pfix) {
            f0 = f1;   /* the mutation fixed */
#ifndef SAVE_FINAL_ONLY
#  ifndef SAVE_FITNESS_ONLY
            print_gene_expression(f_g_out, tau, g);
#    ifdef SAVE_RHO
            print_rho(f_rho_out, tau, rho);
#    endif
#  endif
            print_fitness(f_fitness_out, tau, f0);
#  ifndef SAVE_FITNESS_ONLY
            print_sequences(f_sequences_out);
            print_selection(f_selection_out, tau, Npop * s);
#  endif
#endif
        } else {
            reject_mutation(mutation);
#if defined(SAVE_ALL_SELECTION) && !defined(SAVE_FITNESS_ONLY)
            print_selection(f_selection_out, tau, Npop * s);
#endif
        }
    }

#ifdef SAVE_FINAL_ONLY
    print_fitness(f_fitness_out, tau, f0);
    print_sequences(f_sequences_out);
    print_gene_expression(f_g_out, tau, g);
#endif

    fclose(f_fitness_out);
    fclose(f_g_out);
    fclose(f_selection_out);
    fclose(f_sequences_out);
#ifdef SAVE_RHO
    fclose(f_rho_out);
#endif
}

#endif /* EVOLVE_H */
