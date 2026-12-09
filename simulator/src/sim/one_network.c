/*
 * one_network.c -- evolve one CRE under one set of parameters until it first
 * reaches fitness fitLevel (or time T) and write the trajectory.
 *
 * Build:  make -C src MODEL=activation LC=8 NT=4          (see src/Makefile)
 * Run:    build/grn_activation_LC8_LX256_NT4 \
 *             T alpha Npop delta eps mu PAR cmax R fitLevel index seed outdir seqdir
 *
 *   T         maximal simulated time, in units of 1/u (u = mutation rate per bp)
 *   alpha     selection strength
 *   Npop      population size N
 *   delta     steepness of the activation nonlinearity (1e7 ~ sharp threshold)
 *   eps       mismatch energy (k_B T)
 *   mu        activation threshold
 *   PAR       eta (synergy exponent; MODEL=activation)  or  ec (dimer energy; MODEL=dimer_*)
 *   cmax      maximal TF concentration
 *   R         log10(cmax/cmin)
 *   fitLevel  stop at the first time fitness >= fitLevel (use 2 to run until T)
 *   index     replicate index: selects <seqdir>/sequencesStart_<index>.dat and
 *             names the output files; index 0 also writes params.txt
 *   seed      random seed (the original cluster runs used the SLURM array task id)
 *   outdir    output folder (sub-folders fitness/ gene_exp/ selection/ sequences/
 *             [rho/] are created if missing)
 *   seqdir    folder holding the start sequences
 *
 * Environments: cognate TF 0 is absent (cmin) in the OFF environment and
 * present (cmax) in the ON environment; every other TF is present in the OFF
 * and absent in the ON environment. Target expression is 0 (OFF) and 1 (ON).
 */
#include "grn_common.h"

#if defined(MODEL_ACTIVATION)
#  include "gpmap_activation.h"
#  define PAR_NAME "eta"
#  define PARAMS_NOTE ""
#elif defined(MODEL_DIMER_APPROX)
#  include "gpmap_dimer.h"
#  define PAR_NAME "ec"
#  define PARAMS_NOTE " \n Ec << mu-eps approximation used in calculating rho"
#elif defined(MODEL_DIMER_FULL)
#  include "gpmap_dimer.h"
#  define PAR_NAME "ec"
#  define PARAMS_NOTE " \n full equation of dimer binding used in calculating rho"
#else
#  error "Define MODEL_ACTIVATION, MODEL_DIMER_APPROX or MODEL_DIMER_FULL (see src/Makefile)"
#endif

#include "evolve.h"

int main(int argc, char *argv[])
{
    if (argc != 15) {
        fprintf(stderr,
                "usage: %s T alpha Npop delta eps mu %s cmax R fitLevel index seed outdir seqdir\n",
                argv[0], PAR_NAME);
        return EXIT_FAILURE;
    }

    double T        = atof(argv[1]);
    double alpha    = atof(argv[2]);
    double Npop     = atof(argv[3]);
    double d0       = atof(argv[4]);
    double epsilon  = atof(argv[5]);
    double offset   = atof(argv[6]);
    double par      = atof(argv[7]);   /* eta or ec */
    double cmax     = atof(argv[8]);
    double R        = atof(argv[9]);
    double fitLevel = atof(argv[10]);
    int    ss       = atoi(argv[11]);
    int    seed     = atoi(argv[12]);
    const char *outdir = argv[13];
    const char *seqdir = argv[14];

#ifdef LEGACY_SEED_MINUS_EC
    /* the original MODEL_DIMER_APPROX runs seeded with (seed - ec) */
    srand((unsigned)(seed - par));
    srand48((long)(seed - par));
#else
    srand(seed);
    srand48(seed);
#endif

    /* environments: ONLY WORKS FOR 2 ENVIRONMENTS */
    double cmin = cmax * pow(10.0, -R);

    input_table[0][0] = cmin;   /* cognate TF: absent in OFF, present in ON */
    input_table[0][1] = cmax;
    for (int i = 1; i < NT; i++) {   /* non-cognate TFs: present in OFF, absent in ON */
        input_table[i][0] = cmax;
        input_table[i][1] = cmin;
    }

    desired_output[0] = 0.0;
    desired_output[1] = 1.0;

    /* output folders */
    const char *subdirs[] = {"fitness", "gene_exp", "selection", "sequences", "rho"};
    for (int i = 0; i < 5; i++) {
#ifndef SAVE_RHO
        if (i == 4) break;
#endif
        size_t n = strlen(outdir) + 32;
        char *d = malloc(n);
        if (!d) die("out of memory", NULL);
        snprintf(d, n, "%s/%s", outdir, subdirs[i]);
        mkdir_p(d);
        free(d);
    }

    if (ss == 0) {
        size_t n = strlen(outdir) + 32;
        char *f0 = malloc(n);
        if (!f0) die("out of memory", NULL);
        snprintf(f0, n, "%s/params.txt", outdir);
        FILE *p = xfopen(f0, "w");
        fprintf(p,
                "T\t%lf\n alpha\t%lf\n Npop\t%lf\n d0\t%lf\n eps\t%lf\n offset\t%lf\n " PAR_NAME
                "\t%lf\n R\t%lf\n motif length \t%d\n num of TFs \t%d\n num of env \t%d\n promoter length \t%d\n"
                " cmin cmax \n %.15lf %.15lf" PARAMS_NOTE,
                T, alpha, Npop, d0, epsilon, offset, par, R, LC, NT, NE, LX, cmin, cmax);
        fclose(p);
        free(f0);
    }

    /* read in the start sequences so that every parameter set uses the same ensemble */
    size_t nseq = strlen(seqdir) + 48;
    char *fInitSeq = malloc(nseq);
    if (!fInitSeq) die("out of memory", NULL);
    snprintf(fInitSeq, nseq, "%s/sequencesStart_%d.dat", seqdir, ss);
    read_initial_sequences(fInitSeq);
    free(fInitSeq);

    OutputFiles files;
    files.fitness   = out_path(outdir, "fitness",   "out_fitness",      ss);
    files.gene_exp  = out_path(outdir, "gene_exp",  "out_output_table", ss);
    files.selection = out_path(outdir, "selection", "out_selection",    ss);
    files.sequences = out_path(outdir, "sequences", "out_sequence",     ss);
    files.rho       = out_path(outdir, "rho",       "out_rho",          ss);

    evolve(T, alpha, Npop, d0, epsilon, offset, par, fitLevel, &files);

    return EXIT_SUCCESS;
}
