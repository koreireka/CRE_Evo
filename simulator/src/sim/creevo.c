/*
 * creevo.c -- evolve one CRE under one set of parameters until it first
 * reaches fitness fitLevel (or time T) and write the trajectory.
 *
 * Build:  make -C src MODEL=activation LC=8 NT=4          (see src/Makefile)
 * Run:    build/creevo_activation_l8_L256_NT4 \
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
 *   index     replicate index: selects <seqdir>/start_<index>.dat and
 *             names the output files; index 0 also writes params.txt
 *   seed      random seed (the workflows use the line number of the parameter table)
 *   outdir    output folder (sub-folders fitness/ expression/ selection/ sequences/
 *             [rho/] are created if missing)
 *   seqdir    folder holding the start sequences
 *
 * Environments: cognate TF 0 is absent (cmin) in the OFF environment and
 * present (cmax) in the ON environment; every other TF is present in the OFF
 * and absent in the ON environment. Target expression is 0 (OFF) and 1 (ON).
 */
#include "common.h"

#if defined(MODEL_ACTIVATION)
#  include "gpmap_activation.h"
#  define PAR_NAME "eta"
#  define MODEL_NAME "activation"
#elif defined(MODEL_DIMER_APPROX)
#  include "gpmap_dimer.h"
#  define PAR_NAME "ec"
#  define MODEL_NAME "dimer_approx"
#elif defined(MODEL_DIMER_FULL)
#  include "gpmap_dimer.h"
#  define PAR_NAME "ec"
#  define MODEL_NAME "dimer_full"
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

    srand(seed);
    srand48(seed);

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
    const char *subdirs[] = {"fitness", "expression", "selection", "sequences", "rho"};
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
                "# parameters shared by all replicates in this folder (replicate i: files <name>_<i>.dat)\n"
                "model\t%s\nT\t%g\nalpha\t%g\nNpop\t%g\ndelta\t%g\neps\t%g\nmu\t%g\n%s\t%g\n"
                "R\t%g\ncmin\t%.15g\ncmax\t%.15g\nl\t%d\nNT\t%d\nNREP\t%d\nNE\t%d\nLX\t%d\n"
                "# fitness/     time, fitness (start and every fixation)\n"
                "# expression/  time, g(OFF), g(ON)\n"
                "# selection/   time, N*s of the fixed mutation\n"
                "# sequences/   the NT motifs, then the CRE, as strings of digits 0-3 (start and every fixation)\n",
                MODEL_NAME, T, alpha, Npop, d0, epsilon, offset, PAR_NAME, par, R, cmin, cmax, LC, NT, NREP, NE, LX);
        fclose(p);
        free(f0);
    }

    /* read in the start sequences so that every parameter set uses the same ensemble */
    size_t nseq = strlen(seqdir) + 48;
    char *fInitSeq = malloc(nseq);
    if (!fInitSeq) die("out of memory", NULL);
    snprintf(fInitSeq, nseq, "%s/start_%d.dat", seqdir, ss);
    read_initial_sequences(fInitSeq);
    free(fInitSeq);

    OutputFiles files;
    files.fitness    = out_path(outdir, "fitness",    "fitness",    ss);
    files.expression = out_path(outdir, "expression", "expression", ss);
    files.selection  = out_path(outdir, "selection",  "selection",  ss);
    files.sequences  = out_path(outdir, "sequences",  "sequence",   ss);
    files.rho        = out_path(outdir, "rho",        "rho",        ss);

    evolve(T, alpha, Npop, d0, epsilon, offset, par, fitLevel, &files);

    return EXIT_SUCCESS;
}
