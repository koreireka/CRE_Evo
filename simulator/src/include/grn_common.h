/*
 * grn_common.h -- shared state, I/O helpers and output writers.
 *
 * Compile-time parameters (pass with -D, see src/Makefile):
 *   LC  length of the TF binding motif (for dimer models: length of the
 *       whole compound site, i.e. both half-sites)
 *   LX  length of the cis-regulatory element (CRE)
 *   NT  total number of TFs: TF 0 is the cognate TF, TFs 1..NT-1 are
 *       non-cognate ("crosstalk") TFs
 *   NE  number of environments (only NE=2 is implemented: ON and OFF)
 *
 * Letters are stored as 0..3 (A,C,G,T).
 */
#ifndef GRN_COMMON_H
#define GRN_COMMON_H

#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <sys/types.h>

#if !defined(LC) || !defined(LX) || !defined(NT)
#error "Define LC, LX and NT at compile time, e.g. -DLC=8 -DLX=256 -DNT=4 (see src/Makefile)"
#endif
#ifndef NE
#define NE 2
#endif
#if NE != 2
#error "Only NE=2 environments (one ON, one OFF) are implemented"
#endif

/* ---- global state (single CRE; this code only works for one gene) ---- */
double input_table[NT][NE];   /* concentration of TF k in environment j */
double desired_output[NE];    /* target expression in each environment  */
char   C[NT][LC];             /* TF motifs (consensus sequences)        */
char   X[LX];                 /* the CRE                                */

/* ------------------------------------------------------------------ */
/*  Error handling and file helpers                                   */
/* ------------------------------------------------------------------ */

static void die(const char *msg, const char *arg)
{
    if (arg) fprintf(stderr, "error: %s: %s\n", msg, arg);
    else     fprintf(stderr, "error: %s\n", msg);
    exit(EXIT_FAILURE);
}

static FILE *xfopen(const char *path, const char *mode)
{
    FILE *f = fopen(path, mode);
    if (!f) die("cannot open file", path);
    return f;
}

/* mkdir -p */
static void mkdir_p(const char *path)
{
    char *tmp = strdup(path);
    if (!tmp) die("out of memory", NULL);
    for (char *p = tmp + 1; *p; p++) {
        if (*p == '/') {
            *p = '\0';
            if (mkdir(tmp, 0777) != 0 && errno != EEXIST) die("cannot create directory", tmp);
            *p = '/';
        }
    }
    if (mkdir(tmp, 0777) != 0 && errno != EEXIST) die("cannot create directory", tmp);
    free(tmp);
}

/* returns a malloc'ed string "<dir>/<subdir>/<prefix><index>.dat" */
static char *out_path(const char *dir, const char *subdir, const char *prefix, int index)
{
    size_t n = strlen(dir) + strlen(subdir) + strlen(prefix) + 48;
    char *s = malloc(n);
    if (!s) die("out of memory", NULL);
    snprintf(s, n, "%s/%s/%s%d.dat", dir, subdir, prefix, index);
    return s;
}

/* ------------------------------------------------------------------ */
/*  Reading the initial motifs + CRE                                  */
/* ------------------------------------------------------------------ */

/* File format (written by tools/generate_start_sequences):
 *   NT motifs of LC digits each, then the CRE of LX digits (single line,
 *   whitespace between motifs). */
static void read_initial_sequences(const char *fname)
{
    FILE *f = xfopen(fname, "r");

    /* "%1hhd" (not "%1d"): the target is a char, not an int. */
    for (int i = 0; i < NT; i++)
        for (int j = 0; j < LC; j++)
            if (fscanf(f, "%1hhd ", &C[i][j]) != 1) die("malformed start-sequence file (motifs)", fname);

    for (int j = 0; j < LX; j++)
        if (fscanf(f, "%1hhd ", &X[j]) != 1) die("malformed start-sequence file (CRE)", fname);

    fclose(f);
}

/* ------------------------------------------------------------------ */
/*  Output writers (formats are relied upon by the analysis notebooks) */
/* ------------------------------------------------------------------ */

#ifdef SAVE_RHO
static void print_rho(FILE *out, double t, double rho[NE][NT])
{
    fprintf(out, "%.10lf ", t);
    for (int i = 0; i < NE; i++)
        for (int j = 0; j < NT; j++)
            fprintf(out, "%.10lf ", rho[i][j]);
    fprintf(out, "\n");
}
#endif

static void print_gene_expression(FILE *out, double t, double g[NE])
{
    fprintf(out, "%.10lf ", t);
    for (int j = 0; j < NE; j++) fprintf(out, "%.10lf ", g[j]);
    fprintf(out, "\n");
}

static void print_fitness(FILE *out, double t, double f)
{
    fprintf(out, "%.10lf %.15lf", t, f);
    fprintf(out, "\n");
}

static void __attribute__((unused)) print_selection(FILE *out, double t, long double s)
{
    fprintf(out, "%lf %.15Lf", t, s);
    fprintf(out, "\n");
}

static void print_sequences(FILE *out)
{
    for (int i = 0; i < NT; i++) {                 /* TF motifs */
        for (int j = 0; j < LC; j++) fprintf(out, "%d", C[i][j]);
        fprintf(out, " ");
    }
    for (int j = 0; j < LX; j++) fprintf(out, "%d", X[j]);   /* CRE */
    fprintf(out, " ");
    fprintf(out, "\n");
}

#endif /* GRN_COMMON_H */
