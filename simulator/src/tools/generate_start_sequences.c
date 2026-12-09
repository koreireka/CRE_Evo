/*
 * generate_start_sequences.c -- draw the ensemble of random start sequences
 * (one CRE and NT TF motifs each) that all parameter sets share.
 *
 * Usage:
 *   generate_start_sequences LC LX NT outdir [--homodimer] [--count N] [--seed S]
 *
 *   LC          motif length (for dimer models: length of the compound site)
 *   LX          CRE length
 *   NT          number of TFs (1 cognate + NT-1 non-cognate)
 *   outdir      written as <outdir>/sequencesStart_<i>.dat, i = 0 .. count-1
 *   --homodimer the second half of every motif is a copy of the first half
 *   --count N   number of start sequences (default 100)
 *   --seed S    seed rand() with S. Without it rand() keeps its default seed,
 *               which is what the original runs did: the sequences are then the
 *               same on every glibc/Linux system, but NOT on other platforms
 *               (e.g. macOS), whose rand() differs. For a platform-independent
 *               ensemble use the start sequences shipped in the repository.
 *
 * Motifs are drawn so that any two differ in at least 3 positions (naive
 * rejection: no two motifs may match in >= 4 positions of the first half /
 * the whole motif).
 */
#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

static void die(const char *msg, const char *arg)
{
    fprintf(stderr, "error: %s%s%s\n", msg, arg ? ": " : "", arg ? arg : "");
    exit(EXIT_FAILURE);
}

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

static int LCtot, LX, NT, LCgen, homodimer;
static char *C;   /* NT x LCtot */
static char *X;   /* LX         */

static int number_of_matches(const char *c1, const char *c2)
{
    int res = 0;
    for (int i = 0; i < LCgen; i++)
        if (c1[i] == c2[i]) res++;
    return res;
}

static void initialize_sequences(void)
{
    for (int j = 0; j < LX; j++) X[j] = rand() % 4;

    for (int i = 0; i < NT; i++) {
        int success = 0;
        while (!success) {
            char *test = malloc(LCgen);
            if (!test) die("out of memory", NULL);
            for (int j = 0; j < LCgen; j++) test[j] = rand() % 4;

            int valid = 1;
            for (int ii = 0; ii < i; ii++) {
                if (number_of_matches(&C[ii * LCtot], test) >= 4) { valid = 0; break; }
            }
            if (valid) {
                success = 1;
                for (int j = 0; j < LCgen; j++) {
                    C[i * LCtot + j] = test[j];
                    if (homodimer) C[i * LCtot + j + LCgen] = test[j];
                }
            }
            free(test);
        }
    }
}

static void print_sequences(FILE *out)
{
    for (int i = 0; i < NT; i++) {
        for (int j = 0; j < LCtot; j++) fprintf(out, "%d", C[i * LCtot + j]);
        fprintf(out, " ");
    }
    for (int j = 0; j < LX; j++) fprintf(out, "%d", X[j]);
    fprintf(out, " ");
    fprintf(out, "\n");
}

int main(int argc, char *argv[])
{
    if (argc < 5) {
        fprintf(stderr, "usage: %s LC LX NT outdir [--homodimer] [--count N] [--seed S]\n", argv[0]);
        return EXIT_FAILURE;
    }

    LCtot = atoi(argv[1]);
    LX    = atoi(argv[2]);
    NT    = atoi(argv[3]);
    const char *outdir = argv[4];
    int count = 100;
    homodimer = 0;

    for (int a = 5; a < argc; a++) {
        if (!strcmp(argv[a], "--homodimer")) homodimer = 1;
        else if (!strcmp(argv[a], "--count") && a + 1 < argc) count = atoi(argv[++a]);
        else if (!strcmp(argv[a], "--seed") && a + 1 < argc) srand((unsigned)atoi(argv[++a]));
        else die("unknown or incomplete option", argv[a]);
    }

    if (LCtot <= 0 || LX < LCtot || NT <= 0 || count <= 0) die("invalid LC/LX/NT/count", NULL);
    if (homodimer && (LCtot % 2)) die("--homodimer needs an even motif length", NULL);
    LCgen = homodimer ? LCtot / 2 : LCtot;

    C = malloc((size_t)NT * LCtot);
    X = malloc(LX);
    if (!C || !X) die("out of memory", NULL);

    mkdir_p(outdir);

    for (int i = 0; i < count; i++) {
        size_t n = strlen(outdir) + 48;
        char *fname = malloc(n);
        if (!fname) die("out of memory", NULL);
        snprintf(fname, n, "%s/sequencesStart_%d.dat", outdir, i);

        FILE *out = fopen(fname, "w");
        if (!out) die("cannot open file", fname);

        initialize_sequences();
        print_sequences(out);

        fclose(out);
        free(fname);
    }

    free(C);
    free(X);
    return EXIT_SUCCESS;
}
