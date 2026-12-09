/*
 * neutral_sampler.c -- regulatory input of random (neutral) CREs.
 *
 * Draws random CREs (every base uniform) and, for each, sums the occupancy of all windows
 * for the cognate TF and for the NT-1 noncognate TFs at the high and at the low
 * concentration (paper Eq. 1 with eta = 1):
 *
 *   rho(TF, c) = sum_windows  c / (c + exp(eps * k_window))
 *
 * Together with the environments of the model (cognate TF: cmax in ON, cmin in OFF; every
 * noncognate TF: cmax in OFF, cmin in ON) this is all that is needed for the expression
 * in both environments, hence for the fitness of a random sequence for any (mu, delta,
 * alpha), and for the (rho_ON, rho_OFF) plane of the sharp-threshold limit.
 *
 * Usage:
 *   neutral_sampler NT LC LX eps cmax R nsamples sample_seed motif_seed out.bin [NREP]
 *
 *   NT          number of TFs (1 cognate + NT-1 noncognate; NT = n + 1)
 *   LC, LX      motif and CRE length
 *   eps, cmax   mismatch energy, maximal concentration;  cmin = cmax * 10^-R
 *   sample_seed seed of the random CREs
 *   motif_seed  -1: every random CRE gets its own random set of TF motifs (the ensemble of the paper's neutral
 *               distributions, and what the replicates of the simulations sample: every replicate starts from
 *               its own motifs). >= 0: one fixed motif set, seeded by this value (use the same value in all parallel
 *               jobs). The mismatch distribution of one TF does not depend on its motif, but the joint distribution
 *               of the TFs does (overlapping windows), and a single motif set can bias the far tail of the fitness
 *               distribution by a factor ~2 (the tail near fitness 1 is what D_fit measures).
 *               -2: as -1, but a motif that agrees with an earlier one at >= 4 positions is redrawn, exactly as
 *               tools/generate_start_sequences does for the start sequences of the simulations. (Checked: D* of
 *               the sharp-threshold limit changes by <= 0.01 bits for n = 3, 8 and l = 6, 8, 12, i.e. not
 *               measurably; -1 is the default.)
 *   out.bin     nsamples records of 4 float32:
 *               cognate@cmax, cognate@cmin, sum(noncognate)@cmax, sum(noncognate)@cmin
 *   NREP        (optional, default 0) number of repressors among the NT-1 other TFs (TFs 1..NREP, as in the
 *               NREP compile switch of the simulator). With NREP > 0 the records have 6 float32 and the
 *               repressors are split off from the noncognate TFs:
 *               cognate@cmax, cognate@cmin, sum(noncognate)@cmax, sum(noncognate)@cmin,
 *               sum(repressors)@cmax, sum(repressors)@cmin
 *
 * Example (n = 8, l = 6, 1e7 sequences):
 *   neutral_sampler 9 6 256 3 3.2 2 10000000 1 7 neutral.bin
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#define MAXLC 16
#define MAXNT 64

static uint64_t s[4];

static uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }

static uint64_t next(void)   /* xoshiro256** */
{
    uint64_t r = rotl(s[1] * 5, 7) * 9, t = s[1] << 17;
    s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45);
    return r;
}

static void seed_rng(uint64_t seed)   /* splitmix64 */
{
    for (int i = 0; i < 4; i++) {
        uint64_t z = (seed += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        s[i] = z ^ (z >> 31);
    }
}

int main(int argc, char **argv)
{
    if (argc != 11 && argc != 12) {
        fprintf(stderr, "usage: %s NT LC LX eps cmax R nsamples sample_seed motif_seed out.bin [NREP]\n", argv[0]);
        return 1;
    }
    int nrep = (argc == 12) ? atoi(argv[11]) : 0;
    const int W = nrep > 0 ? 6 : 4;   /* floats per record */
    int NT = atoi(argv[1]), LC = atoi(argv[2]), LX = atoi(argv[3]);
    double eps = atof(argv[4]), cmax = atof(argv[5]), R = atof(argv[6]);
    long ns = atol(argv[7]);
    uint64_t sample_seed = strtoull(argv[8], NULL, 10);
    const long long mseed_arg = strtoll(argv[9], NULL, 10);
    const int per_sample_motifs = (mseed_arg == -1) ? 1 : (mseed_arg == -2) ? 2 : 0;   /* 2: with the generator's rejection rule */
    uint64_t motif_seed = per_sample_motifs ? 0 : strtoull(argv[9], NULL, 10);
    if (nrep < 0 || nrep > NT - 1 || NT < 1 || NT > MAXNT || LC < 1 || LC > MAXLC || LX < LC || LX > 4096) { fprintf(stderr, "bad sizes\n"); return 1; }

    double cmin = cmax * pow(10.0, -R);
    double occ_hi[MAXLC + 1], occ_lo[MAXLC + 1];
    for (int k = 0; k <= LC; k++) {
        double K = exp(eps * k);
        occ_hi[k] = cmax / (cmax + K);
        occ_lo[k] = cmin / (cmin + K);
    }

    char motif[MAXNT][MAXLC];
    seed_rng(motif_seed);
    for (int i = 0; i < NT; i++)
        for (int j = 0; j < LC; j++) motif[i][j] = next() & 3;

    FILE *out = fopen(argv[10], "wb");
    if (!out) { perror(argv[10]); return 1; }

    seed_rng(sample_seed);
    char *x = malloc(LX);
    const long CH = 65536;
    float *buf = malloc(sizeof(float) * W * CH);
    long nb = 0;
    for (long n = 0; n < ns; n++) {
        if (per_sample_motifs)
            for (int i = 0; i < NT; i++)
                for (;;) {
                    for (int j = 0; j < LC; j++) motif[i][j] = next() & 3;
                    if (per_sample_motifs == 1) break;
                    int ok = 1;   /* as tools/generate_start_sequences: redraw a motif that agrees with an earlier one at >= 4 positions */
                    for (int ii = 0; ii < i && ok; ii++) {
                        int m = 0;
                        for (int j = 0; j < LC; j++) m += (motif[ii][j] == motif[i][j]);
                        if (m >= 4) ok = 0;
                    }
                    if (ok) break;
                }
        for (int i = 0; i < LX; i += 32) {
            uint64_t r = next();
            for (int j = 0; j < 32 && i + j < LX; j++) { x[i + j] = r & 3; r >>= 2; }
        }
        double cog_hi = 0, cog_lo = 0, nc_hi = 0, nc_lo = 0, rp_hi = 0, rp_lo = 0;
        for (int t = 0; t < NT; t++) {
            double hi = 0, lo = 0;
            for (int w = 0; w + LC <= LX; w++) {
                int k = 0;
                for (int j = 0; j < LC; j++) k += (x[w + j] != motif[t][j]);
                hi += occ_hi[k];
                lo += occ_lo[k];
            }
            if (t == 0) { cog_hi = hi; cog_lo = lo; }
            else if (t <= nrep) { rp_hi += hi; rp_lo += lo; }
            else { nc_hi += hi; nc_lo += lo; }
        }
        float *rec = buf + (size_t)W * nb;
        rec[0] = (float)cog_hi; rec[1] = (float)cog_lo; rec[2] = (float)nc_hi; rec[3] = (float)nc_lo;
        if (W == 6) { rec[4] = (float)rp_hi; rec[5] = (float)rp_lo; }
        if (++nb == CH) { fwrite(buf, sizeof(float) * W, nb, out); nb = 0; }
    }
    if (nb) fwrite(buf, sizeof(float) * W, nb, out);
    fclose(out);
    return 0;
}
