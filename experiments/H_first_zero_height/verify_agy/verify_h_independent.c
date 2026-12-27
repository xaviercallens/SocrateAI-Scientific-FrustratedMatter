/*
 * Independent SIMD-batched C verifier for Track H (Task H(c)):
 *  - Own brute-force r_3(0..10000) and own xoshiro256** PRNG (seeded via splitmix64).
 *  - B = 16 Structure-of-Arrays (SoA) AVX2 vectorization across Monte Carlo samples.
 *  - Evaluates K = 2,000,000 (>= 2e6) uniform random phase vectors on T^1229 (N = 10,000) for:
 *      1. Plain MC P(|F_1.75| < r) and E[|F'|^2 | |F| < r] at r = 0.12, 0.08, 0.06 & producer level curves;
 *      2. Plain MC P(|F_1.80| < r) and E[|F'|^2 | |F| < r] at r = 0.12, 0.08, 0.05704105 & producer level curves;
 *      3. Independent Jessen total zero density on [1.55, 1.93] (and [1.55, 2.30]) via central finite
 *         differences of E[log |F_sigma|] at h = 0.005 and h = 0.002 (plus exact Re(F'/F)/(2*pi)).
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846264338327950288
#endif

#define N_MAX 10000
#define BATCH 16
#define TAB_BITS 16
#define TAB_SIZE (1 << TAB_BITS)
#define TAB_MASK (TAB_SIZE - 1)

static uint64_t rng_s[4];

static uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static void rng_seed(uint64_t seed) {
    uint64_t x = seed;
    for (int i = 0; i < 4; i++) rng_s[i] = splitmix64(&x);
}

static inline uint64_t rotl(const uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}

static inline uint64_t rng_u64(void) {
    const uint64_t result = rotl(rng_s[1] * 5, 7) * 9;
    const uint64_t t = rng_s[1] << 17;
    rng_s[2] ^= rng_s[0];
    rng_s[3] ^= rng_s[1];
    rng_s[1] ^= rng_s[2];
    rng_s[0] ^= rng_s[3];
    rng_s[2] ^= t;
    rng_s[3] = rotl(rng_s[3], 45);
    return result;
}

static inline double rng_f64(void) {
    return (double)(rng_u64() >> 11) * 0x1.0p-53;
}

static double cos_tab[TAB_SIZE];
static double sin_tab[TAB_SIZE];

static void init_sincos_table(void) {
    for (int i = 0; i < TAB_SIZE; i++) {
        double th = (2.0 * M_PI * (double)i) / (double)TAB_SIZE;
        cos_tab[i] = cos(th);
        sin_tab[i] = sin(th);
    }
}

static inline void unit_exp_neg2pi_i(double u, double *out_re, double *out_im) {
    double scaled = u * (double)TAB_SIZE;
    int idx = (int)(scaled + 0.5);
    double d = (scaled - (double)idx) * (2.0 * M_PI / (double)TAB_SIZE);
    idx &= TAB_MASK;
    double c0 = cos_tab[idx], s0 = sin_tab[idx];
    double d2 = d * d;
    double cd = 1.0 - 0.5 * d2;
    double sd = d * (1.0 - (1.0 / 6.0) * d2);
    *out_re = c0 * cd - s0 * sd;
    *out_im = -(s0 * cd + c0 * sd);
}

static int r3[N_MAX + 1];
static int spf[N_MAX + 1];
static int primes[1300];
static int n_primes = 0;
static int nz_list[N_MAX + 1];
static int n_nz = 0;

typedef struct { int n, q, p; } CompStep;
static CompStep comp_steps[N_MAX + 1];
static int n_comp = 0;

static double ur[N_MAX + 1][BATCH] __attribute__((aligned(64)));
static double ui[N_MAX + 1][BATCH] __attribute__((aligned(64)));

static void init_number_theory(void) {
    init_sincos_table();
    rng_seed(99991ULL);
    double max_err = 0.0;
    for (int i = 0; i < 100000; i++) {
        double u = rng_f64();
        double cr, ci;
        unit_exp_neg2pi_i(u, &cr, &ci);
        double er = fabs(cr - cos(2.0 * M_PI * u));
        double ei = fabs(ci - (-sin(2.0 * M_PI * u)));
        if (er > max_err) max_err = er;
        if (ei > max_err) max_err = ei;
    }
    printf("sincos self-check over 100,000 random angles: max |err| = %.3e\n", max_err);
    if (max_err > 1e-14) exit(2);

    for (int i = 0; i <= N_MAX; i++) r3[i] = 0;
    for (int x = -100; x <= 100; x++) {
        int x2 = x * x;
        for (int y = -100; y <= 100; y++) {
            int xy2 = x2 + y * y;
            if (xy2 > N_MAX) continue;
            for (int z = -100; z <= 100; z++) {
                int s = xy2 + z * z;
                if (s <= N_MAX) r3[s]++;
            }
        }
    }
    long sum_r3 = 0, mom_r3 = 0;
    for (int n = 1; n <= N_MAX; n++) {
        sum_r3 += r3[n];
        mom_r3 += (long)n * r3[n];
        if (n >= 2 && r3[n] != 0) nz_list[n_nz++] = n;
    }
    printf("Independent r_3(1..6) = [%d, %d, %d, %d, %d, %d]; sum_{1..10000} r_3 = %ld, sum n*r_3 = %ld (non-zero n>=2: %d)\n",
           r3[1], r3[2], r3[3], r3[4], r3[5], r3[6], sum_r3, mom_r3, n_nz);

    for (int i = 0; i <= N_MAX; i++) spf[i] = 0;
    for (int i = 2; i <= N_MAX; i++) {
        if (spf[i] == 0) {
            spf[i] = i;
            primes[n_primes++] = i;
            for (int j = i * 2; j <= N_MAX; j += i) {
                if (spf[j] == 0) spf[j] = i;
            }
        } else if (r3[i] != 0 || i <= N_MAX / 2) {
            comp_steps[n_comp].n = i;
            comp_steps[n_comp].q = i / spf[i];
            comp_steps[n_comp].p = spf[i];
            n_comp++;
        }
    }
    for (int b = 0; b < BATCH; b++) { ur[1][b] = 1.0; ui[1][b] = 0.0; }
    printf("Primes <= %d: %d; needed composite products: %d\n", N_MAX, n_primes, n_comp);
    fflush(stdout);
}

static inline void sample_batch_phases(void) {
    for (int j = 0; j < n_primes; j++) {
        int p = primes[j];
        for (int b = 0; b < BATCH; b++) {
            unit_exp_neg2pi_i(rng_f64(), &ur[p][b], &ui[p][b]);
        }
    }
    for (int c = 0; c < n_comp; c++) {
        int n = comp_steps[c].n;
        int q = comp_steps[c].q;
        int p = comp_steps[c].p;
        const double * restrict uqr = ur[q];
        const double * restrict uqi = ui[q];
        const double * restrict upr = ur[p];
        const double * restrict upi = ui[p];
        double * restrict unr = ur[n];
        double * restrict uni = ui[n];
        for (int b = 0; b < BATCH; b++) {
            double ar = uqr[b], ai = uqi[b];
            double br = upr[b], bi = upi[b];
            unr[b] = ar * br - ai * bi;
            uni[b] = ar * bi + ai * br;
        }
    }
}

int main(void) {
    init_number_theory();
    const long K = 2000000L; /* 2e6 samples (divisible by BATCH=16) */
    const long n_batches = K / BATCH;
    rng_seed(2026122601ULL);

    /* Precompute compact weights for:
     *   0: 1.75, 1: 1.80,
     *   2: 1.545, 3: 1.550, 4: 1.555, 5: 1.548, 6: 1.552,
     *   7: 1.925, 8: 1.930, 9: 1.935, 10: 1.928, 11: 1.932,
     *  12: 2.295, 13: 2.305
     */
    const int NS = 14;
    const double sigs[14] = {
        1.750, 1.800,
        1.545, 1.550, 1.555, 1.548, 1.552,
        1.925, 1.930, 1.935, 1.928, 1.932,
        2.295, 2.305
    };
    double *ws[14];
    for (int s = 0; s < NS; s++) {
        ws[s] = (double *)malloc(n_nz * sizeof(double));
        for (int idx = 0; idx < n_nz; idx++) {
            int n = nz_list[idx];
            double sgn = (n % 2 == 0) ? 1.0 : -1.0;
            ws[s][idx] = sgn * (double)r3[n] * pow((double)n, -sigs[s]);
        }
    }
    double *wl_175 = (double *)malloc(n_nz * sizeof(double));
    double *wl_180 = (double *)malloc(n_nz * sizeof(double));
    double *wl_155 = (double *)malloc(n_nz * sizeof(double));
    double *wl_193 = (double *)malloc(n_nz * sizeof(double));
    for (int idx = 0; idx < n_nz; idx++) {
        double ln_n = log((double)nz_list[idx]);
        wl_175[idx] = ws[0][idx] * ln_n;
        wl_180[idx] = ws[1][idx] * ln_n;
        wl_155[idx] = -ws[3][idx] * ln_n;
        wl_193[idx] = -ws[8][idx] * ln_n;
    }

    const double thrs_175[15] = {
        2.684936, 2.895851, 2.829732,
        0.9309276, 1.002473, 1.036453,
        0.3058506, 0.3613493, 0.3624484,
        0.1339371612434918, 0.13936771906593523, 0.13614638623720507,
        0.12, 0.08, 0.06
    };
    const char *lbl_175[15] = {
        "seed1 L1 (prod -1.0000)", "seed2 L1 (prod -1.0000)", "seed3 L1 (prod -1.0000)",
        "seed1 L2 (prod -2.0000)", "seed2 L2 (prod -2.0000)", "seed3 L2 (prod -2.0000)",
        "seed1 L3 (prod -3.0000)", "seed2 L3 (prod -3.0000)", "seed3 L3 (prod -3.0000)",
        "seed1 rfin (prod -3.7156)", "seed2 rfin (prod -3.8477)", "seed3 rfin (prod -3.8601)",
        "VERIFIER TARGET r=0.12", "near-zero check r=0.08", "near-zero check r=0.06"
    };
    const double thrs_180[18] = {
        2.755998, 2.950896, 2.857255,
        1.155904, 1.243335, 1.173779,
        0.4962748, 0.5250091, 0.4963291,
        0.1743598, 0.1945070, 0.1929784,
        0.13244869619137814, 0.1375517593708108, 0.13447381155161628,
        0.12, 0.08, 0.05704105
    };
    const char *lbl_180[18] = {
        "seed1 L1 (prod -1.0000)", "seed2 L1 (prod -1.0000)", "seed3 L1 (prod -1.0000)",
        "seed1 L2 (prod -2.0000)", "seed2 L2 (prod -2.0000)", "seed3 L2 (prod -2.0000)",
        "seed1 L3 (prod -3.0000)", "seed2 L3 (prod -3.0000)", "seed3 L3 (prod -3.0000)",
        "seed1 L4 (prod -4.0000)", "seed2 L4 (prod -4.0000)", "seed3 L4 (prod -4.0000)",
        "seed1 rfin (prod -4.2518)", "seed2 rfin (prod -4.3147)", "seed3 rfin (prod -4.3449)",
        "VERIFIER TARGET r=0.12", "near-zero check r=0.08", "seed1 R2-L5 (prod -5.0000)"
    };

    double thr2_175[15], thr2_180[18];
    for (int t = 0; t < 15; t++) thr2_175[t] = thrs_175[t] * thrs_175[t];
    for (int t = 0; t < 18; t++) thr2_180[t] = thrs_180[t] * thrs_180[t];

    long cnt175[15] = {0}, cnt180[18] = {0};
    double sfp2_175[15] = {0}, sfp4_175[15] = {0};
    double sfp2_180[18] = {0}, sfp4_180[18] = {0};
    double sum_mod175 = 0.0, sum_mod180 = 0.0;

    /* Jessen accumulators (run over first 1,000,000 samples = 62,500 batches to save 50% dot-product work) */
    const long jessen_batches = 1000000L / BATCH;
    const long KJ = jessen_batches * BATCH;
    double sum_phi_155 = 0.0, sum_phi_193 = 0.0;
    double sum_d155_h5 = 0.0, sum2_d155_h5 = 0.0;
    double sum_d155_h2 = 0.0, sum2_d155_h2 = 0.0;
    double sum_d193_h5 = 0.0, sum2_d193_h5 = 0.0;
    double sum_d193_h2 = 0.0, sum2_d193_h2 = 0.0;
    double sum_jes_h5 = 0.0, sum2_jes_h5 = 0.0;
    double sum_jes_h2 = 0.0, sum2_jes_h2 = 0.0;
    double sum_jes_230 = 0.0, sum2_jes_230 = 0.0;
    double sum_jes_ex = 0.0, sum2_jes_ex = 0.0;

    const double w1 = -((double)r3[1]);

    for (long bat = 0; bat < n_batches; bat++) {
        sample_batch_phases();

        double fr0[BATCH] __attribute__((aligned(64)));
        double fi0[BATCH] __attribute__((aligned(64)));
        double fr1[BATCH] __attribute__((aligned(64)));
        double fi1[BATCH] __attribute__((aligned(64)));
        for (int b = 0; b < BATCH; b++) {
            fr0[b] = w1; fi0[b] = 0.0;
            fr1[b] = w1; fi1[b] = 0.0;
        }

        if (bat < jessen_batches) {
            double frj[12][BATCH] __attribute__((aligned(64)));
            double fij[12][BATCH] __attribute__((aligned(64)));
            double dfr155[BATCH] __attribute__((aligned(64))) = {0};
            double dfi155[BATCH] __attribute__((aligned(64))) = {0};
            double dfr193[BATCH] __attribute__((aligned(64))) = {0};
            double dfi193[BATCH] __attribute__((aligned(64))) = {0};
            for (int s = 0; s < 12; s++) {
                for (int b = 0; b < BATCH; b++) { frj[s][b] = w1; fij[s][b] = 0.0; }
            }
            for (int idx = 0; idx < n_nz; idx++) {
                int n = nz_list[idx];
                const double * restrict urn = ur[n];
                const double * restrict uin = ui[n];
                double w0 = ws[0][idx], w1s = ws[1][idx];
                double wl55 = wl_155[idx], wl93 = wl_193[idx];
                for (int b = 0; b < BATCH; b++) {
                    double r_b = urn[b], i_b = uin[b];
                    fr0[b] += w0 * r_b;  fi0[b] += w0 * i_b;
                    fr1[b] += w1s * r_b; fi1[b] += w1s * i_b;
                    dfr155[b] += wl55 * r_b; dfi155[b] += wl55 * i_b;
                    dfr193[b] += wl93 * r_b; dfi193[b] += wl93 * i_b;
                }
                for (int s = 0; s < 12; s++) {
                    double ws_val = ws[s + 2][idx];
                    for (int b = 0; b < BATCH; b++) {
                        frj[s][b] += ws_val * urn[b];
                        fij[s][b] += ws_val * uin[b];
                    }
                }
            }
            for (int b = 0; b < BATCH; b++) {
                double lf[12];
                for (int s = 0; s < 12; s++) lf[s] = 0.5 * log(frj[s][b] * frj[s][b] + fij[s][b] * fij[s][b]);
                sum_phi_155 += lf[1];
                sum_phi_193 += lf[6];
                double d155_5 = (lf[2] - lf[0]) / 0.01;
                double d155_2 = (lf[4] - lf[3]) / 0.004;
                double d193_5 = (lf[7] - lf[5]) / 0.01;
                double d193_2 = (lf[9] - lf[8]) / 0.004;
                double d230_5 = (lf[11] - lf[10]) / 0.01;
                double j5 = (d193_5 - d155_5) / (2.0 * M_PI);
                double j2 = (d193_2 - d155_2) / (2.0 * M_PI);
                double j230 = (d230_5 - d155_5) / (2.0 * M_PI);
                double re55 = (dfr155[b] * frj[1][b] + dfi155[b] * fij[1][b]) / (frj[1][b] * frj[1][b] + fij[1][b] * fij[1][b]);
                double re93 = (dfr193[b] * frj[6][b] + dfi193[b] * fij[6][b]) / (frj[6][b] * frj[6][b] + fij[6][b] * fij[6][b]);
                double jex = (re93 - re55) / (2.0 * M_PI);
                sum_d155_h5 += d155_5; sum2_d155_h5 += d155_5 * d155_5;
                sum_d155_h2 += d155_2; sum2_d155_h2 += d155_2 * d155_2;
                sum_d193_h5 += d193_5; sum2_d193_h5 += d193_5 * d193_5;
                sum_d193_h2 += d193_2; sum2_d193_h2 += d193_2 * d193_2;
                sum_jes_h5 += j5; sum2_jes_h5 += j5 * j5;
                sum_jes_h2 += j2; sum2_jes_h2 += j2 * j2;
                sum_jes_230 += j230; sum2_jes_230 += j230 * j230;
                sum_jes_ex += jex; sum2_jes_ex += jex * jex;
            }
        } else {
            for (int idx = 0; idx < n_nz; idx++) {
                int n = nz_list[idx];
                const double * restrict urn = ur[n];
                const double * restrict uin = ui[n];
                double w0 = ws[0][idx], w1s = ws[1][idx];
                for (int b = 0; b < BATCH; b++) {
                    fr0[b] += w0 * urn[b];  fi0[b] += w0 * uin[b];
                    fr1[b] += w1s * urn[b]; fi1[b] += w1s * uin[b];
                }
            }
        }

        for (int b = 0; b < BATCH; b++) {
            double f2_0 = fr0[b] * fr0[b] + fi0[b] * fi0[b];
            double f2_1 = fr1[b] * fr1[b] + fi1[b] * fi1[b];
            sum_mod175 += sqrt(f2_0);
            sum_mod180 += sqrt(f2_1);

            double fp2_0 = -1.0;
            if (f2_0 < 0.04) {
                double dr = 0.0, di = 0.0;
                for (int idx = 0; idx < n_nz; idx++) {
                    int n = nz_list[idx];
                    dr += wl_175[idx] * ur[n][b];
                    di += wl_175[idx] * ui[n][b];
                }
                fp2_0 = dr * dr + di * di;
            }
            for (int t = 0; t < 15; t++) {
                if (f2_0 < thr2_175[t]) {
                    cnt175[t]++;
                    if (fp2_0 >= 0.0) { sfp2_175[t] += fp2_0; sfp4_175[t] += fp2_0 * fp2_0; }
                }
            }

            double fp2_1 = -1.0;
            if (f2_1 < 0.04) {
                double dr = 0.0, di = 0.0;
                for (int idx = 0; idx < n_nz; idx++) {
                    int n = nz_list[idx];
                    dr += wl_180[idx] * ur[n][b];
                    di += wl_180[idx] * ui[n][b];
                }
                fp2_1 = dr * dr + di * di;
            }
            for (int t = 0; t < 18; t++) {
                if (f2_1 < thr2_180[t]) {
                    cnt180[t]++;
                    if (fp2_1 >= 0.0) { sfp2_180[t] += fp2_1; sfp4_180[t] += fp2_1 * fp2_1; }
                }
            }
        }
    }

    printf("\n=== Plain Monte Carlo: sigma = 1.75, N = %d, K = %ld (mean |F| = %.5f) ===\n",
           N_MAX, K, sum_mod175 / (double)K);
    for (int t = 0; t < 15; t++) {
        double p = (double)cnt175[t] / (double)K;
        double se_p = sqrt(p * (1.0 - p) / (double)K);
        printf("  %-26s r = %.10f : hits = %7ld, P = %.6e +- %.2e, log10 P = %+.4f",
               lbl_175[t], thrs_175[t], cnt175[t], p, se_p, (cnt175[t] > 0) ? log10(p) : NAN);
        if (thrs_175[t] <= 0.20 && cnt175[t] > 1) {
            double ef2 = sfp2_175[t] / (double)cnt175[t];
            double var = sfp4_175[t] / (double)cnt175[t] - ef2 * ef2;
            double se_e = (var > 0.0) ? sqrt(var / (double)cnt175[t]) : 0.0;
            double rho = p / (M_PI * thrs_175[t] * thrs_175[t]) * ef2;
            printf(", E[|F'|^2||F|<r] = %.4f +- %.4f, log10 rho = %+.4f", ef2, se_e, log10(rho));
        }
        printf("\n");
    }

    printf("\n=== Plain Monte Carlo: sigma = 1.80, N = %d, K = %ld (mean |F| = %.5f) ===\n",
           N_MAX, K, sum_mod180 / (double)K);
    for (int t = 0; t < 18; t++) {
        double p = (double)cnt180[t] / (double)K;
        double se_p = sqrt(p * (1.0 - p) / (double)K);
        printf("  %-26s r = %.10f : hits = %7ld, P = %.6e +- %.2e, log10 P = %+.4f",
               lbl_180[t], thrs_180[t], cnt180[t], p, se_p, (cnt180[t] > 0) ? log10(p) : NAN);
        if (thrs_180[t] <= 0.20 && cnt180[t] > 1) {
            double ef2 = sfp2_180[t] / (double)cnt180[t];
            double var = sfp4_180[t] / (double)cnt180[t] - ef2 * ef2;
            double se_e = (var > 0.0) ? sqrt(var / (double)cnt180[t]) : 0.0;
            double rho = p / (M_PI * thrs_180[t] * thrs_180[t]) * ef2;
            printf(", E[|F'|^2||F|<r] = %.4f +- %.4f, log10 rho = %+.4f", ef2, se_e, log10(rho));
        }
        printf("\n");
    }

    double invKJ = 1.0 / (double)KJ;
    printf("\n=== Independent Jessen Route (N = %d, K = %ld CRN samples) ===\n", N_MAX, KJ);
    printf("  phi(1.55) = E[log|F_1.55|] = %.7f\n", sum_phi_155 * invKJ);
    printf("  phi(1.93) = E[log|F_1.93|] = %.7f (theoretical log(6) = %.7f)\n", sum_phi_193 * invKJ, log(6.0));
    printf("  phi'(1.55) central diff (h=0.005) = %.6f +- %.6f\n",
           sum_d155_h5 * invKJ, sqrt((sum2_d155_h5 * invKJ - (sum_d155_h5 * invKJ) * (sum_d155_h5 * invKJ)) * invKJ));
    printf("  phi'(1.55) central diff (h=0.002) = %.6f +- %.6f\n",
           sum_d155_h2 * invKJ, sqrt((sum2_d155_h2 * invKJ - (sum_d155_h2 * invKJ) * (sum_d155_h2 * invKJ)) * invKJ));
    printf("  phi'(1.93) central diff (h=0.005) = %.6f +- %.6f\n",
           sum_d193_h5 * invKJ, sqrt((sum2_d193_h5 * invKJ - (sum_d193_h5 * invKJ) * (sum_d193_h5 * invKJ)) * invKJ));
    printf("  phi'(1.93) central diff (h=0.002) = %.6f +- %.6f\n",
           sum_d193_h2 * invKJ, sqrt((sum2_d193_h2 * invKJ - (sum_d193_h2 * invKJ) * (sum_d193_h2 * invKJ)) * invKJ));
    printf("  Total density on [1.55, 1.93] via Jessen finite diff (h=0.005): %.6f +- %.6f\n",
           sum_jes_h5 * invKJ, sqrt((sum2_jes_h5 * invKJ - (sum_jes_h5 * invKJ) * (sum_jes_h5 * invKJ)) * invKJ));
    printf("  Total density on [1.55, 1.93] via Jessen finite diff (h=0.002): %.6f +- %.6f\n",
           sum_jes_h2 * invKJ, sqrt((sum2_jes_h2 * invKJ - (sum_jes_h2 * invKJ) * (sum_jes_h2 * invKJ)) * invKJ));
    printf("  Total density on [1.55, 2.30] via Jessen finite diff (h=0.005): %.6f +- %.6f (compare F35: 0.051410 +- 0.000685)\n",
           sum_jes_230 * invKJ, sqrt((sum2_jes_230 * invKJ - (sum_jes_230 * invKJ) * (sum_jes_230 * invKJ)) * invKJ));
    printf("  Total density on [1.55, 1.93] via exact Re(F'/F)/(2*pi)       : %.6f +- %.6f\n",
           sum_jes_ex * invKJ, sqrt((sum2_jes_ex * invKJ - (sum_jes_ex * invKJ) * (sum_jes_ex * invKJ)) * invKJ));
    fflush(stdout);

    for (int s = 0; s < NS; s++) free(ws[s]);
    free(wl_175); free(wl_180); free(wl_155); free(wl_193);
    return 0;
}
