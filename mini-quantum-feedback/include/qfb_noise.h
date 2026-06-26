#ifndef QFB_NOISE_H
#define QFB_NOISE_H
#include "qfb_core.h"

/* ==========================================================================
 * L1: Quantum noise types
 * ========================================================================== */

typedef struct {
    uint64_t state;
    uint64_t inc;
} qfb_pcg_state_t;

typedef enum {
    QFB_NOISE_GAUSSIAN = 0,
    QFB_NOISE_WIENER = 1,
    QFB_NOISE_SHOT = 2,
    QFB_NOISE_POISSON = 3,
    QFB_NOISE_COLORED = 4,
    QFB_NOISE_1F = 5
} qfb_noise_type_t;

typedef struct {
    qfb_noise_type_t type;
    double mean;
    double stddev;
    double correlation_time;
    double cutoff_frequency;
    double sample_rate;
} qfb_noise_config_t;

typedef struct {
    double *history;
    int64_t history_len;
    int64_t history_cap;
    double current_value;
    double alpha;
} qfb_colored_noise_state_t;

/* ==========================================================================
 * L3: Pseudo-random number generation (PCG family)
 * ========================================================================== */

void qfb_pcg_seed(qfb_pcg_state_t *rng, uint64_t seed, uint64_t seq);
uint32_t qfb_pcg_next_u32(qfb_pcg_state_t *rng);
uint64_t qfb_pcg_next_u64(qfb_pcg_state_t *rng);
double qfb_pcg_next_double(qfb_pcg_state_t *rng);

/* ==========================================================================
 * L3: Gaussian random variables (Box-Muller transform)
 * ========================================================================== */

double qfb_rand_gaussian(qfb_pcg_state_t *rng, double mean, double stddev);
void qfb_rand_gaussian_pair(qfb_pcg_state_t *rng, double mean, double stddev, double *z1, double *z2);

/* ==========================================================================
 * L2: Wiener process (Brownian motion)
 *     dW ~ N(0, dt)   increment over time step dt
 * ========================================================================== */

double qfb_wiener_increment(qfb_pcg_state_t *rng, double dt);

/* ==========================================================================
 * L2: Poisson process (shot noise / photon counting)
 *     dN ~ Poisson(λ dt),  P(k) = (λdt)^k e^{-λdt} / k!
 * ========================================================================== */

int qfb_poisson_increment(qfb_pcg_state_t *rng, double rate, double dt);
double qfb_shot_noise(qfb_pcg_state_t *rng, double intensity, double dt, double electron_charge);

/* ==========================================================================
 * L3: Quantum measurement noise
 *     Homodyne photocurrent: I(t) dt = √η Tr[(L+L†)ρ] dt + dW
 * ========================================================================== */

double qfb_homodyne_noise(qfb_pcg_state_t *rng, double signal, double efficiency, double dt);

double qfb_heterodyne_noise_complex(qfb_pcg_state_t *rng, double signal_real, double signal_imag, double efficiency, double dt, qfb_complex_t *noisy_signal);

int qfb_photon_count_noise(qfb_pcg_state_t *rng, double expected_counts, double dt, double dark_count_rate);

/* ==========================================================================
 * L5: Colored noise generation (Ornstein-Uhlenbeck process)
 *     dX_t = -γ X_t dt + σ dW_t
 * ========================================================================== */

void qfb_colored_noise_init(qfb_colored_noise_state_t *state, double correlation_time, double stddev, double dt);
void qfb_colored_noise_free(qfb_colored_noise_state_t *state);
double qfb_colored_noise_sample(qfb_colored_noise_state_t *state, qfb_pcg_state_t *rng);

/* ==========================================================================
 * L5: 1/f noise generation (flicker noise)
 *     Voss-McCartney algorithm for pink noise
 * ========================================================================== */

typedef struct {
    double *generators;
    int64_t num_generators;
    int64_t counter;
    double scale;
} qfb_pink_noise_state_t;

void qfb_pink_noise_init(qfb_pink_noise_state_t *state, int64_t num_generators);
void qfb_pink_noise_free(qfb_pink_noise_state_t *state);
double qfb_pink_noise_sample(qfb_pink_noise_state_t *state, qfb_pcg_state_t *rng);

/* ==========================================================================
 * L5: Noise power spectral density estimation
 *     S(ω) = |FT[x(t)]|² / T
 * ========================================================================== */

void qfb_noise_psd_estimate(const double *signal, int64_t len, double dt, double *frequencies, double *psd, int64_t num_freqs);

double qfb_noise_total_power(const double *psd, int64_t num_freqs, double df);

/* ==========================================================================
 * L6: Quantum standard quantum limit (SQL)
 *     ΔX_θ ΔX_{θ+π/2} ≥ 1/4  (for coherent state, equals 1/4)
 * ========================================================================== */

double qfb_sql_variance(void);

double qfb_sql_sensitivity(double N_photons, double efficiency);

#endif
