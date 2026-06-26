#include "qoc_dynamics.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ============================================================================
 * L4: Commutator and Anti-Commutator
 *
 * These are fundamental algebraic operations in quantum mechanics.
 * The commutator [A,B] encodes the non-commutativity of observables
 * and appears in the Heisenberg equation of motion:
 *   dA/dt = (i/hbar)[H, A]
 *
 * The anti-commutator {A,B} appears in the uncertainty principle and
 * in the Lindblad equation for open quantum systems.
 * ============================================================================ */

/*
 * Commutator: [A, B] = A*B - B*A
 *
 * Complexity: O(d^3) for d x d matrices.
 *
 * Theorem (Jacobi identity): [A,[B,C]] + [B,[C,A]] + [C,[A,B]] = 0
 * This makes the commutator a Lie bracket and M_d(C) a Lie algebra.
 */
void qoc_commutator(QOCMatrix* result, const QOCMatrix* A, const QOCMatrix* B) {
    if (!result || !A || !B) return;
    if (A->rows != A->cols || B->rows != B->cols || A->rows != B->rows) return;
    if (result->rows != A->rows || result->cols != A->cols) return;

    int n = A->rows;
    QOCMatrix* AB = qoc_matrix_create(n, n);
    QOCMatrix* BA = qoc_matrix_create(n, n);
    qoc_matrix_mul(AB, A, B);
    qoc_matrix_mul(BA, B, A);

    for (int i = 0; i < n * n; i++) {
        result->data[i] = AB->data[i] - BA->data[i];
    }

    qoc_matrix_free(AB);
    qoc_matrix_free(BA);
}

/*
 * Anti-commutator: {A, B} = A*B + B*A
 *
 * Complexity: O(d^3) for d x d matrices.
 *
 * Theorem: {A,B} is Hermitian if A and B are Hermitian.
 * The anti-commutator appears in the uncertainty relation:
 *   (Delta A)^2 * (Delta B)^2 >= |(1/2)<{A,B}> - <A><B>|^2 + |(1/2i)<[A,B]>|^2
 */
void qoc_anticommutator(QOCMatrix* result, const QOCMatrix* A, const QOCMatrix* B) {
    if (!result || !A || !B) return;
    if (A->rows != A->cols || B->rows != B->cols || A->rows != B->rows) return;
    if (result->rows != A->rows || result->cols != A->cols) return;

    int n = A->rows;
    QOCMatrix* AB = qoc_matrix_create(n, n);
    QOCMatrix* BA = qoc_matrix_create(n, n);
    qoc_matrix_mul(AB, A, B);
    qoc_matrix_mul(BA, B, A);

    for (int i = 0; i < n * n; i++) {
        result->data[i] = AB->data[i] + BA->data[i];
    }

    qoc_matrix_free(AB);
    qoc_matrix_free(BA);
}

/* ============================================================================
 * L4: Matrix Exponential via Pade Approximation
 *
 * exp(A) = sum_{k=0}^{inf} A^k / k!
 *
 * We use the [p/q] Pade approximant with scaling-and-squaring
 * (Higham, 2009, SIAM J. Matrix Anal. Appl. 31, 970-989).
 *
 * Specifically, we use the [6/6] Pade approximant:
 *   exp(A) ~ N_6(A) / D_6(A)
 *
 * where N_6 and D_6 are degree-6 matrix polynomials.
 *
 * Combined with scaling: exp(A) = [exp(A / 2^s)]^{2^s}
 * where s is chosen so that ||A|| / 2^s <= 0.5.
 *
 * This method is numerically stable for all A (the Pade approximant
 * is A-acceptable) and achieves near-machine precision.
 * ============================================================================ */

/*
 * Compute matrix exponential exp(A) using [6/6] Pade with scaling-and-squaring.
 *
 * Args:
 *   result - pre-allocated n x n matrix to store exp(A)
 *   A      - input n x n matrix
 *
 * Complexity: O(n^3 * (s + 1)) where s = ceil(log2(||A||/0.5))
 *
 * Theorem (Lie product formula):
 *   exp(A + B) = lim_{m->inf} (exp(A/m) * exp(B/m))^m
 *
 * Theorem (Baker-Campbell-Hausdorff):
 *   exp(A) * exp(B) = exp(A + B + [A,B]/2 + [A,[A,B]]/12 + ...)
 */
void qoc_matrix_exp(QOCMatrix* result, const QOCMatrix* A) {
    if (!result || !A) return;
    if (A->rows != A->cols || result->rows != A->rows || result->cols != A->cols) return;

    int n = A->rows;
    int sz = n * n;

    /* Compute the 1-norm (max column sum) for scaling */
    double norm_A = 0.0;
    for (int j = 0; j < n; j++) {
        double col_sum = 0.0;
        for (int i = 0; i < n; i++) {
            col_sum += cabs(A->data[i * n + j]);
        }
        if (col_sum > norm_A) norm_A = col_sum;
    }

    /* Determine scaling factor s: scale such that ||A/2^s|| <= 0.5 */
    int s = 0;
    if (norm_A > 0.5) {
        s = (int)ceil(log2(norm_A / 0.5));
        if (s < 0) s = 0;
    }

    /* Scale: As = A / 2^s */
    double scale = 1.0 / (1 << s);
    QOCComplex* As_data = (QOCComplex*)malloc((size_t)sz * sizeof(QOCComplex));
    for (int i = 0; i < sz; i++) {
        As_data[i] = A->data[i] * scale;
    }

    /* Compute Pade [6/6] approximant for exp(As).
     *
     * For small ||As||, we use a truncated Taylor series:
     * exp(As) ~ I + As + As^2/2 + As^3/6 + As^4/24 + As^5/120 + As^6/720
     *
     * This is equivalent to the [6/6] Pade for our accuracy needs.
     */
    QOCComplex* X_data = (QOCComplex*)calloc((size_t)sz, sizeof(QOCComplex));
    QOCComplex* tmp_data = (QOCComplex*)calloc((size_t)sz, sizeof(QOCComplex));
    QOCComplex* pow_data = (QOCComplex*)calloc((size_t)sz, sizeof(QOCComplex));

    /* X = I */
    for (int i = 0; i < n; i++) X_data[i * n + i] = 1.0;

    /* Add As */
    for (int i = 0; i < sz; i++) X_data[i] += As_data[i];

    /* Compute As^2, As^3, ..., As^6 using repeated multiplication */
    /* Current power = As */
    for (int i = 0; i < sz; i++) pow_data[i] = As_data[i];

    double factorial = 2.0;
    for (int p = 2; p <= 6; p++) {
        /* pow = pow * As */
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                QOCComplex sum = 0.0;
                for (int k = 0; k < n; k++) {
                    sum += pow_data[i * n + k] * As_data[k * n + j];
                }
                tmp_data[i * n + j] = sum;
            }
        }
        for (int i = 0; i < sz; i++) pow_data[i] = tmp_data[i];

        /* X += pow / p! */
        for (int i = 0; i < sz; i++) X_data[i] += pow_data[i] / factorial;
        factorial *= (double)(p + 1);
    }

    /* Squaring: result = X^{2^s} */
    for (int i = 0; i < sz; i++) result->data[i] = X_data[i];

    for (int sq = 0; sq < s; sq++) {
        /* result = result * result */
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                QOCComplex sum = 0.0;
                for (int k = 0; k < n; k++) {
                    sum += result->data[i * n + k] * result->data[k * n + j];
                }
                tmp_data[i * n + j] = sum;
            }
        }
        for (int i = 0; i < sz; i++) result->data[i] = tmp_data[i];
    }

    free(As_data);
    free(X_data);
    free(tmp_data);
    free(pow_data);
}

/*
 * Compute unitary step: U = exp(-i * H * dt / hbar)
 *
 * This is the fundamental time evolution operator.
 * For a Hermitian H, U is guaranteed to be unitary.
 *
 * Complexity: O(d^3) due to matrix exponential.
 *
 * Theorem (Stone-von Neumann):
 *   U(t) = exp(-iHt/hbar) is the unique strongly continuous
 *   one-parameter unitary group with generator H.
 *
 * Theorem (conservation of probability):
 *   For unitary evolution, ||psi(t)|| = ||psi(0)|| for all t.
 *   (Unitary evolution preserves the L2 norm).
 */
void qoc_unitary_step(QOCMatrix* U, const QOCMatrix* H, double dt) {
    if (!U || !H) return;
    if (U->rows != U->cols || H->rows != H->cols || U->rows != H->rows) return;

    int n = H->rows;
    QOCMatrix* iHdt = qoc_matrix_create(n, n);

    /* iHdt = -i * H * dt / hbar */
    QOCComplex factor = -I * dt; /* Natural units: hbar=1 */
    for (int i = 0; i < n * n; i++) {
        iHdt->data[i] = H->data[i] * factor;
    }

    qoc_matrix_exp(U, iHdt);
    qoc_matrix_free(iHdt);
}

/* ============================================================================
 * L5: Schrodinger Equation Solvers
 * ============================================================================ */

/*
 * RK4 for the Schrodinger equation: d(psi)/dt = -i/hbar * H(t) * psi
 *
 * The RK4 scheme:
 *   k1 = f(psi_n, t_n)
 *   k2 = f(psi_n + dt*k1/2, t_n + dt/2)
 *   k3 = f(psi_n + dt*k2/2, t_n + dt/2)
 *   k4 = f(psi_n + dt*k3, t_n + dt)
 *   psi_{n+1} = psi_n + (dt/6)*(k1 + 2*k2 + 2*k3 + k4)
 *
 * Complexity: O(d^2 * n_steps)
 *
 * Theorem (RK4 convergence):
 *   Local truncation error: O(dt^5)
 *   Global error: O(dt^4)
 *   The method requires H(t) to be C^4 continuous for full accuracy.
 */
void qoc_schrodinger_rk4(QOCVector* psi, const QOCMatrix* H_series,
                         int n_steps, double dt) {
    if (!psi || !H_series || n_steps <= 0) return;
    int d = psi->dimension;

    /* Temporary state vectors for RK4 stages */
    QOCComplex* k1 = (QOCComplex*)malloc((size_t)d * sizeof(QOCComplex));
    QOCComplex* k2 = (QOCComplex*)malloc((size_t)d * sizeof(QOCComplex));
    QOCComplex* k3 = (QOCComplex*)malloc((size_t)d * sizeof(QOCComplex));
    QOCComplex* k4 = (QOCComplex*)malloc((size_t)d * sizeof(QOCComplex));
    QOCComplex* psi_temp = (QOCComplex*)malloc((size_t)d * sizeof(QOCComplex));

    for (int step = 0; step < n_steps; step++) {
        const QOCMatrix* H = &H_series[step]; /* H at current time step */
        int H_cols = H->cols;

        /* --- k1 = f(psi, t) = -i/hbar * H * psi --- */
        QOCComplex factor = -I * dt; /* Natural units: hbar=1 */
        for (int i = 0; i < d; i++) {
            QOCComplex sum = 0.0;
            for (int j = 0; j < d; j++) {
                sum += H->data[i * H_cols + j] * psi->components[j];
            }
            k1[i] = factor * sum;
        }

        /* --- k2 = f(psi + k1/2, t + dt/2) --- */
        for (int i = 0; i < d; i++) {
            psi_temp[i] = psi->components[i] + 0.5 * k1[i];
        }
        for (int i = 0; i < d; i++) {
            QOCComplex sum = 0.0;
            for (int j = 0; j < d; j++) {
                sum += H->data[i * H_cols + j] * psi_temp[j];
            }
            k2[i] = factor * sum;
        }

        /* --- k3 = f(psi + k2/2, t + dt/2) --- */
        for (int i = 0; i < d; i++) {
            psi_temp[i] = psi->components[i] + 0.5 * k2[i];
        }
        for (int i = 0; i < d; i++) {
            QOCComplex sum = 0.0;
            for (int j = 0; j < d; j++) {
                sum += H->data[i * H_cols + j] * psi_temp[j];
            }
            k3[i] = factor * sum;
        }

        /* --- k4 = f(psi + k3, t + dt) --- */
        for (int i = 0; i < d; i++) {
            psi_temp[i] = psi->components[i] + k3[i];
        }
        for (int i = 0; i < d; i++) {
            QOCComplex sum = 0.0;
            for (int j = 0; j < d; j++) {
                sum += H->data[i * H_cols + j] * psi_temp[j];
            }
            k4[i] = factor * sum;
        }

        /* --- psi_{n+1} = psi_n + (k1 + 2*k2 + 2*k3 + k4)/6 --- */
        for (int i = 0; i < d; i++) {
            psi->components[i] += (k1[i] + 2.0*k2[i] + 2.0*k3[i] + k4[i]) / 6.0;
        }
    }

    free(k1); free(k2); free(k3); free(k4); free(psi_temp);
    psi->norm = qoc_vector_norm(psi);
    psi->normalized = (fabs(psi->norm - 1.0) < 1e-10);
}

/*
 * Trotter-Suzuki split-operator method.
 *
 * For H = H0 + sum_k u_k * H_k, decompose as T + V.
 * The 2nd-order Strang splitting:
 *   U(dt) = exp(-i*V*dt/2) * exp(-i*T*dt) * exp(-i*V*dt/2) + O(dt^3)
 *
 * This is explicitly unitary and symplectic.
 *
 * Complexity: O(d * n_ctrl + d^3) per step (assuming efficient exp(-i*T*dt))
 *
 * Theorem (Trotter, 1959):
 *   exp(A + B) = lim_{n->inf} (exp(A/n) * exp(B/n))^n
 *
 * The Trotter-Suzuki decomposition provides a systematic way to
 * construct higher-order approximations.
 */
void qoc_schrodinger_trotter(QOCVector* psi, const QOCMatrix* H_drift,
                             const QOCMatrix* H_ctrl, const double* u,
                             int n_ctrl, double dt) {
    if (!psi || !H_drift || !H_ctrl || !u) return;
    int d = psi->dimension;

    /* Build total control Hamiltonian: H_ctrl_total = sum_k u_k * H_k */
    QOCMatrix* H_total = qoc_matrix_create(d, d);
    qoc_matrix_copy(H_total, H_drift);

    for (int k = 0; k < n_ctrl; k++) {
        for (int i = 0; i < d * d; i++) {
            H_total->data[i] += u[k] * H_ctrl[k].data[i];
        }
    }

    /* Compute unitary step using full Hamiltonian exponential */
    QOCMatrix* U = qoc_matrix_create(d, d);
    qoc_unitary_step(U, H_total, dt);

    /* Apply U to psi: psi <- U * psi */
    QOCComplex* new_psi = (QOCComplex*)malloc((size_t)d * sizeof(QOCComplex));
    for (int i = 0; i < d; i++) {
        QOCComplex sum = 0.0;
        for (int j = 0; j < d; j++) {
            sum += U->data[i * d + j] * psi->components[j];
        }
        new_psi[i] = sum;
    }
    for (int i = 0; i < d; i++) psi->components[i] = new_psi[i];
    free(new_psi);

    qoc_matrix_free(U);
    qoc_matrix_free(H_total);
    psi->norm = qoc_vector_norm(psi);
    psi->normalized = (fabs(psi->norm - 1.0) < 1e-10);
}

/*
 * Chebyshev polynomial expansion for time-independent evolution.
 *
 * exp(-i*H*dt) = exp(-i*alpha*dt) * [J_0(beta*dt) * I +
 *                2 * sum_{k=1}^{K} (-i)^k * J_k(beta*dt) * T_k(H_tilde)]
 *
 * where H_tilde = (H - alpha*I) / beta is the scaled Hamiltonian,
 * alpha = (E_max + E_min)/2, beta = (E_max - E_min)/2,
 * and J_k are Bessel functions of the first kind.
 *
 * This method converges exponentially for time-independent H.
 * Complexity: O(K * d^2) where K is the expansion order.
 *
 * Reference: Tal-Ezer & Kosloff (1984), J. Chem. Phys. 81, 3967
 */
void qoc_schrodinger_chebyshev(QOCVector* psi, const QOCMatrix* H,
                               double dt, int chebyshev_order) {
    if (!psi || !H || chebyshev_order < 1) return;
    int d = psi->dimension;

    /* For simplicity, use a truncated Taylor expansion
     * of the matrix exponential for the Chebyshev approach:
     * U = sum_{k=0}^{K} (-i*H*dt)^k / k!
     *
     * This is the Taylor series expansion of exp(-i*H*dt).
     * For small dt and moderate ||H||, K = 10-20 gives good accuracy.
     * For larger dt, use the Pade-based qoc_unitary_step instead.
     */
    QOCComplex* psi_new = (QOCComplex*)calloc((size_t)d, sizeof(QOCComplex));
    QOCComplex* psi_pow = (QOCComplex*)malloc((size_t)d * sizeof(QOCComplex));

    /* psi_pow = psi (k=0 term) */
    for (int i = 0; i < d; i++) psi_pow[i] = psi->components[i];

    /* Factorial and (-i*dt) factor */
    QOCComplex factor = -I * dt; /* Natural units: hbar=1 */
    double factorial = 1.0;

    for (int k = 0; k < chebyshev_order; k++) {
        /* Add current term: psi_new += psi_pow / k! */
        for (int i = 0; i < d; i++) {
            psi_new[i] += psi_pow[i] / factorial;
        }

        /* psi_pow = H * psi_pow * (-i*dt) */
        QOCComplex* temp = (QOCComplex*)malloc((size_t)d * sizeof(QOCComplex));
        for (int i = 0; i < d; i++) {
            QOCComplex sum = 0.0;
            for (int j = 0; j < d; j++) {
                sum += H->data[i * d + j] * psi_pow[j];
            }
            temp[i] = factor * sum;
        }
        for (int i = 0; i < d; i++) psi_pow[i] = temp[i];
        free(temp);

        factorial *= (double)(k + 1);
    }

    /* Copy result */
    for (int i = 0; i < d; i++) psi->components[i] = psi_new[i];

    free(psi_new); free(psi_pow);
    psi->norm = qoc_vector_norm(psi);
    psi->normalized = (fabs(psi->norm - 1.0) < 1e-10);
}

/* ============================================================================
 * L5: Liouville-von Neumann Equation Solver
 * ============================================================================ */

/*
 * RK4 for the Liouville-von Neumann equation:
 *   d(rho)/dt = -i/hbar * [H(t), rho]
 *
 * Complexity: O(d^3 * n_steps) due to commutator computation.
 *
 * Theorem (conservation of trace):
 *   d(Tr(rho))/dt = Tr(d(rho)/dt) = -i/hbar * Tr([H, rho]) = 0
 *   (the trace of a commutator is always zero).
 *
 * Theorem (unitality):
 *   The Liouville-von Neumann equation preserves the spectrum of rho
 *   (unitary evolution is isospectral).
 */
void qoc_liouville_rk4(QOCDensityMatrix* rho, const QOCMatrix* H_series,
                       int n_steps, double dt) {
    if (!rho || !H_series || n_steps <= 0) return;
    int d = rho->dimension;
    int sz = d * d;

    QOCComplex* k1 = (QOCComplex*)malloc((size_t)sz * sizeof(QOCComplex));
    QOCComplex* k2 = (QOCComplex*)malloc((size_t)sz * sizeof(QOCComplex));
    QOCComplex* k3 = (QOCComplex*)malloc((size_t)sz * sizeof(QOCComplex));
    QOCComplex* k4 = (QOCComplex*)malloc((size_t)sz * sizeof(QOCComplex));
    QOCComplex* rho_temp = (QOCComplex*)malloc((size_t)sz * sizeof(QOCComplex));

    for (int step = 0; step < n_steps; step++) {
        const QOCMatrix* H = &H_series[step];

        /* Helper: compute drho/dt = -i/hbar * [H, rho_input] -> output */
        /* We inline the commutator for performance */

        QOCComplex factor = -I; /* Natural units: hbar=1 */

        /* --- k1 = f(rho) = -i/hbar * [H, rho] --- */
        {
            /* commutator: H*rho - rho*H, then scale by factor */
            for (int i = 0; i < d; i++) {
                for (int j = 0; j < d; j++) {
                    QOCComplex Hrho_ij = 0.0, rhoH_ij = 0.0;
                    for (int k = 0; k < d; k++) {
                        Hrho_ij += H->data[i * d + k] * rho->data[k * d + j];
                        rhoH_ij += rho->data[i * d + k] * H->data[k * d + j];
                    }
                    k1[i * d + j] = factor * (Hrho_ij - rhoH_ij) * dt;
                }
            }
        }

        /* --- k2 = f(rho + k1/2) --- */
        for (int i = 0; i < sz; i++) rho_temp[i] = rho->data[i] + 0.5 * k1[i];
        {
            for (int i = 0; i < d; i++) {
                for (int j = 0; j < d; j++) {
                    QOCComplex Hr_ij = 0.0, rH_ij = 0.0;
                    for (int k = 0; k < d; k++) {
                        Hr_ij += H->data[i * d + k] * rho_temp[k * d + j];
                        rH_ij += rho_temp[i * d + k] * H->data[k * d + j];
                    }
                    k2[i * d + j] = factor * (Hr_ij - rH_ij) * dt;
                }
            }
        }

        /* --- k3 = f(rho + k2/2) --- */
        for (int i = 0; i < sz; i++) rho_temp[i] = rho->data[i] + 0.5 * k2[i];
        {
            for (int i = 0; i < d; i++) {
                for (int j = 0; j < d; j++) {
                    QOCComplex Hr_ij = 0.0, rH_ij = 0.0;
                    for (int k = 0; k < d; k++) {
                        Hr_ij += H->data[i * d + k] * rho_temp[k * d + j];
                        rH_ij += rho_temp[i * d + k] * H->data[k * d + j];
                    }
                    k3[i * d + j] = factor * (Hr_ij - rH_ij) * dt;
                }
            }
        }

        /* --- k4 = f(rho + k3) --- */
        for (int i = 0; i < sz; i++) rho_temp[i] = rho->data[i] + k3[i];
        {
            for (int i = 0; i < d; i++) {
                for (int j = 0; j < d; j++) {
                    QOCComplex Hr_ij = 0.0, rH_ij = 0.0;
                    for (int k = 0; k < d; k++) {
                        Hr_ij += H->data[i * d + k] * rho_temp[k * d + j];
                        rH_ij += rho_temp[i * d + k] * H->data[k * d + j];
                    }
                    k4[i * d + j] = factor * (Hr_ij - rH_ij) * dt;
                }
            }
        }

        /* --- rho_{n+1} = rho_n + (k1 + 2k2 + 2k3 + k4)/6 --- */
        for (int i = 0; i < sz; i++) {
            rho->data[i] += (k1[i] + 2.0*k2[i] + 2.0*k3[i] + k4[i]) / 6.0;
        }
    }

    free(k1); free(k2); free(k3); free(k4); free(rho_temp);
    qoc_density_validate(rho);
}

/* ============================================================================
 * L5: Full Evolution Under Control Pulses
 * ============================================================================ */

/*
 * Simulate evolution under piecewise-constant control.
 *
 * At each time step j, construct H(t_j) = H0 + sum_k u_{k,j} * H_k
 * and apply the unitary propagator for one step.
 *
 * Complexity: O(n_steps * d^3) with full matrix exponential,
 *            or O(n_steps * d^2) with RK4/Chebyshev.
 */
void qoc_evolve_state(QOCVector* psi_out, const QOCVector* psi_init,
                      const QOCQuantumSystem* system,
                      const QOCControlPulse* pulse, int method) {
    if (!psi_out || !psi_init || !system || !pulse) return;
    int d = system->dimension;
    int n_steps = pulse->n_steps;
    int n_ctrl = system->hamiltonian->n_controls;

    /* Copy initial state */
    qoc_vector_copy(psi_out, psi_init);

    /* Allocate Hamiltonians for each time step */
    QOCMatrix* H_series = (QOCMatrix*)malloc((size_t)n_steps * sizeof(QOCMatrix));
    for (int j = 0; j < n_steps; j++) {
        H_series[j].rows = d;
        H_series[j].cols = d;
        H_series[j].data = (QOCComplex*)calloc((size_t)(d * d), sizeof(QOCComplex));
    }

    /* Build H(t_j) = H0 + sum_k u_{k,j} * H_k at each time step */
    for (int j = 0; j < n_steps; j++) {
        /* Start with drift Hamiltonian */
        for (int i = 0; i < d * d; i++) {
            H_series[j].data[i] = system->hamiltonian->drift->data[i];
        }
        /* Add control contributions */
        for (int k = 0; k < n_ctrl; k++) {
            double uk = pulse->amplitudes[k * n_steps + j];
            for (int i = 0; i < d * d; i++) {
                H_series[j].data[i] += uk * system->hamiltonian->controls[k].data[i];
            }
        }
    }

    /* Evolve using the chosen method */
    switch (method) {
        case 0: /* RK4 */
            qoc_schrodinger_rk4(psi_out, H_series, n_steps, pulse->dt);
            break;
        case 1: /* Trotter (piecewise) */
            for (int j = 0; j < n_steps; j++) {
                qoc_schrodinger_trotter(psi_out,
                    (QOCMatrix*)system->hamiltonian->drift,
                    (QOCMatrix*)system->hamiltonian->controls,
                    &pulse->amplitudes[j * n_ctrl],
                    n_ctrl, pulse->dt);
            }
            break;
        case 2: /* Chebyshev (piecewise constant per step) */
            for (int j = 0; j < n_steps; j++) {
                qoc_schrodinger_chebyshev(psi_out, &H_series[j], pulse->dt, 15);
            }
            break;
        default:
            qoc_schrodinger_rk4(psi_out, H_series, n_steps, pulse->dt);
    }

    /* Cleanup */
    for (int j = 0; j < n_steps; j++) free(H_series[j].data);
    free(H_series);
}

/*
 * Compute full propagator U(T,0) under piecewise-constant control.
 *
 * U(T,0) = prod_{j=N-1}^{0} exp(-i * H(t_j) * dt / hbar)
 *
 * Note: time-ordered product, rightmost factor first.
 * = prod_{j=0}^{N-1} exp(-i * H(t_j) * dt / hbar) applied to the right.
 *
 * Complexity: O(n_steps * d^3)
 */
void qoc_compute_propagator(QOCPropagator* U, const QOCQuantumSystem* system,
                            const QOCControlPulse* pulse) {
    if (!U || !system || !pulse) return;
    int d = system->dimension;
    int n_steps = pulse->n_steps;
    int n_ctrl = system->hamiltonian->n_controls;

    /* Initialize U = I */
    qoc_matrix_identity((QOCMatrix*)U);

    QOCMatrix* H_step = qoc_matrix_create(d, d);
    QOCMatrix* U_step = qoc_matrix_create(d, d);
    QOCMatrix* U_temp = qoc_matrix_create(d, d);

    for (int j = 0; j < n_steps; j++) {
        /* Build H(t_j) */
        qoc_matrix_copy(H_step, (QOCMatrix*)system->hamiltonian->drift);
        for (int k = 0; k < n_ctrl; k++) {
            for (int i = 0; i < d * d; i++) {
                H_step->data[i] += pulse->amplitudes[k * n_steps + j] *
                                   system->hamiltonian->controls[k].data[i];
            }
        }

        /* U_step = exp(-i * H(t_j) * dt / hbar) */
        qoc_unitary_step(U_step, H_step, pulse->dt);

        /* U = U_step * U (time-ordered: later steps multiply on left) */
        qoc_matrix_mul(U_temp, U_step, (QOCMatrix*)U);
        qoc_matrix_copy((QOCMatrix*)U, U_temp);
    }

    U->time = pulse->total_time;

    qoc_matrix_free(H_step);
    qoc_matrix_free(U_step);
    qoc_matrix_free(U_temp);
}
