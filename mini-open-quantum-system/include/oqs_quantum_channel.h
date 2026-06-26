#ifndef OQS_QUANTUM_CHANNEL_H
#define OQS_QUANTUM_CHANNEL_H

#include "oqs_core.h"

/*
 * Open Quantum Systems ！ Quantum Channel Framework
 *
 * A quantum channel Phi is a completely positive trace-preserving (CPTP) map
 * on the space of density operators. Every such map admits:
 *   - Kraus representation: Phi(rho) = sum_k K_k rho K_k^dag, sum_k K_k^dag K_k = I
 *   - Choi-Jamiolkowski isomorphism: J(Phi) = (Phi otimes I)(|Omega><Omega|)
 *   - Stinespring dilation: Phi(rho) = Tr_E [U (rho otimes |e0><e0|) U^dag]
 *
 * Key References:
 *   Nielsen & Chuang (2010) Sec 8.2 ！ Quantum channels
 *   Choi (1975) ！ Positive linear maps on C*-algebras
 *   Jamiolkowski (1972) ！ Linear transformations
 *   Stinespring (1955) ！ Positive maps on C*-algebras
 *   Wolf (2012) ！ Quantum Channels and Operations
 */

/* Kraus operator representation */
typedef struct {
    OQSOperator** K;
    int num_ops;
    int dimension;
    bool trace_preserving;
    bool unital;
    OQSChannelClass ch_class;
} OQSKrausChannel;

/* Choi matrix (d x d block matrix of size d^2 x d^2) */
typedef struct {
    double _Complex* data;
    int system_dim;
    int choi_dim;
    bool is_cptp;
} OQSChoiMatrix;

/* Stinespring dilation: isometry V: H_s -> H_s otimes H_E */
typedef struct {
    double _Complex* V;
    int system_dim;
    int env_dim;
    bool is_isometry;
} OQSStinespringDilation;

/* Chi-matrix (process matrix in Pauli basis) */
typedef struct {
    double _Complex* chi;
    int dimension;
    bool is_physical;
} OQSChiMatrix;

/* Kraus Channel Operations */
OQSKrausChannel* oqs_kraus_create(int dimension, int max_ops);
void oqs_kraus_free(OQSKrausChannel* ch);
OQSKrausChannel* oqs_kraus_clone(const OQSKrausChannel* ch);
void oqs_kraus_apply(const OQSKrausChannel* ch,
                      const OQSDensityMatrix* rho, OQSDensityMatrix* result);
bool oqs_kraus_check_trace_preserving(const OQSKrausChannel* ch);
bool oqs_kraus_check_unital(const OQSKrausChannel* ch);
OQSKrausChannel* oqs_kraus_compose(const OQSKrausChannel* ch1,
                                     const OQSKrausChannel* ch2);
OQSKrausChannel* oqs_kraus_tensor(const OQSKrausChannel* ch1,
                                   const OQSKrausChannel* ch2);

/* Predefined Standard Channels */
OQSKrausChannel* oqs_channel_dephasing(double p);
OQSKrausChannel* oqs_channel_depolarizing(double p);
OQSKrausChannel* oqs_channel_amplitude_damping(double gamma);
OQSKrausChannel* oqs_channel_generalized_amplitude_damping(double gamma, double N_th);
OQSKrausChannel* oqs_channel_bit_flip(double p);
OQSKrausChannel* oqs_channel_phase_flip(double p);
OQSKrausChannel* oqs_channel_bit_phase_flip(double p);
OQSKrausChannel* oqs_channel_pauli(double px, double py, double pz);
OQSKrausChannel* oqs_channel_erasure(double p);

/* Choi-Jamiolkowski Isomorphism */
OQSChoiMatrix* oqs_choi_from_kraus(const OQSKrausChannel* ch);
OQSKrausChannel* oqs_kraus_from_choi(const OQSChoiMatrix* J);
bool oqs_choi_is_cptp(const OQSChoiMatrix* J);
void oqs_choi_apply(const OQSChoiMatrix* J,
                     const OQSDensityMatrix* rho, OQSDensityMatrix* result);
void oqs_choi_free(OQSChoiMatrix* J);

/* Stinespring Dilation */
OQSStinespringDilation* oqs_stinespring_from_kraus(const OQSKrausChannel* ch);
void oqs_stinespring_apply(const OQSStinespringDilation* sd,
                            const OQSDensityMatrix* rho, OQSDensityMatrix* result);
bool oqs_stinespring_check_isometry(const OQSStinespringDilation* sd);
void oqs_stinespring_free(OQSStinespringDilation* sd);

/* Complementary Channel */
OQSKrausChannel* oqs_channel_complementary(const OQSKrausChannel* ch,
                                              const OQSStinespringDilation* sd);

/* Channel Properties */
double oqs_channel_fidelity(const OQSKrausChannel* ch1,
                              const OQSKrausChannel* ch2);
double oqs_channel_diamond_norm(const OQSKrausChannel* ch1,
                                  const OQSKrausChannel* ch2);
bool oqs_channel_is_entanglement_breaking(const OQSKrausChannel* ch);
double oqs_channel_coherent_info(const OQSKrausChannel* ch);

/* Utility */
void oqs_kraus_print(const OQSKrausChannel* ch);
void oqs_choi_print(const OQSChoiMatrix* J);

#endif /* OQS_QUANTUM_CHANNEL_H */
