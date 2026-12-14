#ifndef BPLCGCD_QBP_H
#define BPLCGCD_QBP_H

#include "bplcgcd/quantum.h"
#include "bplcgcd/quantization.h"
#include <stdbool.h>

typedef struct {
    size_t length;
    const double *prior_x, *prior_y, *prior_z;
} QbpPrior;

typedef struct {
    //当fixed_iterations为0时，max_iterations为最大迭代次数，syndrome匹配迭代结束；否则为固定迭代次数。
    size_t max_iterations; /* Must be positive. */
    double nms_scale;      /* Direct multiplication, finite scale > 0. */
    double message_clip;   /* Finite positive replacement for min(empty set) at
                            * degree-one checks, before scale; zero selects 50.
                            * Ignored for degree >= 2; no ordinary check clipping. */
    bool fixed_iterations; /* False: stop when syndrome matches. True: run
                            * max_iterations rounds and return the last posterior. */
    const QuantizationConfig *quantization; /* Internal single-alpha binding; NULL: float. */
} QbpConfig;

/* Owning, initialized with {0}; code must outlive workspace. Do not copy or
 * mutate members. Independent workspaces can share the same read-only code. */
typedef struct {
    const QuantumCode *code;
    double *messages;
    double *v2c_x, *v2c_y, *v2c_z, *c2v, *commutation;
    double *post_x, *post_y, *post_z;
    Pauli *hard_estimate;
    uint8_t *syndrome;
    double *channel; /* ON build: private XYZ integer codes, never changes the prior. */
    size_t max_degree;
    const QuantizationConfig *quantization;
    QuantizationStats quant_stats;
} QbpWorkspace;

/* Borrowed output, valid until next decode/free of this workspace. */
typedef struct {
    size_t length, iterations_used;
    int syndrome_matched; /* Convergence only, not logical success. */
    const Pauli *hard_estimate;
    const double *post_x, *post_y, *post_z;
    const QuantizationConfig *quantization; /* Non-NULL: posterior contains integer codes. */
    const QuantizationStats *quant_stats;
} QbpResult;

QuantumStatus qbp_workspace_init(QbpWorkspace *workspace, const QuantumCode *code);
void qbp_workspace_free(QbpWorkspace *workspace);
/* 2025 Eq. (6); msg_xyz must contain finite X/Y/Z messages, stabilizer must
 * be X/Y/Z. Invalid arguments return NAN. Stable log-sum-exp evaluation. */
double qbp_commutation_llr(const double msg_xyz[3], Pauli stabilizer_pauli);
/* Flooding QNMS, 2026 II-B; messages follow 2025 Eq. (3)-(10).
 * OFF (default) and unbound APIs retain floating arithmetic. Compiled ON's
 * single-alpha binding uses integer codes with Q-ref nonlinear reductions.
 * nms_scale multiplies C2V (2026 notation), reciprocal to 2025 Eq. (12)'s alpha.
 * No allocation or topology
 * mutation. Prior buffers must not overlap workspace storage. QUANTUM_OK
 * includes iteration exhaustion; inspect result.syndrome_matched separately.
 * Error clears result; workspace is reusable after errors. */
QuantumStatus qbp_decode(QbpWorkspace *workspace, const QbpConfig *config,
                         const QbpPrior *prior, const BitVector *measured_syndrome,
                         QbpResult *result);

#endif
