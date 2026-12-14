#ifndef BPLCGCD_QUANTUM_DECODER_H
#define BPLCGCD_QUANTUM_DECODER_H

#include "bplcgcd/decoder.h"
#include "bplcgcd/qbp.h"
#include "bplcgcd/slva.h"

typedef struct { double w[4]; } PauliSwt; /* Relative I/X/Y/Z weights; min=0. */
typedef struct { double x[2], z[2]; } PartialSwt;

/* Caller-owned arrays of posterior->length entries, natural logarithms.
 * These helpers transform POSTERIOR information, never channel parameters. */
QuantumStatus qbp_posterior_to_swt(const QbpResult *posterior, PauliSwt *swt);
/* hard/reliability order is (EX|EZ), length 2*n. Partial weights may be negative
 * because SWT has a relative normalization. Output buffers must not overlap. */
QuantumStatus quantum_swt_to_partial(const PauliSwt *swt, size_t n,
                                     PartialSwt *partial, BitVector *hard,
                                     double *reliability);

typedef enum { BP_POST_ON_FAILURE = 0, BP_POST_ALWAYS } BpPostPolicy;

typedef enum { POSTERIOR_SWT = 0, PRIOR_WEIGHT } QuantumScoreMode;

/* Full Pauli score; partial SWT is only a candidate-ordering metric. */
double quantum_candidate_cost(const Pauli *candidate, const PauliSwt *swt,
                              size_t length, QuantumScoreMode mode);

typedef enum {
    QUANTUM_STOP_TRIVIAL = 0, /* Default: rigorous Pauli lower bound, Eq. (23). */
    QUANTUM_STOP_DISABLED,
    QUANTUM_STOP_DAI         /* Eq. (24)-(26); approximate stop is not a proof. */
} QuantumStopPolicy;

typedef enum {
    QUANTUM_EARLY_NONE = 0, QUANTUM_EARLY_TRIVIAL, QUANTUM_EARLY_DAI
} QuantumEarlyStop;

typedef struct {
    size_t delta;
    uint64_t candidate_limit; /* Complete Pauli candidates; 0=unlimited. */
    size_t state_limit, slva_max_candidates, slva_max_bytes; /* 0: classical defaults. */
    BpPostPolicy post_policy; /* Default zero: BP_POST_ON_FAILURE. */
    QuantumStopPolicy stop_policy;
    QuantumScoreMode score_mode; /* PRIOR_WEIGHT requires STOP_DISABLED. */
    bool dynamic_basis; /* LCOSD: online reliability GE; false keeps LC-GCD fixed. */
    const double *alphas; /* Borrowed list; NULL/count=0 keeps single-alpha API. */
    size_t alpha_count, alpha_keep; /* Multi-alpha supports PRIOR_WEIGHT/ON_FAILURE. */
    const QuantizationConfig *quantization; /* Bound only for compiled ON single-alpha. */
} QuantumLcgcdConfig;

/* Initialize once with {0}. Owning workspace; members are read-only to callers.
 * code is borrowed and must outlive this object; config is copied.
 * S is systematized only here. Hsyn stays fixed unless dynamic_basis is set. */
typedef struct {
    const QuantumCode *code;
    QuantumLcgcdConfig config;
    BinarySystematic syndrome_form, stabilizer_form;
    BinaryMatrix ordered_h; /* Dynamic basis only; rows retain original order. */
    size_t *column_order;
    QbpWorkspace bp;
    PauliSwt *swt;
    PartialSwt *partial_swt;
    double *reliability;
    Pauli *candidate, *recovery;
    BitVector reference, residual, transformed, system, partial, binary, syndrome, local_rhs;
    LocalConstraints local;
    uint8_t *local_p;
    SyndromeTrellis trellis;
    SlvaGenerator list;
    long double stop_correction; /* Pauli coupling + conservative sum roundoff. */
    double dai_threshold;
    double *alpha_llr, *alpha_reliability;
    Pauli *alpha_hard, *alpha_best;
    QbpResult *alpha_results;
    size_t *alpha_order;
    QuantizationStats quant_stats; /* This LC invocation's signed marginal quantization. */
} QuantumDecoderWorkspace;

typedef struct {
    uint64_t bp_calls, bp_iterations; /* Algorithm work; includes Phase I once. */
    uint64_t phase2_branches, phase2_iterations; /* Logical list work, including reuse. */
    uint64_t lc_calls, budget_stops, exhausted_stops, resource_stops;
    uint64_t trivial_stops, dai_stops;
    size_t path_pool_peak;
    bool phase1_failed, phase2_all_failed;
} QuantumDecodeWork;

/* Recovery is borrowed until the next decode/free. Standalone posterior views
 * retain the caller's input buffers; BP-wrapper views belong to workspace.bp.
 * A valid result always matches measured syndrome; logical success is separate.
 * optimality_proven means a Pauli bound or exhaustion proves the minimum of
 * the configured score (SWT or Pauli weight), never coset/physical ML. DAI-only
 * termination has proof=false and early_stop=QUANTUM_EARLY_DAI. */
typedef struct {
    DecodeStatus status;
    size_t length;
    const Pauli *recovery;
    double cost; /* Complete candidate score, distinct from SLVA ordering cost. */
    bool candidate_valid, syndrome_matched, optimality_proven, postprocess_invoked;
    QbpResult posterior;
    DecoderStats stats;
    QuantumDecodeWork work;
    DecodeStopReason stop_reason;
    QuantumEarlyStop early_stop; /* DAI uses stop_reason=NONE, not a proven bound. */
    double remaining_lower_bound, dai_threshold;
    double post_seconds; /* Multi-alpha: sum of LC-GCD CPU seconds, excluding BP. */
} QuantumDecodeResult;

typedef struct { 
    bool syndrome_matched, logical_success; 
} QuantumRecoveryCheck;

/* Resource-cap failure returns DECODE_TRUNCATED and leaves workspace empty. */
DecodeStatus quantum_decoder_init(QuantumDecoderWorkspace *workspace,
                                  const QuantumCode *code, const QuantumLcgcdConfig *config);
void quantum_decoder_free(QuantumDecoderWorkspace *workspace);
/* Standalone post-processing of supplied posterior, including failed BP output.
 * Caller-owned posterior buffers must outlive the returned posterior view. */
DecodeStatus quantum_lcgcd_decode(QuantumDecoderWorkspace *workspace,
                                  const QbpResult *posterior, const BitVector *measured,
                                  QuantumDecodeResult *result);
/* Single QNMS run; post-process according to workspace.config.post_policy. */
DecodeStatus quantum_bp_lcgcd_decode(QuantumDecoderWorkspace *workspace,
                                     const QbpConfig *bp_config, const QbpPrior *prior,
                                     const BitVector *measured, QuantumDecodeResult *result);
/* Algorithm 1, starting from the shared Phase-I output for bp_config.
 * BP config is copied for each alpha; fixed_iterations must be false.
 * All list posteriors and the winner are saved in workspace-owned buffers.
 * Phase-I views retain caller ownership, as in standalone postprocessing. */
DecodeStatus quantum_multi_alpha_decode(QuantumDecoderWorkspace *workspace,
                                        const QbpConfig *bp_config, const QbpPrior *prior,
                                        const QbpResult *phase1, const BitVector *measured,
                                        QuantumDecodeResult *result);
/* E/R in original qubit order. Uses the offline S row space and reusable scratch;
 * no allocation/GE. Recovery need not match syndrome; both flags are reported. */
QuantumStatus quantum_recovery_check(QuantumDecoderWorkspace *workspace,
                                     const Pauli *physical_error, const Pauli *recovery,
                                     size_t length, QuantumRecoveryCheck *result);

#endif
