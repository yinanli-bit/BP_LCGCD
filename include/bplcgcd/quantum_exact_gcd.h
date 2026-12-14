#ifndef BPLCGCD_QUANTUM_EXACT_GCD_H
#define BPLCGCD_QUANTUM_EXACT_GCD_H

#include "bplcgcd/quantum_decoder.h"

typedef struct {
    size_t limit; /* Positive, including the zero flip. */
    QuantumScoreMode score;
    QuantumStopPolicy stop;
} QuantumExactConfig;

/* Optional diagnostic sink. Caller owns capacity*n Pauli slots and optionally
 * capacity partial costs (rounded down). No feedback to the decoder. */
typedef struct {
    size_t capacity;
    Pauli *candidates;
    double *partial_costs;
} QuantumExactTrace;

typedef struct {
    DecodeStatus status;
    DecodeStopReason reason;
    QuantumEarlyStop early; /* DAI-only: reason NONE, proof false. */
    const Pauli *recovery; /* Borrowed until workspace reuse/free, NULL on error. */
    bool proven, post_invoked, bound_unavailable;
    double cost, lower_bound, dai_threshold;
    size_t bp_iterations, evaluated, best_index, updates, heap_peak, dai_qubits;
    uint64_t pushes, pops, peeks, expanded, strict_tests, dai_tests;
} QuantumExactResult;

typedef struct {
    const QuantumCode *code;
    BinarySystematic form;
    uint8_t *columns; /* P transposed for sparse XOR re-encoding. */
    QbpWorkspace bp;
    PauliSwt *swt;
    PartialSwt *partial;
    double *rel, *free_weights;
    Pauli *candidate, *winner;
    BitVector reference, residual, transformed, flips, bits, syndrome;
} QuantumExactWorkspace;

/* Initialize once from {0}. code is borrowed. Only init performs GE. */
DecodeStatus quantum_exact_init(QuantumExactWorkspace *w, const QuantumCode *code);
void quantum_exact_free(QuantumExactWorkspace *w);

/* Standalone failed-posterior search. Normal budget stop returns
 * DECODE_TRUNCATED with a valid recovery. No logical labels are inputs. */
DecodeStatus quantum_exact_search(QuantumExactWorkspace *w, const QuantumExactConfig *cfg,
    const QbpResult *post, const BitVector *measured, QuantumExactTrace *trace, QuantumExactResult *out);

/* Single bounded floating QNMS. On convergence cost is not computed (NAN). */
DecodeStatus quantum_bp_exact_decode(QuantumExactWorkspace *w, const QuantumExactConfig *cfg,
    const QbpConfig *bp, const QbpPrior *prior, const BitVector *measured, QuantumExactResult *out);

#endif
