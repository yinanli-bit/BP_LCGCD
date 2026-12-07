#ifndef BPLCGCD_QUANTUM_LCOSD_H
#define BPLCGCD_QUANTUM_LCOSD_H

#ifdef __cplusplus
extern "C" {
#endif

#include "bplcgcd/quantum_decoder.h"

typedef struct QuantumLcosdWorkspace QuantumLcosdWorkspace;
typedef struct {
    size_t delta; /* Global local constraints on the joint (EX|EZ) space. */
    uint64_t candidate_limit; /* Positive full Pauli budget per LCOSD call. */
    QuantumScoreMode score_mode;
    size_t state_limit, slva_max_candidates, slva_max_bytes;
} QuantumLcosdConfig;

extern const QuantumLcosdConfig quantum_lcosd_defaults; /* delta=8, list=1024, PRIOR_WEIGHT. */

/* General stabilizer codes: Hsyn=[Hz|Hx], Kb=2*n-rank(Hsyn), MREIS size Kb+delta.
 * code is borrowed. Initialize a NULL handle, free after use. No parameter
 * downgrade when delta exceeds rank(Hsyn). Heuristic stops are off. */
DecodeStatus quantum_lcosd_init(QuantumLcosdWorkspace **workspace,
                                const QuantumCode *code, const QuantumLcosdConfig *config);
void quantum_lcosd_free(QuantumLcosdWorkspace *workspace);

/* On BP failure, order all 2*n columns by marginal posterior reliability and
 * construct a joint MREIS by online GE. Reuse LC-GCD's constraints, SLVA,
 * reconstruction, syndrome checks and complete Pauli score. Ties keep first.
 * Recovery is borrowed until next decode/free. No BP is run by this function.
 * Exhaustion proves the configured score minimum, not a coset ML decision. */
DecodeStatus quantum_bp_lcosd_decode(QuantumLcosdWorkspace *workspace,
                                     const QbpResult *posterior, const BitVector *measured,
                                     QuantumDecodeResult *result);

#ifdef __cplusplus
}
#endif
#endif
