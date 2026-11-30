#ifndef BPLCGCD_QUANTUM_OSD0_H
#define BPLCGCD_QUANTUM_OSD0_H

#ifdef __cplusplus
extern "C" {
#endif

#include "bplcgcd/quantum_decoder.h"

typedef struct QuantumOsd0Workspace QuantumOsd0Workspace;

/* Initialize once with a NULL handle. code is borrowed and must outlive it.
 * Uses the pinned quantumgizmos/ldpc OSD_0 implementation, never its BP. */
DecodeStatus quantum_osd0_init(QuantumOsd0Workspace **workspace, const QuantumCode *code);
void quantum_osd0_free(QuantumOsd0Workspace *workspace);

/* Consume an already computed QNMS result. A matched BP result is returned
 * directly; otherwise OSD-0 solves Hsyn * (EX|EZ) = measured once. The signed
 * marginal LLR is passed unchanged to the upstream ascending column sort.
 * Recovery is borrowed until the next decode/free; posterior stays caller-owned.
 * OSD-0 produces one candidate and does not claim an ML optimality proof. */
DecodeStatus quantum_bp_osd0_decode(QuantumOsd0Workspace *workspace,
                                   const QbpResult *posterior, const BitVector *measured,
                                   QuantumDecodeResult *result);

#ifdef __cplusplus
}
#endif
#endif
