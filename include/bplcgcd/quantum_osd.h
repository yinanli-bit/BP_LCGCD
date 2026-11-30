#ifndef BPLCGCD_QUANTUM_OSD_H
#define BPLCGCD_QUANTUM_OSD_H

#ifdef __cplusplus
extern "C" {
#endif

#include "bplcgcd/quantum_decoder.h"

typedef struct QuantumOsdWorkspace QuantumOsdWorkspace;
enum { QUANTUM_OSD_ORDER = 10, QUANTUM_OSD_CANDIDATES = 1 << QUANTUM_OSD_ORDER };

/* Initialize once with a NULL handle. code is borrowed and must outlive it.
 * Requires 2*n-rank(Hsyn) >= 10; smaller codes are not automatically downgraded. */
DecodeStatus quantum_osd_init(QuantumOsdWorkspace **workspace, const QuantumCode *code);
void quantum_osd_free(QuantumOsdWorkspace *workspace);

/* Panteleev--Kalachev qOSD-10 on an already computed QNMS result.
 * Matched BP returns its Pauli hard decision directly (zero candidates).
 * Failed BP sorts qubits by pI, builds the complete information set, and scores
 * all 1024 assignments by symplectic weight, independently of LC's limits.
 * cost is symplectic weight on the postprocessed path, not posterior SWT.
 * Recovery is borrowed until next decode/free; posterior remains caller-owned.
 * Minimum within this list does not prove global/coset ML optimality. */
DecodeStatus quantum_bp_osd_decode(QuantumOsdWorkspace *workspace,
                                  const QbpResult *posterior, const BitVector *measured,
                                  QuantumDecodeResult *result);

#ifdef __cplusplus
}
#endif
#endif
