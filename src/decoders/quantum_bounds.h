#ifndef BPLCGCD_QUANTUM_BOUNDS_H
#define BPLCGCD_QUANTUM_BOUNDS_H

#include "bplcgcd/quantum_decoder.h"

/* Columns in original X|Z coordinates. mask is 2*n bytes of scratch.
 * projected counts the distinct qubits contributing to DAI. */
long double quantum_stop_correction(size_t n, const PauliSwt *swt, const uint8_t *reference,
    const double *reliability, const size_t *columns, size_t count, uint8_t *mask,
    QuantumStopPolicy policy, double *threshold, size_t *projected);
double quantum_remaining_bound(long double correction, double binary_next);
#endif
