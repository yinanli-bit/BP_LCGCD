#ifndef BPLCGCD_QUANTIZATION_H
#define BPLCGCD_QUANTIZATION_H

#include "bplcgcd/quantization_config.h"
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef enum { Q_CH, Q_APP, Q_V2C, Q_LAMBDA, Q_C2V, Q_REL, Q_COUNT } QuantizationKind;
typedef struct {
    unsigned width[Q_COUNT];
    double resolution;
} QuantizationConfig;

typedef struct {
    uint64_t count[Q_COUNT], saturated[Q_COUNT], zero[Q_COUNT];
} QuantizationStats;

extern const QuantizationConfig quantization_config;
extern const char *const quantization_kind_names[Q_COUNT];

uint64_t quantization_max(unsigned width); /* 2^(width-1) - 1 */
unsigned quantization_bits(uint64_t maximum); /* Unsigned bits for [0,maximum]. */

/* Encoded integers in double buffers; nonlinear callers supply actual x=Delta*q. */
double quantization_saturate(double q, QuantizationKind kind,const QuantizationConfig *config, QuantizationStats *stats);

double quantization_encode(double x, QuantizationKind kind,
                           const QuantizationConfig *config, QuantizationStats *stats);
double quantization_scale_5_8(double signed_q, const QuantizationConfig *config, QuantizationStats *stats);

bool quantization_bp_fits(const QuantizationConfig *config, size_t max_degree);
bool quantization_path_fits(const QuantizationConfig *config, size_t length);
/* NULL is the existing floating context. REL is deliberately absent from BP's key. */
bool quantization_bp_equal(const QuantizationConfig *a, const QuantizationConfig *b);
void quantization_stats_add(QuantizationStats *sum, const QuantizationStats *value);

#ifdef __cplusplus
}
#endif
#endif
