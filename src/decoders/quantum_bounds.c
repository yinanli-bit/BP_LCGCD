#include "quantum_bounds.h"

#include <math.h>
#include <float.h>
#include <string.h>

/*add_up()、sum_error()、nextafterl()：为了确保浮点误差不会导致错误提前停止。*/
static long double add_up(long double a, long double b)
{
    return nextafterl(a+b, INFINITY); 
}

/* Nonnegative double sums: |fl(sum)-sum| <= gamma_count*sum.
 * Upward evaluation also covers platforms where long double == double. */
static long double sum_error(size_t count, long double total)
{
    long double nu = nextafterl((long double)count*(DBL_EPSILON/2), INFINITY);
    if (nu >= 1) return INFINITY;
    long double gamma = nextafterl(nu/nextafterl(1-nu, -INFINITY), INFINITY);
    return nextafterl(gamma*total, INFINITY); //把求和结果朝 \(+\infty\) 推一点
}

/* 2025 Eq. (23) needs a Pauli lower bound, not raw marginal cost.
 * For each qubit C_i=max_P(B_i(P)-w_i(P)), so W(Q)>=B_M(Q)-sum C_i.
 * tests/quantum_decoder_test.c independently checks the bound and DAI mapping. */
long double quantum_stop_correction(size_t n, const PauliSwt *swt, const uint8_t *reference,
    const double *reliability, const size_t *columns, size_t count, uint8_t *mask,
    QuantumStopPolicy policy, double *threshold, size_t *projected)
{
    size_t N = 2*n;
    if (projected) *projected = 0;
    memset(mask, 0, N);
    long double binary_total = 0, pauli_total = 0, correction = 0;
    for (size_t j = 0; j < count; ++j) {
        size_t col = columns[j];
        mask[col] = 1;
        binary_total = add_up(binary_total, reliability[col]);
    }
    static const uint8_t x[] = {0,1,1,0}, z[] = {0,0,1,1};
    *threshold = 0;
    for (size_t i = 0; i < n; ++i) {
        long double worst = 0;
        double largest = 0, min1 = INFINITY, min2 = INFINITY;
        for (size_t p = 0; p < 4; ++p) {
            long double bx = mask[i] && (x[p] != reference[i]) ? reliability[i] : 0;
            long double bz = mask[n+i] && (z[p] != reference[n+i]) ? reliability[n+i] : 0;
            long double gap = nextafterl(add_up(bx,bz)-swt[i].w[p], INFINITY);
            worst = fmaxl(worst, gap);
            double weight = swt[i].w[p];
            largest = fmax(largest, weight);
            if (weight < min1) { min2=min1; min1=weight; }
            else if (weight < min2) min2=weight;
        }
        correction = add_up(correction, worst);
        pauli_total = add_up(pauli_total, largest);
        /* LRB is the unique qubit projection of Ac; count a mixed/Y qubit once. */
        if (policy == QUANTUM_STOP_DAI &&
            (!mask[i] || !mask[n+i])) {
            if (projected) ++*projected;
            double r = sqrt(min2), e = exp(-r); /* Eq. (26): second-smallest sqrt(weight). */
            *threshold += r*e/(1+e);       /* Eq. (25), overflow-safe. */
        }
    }
    return add_up(correction, add_up(sum_error(count,binary_total),
                                                  sum_error(n,pauli_total)));
}

double quantum_remaining_bound(long double correction, double binary_next)
{
    long double lower = nextafterl((long double)binary_next-correction, -INFINITY);
    if (lower <= 0) return 0;
    double bound = (double)lower;
    return (long double)bound > lower ? nextafter(bound,-INFINITY) : bound;
}
