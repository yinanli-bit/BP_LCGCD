#include "bplcgcd/qbp.h"

#include <inttypes.h>
#include <stdlib.h>

static uint64_t calls;
static void report_calls(void) { fprintf(stderr,"test_qbp_calls=%" PRIu64 "\n",calls); }

QuantumStatus __real_qbp_decode(QbpWorkspace *,const QbpConfig *,const QbpPrior *,
                               const BitVector *,QbpResult *);
QuantumStatus __wrap_qbp_decode(QbpWorkspace *w,const QbpConfig *config,const QbpPrior *prior,
                               const BitVector *syndrome,QbpResult *result)
{
    if (!calls) atexit(report_calls);
    ++calls;
    return __real_qbp_decode(w,config,prior,syndrome,result);
}
