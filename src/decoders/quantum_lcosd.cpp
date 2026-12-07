#include "bplcgcd/quantum_lcosd.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <memory>
#include <new>

const QuantumLcosdConfig quantum_lcosd_defaults = {
    8, 1024, PRIOR_WEIGHT, 4096, 262144, 128*1024*1024
};

/* Only the basis policy differs from LC-GCD. Search state, local constraints,
 * SLVA, reconstruction and scoring belong to the existing decoder workspace. */
struct QuantumLcosdWorkspace {
    QuantumDecoderWorkspace search{};
    ~QuantumLcosdWorkspace() { quantum_decoder_free(&search); }
};

DecodeStatus quantum_lcosd_init(QuantumLcosdWorkspace **workspace,
                                const QuantumCode *code,const QuantumLcosdConfig *config)
{
    if (!config->candidate_limit) return DECODE_INVALID_ARGUMENT;
    try {
        auto w=std::make_unique<QuantumLcosdWorkspace>();
        QuantumLcgcdConfig cfg{};
        cfg.delta=config->delta;
        cfg.candidate_limit=config->candidate_limit;
        cfg.score_mode=config->score_mode;
        cfg.state_limit=config->state_limit;
        cfg.slva_max_candidates=config->slva_max_candidates;
        cfg.slva_max_bytes=config->slva_max_bytes;
        cfg.stop_policy=QUANTUM_STOP_DISABLED;
        cfg.dynamic_basis=true;
        DecodeStatus status=quantum_decoder_init(&w->search,code,&cfg);
        if (status==DECODE_SUCCESS) *workspace=w.release();
        return status;
    } catch (const std::bad_alloc &) {
        return DECODE_ALLOCATION_FAILED;
    }
}

void quantum_lcosd_free(QuantumLcosdWorkspace *workspace) { delete workspace; }

DecodeStatus quantum_bp_lcosd_decode(QuantumLcosdWorkspace *workspace,const QbpResult *post,
                                     const BitVector *measured,QuantumDecodeResult *out)
{
    QuantumDecoderWorkspace *w=&workspace->search;
    if (!post->syndrome_matched) {
        DecodeStatus status=quantum_lcgcd_decode(w,post,measured,out);
        out->work.phase1_failed=true;
        return status;
    }
    *out=QuantumDecodeResult{};
    out->length=w->code->graph.cols;
    out->posterior=*post;
    out->recovery=w->recovery;
    if (post->length!=out->length || measured->length!=w->code->graph.rows)
        return out->status=DECODE_DIMENSION_MISMATCH;
    std::copy_n(post->hard_estimate,out->length,w->recovery);
    quantum_code_syndrome(w->code,w->recovery,out->length,&w->syndrome);
    if (std::memcmp(w->syndrome.data,measured->data,measured->length))
        return out->status=DECODE_INCONSISTENT_SYNDROME;
    if (qbp_posterior_to_swt(post,w->swt)!=QUANTUM_OK)
        return out->status=DECODE_NUMERIC_ERROR;
    out->cost=quantum_candidate_cost(w->recovery,w->swt,out->length,w->config.score_mode);
    if (!std::isfinite(out->cost)) return out->status=DECODE_NUMERIC_ERROR;
    out->candidate_valid=out->syndrome_matched=true;
    return out->status=DECODE_SUCCESS;
}
