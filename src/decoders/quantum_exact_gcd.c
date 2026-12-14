#include "bplcgcd/quantum_exact_gcd.h"
#include "bplcgcd/tep.h"
#include "quantum_bounds.h"

#include <fenv.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

static DecodeStatus quantum_status(QuantumStatus s)
{
    switch (s) {
    case QUANTUM_OK: return DECODE_SUCCESS;
    case QUANTUM_ALLOCATION_FAILED: return DECODE_ALLOCATION_FAILED;
    case QUANTUM_NUMERIC_ERROR: return DECODE_NUMERIC_ERROR;
    case QUANTUM_DIMENSION_MISMATCH: return DECODE_DIMENSION_MISMATCH;
    default: return DECODE_INVALID_ARGUMENT;
    }
}

void quantum_exact_free(QuantumExactWorkspace *w)
{
    if (!w) return;
    binary_systematic_free(&w->form);
    qbp_workspace_free(&w->bp);
    free(w->columns);
    free(w->swt);
    free(w->partial);
    free(w->rel);
    free(w->free_weights);
    free(w->candidate);
    free(w->winner);
    bit_vector_free(&w->reference);
    bit_vector_free(&w->residual);
    bit_vector_free(&w->transformed);
    bit_vector_free(&w->flips);
    bit_vector_free(&w->bits);
    bit_vector_free(&w->syndrome);
    *w = (QuantumExactWorkspace){0};
}

DecodeStatus quantum_exact_init(QuantumExactWorkspace *w, const QuantumCode *code)
{
    if (!w || w->code || !code || !code->hsyn.data) return DECODE_INVALID_ARGUMENT;
    size_t n = code->graph.cols, m = code->graph.rows, N = 2*n;
    QuantumExactWorkspace b = {.code=code};
    Gf2Status s = binary_matrix_systematize(&code->hsyn, &b.form);
    if (s != GF2_OK) return s == GF2_ALLOCATION_FAILED ? DECODE_ALLOCATION_FAILED : DECODE_INVALID_ARGUMENT;
    size_t r = b.form.rank, k = N-r;
    DecodeStatus status = DECODE_ALLOCATION_FAILED;
    b.columns = r ? malloc(k*r) : NULL; /* k*r <= allocated m*N */
    b.swt = calloc(n, sizeof(*b.swt));
    b.partial = calloc(n, sizeof(*b.partial));
    b.rel = calloc(N, sizeof(double));
    b.free_weights = calloc(k, sizeof(double));
    b.candidate = calloc(n, sizeof(Pauli));
    b.winner = calloc(n, sizeof(Pauli));
    if ((r && !b.columns) || !b.swt || !b.partial || !b.rel || !b.free_weights ||
        !b.candidate || !b.winner) goto fail;
    BitVector *v[] = {&b.reference,&b.residual,&b.transformed,&b.flips,&b.bits,&b.syndrome};
    size_t lengths[] = {N,m,m,N,N,m};
    for (size_t i = 0; i < sizeof(v)/sizeof(*v); ++i)
        if (bit_vector_init(v[i],lengths[i]) != GF2_OK) goto fail;
    for (size_t j = 0; j < k; ++j)
        for (size_t i = 0; i < r; ++i)
            b.columns[j*r+i] = b.form.reduced.data[i*N+r+j];
    status = quantum_status(qbp_workspace_init(&b.bp,code));
    if (status != DECODE_SUCCESS) goto fail;
    *w = b;
    return DECODE_SUCCESS;
fail:
    quantum_exact_free(&b);
    return status;
}

static bool valid_config(const QuantumExactConfig *cfg)
{
    if (!cfg || !cfg->limit) return false;
    if (cfg->score == PRIOR_WEIGHT) return cfg->stop == QUANTUM_STOP_DISABLED;
    return cfg->score == POSTERIOR_SWT && (cfg->stop == QUANTUM_STOP_DISABLED ||
           cfg->stop == QUANTUM_STOP_TRIVIAL || cfg->stop == QUANTUM_STOP_DAI);
}

static DecodeStatus prepare(QuantumExactWorkspace *w, const QbpResult *post, const BitVector *s)
{
    if (!post || post->quantization || post->syndrome_matched || !s || !s->data)
        return DECODE_INVALID_ARGUMENT;
    if (post->length != w->code->graph.cols || s->length != w->residual.length)
        return DECODE_DIMENSION_MISMATCH;
    QuantumStatus q = qbp_posterior_to_swt(post,w->swt);
    if (q == QUANTUM_OK)
        q = quantum_swt_to_partial(w->swt,post->length,w->partial,&w->reference,w->rel);
    if (q != QUANTUM_OK) return quantum_status(q);
    if (binary_matrix_multiply_vector(&w->code->hsyn,&w->reference,&w->residual) != GF2_OK)
        return DECODE_INVALID_ARGUMENT;
    for (size_t i = 0; i < s->length; ++i) w->residual.data[i] ^= s->data[i];
    Gf2Status status = binary_systematic_transform_syndrome(&w->form,&w->residual,&w->transformed);
    if (status == GF2_INCONSISTENT_SYNDROME) return DECODE_INCONSISTENT_SYNDROME;
    if (status != GF2_OK) return DECODE_INVALID_ARGUMENT;
    for (size_t j = w->form.rank; j < w->bits.length; ++j)
        w->free_weights[j-w->form.rank] = w->rel[w->form.sys_to_orig[j]];
    return DECODE_SUCCESS;
}

static bool reencode(QuantumExactWorkspace *w, const BitVector *measured)
{
    size_t r = w->form.rank, n = w->code->graph.cols;
    uint8_t *f = w->flips.data;
    memcpy(f,w->transformed.data,r);
    for (size_t j = r; j < 2*n; ++j)
        if (f[j])
            for (size_t i = 0; i < r; ++i) f[i] ^= w->columns[(j-r)*r+i];
    for (size_t j = 0; j < 2*n; ++j) {
        size_t col = w->form.sys_to_orig[j];
        w->bits.data[col] = f[j] ^ w->reference.data[col];
    }
    static const Pauli labels[] = {PAULI_I,PAULI_Z,PAULI_X,PAULI_Y};
    for (size_t i = 0; i < n; ++i)
        w->candidate[i] = labels[2*w->bits.data[i]+w->bits.data[n+i]];
    return quantum_code_syndrome(w->code,w->candidate,n,&w->syndrome) == QUANTUM_OK &&
           !memcmp(w->syndrome.data,measured->data,measured->length);
}

static DecodeStatus tep_error(TepStatus s, QuantumExactResult *out)
{
    if (s == TEP_ALLOCATION_FAILED) {
        out->reason = DECODE_STOP_RESOURCE;
        return DECODE_ALLOCATION_FAILED;
    }
    return s == TEP_NUMERIC_ERROR ? DECODE_NUMERIC_ERROR : DECODE_INVALID_ARGUMENT;
}

DecodeStatus quantum_exact_search(QuantumExactWorkspace *w, const QuantumExactConfig *cfg,
    const QbpResult *post, const BitVector *measured, QuantumExactTrace *trace, QuantumExactResult *out)
{
    if (!out) return DECODE_INVALID_ARGUMENT;
    *out = (QuantumExactResult){.status=DECODE_INVALID_ARGUMENT, .cost=INFINITY};
    if (!w || !w->code || !valid_config(cfg)) return out->status;
    size_t n = w->code->graph.cols, r = w->form.rank, k = 2*n-r;
    if (trace && (!trace->candidates || trace->capacity < cfg->limit ||
                  cfg->limit > SIZE_MAX/n/sizeof(Pauli))) return out->status;
    DecodeStatus status = prepare(w,post,measured);
    if (status != DECODE_SUCCESS) return out->status=status;
    out->post_invoked = true;
    out->bp_iterations = post->iterations_used;
    BitVector pattern = {k,w->flips.data+r};
    TepGenerator g = {0};
    TepStatus t = tep_generator_init_exact(&g,w->free_weights,k);
    if (t != TEP_OK) return out->status=tep_error(t,out);
    out->heap_peak = g.size;
    bool stopping = cfg->stop != QUANTUM_STOP_DISABLED;
    long double correction = 0;
    if (stopping) {
        correction = quantum_stop_correction(n,w->swt,w->reference.data,w->rel,
            w->form.sys_to_orig+r,k,w->bits.data,cfg->stop,&out->dai_threshold,&out->dai_qubits);
        /* The sum-error proof requires nearest rounding and no reassociation. */
        out->bound_unavailable = !isfinite(correction) || fegetround() != FE_TONEAREST;
#ifdef __FAST_MATH__
        out->bound_unavailable = true;
#endif
        if (out->bound_unavailable) stopping = false;
    }
    for (;;) {
        double partial;
        t = tep_generator_next(&g,&pattern,&partial);
        if (t != TEP_OK) { status=tep_error(t,out); break; }
        ++out->pops;
        if (g.size > out->heap_peak) out->heap_peak = g.size;
        if (!reencode(w,measured)) { status=DECODE_INVALID_CANDIDATE; break; }
        double score = quantum_candidate_cost(w->candidate,w->swt,n,cfg->score);
        if (!isfinite(score)) { status=DECODE_NUMERIC_ERROR; break; }
        if (trace) {
            memcpy(trace->candidates+out->evaluated*n,w->candidate,n*sizeof(Pauli));
            if (trace->partial_costs) trace->partial_costs[out->evaluated] = partial;
        }
        ++out->evaluated;
        if (score < out->cost) {
            if (out->best_index) ++out->updates;
            out->cost = score;
            out->best_index = out->evaluated;
            memcpy(w->winner,w->candidate,n*sizeof(Pauli));
        }
        if (!g.size) {
            out->proven = true;
            out->reason = DECODE_STOP_EXHAUSTED;
            break;
        }
        /* No early-stop credit on the last budgeted candidate. */
        if (out->evaluated == cfg->limit) {
            status = DECODE_TRUNCATED;
            out->reason = DECODE_STOP_BUDGET;
            break;
        }
        if (!stopping) continue;
        double next;
        ++out->peeks;
        t = tep_generator_peek(&g,&next);
        if (t != TEP_OK) { status=tep_error(t,out); break; }
        out->lower_bound = quantum_remaining_bound(correction,next);
        ++out->strict_tests;
        if (out->lower_bound >= out->cost) {
            out->reason = DECODE_STOP_BOUND;
            out->early = QUANTUM_EARLY_TRIVIAL;
            out->proven = true;
            break;
        }
        if (cfg->stop == QUANTUM_STOP_DAI) {
            ++out->dai_tests;
            if (out->lower_bound + out->dai_threshold >= out->cost) {
                out->early = QUANTUM_EARLY_DAI;
                break;
            }
        }
    }
    out->pushes = g.partial_patterns_generated;
    out->expanded = g.nodes_expanded;
    tep_generator_free(&g);
    if (status == DECODE_SUCCESS || status == DECODE_TRUNCATED) out->recovery = w->winner;
    return out->status=status;
}

DecodeStatus quantum_bp_exact_decode(QuantumExactWorkspace *w, const QuantumExactConfig *cfg,
    const QbpConfig *bp, const QbpPrior *prior, const BitVector *measured, QuantumExactResult *out)
{
    if (!out) return DECODE_INVALID_ARGUMENT;
    *out = (QuantumExactResult){.status=DECODE_INVALID_ARGUMENT,.cost=NAN};
    if (!w || !w->code || !valid_config(cfg) || !bp || bp->fixed_iterations || bp->quantization)
        return out->status;
    QbpResult post;
    DecodeStatus s = quantum_status(qbp_decode(&w->bp,bp,prior,measured,&post));
    if (s != DECODE_SUCCESS) return out->status=s;
    if (!post.syndrome_matched) return quantum_exact_search(w,cfg,&post,measured,NULL,out);
    out->bp_iterations = post.iterations_used;
    out->recovery = post.hard_estimate;
    return out->status=DECODE_SUCCESS;
}
