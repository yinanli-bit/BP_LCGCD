#include "bplcgcd/quantum_osd0.h"

#include <algorithm>
#include <climits>
#include <cstring>
#include <memory>
#include <new>
#include <stdexcept>
#include <vector>

#include "sort.hpp"
#include "gf2sparse_linalg.hpp"

/* Order-zero call sequence from quantumgizmos/ldpc osd.hpp (MIT),
 * Copyright (c) 2024 Joschka Roffe; see third_party/ldpc/LICENSE.
 * Use its generic sparse entry so bp.hpp and higher-order OSD are not included. */
struct QuantumOsd0Workspace {
    const QuantumCode *code;
    ldpc::gf2sparse::GF2Sparse<> pcm;
    std::vector<double> llr, reliability;
    std::vector<int> column_ordering;
    std::vector<PauliSwt> swt;
    std::vector<PartialSwt> partial;
    std::vector<uint8_t> hard, syndrome, checked;
    std::vector<Pauli> recovery;
    std::unique_ptr<ldpc::gf2sparse_linalg::RowReduce<>> solver;

    explicit QuantumOsd0Workspace(const QuantumCode *c)
        : code(c), pcm(static_cast<int>(c->hsyn.rows), static_cast<int>(c->hsyn.cols)),
          llr(c->hsyn.cols), reliability(c->hsyn.cols), column_ordering(c->hsyn.cols),
          swt(c->graph.cols), partial(c->graph.cols), hard(c->hsyn.cols),
          syndrome(c->hsyn.rows), checked(c->hsyn.rows), recovery(c->graph.cols)
    {
        for (size_t r=0; r<c->hsyn.rows; ++r)
            for (size_t j=0; j<c->hsyn.cols; ++j)
                if (c->hsyn.data[r*c->hsyn.cols+j])
                    pcm.insert_entry(static_cast<int>(r), static_cast<int>(j));
        solver=std::make_unique<ldpc::gf2sparse_linalg::RowReduce<>>(pcm);
        solver->rref(false,true); /* Same offline setup as osd.hpp. */
    }
};

DecodeStatus quantum_osd0_init(QuantumOsd0Workspace **workspace, const QuantumCode *code)
{
    if (!workspace || *workspace || !code || !code->hsyn.data)
        return DECODE_INVALID_ARGUMENT;
    if (code->hsyn.rows>INT_MAX || code->hsyn.cols>INT_MAX)
        return DECODE_DIMENSION_MISMATCH;
    try {
        *workspace=new QuantumOsd0Workspace(code);
        return DECODE_SUCCESS;
    } catch (const std::bad_alloc &) {
        return DECODE_ALLOCATION_FAILED;
    } catch (const std::exception &) {
        return DECODE_INVALID_ARGUMENT;
    }
}

void quantum_osd0_free(QuantumOsd0Workspace *workspace)
{
    delete workspace;
}

static DecodeStatus soft_status(QuantumStatus status)
{
    return status==QUANTUM_OK ? DECODE_SUCCESS :
           status==QUANTUM_NUMERIC_ERROR ? DECODE_NUMERIC_ERROR : DECODE_INVALID_ARGUMENT;
}

DecodeStatus quantum_bp_osd0_decode(QuantumOsd0Workspace *w, const QbpResult *post,
                                   const BitVector *measured, QuantumDecodeResult *out)
{
    if (!out) return DECODE_INVALID_ARGUMENT;
    *out=QuantumDecodeResult{};
    if (!w || !post || !post->hard_estimate || !measured || !measured->data)
        return out->status=DECODE_INVALID_ARGUMENT;
    size_t n=w->code->graph.cols, m=w->code->graph.rows;
    if (post->length!=n || measured->length!=m)
        return out->status=DECODE_DIMENSION_MISMATCH;
    out->length=n;
    out->posterior=*post;
    out->recovery=w->recovery.data();
    if (post->syndrome_matched) {
        std::copy_n(post->hard_estimate, n, w->recovery.begin());
        out->candidate_valid=out->syndrome_matched=true;
        return out->status=DECODE_SUCCESS;
    }

    out->postprocess_invoked=true;
    try {
        DecodeStatus status=soft_status(qbp_posterior_to_swt(post, w->swt.data()));
        if (status!=DECODE_SUCCESS) return out->status=status;
        BitVector hard={2*n,w->hard.data()};
        status=soft_status(quantum_swt_to_partial(w->swt.data(),n,w->partial.data(),
                                                 &hard,w->reliability.data()));
        if (status!=DECODE_SUCCESS) return out->status=status;
        for (size_t i=0; i<n; ++i) {
            /* log(P(bit=0)/P(bit=1)), 2024 Eq. (13)-(15). Do not take abs:
             * upstream sort.hpp orders signed values, including negative LLRs. */
            w->llr[i]=w->partial[i].x[1]-w->partial[i].x[0];
            w->llr[n+i]=w->partial[i].z[1]-w->partial[i].z[0];
        }
        std::copy_n(measured->data,m,w->syndrome.begin());
        /* Exactly the order-zero branch of OsdDecoder::decode; no hard XOR,
         * absolute-value sort, high-order TEPs or alternative solver. */
        ldpc::sort::soft_decision_col_sort(w->llr,w->column_ordering,static_cast<int>(2*n));

        const auto &binary=w->solver->fast_solve(w->syndrome,w->column_ordering); //在线消元
        static const Pauli labels[]={PAULI_I,PAULI_Z,PAULI_X,PAULI_Y};
        for (size_t i=0; i<n; ++i) {
            w->recovery[i]=labels[2*binary[i]+binary[n+i]];
            out->cost+=w->swt[i].w[w->recovery[i]];
        }
        out->stats.candidates_evaluated=1;
        BitVector checked={m,w->checked.data()};
        quantum_code_syndrome(w->code,w->recovery.data(),n,&checked);
        if (std::memcmp(checked.data,measured->data,m))
            return out->status=DECODE_INCONSISTENT_SYNDROME;
        if (!std::isfinite(out->cost)) return out->status=DECODE_NUMERIC_ERROR;
        out->candidate_valid=out->syndrome_matched=true;
        return out->status=DECODE_SUCCESS;
    } catch (const std::bad_alloc &) {
        return out->status=DECODE_ALLOCATION_FAILED;
    } catch (const std::exception &) {
        return out->status=DECODE_INVALID_ARGUMENT;
    }
}
