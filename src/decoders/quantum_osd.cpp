#include "bplcgcd/quantum_osd.h"

#include <algorithm>
#include <climits>
#include <cmath>
#include <cstring>
#include <memory>
#include <new>
#include <numeric>
#include <stdexcept>
#include <vector>

#include "gf2sparse_linalg.hpp"

/* Generic sparse GF(2) storage/LU from quantumgizmos/ldpc (MIT),
 * Copyright (c) 2024 Joschka Roffe; see third_party/ldpc/LICENSE.
 * qOSD candidate construction follows PK2021 Algorithms 1/3 and Section 3.2;
 * no upstream BP, OsdDecoder, binary-LLR sorting or fast_solve is used. */
struct QuantumOsdWorkspace {
    const QuantumCode *code;
    ldpc::gf2sparse::GF2Sparse<> pcm;
    std::unique_ptr<ldpc::gf2sparse_linalg::RowReduce<>> solver;
    size_t rank;
    std::vector<PauliSwt> swt;
    std::vector<double> log_pI;
    std::vector<int> qubit_order, column_ordering, information;
    std::vector<uint8_t> hard, candidate, syndrome, rhs, checked;
    std::vector<Pauli> recovery;

    explicit QuantumOsdWorkspace(const QuantumCode *c)
        : code(c), pcm(static_cast<int>(c->hsyn.rows), static_cast<int>(c->hsyn.cols)),
          rank(0), swt(c->graph.cols), log_pI(c->graph.cols),
          qubit_order(c->graph.cols), column_ordering(c->hsyn.cols),
          hard(c->hsyn.cols), candidate(c->hsyn.cols), syndrome(c->hsyn.rows),
          rhs(c->hsyn.rows), checked(c->hsyn.rows), recovery(c->graph.cols)
    {
        for (size_t r=0; r<c->hsyn.rows; ++r)
            for (size_t j=0; j<c->hsyn.cols; ++j)
                if (c->hsyn.data[r*c->hsyn.cols+j])
                    pcm.insert_entry(static_cast<int>(r), static_cast<int>(j));
        solver=std::make_unique<ldpc::gf2sparse_linalg::RowReduce<>>(pcm);
        rank=static_cast<size_t>(solver->rref(false,true));
        information.resize(c->hsyn.cols-rank);
    }
};

DecodeStatus quantum_osd_init(QuantumOsdWorkspace **workspace, const QuantumCode *code)
{
    if (!workspace || *workspace || !code || !code->hsyn.data)
        return DECODE_INVALID_ARGUMENT;
    if (code->hsyn.rows>INT_MAX || code->hsyn.cols>INT_MAX)
        return DECODE_DIMENSION_MISMATCH;
    try {
        auto w=std::make_unique<QuantumOsdWorkspace>(code);
        if (w->information.size()<QUANTUM_OSD_ORDER)
            return DECODE_DIMENSION_MISMATCH;
        *workspace=w.release();
        return DECODE_SUCCESS;
    } catch (const std::bad_alloc &) {
        return DECODE_ALLOCATION_FAILED;
    } catch (const std::exception &) {
        return DECODE_INVALID_ARGUMENT;
    }
}

void quantum_osd_free(QuantumOsdWorkspace *workspace)
{
    delete workspace;
}

static void prepare_information_set(QuantumOsdWorkspace *w, const QbpResult *post)
{
    size_t n=post->length;
    static const uint8_t xbit[]={0,1,1,0}, zbit[]={0,0,1,1};
    for (size_t i=0; i<n; ++i) {
        const double *cost=w->swt[i].w;
        double total=0;
        for (size_t p=0; p<4; ++p) total+=std::exp(-cost[p]);
        /* muP=log(qI/qP); SWT is muP-min(mu). Sorting log(pI) avoids
         * underflow and has exactly the same order as normalized pI. */
        w->log_pI[i]=-cost[PAULI_I]-std::log(total);
        w->hard[i]=xbit[post->hard_estimate[i]];
        w->hard[n+i]=zbit[post->hard_estimate[i]];
    }

    //对 qubit 进行排序
    std::iota(w->qubit_order.begin(),w->qubit_order.end(),0); //std::iota是标准库函数，用于填充连续整数。
    std::sort(w->qubit_order.begin(),w->qubit_order.end(),[w](int a,int b) {
        return w->log_pI[a]!=w->log_pI[b] ? w->log_pI[a]<w->log_pI[b] : a<b;
    });
    //构造二进制矩阵的列排序，(X_1,Z_1,X_2,Z_2,\ldots)，相邻X/Z变量始终属于同一个qubit
    for (size_t j=0; j<n; ++j) {
        /* Paper b(e) interleaves X/Z. Hsyn stores all X then all Z.
         * Pair columns per qubit; solver solutions retain ORIGINAL indices. */
        w->column_ordering[2*j]=w->qubit_order[j];
        w->column_ordering[2*j+1]=static_cast<int>(n)+w->qubit_order[j];
    }
    //高斯消元构造信息集
    w->solver->rref(false,true,w->column_ordering); // 完整在线消元，不能提前结束
    /* RowReduce partitions cols into greedy pivots J, then ordered complement I. */
    std::copy(w->solver->cols.begin()+w->rank,w->solver->cols.end(),w->information.begin());
}

/* Reuse one completed LU for every assignment. No allocations in this loop. */
//每调用一次，就生成一个候选错误模式，并返回它的辛重量
static size_t make_candidate(QuantumOsdWorkspace *w, unsigned assignment)
{
    std::copy(w->syndrome.begin(),w->syndrome.end(),w->rhs.begin()); //即令rhs=s
    for (size_t k=0; k<w->information.size(); ++k) {
        int col=w->information[k];
        uint8_t value=k<QUANTUM_OSD_ORDER ? (assignment>>k)&1u : w->hard[col]; //前10，枚举，否则保持硬判决
        w->candidate[col]=value;
        if (value)
            for (auto &entry : w->pcm.iterate_column(col))
                w->rhs[entry.row_index]^=1; //rhs=s+H_Ie_I
    }
    const auto &solution=w->solver->lu_solve(w->rhs); //recoding
    /* lu_solve zeroes all non-pivots; merge only J, preserving the assigned I. */
    for (size_t j=0; j<w->rank; ++j) {
        int col=w->solver->cols[j];
        w->candidate[col]=solution[col];//将主元变量的解填入候选错误模式
    }
    //计算辛重量
    size_t weight=0, n=w->code->graph.cols;
    for (size_t i=0; i<n; ++i) weight+=w->candidate[i] | w->candidate[n+i];
    return weight; /* Y=(1,1) contributes one, not two. */
}

DecodeStatus quantum_bp_osd_decode(QuantumOsdWorkspace *w, const QbpResult *post,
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
        std::copy_n(post->hard_estimate,n,w->recovery.begin());
        out->candidate_valid=out->syndrome_matched=true;
        return out->status=DECODE_SUCCESS;
    }

    out->postprocess_invoked=true;
    try {
        QuantumStatus status=qbp_posterior_to_swt(post,w->swt.data());
        if (status!=QUANTUM_OK)
            return out->status=status==QUANTUM_NUMERIC_ERROR ? DECODE_NUMERIC_ERROR : DECODE_INVALID_ARGUMENT;
        prepare_information_set(w,post);
        std::copy_n(measured->data,m,w->syndrome.begin());
        size_t best=n+1;
        static const Pauli labels[]={PAULI_I,PAULI_Z,PAULI_X,PAULI_Y};
        for (unsigned assignment=0; assignment<QUANTUM_OSD_CANDIDATES; ++assignment) {
            size_t weight=make_candidate(w,assignment);
            ++out->stats.candidates_evaluated;
            if (weight<best) {
                best=weight;
                for (size_t i=0; i<n; ++i)
                    w->recovery[i]=labels[2*w->candidate[i]+w->candidate[n+i]];
            }
        }
        out->cost=static_cast<double>(best);
        BitVector checked={m,w->checked.data()};
        quantum_code_syndrome(w->code,w->recovery.data(),n,&checked);
        if (std::memcmp(checked.data,measured->data,m))
            return out->status=DECODE_INCONSISTENT_SYNDROME;
        out->candidate_valid=out->syndrome_matched=true;
        return out->status=DECODE_SUCCESS;
    } catch (const std::bad_alloc &) {
        return out->status=DECODE_ALLOCATION_FAILED;
    } catch (const std::exception &) {
        return out->status=DECODE_INVALID_ARGUMENT;
    }
}
