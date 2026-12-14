/* Small-code exhaustive oracle: integer metrics, set partitions, raw Hsyn.
 * It does not call production GE, local reconstruction or Viterbi to obtain
 * the expected candidates, ordering, winner or Pauli weight. */
#include "bplcgcd/quantum_decoder.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

static unsigned checks, cases;
static uint64_t largest_metric;
#define CHECK(c) do { if (!(c)) { fprintf(stderr,"%s:%d: %s\n",__FILE__,__LINE__,#c); exit(1); } ++checks; } while (0)

static long double lse(long double a,long double b)
{
    return fmaxl(a,b)+log1pl(expl(-fabsl(a-b)));
}
static int64_t qrel(long double x,const QuantizationConfig *q)
{
    int64_t v=(int64_t)floorl(x/q->resolution+.5L),m=(INT64_C(1)<<(q->width[Q_REL]-1))-1;
    return v>m ? m : v < -m ? -m : v;
}
static unsigned parity(unsigned x)
{
    unsigned p=0;
    while (x) { p^=x&1; x>>=1; }
    return p;
}
typedef struct { unsigned word,error; uint64_t cost; } Path;
typedef struct { uint64_t members,sequence; size_t free_length; } Group;

/* Brute-force Lawler groups, choosing each group's representative by a scan
 * of its full set, not by trellis survivors. Ties within a group choose the
 * numerically smallest TEP word (highest differing bit is zero). */
static void order_paths(const Path *paths,size_t length,unsigned *order,
                        uint64_t *nodes,size_t *peak)
{
    Group groups[64]={{UINT64_MAX,0,length}};
    size_t count=1,high=1; uint64_t sequence=1,expanded=0;
    for (size_t rank=0;rank<64;++rank) {
        size_t selected=0; unsigned winner=0; uint64_t minimum=UINT64_MAX;
        for (size_t g=0;g<count;++g) {
            unsigned representative=0; uint64_t cost=UINT64_MAX;
            for (unsigned p=0;p<64;++p)
                if ((groups[g].members>>p)&1) {
                    if (paths[p].cost<cost || (paths[p].cost==cost && paths[p].word<paths[representative].word)) {
                        representative=p; cost=paths[p].cost;
                    }
                }
            if (cost<minimum || (cost==minimum && groups[g].sequence<groups[selected].sequence)) {
                minimum=cost; winner=representative; selected=g;
            }
        }
        order[rank]=winner; nodes[rank]=expanded; peak[rank]=high;
        Group parent=groups[selected]; groups[selected]=groups[--count];
        size_t children=0;
        for (size_t j=parent.free_length;j-- > 0;) {
            uint64_t members=0;
            for (unsigned p=0;p<64;++p)
                if ((parent.members>>p)&1) {
                    unsigned difference=paths[p].word^paths[winner].word;
                    if ((difference>>j)==1) members|=UINT64_C(1)<<p;
                }
            if (members) {
                groups[count+children++]=(Group){members,sequence++,j};
            }
        }
        if (count+children+1>high) high=count+children+1;
        count+=children; expanded+=children!=0;
    }
    CHECK(count==0);
}

static void verify(QuantumCode *code,const QuantizationConfig *q,unsigned fixture,size_t delta,unsigned syndrome)
{
    double app[15];
    int64_t amax=(INT64_C(1)<<(q->width[Q_APP]-1))-1;
    for (size_t i=0;i<15;++i)
        app[i]=fixture==0 ? 0 : fixture==2 ? amax : (int)(i*11%23)-11;
    QbpResult post={.length=5,.post_x=app,.post_y=app+5,.post_z=app+10,.quantization=q};
    uint8_t measured_data[4];
    for (size_t r=0;r<4;++r) measured_data[r]=(syndrome>>r)&1;
    BitVector measured={4,measured_data};
    QuantumLcgcdConfig cfg={.delta=delta,.candidate_limit=64,.score_mode=PRIOR_WEIGHT,
        .stop_policy=QUANTUM_STOP_DISABLED,.quantization=q,.slva_max_candidates=512,.slva_max_bytes=1024*1024};
    QuantumDecoderWorkspace w={0};
    CHECK(quantum_decoder_init(&w,code,&cfg)==DECODE_SUCCESS);
    QuantumDecodeResult out;
    CHECK(quantum_lcgcd_decode(&w,&post,&measured,&out)==DECODE_SUCCESS);
    CHECK(w.syndrome_form.rank==4 && out.stats.candidates_evaluated==64);
    CHECK(out.stop_reason==DECODE_STOP_EXHAUSTED && out.optimality_proven);
    CHECK(out.early_stop==QUANTUM_EARLY_NONE && out.work.exhausted_stops==1);
#if QUANTIZATION_DIAGNOSTICS
    CHECK(w.quant_stats.count[Q_REL]==10);
#endif
    unsigned reference=0;
    for (size_t i=0;i<5;++i) {
        long double x=q->resolution*app[i],y=q->resolution*app[5+i],z=q->resolution*app[10+i];
        int64_t rx=qrel(lse(0,-z)-lse(-x,-y),q),rz=qrel(lse(0,-x)-lse(-z,-y),q);
        CHECK(w.reliability[i]==llabs(rx) && w.reliability[5+i]==llabs(rz));
        CHECK(w.reference.data[i]==(rx<0) && w.reference.data[5+i]==(rz<0));
        reference|=(unsigned)(rx<0)<<i; reference|=(unsigned)(rz<0)<<(5+i);
        double minimum=fmin(0,fmin(app[i],fmin(app[5+i],app[10+i])));
        CHECK(w.swt[i].w[PAULI_I]==-minimum*q->resolution);
        for (size_t p=0;p<3;++p) CHECK(w.swt[i].w[p+1]==(app[p*5+i]-minimum)*q->resolution);
    }
    /* Fixed basis membership and deterministic reliability/index tie order. */
    for (size_t i=0;i<4;++i) {
        size_t col=w.local.basis_order[i]; CHECK(w.syndrome_form.orig_to_sys[col]<4);
        if (i) {
            size_t prev=w.local.basis_order[i-1];
            CHECK(w.reliability[prev]>w.reliability[col] || (w.reliability[prev]==w.reliability[col] && prev<col));
        }
    }
    Path paths[64]; size_t count=0,length=6+delta;
    for (unsigned error=0;error<1024;++error) {
        unsigned actual=0;
        for (size_t r=0;r<4;++r) {
            unsigned row=0;
            for (size_t c=0;c<10;++c) row|=(unsigned)code->hsyn.data[r*10+c]<<c;
            actual|=parity(row&error)<<r;
        }
        if (actual!=syndrome) continue;
        unsigned word=0; uint64_t cost=0;
        for (size_t j=0;j<length;++j) {
            size_t col=j<delta ? w.local.basis_order[j] : w.syndrome_form.sys_to_orig[4+j-delta];
            CHECK(w.trellis.original_columns[j]==col);
            unsigned bit=((error^reference)>>col)&1;
            word|=bit<<j; cost+=bit*(uint64_t)w.reliability[col];
        }
        paths[count++]=(Path){word,error,cost};
        if (cost>largest_metric) largest_metric=cost;
    }
    CHECK(count==64);
    unsigned order[64]; uint64_t nodes[64]; size_t peaks[64];
    order_paths(paths,length,order,nodes,peaks);
    CHECK(slva_workspace_reset(&w.list,&w.trellis)==SLVA_OK);
    for (size_t rank=0;rank<64;++rank) {
        double cost;
        CHECK(slva_next(&w.list,&w.partial,&cost)==SLVA_OK);
        unsigned word=0;
        for (size_t j=0;j<length;++j) word|=(unsigned)w.partial.data[j]<<j;
        CHECK(word==paths[order[rank]].word && cost==paths[order[rank]].cost);
        CHECK(w.list.nodes_expanded==nodes[rank] && w.list.peak_paths==peaks[rank]);
    }
    double cost; CHECK(slva_next(&w.list,&w.partial,&cost)==SLVA_DONE);
    /* All budget prefixes for delta=2, selected boundaries for other deltas.
     * Compare both the last reconstructed candidate and the winning recovery. */
    unsigned best_error=0,best_weight=6;
    for (size_t rank=0;rank<64;++rank) {
        unsigned error=paths[order[rank]].error;
        unsigned weight=0;
        for (size_t i=0;i<5;++i) weight+=((error>>i)&1) || ((error>>(5+i))&1);
        if (weight<best_weight) { best_weight=weight; best_error=error; }
        if (delta!=2 && rank!=0 && rank!=6 && rank!=63) continue;
        w.config.candidate_limit=rank+1;
        DecodeStatus status=quantum_lcgcd_decode(&w,&post,&measured,&out);
        CHECK(status==(rank==63 ? DECODE_SUCCESS : DECODE_TRUNCATED));
        CHECK(out.candidate_valid && out.syndrome_matched && out.cost==best_weight);
        CHECK(out.stats.candidates_evaluated==rank+1 && out.work.lc_calls==1);
        CHECK(out.stop_reason==(rank==63 ? DECODE_STOP_EXHAUSTED : DECODE_STOP_BUDGET));
        CHECK(out.work.budget_stops==(rank!=63) && out.work.resource_stops==0);
        static const Pauli labels[]={PAULI_I,PAULI_Z,PAULI_X,PAULI_Y};
        for (size_t i=0;i<5;++i) {
            CHECK(w.candidate[i]==labels[2*((error>>i)&1)+((error>>(5+i))&1)]);
            CHECK(out.recovery[i]==labels[2*((best_error>>i)&1)+((best_error>>(5+i))&1)]);
        }
    }
    /* Necessary resource truncation, independently from candidate budget. */
    slva_free(&w.list);
    SlvaLimits limits={.max_candidates=1,.max_bytes=1024*1024};
    CHECK(slva_workspace_init(&w.list,length,(size_t)1<<delta,&limits)==SLVA_OK);
    w.config.candidate_limit=1024;
    CHECK(quantum_lcgcd_decode(&w,&post,&measured,&out)==DECODE_TRUNCATED);
    CHECK(out.stop_reason==DECODE_STOP_RESOURCE && out.stats.candidates_evaluated==1 && out.work.resource_stops==1);
    quantum_decoder_free(&w); ++cases;
}

static void sharing(QuantumCode *code)
{
    QuantizationConfig bp={{5,5,5,4,3,5},.8},lc=bp;
    lc.width[Q_REL]=2; /* Same BP, narrower marginal weights. */
    QuantumLcgcdConfig cfg={.delta=2,.candidate_limit=64,.score_mode=PRIOR_WEIGHT,
        .stop_policy=QUANTUM_STOP_DISABLED,.quantization=&lc,.slva_max_candidates=512,.slva_max_bytes=1024*1024};
    QuantumDecoderWorkspace w={0};
    CHECK(quantum_decoder_init(&w,code,&cfg)==DECODE_SUCCESS);
    double app[5]={15,15,15,15,15};
    QbpResult post={.length=5,.post_x=app,.post_y=app,.post_z=app,.quantization=&bp};
    uint8_t zeros[4]={0}; BitVector measured={4,zeros}; QuantumDecodeResult out;
    CHECK(quantum_lcgcd_decode(&w,&post,&measured,&out)==DECODE_SUCCESS);
    for (size_t i=0;i<10;++i) CHECK(w.reliability[i]==1);
    post.quantization=NULL;
    CHECK(quantum_lcgcd_decode(&w,&post,&measured,&out)==DECODE_INVALID_ARGUMENT);
    bp.resolution=.7; post.quantization=&bp;
    CHECK(quantum_lcgcd_decode(&w,&post,&measured,&out)==DECODE_INVALID_ARGUMENT);
    quantum_decoder_free(&w);
}

int main(int argc,char **argv)
{
    CHECK(argc==3);
    BinaryMatrix hx={0},hz={0};
    FILE *fp=fopen(argv[1],"r"); CHECK(fp); CHECK(binary_matrix_load(fp,&hx)==GF2_OK); fclose(fp);
    fp=fopen(argv[2],"r"); CHECK(fp); CHECK(binary_matrix_load(fp,&hz)==GF2_OK); fclose(fp);
    QuantumCode code={0}; CHECK(quantum_code_init(&code,&hx,&hz)==QUANTUM_OK);
    const QuantizationConfig ordinary={{5,5,5,4,3,5},.8},large={{31,31,31,31,31,31},.7};
    for (unsigned fixture=0;fixture<3;++fixture)
        for (size_t delta=0;delta<=4;++delta)
            for (unsigned syndrome=0;syndrome<16;++syndrome)
                verify(&code,fixture==2 ? &large : &ordinary,fixture,delta,syndrome);
    sharing(&code);
    Pauli y=PAULI_Y; CHECK(quantum_candidate_cost(&y,NULL,1,PRIOR_WEIGHT)==1);
    CHECK(largest_metric>UINT64_C(4294967295));
    quantum_code_free(&code); binary_matrix_free(&hx); binary_matrix_free(&hz);
    printf("quantized LC: %u cases, %u checks, max integer metric=%llu\n",cases,checks,
        (unsigned long long)largest_metric);
    return 0;
}
