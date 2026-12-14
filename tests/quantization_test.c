#include "bplcgcd/qbp.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

static unsigned checks, rounds;
#define CHECK(c) do { if (!(c)) { fprintf(stderr,"%s:%d: %s\n",__FILE__,__LINE__,#c); exit(1); } ++checks; } while (0)

/* Independent scalar reference: long-double rounding, integer saturation. */
static int64_t clip(int64_t value,unsigned width)
{
    int64_t maximum=(INT64_C(1)<<(width-1))-1;
    return value>maximum ? maximum : value < -maximum ? -maximum : value;
}
static int64_t encode(long double value,unsigned width,long double step)
{
    return clip((int64_t)floorl(value/step+.5L),width);
}

static void scalars(void)
{
    QuantizationConfig q={{5,5,5,4,3,5},.5};
    QuantizationStats stats={0};
    const double values[]={-8.25,-8,-7.75,-7.5,-.75,-.25,0,.25,.75,7.5,7.75,8,8.25};
    for (size_t i=0;i<sizeof(values)/sizeof(*values);++i)
        CHECK(quantization_encode(values[i],Q_CH,&q,&stats)==encode(values[i],5,.5L));
    CHECK(quantization_encode(-.25,Q_CH,&q,&stats)==0);
    CHECK(quantization_encode(.25,Q_CH,&q,&stats)==1);
    q.width[Q_C2V]=8;
    for (int64_t i=-127;i<=127;++i)
        CHECK(quantization_scale_5_8((double)i,&q,&stats)==(int64_t)floorl(5.L*i/8+.5L));
    CHECK(quantization_scale_5_8(-4,&q,&stats)==-2);
    CHECK(quantization_scale_5_8(4,&q,&stats)==3);
    stats=(QuantizationStats){0};
    CHECK(quantization_encode(7.5,Q_CH,&q,&stats)==15);
    CHECK(quantization_encode(7.74,Q_CH,&q,&stats)==15);
    CHECK(quantization_encode(7.75,Q_CH,&q,&stats)==15);
#if QUANTIZATION_DIAGNOSTICS
    CHECK(stats.count[Q_CH]==3 && stats.saturated[Q_CH]==1);
#else
    CHECK(stats.count[Q_CH]==0 && stats.saturated[Q_CH]==0);
#endif
    q.resolution=.7;
    CHECK(quantization_encode(-1.1,Q_CH,&q,&stats)==-2);
    CHECK(quantization_encode(1.1,Q_CH,&q,&stats)==2);
    CHECK(quantization_max(31)==1073741823);
    q.width[Q_C2V]=31;
    for (int64_t i=-1073741823;i<=1073741823;i+=1073741823)
        CHECK(quantization_scale_5_8((double)i,&q,&stats)==(int64_t)floorl(5.L*i/8+.5L));
    CHECK(quantization_bits(0)==0 && quantization_bits(15)==4 && quantization_bits(16)==5);
    CHECK(quantization_bp_fits(&q,12));
    CHECK(!quantization_bp_fits(&q,SIZE_MAX));
    CHECK(quantization_path_fits(&q,100));
    q.width[Q_REL]=31;
    size_t exact=UINT64_C(9007199254740992)/1073741823;
    CHECK(quantization_path_fits(&q,exact) && !quantization_path_fits(&q,exact+1));
    QuantizationConfig other=q;
    CHECK(quantization_bp_equal(NULL,NULL) && !quantization_bp_equal(&q,NULL));
    other.width[Q_REL]=3; CHECK(quantization_bp_equal(&q,&other));
    for (size_t k=0;k<Q_REL;++k) {
        other=q; ++other.width[k]; CHECK(!quantization_bp_equal(&q,&other));
    }
    other=q; other.resolution=.8; CHECK(!quantization_bp_equal(&q,&other));
}

#if QUANTIZATION_MODE == ON
/* Dense, integer Q-ref oracle. No sparse update/quantization functions are used. */
static long double lse(long double a,long double b)
{
    return fmaxl(a,b)+log1pl(expl(-fabsl(a-b)));
}

static Pauli stabilizer(const QuantumCode *code,size_t r,size_t c)
{
    static const Pauli labels[]={PAULI_I,PAULI_Z,PAULI_X,PAULI_Y};
    size_t k=r*code->graph.cols+c;
    return labels[2*code->hx.data[k]+code->hz.data[k]];
}

static void dense(const QuantumCode *code,const QuantizationConfig *q,const QbpPrior *prior,
                  const BitVector *measured,size_t iterations,bool fixed,QbpWorkspace *sparse)
{
    size_t n=code->graph.cols,m=code->graph.rows,nm=n*m;
    int64_t *storage=calloc(5*nm+6*n,sizeof(int64_t)); CHECK(storage);
    int64_t *v=storage,*lambda=v+3*nm,*c2v=lambda+nm,*app=c2v+nm,*ch=app+3*n;
    const double *source[]={prior->prior_x,prior->prior_y,prior->prior_z};
    Pauli *hard=malloc(n*sizeof(Pauli)); CHECK(hard);
    size_t singletons=0;
    for (size_t p=0;p<3;++p)
        for (size_t c=0;c<n;++c) {
            ch[p*n+c]=encode(source[p][c],q->width[Q_CH],q->resolution);
            for (size_t r=0;r<m;++r)
                v[p*nm+r*n+c]=clip(ch[p*n+c],q->width[Q_V2C]);
        }
    for (size_t r=0;r<m;++r) {
        size_t degree=0;
        for (size_t c=0;c<n;++c) degree+=stabilizer(code,r,c)!=PAULI_I;
        singletons+=degree==1;
    }
    size_t used=0;
    for (size_t it=0;it<iterations;++it) {
        for (size_t r=0;r<m;++r) {
            for (size_t c=0;c<n;++c) {
                Pauli s=stabilizer(code,r,c);
                if (s==PAULI_I) continue;
                size_t own=s-1,a=(own+1)%3,b=(own+2)%3;
                long double step=q->resolution;
                long double result=lse(0,-step*v[own*nm+r*n+c])-
                    lse(-step*v[a*nm+r*n+c],-step*v[b*nm+r*n+c]);
                lambda[r*n+c]=encode(result,q->width[Q_LAMBDA],step);
            }
            for (size_t c=0;c<n;++c) {
                if (stabilizer(code,r,c)==PAULI_I) continue;
                int64_t minimum=INT64_MAX;
                unsigned sign=measured->data[r];
                for (size_t j=0;j<n;++j) {
                    if (j==c || stabilizer(code,r,j)==PAULI_I) continue;
                    int64_t value=lambda[r*n+j]; sign^=value<0;
                    if (llabs(value)<minimum) minimum=llabs(value);
                }
                if (minimum==INT64_MAX) minimum=encode(50,q->width[Q_LAMBDA],q->resolution);
                long double scaled=5.L*(sign ? -minimum : minimum)/8;
                c2v[r*n+c]=clip((int64_t)floorl(scaled+.5L),q->width[Q_C2V]);
            }
        }
        for (size_t c=0;c<n;++c) {
            int64_t best=0; hard[c]=PAULI_I;
            for (size_t p=0;p<3;++p) {
                int64_t sum=ch[p*n+c];
                for (size_t r=0;r<m;++r) {
                    Pauli s=stabilizer(code,r,c);
                    if (s!=PAULI_I && s!=(Pauli)(p+1)) sum+=c2v[r*n+c];
                }
                app[p*n+c]=clip(sum,q->width[Q_APP]);
                if (app[p*n+c]<best) { best=app[p*n+c]; hard[c]=(Pauli)(p+1); }
            }
        }
        bool matched=true;
        for (size_t r=0;r<m;++r) {
            unsigned parity=0;
            for (size_t c=0;c<n;++c) {
                Pauli s=stabilizer(code,r,c);
                parity^=s!=PAULI_I && hard[c]!=PAULI_I && s!=hard[c];
            }
            matched &= parity==measured->data[r];
        }
        used=it+1;
        if ((!fixed && matched) || used==iterations) break;
        for (size_t p=0;p<3;++p)
            for (size_t r=0;r<m;++r)
                for (size_t c=0;c<n;++c) {
                    Pauli s=stabilizer(code,r,c);
                    v[p*nm+r*n+c]=clip(app[p*n+c]-(s!=(Pauli)(p+1) ? c2v[r*n+c] : 0),q->width[Q_V2C]);
                }
    }
    QbpConfig cfg={.max_iterations=iterations,.nms_scale=.625,.fixed_iterations=fixed,.quantization=q};
    QbpResult out;
    CHECK(qbp_decode(sparse,&cfg,prior,measured,&out)==QUANTUM_OK);
    CHECK(out.iterations_used==used && out.quantization==q);
    double *vout[]={sparse->v2c_x,sparse->v2c_y,sparse->v2c_z};
    const double *aout[]={out.post_x,out.post_y,out.post_z};
    for (size_t c=0;c<n;++c) {
        CHECK(out.hard_estimate[c]==hard[c]);
        for (size_t p=0;p<3;++p) {
            CHECK(aout[p][c]==app[p*n+c]);
            CHECK(sparse->channel[p*n+c]==ch[p*n+c]);
        }
    }
    for (size_t e=0;e<code->graph.edge_count;++e) {
        size_t k=code->graph.edges[e].row*n+code->graph.edges[e].col;
        CHECK(sparse->commutation[e]==lambda[k] && sparse->c2v[e]==c2v[k]);
        for (size_t p=0;p<3;++p) CHECK(vout[p][e]==v[p*nm+k]);
    }
#if QUANTIZATION_DIAGNOSTICS
    size_t E=code->graph.edge_count;
    CHECK(out.quant_stats->count[Q_CH]==3*n);
    CHECK(out.quant_stats->count[Q_APP]==3*n*used);
    CHECK(out.quant_stats->count[Q_V2C]==3*E*used);
    CHECK(out.quant_stats->count[Q_LAMBDA]==(E+singletons)*used);
    CHECK(out.quant_stats->count[Q_C2V]==E*used);
    CHECK(out.quant_stats->count[Q_REL]==0);
#endif
    free(storage); free(hard); ++rounds;
}

static void bp_oracle(const char *hx_path,const char *hz_path)
{
    BinaryMatrix hx={0},hz={0};
    FILE *fp=fopen(hx_path,"r"); CHECK(fp); CHECK(binary_matrix_load(fp,&hx)==GF2_OK); fclose(fp);
    fp=fopen(hz_path,"r"); CHECK(fp); CHECK(binary_matrix_load(fp,&hz)==GF2_OK); fclose(fp);
    QuantumCode code={0}; CHECK(quantum_code_init(&code,&hx,&hz)==QUANTUM_OK);
    QbpWorkspace w={0}; CHECK(qbp_workspace_init(&w,&code)==QUANTUM_OK);
    double values[15];
    for (size_t i=0;i<15;++i) values[i]=((int)(i*7%19)-8)*.31;
    QbpPrior prior={5,values,values+5,values+10};
    uint8_t syndrome[4]; BitVector measured={4,syndrome};
    const QuantizationConfig configs[]={{{5,5,5,4,3,5},.8},{{8,9,8,8,7,8},.7},
        {{3,4,3,3,2,3},.5},{{6,4,2,4,3,3},.5}};
    for (size_t q=0;q<sizeof(configs)/sizeof(*configs);++q)
        for (unsigned s=0;s<16;++s) {
            for (size_t r=0;r<4;++r) syndrome[r]=(s>>r)&1;
            for (size_t t=1;t<=4;++t) dense(&code,&configs[q],&prior,&measured,t,true,&w);
            dense(&code,&configs[q],&prior,&measured,4,false,&w);
        }
    qbp_workspace_free(&w); quantum_code_free(&code);
    binary_matrix_free(&hx); binary_matrix_free(&hz);
    /* Degree-one replacement and APP cancellation: sequential clipping gives
     * a different result, so this fixture detects clipping inside the sum. */
    uint8_t zeros[12]={0},ones[12],signs[12];
    memset(ones,1,12); memset(signs,0,6); memset(signs+6,1,6);
    hx=(BinaryMatrix){12,1,zeros}; hz=(BinaryMatrix){12,1,ones};
    CHECK(quantum_code_init(&code,&hx,&hz)==QUANTUM_OK);
    CHECK(qbp_workspace_init(&w,&code)==QUANTUM_OK);
    double zero=0; prior=(QbpPrior){1,&zero,&zero,&zero}; measured=(BitVector){12,signs};
    dense(&code,&configs[0],&prior,&measured,1,true,&w);
    CHECK(w.post_x[0]==0 && w.post_y[0]==0 && w.post_z[0]==0);
    dense(&code,&configs[0],&prior,&measured,3,true,&w);
    qbp_workspace_free(&w); quantum_code_free(&code);
}
#endif

int main(int argc,char **argv)
{
    scalars();
#if QUANTIZATION_MODE == ON
    CHECK(argc==3); bp_oracle(argv[1],argv[2]);
#else
    (void)argc; (void)argv;
#endif
    printf("quantization: %u checks, %u dense BP comparisons\n",checks,rounds);
    return 0;
}
