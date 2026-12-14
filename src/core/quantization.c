#include "bplcgcd/quantization.h"
#include <math.h>

const QuantizationConfig quantization_config={{W_CH,W_APP,W_V2C,W_LAMBDA,W_C2V,W_REL},RESOLUTION};
const char *const quantization_kind_names[Q_COUNT]={"ch","app","v2c","lambda","c2v","rel"};

//2^(width-1) - 1
uint64_t quantization_max(unsigned width) 
{ return (UINT64_C(1)<<(width-1))-1; }

unsigned quantization_bits(uint64_t maximum)
{
    unsigned bits=0;
    while (maximum) {
        ++bits; 
        maximum>>=1; 
    }
    return bits;
}

double quantization_saturate(double q, QuantizationKind kind,
                             const QuantizationConfig *config, QuantizationStats *stats)
{
    double bound=(double)quantization_max(config->width[kind]);
    double value=q>bound ? bound : q < -bound ? -bound : q;
#if QUANTIZATION_DIAGNOSTICS
    ++stats->count[kind];
    stats->saturated[kind]+=q>bound || q < -bound;
    stats->zero[kind]+=value==0;
#else
    (void)stats;
#endif
    return value;
}

double quantization_encode(double x, QuantizationKind kind,
                           const QuantizationConfig *config, QuantizationStats *stats)
{
    return quantization_saturate(floor(x/config->resolution+.5),kind,config,stats);
    //floor(x/config->resolution+.5)把 x 四舍五入到最接近的 r 的整数倍,返回的是格数（整数）
}

double quantization_scale_5_8(double signed_q, const QuantizationConfig *config,
                              QuantizationStats *stats)
{
    int64_t numerator=5*(int64_t)signed_q+4;
    /* floor((5*q+4)/8), including negative nonmultiples; no signed shift. */
    int64_t rounded=numerator/8-(numerator<0 && numerator%8!=0);
    return quantization_saturate((double)rounded,Q_C2V,config,stats);
}

//安全检查
bool quantization_bp_fits(const QuantizationConfig *config, size_t max_degree)
{
    long double app=quantization_max(config->width[Q_CH]) + (long double)max_degree*quantization_max(config->width[Q_C2V]);
    return app<=0x1p53L; /* Other intermediates fit int64 with widths <=31. */
}

bool quantization_path_fits(const QuantizationConfig *config, size_t length)
{
    return length<=UINT64_C(9007199254740992)/quantization_max(config->width[Q_REL]);
}

//判断两个量化配置是否"等价"
bool quantization_bp_equal(const QuantizationConfig *a, const QuantizationConfig *b)
{
    if (!a || !b) 
        return a==b;
    if (a->resolution!=b->resolution) 
        return false;
    for (size_t i=0;i<Q_REL;++i) 
        if (a->width[i]!=b->width[i]) 
            return false;
    return true; /* The only fixed numerical model in this stage is Q-ref. */
}

void quantization_stats_add(QuantizationStats *sum, const QuantizationStats *value)
{
    for (size_t i=0;i<Q_COUNT;++i) {
        sum->count[i]+=value->count[i];
        sum->saturated[i]+=value->saturated[i];
        sum->zero[i]+=value->zero[i];
    }
}
