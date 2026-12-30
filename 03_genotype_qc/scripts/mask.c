/* 03A 内部读写。一次读一条目标染色体，逐格检查后只写 GT、DP、GQ。
 * 文件关闭成功才报告计数。参数与输出路径由 03A_calls.py 明确传入。
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <htslib/tbx.h>
#include <htslib/vcf.h>

typedef long long Count;
typedef struct {
    Count source, non_snp, failed, dot, snps, empty;
    Count missing, partial, no_quality, dp_only, gq_only, both, called;
    Count no_dp, no_gq, first, middle, last;
} Totals;

static const char *chrom;
static Count position;

static void fail(const char *msg, const char *sample)
{
    fprintf(stderr, "03A %s:%lld %s %s\n", chrom, position, sample ? sample : "", msg);
    exit(EXIT_FAILURE);
}

/* 该记录整个 FORMAT 字段未记录时，按缺项处理，绝不把点号转成 0。 */
static int32_t *quality(bcf_hdr_t *h, bcf1_t *r, const char *key, int32_t **data, int *cap)
{
    int n = bcf_get_format_int32(h, r, key, data, cap);
    if (n == -3) return NULL;
    if (n != bcf_hdr_nsamples(h)) fail("DP 或 GQ 必须是单个整数", key);
    return *data;
}

/* 除了缺失标记，非法值一律停止。半缺失整格屏蔽，保留合格 GT 的顺序和相位。 */
static void mask(int32_t *gt, int dp, int gq, int min_dp, int min_gq,
                 const char *sample, Totals *t)
{
    int no_dp = dp == bcf_int32_missing, no_gq = gq == bcf_int32_missing;
    if ((!no_dp && dp < 0) || (!no_gq && gq < 0)) fail("DP 或 GQ 非法", sample);
    if (gt[1] == bcf_int32_vector_end && bcf_gt_is_missing(gt[0])) gt[1] = bcf_gt_missing;
    if (gt[0] < 0 || gt[0] > 5 || gt[1] < 0 || gt[1] > 5)
        fail("需要双等位二倍体 GT", sample);
    int gaps = bcf_gt_is_missing(gt[0]) + bcf_gt_is_missing(gt[1]);
    if (gaps == 2) ++t->missing;
    else if (gaps == 1) ++t->partial;
    else if (no_dp || no_gq) {
        ++t->no_quality;
        t->no_dp += no_dp;
        t->no_gq += no_gq;
    }
    else if (dp < min_dp && gq < min_gq) ++t->both;
    else if (dp < min_dp) ++t->dp_only;
    else if (gq < min_gq) ++t->gq_only;
    else {
        ++t->called;
        return;
    }
    gt[0] = gt[1] = bcf_gt_missing;
}

/* 单条序列的新表头不继承未经重算的 AC、AN、AF 或原始似然字段。 */
static bcf_hdr_t *header(bcf_hdr_t *src, Count length)
{
    bcf_hdr_t *h = bcf_hdr_init("w");
    if (!h || bcf_hdr_printf(h, "##contig=<ID=%s,length=%lld>", chrom, length) < 0 ||
        bcf_hdr_append(h, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Masked genotype\">") < 0 ||
        bcf_hdr_append(h, "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Source read depth\">") < 0 ||
        bcf_hdr_append(h, "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Source genotype quality\">") < 0)
        fail("BCF 表头创建失败", NULL);
    for (int i=0; i<bcf_hdr_nsamples(src); ++i)
        if (bcf_hdr_add_sample(h, src->samples[i]) < 0) fail("样本名错误", src->samples[i]);
    if (bcf_hdr_add_sample(h, NULL) < 0 || bcf_hdr_sync(h) < 0) fail("样本表头失败", NULL);
    return h;
}

static int base(const char *s)
{
    return s[0] && !s[1] && strchr("ACGTacgt", s[0]);
}

int main(int argc, char **argv)
{
    if (argc != 9) return 2;
    chrom = argv[3];
    Count length = atoll(argv[4]);
    int min_dp = atoi(argv[5]), min_gq = atoi(argv[6]), pass_only = atoi(argv[7]);
    htsFile *in = bcf_open(argv[1], "r");
    if (!in || hts_check_EOF(in) != 1) fail("输入截断或无法打开", NULL);
    bcf_hdr_t *h = bcf_hdr_read(in);
    if (!h || bcf_hdr_nsamples(h) < 1) fail("缺少样本", NULL);
    int n = bcf_hdr_nsamples(h), rid = bcf_hdr_name2id(h, chrom);
    if (rid < 0) fail("目标序列未声明", NULL);

    // 只使用 02B 指定的索引。直接按序列 ID 读取，避免把别名解释为坐标。
    tbx_t *tab = NULL;
    hts_idx_t *idx = NULL;
    hts_itr_t *iter = NULL;
    if (hts_get_format(in)->format == vcf) {
        tab = tbx_index_load2(argv[1], argv[2]);
        int tid = tab ? tbx_name2id(tab, chrom) : -1;
        if (tid >= 0) iter = tbx_itr_queryi(tab, tid, 0, length);
    } else {
        idx = bcf_index_load2(argv[1], argv[2]);
        if (idx) iter = bcf_itr_queryi(idx, rid, 0, length);
    }
    if (!iter) fail("输入索引定位失败", NULL);

    Totals t = {0};
    kstring_t line = {0,0,NULL};
    bcf_hdr_t *dest = header(h, length);
    bcf1_t *r = bcf_init(), *w = bcf_init();
    int32_t *gt = NULL, *depth = NULL, *score = NULL;
    int gc = 0, dc = 0, qc = 0, ret;
    htsFile *out = NULL;
    int32_t *blank = malloc(sizeof(*blank) * n);
    if (!r || !w || !blank) fail("内存不足", NULL);
    for (int j=0; j<n; ++j) blank[j] = bcf_int32_missing;
    while ((ret = tab ? tbx_itr_next(in,tab,iter,&line) : bcf_itr_next(in,iter,r)) >= 0) {
        if (tab && vcf_parse(&line,h,r) < 0) fail("VCF 解析错误", NULL);
        if (r->errcode || r->rid != rid || r->n_sample != (unsigned)n ||
            bcf_unpack(r, BCF_UN_ALL) < 0) fail("记录、序列名或样本维度错误", NULL);
        if (r->pos+1 <= position || r->pos >= length) {
            position = r->pos+1;
            fail("坐标重复、逆序或越界", NULL);
        }
        position = r->pos+1;
        ++t.source;
        if (r->n_allele != 2 || !base(r->d.allele[0]) || !base(r->d.allele[1])) {
            ++t.non_snp;
            continue;
        }
        if (!strcasecmp(r->d.allele[0],r->d.allele[1])) fail("REF 与 ALT 相同", NULL);
        if (!r->d.n_flt) {
            ++t.dot;
            if (pass_only) continue;
        } else if (r->d.n_flt != 1 || r->d.flt[0] != bcf_hdr_id2int(h,BCF_DT_ID,"PASS")) {
            ++t.failed;
            continue;
        }

        int ng = bcf_get_genotypes(h,r,&gt,&gc);
        if (ng == n) {
            // 一整行都是单点缺失时，HTSlib 每人只给一个槽位。
            for (int j=0; j<n; ++j)
                if (!bcf_gt_is_missing(gt[j])) fail("非二倍体 GT", h->samples[j]);
            if (gc < 2*n) {
                gt = realloc(gt, sizeof(*gt)*2*n);
                if (!gt) fail("内存不足", NULL);
                gc = 2*n;
            }
            memset(gt,0,sizeof(*gt)*2*n);
        } else if (ng != 2*n) fail("GT 缺失或非二倍体", NULL);
        int32_t *dp = quality(h,r,"DP",&depth,&dc);
        int32_t *gq = quality(h,r,"GQ",&score,&qc);
        if (!dp) dp = blank;
        if (!gq) gq = blank;
        Count prev = t.called;
        for (int j=0; j<n; ++j)
            mask(gt+2*j,dp[j],gq[j],min_dp,min_gq,h->samples[j],&t);
        t.empty += t.called == prev;

        if (!out) {
            out = bcf_open(argv[8], "wb");
            if (!out || bcf_hdr_write(out,dest) < 0) fail("无法写 BCF 表头", NULL);
            t.first = position;
        }
        if (!t.middle && position*2 >= length) t.middle = position;
        t.last = position;
        ++t.snps;
        bcf_clear(w);
        w->rid=0;
        w->pos=r->pos;
        w->qual=r->qual;
        if (bcf_update_alleles(dest,w,(const char **)r->d.allele,2) < 0 ||
            bcf_update_id(dest,w,r->d.id) < 0 ||
            (r->d.n_flt && bcf_add_filter(dest,w,bcf_hdr_id2int(dest,BCF_DT_ID,"PASS")) < 0) ||
            bcf_update_genotypes(dest,w,gt,2*n) < 0 ||
            bcf_update_format_int32(dest,w,"DP",dp,n) < 0 ||
            bcf_update_format_int32(dest,w,"GQ",gq,n) < 0 ||
            bcf_write(out,dest,w) < 0) fail("BCF 记录写出失败", NULL);
    }
    if (ret != -1) fail("输入流读取失败", NULL);
    if (out && bcf_close(out)) fail("BCF 关闭失败", NULL);
    if (bcf_close(in)) fail("输入关闭失败", NULL);
    hts_itr_destroy(iter);
    if (idx) hts_idx_destroy(idx);
    if (tab) tbx_destroy(tab);
    bcf_hdr_destroy(h); bcf_hdr_destroy(dest);
    bcf_destroy(r); bcf_destroy(w);
    free(line.s); free(gt); free(depth); free(score); free(blank);

    // 数值顺序对应 03A_calls.py 的 COUNTERS。位置仅供关闭后逐点回读。
    printf("%lld %lld %lld %lld %lld %lld %lld %lld %lld %lld %lld %lld %lld %lld %lld %lld %lld %lld\n",
        t.source,t.non_snp,t.failed,t.dot,t.snps,t.empty,t.missing,t.partial,t.no_quality,
        t.dp_only,t.gq_only,t.both,t.called,t.no_dp,t.no_gq,t.first,t.middle,t.last);
    return 0;
}
