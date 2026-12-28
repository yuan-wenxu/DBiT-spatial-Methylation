#define _POSIX_C_SOURCE 200809L

#include <htslib/khash.h>
#include <htslib/sam.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* The structures below are shared with methy_caller_native.py. */
typedef struct {
    const char *bam_path;
    const char *chrom;
    const char *reference;
    const char *cb_tag;
    int64_t start, stop, reference_start, reference_length;
    int64_t r1_left, r1_right, r2_left, r2_right;
    uint32_t min_base_quality;
    int min_mapping_quality, max_depth;
    int call_cg, call_ch, methylated_when_retained;
} CallOptions;

enum Context {
    NONE, CG, CA_PLUS, CC_PLUS, CT_PLUS, CA_MINUS, CC_MINUS, CT_MINUS
};

typedef struct {
    int64_t position;
    uint32_t methylated, unmethylated, context;
} CallRow;

typedef struct {
    char *barcode;
    CallRow *rows;
    size_t length, capacity;
} SpotCounts;

typedef struct {
    SpotCounts *spots;
    size_t length, capacity;
} CallCounts;

typedef struct {
    samFile *bam;
    hts_itr_t *region;
    int min_mapping_quality;
    int read_status;
} PileupInput;

KHASH_MAP_INIT_STR(barcodes, size_t)

/* These exact flags encode the assay's two conversion strands. */
enum { TOP_R1 = 99, TOP_R2 = 147, BOTTOM_R1 = 83, BOTTOM_R2 = 163 };

static int read_alignment(void *data, bam1_t *record)
{
    PileupInput *input = data;
    const unsigned excluded =
        BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FDUP;
    while ((input->read_status =
                sam_itr_next(input->bam, input->region, record)) >= 0) {
        unsigned flag = record->core.flag;
        if ((flag & excluded) || record->core.qual < input->min_mapping_quality)
            continue;
        if ((flag & BAM_FPAIRED) && !(flag & BAM_FPROPER_PAIR))
            continue;
        break;
    }
    return input->read_status;
}

/* The reference slice includes one neighboring base at each interval edge. */
static enum Context reference_context(const CallOptions *options,
                                      int64_t position)
{
    int64_t i = position - options->reference_start;
    const char *sequence = options->reference;
    if (sequence[i] == 'C' && i + 1 < options->reference_length) {
        switch (sequence[i + 1]) {
        case 'G': return options->call_cg ? CG : NONE;
        case 'A': return options->call_ch ? CA_PLUS : NONE;
        case 'C': return options->call_ch ? CC_PLUS : NONE;
        case 'T': return options->call_ch ? CT_PLUS : NONE;
        }
    }
    if (options->call_ch && sequence[i] == 'G' && i > 0) {
        switch (sequence[i - 1]) {
        case 'T': return CA_MINUS;
        case 'G': return CC_MINUS;
        case 'A': return CT_MINUS;
        }
    }
    return NONE;
}

static int is_trimmed(const CallOptions *options, const bam1_t *record, int pos)
{
    int read1 = record->core.flag & BAM_FREAD1;
    int64_t left_trim = read1 ? options->r1_left : options->r2_left;
    int64_t right_trim = read1 ? options->r1_right : options->r2_right;
    int64_t from_start = (int64_t)pos + 1;
    int64_t from_end = record->core.l_qseq - pos;
    if (bam_is_rev(record))
        return from_end <= left_trim || from_start <= right_trim;
    return from_start <= left_trim || from_end <= right_trim;
}

/* Return whether the anchor was retained, or -1 if it cannot be called. */
static int retained_base(const bam_pileup1_t *read, enum Context context,
                         const CallOptions *options)
{
    const bam1_t *record = read->b;
    unsigned flag = record->core.flag;
    int top = flag == TOP_R1 || flag == TOP_R2;
    int bottom = flag == BOTTOM_R1 || flag == BOTTOM_R2;
    int plus = context < CA_MINUS;
    if ((!top && !bottom) || (context != CG && top != plus))
        return -1;

    int pos = read->qpos;
    int length = record->core.l_qseq;
    if (read->is_del || read->is_refskip || pos < 0 || pos >= length
        || bam_get_qual(record)[pos] < options->min_base_quality
        || is_trimmed(options, record, pos))
        return -1;

    const uint8_t *yd = bam_aux_get(record, "YD");
    if (yd && ((*yd == 'A' && bam_aux2A(yd) == 'u')
               || (*yd == 'Z' && strcmp(bam_aux2Z(yd), "u") == 0)))
        return -1;

    /* As in the Python caller, neighbors are adjacent in query sequence. */
    const uint8_t *sequence = bam_get_seq(record);
    char base = seq_nt16_str[bam_seqi(sequence, pos)];
    if (context == CG) {
        if (pos + 1 >= length || is_trimmed(options, record, pos + 1))
            return -1;
        char next = seq_nt16_str[bam_seqi(sequence, pos + 1)];
        if (base == 'C' && next == 'G')
            return 1;
        return (base == 'T' && next == 'G') || (base == 'C' && next == 'A')
               ? 0 : -1;
    }

    int neighbor_pos = plus ? pos + 1 : pos - 1;
    if (neighbor_pos < 0 || neighbor_pos >= length)
        return -1;
    char neighbor = seq_nt16_str[bam_seqi(sequence, neighbor_pos)];
    static const char expected[] = {0, 0, 'A', 'C', 'T', 'T', 'G', 'A'};
    char kept = plus ? 'C' : 'G';
    char converted = plus ? 'T' : 'A';
    int cc = context == CC_PLUS || context == CC_MINUS;
    if (neighbor != expected[context] && !(cc && neighbor == converted))
        return -1;
    return base == kept ? 1 : base == converted ? 0 : -1;
}

static void *grow_array(void *array, size_t *capacity, size_t item_size)
{
    size_t maximum = SIZE_MAX / item_size;
    if (*capacity >= maximum)
        return NULL;
    size_t next = *capacity < 16 ? 16 : *capacity + *capacity / 2;
    if (next > maximum)
        next = maximum;
    void *grown = realloc(array, next * item_size);
    if (grown)
        *capacity = next;
    return grown;
}

static SpotCounts *find_spot(CallCounts *counts, khash_t(barcodes) *barcodes,
                             const char *barcode)
{
    khiter_t entry = kh_get(barcodes, barcodes, barcode);
    if (entry != kh_end(barcodes))
        return counts->spots + kh_value(barcodes, entry);

    if (counts->length == counts->capacity) {
        SpotCounts *grown = grow_array(counts->spots, &counts->capacity,
                                       sizeof(*grown));
        if (!grown)
            return NULL;
        counts->spots = grown;
    }
    char *key = strdup(barcode);
    if (!key)
        return NULL;
    int inserted;
    entry = kh_put(barcodes, barcodes, key, &inserted);
    if (inserted < 0) {
        free(key);
        return NULL;
    }
    kh_value(barcodes, entry) = counts->length;
    SpotCounts *spot = counts->spots + counts->length++;
    *spot = (SpotCounts){ .barcode = key };
    return spot;
}

static int count_observation(SpotCounts *spot, int64_t position,
                             enum Context context, int methylated)
{
    /* Pileup advances in genomic order. Each position has one context. */
    if (!spot->length || spot->rows[spot->length - 1].position != position) {
        if (spot->length == spot->capacity) {
            CallRow *grown = grow_array(spot->rows, &spot->capacity,
                                        sizeof(*grown));
            if (!grown)
                return -1;
            spot->rows = grown;
        }
        spot->rows[spot->length++] = (CallRow){
            .position = position, .context = context
        };
    }
    CallRow *row = spot->rows + spot->length - 1;
    if (methylated)
        row->methylated++;
    else
        row->unmethylated++;
    return 0;
}

void dbitm_free_counts(CallCounts *counts)
{
    for (size_t i = 0; i < counts->length; i++) {
        free(counts->spots[i].rows);
        free(counts->spots[i].barcode);
    }
    free(counts->spots);
    *counts = (CallCounts){0};
}

const char *dbitm_count_interval(const CallOptions *options, CallCounts *counts)
{
    PileupInput input = { .min_mapping_quality = options->min_mapping_quality };
    sam_hdr_t *header = NULL;
    hts_idx_t *index = NULL;
    bam_mplp_t pileup = NULL;
    khash_t(barcodes) *barcodes = NULL;
    const char *error = "could not open BAM";
    input.bam = sam_open(options->bam_path, "rb");
    if (!input.bam)
        goto cleanup;
    error = "could not read BAM header or find chromosome";
    header = sam_hdr_read(input.bam);
    int tid = header ? sam_hdr_name2tid(header, options->chrom) : -1;
    if (tid < 0)
        goto cleanup;
    error = "could not query BAM index";
    index = sam_index_load3(input.bam, options->bam_path, NULL, 0);
    if (!index)
        goto cleanup;
    input.region = sam_itr_queryi(index, tid, options->start, options->stop);
    if (!input.region)
        goto cleanup;
    error = "could not initialize pileup";
    void *data[] = { &input };
    pileup = bam_mplp_init(1, read_alignment, data);
    if (!pileup || bam_mplp_init_overlaps(pileup) < 0)
        goto cleanup;
    bam_mplp_set_maxcnt(pileup, options->max_depth);
    /* The Python pileup has no fastafile argument, so it applies no BAQ. */

    error = "could not allocate barcode counts";
    barcodes = kh_init(barcodes);
    if (!barcodes)
        goto cleanup;

    hts_pos_t position;
    int depth, status;
    const bam_pileup1_t *reads;
    while ((status =
                bam_mplp64_auto(pileup, &tid, &position, &depth, &reads)) > 0) {
        if (position >= options->stop)
            break;
        if (position < options->start)
            continue;
        enum Context context = reference_context(options, position);
        if (context == NONE)
            continue;

        for (int i = 0; i < depth; i++) {
            int retained = retained_base(reads + i, context, options);
            if (retained < 0)
                continue;
            const uint8_t *tag = bam_aux_get(reads[i].b, options->cb_tag);
            if (!tag)
                continue;
            const char *barcode = bam_aux2Z(tag);
            if (!barcode) {
                error = "barcode tag is not a string";
                goto cleanup;
            }
            SpotCounts *spot = find_spot(counts, barcodes, barcode);
            if (!spot || count_observation(spot, position, context,
                    retained == options->methylated_when_retained) < 0)
                goto cleanup;
        }
    }
    error = status < 0 || input.read_status < -1
            ? "could not read BAM pileup" : NULL;

cleanup:
    kh_destroy(barcodes, barcodes);
    if (pileup)
        bam_mplp_destroy(pileup);
    hts_itr_destroy(input.region);
    hts_idx_destroy(index);
    sam_hdr_destroy(header);
    if (input.bam)
        sam_close(input.bam);
    return error;
}
