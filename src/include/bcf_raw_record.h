#ifndef DUCKHTS_BCF_RAW_RECORD_H
#define DUCKHTS_BCF_RAW_RECORD_H

/*
 * Canonical binary wire contract for read_bcf(..., include_raw_record := true)
 * and COPY ... (FORMAT vcf|bcf) record-passthrough mode.
 *
 * Layout (all integers little-endian, 52-byte fixed header followed by raw
 * htslib BCF shared and indiv buffers):
 *   [0..4)   magic "DHB1"
 *   [4..12)  uint64_t hdr_fingerprint (FNV-1a of contigs, ID dict, samples)
 *   [12..20) int64_t  pos (0-based)
 *   [20..28) int64_t  rlen
 *   [28..32) int32_t  rid
 *   [32..36) uint32_t qual_bits (IEEE-754 float bits, preserving bcf_float_missing)
 *   [36..38) uint16_t n_info
 *   [38..40) uint16_t n_allele
 *   [40..44) uint32_t fmt_sample_packed: low 8 bits n_fmt, high 24 bits n_sample
 *   [44..48) uint32_t shared_len
 *   [48..52) uint32_t indiv_len
 *   [52 .. 52+shared_len)                  rec->shared.s bytes
 *   [52+shared_len .. 52+shared_len+indiv_len) rec->indiv.s bytes
 */

#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include <htslib/kstring.h>
#include <htslib/vcf.h>

#define DUCKHTS_BCF_RAW_MAGIC0 'D'
#define DUCKHTS_BCF_RAW_MAGIC1 'H'
#define DUCKHTS_BCF_RAW_MAGIC2 'B'
#define DUCKHTS_BCF_RAW_MAGIC3 '1'
#define DUCKHTS_BCF_RAW_HDR_SIZE ((size_t)52)
#define DUCKHTS_BCF_RAW_MAX_BYTES ((size_t)(256u * 1024u * 1024u))

_Static_assert(sizeof(float) == sizeof(uint32_t), "float must be 32-bit IEEE-754");
_Static_assert(DUCKHTS_BCF_RAW_HDR_SIZE == 52, "BCF raw record header size must be 52 bytes");

static inline void duckhts_bcf_put_u16_le(uint8_t *p, uint16_t v) {
    p[0] = (uint8_t)(v & 0xffu);
    p[1] = (uint8_t)((v >> 8) & 0xffu);
}

static inline void duckhts_bcf_put_u32_le(uint8_t *p, uint32_t v) {
    p[0] = (uint8_t)(v & 0xffu);
    p[1] = (uint8_t)((v >> 8) & 0xffu);
    p[2] = (uint8_t)((v >> 16) & 0xffu);
    p[3] = (uint8_t)((v >> 24) & 0xffu);
}

static inline void duckhts_bcf_put_u64_le(uint8_t *p, uint64_t v) {
    for (int i = 0; i < 8; i++) {
        p[i] = (uint8_t)((v >> (8 * i)) & 0xffu);
    }
}

static inline uint16_t duckhts_bcf_get_u16_le(const uint8_t *p) {
    return (uint16_t)p[0] | ((uint16_t)p[1] << 8);
}

static inline uint32_t duckhts_bcf_get_u32_le(const uint8_t *p) {
    return (uint32_t)p[0] |
           ((uint32_t)p[1] << 8) |
           ((uint32_t)p[2] << 16) |
           ((uint32_t)p[3] << 24);
}

static inline uint64_t duckhts_bcf_get_u64_le(const uint8_t *p) {
    uint64_t v = 0;
    for (int i = 0; i < 8; i++) {
        v |= ((uint64_t)p[i] << (8 * i));
    }
    return v;
}

static inline uint64_t duckhts_bcf_fnv1a_bytes(uint64_t h, const void *data, size_t len) {
    const uint8_t *p = (const uint8_t *)data;
    for (size_t i = 0; i < len; i++) {
        h ^= (uint64_t)p[i];
        h *= UINT64_C(1099511628211);
    }
    return h;
}

static inline uint64_t duckhts_bcf_fnv1a_u32(uint64_t h, uint32_t v) {
    uint8_t buf[4];
    duckhts_bcf_put_u32_le(buf, v);
    return duckhts_bcf_fnv1a_bytes(h, buf, sizeof(buf));
}

static inline uint64_t duckhts_bcf_fnv1a_cstr(uint64_t h, const char *s) {
    const char *text = s ? s : "";
    size_t len = strlen(text);
    h = duckhts_bcf_fnv1a_u32(h, (uint32_t)(len & 0xffffffffu));
    return duckhts_bcf_fnv1a_bytes(h, text, len);
}

/*
 * Fingerprint the dictionaries that bcf1_t indices (rid, FILTER/INFO/FORMAT IDs,
 * and sample slots) reference. Two headers with the same fingerprint share
 * identical contig, tag-ID, and selected-sample layouts.
 */
static inline uint64_t duckhts_bcf_hdr_fingerprint(const bcf_hdr_t *hdr) {
    uint64_t h = UINT64_C(14695981039346656037);
    if (!hdr) return h;

    /* Contig dictionary */
    int n_ctg = hdr->n[BCF_DT_CTG];
    h = duckhts_bcf_fnv1a_u32(h, (uint32_t)n_ctg);
    for (int i = 0; i < n_ctg; i++) {
        const char *name = hdr->id[BCF_DT_CTG][i].key;
        h = duckhts_bcf_fnv1a_cstr(h, name);
    }

    /* ID dictionary (FILTER, INFO, FORMAT) */
    int n_id = hdr->n[BCF_DT_ID];
    h = duckhts_bcf_fnv1a_u32(h, (uint32_t)n_id);
    for (int i = 0; i < n_id; i++) {
        const char *key = hdr->id[BCF_DT_ID][i].key;
        const bcf_idinfo_t *val = hdr->id[BCF_DT_ID][i].val;
        h = duckhts_bcf_fnv1a_cstr(h, key);
        if (val) {
            h = duckhts_bcf_fnv1a_u32(h, val->info[0]);
            h = duckhts_bcf_fnv1a_u32(h, val->info[1]);
            h = duckhts_bcf_fnv1a_u32(h, val->info[2]);
        } else {
            h = duckhts_bcf_fnv1a_u32(h, UINT32_MAX);
        }
    }

    /* Selected samples */
    int n_samples = bcf_hdr_nsamples(hdr);
    h = duckhts_bcf_fnv1a_u32(h, (uint32_t)n_samples);
    for (int i = 0; i < n_samples; i++) {
        h = duckhts_bcf_fnv1a_cstr(h, hdr->samples[i]);
    }
    return h;
}

/*
 * Serialize a freshly read (synced) bcf1_t into a reusable scratch kstring_t.
 * Returns 1 on success, 0 on overflow/OOM (writing err).
 */
static inline int duckhts_bcf_raw_record_encode(const bcf1_t *rec, uint64_t hdr_fingerprint,
                                                kstring_t *out, char *err, size_t err_size) {
    if (!rec || !out) {
        if (err && err_size) snprintf(err, err_size, "RAW_RECORD encode: invalid input");
        return 0;
    }
    size_t shared_len = rec->shared.l;
    size_t indiv_len = rec->indiv.l;
    if (shared_len > UINT32_MAX || indiv_len > UINT32_MAX ||
        shared_len > DUCKHTS_BCF_RAW_MAX_BYTES ||
        indiv_len > DUCKHTS_BCF_RAW_MAX_BYTES - shared_len ||
        DUCKHTS_BCF_RAW_HDR_SIZE > DUCKHTS_BCF_RAW_MAX_BYTES - shared_len - indiv_len) {
        if (err && err_size) snprintf(err, err_size, "RAW_RECORD encode: record exceeds maximum size");
        return 0;
    }
    size_t total = DUCKHTS_BCF_RAW_HDR_SIZE + shared_len + indiv_len;
    if (ks_resize(out, total) < 0) {
        if (err && err_size) snprintf(err, err_size, "RAW_RECORD encode: out of memory");
        return 0;
    }
    uint8_t *dst = (uint8_t *)out->s;
    dst[0] = DUCKHTS_BCF_RAW_MAGIC0;
    dst[1] = DUCKHTS_BCF_RAW_MAGIC1;
    dst[2] = DUCKHTS_BCF_RAW_MAGIC2;
    dst[3] = DUCKHTS_BCF_RAW_MAGIC3;
    duckhts_bcf_put_u64_le(dst + 4, hdr_fingerprint);
    duckhts_bcf_put_u64_le(dst + 12, (uint64_t)(int64_t)rec->pos);
    duckhts_bcf_put_u64_le(dst + 20, (uint64_t)(int64_t)rec->rlen);
    duckhts_bcf_put_u32_le(dst + 28, (uint32_t)rec->rid);
    uint32_t qual_bits = 0;
    memcpy(&qual_bits, &rec->qual, sizeof(qual_bits));
    duckhts_bcf_put_u32_le(dst + 32, qual_bits);
    duckhts_bcf_put_u16_le(dst + 36, (uint16_t)rec->n_info);
    duckhts_bcf_put_u16_le(dst + 38, (uint16_t)rec->n_allele);
    uint32_t fmt_sample = ((uint32_t)(rec->n_fmt & 0xffu)) |
                          (((uint32_t)(rec->n_sample & 0xffffffu)) << 8);
    duckhts_bcf_put_u32_le(dst + 40, fmt_sample);
    duckhts_bcf_put_u32_le(dst + 44, (uint32_t)shared_len);
    duckhts_bcf_put_u32_le(dst + 48, (uint32_t)indiv_len);
    if (shared_len > 0) {
        memcpy(dst + DUCKHTS_BCF_RAW_HDR_SIZE, rec->shared.s, shared_len);
    }
    if (indiv_len > 0) {
        memcpy(dst + DUCKHTS_BCF_RAW_HDR_SIZE + shared_len, rec->indiv.s, indiv_len);
    }
    out->l = total;
    return 1;
}

/*
 * Deserialize a RAW_RECORD blob into rec, verifying magic, length bounds,
 * and header fingerprint match. Returns 1 on success, 0 on error.
 */
static inline int duckhts_bcf_raw_record_decode(const uint8_t *blob, size_t blob_len,
                                                uint64_t expected_fingerprint,
                                                const bcf_hdr_t *src_hdr,
                                                bcf1_t *rec, char *err, size_t err_size) {
    if (!blob || blob_len < DUCKHTS_BCF_RAW_HDR_SIZE) {
        if (err && err_size) snprintf(err, err_size, "RAW_RECORD blob is truncated or empty");
        return 0;
    }
    if (blob[0] != DUCKHTS_BCF_RAW_MAGIC0 || blob[1] != DUCKHTS_BCF_RAW_MAGIC1 ||
        blob[2] != DUCKHTS_BCF_RAW_MAGIC2 || blob[3] != DUCKHTS_BCF_RAW_MAGIC3) {
        if (err && err_size) snprintf(err, err_size, "RAW_RECORD blob has invalid magic (expected read_bcf include_raw_record := true)");
        return 0;
    }
    uint64_t fingerprint = duckhts_bcf_get_u64_le(blob + 4);
    if (fingerprint != expected_fingerprint) {
        if (err && err_size) {
            snprintf(err, err_size,
                     "RAW_RECORD header fingerprint does not match HEADER_FROM / SAMPLES");
        }
        return 0;
    }
    int64_t pos = (int64_t)duckhts_bcf_get_u64_le(blob + 12);
    int64_t rlen = (int64_t)duckhts_bcf_get_u64_le(blob + 20);
    int32_t rid = (int32_t)duckhts_bcf_get_u32_le(blob + 28);
    uint32_t qual_bits = duckhts_bcf_get_u32_le(blob + 32);
    uint16_t n_info = duckhts_bcf_get_u16_le(blob + 36);
    uint16_t n_allele = duckhts_bcf_get_u16_le(blob + 38);
    uint32_t fmt_sample = duckhts_bcf_get_u32_le(blob + 40);
    uint32_t n_fmt = fmt_sample & 0xffu;
    uint32_t n_sample = fmt_sample >> 8;
    uint32_t shared_len = duckhts_bcf_get_u32_le(blob + 44);
    uint32_t indiv_len = duckhts_bcf_get_u32_le(blob + 48);

    if ((size_t)shared_len > blob_len - DUCKHTS_BCF_RAW_HDR_SIZE ||
        (size_t)indiv_len != blob_len - DUCKHTS_BCF_RAW_HDR_SIZE - (size_t)shared_len) {
        if (err && err_size) snprintf(err, err_size, "RAW_RECORD payload length mismatch");
        return 0;
    }
    if (src_hdr) {
        if (rid < 0 || rid >= src_hdr->n[BCF_DT_CTG]) {
            if (err && err_size) snprintf(err, err_size, "RAW_RECORD contig id out of range for HEADER_FROM");
            return 0;
        }
        if ((int)n_sample != bcf_hdr_nsamples(src_hdr)) {
            if (err && err_size) {
                snprintf(err, err_size, "RAW_RECORD sample count (%u) does not match HEADER_FROM (%d)",
                         n_sample, bcf_hdr_nsamples(src_hdr));
            }
            return 0;
        }
    }

    bcf_clear(rec);
    rec->pos = (hts_pos_t)pos;
    rec->rlen = (hts_pos_t)rlen;
    rec->rid = rid;
    memcpy(&rec->qual, &qual_bits, sizeof(rec->qual));
    rec->n_info = n_info;
    rec->n_allele = n_allele;
    rec->n_fmt = n_fmt;
    rec->n_sample = n_sample;

    if (shared_len > 0) {
        if (ks_resize(&rec->shared, shared_len) < 0) {
            if (err && err_size) snprintf(err, err_size, "RAW_RECORD decode: out of memory");
            return 0;
        }
        memcpy(rec->shared.s, blob + DUCKHTS_BCF_RAW_HDR_SIZE, shared_len);
    }
    rec->shared.l = shared_len;

    if (indiv_len > 0) {
        if (ks_resize(&rec->indiv, indiv_len) < 0) {
            if (err && err_size) snprintf(err, err_size, "RAW_RECORD decode: out of memory");
            return 0;
        }
        memcpy(rec->indiv.s, blob + DUCKHTS_BCF_RAW_HDR_SIZE + shared_len, indiv_len);
    }
    rec->indiv.l = indiv_len;
    rec->unpacked = 0;
    rec->errcode = 0;
    return 1;
}

#endif
