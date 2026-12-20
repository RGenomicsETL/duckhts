/**
 * DuckHTS COPY ... TO (FORMAT vcf | FORMAT bcf) writers.
 *
 * Supports two mutually exclusive input contracts validated at bind:
 *   1. Record-passthrough (+ optional patch STRUCT):
 *        - 1 column:  (RAW_RECORD BLOB)
 *        - 2 columns: (RAW_RECORD BLOB, patch STRUCT(...))
 *      Requires HEADER_FROM matching the RAW_RECORD header fingerprint (after
 *      optional SAMPLES subsetting). Preserves all INFO and sample FORMAT/GT
 *      bytes without re-encoding, and applies optional pos, id, ref, alt, qual,
 *      filter, and info STRUCT updates via htslib.
 *   2. Direct SQL sites/records export:
 *        - 4 columns: (CHROM, POS, REF, ALT)
 *        - 7 columns: (CHROM, POS, ID, REF, ALT, QUAL, FILTER)
 *        - 8 columns: (CHROM, POS, ID, REF, ALT, QUAL, FILTER, INFO)
 *      ALT and FILTER accept VARCHAR or VARCHAR[]; INFO accepts VARCHAR or
 *      STRUCT(...). HEADER_FROM is optional (samples are stripped so the
 *      output header matches the sites-only records).
 *
 * Copyright (c) 2026 DuckHTS Authors
 * Licensed under MIT License
 */

#include "duckdb_extension.h"
DUCKDB_EXTENSION_EXTERN

#include <ctype.h>
#include <errno.h>
#include <inttypes.h>
#include <limits.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _WIN32
#include <windows.h>
#else
#include <pthread.h>
#endif

#include <htslib/hfile.h>
#include <htslib/hts.h>
#include <htslib/kstring.h>
#include <htslib/vcf.h>

#include "include/bcf_raw_record.h"
#include "include/bcf_scan.h"
#include "include/duckhts_output_file.h"
#include "include/hts_file_access.h"

#define DUCKHTS_COPY_MAX_THREADS 256
#define DUCKHTS_COPY_MAX_HEADER_LINES 16384
#define DUCKHTS_COPY_MAX_INFO_FIELDS 4096

typedef enum {
    DUCKHTS_COPY_FMT_VCF = 1,
    DUCKHTS_COPY_FMT_BCF = 2
} duckhts_copy_fmt_t;

typedef enum {
    DUCKHTS_COPY_COMP_AUTO = 0,
    DUCKHTS_COPY_COMP_BGZF = 1,
    DUCKHTS_COPY_COMP_UNCOMPRESSED = 2
} duckhts_copy_comp_t;

typedef enum {
    DUCKHTS_COPY_MODE_RAW = 1,
    DUCKHTS_COPY_MODE_SITES = 2
} duckhts_copy_mode_t;

typedef enum {
    PATCH_FIELD_POS = 1,
    PATCH_FIELD_ID,
    PATCH_FIELD_REF,
    PATCH_FIELD_ALT,
    PATCH_FIELD_QUAL,
    PATCH_FIELD_FILTER,
    PATCH_FIELD_INFO
} patch_field_kind_t;

typedef struct {
    char *tag;
    duckdb_type type_id;
    bool is_list;
    duckdb_type child_type_id;
    duckdb_type dec_internal;
    uint8_t dec_scale;
} copy_info_field_t;

typedef struct {
    patch_field_kind_t kind;
    duckdb_type type_id;
    bool is_list;
    duckdb_type child_type_id;
    duckdb_type dec_internal;
    uint8_t dec_scale;
    idx_t n_info_fields;
    copy_info_field_t *info_fields;
} patch_field_t;

typedef struct {
    duckhts_copy_fmt_t fmt;
    duckhts_copy_mode_t mode;
    idx_t col_count;
    duckdb_type col_types[8];
    bool col_is_list[8];
    duckdb_type col_child_types[8];
    duckdb_type col_dec_internal[8];
    uint8_t col_dec_scale[8];

    /* For MODE_RAW col 1 patch STRUCT */
    idx_t n_patch_fields;
    patch_field_t *patch_fields;

    /* For MODE_SITES col 7 INFO STRUCT (when col_types[7] == DUCKDB_TYPE_STRUCT) */
    idx_t n_sites_info_fields;
    copy_info_field_t *sites_info_fields;

    /* Options */
    char *header_from;
    char *samples;
    char **add_headers;
    idx_t n_add_headers;
    duckhts_copy_comp_t compression;
    int threads;
    bool overwrite;

    /* Connection file access for HEADER_FROM reads */
    duckhts_file_access_t *access;
} bcf_copy_bind_t;

typedef struct {
    htsFile *fp;
    bcf_hdr_t *src_hdr;
    bcf_hdr_t *out_hdr;
    uint64_t expected_fingerprint;
    bool needs_translate;
    bcf1_t *rec;

    /* Output staging state (unused for stdout) */
    char *output_path;
    bool is_stdout;
    duckhts_output_owner_t owner;
    bool finalized;
    bool failed;

    /* Reusable scratch buffers (protected by lock) */
    kstring_t str_buf;
    int32_t *int_buf;
    size_t int_cap;
    float *flt_buf;
    size_t flt_cap;

#ifdef _WIN32
    CRITICAL_SECTION lock;
#else
    pthread_mutex_t lock;
#endif
} bcf_copy_global_t;

static const char *copy_fmt_label(duckhts_copy_fmt_t fmt) {
    return fmt == DUCKHTS_COPY_FMT_BCF ? "COPY FORMAT bcf" : "COPY FORMAT vcf";
}

static char *copy_strdup(const char *s) {
    if (!s) return NULL;
    size_t n = strlen(s);
    char *out = (char *)malloc(n + 1);
    if (!out) return NULL;
    memcpy(out, s, n + 1);
    return out;
}

static int copy_strcasecmp(const char *a, const char *b) {
    while (*a && *b) {
        int ca = tolower((unsigned char)*a);
        int cb = tolower((unsigned char)*b);
        if (ca != cb) return ca - cb;
        a++;
        b++;
    }
    return tolower((unsigned char)*a) - tolower((unsigned char)*b);
}

static bool copy_ends_with_ci(const char *s, const char *suffix) {
    size_t sl = strlen(s);
    size_t fl = strlen(suffix);
    if (fl > sl) return false;
    return copy_strcasecmp(s + sl - fl, suffix) == 0;
}

static bool copy_is_int_type(duckdb_type t) {
    return t == DUCKDB_TYPE_INTEGER || t == DUCKDB_TYPE_BIGINT ||
           t == DUCKDB_TYPE_UINTEGER || t == DUCKDB_TYPE_UBIGINT ||
           t == DUCKDB_TYPE_SMALLINT || t == DUCKDB_TYPE_TINYINT ||
           t == DUCKDB_TYPE_USMALLINT || t == DUCKDB_TYPE_UTINYINT;
}

static bool copy_is_float_type(duckdb_type t) {
    return t == DUCKDB_TYPE_DOUBLE || t == DUCKDB_TYPE_FLOAT || t == DUCKDB_TYPE_DECIMAL;
}

static bool copy_is_qual_type(duckdb_type t) {
    return t == DUCKDB_TYPE_VARCHAR || t == DUCKDB_TYPE_SQLNULL ||
           copy_is_float_type(t) || copy_is_int_type(t);
}

static bool copy_is_stdout_path(const char *path) {
    return path && (strcmp(path, "-") == 0 || strcmp(path, "/dev/stdout") == 0);
}

static void copy_info_fields_free(copy_info_field_t *fields, idx_t count) {
    if (!fields) return;
    for (idx_t i = 0; i < count; i++) {
        free(fields[i].tag);
    }
    free(fields);
}

static void bcf_copy_bind_destroy(void *data) {
    bcf_copy_bind_t *b = (bcf_copy_bind_t *)data;
    if (!b) return;
    if (b->patch_fields) {
        for (idx_t i = 0; i < b->n_patch_fields; i++) {
            copy_info_fields_free(b->patch_fields[i].info_fields, b->patch_fields[i].n_info_fields);
        }
        free(b->patch_fields);
    }
    copy_info_fields_free(b->sites_info_fields, b->n_sites_info_fields);
    free(b->header_from);
    free(b->samples);
    if (b->add_headers) {
        for (idx_t i = 0; i < b->n_add_headers; i++) {
            free(b->add_headers[i]);
        }
        free(b->add_headers);
    }
    duckhts_file_access_destroy(b->access);
    free(b);
}

static void bcf_copy_global_destroy(void *data) {
    bcf_copy_global_t *g = (bcf_copy_global_t *)data;
    if (!g) return;
    if (g->fp) {
        hts_close(g->fp);
        g->fp = NULL;
    }
    if (!g->is_stdout && !g->finalized) {
        duckhts_output_cleanup(g->output_path, &g->owner);
    }
    if (g->rec) bcf_destroy(g->rec);
    if (g->out_hdr) bcf_hdr_destroy(g->out_hdr);
    if (g->src_hdr) bcf_hdr_destroy(g->src_hdr);
    free(g->output_path);
    ks_free(&g->str_buf);
    free(g->int_buf);
    free(g->flt_buf);
#ifdef _WIN32
    DeleteCriticalSection(&g->lock);
#else
    pthread_mutex_destroy(&g->lock);
#endif
    free(g);
}

static void bcf_copy_lock(bcf_copy_global_t *g) {
#ifdef _WIN32
    EnterCriticalSection(&g->lock);
#else
    pthread_mutex_lock(&g->lock);
#endif
}

static void bcf_copy_unlock(bcf_copy_global_t *g) {
#ifdef _WIN32
    LeaveCriticalSection(&g->lock);
#else
    pthread_mutex_unlock(&g->lock);
#endif
}

/* ============================================================================
 * Bind-time option and schema helpers
 * ============================================================================ */

static bool copy_extract_single_option(duckdb_value val, duckdb_value *out_val, bool *out_owned,
                                       const char *label, const char *opt_name,
                                       char *err, size_t err_cap) {
    *out_val = NULL;
    *out_owned = false;
    if (!val || duckdb_is_null_value(val)) {
        return true;
    }
    duckdb_logical_type lt = duckdb_get_value_type(val);
    duckdb_type tid = duckdb_get_type_id(lt);
    if (tid == DUCKDB_TYPE_LIST) {
        idx_t sz = duckdb_get_list_size(val);
        if (sz != 1) {
            snprintf(err, err_cap, "%s: option '%s' expects a single value", label, opt_name);
            return false;
        }
        *out_val = duckdb_get_list_child(val, 0);
        *out_owned = true;
        return true;
    }
    *out_val = val;
    return true;
}

static bool copy_extract_string_option(duckdb_value val, char **out, const char *label,
                                       const char *opt_name, char *err, size_t err_cap) {
    duckdb_value target = NULL;
    bool owned = false;
    if (!copy_extract_single_option(val, &target, &owned, label, opt_name, err, err_cap)) {
        return false;
    }
    if (!target || duckdb_is_null_value(target)) {
        if (owned) duckdb_destroy_value(&target);
        free(*out);
        *out = NULL;
        return true;
    }
    duckdb_logical_type lt = duckdb_get_value_type(target);
    if (duckdb_get_type_id(lt) != DUCKDB_TYPE_VARCHAR) {
        if (owned) duckdb_destroy_value(&target);
        snprintf(err, err_cap, "%s: option '%s' must be VARCHAR", label, opt_name);
        return false;
    }
    char *s = duckdb_get_varchar(target);
    if (owned) duckdb_destroy_value(&target);
    if (!s) {
        snprintf(err, err_cap, "%s: out of memory reading option '%s'", label, opt_name);
        return false;
    }
    char *dup = copy_strdup(s);
    duckdb_free(s);
    if (!dup) {
        snprintf(err, err_cap, "%s: out of memory copying option '%s'", label, opt_name);
        return false;
    }
    free(*out);
    *out = dup;
    return true;
}

static bool copy_extract_bool_option(duckdb_value val, bool *out, const char *label,
                                     const char *opt_name, char *err, size_t err_cap) {
    duckdb_value target = NULL;
    bool owned = false;
    if (!copy_extract_single_option(val, &target, &owned, label, opt_name, err, err_cap)) {
        return false;
    }
    if (!target || duckdb_is_null_value(target)) {
        if (owned) duckdb_destroy_value(&target);
        return true;
    }
    duckdb_logical_type lt = duckdb_get_value_type(target);
    duckdb_type tid = duckdb_get_type_id(lt);
    if (tid != DUCKDB_TYPE_BOOLEAN) {
        if (owned) duckdb_destroy_value(&target);
        snprintf(err, err_cap, "%s: option '%s' must be BOOLEAN", label, opt_name);
        return false;
    }
    *out = duckdb_get_bool(target);
    if (owned) duckdb_destroy_value(&target);
    return true;
}

static bool copy_extract_int_option(duckdb_value val, int *out, int min_v, int max_v,
                                    const char *label, const char *opt_name,
                                    char *err, size_t err_cap) {
    duckdb_value target = NULL;
    bool owned = false;
    if (!copy_extract_single_option(val, &target, &owned, label, opt_name, err, err_cap)) {
        return false;
    }
    if (!target || duckdb_is_null_value(target)) {
        if (owned) duckdb_destroy_value(&target);
        return true;
    }
    duckdb_logical_type lt = duckdb_get_value_type(target);
    duckdb_type tid = duckdb_get_type_id(lt);
    int64_t v = 0;
    if (tid == DUCKDB_TYPE_INTEGER) v = duckdb_get_int32(target);
    else if (tid == DUCKDB_TYPE_BIGINT) v = duckdb_get_int64(target);
    else if (tid == DUCKDB_TYPE_SMALLINT) v = duckdb_get_int16(target);
    else if (tid == DUCKDB_TYPE_TINYINT) v = duckdb_get_int8(target);
    else if (tid == DUCKDB_TYPE_UINTEGER) v = (int64_t)duckdb_get_uint32(target);
    else if (tid == DUCKDB_TYPE_UBIGINT) {
        uint64_t uv = duckdb_get_uint64(target);
        if (uv > (uint64_t)max_v) {
            if (owned) duckdb_destroy_value(&target);
            snprintf(err, err_cap, "%s: option '%s' must be between %d and %d", label, opt_name, min_v, max_v);
            return false;
        }
        v = (int64_t)uv;
    } else {
        if (owned) duckdb_destroy_value(&target);
        snprintf(err, err_cap, "%s: option '%s' must be an integer", label, opt_name);
        return false;
    }
    if (owned) duckdb_destroy_value(&target);
    if (v < min_v || v > max_v) {
        snprintf(err, err_cap, "%s: option '%s' must be between %d and %d", label, opt_name, min_v, max_v);
        return false;
    }
    *out = (int)v;
    return true;
}

static bool copy_extract_string_list_option(duckdb_value val, char ***out_items, idx_t *out_count,
                                            const char *label, const char *opt_name,
                                            char *err, size_t err_cap) {
    if (!val || duckdb_is_null_value(val)) {
        return true;
    }
    duckdb_logical_type lt = duckdb_get_value_type(val);
    duckdb_type tid = duckdb_get_type_id(lt);
    duckdb_value inner = val;
    bool inner_owned = false;

    /* DuckDB wraps each COPY option's value(s) in a LIST; an option passed as
     * ADD_HEADER ['##INFO=...', '##FILTER=...'] arrives as LIST(LIST(VARCHAR))
     * or LIST(VARCHAR). Unwrap one outer LIST when its single child is a LIST. */
    if (tid == DUCKDB_TYPE_LIST && duckdb_get_list_size(val) == 1) {
        duckdb_value first = duckdb_get_list_child(val, 0);
        if (first && !duckdb_is_null_value(first) &&
            duckdb_get_type_id(duckdb_get_value_type(first)) == DUCKDB_TYPE_LIST) {
            inner = first;
            inner_owned = true;
            lt = duckdb_get_value_type(inner);
            tid = duckdb_get_type_id(lt);
        } else if (first) {
            duckdb_destroy_value(&first);
        }
    }

    idx_t n = 0;
    if (tid == DUCKDB_TYPE_VARCHAR) {
        n = 1;
    } else if (tid == DUCKDB_TYPE_LIST) {
        n = duckdb_get_list_size(inner);
    } else {
        if (inner_owned) duckdb_destroy_value(&inner);
        snprintf(err, err_cap, "%s: option '%s' must be VARCHAR or VARCHAR[]", label, opt_name);
        return false;
    }
    if (n > DUCKHTS_COPY_MAX_HEADER_LINES) {
        if (inner_owned) duckdb_destroy_value(&inner);
        snprintf(err, err_cap, "%s: option '%s' exceeds maximum of %d lines",
                 label, opt_name, DUCKHTS_COPY_MAX_HEADER_LINES);
        return false;
    }
    char **items = NULL;
    if (n > 0) {
        items = (char **)calloc((size_t)n, sizeof(*items));
        if (!items) {
            if (inner_owned) duckdb_destroy_value(&inner);
            snprintf(err, err_cap, "%s: out of memory reading option '%s'", label, opt_name);
            return false;
        }
    }
    for (idx_t i = 0; i < n; i++) {
        duckdb_value elem = (tid == DUCKDB_TYPE_LIST) ? duckdb_get_list_child(inner, i) : inner;
        bool elem_owned = (tid == DUCKDB_TYPE_LIST);
        if (!elem || duckdb_is_null_value(elem) ||
            duckdb_get_type_id(duckdb_get_value_type(elem)) != DUCKDB_TYPE_VARCHAR) {
            if (elem_owned && elem) duckdb_destroy_value(&elem);
            for (idx_t j = 0; j < i; j++) free(items[j]);
            free(items);
            if (inner_owned) duckdb_destroy_value(&inner);
            snprintf(err, err_cap, "%s: option '%s' entries must be non-null VARCHAR", label, opt_name);
            return false;
        }
        char *s = duckdb_get_varchar(elem);
        if (elem_owned) duckdb_destroy_value(&elem);
        if (!s) {
            for (idx_t j = 0; j < i; j++) free(items[j]);
            free(items);
            if (inner_owned) duckdb_destroy_value(&inner);
            snprintf(err, err_cap, "%s: out of memory reading option '%s'", label, opt_name);
            return false;
        }
        items[i] = copy_strdup(s);
        duckdb_free(s);
        if (!items[i]) {
            for (idx_t j = 0; j < i; j++) free(items[j]);
            free(items);
            if (inner_owned) duckdb_destroy_value(&inner);
            snprintf(err, err_cap, "%s: out of memory copying option '%s'", label, opt_name);
            return false;
        }
    }
    if (inner_owned) duckdb_destroy_value(&inner);
    if (*out_items) {
        for (idx_t i = 0; i < *out_count; i++) free((*out_items)[i]);
        free(*out_items);
    }
    *out_items = items;
    *out_count = n;
    return true;
}

static bool copy_bind_info_struct(duckdb_logical_type st, copy_info_field_t **out_fields,
                                  idx_t *out_count, const char *label, char *err, size_t err_cap) {
    idx_t n = duckdb_struct_type_child_count(st);
    if (n > DUCKHTS_COPY_MAX_INFO_FIELDS) {
        snprintf(err, err_cap, "%s: info STRUCT exceeds maximum of %d fields",
                 label, DUCKHTS_COPY_MAX_INFO_FIELDS);
        return false;
    }
    copy_info_field_t *fields = n > 0 ? (copy_info_field_t *)calloc((size_t)n, sizeof(*fields)) : NULL;
    if (n > 0 && !fields) {
        snprintf(err, err_cap, "%s: out of memory binding info STRUCT", label);
        return false;
    }
    for (idx_t i = 0; i < n; i++) {
        char *cname = duckdb_struct_type_child_name(st, i);
        duckdb_logical_type ctype = duckdb_struct_type_child_type(st, i);
        duckdb_type tid = duckdb_get_type_id(ctype);
        bool is_list = (tid == DUCKDB_TYPE_LIST);
        duckdb_type child_tid = DUCKDB_TYPE_INVALID;
        duckdb_type dec_internal = DUCKDB_TYPE_INVALID;
        uint8_t dec_scale = 0;
        if (is_list) {
            duckdb_logical_type elt = duckdb_list_type_child_type(ctype);
            child_tid = duckdb_get_type_id(elt);
            if (child_tid == DUCKDB_TYPE_DECIMAL) {
                dec_internal = duckdb_decimal_internal_type(elt);
                dec_scale = duckdb_decimal_scale(elt);
            }
            duckdb_destroy_logical_type(&elt);
        } else if (tid == DUCKDB_TYPE_DECIMAL) {
            dec_internal = duckdb_decimal_internal_type(ctype);
            dec_scale = duckdb_decimal_scale(ctype);
        }
        duckdb_destroy_logical_type(&ctype);

        duckdb_type base_tid = is_list ? child_tid : tid;
        bool ok_type = (tid == DUCKDB_TYPE_SQLNULL) ||
                       (base_tid == DUCKDB_TYPE_VARCHAR) ||
                       (is_list && base_tid == DUCKDB_TYPE_SQLNULL) ||
                       copy_is_int_type(base_tid) ||
                       copy_is_float_type(base_tid) ||
                       (!is_list && base_tid == DUCKDB_TYPE_BOOLEAN);
        if (!cname || cname[0] == '\0' || !ok_type) {
            snprintf(err, err_cap,
                     "%s: unsupported info STRUCT field '%s' (supported: BOOLEAN, integer, float, VARCHAR, or lists thereof)",
                     label, cname ? cname : "");
            if (cname) duckdb_free(cname);
            copy_info_fields_free(fields, i);
            return false;
        }
        fields[i].tag = copy_strdup(cname);
        duckdb_free(cname);
        if (!fields[i].tag) {
            snprintf(err, err_cap, "%s: out of memory copying info field name", label);
            copy_info_fields_free(fields, i);
            return false;
        }
        fields[i].type_id = tid;
        fields[i].is_list = is_list;
        fields[i].child_type_id = child_tid;
        fields[i].dec_internal = dec_internal;
        fields[i].dec_scale = dec_scale;
    }
    *out_fields = fields;
    *out_count = n;
    return true;
}

static bool copy_bind_patch_struct(duckdb_logical_type st, bcf_copy_bind_t *bind,
                                   const char *label, char *err, size_t err_cap) {
    idx_t n = duckdb_struct_type_child_count(st);
    if (n == 0) {
        snprintf(err, err_cap, "%s: patch STRUCT must have at least one field", label);
        return false;
    }
    patch_field_t *fields = (patch_field_t *)calloc((size_t)n, sizeof(*fields));
    if (!fields) {
        snprintf(err, err_cap, "%s: out of memory binding patch STRUCT", label);
        return false;
    }
    for (idx_t i = 0; i < n; i++) {
        char *cname = duckdb_struct_type_child_name(st, i);
        duckdb_logical_type ctype = duckdb_struct_type_child_type(st, i);
        duckdb_type tid = duckdb_get_type_id(ctype);
        bool is_list = (tid == DUCKDB_TYPE_LIST);
        duckdb_type child_tid = DUCKDB_TYPE_INVALID;
        duckdb_type dec_internal = DUCKDB_TYPE_INVALID;
        uint8_t dec_scale = 0;
        if (is_list) {
            duckdb_logical_type elt = duckdb_list_type_child_type(ctype);
            child_tid = duckdb_get_type_id(elt);
            duckdb_destroy_logical_type(&elt);
        } else if (tid == DUCKDB_TYPE_DECIMAL) {
            dec_internal = duckdb_decimal_internal_type(ctype);
            dec_scale = duckdb_decimal_scale(ctype);
        }

        bool ok = true;
        if (!cname) {
            ok = false;
            snprintf(err, err_cap, "%s: patch STRUCT field name is null", label);
        } else if (copy_strcasecmp(cname, "pos") == 0) {
            fields[i].kind = PATCH_FIELD_POS;
            if (!copy_is_int_type(tid) && tid != DUCKDB_TYPE_SQLNULL) {
                ok = false;
                snprintf(err, err_cap, "%s: patch.pos must be an integer type", label);
            }
        } else if (copy_strcasecmp(cname, "id") == 0) {
            fields[i].kind = PATCH_FIELD_ID;
            if (tid != DUCKDB_TYPE_VARCHAR && tid != DUCKDB_TYPE_SQLNULL) {
                ok = false;
                snprintf(err, err_cap, "%s: patch.id must be VARCHAR", label);
            }
        } else if (copy_strcasecmp(cname, "ref") == 0) {
            fields[i].kind = PATCH_FIELD_REF;
            if (tid != DUCKDB_TYPE_VARCHAR && tid != DUCKDB_TYPE_SQLNULL) {
                ok = false;
                snprintf(err, err_cap, "%s: patch.ref must be VARCHAR", label);
            }
        } else if (copy_strcasecmp(cname, "alt") == 0) {
            fields[i].kind = PATCH_FIELD_ALT;
            if (!(tid == DUCKDB_TYPE_VARCHAR || tid == DUCKDB_TYPE_SQLNULL ||
                  (is_list && (child_tid == DUCKDB_TYPE_VARCHAR || child_tid == DUCKDB_TYPE_SQLNULL)))) {
                ok = false;
                snprintf(err, err_cap, "%s: patch.alt must be VARCHAR or VARCHAR[]", label);
            }
        } else if (copy_strcasecmp(cname, "qual") == 0) {
            fields[i].kind = PATCH_FIELD_QUAL;
            if (!copy_is_qual_type(tid)) {
                ok = false;
                snprintf(err, err_cap, "%s: patch.qual must be numeric or VARCHAR", label);
            }
        } else if (copy_strcasecmp(cname, "filter") == 0) {
            fields[i].kind = PATCH_FIELD_FILTER;
            if (!(tid == DUCKDB_TYPE_VARCHAR || tid == DUCKDB_TYPE_SQLNULL ||
                  (is_list && (child_tid == DUCKDB_TYPE_VARCHAR || child_tid == DUCKDB_TYPE_SQLNULL)))) {
                ok = false;
                snprintf(err, err_cap, "%s: patch.filter must be VARCHAR or VARCHAR[]", label);
            }
        } else if (copy_strcasecmp(cname, "info") == 0) {
            fields[i].kind = PATCH_FIELD_INFO;
            if (tid == DUCKDB_TYPE_SQLNULL) {
                ok = true;
            } else if (tid != DUCKDB_TYPE_STRUCT) {
                ok = false;
                snprintf(err, err_cap, "%s: patch.info must be STRUCT(...)", label);
            } else {
                ok = copy_bind_info_struct(ctype, &fields[i].info_fields, &fields[i].n_info_fields,
                                           label, err, err_cap);
            }
        } else {
            ok = false;
            snprintf(err, err_cap,
                     "%s: unknown patch STRUCT field '%s' (supported: pos, id, ref, alt, qual, filter, info)",
                     label, cname);
        }

        fields[i].type_id = tid;
        fields[i].is_list = is_list;
        fields[i].child_type_id = child_tid;
        fields[i].dec_internal = dec_internal;
        fields[i].dec_scale = dec_scale;
        duckdb_destroy_logical_type(&ctype);
        if (cname) duckdb_free(cname);
        if (!ok) {
            for (idx_t j = 0; j <= i; j++) {
                copy_info_fields_free(fields[j].info_fields, fields[j].n_info_fields);
            }
            free(fields);
            return false;
        }
    }
    bind->patch_fields = fields;
    bind->n_patch_fields = n;
    return true;
}

static void bcf_copy_bind(duckdb_copy_function_bind_info info) {
    duckhts_copy_fmt_t fmt = (duckhts_copy_fmt_t)(intptr_t)duckdb_copy_function_bind_get_extra_info(info);
    const char *label = copy_fmt_label(fmt);

    duckhts_file_access_t *access = NULL;
    if (!duckhts_file_access_bind_copy(info, label, &access)) {
        return;
    }

    bcf_copy_bind_t *bind = (bcf_copy_bind_t *)calloc(1, sizeof(*bind));
    if (!bind) {
        duckhts_file_access_destroy(access);
        duckdb_copy_function_bind_set_error(info, "COPY FORMAT vcf/bcf: out of memory");
        return;
    }
    bind->fmt = fmt;
    bind->access = access;
    bind->compression = DUCKHTS_COPY_COMP_AUTO;
    bind->threads = 0;
    bind->overwrite = true;

    idx_t ncols = duckdb_copy_function_bind_get_column_count(info);
    if (ncols == 0 || ncols > 8) {
        bcf_copy_bind_destroy(bind);
        duckdb_copy_function_bind_set_error(
            info,
            "COPY FORMAT vcf/bcf expects 1-2 columns (RAW_RECORD BLOB [, patch STRUCT]) "
            "or 4/7/8 sites columns (CHROM, POS, [ID,] REF, ALT [, QUAL, FILTER [, INFO]])");
        return;
    }
    bind->col_count = ncols;

    char err[512] = {0};
    duckdb_logical_type col0 = duckdb_copy_function_bind_get_column_type(info, 0);
    duckdb_type col0_tid = duckdb_get_type_id(col0);
    duckdb_destroy_logical_type(&col0);

    if (col0_tid == DUCKDB_TYPE_BLOB && (ncols == 1 || ncols == 2)) {
        bind->mode = DUCKHTS_COPY_MODE_RAW;
        bind->col_types[0] = DUCKDB_TYPE_BLOB;
        if (ncols == 2) {
            duckdb_logical_type col1 = duckdb_copy_function_bind_get_column_type(info, 1);
            duckdb_type col1_tid = duckdb_get_type_id(col1);
            bind->col_types[1] = col1_tid;
            bool ok = (col1_tid == DUCKDB_TYPE_STRUCT) &&
                      copy_bind_patch_struct(col1, bind, label, err, sizeof(err));
            duckdb_destroy_logical_type(&col1);
            if (!ok) {
                if (!err[0]) {
                    snprintf(err, sizeof(err),
                             "%s: second column in RAW_RECORD mode must be a patch STRUCT(...)", label);
                }
                bcf_copy_bind_destroy(bind);
                duckdb_copy_function_bind_set_error(info, err);
                return;
            }
        }
    } else if (col0_tid == DUCKDB_TYPE_VARCHAR && (ncols == 4 || ncols == 7 || ncols == 8)) {
        bind->mode = DUCKHTS_COPY_MODE_SITES;
        for (idx_t i = 0; i < ncols; i++) {
            duckdb_logical_type lt = duckdb_copy_function_bind_get_column_type(info, i);
            duckdb_type tid = duckdb_get_type_id(lt);
            bind->col_types[i] = tid;
            bind->col_is_list[i] = (tid == DUCKDB_TYPE_LIST);
            if (bind->col_is_list[i]) {
                duckdb_logical_type elt = duckdb_list_type_child_type(lt);
                bind->col_child_types[i] = duckdb_get_type_id(elt);
                duckdb_destroy_logical_type(&elt);
            } else if (tid == DUCKDB_TYPE_DECIMAL) {
                bind->col_dec_internal[i] = duckdb_decimal_internal_type(lt);
                bind->col_dec_scale[i] = duckdb_decimal_scale(lt);
            }
            if (i == 7 && tid == DUCKDB_TYPE_STRUCT) {
                if (!copy_bind_info_struct(lt, &bind->sites_info_fields, &bind->n_sites_info_fields,
                                           label, err, sizeof(err))) {
                    duckdb_destroy_logical_type(&lt);
                    bcf_copy_bind_destroy(bind);
                    duckdb_copy_function_bind_set_error(info, err);
                    return;
                }
            }
            duckdb_destroy_logical_type(&lt);
        }

        bool types_ok = false;
        if (ncols == 4) {
            /* CHROM, POS, REF, ALT */
            types_ok = bind->col_types[0] == DUCKDB_TYPE_VARCHAR &&
                       copy_is_int_type(bind->col_types[1]) &&
                       bind->col_types[2] == DUCKDB_TYPE_VARCHAR &&
                       (bind->col_types[3] == DUCKDB_TYPE_VARCHAR ||
                        bind->col_types[3] == DUCKDB_TYPE_SQLNULL ||
                        (bind->col_is_list[3] &&
                         (bind->col_child_types[3] == DUCKDB_TYPE_VARCHAR ||
                          bind->col_child_types[3] == DUCKDB_TYPE_SQLNULL)));
        } else {
            /* CHROM, POS, ID, REF, ALT, QUAL, FILTER [, INFO] */
            types_ok = bind->col_types[0] == DUCKDB_TYPE_VARCHAR &&
                       copy_is_int_type(bind->col_types[1]) &&
                       (bind->col_types[2] == DUCKDB_TYPE_VARCHAR ||
                        bind->col_types[2] == DUCKDB_TYPE_SQLNULL) &&
                       bind->col_types[3] == DUCKDB_TYPE_VARCHAR &&
                       (bind->col_types[4] == DUCKDB_TYPE_VARCHAR ||
                        bind->col_types[4] == DUCKDB_TYPE_SQLNULL ||
                        (bind->col_is_list[4] &&
                         (bind->col_child_types[4] == DUCKDB_TYPE_VARCHAR ||
                          bind->col_child_types[4] == DUCKDB_TYPE_SQLNULL))) &&
                       copy_is_qual_type(bind->col_types[5]) &&
                       (bind->col_types[6] == DUCKDB_TYPE_VARCHAR ||
                        bind->col_types[6] == DUCKDB_TYPE_SQLNULL ||
                        (bind->col_is_list[6] &&
                         (bind->col_child_types[6] == DUCKDB_TYPE_VARCHAR ||
                          bind->col_child_types[6] == DUCKDB_TYPE_SQLNULL)));
            if (types_ok && ncols == 8) {
                types_ok = bind->col_types[7] == DUCKDB_TYPE_VARCHAR ||
                           bind->col_types[7] == DUCKDB_TYPE_STRUCT ||
                           bind->col_types[7] == DUCKDB_TYPE_SQLNULL;
            }
        }
        if (!types_ok) {
            snprintf(err, sizeof(err),
                     "%s: invalid column types for %llu-column sites projection "
                     "(expected CHROM VARCHAR, POS int, [ID VARCHAR,] REF VARCHAR, ALT VARCHAR|VARCHAR[]"
                     "[, QUAL numeric|VARCHAR, FILTER VARCHAR|VARCHAR[] [, INFO VARCHAR|STRUCT]])",
                     label, (unsigned long long)ncols);
            bcf_copy_bind_destroy(bind);
            duckdb_copy_function_bind_set_error(info, err);
            return;
        }
    } else {
        snprintf(err, sizeof(err),
                 "%s: expected 1-2 columns starting with RAW_RECORD BLOB, "
                 "or 4/7/8 columns starting with CHROM VARCHAR",
                 label);
        bcf_copy_bind_destroy(bind);
        duckdb_copy_function_bind_set_error(info, err);
        return;
    }

    /* Parse COPY (...) options */
    duckdb_value opts = duckdb_copy_function_bind_get_options(info);
    if (opts && !duckdb_is_null_value(opts)) {
        duckdb_logical_type lt = duckdb_get_value_type(opts);
        if (duckdb_get_type_id(lt) == DUCKDB_TYPE_STRUCT) {
            idx_t nopts = duckdb_struct_type_child_count(lt);
            for (idx_t i = 0; i < nopts; i++) {
                char *key = duckdb_struct_type_child_name(lt, i);
                duckdb_value val = duckdb_get_struct_child(opts, i);
                bool ok = true;
                if (key && (copy_strcasecmp(key, "header_from") == 0 ||
                            copy_strcasecmp(key, "header_vcf") == 0)) {
                    ok = copy_extract_string_option(val, &bind->header_from, label, key, err, sizeof(err));
                } else if (key && copy_strcasecmp(key, "samples") == 0) {
                    ok = copy_extract_string_option(val, &bind->samples, label, "samples", err, sizeof(err));
                } else if (key && copy_strcasecmp(key, "add_header") == 0) {
                    ok = copy_extract_string_list_option(val, &bind->add_headers, &bind->n_add_headers,
                                                         label, "add_header", err, sizeof(err));
                } else if (key && copy_strcasecmp(key, "compression") == 0) {
                    char *comp = NULL;
                    ok = copy_extract_string_option(val, &comp, label, "compression", err, sizeof(err));
                    if (ok && comp) {
                        if (copy_strcasecmp(comp, "auto") == 0) {
                            bind->compression = DUCKHTS_COPY_COMP_AUTO;
                        } else if (copy_strcasecmp(comp, "bgzf") == 0 ||
                                   copy_strcasecmp(comp, "gzip") == 0 ||
                                   copy_strcasecmp(comp, "compressed") == 0) {
                            bind->compression = DUCKHTS_COPY_COMP_BGZF;
                        } else if (copy_strcasecmp(comp, "uncompressed") == 0 ||
                                   copy_strcasecmp(comp, "none") == 0) {
                            bind->compression = DUCKHTS_COPY_COMP_UNCOMPRESSED;
                        } else {
                            snprintf(err, sizeof(err),
                                     "%s: unsupported compression '%s' (use auto, bgzf, or uncompressed)",
                                     label, comp);
                            ok = false;
                        }
                    }
                    free(comp);
                } else if (key && copy_strcasecmp(key, "threads") == 0) {
                    ok = copy_extract_int_option(val, &bind->threads, 0, DUCKHTS_COPY_MAX_THREADS,
                                                 label, "threads", err, sizeof(err));
                } else if (key && copy_strcasecmp(key, "allow_overwrite") == 0) {
                    ok = copy_extract_bool_option(val, &bind->overwrite, label, "allow_overwrite", err, sizeof(err));
                } else if (key) {
                    snprintf(err, sizeof(err),
                             "%s: unknown option '%s' (supported: header_from, samples, add_header, compression, threads, allow_overwrite)",
                             label, key);
                    ok = false;
                }
                if (key) duckdb_free(key);
                if (val) duckdb_destroy_value(&val);
                if (!ok) {
                    duckdb_destroy_value(&opts);
                    bcf_copy_bind_destroy(bind);
                    duckdb_copy_function_bind_set_error(info, err);
                    return;
                }
            }
        }
    }
    if (opts) duckdb_destroy_value(&opts);

    if (bind->mode == DUCKHTS_COPY_MODE_RAW && (!bind->header_from || !bind->header_from[0])) {
        snprintf(err, sizeof(err), "%s: RAW_RECORD mode requires HEADER_FROM '<source.vcf|bcf>'", label);
        bcf_copy_bind_destroy(bind);
        duckdb_copy_function_bind_set_error(info, err);
        return;
    }

    duckdb_copy_function_bind_set_bind_data(info, bind, bcf_copy_bind_destroy);
}

/* ============================================================================
 * Header preparation and global_init
 * ============================================================================ */

static const char *copy_select_hts_mode(const bcf_copy_bind_t *bind, const char *path) {
    if (bind->fmt == DUCKHTS_COPY_FMT_BCF) {
        return bind->compression == DUCKHTS_COPY_COMP_UNCOMPRESSED ? "wbu" : "wb";
    }
    if (bind->compression == DUCKHTS_COPY_COMP_BGZF) return "wz";
    if (bind->compression == DUCKHTS_COPY_COMP_UNCOMPRESSED) return "w";
    if (path && (copy_ends_with_ci(path, ".gz") || copy_ends_with_ci(path, ".bgz"))) {
        return "wz";
    }
    return "w";
}

static bool copy_path_exists(const char *path) {
#ifdef _WIN32
    return GetFileAttributesA(path) != INVALID_FILE_ATTRIBUTES;
#else
    struct stat st;
    return lstat(path, &st) == 0;
#endif
}

/* DuckDB's PhysicalCopyToFile prepends "tmp_" to the basename of an existing
 * destination when USE_TMP_FILE=true (default). Return a newly allocated copy
 * of the unprefixed path when the basename starts with "tmp_", or NULL. */
static char *copy_unprefix_duckdb_tmp(const char *path) {
    if (!path) return NULL;
    const char *sep = strrchr(path, '/');
#ifdef _WIN32
    const char *bsep = strrchr(path, '\\');
    if (bsep && (!sep || bsep > sep)) sep = bsep;
#endif
    const char *base = sep ? sep + 1 : path;
    if (strncmp(base, "tmp_", 4) != 0 || base[4] == '\0') {
        return NULL;
    }
    size_t dir_len = (size_t)(base - path);
    size_t rest_len = strlen(base + 4);
    char *out = (char *)malloc(dir_len + rest_len + 1);
    if (!out) return NULL;
    if (dir_len > 0) memcpy(out, path, dir_len);
    memcpy(out + dir_len, base + 4, rest_len + 1);
    return out;
}

static bool copy_prepare_headers(const bcf_copy_bind_t *bind, bcf_copy_global_t *g,
                                 char *err, size_t err_cap) {
    const char *label = copy_fmt_label(bind->fmt);
    bcf_hdr_t *src = NULL;

    if (bind->header_from && bind->header_from[0] != '\0') {
        htsFile *in = duckhts_file_access_open(bind->access, bind->header_from,
                                               DUCKHTS_HTS_IO_PROFILE_STREAMING);
        if (!in) {
            snprintf(err, err_cap, "%s: failed to open HEADER_FROM '%s'%s",
                     label, bind->header_from,
                     duckhts_file_access_reason(bind->access, bind->header_from));
            return false;
        }
        src = bcf_hdr_read(in);
        hts_close(in);
        if (!src) {
            snprintf(err, err_cap, "%s: failed to read VCF/BCF header from '%s'",
                     label, bind->header_from);
            return false;
        }
        if (bind->mode == DUCKHTS_COPY_MODE_RAW) {
            duckhts_bcf_samples_t sel = {0};
            if (!duckhts_bcf_samples_build(&sel, src, bind->samples, err, err_cap) ||
                !duckhts_bcf_samples_apply(&sel, src, err, err_cap)) {
                duckhts_bcf_samples_destroy(&sel);
                bcf_hdr_destroy(src);
                return false;
            }
            duckhts_bcf_samples_destroy(&sel);
        } else {
            /* Sites-only export emits n_sample = 0; strip sample columns from template header. */
            if (bcf_hdr_nsamples(src) > 0 && bcf_hdr_set_samples(src, NULL, 0) < 0) {
                bcf_hdr_destroy(src);
                snprintf(err, err_cap, "%s: out of memory stripping samples from sites header", label);
                return false;
            }
        }
    } else {
        src = bcf_hdr_init("w");
        if (!src) {
            snprintf(err, err_cap, "%s: out of memory creating VCF header", label);
            return false;
        }
        if (bcf_hdr_sync(src) < 0) {
            bcf_hdr_destroy(src);
            snprintf(err, err_cap, "%s: failed to initialize VCF header", label);
            return false;
        }
    }

    g->src_hdr = src;
    g->expected_fingerprint = duckhts_bcf_hdr_fingerprint(src);

    g->out_hdr = bcf_hdr_dup(src);
    if (!g->out_hdr) {
        snprintf(err, err_cap, "%s: out of memory duplicating output header", label);
        return false;
    }

    for (idx_t i = 0; i < bind->n_add_headers; i++) {
        const char *line = bind->add_headers[i];
        if (!line || line[0] != '#' || line[1] != '#') {
            snprintf(err, err_cap,
                     "%s: ADD_HEADER entry %llu must start with '##' (got '%s')",
                     label, (unsigned long long)(i + 1), line ? line : "");
            return false;
        }
        if (bcf_hdr_append(g->out_hdr, line) != 0) {
            snprintf(err, err_cap, "%s: invalid ADD_HEADER line '%s'", label, line);
            return false;
        }
    }
    if (bind->n_add_headers > 0) {
        if (bcf_hdr_sync(g->out_hdr) < 0) {
            snprintf(err, err_cap, "%s: failed to sync output header after ADD_HEADER", label);
            return false;
        }
        g->needs_translate = (bind->mode == DUCKHTS_COPY_MODE_RAW);
    }

    return true;
}

static void bcf_copy_global_init(duckdb_copy_function_global_init_info info) {
    const bcf_copy_bind_t *bind =
        (const bcf_copy_bind_t *)duckdb_copy_function_global_init_get_bind_data(info);
    const char *label = copy_fmt_label(bind->fmt);
    const char *path = duckdb_copy_function_global_init_get_file_path(info);
    if (!path || path[0] == '\0') {
        duckdb_copy_function_global_init_set_error(info, "COPY FORMAT vcf/bcf: output path is empty");
        return;
    }

    bcf_copy_global_t *g = (bcf_copy_global_t *)calloc(1, sizeof(*g));
    if (!g) {
        duckdb_copy_function_global_init_set_error(info, "COPY FORMAT vcf/bcf: out of memory");
        return;
    }
#ifdef _WIN32
    InitializeCriticalSection(&g->lock);
#else
    pthread_mutex_init(&g->lock, NULL);
#endif

    g->output_path = copy_strdup(path);
    g->is_stdout = copy_is_stdout_path(path);
    g->rec = bcf_init();
    if (!g->output_path || !g->rec) {
        bcf_copy_global_destroy(g);
        duckdb_copy_function_global_init_set_error(info, "COPY FORMAT vcf/bcf: out of memory");
        return;
    }

    char err[512] = {0};
    if (!copy_prepare_headers(bind, g, err, sizeof(err))) {
        bcf_copy_global_destroy(g);
        duckdb_copy_function_global_init_set_error(info, err);
        return;
    }

    const char *hts_mode = copy_select_hts_mode(bind, path);
    if (g->is_stdout) {
        /* duckhts-file-access: allow COPY streams directly to stdout */
        g->fp = hts_open("-", hts_mode);
        if (!g->fp) {
            snprintf(err, sizeof(err), "%s: cannot open stdout for writing", label);
            bcf_copy_global_destroy(g);
            duckdb_copy_function_global_init_set_error(info, err);
            return;
        }
    } else {
        /* Under DuckDB's default USE_TMP_FILE=true, PhysicalCopyToFile rewrites an
         * existing destination '<dir>/<name>' to '<dir>/tmp_<name>' before global_init. */
        if (!bind->overwrite) {
            char *orig = copy_unprefix_duckdb_tmp(path);
            if (orig) {
                bool exists = copy_path_exists(orig);
                if (exists) {
                    snprintf(err, sizeof(err),
                             "%s: output '%s' already exists (use ALLOW_OVERWRITE true to replace)",
                             label, orig);
                    free(orig);
                    bcf_copy_global_destroy(g);
                    duckdb_copy_function_global_init_set_error(info, err);
                    return;
                }
                free(orig);
            }
        }
        int fd = duckhts_output_open(path, bind->overwrite ? 1 : 0, &g->owner);
        if (fd < 0) {
            if (!bind->overwrite && errno == EEXIST) {
                snprintf(err, sizeof(err),
                         "%s: output '%s' already exists (use ALLOW_OVERWRITE true to replace)",
                         label, path);
            } else {
                snprintf(err, sizeof(err), "%s: cannot open '%s' for writing: %s",
                         label, path, strerror(errno));
            }
            bcf_copy_global_destroy(g);
            duckdb_copy_function_global_init_set_error(info, err);
            return;
        }
        hFILE *hf = hdopen(fd, "wb");
        if (!hf) {
            int saved = errno;
            duckhts_output_close_fd(fd);
            snprintf(err, sizeof(err), "%s: cannot attach output stream for '%s': %s",
                     label, path, strerror(saved));
            bcf_copy_global_destroy(g);
            duckdb_copy_function_global_init_set_error(info, err);
            return;
        }
        const char *staged = duckhts_output_path(path, &g->owner);
        /* duckhts-file-access: allow COPY writes its staged output file via htslib */
        g->fp = hts_hopen(hf, staged, hts_mode);
        if (!g->fp) {
            hclose_abruptly(hf);
            snprintf(err, sizeof(err), "%s: cannot initialize %s writer for '%s'",
                     label, bind->fmt == DUCKHTS_COPY_FMT_BCF ? "BCF" : "VCF", path);
            bcf_copy_global_destroy(g);
            duckdb_copy_function_global_init_set_error(info, err);
            return;
        }
    }

    if (bind->threads > 0 && hts_get_format(g->fp)->compression != no_compression) {
        if (hts_set_threads(g->fp, bind->threads) < 0) {
            snprintf(err, sizeof(err), "%s: failed to configure compression threads (%d)",
                     label, bind->threads);
            bcf_copy_global_destroy(g);
            duckdb_copy_function_global_init_set_error(info, err);
            return;
        }
    }

    if (bcf_hdr_write(g->fp, g->out_hdr) != 0) {
        snprintf(err, sizeof(err), "%s: failed to write VCF/BCF header to '%s'", label, path);
        bcf_copy_global_destroy(g);
        duckdb_copy_function_global_init_set_error(info, err);
        return;
    }

    duckdb_copy_function_global_init_set_global_state(info, g, bcf_copy_global_destroy);
}

/* ============================================================================
 * Vector reading and bcf1_t mutation helpers (called under g->lock)
 * ============================================================================ */

static bool copy_row_valid(duckdb_vector vec, idx_t row) {
    uint64_t *val = duckdb_vector_get_validity(vec);
    return !val || duckdb_validity_row_is_valid(val, row);
}

static bool copy_read_int64(duckdb_vector vec, duckdb_type tid, idx_t row, int64_t *out) {
    if (tid == DUCKDB_TYPE_SQLNULL || !copy_row_valid(vec, row)) return false;
    const void *data = duckdb_vector_get_data(vec);
    switch (tid) {
    case DUCKDB_TYPE_TINYINT:   *out = ((const int8_t *)data)[row]; return true;
    case DUCKDB_TYPE_SMALLINT:  *out = ((const int16_t *)data)[row]; return true;
    case DUCKDB_TYPE_INTEGER:   *out = ((const int32_t *)data)[row]; return true;
    case DUCKDB_TYPE_BIGINT:    *out = ((const int64_t *)data)[row]; return true;
    case DUCKDB_TYPE_UTINYINT:  *out = (int64_t)((const uint8_t *)data)[row]; return true;
    case DUCKDB_TYPE_USMALLINT: *out = (int64_t)((const uint16_t *)data)[row]; return true;
    case DUCKDB_TYPE_UINTEGER:  *out = (int64_t)((const uint32_t *)data)[row]; return true;
    case DUCKDB_TYPE_UBIGINT: {
        uint64_t v = ((const uint64_t *)data)[row];
        if (v > (uint64_t)INT64_MAX) return false;
        *out = (int64_t)v;
        return true;
    }
    default:
        return false;
    }
}

static bool copy_read_double(duckdb_vector vec, duckdb_type tid, duckdb_type dec_internal,
                             uint8_t dec_scale, idx_t row, double *out) {
    if (tid == DUCKDB_TYPE_SQLNULL || !copy_row_valid(vec, row)) return false;
    const void *data = duckdb_vector_get_data(vec);
    if (tid == DUCKDB_TYPE_DOUBLE) {
        *out = ((const double *)data)[row];
        return true;
    }
    if (tid == DUCKDB_TYPE_FLOAT) {
        *out = (double)((const float *)data)[row];
        return true;
    }
    if (tid == DUCKDB_TYPE_DECIMAL) {
        double unscaled = 0.0;
        switch (dec_internal) {
        case DUCKDB_TYPE_SMALLINT: unscaled = (double)((const int16_t *)data)[row]; break;
        case DUCKDB_TYPE_INTEGER:  unscaled = (double)((const int32_t *)data)[row]; break;
        case DUCKDB_TYPE_BIGINT:   unscaled = (double)((const int64_t *)data)[row]; break;
        case DUCKDB_TYPE_HUGEINT:
            unscaled = duckdb_hugeint_to_double(((const duckdb_hugeint *)data)[row]);
            break;
        default:
            return false;
        }
        *out = dec_scale == 0 ? unscaled : unscaled / pow(10.0, (double)dec_scale);
        return true;
    }
    if (copy_is_int_type(tid)) {
        int64_t iv = 0;
        if (!copy_read_int64(vec, tid, row, &iv)) return false;
        *out = (double)iv;
        return true;
    }
    return false;
}

static bool copy_read_varchar_view(duckdb_vector vec, idx_t row, const char **ptr, size_t *len) {
    if (!copy_row_valid(vec, row)) {
        *ptr = NULL;
        *len = 0;
        return false;
    }
    duckdb_string_t *data = (duckdb_string_t *)duckdb_vector_get_data(vec);
    *ptr = duckdb_string_t_data(&data[row]);
    *len = (size_t)duckdb_string_t_length(data[row]);
    return true;
}

static bool copy_ensure_int_buf(bcf_copy_global_t *g, size_t n) {
    if (n <= g->int_cap) return true;
    if (n > SIZE_MAX / sizeof(int32_t)) return false;
    int32_t *p = (int32_t *)realloc(g->int_buf, n * sizeof(int32_t));
    if (!p) return false;
    g->int_buf = p;
    g->int_cap = n;
    return true;
}

static bool copy_ensure_flt_buf(bcf_copy_global_t *g, size_t n) {
    if (n <= g->flt_cap) return true;
    if (n > SIZE_MAX / sizeof(float)) return false;
    float *p = (float *)realloc(g->flt_buf, n * sizeof(float));
    if (!p) return false;
    g->flt_buf = p;
    g->flt_cap = n;
    return true;
}

static bool copy_set_cstr(kstring_t *ks, const char *ptr, size_t len) {
    ks->l = 0;
    if (len > 0 && kputsn(ptr, len, ks) < 0) return false;
    if (ks_resize(ks, ks->l + 1) < 0) return false;
    ks->s[ks->l] = '\0';
    return true;
}

static bool copy_apply_qual(bcf_copy_global_t *g, duckdb_vector vec, duckdb_type tid,
                            duckdb_type dec_internal, uint8_t dec_scale, idx_t row,
                            const char *label, char *err, size_t err_cap) {
    if (tid == DUCKDB_TYPE_SQLNULL || !copy_row_valid(vec, row)) {
        bcf_float_set_missing(g->rec->qual);
        return true;
    }
    if (tid == DUCKDB_TYPE_VARCHAR) {
        const char *p = NULL;
        size_t l = 0;
        copy_read_varchar_view(vec, row, &p, &l);
        if (l == 0 || (l == 1 && p[0] == '.')) {
            bcf_float_set_missing(g->rec->qual);
            return true;
        }
        if (!copy_set_cstr(&g->str_buf, p, l)) {
            snprintf(err, err_cap, "%s: out of memory reading QUAL", label);
            return false;
        }
        char *endp = NULL;
        errno = 0;
        double q = strtod(g->str_buf.s, &endp);
        if (errno != 0 || !endp || *endp != '\0' || isnan(q)) {
            snprintf(err, err_cap, "%s: invalid QUAL string '%s'", label, g->str_buf.s);
            return false;
        }
        g->rec->qual = (float)q;
        return true;
    }
    double q = 0.0;
    if (!copy_read_double(vec, tid, dec_internal, dec_scale, row, &q) || isnan(q)) {
        bcf_float_set_missing(g->rec->qual);
        return true;
    }
    g->rec->qual = (float)q;
    return true;
}

static bool copy_apply_filter(bcf_copy_global_t *g, duckdb_vector vec, duckdb_type tid,
                              bool is_list, duckdb_type child_tid, idx_t row,
                              const char *label, char *err, size_t err_cap) {
    if (tid == DUCKDB_TYPE_SQLNULL || !copy_row_valid(vec, row)) {
        if (bcf_update_filter(g->out_hdr, g->rec, NULL, 0) < 0) {
            snprintf(err, err_cap, "%s: failed clearing FILTER", label);
            return false;
        }
        return true;
    }

    size_t n_flt = 0;
    if (is_list) {
        const duckdb_list_entry *entries = (const duckdb_list_entry *)duckdb_vector_get_data(vec);
        duckdb_list_entry e = entries[row];
        duckdb_vector child = duckdb_list_vector_get_child(vec);
        if (child_tid == DUCKDB_TYPE_SQLNULL) {
            e.length = 0;
        }
        if (e.length > 0 && !copy_ensure_int_buf(g, (size_t)e.length)) {
            snprintf(err, err_cap, "%s: out of memory allocating FILTER IDs", label);
            return false;
        }
        for (idx_t k = 0; k < e.length; k++) {
            const char *p = NULL;
            size_t l = 0;
            if (!copy_read_varchar_view(child, e.offset + k, &p, &l) || l == 0 ||
                (l == 1 && p[0] == '.')) {
                continue;
            }
            if (!copy_set_cstr(&g->str_buf, p, l)) {
                snprintf(err, err_cap, "%s: out of memory copying FILTER name", label);
                return false;
            }
            int fid = bcf_hdr_id2int(g->out_hdr, BCF_DT_ID, g->str_buf.s);
            if (!bcf_hdr_idinfo_exists(g->out_hdr, BCF_HL_FLT, fid)) {
                snprintf(err, err_cap,
                         "%s: FILTER '%s' is not declared in header (declare with ADD_HEADER)",
                         label, g->str_buf.s);
                return false;
            }
            g->int_buf[n_flt++] = fid;
        }
    } else {
        const char *p = NULL;
        size_t l = 0;
        copy_read_varchar_view(vec, row, &p, &l);
        if (l > 0 && !(l == 1 && p[0] == '.')) {
            size_t pos = 0;
            while (pos <= l) {
                size_t start = pos;
                while (pos < l && p[pos] != ';') pos++;
                size_t tok_len = pos - start;
                if (tok_len > 0 && !(tok_len == 1 && p[start] == '.')) {
                    if (!copy_ensure_int_buf(g, n_flt + 1) ||
                        !copy_set_cstr(&g->str_buf, p + start, tok_len)) {
                        snprintf(err, err_cap, "%s: out of memory parsing FILTER", label);
                        return false;
                    }
                    int fid = bcf_hdr_id2int(g->out_hdr, BCF_DT_ID, g->str_buf.s);
                    if (!bcf_hdr_idinfo_exists(g->out_hdr, BCF_HL_FLT, fid)) {
                        snprintf(err, err_cap,
                                 "%s: FILTER '%s' is not declared in header (declare with ADD_HEADER)",
                                 label, g->str_buf.s);
                        return false;
                    }
                    g->int_buf[n_flt++] = fid;
                }
                if (pos >= l) break;
                pos++;
            }
        }
    }

    if (bcf_update_filter(g->out_hdr, g->rec, n_flt > 0 ? g->int_buf : NULL, (int)n_flt) < 0) {
        snprintf(err, err_cap, "%s: failed updating FILTER", label);
        return false;
    }
    return true;
}

static bool copy_apply_alleles(bcf_copy_global_t *g, const char *ref_ptr, size_t ref_len,
                               duckdb_vector alt_vec, duckdb_type alt_tid,
                               bool alt_is_list, duckdb_type alt_child_tid, idx_t row,
                               const char *label, char *err, size_t err_cap) {
    if (!ref_ptr || ref_len == 0) {
        snprintf(err, err_cap, "%s: REF allele cannot be NULL or empty", label);
        return false;
    }
    g->str_buf.l = 0;
    if (kputsn(ref_ptr, ref_len, &g->str_buf) < 0) {
        snprintf(err, err_cap, "%s: out of memory building alleles", label);
        return false;
    }
    if (alt_vec && alt_tid != DUCKDB_TYPE_SQLNULL && copy_row_valid(alt_vec, row)) {
        if (alt_is_list) {
            const duckdb_list_entry *entries = (const duckdb_list_entry *)duckdb_vector_get_data(alt_vec);
            duckdb_list_entry e = entries[row];
            duckdb_vector child = duckdb_list_vector_get_child(alt_vec);
            if (alt_child_tid != DUCKDB_TYPE_SQLNULL) {
                for (idx_t k = 0; k < e.length; k++) {
                    const char *ap = NULL;
                    size_t al = 0;
                    if (!copy_read_varchar_view(child, e.offset + k, &ap, &al) || al == 0 ||
                        (al == 1 && ap[0] == '.')) {
                        continue;
                    }
                    if (kputc(',', &g->str_buf) < 0 || kputsn(ap, al, &g->str_buf) < 0) {
                        snprintf(err, err_cap, "%s: out of memory building ALT list", label);
                        return false;
                    }
                }
            }
        } else {
            const char *ap = NULL;
            size_t al = 0;
            copy_read_varchar_view(alt_vec, row, &ap, &al);
            if (al > 0 && !(al == 1 && ap[0] == '.')) {
                if (kputc(',', &g->str_buf) < 0 || kputsn(ap, al, &g->str_buf) < 0) {
                    snprintf(err, err_cap, "%s: out of memory building ALT string", label);
                    return false;
                }
            }
        }
    }
    if (ks_resize(&g->str_buf, g->str_buf.l + 1) < 0) {
        snprintf(err, err_cap, "%s: out of memory building alleles", label);
        return false;
    }
    g->str_buf.s[g->str_buf.l] = '\0';
    if (bcf_update_alleles_str(g->out_hdr, g->rec, g->str_buf.s) != 0) {
        snprintf(err, err_cap, "%s: failed updating REF/ALT alleles '%s'", label, g->str_buf.s);
        return false;
    }
    return true;
}

static bool copy_apply_info_struct(bcf_copy_global_t *g, duckdb_vector struct_vec,
                                   const copy_info_field_t *fields, idx_t n_fields, idx_t row,
                                   const char *label, char *err, size_t err_cap) {
    if (!copy_row_valid(struct_vec, row)) {
        return true;
    }
    for (idx_t i = 0; i < n_fields; i++) {
        const copy_info_field_t *f = &fields[i];
        int hdr_id = bcf_hdr_id2int(g->out_hdr, BCF_DT_ID, f->tag);
        if (!bcf_hdr_idinfo_exists(g->out_hdr, BCF_HL_INFO, hdr_id)) {
            snprintf(err, err_cap,
                     "%s: INFO tag '%s' is not declared in header (declare with ADD_HEADER)",
                     label, f->tag);
            return false;
        }
        int ht = bcf_hdr_id2type(g->out_hdr, BCF_HL_INFO, hdr_id);
        duckdb_vector cvec = duckdb_struct_vector_get_child(struct_vec, i);

        if (f->type_id == DUCKDB_TYPE_SQLNULL || !copy_row_valid(cvec, row)) {
            if (bcf_update_info(g->out_hdr, g->rec, f->tag, NULL, 0, ht) < 0) {
                snprintf(err, err_cap, "%s: failed clearing INFO/%s", label, f->tag);
                return false;
            }
            continue;
        }

        if (ht == BCF_HT_FLAG) {
            if (f->is_list || f->type_id != DUCKDB_TYPE_BOOLEAN) {
                snprintf(err, err_cap, "%s: INFO/%s is Type=Flag and expects BOOLEAN", label, f->tag);
                return false;
            }
            bool flag = ((const bool *)duckdb_vector_get_data(cvec))[row];
            if (bcf_update_info_flag(g->out_hdr, g->rec, f->tag, NULL, flag ? 1 : 0) < 0) {
                snprintf(err, err_cap, "%s: failed updating INFO/%s flag", label, f->tag);
                return false;
            }
        } else if (ht == BCF_HT_INT) {
            if (f->is_list) {
                if (!copy_is_int_type(f->child_type_id) && f->child_type_id != DUCKDB_TYPE_SQLNULL) {
                    snprintf(err, err_cap, "%s: INFO/%s is Type=Integer and expects integer values",
                             label, f->tag);
                    return false;
                }
                const duckdb_list_entry *entries = (const duckdb_list_entry *)duckdb_vector_get_data(cvec);
                duckdb_list_entry e = entries[row];
                duckdb_vector child = duckdb_list_vector_get_child(cvec);
                if (e.length > (idx_t)INT_MAX || !copy_ensure_int_buf(g, (size_t)e.length)) {
                    snprintf(err, err_cap, "%s: out of memory updating INFO/%s", label, f->tag);
                    return false;
                }
                for (idx_t k = 0; k < e.length; k++) {
                    int64_t iv = 0;
                    if (!copy_read_int64(child, f->child_type_id, e.offset + k, &iv)) {
                        g->int_buf[k] = bcf_int32_missing;
                    } else if (iv < INT32_MIN + 2 || iv > INT32_MAX) {
                        snprintf(err, err_cap, "%s: INFO/%s integer %" PRId64 " out of 32-bit BCF range",
                                 label, f->tag, iv);
                        return false;
                    } else {
                        g->int_buf[k] = (int32_t)iv;
                    }
                }
                if (bcf_update_info_int32(g->out_hdr, g->rec, f->tag,
                                          e.length > 0 ? g->int_buf : NULL, (int)e.length) < 0) {
                    snprintf(err, err_cap, "%s: failed updating INFO/%s", label, f->tag);
                    return false;
                }
            } else {
                if (!copy_is_int_type(f->type_id)) {
                    snprintf(err, err_cap, "%s: INFO/%s is Type=Integer and expects integer values",
                             label, f->tag);
                    return false;
                }
                int64_t iv = 0;
                if (!copy_read_int64(cvec, f->type_id, row, &iv) ||
                    iv < INT32_MIN + 2 || iv > INT32_MAX) {
                    snprintf(err, err_cap, "%s: INFO/%s integer value out of 32-bit BCF range",
                             label, f->tag);
                    return false;
                }
                int32_t v32 = (int32_t)iv;
                if (bcf_update_info_int32(g->out_hdr, g->rec, f->tag, &v32, 1) < 0) {
                    snprintf(err, err_cap, "%s: failed updating INFO/%s", label, f->tag);
                    return false;
                }
            }
        } else if (ht == BCF_HT_REAL) {
            if (f->is_list) {
                if (!copy_is_float_type(f->child_type_id) && !copy_is_int_type(f->child_type_id) &&
                    f->child_type_id != DUCKDB_TYPE_SQLNULL) {
                    snprintf(err, err_cap, "%s: INFO/%s is Type=Float and expects numeric values",
                             label, f->tag);
                    return false;
                }
                const duckdb_list_entry *entries = (const duckdb_list_entry *)duckdb_vector_get_data(cvec);
                duckdb_list_entry e = entries[row];
                duckdb_vector child = duckdb_list_vector_get_child(cvec);
                if (e.length > (idx_t)INT_MAX || !copy_ensure_flt_buf(g, (size_t)e.length)) {
                    snprintf(err, err_cap, "%s: out of memory updating INFO/%s", label, f->tag);
                    return false;
                }
                for (idx_t k = 0; k < e.length; k++) {
                    double dv = 0.0;
                    if (!copy_read_double(child, f->child_type_id, f->dec_internal, f->dec_scale,
                                          e.offset + k, &dv) || isnan(dv)) {
                        bcf_float_set_missing(g->flt_buf[k]);
                    } else {
                        g->flt_buf[k] = (float)dv;
                    }
                }
                if (bcf_update_info_float(g->out_hdr, g->rec, f->tag,
                                          e.length > 0 ? g->flt_buf : NULL, (int)e.length) < 0) {
                    snprintf(err, err_cap, "%s: failed updating INFO/%s", label, f->tag);
                    return false;
                }
            } else {
                if (!copy_is_float_type(f->type_id) && !copy_is_int_type(f->type_id)) {
                    snprintf(err, err_cap, "%s: INFO/%s is Type=Float and expects numeric values",
                             label, f->tag);
                    return false;
                }
                double dv = 0.0;
                float fv = 0.0f;
                if (!copy_read_double(cvec, f->type_id, f->dec_internal, f->dec_scale, row, &dv) ||
                    isnan(dv)) {
                    bcf_float_set_missing(fv);
                } else {
                    fv = (float)dv;
                }
                if (bcf_update_info_float(g->out_hdr, g->rec, f->tag, &fv, 1) < 0) {
                    snprintf(err, err_cap, "%s: failed updating INFO/%s", label, f->tag);
                    return false;
                }
            }
        } else if (ht == BCF_HT_STR) {
            if (f->is_list) {
                if (f->child_type_id != DUCKDB_TYPE_VARCHAR && f->child_type_id != DUCKDB_TYPE_SQLNULL) {
                    snprintf(err, err_cap, "%s: INFO/%s is Type=String and expects VARCHAR", label, f->tag);
                    return false;
                }
                const duckdb_list_entry *entries = (const duckdb_list_entry *)duckdb_vector_get_data(cvec);
                duckdb_list_entry e = entries[row];
                duckdb_vector child = duckdb_list_vector_get_child(cvec);
                if (e.length == 0) {
                    if (bcf_update_info_string(g->out_hdr, g->rec, f->tag, NULL) < 0) {
                        snprintf(err, err_cap, "%s: failed clearing INFO/%s", label, f->tag);
                        return false;
                    }
                    continue;
                }
                g->str_buf.l = 0;
                for (idx_t k = 0; k < e.length; k++) {
                    if (k > 0 && kputc(',', &g->str_buf) < 0) {
                        snprintf(err, err_cap, "%s: out of memory updating INFO/%s", label, f->tag);
                        return false;
                    }
                    const char *sp = NULL;
                    size_t sl = 0;
                    if (f->child_type_id != DUCKDB_TYPE_SQLNULL &&
                        copy_read_varchar_view(child, e.offset + k, &sp, &sl) && sl > 0) {
                        if (kputsn(sp, sl, &g->str_buf) < 0) {
                            snprintf(err, err_cap, "%s: out of memory updating INFO/%s", label, f->tag);
                            return false;
                        }
                    } else if (kputc('.', &g->str_buf) < 0) {
                        snprintf(err, err_cap, "%s: out of memory updating INFO/%s", label, f->tag);
                        return false;
                    }
                }
                if (ks_resize(&g->str_buf, g->str_buf.l + 1) < 0) {
                    snprintf(err, err_cap, "%s: out of memory updating INFO/%s", label, f->tag);
                    return false;
                }
                g->str_buf.s[g->str_buf.l] = '\0';
                if (bcf_update_info_string(g->out_hdr, g->rec, f->tag, g->str_buf.s) < 0) {
                    snprintf(err, err_cap, "%s: failed updating INFO/%s", label, f->tag);
                    return false;
                }
            } else {
                if (f->type_id != DUCKDB_TYPE_VARCHAR) {
                    snprintf(err, err_cap, "%s: INFO/%s is Type=String and expects VARCHAR", label, f->tag);
                    return false;
                }
                const char *sp = NULL;
                size_t sl = 0;
                copy_read_varchar_view(cvec, row, &sp, &sl);
                if (!copy_set_cstr(&g->str_buf, sp, sl)) {
                    snprintf(err, err_cap, "%s: out of memory updating INFO/%s", label, f->tag);
                    return false;
                }
                if (bcf_update_info_string(g->out_hdr, g->rec, f->tag, g->str_buf.s) < 0) {
                    snprintf(err, err_cap, "%s: failed updating INFO/%s", label, f->tag);
                    return false;
                }
            }
        } else {
            snprintf(err, err_cap, "%s: unsupported htslib INFO type for '%s'", label, f->tag);
            return false;
        }
    }
    return true;
}

/* Parse a raw VCF INFO string ("KEY=VAL;FLAG;...") into g->rec using g->out_hdr. */
static bool copy_apply_info_varchar(bcf_copy_global_t *g, const char *info_ptr, size_t info_len,
                                    const char *label, char *err, size_t err_cap) {
    if (!info_ptr || info_len == 0 || (info_len == 1 && info_ptr[0] == '.')) {
        return true;
    }
    size_t pos = 0;
    while (pos < info_len) {
        size_t start = pos;
        while (pos < info_len && info_ptr[pos] != ';') pos++;
        size_t tok_len = pos - start;
        if (pos < info_len) pos++;
        if (tok_len == 0) continue;

        const char *tok = info_ptr + start;
        const char *eq = (const char *)memchr(tok, '=', tok_len);
        size_t key_len = eq ? (size_t)(eq - tok) : tok_len;
        if (key_len == 0 || key_len >= 256) {
            snprintf(err, err_cap, "%s: invalid INFO key length in INFO string", label);
            return false;
        }
        char key[256];
        memcpy(key, tok, key_len);
        key[key_len] = '\0';

        int hdr_id = bcf_hdr_id2int(g->out_hdr, BCF_DT_ID, key);
        if (!bcf_hdr_idinfo_exists(g->out_hdr, BCF_HL_INFO, hdr_id)) {
            snprintf(err, err_cap,
                     "%s: INFO tag '%s' is not declared in header (declare with ADD_HEADER)",
                     label, key);
            return false;
        }
        int ht = bcf_hdr_id2type(g->out_hdr, BCF_HL_INFO, hdr_id);
        if (ht == BCF_HT_FLAG) {
            if (bcf_update_info_flag(g->out_hdr, g->rec, key, NULL, 1) < 0) {
                snprintf(err, err_cap, "%s: failed setting INFO/%s flag", label, key);
                return false;
            }
            continue;
        }
        if (!eq) {
            snprintf(err, err_cap, "%s: INFO/%s requires '=value'", label, key);
            return false;
        }
        const char *val = eq + 1;
        size_t val_len = tok_len - key_len - 1;
        if (ht == BCF_HT_STR) {
            if (!copy_set_cstr(&g->str_buf, val, val_len) ||
                bcf_update_info_string(g->out_hdr, g->rec, key, g->str_buf.s) < 0) {
                snprintf(err, err_cap, "%s: failed setting INFO/%s string", label, key);
                return false;
            }
        } else if (ht == BCF_HT_INT) {
            size_t count = 0;
            size_t vp = 0;
            while (vp <= val_len) {
                size_t vs = vp;
                while (vp < val_len && val[vp] != ',') vp++;
                size_t vl = vp - vs;
                if (!copy_ensure_int_buf(g, count + 1) || !copy_set_cstr(&g->str_buf, val + vs, vl)) {
                    snprintf(err, err_cap, "%s: out of memory parsing INFO/%s", label, key);
                    return false;
                }
                if (vl == 0 || (vl == 1 && g->str_buf.s[0] == '.')) {
                    g->int_buf[count++] = bcf_int32_missing;
                } else {
                    char *endp = NULL;
                    errno = 0;
                    long long lv = strtoll(g->str_buf.s, &endp, 10);
                    if (errno != 0 || !endp || *endp != '\0' || lv < INT32_MIN + 2 || lv > INT32_MAX) {
                        snprintf(err, err_cap, "%s: invalid integer '%s' for INFO/%s",
                                 label, g->str_buf.s, key);
                        return false;
                    }
                    g->int_buf[count++] = (int32_t)lv;
                }
                if (vp >= val_len) break;
                vp++;
            }
            if (bcf_update_info_int32(g->out_hdr, g->rec, key, g->int_buf, (int)count) < 0) {
                snprintf(err, err_cap, "%s: failed setting INFO/%s integer", label, key);
                return false;
            }
        } else if (ht == BCF_HT_REAL) {
            size_t count = 0;
            size_t vp = 0;
            while (vp <= val_len) {
                size_t vs = vp;
                while (vp < val_len && val[vp] != ',') vp++;
                size_t vl = vp - vs;
                if (!copy_ensure_flt_buf(g, count + 1) || !copy_set_cstr(&g->str_buf, val + vs, vl)) {
                    snprintf(err, err_cap, "%s: out of memory parsing INFO/%s", label, key);
                    return false;
                }
                if (vl == 0 || (vl == 1 && g->str_buf.s[0] == '.')) {
                    bcf_float_set_missing(g->flt_buf[count++]);
                } else {
                    char *endp = NULL;
                    errno = 0;
                    double dv = strtod(g->str_buf.s, &endp);
                    if (errno != 0 || !endp || *endp != '\0' || isnan(dv)) {
                        snprintf(err, err_cap, "%s: invalid float '%s' for INFO/%s",
                                 label, g->str_buf.s, key);
                        return false;
                    }
                    g->flt_buf[count++] = (float)dv;
                }
                if (vp >= val_len) break;
                vp++;
            }
            if (bcf_update_info_float(g->out_hdr, g->rec, key, g->flt_buf, (int)count) < 0) {
                snprintf(err, err_cap, "%s: failed setting INFO/%s float", label, key);
                return false;
            }
        }
    }
    return true;
}

static bool copy_apply_patch_struct(const bcf_copy_bind_t *bind, bcf_copy_global_t *g,
                                    duckdb_vector patch_vec, idx_t row,
                                    const char *label, char *err, size_t err_cap) {
    if (!copy_row_valid(patch_vec, row)) {
        return true;
    }

    int ref_idx = -1;
    int alt_idx = -1;
    for (idx_t i = 0; i < bind->n_patch_fields; i++) {
        if (bind->patch_fields[i].kind == PATCH_FIELD_REF) ref_idx = (int)i;
        else if (bind->patch_fields[i].kind == PATCH_FIELD_ALT) alt_idx = (int)i;
    }

    /* Handle REF/ALT together if either is present in the patch struct. */
    if (ref_idx >= 0 || alt_idx >= 0) {
        const char *ref_p = NULL;
        size_t ref_l = 0;
        bool has_new_ref = false;
        if (ref_idx >= 0 && bind->patch_fields[ref_idx].type_id != DUCKDB_TYPE_SQLNULL) {
            duckdb_vector rvec = duckdb_struct_vector_get_child(patch_vec, (idx_t)ref_idx);
            if (copy_row_valid(rvec, row)) {
                copy_read_varchar_view(rvec, row, &ref_p, &ref_l);
                has_new_ref = true;
            }
        }
        bool has_new_alt = false;
        duckdb_vector avec = NULL;
        if (alt_idx >= 0 && bind->patch_fields[alt_idx].type_id != DUCKDB_TYPE_SQLNULL) {
            avec = duckdb_struct_vector_get_child(patch_vec, (idx_t)alt_idx);
            has_new_alt = copy_row_valid(avec, row);
        }
        if (has_new_ref || has_new_alt) {
            bcf_unpack(g->rec, BCF_UN_STR);
            char *saved_ref = NULL;
            if (!has_new_ref) {
                if (g->rec->n_allele < 1 || !g->rec->d.allele[0]) {
                    snprintf(err, err_cap, "%s: existing record has no REF allele", label);
                    return false;
                }
                saved_ref = copy_strdup(g->rec->d.allele[0]);
                if (!saved_ref) {
                    snprintf(err, err_cap, "%s: out of memory copying existing REF", label);
                    return false;
                }
                ref_p = saved_ref;
                ref_l = strlen(saved_ref);
            }
            if (has_new_alt) {
                bool ok = copy_apply_alleles(g, ref_p, ref_l, avec,
                                             bind->patch_fields[alt_idx].type_id,
                                             bind->patch_fields[alt_idx].is_list,
                                             bind->patch_fields[alt_idx].child_type_id, row,
                                             label, err, err_cap);
                free(saved_ref);
                if (!ok) return false;
            } else {
                /* Keep existing ALT alleles with updated REF. */
                g->str_buf.l = 0;
                bool ok = kputsn(ref_p, ref_l, &g->str_buf) >= 0;
                for (int a = 1; ok && a < g->rec->n_allele; a++) {
                    ok = kputc(',', &g->str_buf) >= 0 &&
                         kputs(g->rec->d.allele[a], &g->str_buf) >= 0;
                }
                free(saved_ref);
                if (!ok || ks_resize(&g->str_buf, g->str_buf.l + 1) < 0) {
                    snprintf(err, err_cap, "%s: out of memory rebuilding alleles", label);
                    return false;
                }
                g->str_buf.s[g->str_buf.l] = '\0';
                if (bcf_update_alleles_str(g->out_hdr, g->rec, g->str_buf.s) != 0) {
                    snprintf(err, err_cap, "%s: failed updating REF allele", label);
                    return false;
                }
            }
        }
    }

    for (idx_t i = 0; i < bind->n_patch_fields; i++) {
        const patch_field_t *pf = &bind->patch_fields[i];
        duckdb_vector cvec = duckdb_struct_vector_get_child(patch_vec, i);
        switch (pf->kind) {
        case PATCH_FIELD_REF:
        case PATCH_FIELD_ALT:
            break;
        case PATCH_FIELD_POS: {
            int64_t pos1 = 0;
            if (copy_read_int64(cvec, pf->type_id, row, &pos1)) {
                if (pos1 < 1) {
                    snprintf(err, err_cap, "%s: patch.pos must be >= 1 (got %" PRId64 ")", label, pos1);
                    return false;
                }
                g->rec->pos = (hts_pos_t)(pos1 - 1);
            }
            break;
        }
        case PATCH_FIELD_ID: {
            const char *p = NULL;
            size_t l = 0;
            if (pf->type_id == DUCKDB_TYPE_SQLNULL ||
                !copy_read_varchar_view(cvec, row, &p, &l) || l == 0) {
                if (bcf_update_id(g->out_hdr, g->rec, ".") != 0) {
                    snprintf(err, err_cap, "%s: failed clearing ID", label);
                    return false;
                }
            } else {
                if (!copy_set_cstr(&g->str_buf, p, l) ||
                    bcf_update_id(g->out_hdr, g->rec, g->str_buf.s) != 0) {
                    snprintf(err, err_cap, "%s: failed updating ID", label);
                    return false;
                }
            }
            break;
        }
        case PATCH_FIELD_QUAL:
            if (!copy_apply_qual(g, cvec, pf->type_id, pf->dec_internal, pf->dec_scale, row,
                                 label, err, err_cap)) {
                return false;
            }
            break;
        case PATCH_FIELD_FILTER:
            if (!copy_apply_filter(g, cvec, pf->type_id, pf->is_list, pf->child_type_id, row,
                                   label, err, err_cap)) {
                return false;
            }
            break;
        case PATCH_FIELD_INFO:
            if (pf->type_id != DUCKDB_TYPE_SQLNULL &&
                !copy_apply_info_struct(g, cvec, pf->info_fields, pf->n_info_fields, row,
                                        label, err, err_cap)) {
                return false;
            }
            break;
        }
    }
    return true;
}

/* ============================================================================
 * Sink and finalize
 * ============================================================================ */

static bool copy_sink_raw_row(const bcf_copy_bind_t *bind, bcf_copy_global_t *g,
                              duckdb_vector *vecs, idx_t row,
                              const char *label, char *err, size_t err_cap) {
    if (!copy_row_valid(vecs[0], row)) {
        snprintf(err, err_cap, "%s: RAW_RECORD value cannot be NULL", label);
        return false;
    }
    duckdb_string_t *blobs = (duckdb_string_t *)duckdb_vector_get_data(vecs[0]);
    const uint8_t *blob_ptr = (const uint8_t *)duckdb_string_t_data(&blobs[row]);
    size_t blob_len = (size_t)duckdb_string_t_length(blobs[row]);

    if (!duckhts_bcf_raw_record_decode(blob_ptr, blob_len, g->expected_fingerprint,
                                       g->src_hdr, g->rec, err, err_cap)) {
        return false;
    }
    if (g->needs_translate && bcf_translate(g->out_hdr, g->src_hdr, g->rec) != 0) {
        snprintf(err, err_cap, "%s: failed translating record to output header", label);
        return false;
    }
    if (bind->col_count == 2) {
        if (!copy_apply_patch_struct(bind, g, vecs[1], row, label, err, err_cap)) {
            return false;
        }
    }
    if (bcf_write(g->fp, g->out_hdr, g->rec) != 0) {
        snprintf(err, err_cap, "%s: failed writing BCF/VCF record", label);
        return false;
    }
    return true;
}

static bool copy_sink_sites_row(const bcf_copy_bind_t *bind, bcf_copy_global_t *g,
                                duckdb_vector *vecs, idx_t row,
                                const char *label, char *err, size_t err_cap) {
    bcf_clear(g->rec);
    bcf_float_set_missing(g->rec->qual);

    /* CHROM (col 0) */
    const char *chrom_p = NULL;
    size_t chrom_l = 0;
    if (!copy_read_varchar_view(vecs[0], row, &chrom_p, &chrom_l) || chrom_l == 0) {
        snprintf(err, err_cap, "%s: CHROM cannot be NULL or empty", label);
        return false;
    }
    if (!copy_set_cstr(&g->str_buf, chrom_p, chrom_l)) {
        snprintf(err, err_cap, "%s: out of memory reading CHROM", label);
        return false;
    }
    int rid = bcf_hdr_name2id(g->out_hdr, g->str_buf.s);
    if (rid < 0) {
        if (bind->fmt == DUCKHTS_COPY_FMT_BCF) {
            snprintf(err, err_cap,
                     "%s: contig '%s' is not declared in header (pass HEADER_FROM or ADD_HEADER ['##contig=<ID=%s>'])",
                     label, g->str_buf.s, g->str_buf.s);
            return false;
        }
        /* VCF text allows records whose contig was not declared upfront; register in memory
         * so bcf_write formats the CHROM string cleanly. */
        kstring_t ctg_line = KS_INITIALIZE;
        int rc = ksprintf(&ctg_line, "##contig=<ID=%s>", g->str_buf.s);
        if (rc < 0 || bcf_hdr_append(g->out_hdr, ctg_line.s) != 0 || bcf_hdr_sync(g->out_hdr) < 0) {
            ks_free(&ctg_line);
            snprintf(err, err_cap, "%s: failed registering contig '%s'", label, g->str_buf.s);
            return false;
        }
        ks_free(&ctg_line);
        rid = bcf_hdr_name2id(g->out_hdr, g->str_buf.s);
        if (rid < 0) {
            snprintf(err, err_cap, "%s: failed resolving contig '%s'", label, g->str_buf.s);
            return false;
        }
    }
    g->rec->rid = rid;

    /* POS (col 1, 1-based) */
    int64_t pos1 = 0;
    if (!copy_read_int64(vecs[1], bind->col_types[1], row, &pos1) || pos1 < 1) {
        snprintf(err, err_cap, "%s: POS must be a non-null integer >= 1", label);
        return false;
    }
    g->rec->pos = (hts_pos_t)(pos1 - 1);

    idx_t ref_col = (bind->col_count == 4) ? 2 : 3;
    idx_t alt_col = (bind->col_count == 4) ? 3 : 4;

    if (bind->col_count >= 7 && bind->col_types[2] != DUCKDB_TYPE_SQLNULL) {
        const char *id_p = NULL;
        size_t id_l = 0;
        if (copy_read_varchar_view(vecs[2], row, &id_p, &id_l) && id_l > 0) {
            if (!copy_set_cstr(&g->str_buf, id_p, id_l) ||
                bcf_update_id(g->out_hdr, g->rec, g->str_buf.s) != 0) {
                snprintf(err, err_cap, "%s: failed setting ID", label);
                return false;
            }
        }
    }

    const char *ref_p = NULL;
    size_t ref_l = 0;
    if (!copy_read_varchar_view(vecs[ref_col], row, &ref_p, &ref_l) || ref_l == 0) {
        snprintf(err, err_cap, "%s: REF allele cannot be NULL or empty", label);
        return false;
    }
    if (!copy_apply_alleles(g, ref_p, ref_l, vecs[alt_col], bind->col_types[alt_col],
                            bind->col_is_list[alt_col], bind->col_child_types[alt_col], row,
                            label, err, err_cap)) {
        return false;
    }

    if (bind->col_count >= 7) {
        if (!copy_apply_qual(g, vecs[5], bind->col_types[5], bind->col_dec_internal[5],
                             bind->col_dec_scale[5], row, label, err, err_cap)) {
            return false;
        }
        if (!copy_apply_filter(g, vecs[6], bind->col_types[6], bind->col_is_list[6],
                               bind->col_child_types[6], row, label, err, err_cap)) {
            return false;
        }
    }

    if (bind->col_count == 8 && bind->col_types[7] != DUCKDB_TYPE_SQLNULL) {
        if (bind->col_types[7] == DUCKDB_TYPE_STRUCT) {
            if (!copy_apply_info_struct(g, vecs[7], bind->sites_info_fields,
                                        bind->n_sites_info_fields, row, label, err, err_cap)) {
                return false;
            }
        } else {
            const char *info_p = NULL;
            size_t info_l = 0;
            if (copy_read_varchar_view(vecs[7], row, &info_p, &info_l) && info_l > 0) {
                if (!copy_apply_info_varchar(g, info_p, info_l, label, err, err_cap)) {
                    return false;
                }
            }
        }
    }

    if (bcf_write(g->fp, g->out_hdr, g->rec) != 0) {
        snprintf(err, err_cap, "%s: failed writing BCF/VCF record", label);
        return false;
    }
    return true;
}

static void bcf_copy_sink(duckdb_copy_function_sink_info info, duckdb_data_chunk input) {
    const bcf_copy_bind_t *bind =
        (const bcf_copy_bind_t *)duckdb_copy_function_sink_get_bind_data(info);
    bcf_copy_global_t *g =
        (bcf_copy_global_t *)duckdb_copy_function_sink_get_global_state(info);
    const char *label = copy_fmt_label(bind->fmt);
    idx_t nrows = duckdb_data_chunk_get_size(input);
    if (nrows == 0) return;

    duckdb_vector vecs[8];
    for (idx_t c = 0; c < bind->col_count; c++) {
        vecs[c] = duckdb_data_chunk_get_vector(input, c);
    }

    char err[512] = {0};
    bool ok = true;

    bcf_copy_lock(g);
    if (g->failed) {
        bcf_copy_unlock(g);
        return;
    }
    for (idx_t r = 0; r < nrows; r++) {
        ok = (bind->mode == DUCKHTS_COPY_MODE_RAW)
                 ? copy_sink_raw_row(bind, g, vecs, r, label, err, sizeof(err))
                 : copy_sink_sites_row(bind, g, vecs, r, label, err, sizeof(err));
        if (!ok) {
            g->failed = true;
            break;
        }
    }
    bcf_copy_unlock(g);

    if (!ok) {
        duckdb_copy_function_sink_set_error(info, err[0] ? err : "COPY FORMAT vcf/bcf: write failed");
    }
}

static void bcf_copy_finalize(duckdb_copy_function_finalize_info info) {
    const bcf_copy_bind_t *bind =
        (const bcf_copy_bind_t *)duckdb_copy_function_finalize_get_bind_data(info);
    bcf_copy_global_t *g =
        (bcf_copy_global_t *)duckdb_copy_function_finalize_get_global_state(info);
    const char *label = copy_fmt_label(bind->fmt);
    if (!g || g->finalized) return;
    g->finalized = true;

    bool ok = !g->failed;
    if (g->fp) {
        int rc = hts_close(g->fp);
        g->fp = NULL;
        if (rc != 0 && ok) {
            ok = false;
            char err[256];
            snprintf(err, sizeof(err), "%s: failed closing output stream", label);
            duckdb_copy_function_finalize_set_error(info, err);
        }
    }
    if (!g->is_stdout) {
        if (duckhts_output_finish(g->output_path, &g->owner, ok ? 1 : 0) != 0 && ok) {
            char err[512];
            snprintf(err, sizeof(err), "%s: failed publishing '%s': %s",
                     label, g->output_path, strerror(errno));
            duckdb_copy_function_finalize_set_error(info, err);
        }
    }
}

static bool register_one_copy_format(duckdb_connection connection, const char *name,
                                     duckhts_copy_fmt_t fmt) {
    duckdb_copy_function fn = duckdb_create_copy_function();
    if (!fn) return false;
    duckdb_copy_function_set_name(fn, name);
    duckdb_copy_function_set_extra_info(fn, (void *)(intptr_t)fmt, NULL);
    duckdb_copy_function_set_bind(fn, bcf_copy_bind);
    duckdb_copy_function_set_global_init(fn, bcf_copy_global_init);
    duckdb_copy_function_set_sink(fn, bcf_copy_sink);
    duckdb_copy_function_set_finalize(fn, bcf_copy_finalize);
    duckdb_state st = duckdb_register_copy_function(connection, fn);
    duckdb_destroy_copy_function(&fn);
    return st == DuckDBSuccess;
}

bool register_bcf_copy_functions(duckdb_connection connection) {
    return register_one_copy_format(connection, "vcf", DUCKHTS_COPY_FMT_VCF) &&
           register_one_copy_format(connection, "bcf", DUCKHTS_COPY_FMT_BCF);
}
