/**
 * Header-faithful read_bcf binding, scan scheduling and DuckDB materialization.
 * Transport and decode validation are shared with the host-neutral BCF scanner.
 *
 * Copyright (c) 2026 RBCFTools Authors
 * Licensed under MIT License
 */

#include "duckdb_extension.h"
DUCKDB_EXTENSION_EXTERN

#include "include/vep_parser.h"

#include <stdarg.h>
#include <string.h>
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <stdbool.h>
#include <limits.h>
#include <errno.h>
#include <strings.h>

// htslib headers
#include <htslib/vcf.h>
#include <htslib/hts.h>
#include <htslib/bgzf.h>
#include <htslib/hts_log.h>
#include <htslib/tbx.h>
#include <htslib/kstring.h>

#include "include/duckdb_alloc.h"
#include "include/duckdb_list.h"
#include "include/region_list.h"
#include "include/duckhts_column_names.h"
#include "include/duckhts_bind_params.h"
#include "include/duckhts_attributes.h"
#include "include/duckhts_errors.h"
#include "include/regions_bind.h"
#include "include/bcf_scan.h"
#include "include/bcf_field_vector.h"
#include "include/bcf_filter_vector.h"
#include "include/bcf_format.h"
#include "include/bcf_raw_record.h"

// =============================================================================
// Constants
// =============================================================================

#define VEP_TRANSCRIPT_ALL 0
#define VEP_TRANSCRIPT_FIRST 1

// Column indices for core VCF fields
enum {
    COL_CHROM = 0,
    COL_POS,
    COL_ID,
    COL_REF,
    COL_ALT,
    COL_QUAL,
    COL_FILTER,
    COL_CORE_COUNT  // Number of core columns (7)
};

// =============================================================================
// Field Metadata Structure
// =============================================================================

typedef struct {
    char* name;              // Field name (owned)
    int header_id;           // Header ID for bcf_get_* functions
    int header_type;         // BCF_HT_* from header (used for reading data)
    int is_list;             // Whether this is a list type
} field_meta_t;

typedef enum {
    BCF_OUT_INVALID = 0,
    BCF_OUT_CHROM,
    BCF_OUT_POS,
    BCF_OUT_ID,
    BCF_OUT_REF,
    BCF_OUT_ALT,
    BCF_OUT_QUAL,
    BCF_OUT_FILTER,
    BCF_OUT_FILE_OFFSET,
    BCF_OUT_RAW_RECORD,
    BCF_OUT_VEP,
    BCF_OUT_INFO,
    BCF_OUT_SAMPLE_ID,
    BCF_OUT_FORMAT_GT,
    BCF_OUT_FORMAT_INT,
    BCF_OUT_FORMAT_FLOAT,
    BCF_OUT_FORMAT_STRING
} bcf_out_kind_t;

typedef struct {
    idx_t out_idx;                  // Projected output vector index in DuckDB chunk
    idx_t col_id;                   // Bound table-function column id
    bcf_out_kind_t kind;
    int field_idx;                  // INFO/FORMAT/VEP output field index, if applicable
    int schema_field_idx;           // VEP schema field index, if applicable
    int sample_idx;                 // Wide FORMAT sample index; -1 means current tidy sample
    int is_list;
    int header_type;
    const field_meta_t *field;
    const vep_field_t *vep_field;
} bcf_projected_col_t;

typedef struct {
    int field_idx;
    bcf_out_kind_t kind;
    idx_t column_count;
    idx_t *projected_indices;       // Indexes into bcf_init_data_t.projected_cols
} bcf_format_group_t;

// =============================================================================
// Bind Data - stores parameters and schema info
// =============================================================================

typedef struct {
    char* file_path;
    duckhts_file_access_t *access;
    char* index_path;          // Optional explicit index path
    char* region;              // Optional region filter
    char* additional_csq_column_types;  // Optional bcftools-style override rules
    int decompression_threads; // htslib decompression worker threads per file handle
    int scan_sequential;       // Force full-file sequential streaming (no index count/parallel scan)
    duckhts_bcf_decode_policy_t decode_error_policy; // null|warn|error for BCF decode mismatches
    char** regions;            // Parsed comma-separated regions
    unsigned int n_regions;
    duckhts_interval_plan_t plan; // Immutable typed intervals when typed_regions
    int typed_regions;
    int has_selector;          // Region string or typed regions present, even if empty
    int n_samples;             // Number of samples
    char** sample_names;       // Borrowed from immutable selected_samples
    duckhts_bcf_samples_t selected_samples;

    // Tidy format options
    int tidy_format;           // If true, emit one row per variant-sample with SAMPLE_ID column
    int sample_id_col_idx;     // Column index for SAMPLE_ID (when tidy_format=true)

    int file_offset_col_idx;   // Column index for FILE_OFFSET (include_file_offset), else -1
    int raw_record_col_idx;    // Column index for RAW_RECORD (include_raw_record), else -1
    uint64_t hdr_fingerprint;  // Bound post-sample-subset header dictionary fingerprint

    // Field metadata
    int n_info_fields;
    field_meta_t* info_fields;

    int n_format_fields;
    field_meta_t* format_fields;

    // VEP/CSQ/BCSQ/ANN schema
    int n_vep_fields;
    int vep_col_start;       // Starting column index for VEP fields
    vep_schema_t* vep_schema;
    int vep_transcript_mode; // VEP_TRANSCRIPT_FIRST (scalar) for now
    int info_col_start;
    int format_col_start;

    // Total column count
    int total_columns;

    // Index memory is immutable after bind and outlives every local iterator.
    duckhts_bcf_index_t index;
    int n_contigs;             // Number of contigs for parallel scan
    char** contig_names;       // Contig names (owned)
    uint64_t index_row_count;
    int index_row_count_valid;
} bcf_bind_data_t;

// =============================================================================
// Global Init Data - shared across all threads
// =============================================================================

typedef struct {
    volatile int current_contig;  // Next contig to assign (use atomic ops!)
    int n_contigs;                // Total number of contigs
    char** contig_names;          // Contig names (reference to bind data)
    int has_region;               // User specified a region
} bcf_global_init_data_t;

// =============================================================================
// Init Data - per-thread scanning state (now used as local init)
// =============================================================================

typedef struct {
    duckhts_bcf_scan_t scan; // Worker-owned transport; immutable index borrowed from bind.
    bcf1_t* rec;             // Owned pending record, retained across tidy output chunks
    kstring_t gt_kstr;        // Thread-local reusable GT formatter buffer

    int done;

    // Projection pushdown
    idx_t column_count;
    idx_t* column_ids;
    bcf_projected_col_t* projected_cols;
    idx_t site_column_count;
    idx_t* site_column_indices;
    int n_format_groups;
    bcf_format_group_t* format_groups;
    int unpack_mask;
    int need_vep;
    int count_only;
    uint64_t count_remaining;

    // FILE_OFFSET: the BGZF virtual position immediately after the current
    // record, taken when the record is read, so that tidy rows of one record
    // share it across output chunks. Only BGZF-compressed input has one.
    int file_offset_projected;
    int file_offset_bgzf;
    uint64_t record_end_offset;

    // RAW_RECORD: binary bcf1_t wire payload, encoded once per record.
    int raw_record_projected;
    kstring_t raw_record_kstr;

    // Parallel scan state
    int is_parallel;
    int needs_next_contig;     // Flag to request next contig assignment
    // Tidy format state: tracks which sample we're emitting for current record
    int tidy_current_sample;   // Current sample index in tidy mode (-1 = need to read next record)
    int tidy_record_valid;     // Whether we have a valid record buffered for tidy mode

    // Worker-owned decode buffers. Loaded values and CSQ descriptors belong to
    // the current record, including when tidy samples span output chunks.
    int cache_n_format_fields;
    int cache_n_info_fields;
    duckhts_bcf_format_t *formats;
    int *info_loaded;
    int *info_ret;
    int *info_n_values;
    int *info_flag;
    int32_t **info_i32;
    float **info_f32;
    char **info_str;
    vep_record_t *vep_rec;
    int vep_loaded;
} bcf_init_data_t;

/* The work list must use the iterator's dictionary. VCF headers need not list
 * every Tabix contig, especially when index_path is not colocated with the file.
 * BCF record IDs remain tied to the header. Bind owns the copied names. */
static int bcf_bind_contig_names(bcf_bind_data_t *bind, bcf_hdr_t *hdr, tbx_t *tbx) {
    int count = 0;
    /* Both APIs return compact names even when BCF contig IDs have gaps.
     * Free the array; each name borrows the header or index. */
    const char **names = tbx ? tbx_seqnames(tbx, &count) : bcf_hdr_seqnames(hdr, &count);
    if (!names) return 0;
    int ok = 0;
    if (count < 0) goto cleanup;
    bind->n_contigs = count;
    if (count > 0) {
        bind->contig_names = duckhts_alloc_array(count, sizeof(*bind->contig_names));
        if (!bind->contig_names) goto cleanup;
        for (int i = 0; i < count; i++) {
            bind->contig_names[i] = duckhts_copy_string(names[i]);
            if (!bind->contig_names[i]) goto cleanup;
        }
    }
    ok = 1;
cleanup:
    free(names);
    return ok;
}

// =============================================================================
// Memory Management
// =============================================================================

static void destroy_bind_data(void* data) {
    bcf_bind_data_t* bind = (bcf_bind_data_t*)data;
    if (!bind) return;

    if (bind->file_path) duckdb_free(bind->file_path);
    duckhts_file_access_destroy(bind->access);
    if (bind->index_path) duckdb_free(bind->index_path);
    if (bind->region) duckdb_free(bind->region);
    if (bind->additional_csq_column_types) duckdb_free(bind->additional_csq_column_types);
    free(bind->regions); /* one region-list allocation, including strings */
    duckhts_interval_plan_destroy(&bind->plan);

    duckhts_bcf_samples_destroy(&bind->selected_samples);

    if (bind->info_fields) {
        for (int i = 0; i < bind->n_info_fields; i++) {
            if (bind->info_fields[i].name) duckdb_free(bind->info_fields[i].name);
        }
        duckdb_free(bind->info_fields);
    }

    if (bind->format_fields) {
        for (int i = 0; i < bind->n_format_fields; i++) {
            if (bind->format_fields[i].name) duckdb_free(bind->format_fields[i].name);
        }
        duckdb_free(bind->format_fields);
    }

    if (bind->contig_names) {
        for (int i = 0; i < bind->n_contigs; i++) {
            if (bind->contig_names[i]) duckdb_free(bind->contig_names[i]);
        }
        duckdb_free(bind->contig_names);
    }

    if (bind->vep_schema) {
        vep_schema_destroy(bind->vep_schema);
    }

    duckhts_bcf_index_destroy(&bind->index);

    duckdb_free(bind);
}

static void destroy_global_init_data(void* data) {
    bcf_global_init_data_t* global = (bcf_global_init_data_t*)data;
    if (global) {
        // contig_names is a reference, don't free
        duckdb_free(global);
    }
}

static void bcf_decode_cache_free(bcf_init_data_t *init) {
    if (!init) return;
    if (init->formats) {
        for (int i = 0; i < init->cache_n_format_fields; i++)
            duckhts_bcf_format_destroy(&init->formats[i]);
        duckdb_free(init->formats);
    }

    for (int i = 0; i < init->cache_n_info_fields; i++) {
        if (init->info_i32 && init->info_i32[i]) free(init->info_i32[i]);
        if (init->info_f32 && init->info_f32[i]) free(init->info_f32[i]);
        if (init->info_str && init->info_str[i]) free(init->info_str[i]);
    }
    if (init->info_loaded) duckdb_free(init->info_loaded);
    if (init->info_ret) duckdb_free(init->info_ret);
    if (init->info_n_values) duckdb_free(init->info_n_values);
    if (init->info_flag) duckdb_free(init->info_flag);
    if (init->info_i32) duckdb_free(init->info_i32);
    if (init->info_f32) duckdb_free(init->info_f32);
    if (init->info_str) duckdb_free(init->info_str);
    if (init->vep_rec) vep_record_destroy(init->vep_rec);

    init->formats = NULL;
    init->info_loaded = NULL;
    init->info_ret = NULL;
    init->info_n_values = NULL;
    init->info_flag = NULL;
    init->info_i32 = NULL;
    init->info_f32 = NULL;
    init->info_str = NULL;
    init->vep_rec = NULL;
    init->vep_loaded = 0;
    init->cache_n_format_fields = 0;
    init->cache_n_info_fields = 0;
}

static int bcf_decode_cache_init(bcf_init_data_t *init, const bcf_bind_data_t *bind) {
    if (!init || !bind) return 0;
    init->cache_n_format_fields = bind->n_format_fields;
    init->cache_n_info_fields = bind->n_info_fields;

    if (bind->n_format_fields > 0) {
        init->formats = duckhts_alloc_array(bind->n_format_fields, sizeof(*init->formats));
        if (!init->formats) {
            bcf_decode_cache_free(init);
            return 0;
        }
    }

    if (bind->n_info_fields > 0) {
        size_t ninfo = (size_t)bind->n_info_fields;
        init->info_loaded = duckhts_alloc_array(ninfo, sizeof(*init->info_loaded));
        init->info_ret = duckhts_alloc_array(ninfo, sizeof(*init->info_ret));
        init->info_n_values = duckhts_alloc_array(ninfo, sizeof(*init->info_n_values));
        init->info_flag = duckhts_alloc_array(ninfo, sizeof(*init->info_flag));
        init->info_i32 = duckhts_alloc_array(ninfo, sizeof(*init->info_i32));
        init->info_f32 = duckhts_alloc_array(ninfo, sizeof(*init->info_f32));
        init->info_str = duckhts_alloc_array(ninfo, sizeof(*init->info_str));
        if (!init->info_loaded || !init->info_ret || !init->info_n_values ||
            !init->info_flag || !init->info_i32 || !init->info_f32 || !init->info_str) {
            bcf_decode_cache_free(init);
            return 0;
        }
    }

    return 1;
}

static void destroy_init_data(void* data) {
    bcf_init_data_t* init = (bcf_init_data_t*)data;
    if (!init) return;

    bcf_decode_cache_free(init);
    if (init->rec) bcf_destroy(init->rec);
    duckhts_bcf_scan_close(&init->scan);
    if (init->column_ids) duckdb_free(init->column_ids);
    if (init->projected_cols) duckdb_free(init->projected_cols);
    if (init->site_column_indices) duckdb_free(init->site_column_indices);
    if (init->format_groups) {
        for (int i = 0; i < init->n_format_groups; i++) {
            if (init->format_groups[i].projected_indices) {
                duckdb_free(init->format_groups[i].projected_indices);
            }
        }
        duckdb_free(init->format_groups);
    }
    ks_free(&init->gt_kstr);
    ks_free(&init->raw_record_kstr);

    duckdb_free(init);
}

// =============================================================================
// String Utilities
// =============================================================================


static int bcf_projection_unpack_mask(const bcf_bind_data_t* bind, const idx_t* column_ids, idx_t column_count) {
    int mask = 0;
    if (!bind || !column_ids) {
        return mask;
    }

    for (idx_t i = 0; i < column_count; i++) {
        idx_t col_id = column_ids[i];

        if (col_id == COL_ID || col_id == COL_REF || col_id == COL_ALT) {
            mask |= BCF_UN_STR;
            continue;
        }
        if (col_id == COL_FILTER) {
            mask |= BCF_UN_FLT;
            continue;
        }
        if (bind->raw_record_col_idx >= 0 && col_id == (idx_t)bind->raw_record_col_idx) {
            mask |= BCF_UN_ALL;
            continue;
        }
        if (bind->vep_schema &&
            col_id >= (idx_t)bind->vep_col_start &&
            col_id < (idx_t)(bind->vep_col_start + bind->n_vep_fields)) {
            mask |= BCF_UN_INFO;
            continue;
        }
        if (col_id >= (idx_t)bind->info_col_start &&
            col_id < (idx_t)(bind->info_col_start + bind->n_info_fields)) {
            mask |= BCF_UN_INFO;
            continue;
        }
        if (col_id >= (idx_t)bind->format_col_start &&
            col_id < (idx_t)bind->total_columns) {
            mask |= BCF_UN_FMT;
        }
    }

    return mask;
}

static int bcf_projection_needs_vep(const bcf_bind_data_t* bind, const idx_t* column_ids, idx_t column_count) {
    if (!bind || !bind->vep_schema || !column_ids) {
        return 0;
    }

    for (idx_t i = 0; i < column_count; i++) {
        idx_t col_id = column_ids[i];
        if (col_id >= (idx_t)bind->vep_col_start &&
            col_id < (idx_t)(bind->vep_col_start + bind->n_vep_fields)) {
            return 1;
        }
    }

    return 0;
}

static bcf_out_kind_t bcf_projected_format_kind(const field_meta_t *field) {
    if (!field) {
        return BCF_OUT_INVALID;
    }
    if (field->header_type == BCF_HT_INT) {
        return BCF_OUT_FORMAT_INT;
    }
    if (field->header_type == BCF_HT_REAL) {
        return BCF_OUT_FORMAT_FLOAT;
    }
    if (field->name && strcmp(field->name, "GT") == 0) {
        return BCF_OUT_FORMAT_GT;
    }
    return BCF_OUT_FORMAT_STRING;
}

static int bcf_out_kind_is_format(bcf_out_kind_t kind) {
    return kind == BCF_OUT_FORMAT_GT ||
           kind == BCF_OUT_FORMAT_INT ||
           kind == BCF_OUT_FORMAT_FLOAT ||
           kind == BCF_OUT_FORMAT_STRING;
}

static int bcf_record_has_info_field(bcf1_t *rec, const field_meta_t *field) {
    return rec && field && bcf_get_info_id(rec, field->header_id) != NULL;
}


static int bcf_reader_input_is_bcf(htsFile *fp) {
    const htsFormat *fmt = fp ? hts_get_format(fp) : NULL;
    return fmt && fmt->format == bcf;
}

static int bcf_handle_decode_diagnostic(duckhts_bcf_decode_policy_t policy, const char *msg) {
    if (policy == DUCKHTS_BCF_DECODE_ERROR) return 0;
    if (policy == DUCKHTS_BCF_DECODE_WARN && msg && msg[0]) hts_log_warning("%s", msg);
    return 1;
}

static int bcf_check_info_values(const field_meta_t *field, bcf_hdr_t *hdr, bcf1_t *rec,
                                  const void *values, int *count,
                                  duckhts_bcf_decode_policy_t policy, char *err, size_t err_size) {
    duckhts_bcf_decode_status_t status = duckhts_bcf_decode_status(
        "read_bcf", "INFO", field->name, hdr, rec, *count, err, err_size);
    if (status == DUCKHTS_BCF_DECODE_FATAL) return 0;
    if (status == DUCKHTS_BCF_DECODE_OK &&
        duckhts_bcf_check_scalar_count(hdr, rec, DUCKHTS_BCF_FIELD_INFO, field->header_id,
            field->header_type, values, *count, "read_bcf", err, err_size)) return 1;
    *count = 0;
    return bcf_handle_decode_diagnostic(policy, err);
}


static int bcf_projected_columns_init(bcf_init_data_t *local, const bcf_bind_data_t *bind,
                                      char *err, size_t err_size) {
    if (!local || !bind || local->column_count == 0) {
        return 1;
    }

    const char *reader_name = "read_bcf";

    local->projected_cols = duckhts_alloc_array(local->column_count, sizeof(*local->projected_cols));
    if (!local->projected_cols) {
        snprintf(err, err_size, "%s: out of memory allocating projected column descriptors", reader_name);
        return 0;
    }

    int tidy_mode = bind->tidy_format && bind->n_samples > 0;

    for (idx_t i = 0; i < local->column_count; i++) {
        idx_t col_id = local->column_ids[i];
        bcf_projected_col_t *col = &local->projected_cols[i];
        col->out_idx = i;
        col->col_id = col_id;
        col->field_idx = -1;
        col->schema_field_idx = -1;
        col->sample_idx = -1;
        col->kind = BCF_OUT_INVALID;

        switch (col_id) {
            case COL_CHROM:  col->kind = BCF_OUT_CHROM; break;
            case COL_POS:    col->kind = BCF_OUT_POS; break;
            case COL_ID:     col->kind = BCF_OUT_ID; break;
            case COL_REF:    col->kind = BCF_OUT_REF; break;
            case COL_ALT:    col->kind = BCF_OUT_ALT; break;
            case COL_QUAL:   col->kind = BCF_OUT_QUAL; break;
            case COL_FILTER: col->kind = BCF_OUT_FILTER; break;
            default: break;
        }
        if (col->kind != BCF_OUT_INVALID) {
            continue;
        }

        if (bind->file_offset_col_idx >= 0 && col_id == (idx_t)bind->file_offset_col_idx) {
            col->kind = BCF_OUT_FILE_OFFSET;
            local->file_offset_projected = 1;
            continue;
        }

        if (bind->raw_record_col_idx >= 0 && col_id == (idx_t)bind->raw_record_col_idx) {
            col->kind = BCF_OUT_RAW_RECORD;
            local->raw_record_projected = 1;
            continue;
        }

        if (bind->vep_schema &&
            col_id >= (idx_t)bind->vep_col_start &&
            col_id < (idx_t)(bind->vep_col_start + bind->n_vep_fields)) {
            int field_idx = (int)(col_id - (idx_t)bind->vep_col_start);
            int schema_field_idx = field_idx;
            const vep_field_t *field = vep_schema_get_field(bind->vep_schema, schema_field_idx);
            if (!field) {
                snprintf(err, err_size, "%s: invalid projected VEP field index", reader_name);
                return 0;
            }
            col->kind = BCF_OUT_VEP;
            col->field_idx = field_idx;
            col->schema_field_idx = schema_field_idx;
            col->is_list = 1;
            col->header_type = field->type;
            col->vep_field = field;
            continue;
        }

        if (col_id >= (idx_t)bind->info_col_start &&
            col_id < (idx_t)(bind->info_col_start + bind->n_info_fields)) {
            int field_idx = (int)(col_id - (idx_t)bind->info_col_start);
            const field_meta_t *field = &bind->info_fields[field_idx];
            col->kind = BCF_OUT_INFO;
            col->field_idx = field_idx;
            col->is_list = field->is_list;
            col->header_type = field->header_type;
            col->field = field;
            continue;
        }

        if (tidy_mode && col_id == (idx_t)bind->sample_id_col_idx) {
            col->kind = BCF_OUT_SAMPLE_ID;
            continue;
        }

        if (col_id >= (idx_t)bind->format_col_start && col_id < (idx_t)bind->total_columns) {
            int format_col_idx = (int)(col_id - (idx_t)bind->format_col_start);
            int field_idx;
            int sample_idx;

            if (bind->n_format_fields <= 0) {
                snprintf(err, err_size, "%s: projected FORMAT column without FORMAT fields", reader_name);
                return 0;
            }

            if (tidy_mode) {
                field_idx = format_col_idx;
                sample_idx = -1;
            } else {
                sample_idx = format_col_idx / bind->n_format_fields;
                field_idx = format_col_idx % bind->n_format_fields;
            }

            if (field_idx < 0 || field_idx >= bind->n_format_fields ||
                (!tidy_mode && (sample_idx < 0 || sample_idx >= bind->n_samples))) {
                snprintf(err, err_size, "%s: invalid projected FORMAT column index", reader_name);
                return 0;
            }

            const field_meta_t *field = &bind->format_fields[field_idx];
            col->kind = bcf_projected_format_kind(field);
            col->field_idx = field_idx;
            col->sample_idx = sample_idx;
            col->is_list = field->is_list;
            col->header_type = field->header_type;
            col->field = field;
            continue;
        }

        snprintf(err, err_size, "%s: invalid projected column index: %llu",
                 reader_name, (unsigned long long)col_id);
        return 0;
    }

    local->site_column_count = 0;
    local->n_format_groups = 0;

    int *format_counts = NULL;
    if (bind->n_format_fields > 0) {
        format_counts = duckhts_alloc_array(bind->n_format_fields, sizeof(*format_counts));
        if (!format_counts) {
            snprintf(err, err_size, "%s: out of memory allocating FORMAT projection counts", reader_name);
            return 0;
        }
    }

    for (idx_t i = 0; i < local->column_count; i++) {
        bcf_projected_col_t *col = &local->projected_cols[i];
        if (bcf_out_kind_is_format(col->kind)) {
            if (col->field_idx >= 0 && col->field_idx < bind->n_format_fields) {
                if (format_counts[col->field_idx] == 0) {
                    local->n_format_groups++;
                }
                format_counts[col->field_idx]++;
            }
        } else {
            local->site_column_count++;
        }
    }

    if (local->site_column_count > 0) {
        local->site_column_indices = duckhts_alloc_array(local->site_column_count, sizeof(*local->site_column_indices));
        if (!local->site_column_indices) {
            snprintf(err, err_size, "%s: out of memory allocating site column descriptors", reader_name);
            if (format_counts) duckdb_free(format_counts);
            return 0;
        }
    }

    int *format_group_for_field = NULL;
    int *format_group_offsets = NULL;
    if (local->n_format_groups > 0) {
        local->format_groups = duckhts_alloc_array(local->n_format_groups, sizeof(*local->format_groups));
        format_group_for_field = duckhts_alloc_array(bind->n_format_fields, sizeof(*format_group_for_field));
        format_group_offsets = duckhts_alloc_array(local->n_format_groups, sizeof(*format_group_offsets));
        if (!local->format_groups || !format_group_for_field || !format_group_offsets) {
            snprintf(err, err_size, "%s: out of memory allocating FORMAT projection groups", reader_name);
            if (format_counts) duckdb_free(format_counts);
            if (format_group_for_field) duckdb_free(format_group_for_field);
            if (format_group_offsets) duckdb_free(format_group_offsets);
            return 0;
        }
        for (int i = 0; i < bind->n_format_fields; i++) {
            format_group_for_field[i] = -1;
        }

        int group_idx = 0;
        for (int field_idx = 0; field_idx < bind->n_format_fields; field_idx++) {
            if (format_counts[field_idx] == 0) {
                continue;
            }
            bcf_format_group_t *group = &local->format_groups[group_idx];
            group->field_idx = field_idx;
            group->kind = bcf_projected_format_kind(&bind->format_fields[field_idx]);
            group->column_count = (idx_t)format_counts[field_idx];
            group->projected_indices = duckhts_alloc_array(group->column_count, sizeof(*group->projected_indices));
            if (!group->projected_indices) {
                snprintf(err, err_size, "%s: out of memory allocating FORMAT projection group", reader_name);
                if (format_counts) duckdb_free(format_counts);
                if (format_group_for_field) duckdb_free(format_group_for_field);
                if (format_group_offsets) duckdb_free(format_group_offsets);
                return 0;
            }
            format_group_for_field[field_idx] = group_idx;
            group_idx++;
        }
    }

    idx_t site_write = 0;
    for (idx_t i = 0; i < local->column_count; i++) {
        bcf_projected_col_t *col = &local->projected_cols[i];
        if (bcf_out_kind_is_format(col->kind)) {
            int group_idx = format_group_for_field ? format_group_for_field[col->field_idx] : -1;
            if (group_idx >= 0) {
                int offset = format_group_offsets[group_idx]++;
                local->format_groups[group_idx].projected_indices[offset] = i;
            }
        } else if (local->site_column_indices) {
            local->site_column_indices[site_write++] = i;
        }
    }

    if (format_counts) duckdb_free(format_counts);
    if (format_group_for_field) duckdb_free(format_group_for_field);
    if (format_group_offsets) duckdb_free(format_group_offsets);
    return 1;
}

static int bcf_try_get_index_row_count(const hts_idx_t *idx, uint64_t row_multiplier, uint64_t *out_total) {
    if (!idx || !out_total || row_multiplier == 0) {
        return 0;
    }

    int nseq = hts_idx_nseq(idx);
    uint64_t total = hts_idx_get_n_no_coor(idx);
    for (int tid = 0; tid < nseq; tid++) {
        uint64_t mapped = 0, unmapped = 0;
        if (hts_idx_get_stat(idx, tid, &mapped, &unmapped) != 0) {
            return 0;
        }
        total += mapped + unmapped;
    }

    *out_total = total * row_multiplier;
    return 1;
}

static inline void set_validity_bit(uint64_t* validity, idx_t row, int is_valid);

// =============================================================================
// DuckDB Type Creation Helpers
// =============================================================================

static duckdb_logical_type create_vep_field_type(vep_field_type_t vep_type, int is_list) {
    duckdb_logical_type element_type;

    switch (vep_type) {
        case VEP_TYPE_INTEGER:
            element_type = duckdb_create_logical_type(DUCKDB_TYPE_INTEGER);
            break;
        case VEP_TYPE_FLOAT:
            element_type = duckdb_create_logical_type(DUCKDB_TYPE_FLOAT);
            break;
        case VEP_TYPE_FLAG:
            element_type = duckdb_create_logical_type(DUCKDB_TYPE_BOOLEAN);
            break;
        case VEP_TYPE_STRING:
        default:
            element_type = duckdb_create_logical_type(DUCKDB_TYPE_VARCHAR);
            break;
    }

    if (is_list) {
        duckdb_logical_type list_type = duckdb_create_list_type(element_type);
        duckdb_destroy_logical_type(&element_type);
        return list_type;
    }

    return element_type;
}

// =============================================================================
// Schema Building - Bind Function
// =============================================================================

/* Declare a result column named by `fmt` and consume `type`. A name that collides
 * with an earlier column ignoring case is an error, or gets a __N suffix under
 * duplicate_names := 'suffix'. Returns 0, or -1 with the bind error set. */
static int bcf_add_column(duckdb_bind_info info, duckhts_column_names *columns,
                          duckdb_logical_type type, const char *fmt, ...) DUCKHTS_PRINTF(4, 5);

static int bcf_add_column(duckdb_bind_info info, duckhts_column_names *columns,
                          duckdb_logical_type type, const char *fmt, ...) {
    kstring_t name = KS_INITIALIZE;
    const char *claimed = NULL;
    char detail[512];
    va_list args;
    va_start(args, fmt);
    int written = kvsprintf(&name, fmt, args);
    va_end(args);
    int rc = written < 0 ? -2 : duckhts_column_names_claim(columns, name.s, &claimed, detail, sizeof(detail));
    if (rc == 0) {
        duckdb_bind_add_result_column(info, claimed, type);
    } else if (rc == -1) {
        duckhts_bind_errorf(info, "read_bcf: %s; set duplicate_names := 'suffix' to rename the later column",
                            detail);
    } else {
        duckdb_bind_set_error(info, "read_bcf: out of memory declaring columns");
    }
    duckdb_destroy_logical_type(&type);
    ks_free(&name);
    return rc == 0 ? 0 : -1;
}

static void bcf_read_bind(duckdb_bind_info info) {
    const char *reader_name = "read_bcf";
    duckhts_column_names columns;
    duckhts_column_names_init(&columns, 0);

    // Get the file path parameter
    duckdb_value path_val = duckdb_bind_get_parameter(info, 0);
    char* file_path = duckdb_get_varchar(path_val);
    duckdb_destroy_value(&path_val);

    if (!file_path || strlen(file_path) == 0) {
        char err[96];
        snprintf(err, sizeof(err), "%s requires a file path", reader_name);
        duckdb_bind_set_error(info, err);
        if (file_path) duckdb_free(file_path);
        return;
    }

    static const char *const duplicate_choices[] = {"error", "suffix", NULL};
    char *region = NULL;
    char *index_path = NULL;
    char *scan_mode = NULL;
    char *decode_policy = NULL;
    char *additional_csq_column_types = NULL;
    int read_ok = duckhts_bind_varchar(info, "region", &region) &&
                  duckhts_bind_varchar(info, "index_path", &index_path) &&
                  duckhts_bind_varchar(info, "scan_mode", &scan_mode) &&
                  duckhts_bind_varchar(info, "decode_error_policy", &decode_policy) &&
                  duckhts_bind_varchar(info, "additional_csq_column_types", &additional_csq_column_types);
    int tidy_format = duckhts_bind_bool(info, "tidy_format", false);
    int include_file_offset = duckhts_bind_bool(info, "include_file_offset", false);
    int include_raw_record = duckhts_bind_bool(info, "include_raw_record", false);
    int duplicate_names = duckhts_bind_choice(info, "duplicate_names", duplicate_choices, 0);
    int64_t requested_threads = duckhts_bind_int64(info, "decompression_threads", 0);
    int scan_sequential = 0;
    duckhts_bcf_decode_policy_t decode_error_policy = DUCKHTS_BCF_DECODE_NULL;
    char param_err[256] = "";

    if (!read_ok || duplicate_names == -2) {
        snprintf(param_err, sizeof(param_err), "%s: out of memory reading parameters", reader_name);
    } else if (scan_mode && !duckhts_bcf_parse_scan_mode(scan_mode, &scan_sequential)) {
        snprintf(param_err, sizeof(param_err), "%s: scan_mode must be 'auto' or 'sequential'", reader_name);
    } else if (scan_sequential && region && region[0] != '\0') {
        snprintf(param_err, sizeof(param_err), "%s: scan_mode := 'sequential' is incompatible with region queries", reader_name);
    } else if (decode_policy && !duckhts_bcf_parse_decode_policy(decode_policy, &decode_error_policy)) {
        snprintf(param_err, sizeof(param_err), "%s: decode_error_policy must be 'null', 'warn', or 'error'", reader_name);
    } else if (duplicate_names < 0) {
        snprintf(param_err, sizeof(param_err), "%s: duplicate_names must be 'error' or 'suffix'", reader_name);
    } else if (additional_csq_column_types &&
               !vep_validate_column_type_rules(additional_csq_column_types, param_err, sizeof(param_err))) {
        /* the validator wrote param_err */
    } else if (requested_threads < 0 || requested_threads > INT_MAX) {
        snprintf(param_err, sizeof(param_err), "%s: decompression_threads must be between 0 and INT_MAX", reader_name);
    }
    if (scan_mode) duckdb_free(scan_mode);
    if (decode_policy) duckdb_free(decode_policy);
    if (param_err[0]) {
        duckdb_bind_set_error(info, param_err);
        duckdb_free(file_path);
        if (index_path) duckdb_free(index_path);
        if (region) duckdb_free(region);
        if (additional_csq_column_types) duckdb_free(additional_csq_column_types);
        return;
    }
    columns.suffix_duplicates = duplicate_names == 1;
    int decompression_threads = (int)requested_threads;

    duckhts_file_access_t *access = NULL;
    if (!duckhts_file_access_bind(info, reader_name, &access)) {
        duckdb_free(file_path);
        if (index_path) duckdb_free(index_path);
        if (region) duckdb_free(region);
        if (additional_csq_column_types) duckdb_free(additional_csq_column_types);
        return;
    }
    duckhts_bcf_scan_t metadata = {0};
    char open_error[512];
    if (!duckhts_bcf_scan_open(&metadata, access, file_path, NULL, 0,
                               DUCKHTS_HTS_IO_PROFILE_METADATA, reader_name,
                               open_error, sizeof(open_error))) {
        duckdb_bind_set_error(info, open_error);
        duckhts_file_access_destroy(access);
        duckdb_free(file_path);
        if (index_path) duckdb_free(index_path);
        if (region) duckdb_free(region);
        if (additional_csq_column_types) duckdb_free(additional_csq_column_types);
        return;
    }
    htsFile *fp = metadata.fp;
    bcf_hdr_t *hdr = metadata.hdr;

    duckdb_logical_type varchar_type = NULL, bigint_type = NULL;
    duckdb_logical_type double_type = NULL, varchar_list_type = NULL;
    bcf_bind_data_t* bind = duckhts_alloc_array(1, sizeof(*bind));
    if (!bind) goto bind_oom;
    bind->file_path = file_path;
    bind->access = access;
    bind->index_path = index_path;
    bind->region = region;
    bind->additional_csq_column_types = additional_csq_column_types;
    bind->decompression_threads = decompression_threads;
    bind->scan_sequential = scan_sequential;
    bind->decode_error_policy = decode_error_policy;
    char region_error[256];
    if (!duckhts_region_list_parse(region, &bind->regions, &bind->n_regions,
                                   region_error, sizeof(region_error))) {
        duckdb_bind_set_error(info, region_error);
        goto bind_error;
    }
    char regions_error[256];
    if (!duckhts_regions_bind(info, &bind->plan, &bind->typed_regions,
                              regions_error, sizeof(regions_error))) {
        char detail[300];
        snprintf(detail, sizeof(detail), "%s: %s", reader_name, regions_error);
        duckdb_bind_set_error(info, detail);
        goto bind_error;
    }
    if (bind->typed_regions && region) {
        char detail[128];
        snprintf(detail, sizeof(detail), "%s: region and regions are mutually exclusive", reader_name);
        duckdb_bind_set_error(info, detail);
        goto bind_error;
    }
    bind->has_selector = bind->n_regions > 0 || bind->typed_regions;
    if (bind->typed_regions && bind->scan_sequential) {
        char detail[160];
        snprintf(detail, sizeof(detail),
                 "%s: scan_mode := 'sequential' is incompatible with regions queries", reader_name);
        duckdb_bind_set_error(info, detail);
        goto bind_error;
    }
    duckdb_value samples_val = duckdb_bind_get_named_parameter(info, "samples");
    char *sample_selector = NULL;
    if (samples_val && !duckdb_is_null_value(samples_val)) {
        sample_selector = duckdb_get_varchar(samples_val);
        if (!sample_selector) {
            duckdb_destroy_value(&samples_val);
            goto bind_oom;
        }
    }
    if (samples_val) duckdb_destroy_value(&samples_val);
    int samples_ok = duckhts_bcf_samples_build(&bind->selected_samples, hdr, sample_selector,
                                               open_error, sizeof(open_error));
    duckdb_free(sample_selector);
    if (!samples_ok || !duckhts_bcf_samples_apply(&bind->selected_samples, hdr,
                                                 open_error, sizeof(open_error))) {
        duckdb_bind_set_error(info, open_error);
        goto bind_error;
    }
    bind->n_samples = bind->selected_samples.count;
    bind->sample_names = bind->selected_samples.names;
    bind->tidy_format = tidy_format;
    bind->sample_id_col_idx = -1;  // Will be set if tidy_format=true
    bind->file_offset_col_idx = -1;  // Will be set if include_file_offset=true
    bind->raw_record_col_idx = -1;   // Will be set if include_raw_record=true
    bind->hdr_fingerprint = duckhts_bcf_hdr_fingerprint(hdr);
    bind->n_vep_fields = 0;
    bind->vep_col_start = COL_CORE_COUNT;
    bind->info_col_start = COL_CORE_COUNT;
    bind->format_col_start = COL_CORE_COUNT;
    bind->vep_schema = NULL;
    bind->vep_transcript_mode = VEP_TRANSCRIPT_FIRST;

    // Copy sample names
    // Create logical types for schema
    varchar_type = duckdb_create_logical_type(DUCKDB_TYPE_VARCHAR);
    bigint_type = duckdb_create_logical_type(DUCKDB_TYPE_BIGINT);
    double_type = duckdb_create_logical_type(DUCKDB_TYPE_DOUBLE);
    varchar_list_type = duckdb_create_list_type(varchar_type);

    int col_idx = 0;

    // -------------------------------------------------------------------------
    // Core VCF columns (matching nanoarrow schema)
    // -------------------------------------------------------------------------

    // CHROM - VARCHAR (not null)
    duckdb_bind_add_result_column(info, "CHROM", varchar_type);
    col_idx++;

    // POS - BIGINT (1-based position)
    duckdb_bind_add_result_column(info, "POS", bigint_type);
    col_idx++;

    // ID - VARCHAR (nullable)
    duckdb_bind_add_result_column(info, "ID", varchar_type);
    col_idx++;

    // REF - VARCHAR
    duckdb_bind_add_result_column(info, "REF", varchar_type);
    col_idx++;

    // ALT - LIST(VARCHAR) - list of alternate alleles
    duckdb_bind_add_result_column(info, "ALT", varchar_list_type);
    col_idx++;

    // QUAL - DOUBLE (nullable, matching nanoarrow FLOAT64)
    duckdb_bind_add_result_column(info, "QUAL", double_type);
    col_idx++;

    // FILTER - LIST(VARCHAR) - list of filter names
    duckdb_bind_add_result_column(info, "FILTER", varchar_list_type);
    col_idx++;

    // FILE_OFFSET - UBIGINT, only when requested
    if (include_file_offset) {
        duckdb_logical_type ubigint_type = duckdb_create_logical_type(DUCKDB_TYPE_UBIGINT);
        duckdb_bind_add_result_column(info, "FILE_OFFSET", ubigint_type);
        duckdb_destroy_logical_type(&ubigint_type);
        bind->file_offset_col_idx = col_idx;
        col_idx++;
    }

    // RAW_RECORD - BLOB, only when requested
    if (include_raw_record) {
        duckdb_logical_type blob_type = duckdb_create_logical_type(DUCKDB_TYPE_BLOB);
        duckdb_bind_add_result_column(info, "RAW_RECORD", blob_type);
        duckdb_destroy_logical_type(&blob_type);
        bind->raw_record_col_idx = col_idx;
        col_idx++;
    }

    // -------------------------------------------------------------------------
    // VEP/CSQ/BCSQ/ANN fields (auto-detected)
    // -------------------------------------------------------------------------
    errno = 0;
    bind->vep_schema = vep_schema_parse(hdr, NULL, bind->additional_csq_column_types);
    if (!bind->vep_schema && errno == E2BIG) {
        char error[128];
        snprintf(error, sizeof(error), "read_bcf: header exceeds the supported annotation field count (%d)",
                 VEP_MAX_FIELDS);
        duckdb_bind_set_error(info, error);
        goto bind_error;
    }
    if (bind->vep_schema) {
        bind->n_vep_fields = bind->vep_schema->n_fields;
        if (bind->n_vep_fields > INT_MAX - col_idx) goto bind_too_many_columns;
        bind->vep_col_start = col_idx;
        for (int v = 0; v < bind->vep_schema->n_fields; v++) {
            const vep_field_t* field = vep_schema_get_field(bind->vep_schema, v);
            if (!field) {
                continue;
            }

            // Expose all transcripts as list columns for full preservation
            if (bcf_add_column(info, &columns, create_vep_field_type(field->type, 1),
                               "VEP_%s", field->name) != 0) goto bind_error;
            col_idx++;
        }

        bind->vep_transcript_mode = VEP_TRANSCRIPT_ALL;
    }
    // -------------------------------------------------------------------------
    // INFO fields (with type validation)
    // -------------------------------------------------------------------------
    bind->info_col_start = col_idx;

    // Count INFO fields
    bind->n_info_fields = 0;
    for (int i = 0; i < hdr->n[BCF_DT_ID]; i++) {
        if (hdr->id[BCF_DT_ID][i].val &&
            hdr->id[BCF_DT_ID][i].val->hrec[BCF_HL_INFO]) {
            bind->n_info_fields++;
        }
    }

    if (bind->n_info_fields > INT_MAX - col_idx) goto bind_too_many_columns;
    if (bind->n_info_fields > 0) {
        bind->info_fields = duckhts_alloc_array(bind->n_info_fields, sizeof(*bind->info_fields));
        if (!bind->info_fields) goto bind_oom;

        int info_idx = 0;
        for (int i = 0; i < hdr->n[BCF_DT_ID] && info_idx < bind->n_info_fields; i++) {
            if (hdr->id[BCF_DT_ID][i].val &&
                hdr->id[BCF_DT_ID][i].val->hrec[BCF_HL_INFO]) {
                const char* field_name = hdr->id[BCF_DT_ID][i].key;
                int header_type = bcf_hdr_id2type(hdr, BCF_HL_INFO, i);
                int header_vl_type = bcf_hdr_id2length(hdr, BCF_HL_INFO, i);
                int header_count = bcf_hdr_id2number(hdr, BCF_HL_INFO, i);

                field_meta_t* field = &bind->info_fields[info_idx];
                field->name = duckhts_copy_string(field_name);
                if (!field->name) goto bind_oom;
                field->header_id = i;
                field->header_type = header_type;
                field->is_list = header_vl_type != BCF_VL_FIXED || header_count > 1;

                if (bcf_add_column(info, &columns, duckhts_bcf_field_type(header_type, field->is_list),
                                   "INFO_%s", field_name) != 0) goto bind_error;
                col_idx++;
                info_idx++;
            }
        }
    }

    // -------------------------------------------------------------------------
    // FORMAT fields per sample (with type validation)
    // -------------------------------------------------------------------------

    bind->format_col_start = col_idx;

    if (bind->n_samples > 0) {
        // Count FORMAT fields
        bind->n_format_fields = 0;
        int header_format_count = 0;
        for (int i = 0; i < hdr->n[BCF_DT_ID]; i++) {
            if (hdr->id[BCF_DT_ID][i].val &&
                hdr->id[BCF_DT_ID][i].val->hrec[BCF_HL_FMT]) {
                header_format_count++;
                bind->n_format_fields++;
            }
        }
        if (bind->n_format_fields == 0 && header_format_count == 0) {
            bind->n_format_fields = 1;
        }
        uint64_t format_columns = bind->tidy_format
            ? (uint64_t)bind->n_format_fields + 1
            : (uint64_t)bind->n_format_fields * (uint64_t)bind->n_samples;
        if (format_columns > (uint64_t)(INT_MAX - col_idx)) goto bind_too_many_columns;

        if (bind->n_format_fields == 1 && header_format_count == 0) {
            // Add GT as default for old header-light fixtures.
            bind->format_fields = duckhts_alloc_array(1, sizeof(*bind->format_fields));
            if (!bind->format_fields) goto bind_oom;
            bind->format_fields[0].name = duckhts_copy_string("GT");
            if (!bind->format_fields[0].name) goto bind_oom;
            bind->format_fields[0].header_type = BCF_HT_STR;
            bind->format_fields[0].is_list = 0;
        }
        if (!bind->format_fields && bind->n_format_fields > 0) {
            bind->format_fields = duckhts_alloc_array(bind->n_format_fields, sizeof(*bind->format_fields));
            if (!bind->format_fields) goto bind_oom;

            int fmt_idx = 0;
            for (int i = 0; i < hdr->n[BCF_DT_ID] && fmt_idx < bind->n_format_fields; i++) {
                if (hdr->id[BCF_DT_ID][i].val &&
                    hdr->id[BCF_DT_ID][i].val->hrec[BCF_HL_FMT]) {
                    const char* field_name = hdr->id[BCF_DT_ID][i].key;
                    int header_type = bcf_hdr_id2type(hdr, BCF_HL_FMT, i);
                    int header_vl_type = bcf_hdr_id2length(hdr, BCF_HL_FMT, i);
                    int header_count = bcf_hdr_id2number(hdr, BCF_HL_FMT, i);

                    field_meta_t* field = &bind->format_fields[fmt_idx];
                    field->name = duckhts_copy_string(field_name);
                    if (!field->name) goto bind_oom;
                    field->header_id = i;
                    field->header_type = header_type;
                    field->is_list = header_vl_type != BCF_VL_FIXED || header_count > 1;

                    fmt_idx++;
                }
            }
        }

        // Add FORMAT columns for each sample (or single set for tidy format)
        if (bind->tidy_format) {
            // Tidy format: Add SAMPLE_ID column, then FORMAT_<field> (no sample suffix)
            bind->sample_id_col_idx = col_idx;
            duckdb_bind_add_result_column(info, "SAMPLE_ID", varchar_type);
            col_idx++;

            // Update format_col_start to be after SAMPLE_ID
            bind->format_col_start = col_idx;

            // Add FORMAT columns once (no sample suffix)
            for (int f = 0; f < bind->n_format_fields; f++) {
                field_meta_t* field = &bind->format_fields[f];
                if (bcf_add_column(info, &columns, duckhts_bcf_field_type(field->header_type, field->is_list),
                                   "FORMAT_%s", field->name) != 0) goto bind_error;
                col_idx++;
            }
        } else {
            // Wide format: Add FORMAT columns for each sample
            for (int s = 0; s < bind->n_samples; s++) {
                for (int f = 0; f < bind->n_format_fields; f++) {
                    field_meta_t* field = &bind->format_fields[f];
                    if (bcf_add_column(info, &columns, duckhts_bcf_field_type(field->header_type, field->is_list),
                                       "FORMAT_%s_%s", field->name, bind->sample_names[s]) != 0) goto bind_error;
                    col_idx++;
                }
            }
        }
    }

    bind->total_columns = col_idx;

    // -------------------------------------------------------------------------
    // Check for index and extract contig names for parallel scanning
    // -------------------------------------------------------------------------

    bind->n_contigs = 0;
    bind->contig_names = NULL;

    // Pin the parsed index for this plan, including explicit region queries.
    // Workers never resolve a potentially replaced index for their scan.
    if (!bind->scan_sequential) {
        // Try to load index using *_load3 with minimal flags to avoid network timeouts
        // Only use HTS_IDX_SAVE_REMOTE for actual remote protocols
        int is_remote = (strncmp(file_path, "http://", 7) == 0 ||
                         strncmp(file_path, "https://", 8) == 0 ||
                         strncmp(file_path, "ftp://", 6) == 0 ||
                         strncmp(file_path, "s3://", 5) == 0 ||
                         strncmp(file_path, "gs://", 5) == 0);

        enum htsExactFormat fmt = hts_get_format(fp)->format;
        int flags = HTS_IDX_SILENT_FAIL;
        if (is_remote) {
            flags |= HTS_IDX_SAVE_REMOTE;
        }

        int loaded = duckhts_bcf_index_load(&bind->index, bind->access, fmt, file_path, index_path, flags);
        if (loaded < 0) goto bind_oom;
        if (!loaded && bind->has_selector) {
            char err[512];
            if (bind->typed_regions) {
                snprintf(err, sizeof(err),
                         "%s: regions query requires an index file (.tbi or .csi)", reader_name);
            } else {
                snprintf(err, sizeof(err),
                         "%s: region query requires an index file (.tbi or .csi). Region: %s",
                         reader_name, bind->region);
            }
            duckdb_bind_set_error(info, err);
            goto bind_error;
        }
        if (loaded && !bind->has_selector) {
            const hts_idx_t *idx = bind->index.bcf ? bind->index.bcf : bind->index.tabix->idx;
            int tidy_rows = bind->tidy_format && bind->n_samples > 0;
            uint64_t row_multiplier = tidy_rows ? (uint64_t)bind->n_samples : 1;
            bind->index_row_count_valid = bcf_try_get_index_row_count(idx,
                                                                      row_multiplier,
                                                                      &bind->index_row_count);
            /* Without an estimate the planner takes this scan for a small one
             * and may build a hash join on its rows (samples times records in
             * tidy format) instead of on the relation it is joined to. */
            if (bind->index_row_count_valid) {
                duckdb_bind_set_cardinality(info, (idx_t)bind->index_row_count, false);
            }
            if (!bcf_bind_contig_names(bind, hdr, bind->index.tabix)) goto bind_oom;
        }
    }

    goto bind_cleanup;

bind_too_many_columns:
    duckdb_bind_set_error(info, "read_bcf: header exceeds the supported column count");
    goto bind_error;
bind_oom:
    duckdb_bind_set_error(info, "read_bcf: out of memory allocating bind schema");
bind_error:
    if (bind) {
        destroy_bind_data(bind);
        bind = NULL;
    } else {
        duckhts_file_access_destroy(access);
        duckdb_free(file_path);
        if (index_path) duckdb_free(index_path);
        if (region) duckdb_free(region);
        if (additional_csq_column_types) duckdb_free(additional_csq_column_types);
    }
bind_cleanup:
    duckhts_column_names_destroy(&columns);
    duckdb_destroy_logical_type(&varchar_type);
    duckdb_destroy_logical_type(&bigint_type);
    duckdb_destroy_logical_type(&double_type);
    duckdb_destroy_logical_type(&varchar_list_type);

    duckhts_bcf_scan_close(&metadata);

    if (bind) duckdb_bind_set_bind_data(info, bind, destroy_bind_data);
}

// =============================================================================
// Global Init Function - Set up parallel scanning
// =============================================================================

static void bcf_read_global_init(duckdb_init_info info) {
    bcf_bind_data_t* bind = (bcf_bind_data_t*)duckdb_init_get_bind_data(info);
    idx_t column_count = duckdb_init_get_column_count(info);

    bcf_global_init_data_t* global = duckhts_alloc_array(1, sizeof(*global));
    if (!global) {
        duckdb_init_set_error(info, "read_bcf: out of memory allocating global state");
        return;
    }

    global->current_contig = 0;
    global->has_region = bind->has_selector;

    // Enable parallel scan if:
    // 1. Index exists
    // 2. Multiple contigs available
    // 3. No user-specified region (region queries are already filtered)
    if (column_count == 0 && !bind->scan_sequential && bind->index_row_count_valid && !global->has_region) {
        global->n_contigs = 0;
        global->contig_names = NULL;
        duckdb_init_set_max_threads(info, 1);
    } else if (!bind->scan_sequential && bind->n_contigs > 1 && !global->has_region) {
        global->n_contigs = bind->n_contigs;
        global->contig_names = bind->contig_names;  // Reference only

        // Cap threads at number of contigs or reasonable max
        idx_t max_threads = bind->n_contigs;
        if (max_threads > 16) max_threads = 16;
        duckdb_init_set_max_threads(info, max_threads);
    } else {
        // Single-threaded scan (single contig or no index)
        global->n_contigs = 0;
        global->contig_names = NULL;
        duckdb_init_set_max_threads(info, 1);
    }

    duckdb_init_set_init_data(info, global, destroy_global_init_data);
}

// =============================================================================
// Local Init Function - Per-thread scanning state
// =============================================================================

static void bcf_read_local_init(duckdb_init_info info) {
    bcf_bind_data_t* bind = (bcf_bind_data_t*)duckdb_init_get_bind_data(info);
    const char *reader_name = "read_bcf";

    bcf_init_data_t* local = duckhts_alloc_array(1, sizeof(*local));
    if (!local) {
        duckdb_init_set_error(info, "read_bcf: out of memory allocating worker state");
        return;
    }

    local->column_count = duckdb_init_get_column_count(info);
    if (local->column_count > 0) {
        local->column_ids = duckhts_alloc_array(local->column_count, sizeof(*local->column_ids));
        if (!local->column_ids) {
            duckdb_init_set_error(info, "read_bcf: out of memory allocating projected columns");
            destroy_init_data(local);
            return;
        }
        for (idx_t i = 0; i < local->column_count; i++) {
            local->column_ids[i] = duckdb_init_get_column_index(info, i);
        }
        local->unpack_mask = bcf_projection_unpack_mask(bind, local->column_ids, local->column_count);
        local->need_vep = bcf_projection_needs_vep(bind, local->column_ids, local->column_count);
        char projection_err[256];
        if (!bcf_projected_columns_init(local, bind, projection_err, sizeof(projection_err))) {
            duckdb_init_set_error(info, projection_err);
            destroy_init_data(local);
            return;
        }
    }

    if (local->column_count == 0 && !bind->scan_sequential && !bind->has_selector && bind->index_row_count_valid) {
        local->count_only = 1;
        local->count_remaining = bind->index_row_count;
        local->done = (local->count_remaining == 0);
        duckdb_init_set_init_data(info, local, destroy_init_data);
        return;
    }

    if (!bcf_decode_cache_init(local, bind)) {
        char err[128];
        snprintf(err, sizeof(err), "%s: out of memory allocating decode cache", reader_name);
        duckdb_init_set_error(info, err);
        destroy_init_data(local);
        return;
    }

    // Check if we're in parallel mode based on bind data
    int is_parallel = (!bind->scan_sequential && bind->n_contigs > 1 && !bind->has_selector);

    // Initialize parallel scan state
    local->is_parallel = is_parallel;
    local->needs_next_contig = is_parallel;  // Start by requesting first contig

    char open_error[512];
    if (!duckhts_bcf_scan_open(&local->scan, bind->access, bind->file_path, &bind->index,
                               bind->decompression_threads,
                               is_parallel || bind->has_selector
                                   ? DUCKHTS_HTS_IO_PROFILE_INDEXED_REGION
                                   : DUCKHTS_HTS_IO_PROFILE_STREAMING,
                               reader_name, open_error, sizeof(open_error))) {
        duckdb_init_set_error(info, open_error);
        destroy_init_data(local);
        return;
    }

    if (!duckhts_bcf_samples_apply(&bind->selected_samples, local->scan.hdr,
                                   open_error, sizeof(open_error))) {
        duckdb_init_set_error(info, open_error);
        destroy_init_data(local);
        return;
    }

    if (local->raw_record_projected &&
        duckhts_bcf_hdr_fingerprint(local->scan.hdr) != bind->hdr_fingerprint) {
        duckdb_init_set_error(info, "read_bcf: header dictionary changed since bind");
        destroy_init_data(local);
        return;
    }

    /* Only BGZF compression gives virtual positions that every scan path of
     * one file shares. is_bgzf selects the fp union member; a BCF stream
     * without BGZF blocks and a plain gzip VCF also use it, so the compression
     * is checked too. */
    local->file_offset_bgzf = local->scan.fp->is_bgzf &&
                              hts_get_format(local->scan.fp)->compression == bgzf;

    // Allocate record
    local->rec = bcf_init();
    if (!local->rec) {
        char err[128];
        snprintf(err, sizeof(err), "%s: failed to allocate BCF/VCF record", reader_name);
        duckdb_init_set_error(info, err);
        destroy_init_data(local);
        return;
    }

    /* VCF parsing precedes bcf_unpack: limit both stages to projected fields.
     * Zero means parse everything to HTSlib, so count/POS-only scans use STR.
     * SAMPLE_ID and tidy row counts come from the selected header samples. */
    local->rec->max_unpack = local->unpack_mask ? local->unpack_mask : BCF_UN_STR;

    // Set up region query if user specified a region (non-parallel case)
    if (!is_parallel && bind->has_selector) {
        char region_error[256];
        int selected = bind->typed_regions
            ? duckhts_bcf_scan_intervals(&local->scan, &bind->plan, region_error, sizeof(region_error))
            : duckhts_bcf_scan_regions(&local->scan, bind->regions, bind->n_regions,
                                       region_error, sizeof(region_error));
        if (!selected) {
            duckdb_init_set_error(info, region_error);
            destroy_init_data(local);
            return;
        }

        if (!local->scan.itr) {
            local->done = 1;
            duckdb_init_set_init_data(info, local, destroy_init_data);
            return;
        }
    }

    local->done = 0;

    // Store as local init data
    duckdb_init_set_init_data(info, local, destroy_init_data);
}

// =============================================================================
// Helper: Set validity bit
// =============================================================================

static inline void set_validity_bit(uint64_t* validity, idx_t row, int is_valid) {
    if (!validity) return;
    idx_t entry_idx = row / 64;
    idx_t bit_idx = row % 64;
    if (is_valid) {
        validity[entry_idx] |= ((uint64_t)1 << bit_idx);
    } else {
        validity[entry_idx] &= ~((uint64_t)1 << bit_idx);
    }
}

// Single-pass comma-separated string list processing


// =============================================================================
// Helper: Claim next contig for parallel scanning
// Returns 1 for a claimed contig, 0 when exhausted, -1 on iterator failure.
// =============================================================================

static int claim_next_contig(bcf_init_data_t *init, bcf_global_init_data_t *global,
                              char *error, size_t error_size) {
    if (!init->is_parallel || !global || global->n_contigs == 0) return 0;
    int next = __sync_fetch_and_add(&global->current_contig, 1);
    if (next >= global->n_contigs) return 0;
    if (!duckhts_bcf_scan_contig(&init->scan, global->contig_names[next], error, error_size)) {
        return -1;
    }
    init->needs_next_contig = 0;
    return 1;
}

static int bcf_fill_gt_string(duckdb_vector vec, idx_t row_count,
                               bcf_init_data_t *init, int sample_idx) {
    bcf_fmt_t *gt = bcf_get_fmt(init->scan.hdr, init->rec, "GT");
    if (!gt) {
        duckhts_bcf_field_null(vec, row_count, 0);
        return 1;
    }
    /* HTSlib's formatter recognizes GT's zero encoding but not BCF integer
     * missing sentinels. Normalize only this worker-owned sample's GT values
     * before formatting, preserving vector-end padding and phase bits. */
    int width;
    int32_t missing, vector_end;
    switch (gt->type) {
        case BCF_BT_INT8:
            width = 1;
            missing = bcf_int8_missing;
            vector_end = bcf_int8_vector_end;
            break;
        case BCF_BT_INT16:
            width = 2;
            missing = bcf_int16_missing;
            vector_end = bcf_int16_vector_end;
            break;
        case BCF_BT_INT32:
            width = 4;
            missing = bcf_int32_missing;
            vector_end = bcf_int32_vector_end;
            break;
        case BCF_BT_NULL:
            width = 0;
            missing = vector_end = 0;
            break;
        default:
            return -1;
    }
    uint8_t *value = width ? gt->p + (size_t)sample_idx * gt->size : NULL;
    for (int i = 0; width && i < gt->n; i++, value += width) {
        int32_t allele = width == 1 ? le_to_i8(value) : width == 2 ? le_to_i16(value) : le_to_i32(value);
        if (allele == vector_end) break;
        if (allele == missing) memset(value, 0, (size_t)width);
    }
    init->gt_kstr.l = 0;
    /* HTSlib owns the GT text convention, including VCF 4.4's leading phase
     * marker. A failed formatter must never publish a partial genotype. */
    if (bcf_format_gt_v2(init->scan.hdr, gt, sample_idx, &init->gt_kstr) < 0) return -1;
    duckdb_vector_assign_string_element_len(vec, row_count, init->gt_kstr.s, init->gt_kstr.l);
    return 1;
}

static int bcf_fill_format_projected_col(bcf_init_data_t *init,
                                          const bcf_bind_data_t *bind,
                                          const bcf_projected_col_t *column,
                                          duckdb_vector vector, idx_t row, int current_sample,
                                          char *error, size_t error_size) {
    int sample = bind->tidy_format && bind->n_samples > 0 ? current_sample : column->sample_idx;
    if (sample < 0 || sample >= bind->n_samples || column->field_idx < 0 ||
        column->field_idx >= init->cache_n_format_fields) {
        snprintf(error, error_size, "read_bcf: invalid projected FORMAT sample or field index");
        return -1;
    }
    const duckhts_bcf_format_t *values = &init->formats[column->field_idx];
    if (values->count == 0) {
        duckhts_bcf_field_null(vector, row, column->is_list);
        return 1;
    }
    if (column->kind == BCF_OUT_FORMAT_GT) {
        int ret = bcf_fill_gt_string(vector, row, init, sample);
        if (ret < 0) snprintf(error, error_size, "read_bcf: out of memory formatting FORMAT/GT");
        return ret;
    }
    return duckhts_bcf_format_write(vector, row, values, column->header_type,
                                     column->is_list, sample);
}

// =============================================================================
// Main Scan Function
// =============================================================================

static void bcf_read_function(duckdb_function_info info, duckdb_data_chunk output) {
    bcf_bind_data_t* bind = (bcf_bind_data_t*)duckdb_function_get_bind_data(info);
    bcf_global_init_data_t* global = (bcf_global_init_data_t*)duckdb_function_get_init_data(info);

    // Try to get local init data first (for parallel scans)
    bcf_init_data_t* init = (bcf_init_data_t*)duckdb_function_get_local_init_data(info);
    if (!init) {
        // Fall back to regular init data (shouldn't happen with our setup)
        init = (bcf_init_data_t*)duckdb_function_get_init_data(info);
    }

    if (!init || init->done) {
        duckdb_data_chunk_set_size(output, 0);
        return;
    }

    if (init->count_only) {
        idx_t row_count = (init->count_remaining > (uint64_t)duckdb_vector_size())
            ? duckdb_vector_size()
            : (idx_t)init->count_remaining;
        init->count_remaining -= row_count;
        if (init->count_remaining == 0) {
            init->done = 1;
        }
        duckdb_data_chunk_set_size(output, row_count);
        return;
    }

    // For parallel scans, claim first/next contig if needed
    if (init->needs_next_contig) {
        char error[256];
        int claimed = claim_next_contig(init, global, error, sizeof(error));
        if (claimed <= 0) {
            if (claimed < 0) duckdb_function_set_error(info, error);
            // No more contigs to process
            init->done = 1;
            duckdb_data_chunk_set_size(output, 0);
            return;
        }
    }

    idx_t vector_size = duckdb_vector_size();
    idx_t row_count = 0;

    // Cache vector pointers to reduce repeated calls
    duckdb_vector* vectors = NULL;
    if (init->column_count > 0) {
        if (init->column_count <= SIZE_MAX / sizeof(*vectors)) {
            vectors = duckdb_malloc((size_t)init->column_count * sizeof(*vectors));
        }
        if (!vectors) {
            duckdb_function_set_error(info, "read_bcf: out of memory allocating output vector pointers");
            duckdb_data_chunk_set_size(output, 0);
            return;
        }
        for (idx_t i = 0; i < init->column_count; i++) {
            vectors[i] = duckdb_data_chunk_get_vector(output, i);
        }
    }

    // Tidy format variables
    int tidy_mode = bind->tidy_format && bind->n_samples > 0;
    int current_sample = 0;  // Which sample we're emitting (only used in tidy mode)

    // Borrow the worker cache; only the record transition resets loaded state.
    int *info_loaded = init->info_loaded;
    int *info_ret = init->info_ret;
    int *info_n_values = init->info_n_values;
    int *info_flag = init->info_flag;
    int32_t **info_i32 = init->info_i32;
    float **info_f32 = init->info_f32;
    char **info_str = init->info_str;

    int scan_error = 0;
    char scan_err[512] = {0};

    // Read records
    while (row_count < vector_size) {
        // In tidy mode, only read a new record when we've emitted all samples
        int need_read = 1;
        if (tidy_mode && init->tidy_record_valid) {
            // We have a buffered record - check if we still have samples to emit
            if (init->tidy_current_sample < bind->n_samples) {
                need_read = 0;
                current_sample = init->tidy_current_sample;
            }
        }

        if (need_read) {
            int ret = duckhts_bcf_scan_next(&init->scan, init->rec);

            if (ret < -1) {
                char err[256];
                const char *reader_name = "read_bcf";
                snprintf(err, sizeof(err), "%s: failed to read or parse BCF/VCF record", reader_name);
                duckdb_function_set_error(info, err);
                init->done = 1;
                break;
            }

            if (ret < 0) {
                // End of current contig/file
                if (init->is_parallel) {
                    // Try to claim next contig
                    char error[256];
                    int claimed = claim_next_contig(init, global, error, sizeof(error));
                    if (claimed < 0) duckdb_function_set_error(info, error);
                    if (claimed > 0) {
                        continue;  // Continue reading from new contig
                    }
                }
                init->done = 1;
                break;
            }

            /* Sequential reads and index iterators (hts_itr_next and
             * hts_itr_multi_next) all return with the BGZF position just past
             * the record they return, and an exhausted block reads as the next
             * block's start, so every scan path gives a record the same value. */
            if (init->file_offset_projected && init->file_offset_bgzf) {
                init->record_end_offset = (uint64_t)bgzf_tell(init->scan.fp->fp.bgzf);
            }

            if (init->raw_record_projected) {
                if (!duckhts_bcf_raw_record_encode(init->rec, bind->hdr_fingerprint,
                                                   &init->raw_record_kstr,
                                                   scan_err, sizeof(scan_err))) {
                    duckdb_function_set_error(info, scan_err[0] ? scan_err : "read_bcf: failed to encode RAW_RECORD");
                    init->done = 1;
                    scan_error = 1;
                    break;
                }
            }

            if (init->unpack_mask) {
                bcf_unpack(init->rec, init->unpack_mask);
            }

            // For tidy mode, reset sample counter
            if (tidy_mode) {
                init->tidy_current_sample = 0;
                init->tidy_record_valid = 1;
                current_sample = 0;
            }

            if (bind->n_format_fields > 0) {
                for (int i = 0; i < bind->n_format_fields; i++) init->formats[i].loaded = 0;
            }
            if (bind->n_info_fields > 0) {
                memset(info_loaded, 0, (size_t)bind->n_info_fields * sizeof(int));
            }
            if (init->vep_rec) {
                vep_record_destroy(init->vep_rec);
                init->vep_rec = NULL;
            }
            init->vep_loaded = 0;
        }

        // Retain parsed annotation until every sample of this record is emitted.
        vep_record_t* vep_rec = NULL;
        if (init->need_vep) {
            if (!init->vep_loaded) {
                init->vep_rec = vep_record_parse_bcf(bind->vep_schema, init->scan.hdr, init->rec);
                init->vep_loaded = 1;
            }
            vep_rec = init->vep_rec;
        }

        // Decode each projected FORMAT field once per input record; later
        // tidy samples borrow the loaded values.
        for (int group_idx = 0; group_idx < init->n_format_groups; group_idx++) {
            bcf_format_group_t *group = &init->format_groups[group_idx];
            if (group->column_count == 0) {
                continue;
            }
            const bcf_projected_col_t *first_col = &init->projected_cols[group->projected_indices[0]];
            if (!duckhts_bcf_format_decode(&init->formats[group->field_idx],
                    init->scan.hdr, init->rec, first_col->field->name, first_col->header_type,
                    bind->decode_error_policy, "read_bcf", scan_err, sizeof(scan_err))) {
                duckdb_function_set_error(info, scan_err[0] ? scan_err : "read_bcf: failed to decode FORMAT field");
                init->done = 1;
                scan_error = 1;
                break;
            }
        }
        if (scan_error) {
            break;
        }

        idx_t row_idx = row_count;
        int sample_for_row = current_sample;

        // Process site-level columns using descriptors prepared in local init.
        for (idx_t site_i = 0; site_i < init->site_column_count; site_i++) {
            idx_t i = init->site_column_indices[site_i];
            const bcf_projected_col_t *proj_col = &init->projected_cols[i];
            duckdb_vector vec = vectors[proj_col->out_idx];

            switch (proj_col->kind) {
            case BCF_OUT_CHROM: {
                const char* chrom = bcf_hdr_id2name(init->scan.hdr, init->rec->rid);
                duckdb_vector_assign_string_element(vec, row_idx, chrom ? chrom : ".");
                break;
            }
            case BCF_OUT_POS: {
                int64_t* data = (int64_t*)duckdb_vector_get_data(vec);
                data[row_idx] = init->rec->pos + 1;  // 1-based
                break;
            }
            case BCF_OUT_ID: {
                const char* id = init->rec->d.id;
                if (id && strcmp(id, ".") != 0) {
                    duckdb_vector_assign_string_element(vec, row_idx, id);
                } else {
                    duckdb_vector_ensure_validity_writable(vec);
                    uint64_t* validity = duckdb_vector_get_validity(vec);
                    set_validity_bit(validity, row_idx, 0);
                }
                break;
            }
            case BCF_OUT_REF: {
                const char* ref = init->rec->d.allele[0];
                duckdb_vector_assign_string_element(vec, row_idx, ref ? ref : ".");
                break;
            }
            case BCF_OUT_ALT: {
                // ALT is a LIST(VARCHAR)
                duckdb_list_entry entry;
                entry.offset = duckdb_list_vector_get_size(vec);
                entry.length = init->rec->n_allele > 1 ? init->rec->n_allele - 1 : 0;

                duckdb_vector child_vec = duckdb_list_vector_get_child(vec);

                // Reserve and set space for all ALT alleles
                if (entry.length > 0) {
                    if (!duckhts_list_extend(vec, entry.length, &entry)) goto list_error;

                    for (int a = 1; a < init->rec->n_allele; a++) {
                        duckdb_vector_assign_string_element(child_vec, entry.offset + a - 1,
                                                            init->rec->d.allele[a]);
                    }
                }

                duckdb_list_entry* list_data = (duckdb_list_entry*)duckdb_vector_get_data(vec);
                list_data[row_idx] = entry;
                break;
            }
            case BCF_OUT_QUAL: {
                double* data = (double*)duckdb_vector_get_data(vec);
                if (bcf_float_is_missing(init->rec->qual)) {
                    duckdb_vector_ensure_validity_writable(vec);
                    uint64_t* validity = duckdb_vector_get_validity(vec);
                    set_validity_bit(validity, row_idx, 0);
                    data[row_idx] = 0.0;
                } else {
                    data[row_idx] = init->rec->qual;
                }
                break;
            }
            case BCF_OUT_FILTER: {
                if (!duckhts_bcf_filter_write(vec, row_idx, init->scan.hdr, init->rec,
                                               scan_err, sizeof(scan_err)))
                    goto materialization_error;
                break;
            }
            case BCF_OUT_FILE_OFFSET: {
                if (!init->file_offset_bgzf) {
                    duckdb_vector_ensure_validity_writable(vec);
                    uint64_t* validity = duckdb_vector_get_validity(vec);
                    set_validity_bit(validity, row_idx, 0);
                    break;
                }
                uint64_t* data = (uint64_t*)duckdb_vector_get_data(vec);
                data[row_idx] = init->record_end_offset;
                break;
            }
            case BCF_OUT_RAW_RECORD: {
                duckdb_vector_assign_string_element_len(vec, row_idx, init->raw_record_kstr.s,
                                                        (idx_t)init->raw_record_kstr.l);
                break;
            }
            case BCF_OUT_VEP: {
                int schema_field_idx = proj_col->schema_field_idx;
                const vep_field_t* field = proj_col->vep_field;

                duckdb_list_entry entry;
                entry.offset = duckdb_list_vector_get_size(vec);
                entry.length = (vep_rec && field) ? vep_rec->n_transcripts : 0;

                duckdb_vector child_vec = duckdb_list_vector_get_child(vec);

                if (entry.length > 0) {
                    duckdb_vector_ensure_validity_writable(vec);
                    uint64_t* parent_validity = duckdb_vector_get_validity(vec);
                    set_validity_bit(parent_validity, row_idx, 1);

                    if (!duckhts_list_extend(vec, entry.length, &entry)) goto list_error;

                    // Ensure child validity writable for nulls
                    duckdb_vector_ensure_validity_writable(child_vec);
                    uint64_t* child_validity = duckdb_vector_get_validity(child_vec);

                    if (field->type == VEP_TYPE_STRING) {
                        for (idx_t t = 0; t < entry.length; t++) {
                            const vep_value_t* val = vep_record_get_value(vep_rec, t, schema_field_idx);
                            if (val && !val->is_missing && val->str_value) {
                                duckdb_vector_assign_string_element(child_vec, entry.offset + t, val->str_value);
                                set_validity_bit(child_validity, entry.offset + t, 1);
                            } else {
                                set_validity_bit(child_validity, entry.offset + t, 0);
                            }
                        }
                    } else if (field->type == VEP_TYPE_INTEGER) {
                        int32_t* data = (int32_t*)duckdb_vector_get_data(child_vec);
                        for (idx_t t = 0; t < entry.length; t++) {
                            const vep_value_t* val = vep_record_get_value(vep_rec, t, schema_field_idx);
                            if (val && !val->is_missing) {
                                data[entry.offset + t] = val->int_value;
                                set_validity_bit(child_validity, entry.offset + t, 1);
                            } else {
                                set_validity_bit(child_validity, entry.offset + t, 0);
                            }
                        }
                    } else if (field->type == VEP_TYPE_FLOAT) {
                        float* data = (float*)duckdb_vector_get_data(child_vec);
                        for (idx_t t = 0; t < entry.length; t++) {
                            const vep_value_t* val = vep_record_get_value(vep_rec, t, schema_field_idx);
                            if (val && !val->is_missing) {
                                data[entry.offset + t] = val->float_value;
                                set_validity_bit(child_validity, entry.offset + t, 1);
                            } else {
                                set_validity_bit(child_validity, entry.offset + t, 0);
                            }
                        }
                    } else if (field->type == VEP_TYPE_FLAG) {
                        bool* data = (bool*)duckdb_vector_get_data(child_vec);
                        for (idx_t t = 0; t < entry.length; t++) {
                            const vep_value_t* val = vep_record_get_value(vep_rec, t, schema_field_idx);
                            if (val && !val->is_missing) {
                                data[entry.offset + t] = 1;
                                set_validity_bit(child_validity, entry.offset + t, 1);
                            } else {
                                set_validity_bit(child_validity, entry.offset + t, 0);
                            }
                        }
                    }
                } else {
                    // No VEP data for this record
                    duckdb_vector_ensure_validity_writable(vec);
                    uint64_t* validity = duckdb_vector_get_validity(vec);
                    set_validity_bit(validity, row_idx, 0);
                }

                duckdb_list_entry* list_data = (duckdb_list_entry*)duckdb_vector_get_data(vec);
                list_data[row_idx] = entry;
                break;
            }
            case BCF_OUT_INFO: {
                // INFO field
                int field_idx = proj_col->field_idx;
                const field_meta_t* field = proj_col->field;
                const char* tag = field->name;

                if (proj_col->header_type == BCF_HT_FLAG) {
                    // Boolean field
                    bool* data = (bool*)duckdb_vector_get_data(vec);
                    if (!info_loaded[field_idx]) {
                        if (!bcf_record_has_info_field(init->rec, field)) {
                            info_ret[field_idx] = 0;
                        } else {
                            int* dummy = NULL;
                            int ndummy = 0;
                            info_ret[field_idx] = bcf_get_info_flag(init->scan.hdr, init->rec, tag, &dummy, &ndummy);
                            if (dummy) free(dummy);  // Only free if allocated
                        }
                        info_flag[field_idx] = (info_ret[field_idx] == 1);
                        info_loaded[field_idx] = 1;
                    }
                    data[row_idx] = (info_flag[field_idx] != 0);
                }
                else if (proj_col->header_type == BCF_HT_INT) {
                    int32_t* values = NULL;
                    int ret_info = 0;
                    if (!info_loaded[field_idx]) {
                        if (!bcf_record_has_info_field(init->rec, field)) {
                            info_ret[field_idx] = -3;
                        } else if (bcf_reader_input_is_bcf(init->scan.fp) &&
                                   !duckhts_bcf_check_field_type(init->scan.hdr, init->rec, DUCKHTS_BCF_FIELD_INFO,
                                       field->header_id, field->header_type, "read_bcf", scan_err, sizeof(scan_err))) {
                            if (!bcf_handle_decode_diagnostic(bind->decode_error_policy, scan_err)) {
                                duckdb_function_set_error(info, scan_err[0] ? scan_err : "read_bcf: failed to decode INFO field");
                                init->done = 1;
                                scan_error = 1;
                                break;
                            }
                            info_ret[field_idx] = -3;
                        } else {
                            info_ret[field_idx] = bcf_get_info_int32(init->scan.hdr, init->rec, tag,
                                                                      &info_i32[field_idx],
                                                                      &info_n_values[field_idx]);
                        }
                        if (!bcf_check_info_values(field, init->scan.hdr, init->rec,
                                info_i32[field_idx], &info_ret[field_idx],
                                bind->decode_error_policy, scan_err, sizeof(scan_err))) {
                            duckdb_function_set_error(info, scan_err);
                            init->done = 1;
                            scan_error = 1;
                            break;
                        }
                        info_loaded[field_idx] = 1;
                    }
                    values = info_i32[field_idx];
                    ret_info = info_ret[field_idx];

                    if (!duckhts_bcf_field_int32(vec, row_idx, values, ret_info, proj_col->is_list)) goto list_error;
                }
                else if (proj_col->header_type == BCF_HT_REAL) {
                    float* values = NULL;
                    int ret_info = 0;
                    if (!info_loaded[field_idx]) {
                        if (!bcf_record_has_info_field(init->rec, field)) {
                            info_ret[field_idx] = -3;
                        } else if (bcf_reader_input_is_bcf(init->scan.fp) &&
                                   !duckhts_bcf_check_field_type(init->scan.hdr, init->rec, DUCKHTS_BCF_FIELD_INFO,
                                       field->header_id, field->header_type, "read_bcf", scan_err, sizeof(scan_err))) {
                            if (!bcf_handle_decode_diagnostic(bind->decode_error_policy, scan_err)) {
                                duckdb_function_set_error(info, scan_err[0] ? scan_err : "read_bcf: failed to decode INFO field");
                                init->done = 1;
                                scan_error = 1;
                                break;
                            }
                            info_ret[field_idx] = -3;
                        } else {
                            info_ret[field_idx] = bcf_get_info_float(init->scan.hdr, init->rec, tag,
                                                                      &info_f32[field_idx],
                                                                      &info_n_values[field_idx]);
                        }
                        if (!bcf_check_info_values(field, init->scan.hdr, init->rec,
                                info_f32[field_idx], &info_ret[field_idx],
                                bind->decode_error_policy, scan_err, sizeof(scan_err))) {
                            duckdb_function_set_error(info, scan_err);
                            init->done = 1;
                            scan_error = 1;
                            break;
                        }
                        info_loaded[field_idx] = 1;
                    }
                    values = info_f32[field_idx];
                    ret_info = info_ret[field_idx];

                    if (!duckhts_bcf_field_float(vec, row_idx, values, ret_info, proj_col->is_list)) goto list_error;
                }
                else {
                    // String type
                    char* value = NULL;
                    int ret_info = 0;
                    if (!info_loaded[field_idx]) {
                        if (!bcf_record_has_info_field(init->rec, field)) {
                            info_ret[field_idx] = -3;
                        } else if (bcf_reader_input_is_bcf(init->scan.fp) &&
                                   !duckhts_bcf_check_field_type(init->scan.hdr, init->rec, DUCKHTS_BCF_FIELD_INFO,
                                       field->header_id, field->header_type, "read_bcf", scan_err, sizeof(scan_err))) {
                            if (!bcf_handle_decode_diagnostic(bind->decode_error_policy, scan_err)) {
                                duckdb_function_set_error(info, scan_err[0] ? scan_err : "read_bcf: failed to decode INFO field");
                                init->done = 1;
                                scan_error = 1;
                                break;
                            }
                            info_ret[field_idx] = -3;
                        } else {
                            info_ret[field_idx] = bcf_get_info_string(init->scan.hdr, init->rec, tag,
                                                                       &info_str[field_idx],
                                                                       &info_n_values[field_idx]);
                        }
                        if (!bcf_check_info_values(field, init->scan.hdr, init->rec,
                                info_str[field_idx], &info_ret[field_idx],
                                bind->decode_error_policy, scan_err, sizeof(scan_err))) {
                            duckdb_function_set_error(info, scan_err);
                            init->done = 1;
                            scan_error = 1;
                            break;
                        }
                        info_loaded[field_idx] = 1;
                    }
                    value = info_str[field_idx];
                    ret_info = info_ret[field_idx];

                    if (!duckhts_bcf_field_string(vec, row_idx, ret_info > 0 ? value : NULL, proj_col->is_list)) goto list_error;
                }
                break;
            }
            case BCF_OUT_SAMPLE_ID:
                // SAMPLE_ID column in tidy mode
                duckdb_vector_assign_string_element(vec, row_idx, bind->sample_names[sample_for_row]);
                break;

            case BCF_OUT_INVALID:
            default:
                break;
            }
            if (scan_error) {
                break;
            }
        }

        if (scan_error) {
            break;
        }

        // FORMAT columns are grouped by FORMAT field; fill every projected
        // sample column from the decoded group buffers.
        for (int group_idx = 0; group_idx < init->n_format_groups; group_idx++) {
            bcf_format_group_t *group = &init->format_groups[group_idx];
            for (idx_t group_col_idx = 0; group_col_idx < group->column_count; group_col_idx++) {
                const bcf_projected_col_t *proj_col = &init->projected_cols[group->projected_indices[group_col_idx]];
                duckdb_vector vec = vectors[proj_col->out_idx];
                int materialized = bcf_fill_format_projected_col(init, bind, proj_col, vec,
                                              row_idx, sample_for_row, scan_err, sizeof(scan_err));
                if (materialized < 0) goto materialization_error;
                if (!materialized) goto list_error;
            }
        }

        if (scan_error) {
            break;
        }

        row_count++;

        // Advance the tidy sample, or mark the record as consumed.
        if (tidy_mode) {
            init->tidy_current_sample++;
            if (init->tidy_current_sample >= bind->n_samples) {
                // All samples emitted for this record - next iteration will read new record
                init->tidy_record_valid = 0;
            }
        }

    }

    goto scan_cleanup;
list_error:
    snprintf(scan_err, sizeof(scan_err), "read_bcf: failed to grow output list at %s:%lld in %s",
             bcf_hdr_id2name(init->scan.hdr, init->rec->rid),
             (long long)init->rec->pos + 1, bind->file_path);
materialization_error:
    init->done = 1;
    duckdb_function_set_error(info, scan_err);
    row_count = 0;
scan_cleanup:
    duckdb_free(vectors);

    duckdb_data_chunk_set_size(output, row_count);
}


// =============================================================================
// Register the bcf_read Table Functions
// =============================================================================

void register_read_bcf_function(duckdb_connection connection) {
    duckdb_table_function tf = duckdb_create_table_function();
    duckdb_table_function_set_name(tf, "read_bcf");

    // Parameters
    duckdb_logical_type varchar_type = duckdb_create_logical_type(DUCKDB_TYPE_VARCHAR);
    duckdb_logical_type bool_type = duckdb_create_logical_type(DUCKDB_TYPE_BOOLEAN);
    duckdb_table_function_add_parameter(tf, varchar_type);  // file_path
    duckdb_table_function_add_named_parameter(tf, "region", varchar_type);  // optional region
    duckdb_logical_type bigint_type = duckdb_create_logical_type(DUCKDB_TYPE_BIGINT);
    duckdb_table_function_add_named_parameter(tf, "index_path", varchar_type);  // optional explicit index path
    duckdb_table_function_add_named_parameter(tf, "tidy_format", bool_type);  // optional tidy format
    duckdb_table_function_add_named_parameter(tf, "duplicate_names", varchar_type);
    duckdb_table_function_add_named_parameter(tf, "additional_csq_column_types", varchar_type);  // optional bcftools-style CSQ/ANN/BCSQ type overrides
    duckdb_table_function_add_named_parameter(tf, "decompression_threads", bigint_type);  // optional htslib worker threads
    {
        duckdb_logical_type regions_type = duckhts_regions_parameter_type();
        duckdb_table_function_add_named_parameter(tf, "regions", regions_type);
        duckdb_destroy_logical_type(&regions_type);
    }
    duckdb_table_function_add_named_parameter(tf, "scan_mode", varchar_type);  // 'auto' or 'sequential'
    duckdb_table_function_add_named_parameter(tf, "decode_error_policy", varchar_type);  // 'null', 'warn', or 'error'
    duckdb_table_function_add_named_parameter(tf, "samples", varchar_type);
    duckdb_table_function_add_named_parameter(tf, "include_file_offset", bool_type);  // optional FILE_OFFSET column
    duckdb_table_function_add_named_parameter(tf, "include_raw_record", bool_type);   // optional RAW_RECORD BLOB column
    duckdb_destroy_logical_type(&varchar_type);
    duckdb_destroy_logical_type(&bool_type);
    duckdb_destroy_logical_type(&bigint_type);

    // Callbacks - use global init + local init for parallel scan support
    duckdb_table_function_set_bind(tf, bcf_read_bind);
    duckdb_table_function_set_init(tf, bcf_read_global_init);       // Global init
    duckdb_table_function_set_local_init(tf, bcf_read_local_init);  // Per-thread init
    duckdb_table_function_set_function(tf, bcf_read_function);

    // Enable projection pushdown
    duckdb_table_function_supports_projection_pushdown(tf, true);

    // Register
    duckdb_register_table_function(connection, tf);
    duckdb_destroy_table_function(&tf);
}
