/**
 * @file meshgen_log.c
 * @brief Implementation of the SWMM2D meshgen structured logging API.
 */

#include "meshgen_log.h"

#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* Initial capacity for the entries array (grows by doubling). */
#define LOG_INITIAL_CAPACITY 16

void meshgen_log_init(MeshGenLog *log)
{
    if (!log) return;
    log->entries   = NULL;
    log->count     = 0;
    log->capacity  = 0;
    log->has_error = 0;
}

int meshgen_log_addv(MeshGenLog *log, MeshGenLogLevel level, int code,
                     const char *fmt, va_list ap)
{
    if (!log || !fmt) return -1;

    /* Grow the entries array if needed */
    if (log->count >= log->capacity) {
        int new_cap = (log->capacity == 0) ? LOG_INITIAL_CAPACITY
                                           : log->capacity * 2;
        MeshGenLogEntry *new_entries = (MeshGenLogEntry *)realloc(
            log->entries, (size_t)new_cap * sizeof(MeshGenLogEntry));
        if (!new_entries) return -1;  /* allocation failed; drop entry */
        log->entries  = new_entries;
        log->capacity = new_cap;
    }

    MeshGenLogEntry *entry = &log->entries[log->count];
    entry->level = level;
    entry->code  = code;
    vsnprintf(entry->message, sizeof(entry->message), fmt, ap);
    /* Ensure null termination even if vsnprintf truncated */
    entry->message[sizeof(entry->message) - 1] = '\0';

    log->count++;

    if (level == MESHGEN_LOG_ERROR) {
        log->has_error = 1;
    }

    return 0;
}

int meshgen_log_add(MeshGenLog *log, MeshGenLogLevel level, int code,
                    const char *fmt, ...)
{
    va_list ap;
    va_start(ap, fmt);
    int ret = meshgen_log_addv(log, level, code, fmt, ap);
    va_end(ap);
    return ret;
}

void meshgen_log_free(MeshGenLog *log)
{
    if (!log) return;
    free(log->entries);
    log->entries   = NULL;
    log->count     = 0;
    log->capacity  = 0;
    log->has_error = 0;
}

int meshgen_log_count(const MeshGenLog *log, MeshGenLogLevel level)
{
    if (!log) return 0;
    int n = 0;
    for (int i = 0; i < log->count; i++) {
        if (log->entries[i].level == level) n++;
    }
    return n;
}
