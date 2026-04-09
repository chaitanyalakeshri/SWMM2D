/**
 * @file meshgen_log.h
 * @brief Structured logging for the SWMM2D mesh generator.
 *
 * Provides a consumer-agnostic log container that captures INFO, WARNING, and
 * ERROR messages during mesh generation.  The log is an optional output channel:
 * when MeshGenConfig.log is NULL, messages continue to go to stderr only.
 *
 * Usage:
 *   MeshGenLog log;
 *   meshgen_log_init(&log);
 *   cfg.log = &log;
 *   int err = meshgen_generate(&cfg);
 *   // inspect log.entries[0..log.count-1]
 *   meshgen_log_free(&log);
 */

#ifndef SWMM2D_MESHGEN_LOG_H
#define SWMM2D_MESHGEN_LOG_H

#include <stdarg.h>

/* ---- Severity ------------------------------------------------------------ */

typedef enum {
    MESHGEN_LOG_INFO    = 0,   /**< Progress, statistics                    */
    MESHGEN_LOG_WARNING = 1,   /**< Non-fatal issue (meshing continues)     */
    MESHGEN_LOG_ERROR   = 2    /**< Fatal issue (meshing aborts)            */
} MeshGenLogLevel;

/* ---- Log entry ----------------------------------------------------------- */

typedef struct {
    MeshGenLogLevel level;        /**< INFO / WARNING / ERROR               */
    int             code;         /**< MESHGEN_ERR_* or 0 for info/warning  */
    char            message[256]; /**< Human-readable message (truncated if
                                       longer than 255 chars)               */
} MeshGenLogEntry;

/* ---- Log container ------------------------------------------------------- */

typedef struct {
    MeshGenLogEntry *entries;  /**< Dynamic array of log entries            */
    int              count;    /**< Number of entries stored                */
    int              capacity; /**< Allocated slots in entries array        */
    int              has_error;/**< 1 if any ERROR-level entry was added    */
} MeshGenLog;

/* ---- API ----------------------------------------------------------------- */

/**
 * Initialize a MeshGenLog (caller provides stack or heap storage).
 * Must be called before using any other log functions.
 */
void meshgen_log_init(MeshGenLog *log);

/**
 * Add a log entry with printf-style formatting.
 *
 * Messages longer than 255 characters are silently truncated.
 * If memory allocation for the entries array fails, the entry is silently
 * dropped (the function returns non-zero).
 *
 * @return 0 on success, non-zero if the entry could not be stored.
 */
int meshgen_log_add(MeshGenLog *log, MeshGenLogLevel level, int code,
                    const char *fmt, ...);

/**
 * va_list variant of meshgen_log_add().
 * Used internally by meshgen_report() to avoid double va_list expansion.
 */
int meshgen_log_addv(MeshGenLog *log, MeshGenLogLevel level, int code,
                     const char *fmt, va_list ap);

/**
 * Free internal allocations (the entries array).
 * Does NOT free the MeshGenLog struct itself (caller owns it).
 * Safe to call on an uninitialized or already-freed log.
 */
void meshgen_log_free(MeshGenLog *log);

/**
 * Count entries at a given severity level.
 */
int meshgen_log_count(const MeshGenLog *log, MeshGenLogLevel level);

/* ---- Convenience macros -------------------------------------------------- */

#define meshgen_log_info(log, fmt, ...) \
    meshgen_log_add((log), MESHGEN_LOG_INFO, 0, (fmt), ##__VA_ARGS__)

#define meshgen_log_warn(log, code, fmt, ...) \
    meshgen_log_add((log), MESHGEN_LOG_WARNING, (code), (fmt), ##__VA_ARGS__)

#define meshgen_log_error(log, code, fmt, ...) \
    meshgen_log_add((log), MESHGEN_LOG_ERROR, (code), (fmt), ##__VA_ARGS__)

#endif /* SWMM2D_MESHGEN_LOG_H */
