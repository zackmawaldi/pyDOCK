/*
 * gz_wrap.c -- Fortran-callable wrappers for zlib gz I/O functions.
 *
 * gfortran name-mangles external calls by appending one underscore, and
 * passes Fortran CHARACTER arguments as (char*, ..., size_t hidden_len).
 * These wrappers match the calling conventions used throughout DOCK38.
 */

#include <zlib.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* -----------------------------------------------------------------------
 * gzopen_(fd, mode, path, istat,  [hidden: mode_len, path_len])
 *
 * Fortran: call gzopen(fd, 'r', filename, istat)
 *   fd    : integer(kind=8), intent(out)  -- gzFile handle as 64-bit int
 *   mode  : character(*)    -- open mode ('r' or 'w')
 *   path  : character(*)    -- file path (may be space-padded)
 *   istat : integer,         intent(out)  -- 0=ok, -1=error
 * ----------------------------------------------------------------------- */
void gzopen_(int64_t *fd, char *mode, char *path, int *istat,
             size_t mode_len, size_t path_len)
{
    /* Fortran strings are space-padded, not NUL-terminated */
    char *mode_s = (char *)malloc(mode_len + 1);
    char *path_s = (char *)malloc(path_len + 1);

    strncpy(mode_s, mode, mode_len);  mode_s[mode_len] = '\0';
    strncpy(path_s, path, path_len);  path_s[path_len] = '\0';

    /* trim trailing spaces */
    for (size_t i = mode_len; i > 0 && mode_s[i-1] == ' '; --i) mode_s[i-1] = '\0';
    for (size_t i = path_len; i > 0 && path_s[i-1] == ' '; --i) path_s[i-1] = '\0';

    gzFile f = gzopen(path_s, mode_s);
    free(mode_s);
    free(path_s);

    if (f == NULL) {
        *fd    = 0;
        *istat = -1;
    } else {
        *fd    = (int64_t)f;
        *istat = 0;
    }
}

/* -----------------------------------------------------------------------
 * gzread_(fd, buf, len, istat,  [hidden: buf_len])
 *
 * Fortran: call gzread(fd, buf, 80, istat)
 *   fd    : integer(kind=8), intent(in)
 *   buf   : character(*),    intent(out)
 *   len   : integer,         intent(in)   -- max chars per line
 *   istat : integer,         intent(out)  -- chars read (>=0), or -1 on EOF/error
 *
 * Uses gzgets (line-oriented) so each call returns exactly one text line,
 * stripped of its newline and space-padded to len chars (Fortran convention).
 * Using raw gzread() would cross line boundaries because DB2 lines are
 * shorter than the requested len, causing the parser to see lines with no
 * leading record-type letter.
 * ----------------------------------------------------------------------- */
void gzread_(int64_t *fd, char *buf, int *len, int *istat,
             size_t buf_len)
{
    gzFile f = (gzFile)*fd;
    /* gzgets reads up to (len-1) chars, stopping after the first newline */
    char *result = gzgets(f, buf, *len);
    if (result == NULL) {
        *istat = -1;  /* EOF or error */
    } else {
        /* Find end of content; strip newline / carriage-return */
        int i = 0;
        while (i < *len && buf[i] != '\0' && buf[i] != '\n' && buf[i] != '\r') {
            i++;
        }
        *istat = i;   /* number of content chars (not counting newline) */
        /* Space-pad the remainder so Fortran sees a clean fixed-length string */
        while (i < *len) {
            buf[i++] = ' ';
        }
    }
}

/* -----------------------------------------------------------------------
 * gzwrite_(fd, buf, istat,  [hidden: buf_len])
 *
 * Fortran: call gzwrite(fd, buf, istat)
 *   fd    : integer(kind=8), intent(in)
 *   buf   : character(*),    intent(in)   -- length from hidden arg
 *   istat : integer,         intent(out)  -- bytes written, or -1 on error
 *
 * Trims Fortran trailing-space padding and appends a newline so each call
 * produces exactly one properly terminated text line.  Writing the full
 * buf_len bytes (including spaces) with no newline would produce a file
 * with no line breaks, which mol2/db2 readers cannot parse.
 * ----------------------------------------------------------------------- */
void gzwrite_(int64_t *fd, char *buf, int *istat,
              size_t buf_len)
{
    gzFile f = (gzFile)*fd;
    /* Trim trailing spaces from Fortran fixed-length character variable */
    int len = (int)buf_len;
    while (len > 0 && buf[len - 1] == ' ') {
        len--;
    }
    /* Write content followed by newline as one text line */
    int written = (len > 0) ? gzwrite(f, buf, len) : 0;
    int nl      = gzwrite(f, "\n", 1);
    *istat = (written >= 0 && nl > 0) ? written + nl : -1;
}

/* -----------------------------------------------------------------------
 * gzclose_(fd, istat)
 *
 * Fortran: call gzclose(fd, istat)
 *   fd    : integer(kind=8), intent(inout)  -- zeroed on return
 *   istat : integer,         intent(out)    -- Z_OK(0) or error code
 * ----------------------------------------------------------------------- */
void gzclose_(int64_t *fd, int *istat)
{
    gzFile f = (gzFile)*fd;
    *istat = gzclose(f);
    *fd    = 0;
}
