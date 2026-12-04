/* triangle-rs: error-returning entry point for Triangle.
 *
 * Triangle reports fatal errors (invalid input, out of memory, internal
 * errors) by calling triexit(), which normally calls exit() and kills the
 * whole process. When built with TRIANGLE_RS, triexit() calls
 * triangle_rs_exit() instead, which longjmps back here so that the error can
 * be returned to Rust.
 *
 * Only C frames lie between setjmp() and longjmp(), so no Rust frame is ever
 * skipped. The jump buffer is global: callers must serialize calls (the Rust
 * side holds a mutex). Memory that Triangle allocated internally for an
 * aborted triangulation is leaked; output arrays already allocated are left
 * in `out`/`vorout` and freed by the caller.
 */

#include <setjmp.h>

#define VOID int
#include "triangle.h"

static jmp_buf triangle_rs_env;
static int triangle_rs_status;

void triangle_rs_exit(int status)
{
  triangle_rs_status = status;
  longjmp(triangle_rs_env, 1);
}

/* Returns 0 on success, or 1 if Triangle aborted; the status Triangle passed
 * to triexit() is then written to `exit_status`. */
int triangle_rs_triangulate(char *triswitches, struct triangulateio *in,
                            struct triangulateio *out,
                            struct triangulateio *vorout, int *exit_status)
{
  if (setjmp(triangle_rs_env) != 0) {
    *exit_status = triangle_rs_status;
    return 1;
  }
  triangulate(triswitches, in, out, vorout);
  return 0;
}
