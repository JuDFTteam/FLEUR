#if defined(__GLIBC__)
/* platforms with glibc (eg. most Linux distributions) */
#include <fenv.h>

int startFPErrorDetection()
{
   return feenableexcept(FE_INVALID | FE_DIVBYZERO | FE_OVERFLOW);
}

int stopFPErrorDetection()
{
   return fedisableexcept(FE_INVALID | FE_DIVBYZERO | FE_OVERFLOW);
}
#elif defined(__x86_64__) || defined(__i386__)
/* no provided feenableexcept/fedisableexcept extension (eg. x86 macOS, x86 musl) */
#include <xmmintrin.h>

int startFPErrorDetection()
{
   _MM_SET_EXCEPTION_MASK(_MM_GET_EXCEPTION_MASK() &
      ~(_MM_MASK_INVALID | _MM_MASK_DIV_ZERO | _MM_MASK_OVERFLOW));
   return 0;
}

int stopFPErrorDetection()
{
   _MM_SET_EXCEPTION_MASK(_MM_GET_EXCEPTION_MASK() |
      (_MM_MASK_INVALID | _MM_MASK_DIV_ZERO | _MM_MASK_OVERFLOW));
   return 0;
}
#else
/* floating-point exception trapping not reliably supported (eg. ARM macOS, ARM musl) */
int startFPErrorDetection() { return -1; }
int stopFPErrorDetection()  { return -1; }
#endif
