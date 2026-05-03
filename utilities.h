#ifndef UTILITIES_H
#define UTILITIES_H

#include "udf.h"
#include <math.h>
#include "model_constants.h"

/* ---------------------------------------------------------------
 * safe_pos
 *
 * Returns x if x is a finite positive number greater than
 * small_pos; otherwise returns small_pos.
 *
 * Robustness improvements over the original:
 *   - NaN guard via IEEE 754 property (x != x is true only for NaN)
 *   - This prevents divide-by-zero and log(0) in high-turbulence
 *     or low-gas-fraction transients where variables briefly go
 *     unphysical before converging.
 * --------------------------------------------------------------- */
static real safe_pos(real x)
{
    if (x != x) return small_pos;           /* NaN guard (IEEE 754) */
    return (x > small_pos) ? x : small_pos;
}

/* ---------------------------------------------------------------
 * safe_nonneg
 *
 * Clamps x to [0, +inf).  Returns 0 for NaN.
 * Use for quantities that are physically non-negative but where
 * a small negative overshoot is tolerable (e.g., concentrations).
 * --------------------------------------------------------------- */
static real safe_nonneg(real x)
{
    if (x != x) return 0.0;                 /* NaN guard */
    return (x > 0.0) ? x : 0.0;
}

/* ---------------------------------------------------------------
 * safe_clamp
 *
 * Clamps x to the closed interval [lo, hi].
 * Returns lo for NaN.  Assumes lo <= hi.
 * Use for bounded quantities: volume fraction, diameter, etc.
 * --------------------------------------------------------------- */
static real safe_clamp(real x, real lo, real hi)
{
    if (x != x) return lo;                  /* NaN guard */
    if (x < lo) return lo;
    if (x > hi) return hi;
    return x;
}

/* Convert mass fractions to mole fractions for a 3-component mixture.
 * which: 0 → component A,  1 → component B,  2 → component C        */
static real massfrac_to_molefrac_3(real yA, real yB, real yC,
                                    real mwA, real mwB, real mwC,
                                    int which)
{
    real nA = yA / safe_pos(mwA);
    real nB = yB / safe_pos(mwB);
    real nC = yC / safe_pos(mwC);
    real nt = safe_pos(nA + nB + nC);

    if (which == 0) return nA / nt;
    if (which == 1) return nB / nt;
    return nC / nt;
}

/* Return absolute static pressure [Pa] */
static real cell_absolute_pressure(cell_t c, Thread *mix_t)
{
    return C_P(c, mix_t) + RP_Get_Real("operating-pressure");
}

/* Return the mixture (super) thread from any phase sub-thread */
static Thread* get_mix_thread_from_any(Thread *t)
{
    Thread *sup = THREAD_SUPER_THREAD(t);
    if (sup) return sup;
    return t;
}

/* Return non-zero if the thread is a fluid (interior) zone */
static int thread_is_fluid(Thread *t)
{
    return FLUID_THREAD_P(t);
}

#endif /* UTILITIES_H */
