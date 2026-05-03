#ifndef LIGHT_MODEL_H
#define LIGHT_MODEL_H

#include "udf.h"
#include <math.h>
#include "model_constants.h"
#include "utilities.h"

/* ---------------------------------------------------------------
 * local_light_path_from_wall
 *
 * Returns the optical path length [m] from the nearest illuminated
 * reactor surface to the cell centroid at (x, y, z).
 *
 * TOGGLE: ENABLE_3D_LIGHT  (set in model_constants.h)
 * ---------------------------------------------------------------
 *
 * OFF (= 0) — 1D baseline:
 *   Path is the distance along the x-axis from light_wall_x_m.
 *   Replicates the original Beer-Lambert model.
 *
 * ON  (= 1) — 3D cylindrical model:
 *   Assumes a vertical cylindrical reactor bag illuminated
 *   uniformly from all lateral sides.  The illuminated surface
 *   is at radius REACTOR_RADIUS from the axis
 *   (REACTOR_AXIS_X, REACTOR_AXIS_Y).
 *
 *   Radial path length:
 *     r     = sqrt((x - axis_x)² + (y - axis_y)²)
 *     Lpath = REACTOR_RADIUS - r
 *
 *   Clamped to [0, REACTOR_RADIUS] to remain physical at the
 *   axis (Lpath = R) and outside the domain boundary.
 *
 * NOTE: To adapt to a flat-panel bag, replace the sqrt() term
 * with the perpendicular distance from the illuminated face and
 * update REACTOR_RADIUS to the panel half-width.
 * --------------------------------------------------------------- */
static real local_light_path_from_wall(real x, real y, real z)
{
#if ENABLE_3D_LIGHT
    real dx = x - REACTOR_AXIS_X;
    real dy = y - REACTOR_AXIS_Y;
    real r  = sqrt(dx * dx + dy * dy);
    (void)z;    /* z not used for a vertical cylinder */
    return safe_clamp(REACTOR_RADIUS - r, 0.0, REACTOR_RADIUS);
#else
    (void)y; (void)z;   /* suppress unused-parameter warnings */
    return fabs(x - light_wall_x_m);
#endif
}

/* Return incident irradiance [W/m²] at position (x, y, z).
 * Currently uniform; extend here to add angular distribution,
 * diurnal (day/night) cycles, or shadowing effects.             */
static real incident_light_intensity(real x, real y, real z)
{
    (void)x; (void)y; (void)z;
    return I0_incident;
}

/* Convenience wrapper — full Beer-Lambert calculation in one call */
static real calculate_local_light_intensity(real x, real y, real z,
                                             real sigma_x,
                                             real biomass_conc)
{
    real I0    = incident_light_intensity(x, y, z);
    real Lpath = local_light_path_from_wall(x, y, z);
    return I0 * exp(-sigma_x * biomass_conc * Lpath);
}

/* Light extinction coefficient [m²/kg] — power-law fit to data */
static real calculate_extinction_coefficient(real biomass_conc)
{
    return A_ext * pow(safe_pos(biomass_conc), B_ext);
}

#endif /* LIGHT_MODEL_H */
