#ifndef KINETICS_H
#define KINETICS_H

#include "udf.h"
#include <math.h>
#include "model_constants.h"
#include "utilities.h"

/* ---------------------------------------------------------------
 * calculate_temperature_factor
 *
 * TOGGLE: ENABLE_TEMP_CORRECTION  (set in model_constants.h)
 * ---------------------------------------------------------------
 *
 * OFF (= 0):
 *   Returns 1.0 unconditionally.  Growth rate is isothermal.
 *   The T_K parameter is accepted but ignored, so the calling
 *   code in main_udf.c needs no conditional compilation.
 *
 * ON  (= 1) — Arrhenius correction:
 *   f_T = exp( -(E_a / R_gas) * (1/T - 1/T_ref) )
 *
 *   f_T = 1.0  at T = T_ref (25 °C, tuning point).
 *   f_T < 1.0  below T_ref  (cold — reduced metabolic rate).
 *   f_T > 1.0  above T_ref  (warm — faster growth up to T_max).
 *
 *   Temperature is clamped to [T_min_K, T_max_K] to prevent
 *   unphysical extrapolation outside the viable range.  This
 *   also acts as a safety net when the energy equation is
 *   inactive (C_T returns 0 → main_udf.c resets it to T_ref_K).
 *
 * Typical seasonal variation for Chlorella sp.:
 *   T = 15 °C  →  f_T ≈ 0.52
 *   T = 25 °C  →  f_T = 1.00
 *   T = 35 °C  →  f_T ≈ 1.82
 * (with E_a = 56 kJ/mol)
 * --------------------------------------------------------------- */
static real calculate_temperature_factor(real T_K)
{
#if ENABLE_TEMP_CORRECTION
    real T_safe = safe_clamp(T_K, T_min_K, T_max_K);
    return exp(-(E_a_growth / R_gas) * (1.0 / T_safe - 1.0 / T_ref_K));
#else
    (void)T_K;
    return 1.0;     /* multiplicative identity — no correction */
#endif
}

/* ---------------------------------------------------------------
 * calculate_light_factor
 *
 * Monod (Michaelis-Menten) photosynthesis term [1/s]:
 *   f_I = (p_m * sigma * I) / (k_mon + sigma * I)
 *
 * Returns specific growth rate contribution from light.
 * --------------------------------------------------------------- */
static real calculate_light_factor(real I_loc, real sigma_x)
{
    return (p_m * sigma_x * I_loc) / safe_pos(k_mon + sigma_x * I_loc);
}

/* ---------------------------------------------------------------
 * calculate_co2_factor
 *
 * CO2 limitation with substrate inhibition (Andrews kinetics):
 *   f_CO2 = c_t * [C/(c_k + C)] * [c_i/(c_i + C²)]
 *
 * The second term captures photosynthetic inhibition at high
 * dissolved CO2 concentrations.
 * --------------------------------------------------------------- */
static real calculate_co2_factor(real c_co2_moll)
{
    return c_t
           * (c_co2_moll / safe_pos(c_k + c_co2_moll))
           * (c_i / safe_pos(c_i + c_co2_moll * c_co2_moll));
}

/* ---------------------------------------------------------------
 * calculate_biomass_rate
 *
 * Net biomass growth rate [kg/(m³·s)]:
 *   r_bio = f_I * f_CO2 * f_T * X  -  lambda_decay * X
 *
 * T_K  — cell temperature [K].  Used only when
 *         ENABLE_TEMP_CORRECTION = 1; pass T_ref_K otherwise.
 *         The function signature is identical in both modes so
 *         main_udf.c requires no conditional compilation.
 * --------------------------------------------------------------- */
static real calculate_biomass_rate(real light_factor,
                                    real co2_factor,
                                    real biomass_conc,
                                    real T_K)
{
    real f_T   = calculate_temperature_factor(T_K);
    real growth = light_factor * co2_factor * f_T * biomass_conc;
    real decay  = lambda_decay * biomass_conc;
    return growth - decay;
}

#endif /* KINETICS_H */
