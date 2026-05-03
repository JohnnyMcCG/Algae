#ifndef MASS_TRANSFER_H
#define MASS_TRANSFER_H

#include "udf.h"
#include <math.h>
#include "model_constants.h"
#include "model_indices.h"
#include "utilities.h"

/* ---------------------------------------------------------------
 * get_bubble_diameter
 *
 * TOGGLE: ENABLE_VAR_BUBBLE  (set in model_constants.h)
 * ---------------------------------------------------------------
 *
 * OFF (= 0):
 *   Returns the constant d_p (5.2e-4 m baseline).
 *
 * ON  (= 1) — Hinze (1955) breakup correlation:
 *   d_b = C_hinze * (sigma / rho_l)^(3/5) * eps^(-2/5)
 *
 *   Physical interpretation:
 *     - High turbulence (large eps): bubbles break up → small d_b.
 *     - Low turbulence / buoyancy-driven (eps → 0): breakup is
 *       minimal → d_b saturates at d_p_max, capturing the
 *       "path of least resistance" large-bubble distribution
 *       noted in the project report.
 *
 *   The result is clamped to [d_p_min, d_p_max].
 *   eps_turb must be obtained from C_D(c, liq_t) in the calling
 *   code; safe_pos ensures stability in laminar / zero-k regimes.
 *
 * NOTE: This is a single-diameter surrogate for a full Population
 * Balance Model (PBM).  It captures the dominant Hinze breakup
 * physics without the cost of DQMOM moment transport equations.
 * The interfacial area and kLa below update automatically with
 * whichever diameter is returned here.
 * --------------------------------------------------------------- */
static real get_bubble_diameter(real eps_turb, real rho_l)
{
#if ENABLE_VAR_BUBBLE
    real eps_safe  = safe_pos(eps_turb);
    real rho_safe  = safe_pos(rho_l);
    real d_hinze   = C_hinze
                     * pow(sigma_surf / rho_safe, 0.6)
                     * pow(eps_safe, -0.4);
    return safe_clamp(d_hinze, d_p_min, d_p_max);
#else
    (void)eps_turb; (void)rho_l;
    return d_p;     /* constant baseline diameter */
#endif
}

/* ---------------------------------------------------------------
 * Liquid-side mass transfer coefficients  kL  [m/s]
 *
 * TOGGLE: ENABLE_HIGBIE_MT  (set in model_constants.h)
 * ---------------------------------------------------------------
 *
 * OFF (= 0) — Higbie (1935) penetration theory:
 *   kL = 2 * sqrt( D * Vslip / (pi * d_b) )
 *
 *   Exposure time t_e = d_b / Vslip (time for liquid to traverse
 *   one bubble diameter).  Appropriate for isolated bubbles in
 *   quiescent or low-turbulence liquid — well suited to the
 *   gravity-driven aeration in this PBR.
 *
 * ON  (= 1) — Turbulent surface renewal (Lamont & Scott, 1970):
 *   kL_sr = C_sr * sqrt( D_mol ) * (eps / nu)^(1/4)
 *
 *   Surface renewal frequency s ~ (eps/nu)^(1/2) in isotropic
 *   turbulence.  kL ~ (D*s)^(1/2) ~ D^(1/2) * eps^(1/4) / nu^(1/4).
 *   Better for zones of active bubble injection or high shear.
 *
 *   Implementation takes MAX(kL_sr, kL_Higbie) so the Higbie
 *   value remains the floor in calm regions (eps → 0), preventing
 *   kL from collapsing to zero in laminar cells.
 * --------------------------------------------------------------- */
static real calculate_kl_co2(real slip_velocity, real d_bubble,
                               real eps_turb, real nu_l)
{
    real kl_hg = 2.0 * sqrt(d_co2 * safe_pos(slip_velocity)
                             / (PI * safe_pos(d_bubble)));
#if ENABLE_HIGBIE_MT
    real kl_sr = C_sr * sqrt(d_co2)
                 * pow(safe_pos(eps_turb) / safe_pos(nu_l), 0.25);
    return MAX(kl_sr, kl_hg);
#else
    (void)eps_turb; (void)nu_l;
    return kl_hg;
#endif
}

static real calculate_kl_o2(real slip_velocity, real d_bubble,
                              real eps_turb, real nu_l)
{
    real kl_hg = 2.0 * sqrt(d_o2 * safe_pos(slip_velocity)
                             / (PI * safe_pos(d_bubble)));
#if ENABLE_HIGBIE_MT
    real kl_sr = C_sr * sqrt(d_o2)
                 * pow(safe_pos(eps_turb) / safe_pos(nu_l), 0.25);
    return MAX(kl_sr, kl_hg);
#else
    (void)eps_turb; (void)nu_l;
    return kl_hg;
#endif
}

/* ---------------------------------------------------------------
 * Interfacial area density  a  [m²/m³]
 *
 * Sphere-packing model: a = 6 * alpha_g / d_b
 * Automatically reflects the variable diameter when
 * ENABLE_VAR_BUBBLE = 1.
 * --------------------------------------------------------------- */
static real calculate_interfacial_area(real gas_holdup, real d_bubble)
{
    return 6.0 * MAX(gas_holdup, small_alpha) / safe_pos(d_bubble);
}

/* ---------------------------------------------------------------
 * Overall volumetric mass transfer coefficients  kLa  [1/s]
 *
 * kLa = kL * a
 *
 * Both the liquid film coefficient (kL) and the interfacial area
 * (a) update automatically with the variable bubble diameter when
 * ENABLE_VAR_BUBBLE and/or ENABLE_HIGBIE_MT are active.
 *
 * Parameters eps_turb, nu_l, d_bubble are always passed from
 * main_udf.c; they are simply ignored internally when the
 * corresponding toggles are OFF.
 * --------------------------------------------------------------- */
static real calculate_kla_co2(real slip_velocity, real gas_holdup,
                                real eps_turb, real nu_l, real d_bubble)
{
    real kl = calculate_kl_co2(slip_velocity, d_bubble, eps_turb, nu_l);
    real a  = calculate_interfacial_area(gas_holdup, d_bubble);
    return kl * a;
}

static real calculate_kla_o2(real slip_velocity, real gas_holdup,
                               real eps_turb, real nu_l, real d_bubble)
{
    real kl = calculate_kl_o2(slip_velocity, d_bubble, eps_turb, nu_l);
    real a  = calculate_interfacial_area(gas_holdup, d_bubble);
    return kl * a;
}

/* ---------------------------------------------------------------
 * Saturation concentrations from Henry's law  [mol/L]
 *
 *   C* = p / H
 * --------------------------------------------------------------- */
static real calculate_cstar_co2(real p_co2)
{
    return p_co2 / h_co2;
}

static real calculate_cstar_o2(real p_o2)
{
    return p_o2 / h_o2;
}

/* ---------------------------------------------------------------
 * Volumetric mass transfer rates  [mol/(L·s)]
 *
 *   r_mt = kLa * (C* - C_liquid)
 *
 * Positive when gas dissolves into liquid (CO2 absorption).
 * Negative when gas desorbs from liquid (O2 stripping).
 * --------------------------------------------------------------- */
static real calculate_co2_transfer_rate(real kla, real cstar, real c_co2)
{
    return kla * (cstar - c_co2);
}

static real calculate_o2_transfer_rate(real kla, real cstar, real c_o2)
{
    return kla * (cstar - c_o2);
}

#endif /* MASS_TRANSFER_H */
