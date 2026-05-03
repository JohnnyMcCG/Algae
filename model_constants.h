#ifndef MODEL_CONSTANTS_H
#define MODEL_CONSTANTS_H

#include "model_indices.h"

/* ================================================================
 * FEATURE TOGGLES
 *
 * Set to 1 to ENABLE a feature, 0 to DISABLE it.
 * Edit only this block to switch physics on/off for benchmarking.
 * ================================================================ */

#define ENABLE_3D_LIGHT         1   /* 0 = 1D Beer-Lambert along x-axis (fast baseline)   */
                                    /* 1 = 3D cylindrical radial attenuation              */

#define ENABLE_VAR_BUBBLE       0   /* 0 = constant bubble diameter d_p                   */
                                    /* 1 = Hinze-correlation variable diameter             */

#define ENABLE_HIGBIE_MT        0   /* 0 = slip-velocity Higbie kL (original)             */
                                    /* 1 = turbulent surface renewal (Lamont & Scott 1970) */

#define ENABLE_TEMP_CORRECTION  0   /* 0 = isothermal growth kinetics                     */
                                    /* 1 = Arrhenius temperature correction factor         */

/* ================================================================ */

/* Liquid Properties */
#define chlorella_density       1025.0      /* [kg/m³]     */
#define chlorella_viscosity     9.1e-4      /* [Pa·s]      */

/* Light Model Parameters */
#define I0_incident             30.0        /* [W/m²]  incident surface irradiance         */
#define light_wall_x_m          0.0         /* [m]     x-position of illuminated wall (1D) */
#define A_ext                   117.4       /* [-]     extinction coefficient constant      */
#define B_ext                   -0.2        /* [-]     extinction coefficient exponent      */

/* Reactor Geometry — used when ENABLE_3D_LIGHT = 1
 * Assumes a vertical cylinder illuminated uniformly from all sides.
 * Set REACTOR_AXIS_X/Y to the centroid of your mesh cross-section. */
#define REACTOR_RADIUS          0.075       /* [m]  inner radius of cylindrical reactor    */
#define REACTOR_AXIS_X          0.0         /* [m]  x-coordinate of cylinder axis          */
#define REACTOR_AXIS_Y          0.0         /* [m]  y-coordinate of cylinder axis          */

/* Kinetics Parameters (Bechet model) */
#define p_m                     5.496e-6    /* [1/s]   maximum specific growth rate        */
#define k_mon                   3909.0      /* [W/m²]  Monod half-saturation for light     */
#define lambda_decay            1.998e-6    /* [1/s]   specific decay / respiration rate   */
#define c_t                     1.175       /* [-]     CO2 interaction scaling constant    */
#define c_k                     5.2e-5      /* [mol/L] half-saturation conc for CO2        */
#define c_i                     3.5e-5      /* [mol/L] CO2 inhibition constant             */

/* Temperature Correction Parameters — used when ENABLE_TEMP_CORRECTION = 1
 *
 * Arrhenius factor:  f_T = exp( -E_a/R * (1/T - 1/T_ref) )
 * f_T = 1.0 at T = T_ref; decreases below T_ref, increases above.
 * Temperature is clamped to [T_min_K, T_max_K] before evaluation
 * to prevent unphysical extrapolation outside the viable range.
 *
 * E_a_growth: typical range for microalgae is 40–80 kJ/mol.      */
#define T_ref_K                 298.15      /* [K]       reference temperature (25 °C)     */
#define E_a_growth              56000.0     /* [J/mol]   activation energy for growth      */
#define R_gas                   8.314       /* [J/(mol·K)] universal gas constant          */
#define T_min_K                 278.15      /* [K]  minimum viable temperature  (5 °C)     */
#define T_max_K                 313.15      /* [K]  maximum viable temperature (40 °C)     */

/* Mass Transfer Parameters */
#define d_p                     5.2e-4      /* [m]     constant bubble diameter (baseline) */
#define d_co2                   1.99e-9     /* [m²/s]  molecular diffusivity of CO2       */
#define d_o2                    2.41e-9     /* [m²/s]  molecular diffusivity of O2        */
#define h_co2                   30.9e5      /* [Pa·m³/mol] Henry constant for CO2         */
#define h_o2                    952e5       /* [Pa·m³/mol] Henry constant for O2          */

/* Variable Bubble Parameters — used when ENABLE_VAR_BUBBLE = 1
 *
 * Hinze (1955) breakup correlation:
 *   d_b = C_hinze * (sigma / rho_l)^(3/5) * eps^(-2/5)
 *
 * where eps is the local turbulent dissipation rate [m²/s³].
 * In low-turbulence / buoyancy-driven regimes (eps → 0),
 * d_b saturates at d_p_max, capturing the "path-of-least-
 * resistance" large-bubble behaviour described in the report.
 * C_hinze ≈ 1.0–2.0 depending on calibration data.             */
#define d_p_min                 1.0e-4      /* [m]   minimum allowable bubble diameter    */
#define d_p_max                 5.0e-3      /* [m]   maximum allowable bubble diameter    */
#define C_hinze                 1.0         /* [-]   Hinze correlation coefficient        */
#define sigma_surf              0.072       /* [N/m] liquid-gas surface tension (~25 °C)  */

/* Advanced Mass Transfer — used when ENABLE_HIGBIE_MT = 1
 *
 * Lamont & Scott (1970) turbulent surface renewal model:
 *   kL = C_sr * sqrt( D_mol ) * (eps / nu)^(1/4)
 *
 * Appropriate for turbulent zones; the code takes MAX(kL_sr, kL_Higbie)
 * so the Higbie formula remains the lower bound in calm regions.    */
#define C_sr                    0.4         /* [-]  Lamont-Scott surface renewal constant */

/* Molecular Weights */
#define mw_co2                  44.01e-3    /* [kg/mol] */
#define mw_o2                   32.00e-3    /* [kg/mol] */
#define mw_n2                   28.0134e-3  /* [kg/mol] */
#define mw_biomass_eq           24.0e-3     /* [kg/mol] */

/* Stoichiometric / source mapping */
#define o2_per_biomass          1.0         /* [kg O2 / kg biomass] produced by growth   */

/* Numerical Guards */
#define small_pos               1e-20
#define small_alpha             1e-12

/* Initial biomass concentration for DEFINE_INIT */
#define INITIAL_BIOMASS         0.1         /* [kg/m³] */

#define PI  3.14159265358979323846

#endif /* MODEL_CONSTANTS_H */
