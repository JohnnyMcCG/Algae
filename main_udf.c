#include "main_udf.h"

/* ================================================================
 * Properties
 * ================================================================ */
DEFINE_PROPERTY(Chlorella_liquid_density, c, t)
{
    return chlorella_density;
}

/* ================================================================
 * Optional Initialisation
 * ================================================================ */
DEFINE_INIT(chlorella_init_biomass, domain)
{
    Thread *mix_t;
    cell_t  c;

    thread_loop_c(mix_t, domain)
    {
        if (!thread_is_fluid(mix_t)) continue;

        begin_c_loop(c, mix_t)
        {
            C_UDSI(c, mix_t, biomass_uds_index) = INITIAL_BIOMASS;
        }
        end_c_loop(c, mix_t)
    }
}

/* ================================================================
 * DEFINE_ADJUST — Core field calculations
 *
 * Runs once per iteration before the equation solvers.
 * Pre-computes all field quantities and stores them in UDMs so
 * that DEFINE_SOURCE functions are simple UDM reads — avoiding
 * redundant evaluations of expensive functions every time Fluent
 * calls a source term during the linear solve.
 *
 * Optimisation notes:
 *  - All declarations are at the top of the cell block (C89-safe).
 *  - Thread validity is checked before entering the cell loop.
 *  - eps_turb and T_cell are obtained with compile-time guards so
 *    C_D / C_T are not called when their toggles are off.
 *  - slip² accumulation uses a simple loop over ND_ND rather than
 *    unrolled branches, keeping the code compact.
 * ================================================================ */
DEFINE_ADJUST(chlorella_adjust, domain)
{
    Thread *mix_t;
    cell_t  c;

    thread_loop_c(mix_t, domain)
    {
        Thread *liq_t, *gas_t;

        if (!thread_is_fluid(mix_t)) continue;

        liq_t = THREAD_SUB_THREAD(mix_t, chlorella_phase_index);
        gas_t = THREAD_SUB_THREAD(mix_t, gas_phase_index);

        if (!liq_t || !gas_t) continue;

        begin_c_loop(c, mix_t)
        {
            /* --- Declare all locals at block top (C89-compatible) --- */
            real xc[ND_ND];
            real cx, cy, cz;
            real x, sigma_x, I0, Lpath, I_loc;
            real rho_l, y_co2_l, y_o2_l;
            real c_co2_moll, c_o2_moll;
            real T_cell;
            real eps_turb, nu_l;
            real d_bubble;
            real alpha_g, p_abs;
            real y_co2_g, y_o2_g, y_n2_g;
            real x_co2_g, x_o2_g;
            real p_co2, p_o2;
            real ug[3], ul[3];          /* fixed size 3 — safe for 2D and 3D */
            real slip_sq, slip;
            real kla_co2, kla_o2, a_int;
            real light_factor, co2_factor, r_bio;
            real cstar_co2, cstar_o2;
            real r_mt_co2, r_mt_o2;
            real T_factor;
            int  i;

            /* --- Cell centroid --- */
            C_CENTROID(xc, c, mix_t);
            cx = xc[0];
            cy = xc[1];
            cz = (ND_ND > 2) ? xc[2] : 0.0;

            /* --- Biomass concentration [kg/m³] --- */
            x = MAX(C_UDSI(c, mix_t, biomass_uds_index), small_alpha);

            /* --- Light field --- */
            sigma_x = calculate_extinction_coefficient(x);
            I0      = incident_light_intensity(cx, cy, cz);
            Lpath   = local_light_path_from_wall(cx, cy, cz);
            I_loc   = I0 * exp(-sigma_x * x * Lpath);

            /* --- Liquid-phase scalar properties --- */
            rho_l     = C_R(c, liq_t);
            y_co2_l   = C_YI(c, liq_t, chlorella_species_index_co2);
            y_o2_l    = C_YI(c, liq_t, chlorella_species_index_o2);
            c_co2_moll = (rho_l * y_co2_l / safe_pos(mw_co2)) / 1000.0;
            c_o2_moll  = (rho_l * y_o2_l  / safe_pos(mw_o2))  / 1000.0;

            /* --- Cell temperature [K] ---
             * C_T is only called when the temperature correction is
             * active, avoiding cost when the energy equation is off.
             * A validity check resets to T_ref_K if the solver has
             * not yet initialised temperature or energy is disabled. */
#if ENABLE_TEMP_CORRECTION
            T_cell = C_T(c, liq_t);
            if (T_cell != T_cell || T_cell < T_min_K || T_cell > T_max_K)
                T_cell = T_ref_K;
#else
            T_cell = T_ref_K;   /* constant pass-through; never calls C_T */
#endif

            /* --- Turbulent dissipation & kinematic viscosity ---
             * C_D is only called when at least one turbulence-based
             * sub-model is active.  Returns 0 in laminar runs;
             * safe_pos promotes that to small_pos.                 */
#if ENABLE_VAR_BUBBLE || ENABLE_HIGBIE_MT
            eps_turb = safe_pos(C_D(c, liq_t));
            nu_l     = safe_pos(C_MU_L(c, liq_t)) / safe_pos(rho_l);
#else
            eps_turb = small_pos;                   /* unused path  */
            nu_l     = chlorella_viscosity / chlorella_density;
#endif

            /* --- Local bubble diameter [m] --- */
            d_bubble = get_bubble_diameter(eps_turb, rho_l);

            /* --- Gas-phase scalar properties --- */
            alpha_g  = MAX(C_VOF(c, gas_t), 0.0);
            p_abs    = cell_absolute_pressure(c, mix_t);

            y_co2_g  = C_YI(c, gas_t, gas_species_index_co2);
            y_o2_g   = C_YI(c, gas_t, gas_species_index_o2);
            y_n2_g   = C_YI(c, gas_t, gas_species_index_n2);

            x_co2_g  = massfrac_to_molefrac_3(y_co2_g, y_o2_g, y_n2_g,
                                               mw_co2, mw_o2, mw_n2, 0);
            x_o2_g   = massfrac_to_molefrac_3(y_co2_g, y_o2_g, y_n2_g,
                                               mw_co2, mw_o2, mw_n2, 1);

            p_co2 = x_co2_g * p_abs;
            p_o2  = x_o2_g  * p_abs;

            /* --- Slip velocity magnitude [m/s] --- */
            ug[0] = 0.0; ug[1] = 0.0; ug[2] = 0.0;
            ul[0] = 0.0; ul[1] = 0.0; ul[2] = 0.0;

#if RP_3D
            ug[0] = C_U(c, gas_t); ug[1] = C_V(c, gas_t); ug[2] = C_W(c, gas_t);
            ul[0] = C_U(c, liq_t); ul[1] = C_V(c, liq_t); ul[2] = C_W(c, liq_t);
#else
            ug[0] = C_U(c, gas_t); ug[1] = C_V(c, gas_t);
            ul[0] = C_U(c, liq_t); ul[1] = C_V(c, liq_t);
#endif

            slip_sq = 0.0;
            for (i = 0; i < ND_ND; ++i)
            {
                real dv = ug[i] - ul[i];
                slip_sq += dv * dv;
            }
            slip = sqrt(MAX(slip_sq, small_pos));

            /* --- Mass transfer coefficients --- */
            kla_co2 = calculate_kla_co2(slip, alpha_g, eps_turb, nu_l, d_bubble);
            kla_o2  = calculate_kla_o2 (slip, alpha_g, eps_turb, nu_l, d_bubble);
            a_int   = calculate_interfacial_area(alpha_g, d_bubble);

            /* --- Kinetics (light × CO2 × temperature × biomass) --- */
            light_factor = calculate_light_factor(I_loc, sigma_x);
            co2_factor   = calculate_co2_factor(c_co2_moll);
            r_bio        = calculate_biomass_rate(light_factor, co2_factor,
                                                   x, T_cell);

            /* --- Pre-compute mass transfer rates [kg/(m³·s)] ---
             * Stored in UDMs so source terms are simple reads,
             * avoiding repeated function evaluation each linear solve. */
            cstar_co2 = calculate_cstar_co2(p_co2);
            cstar_o2  = calculate_cstar_o2(p_o2);
            r_mt_co2  = calculate_co2_transfer_rate(kla_co2, cstar_co2, c_co2_moll)
                        * 1000.0 * mw_co2;
            r_mt_o2   = calculate_o2_transfer_rate(kla_o2, cstar_o2, c_o2_moll)
                        * 1000.0 * mw_o2;

            /* --- Temperature factor (diagnostic / UDM output) --- */
            T_factor = calculate_temperature_factor(T_cell);

            /* --- Write all UDMs --- */
            C_UDMI(c, mix_t, UDM_x)         = x;
            C_UDMI(c, mix_t, UDM_sigma_x)   = sigma_x;
            C_UDMI(c, mix_t, UDM_I_loc)     = I_loc;
            C_UDMI(c, mix_t, UDM_cco2_moll) = c_co2_moll;
            C_UDMI(c, mix_t, UDM_pco2_PA)   = p_co2;
            C_UDMI(c, mix_t, UDM_po2_PA)    = p_o2;
            C_UDMI(c, mix_t, UDM_kla_co2)   = kla_co2;
            C_UDMI(c, mix_t, UDM_kla_o2)    = kla_o2;
            C_UDMI(c, mix_t, UDM_r_bio)     = r_bio;
            C_UDMI(c, mix_t, UDM_r_mt_co2)  = r_mt_co2;
            C_UDMI(c, mix_t, UDM_r_mt_o2)   = r_mt_o2;
            C_UDMI(c, mix_t, UDM_d_p_local) = d_bubble;
            C_UDMI(c, mix_t, UDM_T_factor)  = T_factor;
            C_UDMI(c, mix_t, UDM_a_int)     = a_int;
        }
        end_c_loop(c, mix_t)
    }
}

/* ================================================================
 * Source Terms
 *
 * All quantities are pre-computed in DEFINE_ADJUST and stored in
 * UDMs.  Source terms here are simple reads + lightweight algebra,
 * minimising cost during the linear solver sub-iterations.
 *
 * dS[eqn] = 0 (linearisation term) — explicit source only.
 * A negative linearisation (dS = -kla * ...) could improve
 * convergence but is omitted here for clarity.
 * ================================================================ */

DEFINE_SOURCE(biomass_uds_source, c, t, dS, eqn)
{
    Thread *mix_t = get_mix_thread_from_any(t);
    dS[eqn] = 0.0;
    return C_UDMI(c, mix_t, UDM_r_bio);
}

DEFINE_SOURCE(chlorella_co2_source, c, t, dS, eqn)
{
    Thread *mix_t = get_mix_thread_from_any(t);
    real r_mt   = C_UDMI(c, mix_t, UDM_r_mt_co2);
    real r_bio  = C_UDMI(c, mix_t, UDM_r_bio);
    real r_sink = (mw_co2 / safe_pos(mw_biomass_eq)) * r_bio;

    dS[eqn] = 0.0;
    return r_mt - r_sink;
}

DEFINE_SOURCE(chlorella_o2_source, c, t, dS, eqn)
{
    Thread *mix_t = get_mix_thread_from_any(t);
    real r_mt   = C_UDMI(c, mix_t, UDM_r_mt_o2);
    real r_bio  = C_UDMI(c, mix_t, UDM_r_bio);
    real r_prod = o2_per_biomass * r_bio;

    dS[eqn] = 0.0;
    return r_mt + r_prod;
}

DEFINE_SOURCE(gas_co2_source, c, t, dS, eqn)
{
    Thread *mix_t = get_mix_thread_from_any(t);
    dS[eqn] = 0.0;
    return -C_UDMI(c, mix_t, UDM_r_mt_co2);
}

DEFINE_SOURCE(gas_o2_source, c, t, dS, eqn)
{
    Thread *mix_t = get_mix_thread_from_any(t);
    dS[eqn] = 0.0;
    return -C_UDMI(c, mix_t, UDM_r_mt_o2);
}
