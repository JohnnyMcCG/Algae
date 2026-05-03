#ifndef MODEL_INDICES_H
#define MODEL_INDICES_H

/* Phase indices in Eulerian multiphase setup */
#define chlorella_phase_index       0
#define gas_phase_index             1

/* Biomass stored as User Defined Scalar index 0 */
#define biomass_uds_index           0

/* Species indices — VERIFY these match your Fluent case species order */
#define chlorella_species_index_co2 0
#define chlorella_species_index_o2  1

#define gas_species_index_co2       0
#define gas_species_index_o2        1
#define gas_species_index_n2        2

/* ================================================================
 * UDM Slots (User Defined Memory)
 *
 * IMPORTANT: You must set the UDM count to at least UDM_COUNT
 * in Fluent: Define → User-Defined → Memory → Number of UDMs
 * ================================================================ */

/* --- Baseline UDMs (always active, slots 0–10) --- */
#define UDM_x           0   /* Biomass concentration              [kg/m³]       */
#define UDM_sigma_x     1   /* Optical extinction coefficient     [-]            */
#define UDM_I_loc       2   /* Local light intensity              [W/m²]        */
#define UDM_cco2_moll   3   /* Liquid CO2 concentration           [mol/L]       */
#define UDM_pco2_PA     4   /* CO2 partial pressure               [Pa]          */
#define UDM_po2_PA      5   /* O2 partial pressure                [Pa]          */
#define UDM_kla_co2     6   /* Overall kLa for CO2                [1/s]         */
#define UDM_kla_o2      7   /* Overall kLa for O2                 [1/s]         */
#define UDM_r_bio       8   /* Net biomass growth rate            [kg/(m³·s)]   */
#define UDM_r_mt_co2    9   /* CO2 mass transfer rate             [kg/(m³·s)]   */
#define UDM_r_mt_o2    10   /* O2 mass transfer rate              [kg/(m³·s)]   */

/* --- Advanced UDMs (slots 11–13) ---
 * These are written every iteration regardless of toggle state,
 * so they are always available for post-processing diagnostics.
 * When a toggle is OFF the value degenerates to its baseline:
 *   UDM_d_p_local → constant d_p
 *   UDM_T_factor  → 1.0
 *   UDM_a_int     → 6*alpha_g/d_p                                  */
#define UDM_d_p_local  11   /* Local bubble diameter              [m]           */
#define UDM_T_factor   12   /* Arrhenius temperature factor       [-]           */
#define UDM_a_int      13   /* Interfacial area density           [m²/m³]      */

#define UDM_COUNT      14   /* Total slots required — set this value in Fluent  */

#endif /* MODEL_INDICES_H */
