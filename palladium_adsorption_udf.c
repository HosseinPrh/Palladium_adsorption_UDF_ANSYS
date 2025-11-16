/* palladium_adsorption_udf.c
   Langmuir-like adsorption UDF for hydrogen on Pd porous layers.
   - Adds sink to H2 species equation
   - Adds source to UDS (adsorbed mass per unit volume, kg_ads/m^3)
   Notes: adapt constants (k_a, k_d, a_s, molar mass) to your system.
*/

#include "udf.h"

/* -------- USER ADJUSTABLE PARAMETERS -------- */
#define ADS_ZONE_ID  6    /* fluent zone id for porous Pd layers (change to match your mesh) */
#define H2_SPECIES_INDEX 0 /* species index for H2 in Fluent's species list (0-based) */
#define UDS_INDEX 0        /* which UDS index stores adsorbed mass (0-based) */

const real k_a = 1.0e-3;    /* adsorption rate constant (m^3/mol/s) -- tune */
const real k_d = 1.0e-4;    /* desorption rate constant (1/s) -- tune */
const real a_s = 2.0e5;     /* internal surface area per unit volume (m^2/m^3) -- tune */
const real M_H2 = 2.01588e-3; /* kg/mol for H2 */

/* If you prefer to track coverage theta (0..1) instead of adsorbed mass, modify accordingly.
   This example accumulates adsorbed MASS per unit volume (kg_ads/m^3).  */

/* Utility: convert mass fraction to molar concentration (mol/m^3):
   C_mol = (rho * Y) / M
*/
static real molar_concentration(cell_t c, Thread *t)
{
    real rho = C_R(c,t);             /* kg/m^3 */
    real Y = C_YI(c,t,H2_SPECIES_INDEX); /* mass fraction */
    real Cmol = (rho * Y) / M_H2;    /* mol/m^3 */
    return Cmol;
}

/* --- Source for species (H2) eqn: negative sink = -r_mass (kg/s per cell volume) --- */
DEFINE_SOURCE(h2_adsorption_source, c, t, dS, eqn)
{
    real Cmol = molar_concentration(c,t);   /* mol/m^3 */
    /* retrieve adsorbed mass per unit vol in this cell (kg_ads/m^3) */
    real ads_mass = C_UDSI(c,t,UDS_INDEX);  /* current adsorbed mass per vol */
    /* convert adsorbed mass to coverage fraction (optional): need max capacity */
    const real q_max = 1.25e2; /* kg_ads per m^3 available at full coverage - set appropriately */
    real theta = 0.0;
    if (q_max > 1e-30) theta = ads_mass / q_max;
    if (theta < 0.0) theta = 0.0;
    if (theta > 1.0) theta = 1.0;

    /* adsorption rate (mol/s per m^3) using Langmuir-like: r_mol = a_s*(k_a*C*(1-theta) - k_d*theta) */
    real r_mol = a_s * (k_a * Cmol * (1.0 - theta) - k_d * theta); /* mol/(m^3 s) */

    /* convert to mass rate (kg/(m^3 s)) */
    real r_mass_vol = r_mol * M_H2; /* kg/(m^3 s) */

    /* species source term for Fluent is mass source per cell (F = r_mass_vol * cell_volume) */
    real vol = C_VOLUME(c,t);
    real F = - r_mass_vol * vol;  /* negative: remove mass from H2 species */
    /* derivative dF/dY approximated for Jacobian (simple linearization) */
    dS[eqn] = 0.0; /* keeping zero is simplest; you can approximate derivative if required */

    return F;
}

/* --- Source for UDS (adsorbed mass per unit volume): positive from adsorption (kg/(m3 s) * vol) --- */
DEFINE_SOURCE(uds_adsorption_source, c, t, dS, eqn)
{
    real Cmol = molar_concentration(c,t);   /* mol/m^3 */
    real ads_mass = C_UDSI(c,t,UDS_INDEX);  /* kg_ads/m^3 */
    const real q_max = 1.25e2; /* kg_ads per m^3 capacity, set to real capacity */
    real theta = 0.0;
    if (q_max > 1e-30) theta = ads_mass / q_max;
    if (theta < 0.0) theta = 0.0;
    if (theta > 1.0) theta = 1.0;

    real r_mol = a_s * (k_a * Cmol * (1.0 - theta) - k_d * theta); /* mol/(m^3 s) */
    real r_mass_vol = r_mol * M_H2; /* kg/(m^3 s) */

    real vol = C_VOLUME(c,t);
    real F = r_mass_vol * vol; /* positive source to UDS (kg) */

    dS[eqn] = 0.0; /* derivative approx */
    return F;
}

/* Optional: a report function to sum total adsorbed mass in Pd zones at each timestep */
DEFINE_EXECUTE_AT_END(report_total_adsorbed)
{
    Domain *d = Get_Domain(1);
    Thread *t;
    cell_t c;
    real total_ads = 0.0;
    
    thread_loop_c(t, d)
    {
        if (THREAD_ID(t) == ADS_ZONE_ID)
        {
            begin_c_loop(c,t)
            {
                total_ads += C_UDSI(c,t,UDS_INDEX) * C_VOLUME(c,t); /* kg */
            }
            end_c_loop(c,t)
        }
    }
    /* Print to console; you can also write to a file */
    printf("TOTAL_ADSORBED_MASS (kg) = %g \n", total_ads);
}
