#include <iostream>
#include <cmath>
#include "settings.h"
#include "error.h"
#include "scanner.h"
#include "membranepriebebeuckelmann.h"

/*---------------------------------------------------------------+
| Class: MembranePriebeBeuckelmann                               |
| Membrane behaviour for the human ventricular action potential. |
| Inherits from Membrane class.                                  |
|                                                                |
| Ventricular cell properties:                                   |
| Cell length : l = 0.01 cm                                      |
| Cell radius : a = 0.0011 cm                                    |
| Cell volume : pi*a*a*l = 3.8013e-08 cm3 = 3.8013e-05 microliter|
| V_NSR       : 0.0552 * cell volume = 2.0983e-06 microliter     |
| V_JSR       : 0.0048 * cell volume = 1.8246e-07 microliter     |
| V_myo       : 0.68   * cell volume = 2.5849e-05 microliter     |
| A_geo       : 2*pi*a*a + 2*pi*a*l  = 7.6718e-05 cm2            |
| A_cap       : 2 * A_geo = 1.5344e-04 cm2                       |
|                                                                |
| References:                                                    |
| C.H. Luo and Y. Rudy, A dynamic model fo the cardiac           |
| ventricular action potential. I. Simulations of ionic currents |
| and concentration changes, Circ Res 74: 1071-1096, 1994.       |
|                                                                |
| L. Priebe and D.J. Beuckelmann, Simulation study of cellular   |
| electrical properties in heart failure, Circ Res 82: 1206-1223,|
| 1998.                                                          |
|                                                                |
| Nico Kuijpers, January 25, 2005                                |
| Eindhoven University of Technology                             |
+---------------------------------------------------------------*/


// Definition of general constants
double MembranePriebeBeuckelmann::pi = acos((double)-1);
double MembranePriebeBeuckelmann::sqrt2pi = sqrt(2*pi);

// Constants for the Priebe-Beuckelmann model
const double MembranePriebeBeuckelmann::R          = 8.3143;  // Gas constant (J / (K mol))
const double MembranePriebeBeuckelmann::T          = 310;     // Temperature (K)
const double MembranePriebeBeuckelmann::F          = 96.4867; // Faraday constant (C/mmol)
const double MembranePriebeBeuckelmann::Na_i       = 10.0;    // Intracellular Na+ conc (mM)
const double MembranePriebeBeuckelmann::Na_o       = 140.0;   // Extracellular Na+ conc (mM)
const double MembranePriebeBeuckelmann::K_i        = 145.0;   // Intracellular K+ conc (mM)
const double MembranePriebeBeuckelmann::K_o        = 5.4;     // Extracellular K+ conc (mM)
const double MembranePriebeBeuckelmann::Ca_o       = 1.8;     // Extracellular Ca2+ conc (mM)
const double MembranePriebeBeuckelmann::K_Ca       = 600;     // Half-max Ca2+ I_Ca (nmol/L)
const double MembranePriebeBeuckelmann::g_Na       = 16;      // Max I_Na conductance (nS/pF)
const double MembranePriebeBeuckelmann::g_Ca       = 0.064;   // Max I_Ca conductance (nS/pF)
const double MembranePriebeBeuckelmann::g_to_nonf  = 0.3;     // Max I_to non-failure (nS/pF)
const double MembranePriebeBeuckelmann::g_to_fail  = 0.191;   // Max I_to heartfailure (nS/pF)
const double MembranePriebeBeuckelmann::g_Ks       = 0.02;    // Max I_Ks conductance (nS/pF)
const double MembranePriebeBeuckelmann::g_Kr       = 0.015;   // Max I_Kr conductance (nS/pF)
const double MembranePriebeBeuckelmann::g_K1_nonf  = 2.5;     // Max I_K1 non-failure (nS/pF)
const double MembranePriebeBeuckelmann::g_K1_fail  = 2.0;     // Max I_K1 heartfailure (nS/pF)
const double MembranePriebeBeuckelmann::g_Cab_nonf = 0.00085; // Max I_Cab non-failure (nS/pF)
const double MembranePriebeBeuckelmann::g_Cab_fail = 0.0013;  // Max I_Cab heartfailure(nS/pF)
const double MembranePriebeBeuckelmann::g_Nab_nonf = 0.001;   // Max I_Nab non-failure (nS/pF)
const double MembranePriebeBeuckelmann::g_Nab_fail = 0.0;     // Max I_Nab heartfailure(nS/pF)
const double MembranePriebeBeuckelmann::g_NaK_nonf = 1.3;     // Max I_NaK non-failure (pA/pF)
const double MembranePriebeBeuckelmann::g_NaK_fail = 0.75;    // Max I_NaK heartfailure (pA/pF)
const double MembranePriebeBeuckelmann::g_NaCa_nonf = 1000;   // Max I_NaCa non-failure (pA/pF)
const double MembranePriebeBeuckelmann::g_NaCa_fail = 1650;   // Max I_NaCa heartfailure(pA/pF)
const double MembranePriebeBeuckelmann::G_rel_max   = 3;      // Max rate for I_rel (ms-1)
const double MembranePriebeBeuckelmann::g_up_nonf   = 0.0045; // Max I_up non-failure (mmol/L)
const double MembranePriebeBeuckelmann::g_up_fail   = 0.0015; // Max I_up heartfailure (mmol/L)
const double MembranePriebeBeuckelmann::K_mup       = 0.92;   // I_up (micromol/L)
const double MembranePriebeBeuckelmann::K_leak_nonf = 0.00026; // I_leak non-failure (ms-1)
const double MembranePriebeBeuckelmann::K_leak_fail = 0.00017; // I_leak heartfailure (ms-1)

// Ventricular cell geometry
const double MembranePriebeBeuckelmann::V_NSR = 2.0983e-06; // NSR volume (microliter)
const double MembranePriebeBeuckelmann::V_JSR = 1.8246e-07; // JSR volume (microliter)
const double MembranePriebeBeuckelmann::V_myo = 2.5849e-05; // Intracellular vol (microliter)
const double MembranePriebeBeuckelmann::A_cap = 1.5344e-04; // 2 times membrane area (cm2)

// Definition of equilibrium potentials (constant in PB model)
double MembranePriebeBeuckelmann::E_Na = (R*T/F) * log(Na_o/Na_i);
double MembranePriebeBeuckelmann::E_to = (R*T/F) * log((0.043*Na_o + K_o) /
                                                       (0.043*Na_i + K_i));
double MembranePriebeBeuckelmann::E_Ks = (R*T/F) * log((0.01833*Na_o + K_o) /
                                                       (0.01833*Na_i + K_i));
double MembranePriebeBeuckelmann::E_K  = (R*T/F) * log(K_o/K_i);

// Definition of constants for Na+ - K+ pump current
double MembranePriebeBeuckelmann::sigma = 0.1428 * (exp(Na_o/67.3) - 1);
double MembranePriebeBeuckelmann::f_NaK_const =
                (1 / (1 + pow((10/Na_i),1.5))) * (K_o / (K_o + 1.5));

// Constructor
MembranePriebeBeuckelmann::MembranePriebeBeuckelmann(MemType ventricletype) 
{
    // Consistency check: check membrane type
    if (ventricletype != MEM_PRIEBE_BEUCKELMANN &&
        ventricletype != MEM_PB_HEART_FAILURE)
    {
        // Wrong membrane type
        cerr << "ERROR: Wrong membrane type for Priebe-Beuckelmann ";
        cerr << "membrane model\n";
        throw Error (ERR_PARAMETER);
    }

    // Default initialization
    initialize();

    // Set membrane type (Priebe Beuckelmann or PB Heart Failure)
    setMembraneType(ventricletype);

    // Initialize action potential time (last AP was one second before)
    aptime = INITAPTIME;

    // Initialize state variables of the Priebe-Beuckelmann model
    // m         = 2.91e-03;  // Activation gating variable for I_Na
    // h         = 9.65e-01;  // Fast inactivation gating variable for I_Na
    // j         = 9.78e-01;  // Slow inactivation gating variable for I_Na
    // d         = 1.37e-04;  // Activation gating variable for I_Ca
    // f         = 9.99e-01;  // Inactivation gating variable for I_Ca
    // r         = 3.04e-02;  // Activation gating variable for I_to
    // t         = 9.99e-01;  // Inactivation gating variable for I_to
    // X_s       = 1.87e-02;  // Activation gating variable for I_Ks
    // X_r       = 1.87e-02;  // Activation gating variable for I_Kr
    // Ca_i      = 1.2e-04;   // Intracellular Ca2+ concentration (mM)
    // Ca_NSR    = 1.8;       // NSR Ca2+ concentration (mM)
    // Ca_JSR    = 1.8;       // JSR Ca2+ concentration (mM)
    m         = 0.002250;    // Activation gating variable for I_Na
    h         = 0.975050;    // Fast inactivation gating variable for I_Na
    j         = 0.984159;    // Slow inactivation gating variable for I_Na
    d         = 5.9024e-09;  // Activation gating variable for I_Ca
    f         = 0.958952;    // Inactivation gating variable for I_Ca
    r         = 3.2593e-05;  // Activation gating variable for I_to
    t         = 0.9996210;   // Inactivation gating variable for I_to
    X_s       = 0.0113323;   // Activation gating variable for I_Ks
    X_r       = 0.0054973;   // Activation gating variable for I_Kr
    Ca_i      = 0.00012;     // Intracellular Ca2+ concentration (mM)
    Ca_NSR    = 1.771742;    // NSR Ca2+ concentration (mM)
    Ca_JSR    = 1.776082;    // JSR Ca2+ concentration (mM)

    // Initialize ionic membrane currents of the Priebe-Beuckelmann model
    I_Na   = 0.0;   // Fast inward Na+ current
    I_Ca   = 0.0;   // Slow inward Ca2+ current
    I_to   = 0.0;   // Transient outward K+ current
    I_Ks   = 0.0;   // Slowly activated delayed rectifier K+ current
    I_Kr   = 0.0;   // Rapidly activated delayed rectifier K+ current
    I_K1   = 0.0;   // Inward rectifier K+ current
    I_Cab  = 0.0;   // Ca2+ background current
    I_Nab  = 0.0;   // Na+ background current
    I_NaK  = 0.0;   // Na+ - K+ pump current
    I_NaCa = 0.0;   // Na+ / Ca2+ exchanger current
    I_ion  = 0.0;   // Total ionic current

    // Initialize Ca2+ related currents of the Priebe-Beuckelmann model
    I_rel  = 0.0;   // Ca2+ release current from the JSR
    I_up   = 0.0;   // Ca2+ uptake current by the NSR
    I_leak = 0.0;   // Ca2+ leak current by the NSR
    I_tr   = 0.0;   // Transfer current from NSR to JSR

    // Initialize intracellular calcium concentration (mM)
    setCalciumConcentration(Ca_i);
}


// Destructor
MembranePriebeBeuckelmann::~MembranePriebeBeuckelmann() 
{
    // Nothing
}


// Override method to update simulation accuracy
void MembranePriebeBeuckelmann::updateAccuracy (double mempot, Time time)
{
    /*-----------------------------------------------------------+
    | Priebe-Beuckelmann model requires:                         |
    | Maximum accuracy during depolarization (0 - 2 ms).         |
    | High accuracy after depolarization till dip (2 - 27.7 ms). |
    | Medium accuracy after dip till plateau (27.7 - 91.23 ms).  |
    | Low accuracy after plateau during repolarization and rest. |
    |                                                            |
    | The membrane is refractory for restimulation during the    |
    | action potential until the end of the refractory period.   |
    +-----------------------------------------------------------*/

    // Reset action potential time when new action potential starts
    if (isExcitable() && I_Na < -0.05 && mempot > THRESHOLDVAL)
    {
        // Reset action potential time
        aptime = 0;

        // Membrane becomes refractory
        setRefractory();
    }

    // Check if membrane becomes excitable
    if (isRefractory() && aptime > LOWACCURACYAPTIME+LARGETIMESTEP)
    {
        // Membrane becomes excitable
        setExcitable();
    }

    // Update simulation accuracy
    if (getAccuracy() < MAXACCURACY && aptime < 2000)
    {
        // Maximum accuracy during depolarization
        setAccuracy(MAXACCURACY);
    }
    else  // getAccuracy() == MAXACCURACY || aptime >= 2000
    {
        switch (getAccuracy())
        {
            case MAXACCURACY:
                 // High accuracy after depolarization till dip
                 if (aptime >= HIGHACCURACYAPTIME)
                 {
                     setAccuracy(HIGHACCURACY);
                 }
                 break;
            case HIGHACCURACY:
                 // Medium accuracy after dip till plateau
                 if (aptime >= MEDIUMACCURACYAPTIME)
                 {
                     setAccuracy(MEDIUMACCURACY);
                 }
                 break;
            case MEDIUMACCURACY:
                 // Low accuracy after plateau during repolarization and rest
                 if (aptime >= LOWACCURACYAPTIME)
                 {
                     setAccuracy(LOWACCURACY);
                 }
                 break;
            default:
                 // Low accuracy remains until depolarization
                 break;
        }
    }

    // Update accuracy for stimulation nodes
    Membrane::updateAccuracy(mempot,time);
}


// Override method to update membrane state and ion currents
// Updated membrane current will be returned
// Input : membrane potential in mV
// Input : stimulus current in pA/pF or microA/cm2
// Input : simulation time step in microseconds
// Output: membrane current in pA/pF or microA/cm2
double MembranePriebeBeuckelmann::updateIonCurrents 
                        (double Vmem, double Istim, Time timestep) 
{
    // Equilibrium potentials
    double E_Ca;       // Equilibrium potential for Ca+

    // Declaration of Priebe-Beuckelmann model help variables
    double deltaT;     // Update time step in milliseconds
    double alpha;      // Forward rate constant for gating variable
    double beta;       // Backward rate constant for gating variable
    double tau;        // Time constant for gating variable
    double inf;        // Steady-state relation for gating variable
    double f_Ca;       // Ca2+ dependent inactivation factor for I_Ca
    double rik;        // Inward-rectification factor of I_Kr
    double f_NaK;      // Voltage-dependence parameter for Na+ - K+ pump
    double g_NaK;      // Maximum for I_NaK
    double f_NaCa;     // Variable for Na+ / Ca2+ exchanger current
    double g_NaCa;     // Maximum for I_NaCa
    // double G_rel;      // Rate constant of Ca2+ release from JSR
    // double rel_time;   // time of CICR (DEBUG: How to compute rel_time?)

    // Update action potential time
    aptime += timestep;

    // Update time step in milliseconds
    deltaT = 0.001 * timestep;

    // Compute equilibrium potential for Ca2+
    E_Ca = ((R * T) / (2.0 * F)) * log (Ca_o / Ca_i);

    // Update activation gating variable m for I_Na
    if (Vmem == -47.13) 
    {
        alpha = 3.2;
    }
    else 
    {
        alpha = 0.32 * ((Vmem + 47.13) / (1 - exp(-0.1 * (Vmem + 47.13))));
    }
    beta = 0.08 * exp(-Vmem / 11);
    tau  = 1 / (alpha + beta);
    inf  = alpha * tau;
    m    = inf + (m - inf) * exp(-(deltaT/tau));

    // Update fast inactivation gating variable h for I_Na
    if (Vmem < -40)
    {
        alpha = 0.135 * exp(-(Vmem + 80) / 6.8);
        beta  = 3.56 * exp(0.079 * Vmem) + 3.1e05 * exp(0.35 * Vmem);
    }
    else
    {
        alpha = 0.0;
        beta  = 1 / (0.13 * (1 + exp(-(Vmem + 10.66) / 11.1)));
    }
    tau  = 1 / (alpha + beta);
    inf  = alpha * tau;
    h    = inf + (h - inf) * exp(-(deltaT/tau));
    
    // Update slow inactivation gating variable j for I_Na
    if (Vmem < -40)
    {
        alpha = 
           (-127140 * exp(0.2444 * Vmem) - 3.474e-05 * exp(-0.04391 * Vmem)) *
           ((Vmem + 37.78) / (1 + exp(0.311 * (Vmem + 79.23))));
        beta = 
           0.1212 * 
           (exp(-0.01052 * Vmem) / (1 + exp(-0.1378 * (Vmem + 40.14))));
    }
    else
    {
        alpha = 0.0;
        beta = 0.3 * (exp(-2.535e-07 * Vmem) / (1 + exp(-0.1 * (Vmem + 32))));
    }
    tau  = 1 / (alpha + beta);
    inf  = alpha * tau;
    j    = inf + (j - inf) * exp(-(deltaT/tau));

    // Update fast inward Na+ current
    I_Na = g_Na * m*m*m * h * j * (Vmem - E_Na);

    // Update activation gating variable d for I_Ca
    alpha = (14.98 / (16.68 * sqrt2pi)) *
             exp(-0.5 * ((Vmem - 22.36)/16.68) * ((Vmem - 22.36)/16.68));
    beta  = 0.1471 - (5.3 / (14.93 * sqrt2pi)) *
             exp(-0.5 * ((Vmem - 6.27)/14.93) * ((Vmem - 6.27)/14.93));
    tau   = 1 / (alpha + beta);
    inf   = alpha * tau;
    d     = inf + (d - inf) * exp(-(deltaT/tau));

    // Update inactivation variable f for I_Ca
    alpha = 6.87e-03 / (1 + exp(-(6.1546 - Vmem)/6.12));
    beta  = (0.069 * exp(-0.11 * (Vmem + 9.825)) + 0.011) /
            (1 + exp(-0.278 * (Vmem + 9.825))) + 5.75e-04;
    tau   = 1 / (alpha + beta);
    inf   = alpha * tau;
    f     = inf + (f - inf) * exp(-(deltaT/tau));

    // Update Ca2+ dependent inactivation factor f_Ca for I_Ca
    f_Ca = 1.0 / (1.0 + (Ca_i/K_Ca));

    // Update slow inward Ca2+ current
    I_Ca = g_Ca * d * f * f_Ca * (Vmem - E_Ca);

    // Update activation gating variable r for I_to
    alpha = (0.5266 * exp(-0.0166 * (Vmem - 42.2912))) /
            (1 + exp(-0.0943 * (Vmem - 42.2912)));
    beta  = (5.186e-05 * Vmem + 0.5149 * exp(-0.1344 * (Vmem - 5.0027))) /
            (1 + exp(-0.1348 * (Vmem - 5.186e-05)));
    tau   = 1 / (alpha + beta);
    inf   = alpha * tau;
    r     = inf + (r - inf) * exp(-(deltaT/tau));

    // Update inactivation gating variable t for I_to
    alpha = (5.612e-05*Vmem + 0.0721 * exp(-0.173 * (Vmem + 34.2531))) /
            (1 + exp(-0.1732 * (Vmem + 34.2531)));
    beta  = (1.215e-04*Vmem + 0.0767 * exp(-1.66e-09 * (Vmem + 34.0235))) /
            (1 + exp(-0.1604 * (Vmem + 34.0235)));
    tau   = 1 / (alpha + beta);
    inf   = alpha * tau;
    t     = inf + (t - inf) * exp(-(deltaT/tau));

    // Update transient outward K+ current
    // Distinguish between non-failing and heart failure
    if (getMembraneType() == MEM_PRIEBE_BEUCKELMANN)
    {
        // Update transient outward K+ current (non-failing)
        I_to = g_to_nonf * r * t * (Vmem - E_to);
    }
    else
    {
        // Update transient outward K+ current (heart failure)
        I_to = g_to_fail * r * t * (Vmem - E_to);
    }

    // Update activation gating variable X_s for I_Ks
    alpha = 3.0e-03  / (1 + exp(( 7.44 - (Vmem + 10))/ 14.32));
    beta  = 5.87e-03 / (1 + exp((-5.95 - (Vmem + 10))/-15.82));
    tau   = 1 / (alpha + beta);
    inf   = alpha * tau;
    X_s   = inf + (X_s - inf) * exp(-(deltaT/tau));

    // Update slowly activating delayed rectifier K+ current
    I_Ks = g_Ks * X_s*X_s * (Vmem - E_K);

    // Update activation gating variable X_r for I_Kr
    alpha = (0.005 * exp(5.266e-04 * (Vmem + 4.067))) /
            (1 + exp(-0.1262 * (Vmem + 4.067)));
    beta  = (0.016 * exp(1.6e-03 * (Vmem + 65.66))) /
            (1 + exp(0.0783 * (Vmem + 65.66)));
    tau   = 1 / (alpha + beta);
    inf   = alpha * tau;
    X_r   = inf + (X_r - inf) * exp(-(deltaT/tau));

    // Compute inward-rectification factor of I_Kr
    rik = 1 / (1 + exp((Vmem + 26)/23));

    // Update rapidly activating delayed rectifier K+ current
    I_Kr = g_Kr * X_r * rik * (Vmem - E_K);

    // Compute inactivation gate of inward rectifier K+ current
    alpha = 0.1 / (1 + exp(0.06 * (Vmem - E_K - 200)));
    beta  = (3 * exp(2e-04 * (Vmem - E_K + 100)) +
             exp(0.1 * (Vmem - E_K - 10))) /
            (1 + exp(-0.5 * (Vmem - E_K)));
    tau   = 1 / (alpha + beta);
    inf   = alpha * tau;

    // Update inward rectifier K+ current
    // Distinguish between non-failing and heart failure
    if (getMembraneType() == MEM_PRIEBE_BEUCKELMANN)
    {
        // Update inward rectifier K+ current (non-failing)
        I_K1  = g_K1_nonf * inf * (Vmem - E_K);
    }
    else
    {
        // Update inward rectifier K+ current (heart failure)
        I_K1  = g_K1_fail * inf * (Vmem - E_K);
    }

    // Update background currents and determine maxima for exchanger currents
    // Distinguish between non-failing and heart failure
    if (getMembraneType() == MEM_PRIEBE_BEUCKELMANN)
    {
        // Update Ca2+ background current (non-failing)
        I_Cab = g_Cab_nonf * (Vmem - E_Ca);

        // Update Na+ background current (non-failing)
        I_Nab = g_Nab_nonf * (Vmem - E_Na);

        // Determine maxima for exchanger currents
        g_NaK  = g_NaK_nonf;
        g_NaCa = g_NaCa_nonf;
    }
    else
    {
        // Update Ca2+ background current (heart failure)
        I_Cab = g_Cab_fail * (Vmem - E_Ca);

        // Update Na+ background current (heart failure)
        I_Nab = g_Nab_fail * (Vmem - E_Na);

        // Determine maxima for exchanger currents
        g_NaK  = g_NaK_fail;
        g_NaCa = g_NaCa_fail;
    }

    // Compute voltage-dependence parameter of I_NaK
    f_NaK = 1 / (1 + 0.1245 * exp(-0.1 * Vmem * (F/(R*T))) +
                 0.0365 * sigma * exp(-Vmem * (F/(R*T))));

    // Update Na+ - K+ pump current
    I_NaK = g_NaK * f_NaK * f_NaK_const;

    // Update Na+ / Ca2+ exchanger current
    f_NaCa = (1 / (82.5*82.5*82.5 + Na_o*Na_o*Na_o)) * (1 / (1.38 + Ca_o)) *
             (1 / (1 + 0.1 * exp(-0.65 * Vmem * (F/(R*T))))) *
             (Na_i*Na_i*Na_i * Ca_o * exp(0.35 * Vmem * (F/(R*T))) -
              Na_o*Na_o*Na_o * Ca_i * exp(-0.65 * Vmem * (F/(R*T))));
    I_NaCa = g_NaCa * f_NaCa;

    // Compute CICR of JSR component 
    /*--------------------------------------------------+
    | When calcium overload = 0, use:                   |
    | G_rel = G_rel_max                                 |
    |       * ((delta_Ca_i2 - delta_Ca_ith) /           |
    |          ((K_mrel + delta_Ca_i2) - delta_Ca_ith)) |
    |       * (1.0 - exp(-(rel_time / tau_on))          |
    |       * exp(-(rel_time / tau_off);                |
    | tau_on = tau_off = 4 ms                           |
    +--------------------------------------------------*/

    /*-------------- DEBUG LEAVE OUT -------------------------------
    // Determine time of CICR in ms (DEBUG: How to compute rel_time?)
    rel_time = aptime / 1000.0;

    // Compute Ca2+ release current from the JSR
    // Assume calcium overload != 0
    G_rel = G_rel_max * (Ca_JSR - Ca_i) *
            (1.0 - exp(-(rel_time / 4.0))) * exp(-(rel_time / 4.0));
    I_rel = G_rel * (Ca_JSR - Ca_i);

    // Compute Ca2+ uptake and leak current by the NSR
    // Distinguish between non-failing and heart failure
    if (getMembraneType() == MEM_PRIEBE_BEUCKELMANN)
    {
        // Compute Ca2+ uptake current by the NSR
        I_up = g_up_nonf * (Ca_i / (Ca_i + K_mup));

        // Compute Ca2+ leakage current by the NSR
        I_leak = K_leak_nonf * Ca_NSR;
    }
    else
    {
        // Compute Ca2+ uptake current by the NSR
        I_up = g_up_fail * (Ca_i / (Ca_i + K_mup));

        // Compute Ca2+ leakage current by the NSR
        I_leak = K_leak_fail * Ca_NSR;
    }

    // Compute transfer current from NSR to JSR
    I_tr = (Ca_NSR - Ca_JSR) / 180;

    // Update Ca2+ NSR concentration
    Ca_NSR -= deltaT * ((I_leak + I_tr) - I_up);

    // Update Ca2+ JSR concentration
    Ca_JSR -= deltaT * (I_rel - I_tr * (V_NSR / V_JSR));

    // Update intracellular Ca2+ concentration
    Ca_i += deltaT * 
         (((I_Ca + I_Cab) - I_NaCa) * (A_cap / (2.0 * V_myo * F)) +
          I_rel * (V_JSR / V_myo) + (I_leak - I_up) * (V_NSR / V_myo));
    ----------------------------------------------------------------*/

    // Set intracellular calcium concentration (mM)
    setCalciumConcentration(Ca_i);

    // Compute total ionic current
    I_ion = I_Na + I_Ca + I_to + I_Ks + I_Kr + I_K1 +
            I_Cab + I_Nab + I_NaK + I_NaCa;

    // Return total ionic current (in pA/pF or microA/cm2)
	// Add stimulus current
    return (I_ion + Istim);
}


// Override method to copy state from other membrane
void MembranePriebeBeuckelmann::copyState (Membrane *membrane)
{
    // Check membrane type
    if (membrane->getMembraneType() == getMembraneType())
    {
        // Copy specific membrane state
        copyState((MembranePriebeBeuckelmann*) membrane);
    }
    else
    {
        // Copy generic membrane state
        Membrane::copyState (membrane);
    }
}


// Method to copy state from other Priebe-Beuckelmann membrane
void MembranePriebeBeuckelmann::copyState (MembranePriebeBeuckelmann *membrane)
{
    // Copy generic state from other membrane
    Membrane::copyState (membrane);

    // Copy action potential time from other membrane
    aptime = membrane->aptime;

    // Copy ionic membrane currents of the Priebe-Beuckelmann model
    I_Na   = membrane->I_Na;     // Fast inward Na+ current
    I_Ca   = membrane->I_Ca;     // Slow inward Ca2+ current
    I_to   = membrane->I_to;     // Transient outward K+ current
    I_Ks   = membrane->I_Ks;     // Slowly act delayed rectifier K+ current
    I_Kr   = membrane->I_Kr;     // Rapidly act delayed rectifier K+ current
    I_K1   = membrane->I_K1;     // Inward rectifier K+ current
    I_Cab  = membrane->I_Cab;    // Ca2+ background current
    I_Nab  = membrane->I_Nab;    // Na+ background current
    I_NaK  = membrane->I_NaK;    // Na+ - K+ pump current
    I_NaCa = membrane->I_NaCa;   // Na+ / Ca2+ exchanger current
    I_ion  = membrane->I_ion;    // Total ionic current

    // Copy Ca2+ related currents of the Priebe-Beuckelmann model
    I_rel  = membrane->I_rel;    // Ca2+ release current from the JSR
    I_up   = membrane->I_up;     // Ca2+ uptake current by the NSR
    I_leak = membrane->I_leak;   // Ca2+ leak current by the NSR
    I_tr   = membrane->I_tr;     // Transfer current from NSR to JSR

    // Copy state variables of the Priebe-Beuckelmann model
    m      = membrane->m;        // Activation gating variable for I_Na
    h      = membrane->h;        // Fast inactivation gating variable for I_Na
    j      = membrane->j;        // Slow inactivation gating variable for I_Na
    d      = membrane->d;        // Activation gating variable for I_Ca
    f      = membrane->f;        // Inactivation gating variable for I_Ca
    r      = membrane->r;        // Activation gating variable for I_to
    t      = membrane->t;        // Inactivation gating variable for I_to
    X_s    = membrane->X_s;      // Activation gating variable for I_Ks
    X_r    = membrane->X_r;      // Activation gating variable for I_Kr
    Ca_i   = membrane->Ca_i;     // Intracellular concentration of Ca2+
    Ca_NSR = membrane->Ca_NSR;   // Ca2+ concentration in NSR
    Ca_JSR = membrane->Ca_JSR;   // Ca2+ concentration in JSR
}


// Override method to print state
void MembranePriebeBeuckelmann::print()
{
    // Print membrane state
    Membrane::print();

    // Print action potential time
    cout << "Action potential time : " << aptime << "\n";

    // Print ionic membrane currents of the Priebe-Beuckelmann model
    cout << "I_Na   = " << I_Na   << "\n";
    cout << "I_Ca   = " << I_Ca   << "\n";
    cout << "I_to   = " << I_to   << "\n";
    cout << "I_Ks   = " << I_Ks   << "\n";
    cout << "I_Kr   = " << I_Kr   << "\n";
    cout << "I_K1   = " << I_K1   << "\n";
    cout << "I_Cab  = " << I_Cab  << "\n";
    cout << "I_Nab  = " << I_Nab  << "\n";
    cout << "I_NaK  = " << I_NaK  << "\n";
    cout << "I_NaCa = " << I_NaCa << "\n";
    cout << "I_ion  = " << I_ion  << "\n";

    // Print Ca2+ related currents of the Priebe-Beuckelmann model
    cout << "I_rel  = " << I_rel  << "\n";
    cout << "I_up   = " << I_up   << "\n";
    cout << "I_leak = " << I_leak << "\n";
    cout << "I_tr   = " << I_tr   << "\n";

    // Print Ca2+ concentrations of the Priebe-Beuckelmann model
    cout << "Ca_i   = " << Ca_i   << "\n";
    cout << "Ca_NSR = " << Ca_i   << "\n";
    cout << "Ca_JSR = " << Ca_i   << "\n";
}

// Override method to write membrane information to file
void MembranePriebeBeuckelmann::writeInfo (ostream *file)
{
    // Write membrane information to file
    *file << "% Human ventricular membrane behaviour (Priebe-Beuckelmann)\n";
    *file << "% Membrane state information:\n";
    *file << "%     1. Fast inward Na+ current (I_Na)\n";
    *file << "%     2. Slow inward Ca2+ current (I_Ca)\n";
    *file << "%     3. Transient outward K+ current (I_to)\n";
    *file << "%     4. Slowly activating delayed rectifier K+ current ";
    *file << "(I_Ks)\n";
    *file << "%     5. Rapidly activating delayed rectifier K+ current ";
    *file << "(I_Kr)\n";
    *file << "%     6. Inward rectifier K+ current (I_K1)\n";
    *file << "%     7. Ca2+ background current (I_Cab)\n";
    *file << "%     8. Na+ background current (I_Nab)\n";
    *file << "%     9. Na+ - K+ pump current (I_NaK)\n";
    *file << "%    10. Na+ / Ca2+ exchanger current (I_NaCa)\n";
    *file << "%    11. Total ionic current (I_ion)\n";
    *file << "%    12. Ca2+ release current from the JSR (I_rel)\n";
    *file << "%    13. Ca2+ uptake current by the NSR (I_up)\n";
    *file << "%    14. Ca2+ leak current by the NSR (I_leak)\n";
    *file << "%    15. Transfer current from NSR to JSR (I_tr)\n";
    *file << "%    16. Intracellular concentration of Ca2+ (Ca_i)\n";
    *file << "%    17. Ca2+ concentration in NSR (Ca_NSR)\n";
    *file << "%    18. Ca2+ concentration in JSR (Ca_JSR)\n";
    *file << "%    19. Action potential time (microseconds)\n";
}


// Override method to write membrane state to file
void MembranePriebeBeuckelmann::writeState (ostream *file)
{
    // Write membrane state to file
    Membrane::writeState (file);

    // Write ionic currents of Priebe-Beuckelmann model to file
    *file << I_Na   << "\t" << I_Ca   << "\t";
    *file << I_to   << "\t" << I_Ks   << "\t";
    *file << I_Kr   << "\t" << I_K1   << "\t";
    *file << I_Cab  << "\t" << I_Nab  << "\t";
    *file << I_NaK  << "\t" << I_NaCa << "\t";
    *file << I_ion  << "\t";

    // Write Ca2+ related currents to file
    *file << I_rel  << "\t" << I_up << "\t";
    *file << I_leak << "\t" << I_tr << "\t";

    // Write Ca2+ concentrations to file
    *file << Ca_i << "\t" << Ca_NSR << "\t" << Ca_JSR << "\t";

    // Write action potential time to file
    *file << aptime << "\t";
}


// Override method to write entire membrane state to log file
void MembranePriebeBeuckelmann::writeLogFile (ostream *file)
{
    // Write membrane state to file
    Membrane::writeLogFile (file);

    // Write action potential time to file
    *file << aptime << "\t";

    // Write ionic currents of the Priebe-Beuckelmann model to file
    *file << I_Na   << "\t" << I_Ca   << "\t";
    *file << I_to   << "\t" << I_Ks   << "\t";
    *file << I_Kr   << "\t" << I_K1   << "\t";
    *file << I_Cab  << "\t" << I_Nab  << "\t";
    *file << I_NaK  << "\t" << I_NaCa << "\t";
    *file << I_ion  << "\t";

    // Write Ca2+ related currents to file
    *file << I_rel  << "\t" << I_up << "\t";
    *file << I_leak << "\t" << I_tr << "\t";

    // Write Ca2+ concentrations to file
    *file << Ca_i << "\t" << Ca_NSR << "\t" << Ca_JSR << "\t";

    // Write state variables of the Priebe-Beuckelmann model to file
    *file << m << "\t" << h   << "\t" << j   << "\t";
    *file << d << "\t" << f   << "\t" << r   << "\t";
    *file << t << "\t" << X_s << "\t" << X_r << "\t";
}


// Override method to read entire membrane state from log file
void MembranePriebeBeuckelmann::readLogFile (Scanner *scanner)
{
    // Read membrane state from file
    Membrane::readLogFile (scanner);

    // Read action potential time from file
    aptime = (Time) scanner->expectInt();

    // Read ionic membrane currents of the Priebe-Beuckelmann model from file
    I_Na   = scanner->expectDouble();
    I_Ca   = scanner->expectDouble();
    I_to   = scanner->expectDouble();
    I_Ks   = scanner->expectDouble();
    I_Kr   = scanner->expectDouble();
    I_K1   = scanner->expectDouble();
    I_Cab  = scanner->expectDouble();
    I_Nab  = scanner->expectDouble();
    I_NaK  = scanner->expectDouble();
    I_NaCa = scanner->expectDouble();
    I_ion  = scanner->expectDouble();

    // Read Ca2+ related currents from file
    I_rel  = scanner->expectDouble();
    I_up   = scanner->expectDouble();
    I_leak = scanner->expectDouble();
    I_tr   = scanner->expectDouble();
    
    // Read Ca2+ concentrations from file
    Ca_i   = scanner->expectDouble();
    Ca_NSR = scanner->expectDouble();
    Ca_JSR = scanner->expectDouble();

    // Read state variables of the Priebe-Beuckelmann model from file
    m      = scanner->expectDouble();
    h      = scanner->expectDouble();
    j      = scanner->expectDouble();
    d      = scanner->expectDouble();
    f      = scanner->expectDouble();
    r      = scanner->expectDouble();
    t      = scanner->expectDouble();
    X_s    = scanner->expectDouble();
    X_r    = scanner->expectDouble();
}
