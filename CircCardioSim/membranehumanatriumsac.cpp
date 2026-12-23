#include <iostream>
#include <cmath>
#include "settings.h"
#include "error.h"
#include "scanner.h"
#include "membranehumanatriumsac.h"

/*---------------------------------------------------------------+
| Class: MembraneHumanAtriumSac                                  |
| Membrane behaviour for the human atrial action potential       |
| extended with stretch-activated current.                       |
| Inherits from Membrane class.                                  |
|                                                                |
| Membrane capacitance    : 100 pF                               |
| Length of atrium cell   : 100 micrometer                       |
| Diameter of atrium cell :  16 micrometer                       |
|                                                                |
| Literature:                                                    |
| Ionic mechanisms underlying human atrial action potential      |
| properties: insights from a mathematical model                 |
| Marc Courtemanche, Rafael J. Ramirez, and Stanley Nattel       |
| Am. J. Physiol. 275 (Heart Circ. Physiol. 44): H301-H321, 1998 |
|                                                                |
| Remarks with respect to the model described in the paper:      |
| 1. Computation of I_bK is not described in paper.              |
|    We have chosen I_bK = 0.0.                                  |
| 2. It is unclear what the Ca2+ buffers are used for.           |
|    They do not contribute to the calculation.                  |
|                                                                |
| Nico Kuijpers, August 25, 2005                                 |
| Eindhoven University of Technology                             |
|                                                                |
| Static method setMaxInaConductance() implemented               |
| Nico Kuijpers, May 10, 2007                                    |
|                                                                |
| Static method setMaxItoConductance() implemented               |
| Static method setMaxICaLConductance() implemented              |
| Nico Kuijpers, June 25, 2007                                   |
+---------------------------------------------------------------*/


// Definition of relative permeabilities for stretch-activated current
double MembraneHumanAtriumSac::P_sac_Na = ISAC_PERMEABILITY_NA;
double MembraneHumanAtriumSac::P_sac_K  = ISAC_PERMEABILITY_K;
double MembraneHumanAtriumSac::P_sac_Ca = ISAC_PERMEABILITY_CA;

// Definition of reversal potential for stretch-activated current
double MembraneHumanAtriumSac::V_sac_rev = ISAC_REVERSALPOTENTIAL;

// Definition of maximum conductance for I_Na (default value is 7.8 nS/pF)
double MembraneHumanAtriumSac::g_Na = MAXINACONDUCTANCE;

// Definition of maximum conductance for I_to (default value is 0.1652 nS/pF)
double MembraneHumanAtriumSac::g_to = MAXITOCONDUCTANCE;

// Definition of maximum conductance for I_Ca,L (default value is 0.1238 nS/pF)
double MembraneHumanAtriumSac::g_CaL = MAXICALCONDUCTANCE;

// Definition of maximum conductance for I_K1 (default value is 0.09 nS/pF)
double MembraneHumanAtriumSac::g_K1 = MAXIKONECONDUCTANCE;

// Constants for the human atrial action potential model
const double MembraneHumanAtriumSac::R          = 8.3143;   // Gas constant (J / (K mol))
const double MembraneHumanAtriumSac::T          = 310;      // Temperature (K)
const double MembraneHumanAtriumSac::F          = 96.4867;  // Faraday constant (C/mmol)
const double MembraneHumanAtriumSac::C_m        = 100;      // Membrane capacitance (pF)
const double MembraneHumanAtriumSac::V_cell     = 20100;    // Cell volume (microm3)
const double MembraneHumanAtriumSac::V_i        = 13668;    // Intracellular vol (microm3)
const double MembraneHumanAtriumSac::V_up       = 1109.52;  // SR uptake comp vol (microm3)
const double MembraneHumanAtriumSac::V_rel      = 96.48;    // SR release comp vol (microm3)
const double MembraneHumanAtriumSac::K_o        = 5.4;      // Extracellular K+ conc (mM)
const double MembraneHumanAtriumSac::Na_o       = 140;      // Extracellular Na+ conc (mM)
const double MembraneHumanAtriumSac::Ca_o       = 1.8;      // Extracellular Ca2+ conc (mM)
const double MembraneHumanAtriumSac::g_Kr       = 0.0294;   // Max I_Kr conductance (nS/pF)
const double MembraneHumanAtriumSac::g_Ks       = 0.129;    // Max I_ks conductance (nS/pF)
const double MembraneHumanAtriumSac::g_bCa      = 0.00113;  // Max I_bCa conductance (nS/pF)
const double MembraneHumanAtriumSac::g_bNa      = 0.000674; // Max I_bNa conductance (nS/pF)
const double MembraneHumanAtriumSac::I_NaK_max  = 0.60;     // Maximal I_NaK (pA/pF)
const double MembraneHumanAtriumSac::I_NaCa_max = 1600;     // Maximal I_NaCa (pA/pF)
const double MembraneHumanAtriumSac::I_pCa_max  = 0.275;    // Maximal I_pCa (pA/pF)
const double MembraneHumanAtriumSac::I_up_max   = 0.005;    // Maximal I_up (mM/ms)
const double MembraneHumanAtriumSac::K_Q10      = 3;        // Temp scaling for I_Kur, I_to
const double MembraneHumanAtriumSac::gamma      = 0.35;     // Voltage dependent par I_NaCa
const double MembraneHumanAtriumSac::K_mNa_i    = 10;       // Na+ half sat const I_NaK (mM)
const double MembraneHumanAtriumSac::K_mK_o     = 1.5;      // K+ half sat const I_NaK (mM)
const double MembraneHumanAtriumSac::K_mNa      = 87.5;     // Na+ half sat const I_NaCa (mM)
const double MembraneHumanAtriumSac::K_mCa      = 1.38;     // Ca2+ halfsat const I_NaCa (mM)
const double MembraneHumanAtriumSac::k_sat      = 0.1;      // Saturation factor for I_NaCa
const double MembraneHumanAtriumSac::k_rel      = 30;       // Max release rate I_rel (ms-1)
const double MembraneHumanAtriumSac::K_up       = 0.00092;  // Ca2+ half sat const I_up (mM)
const double MembraneHumanAtriumSac::Ca_up_max  = 15;       // Max Ca2+ conc uptake comp (mM)
const double MembraneHumanAtriumSac::Cmdn_max   = 0.05;     // Total calmodulin conc (mM)
const double MembraneHumanAtriumSac::Trpn_max   = 0.07;     // Total troponin conc (mM)
const double MembraneHumanAtriumSac::Csqn_max   = 10;       // Total calsequestrin conc (mM)
const double MembraneHumanAtriumSac::K_mCmdn    = 0.00238;  // Ca2+ int half sat calm (mM)
const double MembraneHumanAtriumSac::K_mTrpn    = 0.0005;   // Ca2+ int half sat trop (mM)
const double MembraneHumanAtriumSac::K_mCsqn    = 0.8;      // Ca2+ rel half sat I_up (mM)

// Constants for stretch-activated current
const double MembraneHumanAtriumSac::K_sac      = 100.0;    // Equilibrium constant
const double MembraneHumanAtriumSac::alpha_sac  = 3.0;      // Stretch sensitivity
const double MembraneHumanAtriumSac::min_sl_sac = 1.78;     // Minimum sarcomere length

// Ion valences
const int MembraneHumanAtriumSac::z_Na = 1;     // Na+ valence
const int MembraneHumanAtriumSac::z_K  = 1;     // K+ valence
const int MembraneHumanAtriumSac::z_Ca = 2;     // Ca2+ valence

// DEBUG: How to compute I_bK to update intracellular K+ concentration ??
const double MembraneHumanAtriumSac::I_bK = 0.0;      // Unknown background K+ current


// Constructor
MembraneHumanAtriumSac::MembraneHumanAtriumSac(double conductance) 
{
    // Default initialization
    initialize();

    // Set membrane type to Human Atrial AP Model extended with
    // stretch-activated current
    setMembraneType(MEM_HUMAN_ATRIUM_SAC);

    // Initialize action potential time (last AP was one second before)
    aptime = INITAPTIME;

    // Initialize state variables of human atrial AP model
    V_rest    = -8.12e01;  // Resting membrane potential
    h         = 9.65e-01;  // Fast inactivation gating variable for I_Na
    d         = 1.37e-04;  // Activation gating variable for I_CaL
    x_r       = 3.29e-05;  // Activation gating variable for I_Kur
    Na_i      = 1.12e01;   // Intracellular concentration of Na+
    K_i       = 1.39e02;   // Intracellular concentration of K+
    Ca_rel    = 1.49;      // Ca2+ concentration in release compartment
    o_i       = 9.99e-01;  // Inactivation gating variable for I_to
    u_i       = 9.99e-01;  // Inactivation gating variable for I_Kur
    Cmdn_Ca_i = 2.05e-03;  // Intracellular concentration of calmodulin Ca2+
    Csqn_Ca_i = 6.51;      // Intracellular concentration of calsequestrin Ca2+
    v         = 1.00;      // Ca2+ flux-dependent inactivation gating var I_rel
    m         = 2.91e-03;  // Activation gating variable for I_Na
    j         = 9.78e-01;  // Slow inactivation gating variable for I_Na
    f         = 9.99e-01;  // Voltage-dependent inactivation gating var I_CaL
    x_s       = 1.87e-02;  // Activation gating variable for I_Ks
    Ca_i      = 1.02e-04;  // Intracellular concentration of Ca2+
    Ca_up     = 1.49;      // Ca2+ concentration in uptake compartment
    o_a       = 3.04e-02;  // Activation gating variable for I_to
    u_a       = 4.96e-03;  // Activation gating varialbe for I_Kur
    f_Ca      = 7.75e-01;  // Ca2+ dependent inactivation gating var for I_CaL
    Trpn_Ca_i = 1.18e-02;  // Intracellular concentration of troponin Ca2+
    u         = 0.00;      // Activation gating variable for I_rel
    w         = 9.99e-01;  // Voltage-dependent inactivation gating var I_rel

    // Initialize state variables for stretch-activated current
    G_sac            = conductance; // Set maximum I_sac conductance
    stretch          = 1.0;         // Initial stretch
    sarcomere_length = min_sl_sac;  // Minimum sarcomere length

    // Initialize ionic membrane currents of human atrial AP model
    I_Na     = 0.0;   // Fast inward Na+ current
    I_K1     = 0.0;   // Inward rectifier K+ current
    I_to     = 0.0;   // Transient outward K+ current
    I_Kur    = 0.0;   // Ultrarapid delayed rectifier K+ current
    I_Kr     = 0.0;   // Rapid delayed outward rectifier K+ current
    I_Ks     = 0.0;   // Slow delayed outward rectifier K+ current
    I_CaL    = 0.0;   // L-type inward Ca2+ current
    I_pCa    = 0.0;   // Sarcoplasmic Ca2+ pump current
    I_NaK    = 0.0;   // Na+ - K+ pump current
    I_NaCa   = 0.0;   // Na+ / Ca2+ exchanger current
    I_bNa    = 0.0;   // Background Na+ current
    I_bCa    = 0.0;   // Background Ca2+ current
    I_sac_Na = 0.0;   // Sodium component of stretch-activated current
    I_sac_K  = 0.0;   // Potassium component of stretch-activated current
    I_sac_Ca = 0.0;   // Calcium component of stretch-activated current
    I_ion    = 0.0;   // Total ionic current

    // Initialize Ca2+ related currents
    Fn        = 0.0;   // Sarcoplasmic Ca2+ flux signal for I_rel
    I_rel     = 0.0;   // Ca2+ release current from the JSR
    I_tr      = 0.0;   // Transfer current from NSR to JSR
    I_up      = 0.0;   // Ca2+ uptake current by the NSR
    I_up_leak = 0.0;   // Ca2+ leak current by the NSR

    // Initialize intracellular calcium concentration (mM)
    setCalciumConcentration(Ca_i);
}


// Destructor
MembraneHumanAtriumSac::~MembraneHumanAtriumSac() 
{
    // Nothing
}


// Override method to set stretch for stretch-activated current
void MembraneHumanAtriumSac::setStretch (double value)
{
    // Set stretch
    stretch = value;
}


// Override method to set sarcomere length for stretch-activated current
void MembraneHumanAtriumSac::setSarcomereLength (double value)
{
    // Set sarcomere length
    sarcomere_length = value;
}


// Static method to set permeabilities of I_sac
void MembraneHumanAtriumSac::setIsacPermeabilities 
                             (double P_Na, double P_K, double P_Ca)
{
    // Declaration of variables to compute reversal potential
    double Na_i_rest, K_i_rest, Ca_i_rest;  // Resting intracellular ion conc
    double A, B, C, D, x1, x2;              // Help variables

    // Consistency check: sum of permeabilities must be one
    if (P_Na + P_K + P_Ca != 1.0)
    {
        // Error message
        cerr << "ERROR: Sum of I_sac permeabilities must be one\n";

        // DEBUG
        cerr << " P_Na = " << P_Na;
        cerr << " P_K = " << P_K;
        cerr << " P_Ca = " << P_Ca;
        cerr << " sum = " << (P_Na + P_K + P_Ca) << "\n";

        // Error: invalid parameter
        throw Error (ERR_PARAMETER);
    }

    // Set relative permeabilities for stretch-activated current
    P_sac_Na = P_Na;  // Relative permeability to Na+
    P_sac_K  = P_K;   // Relative permeability to K+
    P_sac_Ca = P_Ca;  // Relative permeability to Ca2+

    // Define intracellular concentrations of Na+, K+ and Ca2+ during rest
    Na_i_rest = 1.12e01;   // Intracellular concentration of Na+ (mM)
    K_i_rest  = 1.39e02;   // Intracellular concentration of K+ (mM)
    Ca_i_rest = 1.02e-04;  // Intracellular concentration of Ca2+ (mM)

    // Compute reversal potential for stretch-activated current
    A = -P_sac_K * K_o - P_sac_Na * Na_o - 4 * P_sac_Ca * Ca_o;
    B =  P_sac_K * (K_i_rest - K_o) + P_sac_Na * (Na_i_rest - Na_o);
    C =  P_sac_K * K_i_rest + P_sac_Na * Na_i_rest + 4 * P_sac_Ca * Ca_i_rest;
    D =  B*B - 4*A*C;

    // Check whether A*x^2 + B*x + C = 0 can be solved
    if (D < 0.0)
    {
        // No reversal potential defined
        cerr << "WARNING: No reversal potential for I_sac!\n";

        // Set reversal potential to 0 mV
        V_sac_rev = 0.0;
    }
    else
    {
        // Solve A*x^2 + B*x + C = 0
        x1 = (-B + sqrt(D)) / (2*A);
        x2 = (-B - sqrt(D)) / (2*A);

        // Compute reversal potential
        if (x1 > 0)
        {
            V_sac_rev = -((R*T)/F) * log(x1);
        }
        else if (x2 > 0)
        {
            V_sac_rev = -((R*T)/F) * log(x2);
        }
        else
        {
            // No reversal potential defined
            cerr << "WARNING: No reversal potential for I_sac!\n";

            // Set reversal potential to 0 mV
            V_sac_rev = 0.0;
        }
    }
}


// Override method to update simulation accuracy
void MembraneHumanAtriumSac::updateAccuracy (double mempot, Time time)
{
    /*-----------------------------------------------------------+
    | Human Atrial Action Potential model requires:              |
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
double MembraneHumanAtriumSac::updateIonCurrents 
                  (double Vmem, double Istim, Time timestep) 
{
    // Equilibrium potentials
    double E_Na;       // Equilibrium potential for Na+
    double E_K;        // Equilibrium potential for K+
    double E_Ca;       // Equilibrium potential for Ca+

    // Declaration human atrium AP model help variables
    double deltaT;     // Update time step in milliseconds
    double alpha;      // Forward rate constant for gating variable
    double beta;       // Backward rate constant for gating variable
    double tau;        // Time constant for gating variable
    double inf;        // Steady-state relation for gating variable
    double B1, B2;     // Help vars to update intracellular Ca2+ concentration
    double g_Kur;      // Maximal I_Kur conductance
    double sigma;      // Na_o dependence parameter for I_NaK
    double f_NaK;      // Voltage-dependence parameter for I_NaK
    double g_sac;      // Conductance of stretch-activated current

    // Declaration of help vars to speed up computation
    double aux;

    // Update action potential time
    aptime += timestep;

    // Update time step in milliseconds
    deltaT = 0.001 * timestep;

    // Compute equilibrium potentials
    E_Na = ((R * T) / (z_Na * F)) * log (Na_o / Na_i);
    E_K  = ((R * T) / (z_K  * F)) * log (K_o  / K_i );
    E_Ca = ((R * T) / (z_Ca * F)) * log (Ca_o / Ca_i);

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

    // Update inward rectifier K+ current
    I_K1 = g_K1 * (Vmem - E_K) / (1 + exp(0.07 * (Vmem + 80)));

    // Update activation gating variable o_a for I_to
    alpha = 0.65 / (exp(-(Vmem + 10) / 8.5) + exp(-(Vmem - 30) / 59.0));
    beta  = 0.65 / (2.5 + exp((Vmem + 82) / 17.0));
    tau   = 1 / ((alpha + beta) * K_Q10);
    inf   = 1 / (1 + exp(-(Vmem + 20.47) / 17.54));
    o_a   = inf + (o_a - inf) * exp(-(deltaT/tau));

    // Update inactivation gating variable o_i for I_to
    alpha = 1 / (18.53 + exp((Vmem + 113.7) / 10.95));
    beta  = 1 / (35.56 + exp(-(Vmem + 1.26) / 7.44));
    tau   = 1 / ((alpha + beta) * K_Q10);
    inf   = 1 / (1 + exp((Vmem + 43.1) / 5.3));
    o_i   = inf + (o_i - inf) * exp(-(deltaT/tau));

    // Update transient outward K+ current
    I_to = g_to * o_a*o_a*o_a * o_i * (Vmem - E_K);

    // Update activation gating variable u_a for I_Kur
    alpha = 0.65 / (exp(-(Vmem + 10) / 8.5) + exp(-(Vmem - 30) / 59.0));
    beta  = 0.65 / (2.5 + exp((Vmem + 82) / 17.0));
    tau   = 1 / ((alpha + beta) * K_Q10);
    inf   = 1 / (1 + exp(-(Vmem + 30.3) / 9.6));
    u_a   = inf + (u_a - inf) * exp(-(deltaT/tau));

    // Update inactivation gating variable u_i for I_Kur
    alpha = 1 / (21 + exp(-(Vmem - 185) / 28));
    beta  = exp((Vmem - 158) / 16);
    tau   = 1 / ((alpha + beta) * K_Q10);
    inf   = 1 / (1 + exp((Vmem - 99.45) / 27.48));
    u_i   = inf + (u_i - inf) * exp(-(deltaT/tau));

    // Compute maximal I_Kur conductance
    g_Kur = 0.005 + (0.05 / (1 + exp(-(Vmem - 15) / 13)));

    // Update ultrarapid delayed rectifier K+ current
    I_Kur = g_Kur * u_a*u_a*u_a * u_i * (Vmem - E_K);

    // Update activation gating variable x_r for I_Kr
    alpha = 0.0003 * ((Vmem + 14.1) / (1 - exp(-(Vmem + 14.1) / 5)));
    beta  = 7.3898e-05 * ((Vmem - 3.3328) / 
                          (exp((Vmem - 3.3328) / 5.1237) - 1));
    tau   = 1 / (alpha + beta);
    inf   = 1 / (1 + exp(-(Vmem + 14.1) / 6.5));
    x_r   = inf + (x_r - inf) * exp(-(deltaT/tau));

    // Update rapid delayed outward rectifier K+ current
    I_Kr = (g_Kr * x_r * (Vmem - E_K)) / (1 + exp((Vmem + 15) / 22.4));

    // Update activation gating variable x_s for I_Ks
    alpha = 4e-05 * ((Vmem - 19.9) / (1 - exp(-(Vmem - 19.9) / 17)));
    beta  = 3.5e-05 * ((Vmem - 19.9) / (exp((Vmem - 19.9) / 9) - 1));
    tau   = 0.5 / (alpha + beta);
    inf   = 1 / sqrt(1 + exp(-(Vmem - 19.9) / 12.7));
    x_s   = inf + (x_s - inf) * exp(-(deltaT/tau));

    // Update slow delayed outward rectifier K+ current
    I_Ks = g_Ks * x_s*x_s * (Vmem - E_K);

    // Update activation gating variable d for I_CaL
    tau = (1 - exp(-(Vmem + 10) / 6.24)) /
          (0.035 * (Vmem + 10) * (1 + exp(-(Vmem + 10) / 6.24)));
    inf = 1 / (1 + exp(-(Vmem + 10) / 8));
    d   = inf + (d - inf) * exp(-(deltaT/tau));

    // Update voltage dependent inactivation gating variable f for I_CaL
    aux = -0.0337 * (Vmem + 10);
    tau = 9 / (0.0197 * exp(aux * aux) + 0.02);
    inf = 1 / (1 + exp((Vmem + 28) / 6.9));
    f   = inf + (f - inf) * exp(-(deltaT/tau));

    // Update Ca2+ dependent inactivation gating variable f_Ca for I_CaL
    tau  = 2;
    inf  = 1 / (1 + (Ca_i / 0.00035));
    f_Ca = inf + (f_Ca - inf) * exp(-(deltaT/tau));

    // Update L-type inward Ca2+ current
    I_CaL = g_CaL * d * f * f_Ca * (Vmem - 65);

    // Update sarcoplasmic Ca2+ pump current
    I_pCa = I_pCa_max * (Ca_i / (0.0005 + Ca_i));

    // Compute Na_o dependence parameter sigma for I_NaK
    // DEBUG: Note that since Na_o is constant, also sigma is constant
    sigma = (exp(Na_o / 63.7) - 1) / 7;   

    // Compute voltage-dependence parameter f_NaK for I_NaK
    f_NaK = 1 / (1 + 0.1245 * exp(-0.1 * ((F * Vmem) / (R * T))) +
                 0.0365 * sigma * exp(-(F * Vmem) / (R * T)));

    // Update Na+ - K+ pump current
    I_NaK = I_NaK_max * f_NaK * (1 / (1 + pow((K_mNa_i / Na_i),1.5))) *
            (K_o / (K_o + K_mK_o));

    // Update Na+ / Ca2+ exchanger current
    I_NaCa = ( I_NaCa_max * 
               ( exp((gamma * F * Vmem) / (R * T)) * Na_i*Na_i*Na_i * Ca_o -
                 exp(((gamma - 1) * F * Vmem) / (R * T)) * Na_o*Na_o*Na_o* Ca_i
               )
             ) /
             ( (K_mNa*K_mNa*K_mNa + Na_o*Na_o*Na_o) * (K_mCa + Ca_o) *
               (1 + k_sat * exp(((gamma - 1) * F * Vmem) / (R * T)))
             );

    // Update background Na+ current
    I_bNa = g_bNa * (Vmem - E_Na);

    // Update background Ca2+ current
    I_bCa = g_bCa * (Vmem - E_Ca);

    // Compute stretch-activated current I_sac
    /*----------------------------------------------------------
    // Use sarcomere length to compute I_sac conductance g_sac
    aux   = alpha_sac;
    g_sac = G_sac / (1 + K_sac * exp(-aux * (sarcomere_length - min_sl_sac)));
    -----------------------------------------------------------*/
    // Use stretch to compute I_sac conductance g_sac
    // Unit of G_sac is microm/s
    // Unit of I_sac would be 10-1 microA/cm2
    // Multiply g_sac with factor 0.1 to convert I_sac to microA/cm2 (pA/pF)
    aux   = alpha_sac;
    g_sac = (0.1 * G_sac) / (1 + K_sac * exp(-aux * (stretch - 1.0)));

    // Compute Na+, K+ and Ca2+ components of stretch-activated current
    if (Vmem == 0.0)
    {
        // Compute sodium component of stretch-activated current
        I_sac_Na = P_sac_Na * g_sac * z_Na * F * (Na_i - Na_o);

        // Compute potassium component of stretch-activated current
        I_sac_K  = P_sac_K * g_sac * z_K * F * (K_i - K_o);

        // Compute calcium component of stretch-activated current
        I_sac_Ca = P_sac_Ca * g_sac * z_Ca * F * (Ca_i - Ca_o);
    }
    else
    {
        // Compute sodium component of stretch-activated current
        aux      = exp(-(z_Na * F * Vmem) / (R * T));
        I_sac_Na = P_sac_Na * g_sac * ((z_Na*z_Na * F*F * Vmem) / (R * T)) *
                   ((Na_i - Na_o * aux) / (1 - aux));

        // Compute potassium component of stretch-activated current
        aux      = exp(-(z_K * F * Vmem) / (R * T));
        I_sac_K  = P_sac_K * g_sac * ((z_K*z_K * F*F * Vmem) / (R * T)) *
                   ((K_i - K_o * aux) / (1 - aux));

        // Compute calcium component of stretch-activated current
        aux      = exp(-(z_Ca * F * Vmem) / (R * T));
        I_sac_Ca = P_sac_Ca * g_sac * ((z_Ca*z_Ca * F*F * Vmem) / (R * T)) *
                   ((Ca_i - Ca_o * aux) / (1 - aux));
    }

    // Update activation gating variable u for I_rel
    tau = 0.8;
    inf = 1 / (1 + exp(-(Fn - 3.4175e-13) / 13.67e-16));
    u   = inf + (u - inf) * exp(-(deltaT/tau));

    // Update Ca2+ flux-dependent inactivation gating variable v for I_rel
    tau = 1.91 + 2.09 / (1 + exp(-(Fn - 3.4175e-13) / 13.67e-16));
    inf = 1 - 1 / (1 + exp(-(Fn - 6.835e-14) / 13.67e-16));
    v   = inf + (v - inf) * exp(-(deltaT/tau));

    // Update voltage-dependent inactivation gating variable w for I_rel
    tau = 6.0 * (1 - exp(-(Vmem - 7.9) / 5)) / 
          ((1 + 0.3 * exp(-(Vmem - 7.9) / 5)) * (Vmem - 7.9));
    inf = 1 - 1 / (1 + exp(-(Vmem - 40) / 17));
    w   = inf + (w - inf) * exp(-(deltaT/tau));

    // Update Ca2+ release current from JSR
    I_rel = k_rel * u*u * v * w * (Ca_rel - Ca_i);

    // Compute transfer current from NSR to JSR
    I_tr = (Ca_up - Ca_rel) / 180;

    // Compute Ca2+ uptake current by the NSR
    I_up = I_up_max / (1 + (K_up / Ca_i));

    // Compute Ca2+ leak current by the NSR
    I_up_leak = (Ca_up / Ca_up_max) * I_up_max;

    // Compute sarcoplasmic Ca2+ flux signal for I_rel
    // Currents I_Cal and I_NaCa have unit pA/pF
    // Multiply I_Cal and I_NaCa with membrane capacitance C_m (= 100 pF)
    Fn = 10e-12 * V_rel * I_rel - 
         (5e-13 / F) * C_m * (0.5 * I_CaL - 0.2 * I_NaCa);

    // Update intracellular concentration of Na+
    // Multiply ion currents (pA/pF) with membrane capacitance C_m (100 pF)
    Na_i += deltaT * C_m * 
        ((-3*I_NaK - 3*I_NaCa - I_bNa - I_Na - I_sac_Na) / (F * V_i));

    // Update intracellular concentration of K+
    // DEBUG: How to compute I_bK ? 
    // Choose I_bK = 0
    // Multiply ion currents (pA/pF) with membrane capacitance C_m (100 pF)
	// DEBUG: TO DO: Add stimulus current
    K_i += deltaT * C_m *
        ((2*I_NaK - I_K1 - I_to - I_Kur - I_Kr - I_Ks - I_bK - I_sac_K) / 
        (F * V_i));

    // Update intracellular concentration of Ca+
    // Multiply ion currents (pA/pF) with membrane capacitance C_m (100 pF)
    B1 = C_m * ((2*I_NaCa - I_pCa - I_CaL - I_bCa - I_sac_Ca)/(2 * F * V_i)) +
         ((V_up * (I_up_leak - I_up) + I_rel * V_rel) / V_i);
    B2 = 1 + ((Trpn_max * K_mTrpn) / ((Ca_i + K_mTrpn)*(Ca_i + K_mTrpn)) ) +
             ((Cmdn_max * K_mCmdn) / ((Ca_i + K_mCmdn)*(Ca_i + K_mCmdn)) );
    Ca_i += deltaT * (B1 / B2);

    // Update Ca+ concentration in uptake compartment
    Ca_up += deltaT * (I_up - I_up_leak - I_tr * (V_rel / V_up));

    // Update Ca+ concentration in release compartment
    Ca_rel += deltaT * (I_tr - I_rel) / 
              (1 + ((Csqn_max * K_mCsqn) / 
                   ((Ca_rel + K_mCsqn)*(Ca_rel + K_mCsqn))));

    // Update Ca2+ buffers
    // DEBUG: Question: what are the Ca2+ buffers used for ??
    // Cmdn_Ca_i = Cmdn_max * (Ca_i / (Ca_i + K_mCmdn));
    // Trpn_Ca_i = Trpn_max * (Ca_i / (Ca_i + K_mTrpn));
    // Csqn_Ca_i = Csqn_max * (Ca_i / (Ca_i + K_mCsqn));

    // Set intracellular calcium concentration (mM)
    setCalciumConcentration(Ca_i);

    // Compute total ionic current
    I_ion = I_Na + I_K1 + I_to + I_Kur + I_Kr + I_Ks + I_CaL +
            I_pCa + I_NaK + I_NaCa + I_bNa + I_bCa + 
            I_sac_Na + I_sac_K + I_sac_Ca;

    // Return total ionic current (in pA/pF or microA/cm2)
	// Add stimulus current
    return (I_ion + Istim);
}


// Override method to copy state from other membrane
void MembraneHumanAtriumSac::copyState (Membrane *membrane)
{
    // Check membrane type
    if (membrane->getMembraneType() == getMembraneType())
    {
        // Copy specific membrane state
        copyState((MembraneHumanAtriumSac*) membrane);
    }
    else
    {
        // Copy generic membrane state
        Membrane::copyState (membrane);
    }
}


// Method to copy state from other human atrium membrane with sac
void MembraneHumanAtriumSac::copyState (MembraneHumanAtriumSac *membrane)
{
    // Copy generic state from other membrane
    Membrane::copyState (membrane);

    // Copy action potential time from other membrane
    aptime = membrane->aptime;

    // Copy membrane currents of the human atrial action potential model
    I_Na     = membrane->I_Na;     // Fast inward Na+ current
    I_K1     = membrane->I_K1;     // Inward rectifier K+ current
    I_to     = membrane->I_to;     // Transient outward K+ current
    I_Kur    = membrane->I_Kur;    // Ultrarapid delayed rectifier K+ current
    I_Kr     = membrane->I_Kr;     // Rapid delayed outward rectifier K+ current
    I_Ks     = membrane->I_Ks;     // Slow delayed outward rectifier K+ current
    I_CaL    = membrane->I_CaL;    // L-type inward Ca2+ current
    I_pCa    = membrane->I_pCa;    // Sarcoplasmic Ca2+ pump current
    I_NaK    = membrane->I_NaK;    // Na+ - K+ pump current
    I_NaCa   = membrane->I_NaCa;   // Na+ / Ca2+ exchanger current
    I_bNa    = membrane->I_bNa;    // Background Na+ current
    I_bCa    = membrane->I_bCa;    // Background Ca2+ current
    I_sac_Na = membrane->I_sac_Na; // Stretch-activated current (Na+)
    I_sac_K  = membrane->I_sac_K;  // Stretch-activated current (K+)
    I_sac_Ca = membrane->I_sac_Ca; // Stretch-activated current (Ca2+)
    I_ion    = membrane->I_ion;    // Total ionic current

    // Copy Ca2+ related currents of the human atrial action potential model
    Fn        = membrane->Fn;        // Sarcoplasmic Ca2+ flux signal for I_rel
    I_rel     = membrane->I_rel;     // Ca2+ release current from the JSR
    I_tr      = membrane->I_tr;      // Transfer current from NSR to JSR
    I_up      = membrane->I_up;      // Ca2+ uptake current by the NSR
    I_up_leak = membrane->I_up_leak; // Ca2+ leak current by the NSR

    // Copy state variables of the human atrial action potential model
    V_rest    = membrane->V_rest;   // Resting membrane potential
    h         = membrane->h;        // Fast inactivation gating var for I_Na
    d         = membrane->d;        // Activation gating variable for I_CaL
    x_r       = membrane->x_r;      // Activation gating variable for I_Kur
    Na_i      = membrane->Na_i;     // Intracellular concentration of Na+
    K_i       = membrane->K_i;      // Intracellular concentration of K+
    Ca_rel    = membrane->Ca_rel;   // Ca2+ conc. in release compartment
    o_i       = membrane->o_i;      // Inactivation gating variable for I_to
    u_i       = membrane->u_i;      // Inactivation gating variable for I_Kur
    Cmdn_Ca_i = membrane->Cmdn_Ca_i;// Intracellular conc. calmodulin Ca2+
    Csqn_Ca_i = membrane->Csqn_Ca_i;// Intracellular conc. calsequestrin Ca2+
    v         = membrane->v;        // Ca2+ flux-dep.inact.gating var for I_rel
    m         = membrane->m;        // Activation gating variable for I_Na
    j         = membrane->j;        // Slow inact. gating variable for I_Na
    f         = membrane->f;        // Voltage-dep. inact. gating var for I_CaL
    x_s       = membrane->x_s;      // Activation gating variable for I_Ks
    Ca_i      = membrane->Ca_i;     // Intracellular concentration of Ca2+
    Ca_up     = membrane->Ca_up;    // Ca2+ concentration in uptake compartment
    o_a       = membrane->o_a;      // Activation gating variable for I_to
    u_a       = membrane->u_a;      // Activation gating variable for I_Kur
    f_Ca      = membrane->f_Ca;     // Ca2+ dep. inact. gating var for I_CaL
    Trpn_Ca_i = membrane->Trpn_Ca_i;// Intracellular conc. of troponin Ca2+
    u         = membrane->u;        // Activation gating variable for I_rel
    w         = membrane->w;        // Voltage-dep. inact. gating var for I_rel

    // Copy state variables for stretch-activated current
    G_sac            = membrane->G_sac;             // Max I_sac conductance
    stretch          = membrane->stretch;           // Stretch
    sarcomere_length = membrane->sarcomere_length;  // Sarcomere length
}


// Override method to print state
void MembraneHumanAtriumSac::print()
{
    // Print membrane state
    Membrane::print();

    // Print action potential time
    cout << "Action potential time : " << aptime << "\n";

    // Print ionic currents of human atrial AP model
    cout << "I_Na     = " << I_Na     << "\n";
    cout << "I_K1     = " << I_K1     << "\n";
    cout << "I_to     = " << I_to     << "\n";
    cout << "I_Kur    = " << I_Kur    << "\n";
    cout << "I_Kr     = " << I_Kr     << "\n";
    cout << "I_Ks     = " << I_Ks     << "\n";
    cout << "I_CaL    = " << I_CaL    << "\n";
    cout << "I_pCa    = " << I_pCa    << "\n";
    cout << "I_NaK    = " << I_NaK    << "\n";
    cout << "I_NaCa   = " << I_NaCa   << "\n";
    cout << "I_bNa    = " << I_bNa    << "\n";
    cout << "I_bCa    = " << I_bCa    << "\n";
    cout << "I_sac_Na = " << I_sac_Na << "\n";
    cout << "I_sac_K  = " << I_sac_K  << "\n";
    cout << "I_sac_Ca = " << I_sac_Ca << "\n";
    cout << "I_ion    = " << I_ion    << "\n";
}


// Override method to write membrane information to file
void MembraneHumanAtriumSac::writeInfo (ostream *file)
{
    // Write membrane information to file
    *file << "% Human Atrial AP membrane behaviour with ";
    *file << "stretch-activated current\n";
    *file << "% P_sac_Na = " << P_sac_Na;
    *file << ", P_sac_K = " << P_sac_K;
    *file << ", P_sac_Ca = " << P_sac_Ca << "\n";
    *file << "% Reversal potential: " << V_sac_rev << " mV\n";
    *file << "% Membrane state information:\n";
    *file << "%     1. Fast inward Na+ current (I_Na)\n";
    *file << "%     2. Inward rectifier K+ current (I_K1)\n";
    *file << "%     3. Transient outward K+ current (I_to)\n";
    *file << "%     4. Ultrarapid delayed rectifier K+ current (I_Kur)\n";
    *file << "%     5. Rapid delayed outward rectifier K+ current (I_Kr)\n";
    *file << "%     6. Slow delayed outward rectifier K+ current (I_Ks)\n";
    *file << "%     7. L-type inward Ca2+ current (I_CaL)\n";
    *file << "%     8. Sarcoplasmic Ca2+ pump current (I_pCa)\n";
    *file << "%     9. Na+ - K+ pump current (I_NaK)\n";
    *file << "%    10. Na+ / Ca2+ exchanger current (I_NaCa)\n";
    *file << "%    11. Background Na+ current (I_bNa)\n";
    *file << "%    12. Background Ca2+ current (I_bCa)\n";
    *file << "%    13. Total ionic current (I_ion)\n";
    *file << "%    14. Sarcoplasmic Ca2+ flux signal for I_rel (Fn)\n";
    *file << "%    15. Intracellular concentration of Ca2+ (Ca_i)\n";
    *file << "%    16. Ca2+ concentration in uptake compartment (Ca_up)\n";
    *file << "%    17. Ca2+ concentration in release compartment (Ca_rel)\n";
    *file << "%    18. Ca2+ release current from the JSR (I_rel)\n";
    *file << "%    19. Transfer current from NSR to JSR (I_tr)\n";
    *file << "%    20. Ca2+ uptake current by the NSR (I_up)\n";
    *file << "%    21. Intracellular concentration of Na+ (Na_i)\n";
    *file << "%    22. Intracellular concentration of K+ (K_i)\n";
    *file << "%    23. Activation gating variable for I_rel (u)\n";
    *file << "%    24. Ca2+ flux-dependent inactivation gating var ";
    *file << "for I_rel (v)\n";
    *file << "%    25. Voltage-dependent inactivation gating var ";
    *file << "for I_rel (w)\n";
    *file << "%    26. Activation gating variable for I_Na (m)\n";
    *file << "%    27. Fast inactivation gating variable for I_Na (h)\n";
    *file << "%    28. Slow inactivation gating variable for I_Na (j)\n";
    *file << "%    29. Stretch-activated current (I_sac,Na)\n";
    *file << "%    30. Stretch-activated current (I_sac,K)\n";
    *file << "%    31. Stretch-activated current (I_sac,Ca)\n";
    *file << "%    32. Action potential time (microseconds)\n";
}


// Override method to write membrane state to file
void MembraneHumanAtriumSac::writeState (ostream *file)
{
    // Write membrane state to file
    Membrane::writeState (file);

    // Write ionic currents of human atrial AP model to file
    *file << I_Na   << "\t" << I_K1   << "\t";
    *file << I_to   << "\t" << I_Kur  << "\t";
    *file << I_Kr   << "\t" << I_Ks   << "\t";
    *file << I_CaL  << "\t" << I_pCa  << "\t";
    *file << I_NaK  << "\t" << I_NaCa << "\t";
    *file << I_bNa  << "\t" << I_bCa  << "\t";
    *file << I_ion  << "\t";

    // Write Ca2+ concentrations and related currents to file
    *file << Fn << "\t";
    *file << Ca_i << "\t" << Ca_up << "\t" << Ca_rel << "\t";
    *file << I_rel << "\t" << I_tr << "\t" << I_up << "\t";

    // Write intracellular Na+ and K+ concentrations to file
    *file << Na_i << "\t" << K_i << "\t";

    // Write I_rel gating variables u, v and w to file
    *file << u << "\t" << v << "\t" << w << "\t";

    // Write I_Na gating variables m, h and j to file
    *file << m << "\t" << h << "\t" << j << "\t";

    // Write stretch-activated current I_sac to file
    *file << I_sac_Na << "\t" << I_sac_K << "\t" << I_sac_Ca << "\t";

    // Write action potential time to file
    *file << aptime << "\t";
}


// Override method to write entire membrane state to log file
void MembraneHumanAtriumSac::writeLogFile (ostream *file)
{
    // Write membrane state to file
    Membrane::writeLogFile (file);

    // Write action potential time to file
    *file << aptime << "\t";

    // Write ionic currents of human atrial AP model to file
    *file << I_Na     << "\t" << I_K1    << "\t";
    *file << I_to     << "\t" << I_Kur   << "\t";
    *file << I_Kr     << "\t" << I_Ks    << "\t";
    *file << I_CaL    << "\t" << I_pCa   << "\t";
    *file << I_NaK    << "\t" << I_NaCa  << "\t";
    *file << I_bNa    << "\t" << I_bCa   << "\t";
    *file << I_sac_Na << "\t" << I_sac_K << "\t";
    *file << I_sac_Ca << "\t" << I_ion   << "\t";

    // Write Ca2+ related currents of human atrial AP model to file
    *file << Fn << "\t" << I_rel << "\t" << I_tr << "\t";
    *file << I_up << "\t" << I_up_leak << "\t";

    // Write state variables of human atrial AP model to file
    *file << V_rest << "\t" << h << "\t" << d << "\t";
    *file << x_r << "\t" << Na_i << "\t" << K_i << "\t";
    *file << Ca_rel << "\t" << o_i << "\t" << u_i << "\t";
    *file << Cmdn_Ca_i << "\t" << Csqn_Ca_i << "\t" << v << "\t";
    *file << m << "\t" << j << "\t" << f << "\t";
    *file << x_s << "\t" << Ca_i << "\t" << Ca_up << "\t";
    *file << o_a << "\t" << u_a << "\t" << f_Ca << "\t";
    *file << Trpn_Ca_i << "\t" << u << "\t" << w << "\t";

    // Write state variables for stretch-actived current to file
    *file << G_sac << "\t" << stretch << "\t" << sarcomere_length << "\t";
}


// Override method to read entire membrane state from log file
void MembraneHumanAtriumSac::readLogFile (Scanner *scanner)
{
    // Read membrane state from file
    Membrane::readLogFile (scanner);

    // Read action potential time from file
    aptime = (Time) scanner->expectInt();

    // Read ionic currents of human atrial AP model from file
    I_Na     = scanner->expectDouble();
    I_K1     = scanner->expectDouble();
    I_to     = scanner->expectDouble();
    I_Kur    = scanner->expectDouble();
    I_Kr     = scanner->expectDouble();
    I_Ks     = scanner->expectDouble();
    I_CaL    = scanner->expectDouble();
    I_pCa    = scanner->expectDouble();
    I_NaK    = scanner->expectDouble();
    I_NaCa   = scanner->expectDouble();
    I_bNa    = scanner->expectDouble();
    I_bCa    = scanner->expectDouble();
    I_sac_Na = scanner->expectDouble();
    I_sac_K  = scanner->expectDouble();
    I_sac_Ca = scanner->expectDouble();
    I_ion    = scanner->expectDouble();

    // Read Ca2+ related currents of human atrial AP model from file
    Fn        = scanner->expectDouble();
    I_rel     = scanner->expectDouble();
    I_tr      = scanner->expectDouble();
    I_up      = scanner->expectDouble();
    I_up_leak = scanner->expectDouble();
    
    // Read state variables of human atrial AP model from file
    V_rest    = scanner->expectDouble();
    h         = scanner->expectDouble();
    d         = scanner->expectDouble();
    x_r       = scanner->expectDouble();
    Na_i      = scanner->expectDouble();
    K_i       = scanner->expectDouble();
    Ca_rel    = scanner->expectDouble();
    o_i       = scanner->expectDouble();
    u_i       = scanner->expectDouble();
    Cmdn_Ca_i = scanner->expectDouble();
    Csqn_Ca_i = scanner->expectDouble();
    v         = scanner->expectDouble();
    m         = scanner->expectDouble();
    j         = scanner->expectDouble();
    f         = scanner->expectDouble();
    x_s       = scanner->expectDouble();
    Ca_i      = scanner->expectDouble();
    Ca_up     = scanner->expectDouble();
    o_a       = scanner->expectDouble();
    u_a       = scanner->expectDouble();
    f_Ca      = scanner->expectDouble();
    Trpn_Ca_i = scanner->expectDouble();
    u         = scanner->expectDouble();
    w         = scanner->expectDouble();

    // Read state variables for stretch-actived current from file
    G_sac            = scanner->expectDouble();
    stretch          = scanner->expectDouble();
    sarcomere_length = scanner->expectDouble();
}


// Static method to set maximum conductance for I_Na
void MembraneHumanAtriumSac::setMaxInaConductance (double value)
{
    // Set maximum conductance for I_Na
    g_Na = value;
}


// Static method to set maximum conductance for I_to
void MembraneHumanAtriumSac::setMaxItoConductance (double value)
{
    // Set maximum conductance for I_to
    g_to = value;
}


// Static method to set maximum conductance for I_Ca,L
void MembraneHumanAtriumSac::setMaxICaLConductance (double value)
{
    // Set maximum conductance for I_Ca,L
    g_CaL = value;
}


// Static method to set maximum conductance for I_K1
void MembraneHumanAtriumSac::setMaxIKoneConductance (double value)
{
    // Set maximum conductance for I_K1
    g_K1 = value;
}

