#include <iostream>
#include <cmath>
#include "settings.h"
#include "error.h"
#include "scanner.h"
#include "membranehumanventricle.h"

/*---------------------------------------------------------------+
| Class: MembraneHumanVentricle                                  |
| Membrane behaviour for the human ventricular action potential. |
| Inherits from Membrane class.                                  |
| The model represents epicardial, midwall and endocardial cells |
| as described by Bernus e.a.                                    |
|                                                                |
| The following ionic currents are modeled:                      |
| I_Na   : Fast inward Na+ current (Priebe e.a., Luo and Rudy)   |
| I_Ca   : Slow inward Ca2+ current (Priebe e.a)                 |
| I_to   : Transient outward K+ current (Priebe e.a.)            |
| I_K    : Delayed rectifier K+ current (Bernus e.a.)            |
| I_K1   : Inward rectifier K+ current (Bernus e.a.)             |
| I_Nab  : Na+ background current (Priebe e.a. or Bernus e.a.)   |
| I_Cab  : Ca2+ background current (Priebe e.a. or Bernus e.a)   |
| I_NaK  : Na+ - K+ pump current (Priebe e.a. or Bernus e.a.)    |
| I_NaCa : Na+ / Ca2+ exchanger current (Priebe e.a./Bernus e.a.)|
| I_ion  : Total ionic current                                   |
|                                                                |
| Note that the internal ion concentrations are kept constant    |
| in this model as proposed by Bernus e.a.                       |
|                                                                |
| To distinguish between epicardial, midwall and endocardial     |
| cells, g_to and inactivation of I_to are varied as well as     |
| g_K and activation of I_K. See Bernus e.a. for details.        |
|                                                                |
| Ventricular cell properties:                                   |
| Membrane capacitance         : 153.4 pF                        |
| Length of ventricular cell   : 100   micrometer                |
| Diameter of ventricular cell :  22   micrometer                |
|                                                                |`
| References:                                                    |
| C.H. Luo and Y. Rudy, A dynamic model fo the cardiac           |
| ventricular action potential. I. Simulations of ionic currents |
| and concentration changes, Circ Res 74: 1071-1096, 1994.       |
|                                                                |
| L. Priebe and D.J. Beuckelmann, Simulation study of cellular   |
| electrical properties in heart failure, Circ Res 82: 1206-1223,|
| 1998.                                                          |
|                                                                |
| O. Bernus, R. Wilders, C.W. Zemlin, H. Verschelde, and         |
| A.V. Panfilov, A computationally efficient electrophysiological|
| model of human ventricular cells, Am J Physiol Heart Circ      |
| Physiol 282: H2296-H2308, 2002.                                |
|                                                                |
| Nico Kuijpers, July 29, 2004                                   |
| Eindhoven University of Technology                             |
+---------------------------------------------------------------*/


// Definition of equilibrium potentials (constant in this model)
double MembraneHumanVentricle::E_Na = (R*T/F) * log(Na_o/Na_i);
double MembraneHumanVentricle::E_Ca = (R*T/(2*F)) * log(Ca_o/Ca_i);
double MembraneHumanVentricle::E_to = (R*T/F) * log((0.043*Na_o + K_o) /
                                                    (0.043*Na_i + K_i));
double MembraneHumanVentricle::E_K  = (R*T/F) * log(K_o/K_i);

// Definition of Ca2+ concentration dependent inactivation for I_Ca
double MembraneHumanVentricle::f_Ca = 1 / (1 + Ca_i/0.0006);

// Definition of constants for Na+ - K+ pump current
double MembraneHumanVentricle::sigma = 0.1428 * (exp(Na_o/67.3) - 1);
double MembraneHumanVentricle::f_NaK_const =
                (1 / (1 + pow((10/Na_i),1.5))) * (K_o / (K_o + 1.5));

// Definition of general constants
double MembraneHumanVentricle::pi = acos((double)-1);
double MembraneHumanVentricle::sqrt2pi = sqrt(2*pi);

// Constants for the human ventricular membrane model
const double MembraneHumanVentricle::R          = 8.3143;  // Gas constant (J / (K mol))
const double MembraneHumanVentricle::T          = 310;     // Temperature (K)
const double MembraneHumanVentricle::F          = 96.4867; // Faraday constant (C/mmol)
const double MembraneHumanVentricle::Ca_i       = 0.0004;  // Intracellular Ca2+ conc (mM)
const double MembraneHumanVentricle::Ca_o       = 2;       // Extracellular Ca2+ conc (mM)
const double MembraneHumanVentricle::Na_i       = 10;      // Intracellular Na+ conc (mM)
const double MembraneHumanVentricle::Na_o       = 138;     // Extracellular Na+ conc (mM)
const double MembraneHumanVentricle::K_i        = 140;     // Extracellular K+ conc (mM)
const double MembraneHumanVentricle::K_o        = 4;       // Extracellular K+ conc (mM)
const double MembraneHumanVentricle::g_Na       = 16.0;    // Max I_Na conductance (nS/pF)
const double MembraneHumanVentricle::g_Ca       = 0.064;   // Max I_Ca conductance (nS/pF)
const double MembraneHumanVentricle::g_to_epi   = 0.4;     // 0.3 in Priebe e.a. (nS/pF)
const double MembraneHumanVentricle::g_to_M     = 0.35;    // 0.3 in Priebe e.a. (nS/pF)
const double MembraneHumanVentricle::g_to_endo  = 0.13;    // 0.3 in Priebe e.a. (nS/pF)
const double MembraneHumanVentricle::g_K        = 0.019;   // Max I_K conductance (nS/pF)
const double MembraneHumanVentricle::g_K_M      = 0.013;   // Max I_K conductance (nS/pF)
const double MembraneHumanVentricle::g_K1       = 3.9 ;    // 2.5 in Priebe e.a. (nS/pF)
const double MembraneHumanVentricle::g_Nab      = 0.001;   // Max I_Nab conductance (nS/pF)
const double MembraneHumanVentricle::g_Cab      = 0.00085; // Max I_Cab conductance (nS/pF)
const double MembraneHumanVentricle::g_NaK      = 1.3;     // Max I_NaK conductance (nS/pF)
const double MembraneHumanVentricle::g_NaCa     = 1000;    // Max I_NaCa conductance (nS/pF)
const double MembraneHumanVentricle::inv_p_epi  = 1.0;     // Scaling inactivation I_to
const double MembraneHumanVentricle::inv_p_M    = 1.7;     // Scaling inactivation I_to
const double MembraneHumanVentricle::inv_p_endo = 2.8;     // Scaling inactivation I_to
const double MembraneHumanVentricle::Vshift_epi  =   0;    // Shift in half inact I_to
const double MembraneHumanVentricle::Vshift_M    =  -4;    // Shift in half inact I_to
const double MembraneHumanVentricle::Vshift_endo = -12;    // Shift in half inact I_to


// Constructor
MembraneHumanVentricle::MembraneHumanVentricle(MemType ventricletype) 
{
    // Consistency check: check membrane type
    if (ventricletype != MEM_VENTRICLE_EPI &&
        ventricletype != MEM_VENTRICLE_MID &&
        ventricletype != MEM_VENTRICLE_ENDO)
    {
        // Wrong membrane type
        cerr << "ERROR: Wrong membrane type for human ventricular ";
        cerr << "membrane model\n";
        throw Error (ERR_PARAMETER);
    }

    // Default initialization
    initialize();

    // Set membrane type (epicard, midwall or endocard)
    setMembraneType(ventricletype);

    // Initialize action potential time (last AP was one second before)
    aptime = INITAPTIME;

    // Initialize gating variables of the human ventricular membrane model
    m  = 2.91e-03;  // Activation gating variable for I_Na
    h  = 9.65e-01;  // Fast activation gating variable for I_Na
    j  = 9.78e-01;  // Slow activation gating variable for I_Na
    d  = 0.0;       // Activation gating variable for I_Ca
    f  = 1.0;       // Inactivation gating variable for I_Ca
    r  = 0.0;       // Activation gating variable for I_to
    to = 0.0;       // Inactivation gating variable for I_to
    X  = 0.0;       // Activation gating variable for I_K

    // Initialize ionic currents of the human ventricular membrane model
    I_Na   = 0.0;   // Fast inward Na+ current
    I_Ca   = 0.0;   // Slow inward Ca2+ current
    I_to   = 0.0;   // Transient outward current
    I_K    = 0.0;   // Delayed rectifier K+ current
    I_K1   = 0.0;   // Inward rectifier K+ current
    I_Nab  = 0.0;   // Na+ background current
    I_Cab  = 0.0;   // Ca2+ background current
    I_NaK  = 0.0;   // Na+ - K+ pump current
    I_NaCa = 0.0;   // Na+ / Ca2+ exchanger current
    I_ion  = 0.0;   // Total ionic current

    // Initialize intracellular calcium concentration (0.0004 mM)
    setCalciumConcentration(Ca_i);
}


// Destructor
MembraneHumanVentricle::~MembraneHumanVentricle() 
{
    // Nothing
}


// Override method to update simulation accuracy
void MembraneHumanVentricle::updateAccuracy (double mempot, Time time)
{
    /*-----------------------------------------------------------+
    | Human ventricular membrane model requires:                 |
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
    if (isRefractory() && aptime > LOWACCURACYAPTIMEVENTR+LARGETIMESTEP)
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
                 if (aptime >= HIGHACCURACYAPTIMEVENTR)
                 {
                     setAccuracy(HIGHACCURACY);
                 }
                 break;
            case HIGHACCURACY:
                 // Medium accuracy after dip till plateau
                 if (aptime >= MEDIUMACCURACYAPTIMEVENTR)
                 {
                     setAccuracy(MEDIUMACCURACY);
                 }
                 break;
            case MEDIUMACCURACY:
                 // Low accuracy after plateau during repolarization and rest
                 if (aptime >= LOWACCURACYAPTIMEVENTR)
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
double MembraneHumanVentricle::updateIonCurrents 
                     (double Vmem, double Istim, Time timestep) 
{
    // Declaration human ventricular membrane model help variables
    double deltaT;     // Update time step in milliseconds
    double alpha;      // Forward rate constant for gating variable
    double beta;       // Backward rate constant for gating variable
    double tau;        // Time constant for gating variable
    double inf;        // Steady-state relation for gating variable
    double Vmemto;     // Membrane potential to update inactivation var to
    double inv_p;      // Scaling to update inactivation var to
    double g_to;       // Maximum I_to conductance
    double f_NaK;      // Variable for Na+ - K+ pump current
    double f_NaCa;     // Variable for Na+ / Ca2+ exchanger current

    // General help variable
    double aux;

    // Update action potential time
    aptime += timestep;

    // Update time step in milliseconds
    deltaT = 0.001 * timestep;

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

    // Update activation variable d for I_Ca
    // Note that d = d_inf in the model by Bernus e.a.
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

    // Update slow inward Ca2+ current
    I_Ca = g_Ca * d * f * f_Ca * (Vmem - E_Ca);

    // Update activation gating variable r for I_to
    // Note that r = r_inf in Bernus e.a.
    // Note that r = r_inf in the model by Bernus e.a.
    alpha = (0.5266 * exp(-0.0166 * (Vmem - 42.2912))) /
            (1 + exp(-0.0943 * (Vmem - 42.2912)));
    beta  = (5.186e-05 * Vmem + 0.5149 * exp(-0.1344 * (Vmem - 5.0027))) /
            (1 + exp(-0.1348 * (Vmem - 5.186e-05)));
    tau   = 1 / (alpha + beta);
    inf   = alpha * tau;
    r     = inf + (r - inf) * exp(-(deltaT/tau));

    // Distinguish between epicard, midwall and endocard
    // to update inactivation gating variable to for I_to
    if (getMembraneType() == MEM_VENTRICLE_EPI)
    {
        // Epicard
        Vmemto = Vmem - Vshift_epi;
        inv_p = inv_p_epi;
        g_to = g_to_epi;
    }
    else if (getMembraneType() == MEM_VENTRICLE_MID)
    {
        // M-cell
        Vmemto = Vmem - Vshift_M;
        inv_p  = inv_p_M;
        g_to = g_to_M;
    }
    else // Endocardial cell
    {
        // Endocard
        Vmemto = Vmem - Vshift_endo;
        inv_p  = inv_p_endo;
        g_to = g_to_endo;
    }

    // Update inactivation gating variable to for I_to
    alpha = (5.612e-05*Vmemto + 0.0721 * exp(-0.173 * (Vmemto + 34.2531))) /
            (1 + exp(-0.1732 * (Vmemto + 34.2531)));
    beta  = (1.215e-04*Vmemto + 0.0767 * exp(-1.66e-09 * (Vmemto + 34.0235))) /
            (1 + exp(-0.1604 * (Vmemto + 34.0235)));
    aux   = 1 / (alpha + beta);
    tau   = inv_p * aux;
    inf   = alpha * aux;
    to    = inf + (to - inf) * exp(-(deltaT/tau));

    // Update transient outward K+ current
    I_to = g_to * r * to * (Vmem - E_K);

    // Distinguish between midwall and endocard/epicard
    // to update activation gating variable X and I_K
    if (getMembraneType() == MEM_VENTRICLE_MID)
    {
        // Update activation variable X for I_K (M-cell)
        inf = 0.972 / (1 + exp(-2.036 - 0.0834 * Vmem));
        tau = 380 * exp(-(25.5 + Vmem)*(25.5 + Vmem) / 156) +
              166 * (1 + tanh(0.588 + 0.0169 * Vmem));
        X = inf + (X - inf) * exp(-(deltaT/tau));

        // Update delayed rectifier K+ current (M-cell)
        I_K = g_K_M * X*X * (Vmem - E_K);
    }
    else 
    {
        // Update activation variable X for I_K for
        // endocardial or epicardial cell
        inf = 0.988 / (1 + exp(-0.861 - 0.0620 * Vmem));
        tau = 240 * exp(-(25.5 + Vmem)*(25.5 + Vmem) / 156) +
              182 * (1 + tanh(0.154 + 0.0116 * Vmem)) +
              40 * (1 - tanh(160 + 2 * Vmem));
        X = inf + (X - inf) * exp(-(deltaT/tau));

        // Update delayed rectifier K+ current (endocard/epicard)
        I_K = g_K * X*X * (Vmem - E_K);
    } 

    // Update inward rectifier K+ current
    alpha = 0.1 / (1 + exp(0.06 * (Vmem - E_K - 200)));
    beta  = (3 * exp(2e-04 * (Vmem - E_K + 100)) +
             exp(0.1 * (Vmem - E_K - 10))) / 
            (1 + exp(-0.5 * (Vmem - E_K)));
    tau   = 1 / (alpha + beta);
    inf   = alpha * tau;
    I_K1  = g_K1 * inf * (Vmem - E_K);

    // Update Na+ background current
    I_Nab = g_Nab * (Vmem - E_Na);

    // Update Ca2+ background current
    I_Cab = g_Cab * (Vmem - E_Ca);

    // Update Na+ - K+ pump current
    f_NaK = 1 / (1 + 0.1245 * exp(-0.0037 * Vmem) +
                 0.0365 * sigma * exp(-0.037 * Vmem));
    I_NaK = g_NaK * f_NaK * f_NaK_const;

    // Update Na+ / Ca2+ exchanger current
    f_NaCa = (1 / (87.5*87.5*87.5 + Na_o*Na_o*Na_o)) * (1 / (1.38 + Ca_o)) *
             (1 / (1 + 0.1 * exp(-0.024 * Vmem))) *
             (Na_i*Na_i*Na_i * Ca_o * exp(0.013 * Vmem) -
              Na_o*Na_o*Na_o * Ca_i * exp(-0.024 * Vmem));
    I_NaCa = g_NaCa * f_NaCa;

    // Set intracellular calcium concentration (constant, 0.0004 mM)
    setCalciumConcentration(Ca_i);

    // Compute total ionic current
    I_ion = I_Na + I_Ca + I_to + I_K + I_K1 + I_Nab + I_Cab + I_NaK + I_NaCa;

    // Return total ionic current (in pA/pF or microA/cm2)
	// Add stimulus current
    return (I_ion + Istim);
}


// Override method to copy state from other membrane
void MembraneHumanVentricle::copyState (Membrane *membrane)
{
    // Check membrane type
    if (membrane->getMembraneType() == getMembraneType())
    {
        // Copy specific membrane state
        copyState((MembraneHumanVentricle*) membrane);
    }
    else
    {
        // Copy generic membrane state
        Membrane::copyState (membrane);
    }
}


// Method to copy state from other human atrium membrane
void MembraneHumanVentricle::copyState (MembraneHumanVentricle *membrane)
{
    // Copy generic state from other membrane
    Membrane::copyState (membrane);

    // Copy action potential time from other membrane
    aptime = membrane->aptime;

    // Copy ionic currents of the human ventricular membrane model
    I_Na   = membrane->I_Na;     // Fast inward Na+ current
    I_Ca   = membrane->I_Ca;     // Slow inward Ca2+ current
    I_to   = membrane->I_to;     // Transient outward K+ current
    I_K    = membrane->I_K;      // Delayed rectifier K+ current
    I_K1   = membrane->I_K1;     // Inward rectifier K+ current
    I_Nab  = membrane->I_Nab;    // Na+ background current
    I_Cab  = membrane->I_Cab;    // Ca2+ background current
    I_NaK  = membrane->I_NaK;    // Na+ - K+ pump current
    I_NaCa = membrane->I_NaCa;   // Na+ / Ca2+ exchanger current
    I_ion  = membrane->I_ion;    // Total ionic current

    // Copy gating variables of the human ventricalar membrane model
    m  = membrane->m;     // Activation gating variable for I_Na
    h  = membrane->h;     // Fast inactivation gating variable for I_Na
    j  = membrane->j;     // Slow inactivation gating variable for I_Na
    d  = membrane->d;     // Activation gating variable for I_Ca
    f  = membrane->f;     // Inactivation gating variable for I_Ca
    r  = membrane->r;     // Activation gating variable for I_to
    to = membrane->to;    // Inactivation gating variable for I_to
    X  = membrane->X;     // Activation gating variable for I_K
}


// Override method to print state
void MembraneHumanVentricle::print()
{
    // Print membrane state
    Membrane::print();

    // Print action potential time
    cout << "Action potential time : " << aptime << "\n";

    // Print ionic currents of human ventricular membrane model
    cout << "I_Na   = " << I_Na   << "\n";
    cout << "I_Ca   = " << I_Ca   << "\n";
    cout << "I_to   = " << I_to   << "\n";
    cout << "I_K    = " << I_K    << "\n";
    cout << "I_K1   = " << I_K1   << "\n";
    cout << "I_Nab  = " << I_Nab  << "\n";
    cout << "I_Cab  = " << I_Cab  << "\n";
    cout << "I_NaK  = " << I_NaK  << "\n";
    cout << "I_NaCa = " << I_NaCa << "\n";
    cout << "I_ion  = " << I_ion  << "\n";
}

// Override method to write membrane information to file
void MembraneHumanVentricle::writeInfo (ostream *file)
{
    // Write membrane information to file
    *file << "% Human ventricular membrane behaviour\n";
    *file << "% Membrane state information:\n";
    *file << "%     1. Fast inward Na+ current (I_Na)\n";
    *file << "%     2. Slow inward Ca2+ current (I_Ca)\n";
    *file << "%     3. Transient outward K+ current (I_to)\n";
    *file << "%     4. Delayed rectifier K+ current (I_K)\n";
    *file << "%     5. Inward rectifier K+ current (I_K1)\n";
    *file << "%     6. Na+ background current (I_Nab)\n";
    *file << "%     7. Ca2+ background current (I_Cab)\n";
    *file << "%     8. Na+ - K+ pump current (I_NaK)\n";
    *file << "%     9. Na+ / Ca2+ exchanger current (I_NaCa)\n";
    *file << "%    10. Total ionic current (I_ion)\n";
    *file << "%    11. Action potential time (microseconds)\n";
}


// Override method to write membrane state to file
void MembraneHumanVentricle::writeState (ostream *file)
{
    // Write membrane state to file
    Membrane::writeState (file);

    // Write ionic currents of human ventricular membrane model to file
    *file << I_Na   << "\t" << I_Ca   << "\t";
    *file << I_to   << "\t" << I_K    << "\t";
    *file << I_K1   << "\t" << I_Nab   << "\t";
    *file << I_Cab  << "\t" << I_NaK  << "\t";
    *file << I_NaCa << "\t" << I_ion << "\t";

    // Write action potential time to file
    *file << aptime << "\t";
}


// Override method to write entire membrane state to log file
void MembraneHumanVentricle::writeLogFile (ostream *file)
{
    // Write membrane state to file
    Membrane::writeLogFile (file);

    // Write action potential time to file
    *file << aptime << "\t";

    // Write ionic currents of human ventricular membrane model to file
    *file << I_Na   << "\t" << I_Ca   << "\t";
    *file << I_to   << "\t" << I_K    << "\t";
    *file << I_K1   << "\t" << I_Nab   << "\t";
    *file << I_Cab  << "\t" << I_NaK  << "\t";
    *file << I_NaCa << "\t" << I_ion << "\t";

    // Write gating variables of human ventricular membrane model to file
    *file << m << "\t" << h << "\t" << j << "\t";
    *file << d << "\t" << f << "\t" << r << "\t";
    *file << to << "\t" << X << "\t";
}


// Override method to read entire membrane state from log file
void MembraneHumanVentricle::readLogFile (Scanner *scanner)
{
    // Read membrane state from file
    Membrane::readLogFile (scanner);

    // Read action potential time from file
    aptime = (Time) scanner->expectInt();

    // Read ionic currents of human atrial AP model from file
    I_Na   = scanner->expectDouble();
    I_Ca   = scanner->expectDouble();
    I_to   = scanner->expectDouble();
    I_K    = scanner->expectDouble();
    I_K1   = scanner->expectDouble();
    I_Nab  = scanner->expectDouble();
    I_Cab  = scanner->expectDouble();
    I_NaK  = scanner->expectDouble();
    I_NaCa = scanner->expectDouble();
    I_ion  = scanner->expectDouble();

    // Read gating variables of human ventricular membrane model from file
    m  = scanner->expectDouble();
    h  = scanner->expectDouble();
    j  = scanner->expectDouble();
    d  = scanner->expectDouble();
    f  = scanner->expectDouble();
    r  = scanner->expectDouble();
    to = scanner->expectDouble();
    X  = scanner->expectDouble();
}
