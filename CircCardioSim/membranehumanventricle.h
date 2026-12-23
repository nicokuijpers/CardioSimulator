#ifndef _MEMBRANE_HUMAN_VENTRICLE_CLASS_
#define _MEMBRANE_HUMAN_VENTRICLE_CLASS_

#include <iostream>
#include <vector>
#include "settings.h"
#include "scanner.h"
#include "membrane.h"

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
| Physiol 282: H2296-H2308, 2002                                 |
|                                                                |
| Nico Kuijpers, July 29, 2004                                   |
| Eindhoven University of Technology                             |
+---------------------------------------------------------------*/

/**
Membrane behaviour for the human ventricular action potential.
*/
class MembraneHumanVentricle: public Membrane {

public:
    /// Constructor
    MembraneHumanVentricle(MemType ventricletype);

    /// Destructor
    ~MembraneHumanVentricle();

    /// Override method to print state
    void print();

    /// Override method to copy state from other membrane
    void copyState (Membrane *membrane);

    /// Method to copy state from other human ventricle membrane
    void copyState (MembraneHumanVentricle *membrane);

    /// Override method to write membrane information to file
    void writeInfo (ostream *file);

    /// Override method to write membrane state to file
    void writeState (ostream *file);

    /// Override method to write entire membrane state to log file
    void writeLogFile (ostream *file);

    /// Override method to read entire membrane state from log file
    void readLogFile (Scanner *scanner);

private:
    /// Override method to update simulation accuracy
    void updateAccuracy (double mempot, Time time);
 
    /// Override method to update membrane state and ion currents
    // Updated membrane current will be returned
    // Input : membrane potential in mV
	// Input : stimulus current in pA/pF or microA/cm2
    // Input : simulation time step in microseconds
    // Output: membrane current in pA/pF or microA/cm2 (microseconds)
    double updateIonCurrents (double Vmem, double Istim, Time timestep);

    // Action potential time
    Time aptime;

    // Ionic currents of the human ventricular membrane model
    double I_Na;       // Fast inward Na+ current
    double I_Ca;       // Slow inward Ca2+ current
    double I_to;       // Transient outward K+ current
    double I_K;        // Delayed rectifier K+ current
    double I_K1;       // Inward rectifier K+ current
    double I_Cab;      // Ca2+ background current
    double I_Nab;      // Na+ background current
    double I_NaK;      // Na+ - K+ pump current
    double I_NaCa;     // Na+ / Ca2+ exchanger current
    double I_ion;      // Total ionic current

    // Gating variables of the human ventricular membrane model
    double m;          // Activation gating variable for I_Na
    double h;          // Fast inactivation gating variable for I_Na
    double j;          // Slow inactivation gating variable for I_Na
    double d;          // Activation gating variable for I_Ca
    double f;          // Inactivation gating variable for I_Ca
    double r;          // Activation gating variable for I_to
    double to;         // Inactivation gating variable for I_to
    double X;          // Activation gating variable for I_K

    // Constants for the human ventricular membrane model
    static const double R;           // R          = 8.3143;  // Gas constant (J / (K mol))
    static const double T;           // T          = 310;     // Temperature (K)
    static const double F;           // F          = 96.4867; // Faraday constant (C/mmol)
    static const double Ca_i;        // Ca_i       = 0.0004;  // Intracellular Ca2+ conc (mM)
    static const double Ca_o;        // Ca_o       = 2;       // Extracellular Ca2+ conc (mM)
    static const double Na_i;        // Na_i       = 10;      // Intracellular Na+ conc (mM)
    static const double Na_o;        // Na_o       = 138;     // Extracellular Na+ conc (mM)
    static const double K_i;         // K_i        = 140;     // Extracellular K+ conc (mM)
    static const double K_o;         // K_o        = 4;       // Extracellular K+ conc (mM)
    static const double g_Na;        // g_Na       = 16.0;    // Max I_Na conductance (nS/pF)
    static const double g_Ca;        // g_Ca       = 0.064;   // Max I_Ca conductance (nS/pF)
    static const double g_to_epi;    // g_to_epi   = 0.4;     // 0.3 in Priebe e.a. (nS/pF)
    static const double g_to_M;      // g_to_M     = 0.35;    // 0.3 in Priebe e.a. (nS/pF)
    static const double g_to_endo;   // g_to_endo  = 0.13;    // 0.3 in Priebe e.a. (nS/pF)
    static const double g_K;         // g_K        = 0.019;   // Max I_K conductance (nS/pF)
    static const double g_K_M;       // g_K_M      = 0.013;   // Max I_K conductance (nS/pF)
    static const double g_K1;        // g_K1       = 3.9 ;    // 2.5 in Priebe e.a. (nS/pF)
    static const double g_Nab;       // g_Nab      = 0.001;   // Max I_Nab conductance (nS/pF)
    static const double g_Cab;       // g_Cab      = 0.00085; // Max I_Cab conductance (nS/pF)
    static const double g_NaK;       // g_NaK      = 1.3;     // Max I_NaK conductance (nS/pF)
    static const double g_NaCa;      // g_NaCa     = 1000;    // Max I_NaCa conductance (nS/pF)
    static const double inv_p_epi;   // inv_p_epi  = 1.0;     // Scaling inactivation I_to
    static const double inv_p_M;     // inv_p_M    = 1.7;     // Scaling inactivation I_to
    static const double inv_p_endo;  // inv_p_endo = 2.8;     // Scaling inactivation I_to
    static const double Vshift_epi;  // Vshift_epi  =   0;    // Shift in half inact I_to
    static const double Vshift_M;    // Vshift_M    =  -4;    // Shift in half inact I_to
    static const double Vshift_endo; // Vshift_endo = -12;    // Shift in half inact I_to

    // Equilibrium potentials (constant in this model)
    static double E_Na;
    static double E_Ca;
    static double E_to;
    static double E_K;

    // Ca2+ (intern) dependent inactivation for I_Ca
    static double f_Ca;

    // Constants for Na+ - K+ pump current
    static double sigma;
    static double f_NaK_const;

    // General constants
    static double pi;
    static double sqrt2pi;
};

#endif
