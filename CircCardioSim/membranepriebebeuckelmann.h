#ifndef _MEMBRANE_PRIEBE_BEUCKELMANN_CLASS_
#define _MEMBRANE_PRIEBE_BEUCKELMANN_CLASS_

#include <iostream>
#include <vector>
#include "settings.h"
#include "scanner.h"
#include "membrane.h"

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

/**
Membrane behaviour for the human ventricular action potential.
Model by Priebe and Beuckelmann.
*/
class MembranePriebeBeuckelmann: public Membrane {

public:
    /// Constructor
    MembranePriebeBeuckelmann(MemType ventricletype);

    /// Destructor
    ~MembranePriebeBeuckelmann();

    /// Override method to print state
    void print();

    /// Override method to copy state from other membrane
    void copyState (Membrane *membrane);

    /// Method to copy state from other Priebe-Beuckelmann membrane
    void copyState (MembranePriebeBeuckelmann *membrane);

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

    // Ionic membrane currents of the Priebe-Beuckelmann model
    double I_Na;       // Fast inward Na+ current
    double I_Ca;       // Slow inward Ca2+ current
    double I_to;       // Transient outward K+ current
    double I_Ks;       // Slowly activating delayed rectifier K+ current
    double I_Kr;       // Rapidly activating delayed rectifier K+ current
    double I_K1;       // Inward rectifier K+ current
    double I_Cab;      // Ca2+ background current
    double I_Nab;      // Na+ background current
    double I_NaK;      // Na+ - K+ pump current
    double I_NaCa;     // Na+ / Ca2+ exchanger current
    double I_ion;      // Total ionic current

    // Ca2+ related currents
    double I_rel;      // Ca2+ release current from the JSR
    double I_up;       // Ca2+ uptake current by the NSR
    double I_leak;     // Ca2+ leak current by the NSR
    double I_tr;       // Transfer current from NSR to JSR

    // Ca2+ concentrations
    double Ca_i;       // Intracellular concentration of Ca2+
    double Ca_NSR;     // Ca2+ concentration in NSR
    double Ca_JSR;     // Ca2+ concentration in JSR

    // State variables of the Priebe-Beuckelmann model
    double m;          // Activation gating variable for I_Na
    double h;          // Fast inactivation gating variable for I_Na
    double j;          // Slow inactivation gating variable for I_Na
    double d;          // Activation gating variable for I_Ca
    double f;          // Inactivation gating variable for I_Ca
    double r;          // Activation gating variable for I_to
    double t;          // Inactivation gating variable for I_to
    double X_s;        // Activation gating variable for I_Ks
    double X_r;        // Activation gating variable for I_Kr

    // Constants for the Priebe-Beuckelmann model
    static const double R;           // R          = 8.3143;  // Gas constant (J / (K mol))
    static const double T;           // T          = 310;     // Temperature (K)
    static const double F;           // F          = 96.4867; // Faraday constant (C/mmol)
    static const double Na_i;        // Na_i       = 10.0;    // Intracellular Na+ conc (mM)
    static const double Na_o;        // Na_o       = 140.0;   // Extracellular Na+ conc (mM)
    static const double K_i;         // K_i        = 145.0;   // Intracellular K+ conc (mM)
    static const double K_o;         // K_o        = 5.4;     // Extracellular K+ conc (mM)
    static const double Ca_o;        // Ca_o       = 1.8;     // Extracellular Ca2+ conc (mM)
    static const double K_Ca;        // K_Ca       = 600;     // Half-max Ca2+ I_Ca (nmol/L)
    static const double g_Na;        // g_Na       = 16;      // Max I_Na conductance (nS/pF)
    static const double g_Ca;        // g_Ca       = 0.064;   // Max I_Ca conductance (nS/pF)
    static const double g_to_nonf;   // g_to_nonf  = 0.3;     // Max I_to non-failure (nS/pF)
    static const double g_to_fail;   // g_to_fail  = 0.191;   // Max I_to heartfailure (nS/pF)
    static const double g_Ks;        // g_Ks       = 0.02;    // Max I_Ks conductance (nS/pF)
    static const double g_Kr;        // g_Kr       = 0.015;   // Max I_Kr conductance (nS/pF)
    static const double g_K1_nonf;   // g_K1_nonf  = 2.5;     // Max I_K1 non-failure (nS/pF)
    static const double g_K1_fail;   // g_K1_fail  = 2.0;     // Max I_K1 heartfailure (nS/pF)
    static const double g_Cab_nonf;  // g_Cab_nonf = 0.00085; // Max I_Cab non-failure (nS/pF)
    static const double g_Cab_fail;  // g_Cab_fail = 0.0013;  // Max I_Cab heartfailure(nS/pF)
    static const double g_Nab_nonf;  // g_Nab_nonf = 0.001;   // Max I_Nab non-failure (nS/pF)
    static const double g_Nab_fail;  // g_Nab_fail = 0.0;     // Max I_Nab heartfailure(nS/pF)
    static const double g_NaK_nonf;  // g_NaK_nonf = 1.3;     // Max I_NaK non-failure (pA/pF)
    static const double g_NaK_fail;  // g_NaK_fail = 0.75;    // Max I_NaK heartfailure (pA/pF)
    static const double g_NaCa_nonf; // g_NaCa_nonf = 1000;   // Max I_NaCa non-failure (pA/pF)
    static const double g_NaCa_fail; // g_NaCa_fail = 1650;   // Max I_NaCa heartfailure(pA/pF)
    static const double G_rel_max;   // g_rel_max   = 3;      // Max rate for I_rel (ms-1)
    static const double g_up_nonf;   // g_up_nonf   = 0.0045; // Max I_up non-failure (mmol/L)
    static const double g_up_fail;   // g_up_fail   = 0.0015; // Max I_up heartfailure (mmol/L)
    static const double K_mup;       // K_mup       = 0.92;   // I_up (micromol/L)
    static const double K_leak_nonf; // K_leak_nonf = 0.00026; // I_leak non-failure (ms-1)
    static const double K_leak_fail; // K_leak_fail = 0.00017; // I_leak heartfailure (ms-1)

    // Ventricular cell geometry
    static const double V_NSR; // V_NSR = 2.0983e-06; // NSR volume (microliter)
    static const double V_JSR; // V_JSR = 1.8246e-07; // JSR volume (microliter)
    static const double V_myo; // V_myo = 2.5849e-05; // Intracellular vol (microliter)
    static const double A_cap; // A_cap = 1.5344e-04; // 2 times membrane area (cm2)

    // Equilibrium potentials (constant in this model)
    static double E_Na;        // Equilibrium potential for I_Na and I_Nab
    static double E_to;        // Equilibrium potential for I_to
    static double E_Ks;        // Equilibrium potential for I_Ks
    static double E_K;         // Equilibrium potential for I_Kr and I_K1

    // Constants for Na+ - K+ pump current
    static double sigma;       // Na_o-dependence factor of I_NaK
    static double f_NaK_const; // Constant factor of I_NaK

    // General constants
    static double pi;
    static double sqrt2pi;
};

#endif
