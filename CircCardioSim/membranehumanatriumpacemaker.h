#ifndef _MEMBRANE_HUMAN_ATRIUM_PACEMAKER_CLASS_
#define _MEMBRANE_HUMAN_ATRIUM_PACEMAKER_CLASS_

#include <iostream>
#include <vector>
#include "settings.h"
#include "scanner.h"
#include "membrane.h"

/*---------------------------------------------------------------+
| Class: MembraneHumanAtriumPacemaker                            |
| Membrane behaviour for the human atrial action potential       |
| extended with pacemaker current.                               |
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
| Rikkert Keldermann and Nico Kuijpers                           |
| August 6, 2003                                                 |
| Eindhoven University of Technology                             |
|                                                                |
| Static method setMaxInaConductance() added                     |
| Nico Kuijpers, May 10, 2007                                    |
|                                                                |
| Static method setMaxItoConductance() added                     |
| Static method setMaxICaLConductance() added                    |
| Nico Kuijpers, June 25, 2007                                   |
+---------------------------------------------------------------*/

/**
Membrane behaviour for the human atrial action potential extended
with pacemaker current.
*/
class MembraneHumanAtriumPacemaker: public Membrane {

public:
    /// Constructor
    MembraneHumanAtriumPacemaker (double pmfactor = PACEMAKERFACTOR);

    /// Destructor
    ~MembraneHumanAtriumPacemaker();

    /// Override method to print state
    void print();

    /// Override method to copy state from other membrane
    void copyState (Membrane *membrane);

    /// Method to copy state from other human atrium pacemaker membrane
    void copyState (MembraneHumanAtriumPacemaker *membrane);

    /// Override method to write membrane information to file
    void writeInfo (ostream *file);

    /// Override method to write membrane state to file
    void writeState (ostream *file);

    /// Override method to write entire membrane state to log file
    void writeLogFile (ostream *file);

    /// Override method to read entire membrane state from log file
    void readLogFile (Scanner *scanner);

    /// Static method to set maximum conductance for I_Na
    static void setMaxInaConductance (double value);

    /// Static method to set maximum conductance for I_to
    static void setMaxItoConductance (double value);

    /// Static method to set maximum conductance for I_Ca,L
    static void setMaxICaLConductance (double value);

	/// Static method to set maximum conductance for I_K1
    static void setMaxIKoneConductance (double value);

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

    // Pacemaker factor
    double pacemakerfactor;

    // Ionic membrane currents of the human atrial action potential model
    double I_Na;       // Fast inward Na+ current
    double I_K1;       // Inward rectifier K+ current
    double I_to;       // Transient outward K+ current
    double I_Kur;      // Ultrarapid delayed rectifier K+ current
    double I_Kr;       // Rapid delayed outward rectifier K+ current
    double I_Ks;       // Slow delayed outward rectifier K+ current
    double I_CaL;      // L-type inward Ca2+ current
    double I_pCa;      // Sarcoplasmic Ca2+ pump current
    double I_NaK;      // Na+ - K+ pump current
    double I_NaCa;     // Na+ / Ca2+ exchanger current
    double I_bNa;      // Background Na+ current
    double I_bCa;      // Background Ca2+ current
    double I_f;        // Inward pacemaker current
    double I_ion;      // Total ionic current

    // Ca2+ related currents
    double Fn;         // Sarcoplasmic Ca2+ flux signal for I_rel
    double I_rel;      // Ca2+ release current from the JSR
    double I_tr;       // Transfer current from NSR to JSR
    double I_up;       // Ca2+ uptake current by the NSR
    double I_up_leak;  // Ca2+ leak current by the NSR

    // State variables of the human atrial action potential model
    double V_rest;     // Resting membrane potential
    double h;          // Fast inactivation gating variable for I_Na
    double d;          // Activation gating variable for I_CaL
    double x_r;        // Activation gating variable for I_Kur
    double Na_i;       // Intracellular concentration of Na+
    double K_i;        // Intracellular concentration of K+
    double Ca_rel;     // Ca2+ concentration in release compartment
    double o_i;        // Inactivation gating variable for I_to
    double u_i;        // Inactivation gating variable for I_Kur
    double Cmdn_Ca_i;  // Intracellular concentration of calmodulin Ca2+
    double Csqn_Ca_i;  // Intracellular concentration of calsequestrin Ca2+
    double v;          // Ca2+ flux-dependent inactivation gating var for I_rel
    double m;          // Activation gating variable for I_Na
    double j;          // Slow inactivation gating variable for I_Na
    double f;          // Voltage-dependent inactivation gating var for I_CaL
    double x_s;        // Activation gating variable for I_Ks
    double Ca_i;       // Intracellular concentration of Ca2+
    double Ca_up;      // Ca2+ concentration in uptake compartment
    double o_a;        // Activation gating variable for I_to
    double u_a;        // Activation gating variable for I_Kur
    double f_Ca;       // Ca2+ dependent inactivation gating var for I_CaL
    double Trpn_Ca_i;  // Intracellular concentration of troponin Ca2+
    double u;          // Activation gating variable for I_rel
    double w;          // Voltage-dependent inactivation gating var for I_rel

    // State variables for the pacemaker current I_f
    double p0;         // Activation gating variable for I_f
    double h_block;    // Cs blocking p0 activation channel

    // Maximum conductance for I_Na (default value is 7.8 nS/pF)
    static double g_Na;

    // Maximum conductance for I_to (default value is 0.1652 nS/pF)
    static double g_to;

    // Maximum conductance for I_Ca,L (default value is 0.1238 nS/pF)
    static double g_CaL;

	// Maximum conductance for I_K1 (default value is 0.09 nS/pF)
    static double g_K1;

	// Constants for the human atrial action potential model
    static const double R;          // R          = 8.3143;   // Gas constant (J / (K mol))
    static const double T;          // T          = 310;      // Temperature (K)
    static const double F;          // F          = 96.4867;  // Faraday constant (C/mmol)
    static const double C_m;        // C_m        = 100;      // Membrane capacitance (pF)
    static const double V_cell;     // V_cell     = 20100;    // Cell volume (microm3)
    static const double V_i;        // V_i        = 13668;    // Intracellular vol (microm3)
    static const double V_up;       // V_up       = 1109.52;  // SR uptake comp vol (microm3)
    static const double V_rel;      // V_rel      = 96.48;    // SR release comp vol (microm3)
    static const double K_o;        // K_o        = 5.4;      // Extracellular K+ conc (mM)
    static const double Na_o;       // Na_o       = 140;      // Extracellular Na+ conc (mM)
    static const double Ca_o;       // Ca_o       = 1.8;      // Extracellular Ca2+ conc (mM)
    static const double g_Kr;       // g_Kr       = 0.0294;   // Max I_Kr conductance (nS/pF)
    static const double g_Ks;       // g_Ks       = 0.129;    // Max I_ks conductance (nS/pF)
    static const double g_bCa;      // g_bCa      = 0.00113;  // Max I_bCa conductance (nS/pF)
    static const double g_bNa;      // g_bNa      = 0.000674; // Max I_bNa conductance (nS/pF)
    static const double I_NaK_max;  // I_Nak_max  = 0.60;     // Maximal I_NaK (pA/pF)
    static const double I_NaCa_max; // I_NaCa_max = 1600;     // Maximal I_NaCa (pA/pF)
    static const double I_pCa_max;  // I_pCa_max  = 0.275;    // Maximal I_pCa (pA/pF)
    static const double I_up_max;   // I_up_max   = 0.005;    // Maximal I_up (mM/ms)
    static const double K_Q10;      // K_Q10      = 3;        // Temp scaling for I_Kur, I_to
    static const double gamma;      // gamma      = 0.35;     // Voltage dependent par I_NaCa
    static const double K_mNa_i;    // K_mNa_i    = 10;       // Na+ half sat const I_NaK (mM)
    static const double K_mK_o;     // K_mK_o     = 1.5;      // K+ half sat const I_NaK (mM)
    static const double K_mNa;      // K_mNa      = 87.5;     // Na+ half sat const I_NaCa (mM)
    static const double K_mCa;      // K_mCa      = 1.38;     // Ca2+ halfsat const I_NaCa (mM)
    static const double k_sat;      // k_sat      = 0.1;      // Saturation factor for I_NaCa
    static const double k_rel;      // k_rel      = 30;       // Max release rate I_rel (ms-1)
    static const double K_up;       // K_up       = 0.00092;  // Ca2+ half sat const I_up (mM)
    static const double Ca_up_max;  // Ca_up_max  = 15;       // Max Ca2+ conc uptake comp (mM)
    static const double Cmdn_max;   // Cmdn_max   = 0.05;     // Total calmodulin conc (mM)
    static const double Trpn_max;   // Trpn_max   = 0.07;     // Total troponin conc (mM)
    static const double Csqn_max;   // Csqn_max   = 10;       // Total calsequestrin conc (mM)
    static const double K_mCmdn;    // K_mCmdn    = 0.00238;  // Ca2+ int half sat calm (mM)
    static const double K_mTrpn;    // K_mTprn    = 0.0005;   // Ca2+ int half sat trop (mM)
    static const double K_mCsqn;    // K_mCsqn    = 0.8;      // Ca2+ rel half sat I_up (mM)

    // Constants for the pacemaker current I_f
    static const double g_f;    // g_f    = 0.78;     // Max I_f (pA/pF)
    static const double Cs;     // Cs     = 5.0;      // Cs concentration (mM)
    static const double Vr;     // Vr     = 15.08;    // Vr
    static const double s;      // s      = 7.54;     // Inverse slope coeff (= Vr/2)
    static const double alpha0; // alpha0 = 0.000283; // Opening rate for f channels
    static const double beta0;  // beta0  = 83.1;     // Closing rate for f channels
    static const double V12;    // V12    = -94.929;  // Half activation voltage
    static const double delta;  // delta  = 0.659;    // Electric distance
    static const double ko;     // ko     = 15.0;     // Dissociation constant (mM)
    static const double PnaPk;  // PnaPk  = 0.41;     // Perm division Na+ and K+

    // Ion valences
    static const int z_Na;     // z_Na = 1, Na+ valence
    static const int z_K;      // z_K = 1,  K+ valence
    static const int z_Ca;     // z_Ca = 2, Ca2+ valence

    // DEBUG: How to compute I_bK to update intracellular K+ concentration ??
    static const double I_bK;  // I_bK = 0, Unknown background K+ current

};

#endif
