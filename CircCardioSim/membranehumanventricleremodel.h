#ifndef _MEMBRANE_HUMAN_VENTRICLE_REMODEL_CLASS_
#define _MEMBRANE_HUMAN_VENTRICLE_REMODEL_CLASS_

// Use LUT's or not, faster in large and long simulations
#define _MEMBRANE_HUMAN_VENTRICLE_REMODEL_LUT_
// Interpolate when using LUT
#define _MEMBRANE_HUMAN_VENTRICLE_REMODEL_LUT_LINEAIRINTERPOLATE_
  

// Define AJPNEW to use AJP 2006 model
#define AJPNEW

#include <iostream>
#include <vector>
#include "settings.h"
#include "scanner.h"
#include "membrane.h"

/*---------------------------------------------------------------+
| Class: MembraneHumanVentricleRemodel                           |
| Membrane behaviour for the human ventricular action potential. |
| Inherits from Membrane class.                                  |
|                                                                |
| The model represents epicardial, midwall and endocardial cells |
| as described by Ten Tusscher et al.                            |
|                                                                |
| The model is prepared for simulation of electrical remodeling. |
|																 |
| Reference AJP 2004:                                            |
| K.H.W.J. ten Tusscher, D. Noble, P.J. Noble, and A.V. Panfilov,|
| A model for human ventricular tissue,                          |
| Am J Physiol Heart Circ Physiol 286: H1573-H1589, 2004         |
|                                                                |
| Reference AJP 2006:                                            |
| K.H.W.J. ten Tusscher and A.V.Panfilov, Alternans and spiral   |
| breakup in a human ventricular tissue model,                   |
| Am J Physiol Heart Circ Physiol 291: H1088-H1100, 2006	     |
|                                                                |
| Membrane capacitance    : 185 pF                               |
|                                                                |
| Nico Kuijpers and Taco Verhagen                                |
| June - August 2008                                             |
| Maastricht University                                          |
|                                                                |
| Extended with parameter to simulate heart failure.             |
| Changes of ionic membrane currents and calcium handling for    |
| heart failure are based on Priebe-Beuckelmann model.           |
| In addition, I_Kr and I_Ks are reduced.                        |
|                                                                |
| Reference Priebe-Beuckelmann 1998:                             |
| L. Priebe and D.J. Beuckelmann, Simulation study of cellular   |
| electric properties in heart failure,                          |
| Circ Res 82: 1206-1223, 1998                                   |
|                                                                |
| Nico Kuijpers                                                  |
| 9 November 2009                                                |
| Maastricht University                                          |
|                                                                |
| Extended with remodeling parameter to scale L-type Ca2+ current|
| Nico Kuijpers, March 26, 2010                                  |
|                                                                |
| Methods setCellType(), increaseCellType(), decreaseCellType()  |
| added to enable remodeling of cell type                        |
| Nico Kuijpers, November 1, 2010                                |
+---------------------------------------------------------------*/

/**
Membrane behaviour for the human ventricle action potential
extended with remodeling.
*/
class MembraneHumanVentricleRemodel: public Membrane {

public:
    /// Constructor
    MembraneHumanVentricleRemodel(double CT_factor = EPICELLTYPE, 
	                              double CA_factor = ICALACTIVATION,
		                          double HF_factor = HEARTFAILUREFACTOR);

    /// Destructor
    ~MembraneHumanVentricleRemodel();

	/// Override method to update axial current (pA/pF)
	void updateAxialCurrent (double Iax, double deltaT);
	
	/// Override method to get remodeling factor
    double getRemodeling() const { return remodel; }

    /// Override method to set remodeling factor
    void setRemodeling (double value);

    /// Override method to increase remodeling factor
    void increaseRemodeling();

	/// Override method to increase remodeling factor
    void decreaseRemodeling();

	/// Override method to get cell type
    double getCellType() const { return cellType; }

    /// Override method to set cell type
    void setCellType (double value);

    /// Override method to increase cell type
    void increaseCellType();

	/// Override method to increase cell type
    void decreaseCellType();

    /// Override method to print state
    void print();

    /// Override method to copy state from other membrane
    void copyState (Membrane *membrane);

    /// Method to copy state from other human ventricle membrane
    void copyState (MembraneHumanVentricleRemodel *membrane);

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
	
	// Type of ventricle cell between -1.0 and 1.0
    // Epicardial cell  : cellType = -1.0
    // M cell           : cellType =  0.0
    // Endocardial cell : cellType =  1.0
	// Cell may be of intermediate type
	double cellType;

	// Remodeling factor between -1.0 and 1.0
    double remodel;

	// Heart failure factor (0.0 = normal, 1.0 = heart failure)
    double heartfailure;

	// Declaration of arrays to distinguish for epi, midwall and endo
	// These conductances are regulared by heart failure factor
#ifdef AJPNEW // AJP 2006
    double g_to[3];   // Max I_to conductance (nS/pF)
    double g_Ks[3];   // Max I_Ks conductance (nS/pF) 
#endif

    // Declaration of heart failure-related factors (AJP 2006 only)
#ifdef AJPNEW // AJP 2006
    double g_K1;         // Max I_K1 conductance (nS/pF)
    double g_Kr;         // Max I_Kr conductance (nS/pF)
    double k_NaCa;       // Max I_NaCa (pA/pF)
    double P_NaK;        // Max I_NaK (pA/pF)
    double g_bCa;        // Max I_bCa conductance (nS/pF)
    double g_bNa;        // Max I_bNa conductance (nS/pF)
    double V_maxup;      // Max I_up conductance (mM/ms)
    double V_leak;       // Max I_leak conductance (mM/ms)
	double I_Kr_const;   // I_Kr_const   = g_Kr * sqrt(K_o/5.4);
	double I_NaCa_const; // I_NaCa_const = k_NaCa/((K_mNai*K_mNai*K_mNai+Na_o3)*(K_mCa+Ca_o)); 
	double I_NaK_const;  // I_NaK_const  = (P_NaK*K_o) / (K_o+K_mK);
#endif

    // Ionic membrane currents of the human ventricular action potential model
    double I_Na;       // Fast Na+ current
    double I_Kl;       // Inward rectifier K+ current
    double I_to;       // Transient outward K+ current
    double I_Kr;       // Rapid delayed rectifier K+ current
    double I_Ks;       // Slow delayed rectifier K+ current
    double I_CaL;      // L-type Ca2+ current
    double I_NaK;      // Na+ - K+ pump current
    double I_NaCa;     // Na+ / Ca2+ exchanger current
	double I_pCa;      // Sarcolemmal Ca2+ pump current
	double I_pK;       // Plateau K+ current
    double I_bNa;      // Background Na+ current
    double I_bCa;      // Background Ca2+ current
    double I_ion;      // Total ionic current

    // Ca2+ related currents
    double I_srrel;    // CICR Ca2+ release current from the SR
    double I_srleak;   // Ca2+ leak current from the SR
    double I_srup;     // Ca2+ uptake current by the SR
    double I_xfer;     // Diffusive current of Ca2+ from subspace (SS) to cytoplasma

    // State variables of the human atrial action potential model
	double Na_i;       // Intracellular concentration of Na+
    double K_i;        // Intracellular concentration of K+
	double Ca_i;	   // Free cytoplasmic concentration of Ca2+
	double Ca_sr;      // Free SR concentration of Ca2+
	double Ca_ss;      // Free SS concentration of Ca2+
	double m;          // I_Na activation gating variable
	double h;          // I_Na fast inactivation gating variable
	double j;          // I_Na slow inactivation gating variable
	double r;          // I_to activation gating variable
	double s;          // I_to inactivation gating variable
	double x_s;        // I_Ks activation gating variable
	double x_r1;       // I_Kr activation gating variable
	double x_r2;       // I_Kr inactivation gating variable
	double V_rest;     // Resting membrane potential
#ifdef AJPNEW // AJP 2006
	double O_rel;      // I_srrel
	double R_rel;      // I_srrel
	double k_1;        // I_srrel
	double k_2;        // I_srrel
	double k_Casr;     // I_srrel
#else // AJP 2004
	double g;          // I_srrel
#endif
	double d;          // I_CaL (AJP 2004 and AJP 2006)
	double f;          // I_CaL (AJP 2004 and AJP 2006)
#ifdef AJPNEW
	double f2;         // I_CaL (AJP 2006)
	double f_Cass;     // I_CaL (AJP 2006)
#else
	double f_Ca;       // I_CaL (AJP 2004)
#endif
	double Ca_itotal;  // Ca buffering (AJP 2004 and AJP 2006)
	double Ca_srtotal; // Ca buffering (AJP 2004 and AJP 2006)
	double Ca_sstotal; // Ca buffering (AJP 2006)

	// Constants for the human ventricle action potential model
    static const double R;          // R          = 8.3143;   // Gas constant (J / (K mol))
    static const double T;          // T          = 310;      // Temperature (K)
    static const double F;          // F          = 96.4867;  // Faraday constant (C/mmol)
    static const double C_m;        // C_m        = 100;      // Membrane capacitance (pF)
	static const double V_c;        // V_c        = 16.404;   // Cytoplasma vol (microm3)
    static const double V_sr;       // V_sr       = 1.094;    // SR vol (microm3)
    static const double V_ss;       // V_ss       = 0.05468;  // SS vol (microm3)
    static const double K_o;        // K_o        = 5.4;      // Extracellular K+ conc (mM)
    static const double Na_o;       // Na_o       = 140;      // Extracellular Na+ conc (mM)
    static const double Ca_o;       // Ca_o       = 2.0;      // Extracellular Ca2+ conc (mM)
	static const double K_i_rest;   // K_i_rest   = 137.25;   // Intracellular K+ conc at rest (mM)
    static const double Na_i_rest;  // Na_i_rest  = 8.3;      // Intracellular Na+ conc at rest (mM)
	static const double g_Na;		// g_Na		  = 14.838;   // Max I_Na conductance (nS/pF)
#ifdef AJPNEW // AJP 2006
    // NONFAILING
    static const double g_K1_NF;    // g_K1_NF    = 5.405;    // Max I_K1 conductance NF (nS/pF)
    // HEART FAILURE
    static const double g_K1_HF;    // g_K1_HF    = 4.324;    // Max I_K1 conductance HF (nS/pF)
#else // AJP 2004
    static const double g_K1;       // g_K1       = 5.405;    // Max I_K1 conductance NF (nS/pF)
#endif
#ifdef AJPNEW // AJP 2006
	// NONFAILING
	static const double g_to_NF[3];	// = 0.294, 0.294, 0.073  // Max I_to conductance NF (nS/pF)
	// FAILING
	static const double g_to_HF[3];	// = 0.1872,0.1872,0.0465 // Max I_to conductance HF (nS/pF)
#else // AJP 2004
    static const double g_to[3];	// = 0.294, 0.294, 0.073  // Max I_to conductance (nS/pF)
#endif
#ifdef AJPNEW // AJP 2006
	// NONFAILING
    static const double g_Kr_NF;    // g_Kr_NF    = 0.153;    // Max I_Kr conductance NF (nS/pF)
    // HEART FAILURE
    static const double g_Kr_HF;    // g_Kr_HF    = 0.107;    // Max I_Kr conductance HF (nS/pF)
#else // AJP 2004
    static const double g_Kr;       // g_Kr       = 0.153;    // Max I_Kr conductance (nS/pF)
#endif
#ifdef AJPNEW // AJP 2006
	// NONFAILING
    static const double g_Ks_NF[3]; // = 0.392, 0.098, 0.392  // Max I_ks conductance NF (nS/pF)
	// HEART FAILURE
	static const double g_Ks_HF[3]; // = 0.2744,0.0686,0.2744 // Max I_ks conductance HF (nS/pF)
#else // AJP 2004
    static const double g_Ks[3];    // = 0.245, 0.062, 0.245  // Max I_ks conductance (nS/pF)
#endif
    static const double p_KNa;		// p_KNa	  =	0.03	  // Relative I_Ks permeability to Na+
#ifdef AJPNEW // AJP 2006
	// NONFAILING
    static const double P_NaK_NF;   // P_NaK      = 2.724;    // Max I_NaK NF (pA/pF)
    // HEART FAILURE
    static const double P_NaK_HF;   // P_NaK      = 1.5715;   // Max I_NaK HF (pA/pF)
#else // AJP 2004
    static const double P_NaK;      // P_NaK      = 1.362;    // Max I_NaK (pA/pF)
#endif
#ifdef AJPNEW // AJP 2006
	// NONFAILING
    static const double k_NaCa_NF;  // k_NaCa_NF  = 1000;     // Max I_NaCa NF (pA/pF)
    // HEART FAILURE
    static const double k_NaCa_HF;  // k_NaCa_HF  = 1650;     // Max I_NaCa HF (pA/pF)
#else // AJP 2004
    static const double k_NaCa;     // k_NaCa     = 1000;     // Max I_NaCa (pA/pF)
#endif
	static const double gamma_NaCa; // gamma_NaCa = 0.35;     // Voltage dependent par I_NaCa 
#ifdef AJPNEW // AJP 2006
	static const double g_CaL;		// g_CaL	  = 3.980e-5; // Max I_CaL conductance cm ms-1 uF-1 (AJP 2006)
#else // AJP 2004
    static const double g_CaL;		// g_CaL	  = 1.75e-4;  // Max I_CaL conductance cm3 uF-1 s-1 (AJP 2004)
#endif
#ifdef AJPNEW // AJP 2006
	// NONFAILING
    static const double g_bCa_NF;   // g_bCa_NF   = 0.000592; // Max I_bCa conductance NF (nS/pF)
    // HEART FAILURE
    static const double g_bCa_HF;   // g_bCa_HF   = 0.000905; // Max I_bCa conductance HF (nS/pF)
    // NONFAILING
    static const double g_bNa_NF;   // g_bNa_NF   = 0.000290; // Max I_bNa conductance NF (nS/pF)
    // HEART FAILURE
    static const double g_bNa_HF;   // g_bNa_HF   = 0.0;      // Max I_bNa conductance HF (nS/pF)
#else // AJP 2004
    static const double g_bCa;      // g_bCa      = 0.000592; // Max I_bCa conductance (nS/pF)
	static const double g_bNa;      // g_bNa      = 0.000290; // Max I_bNa conductance (nS/pF)
#endif
	static const double g_pK;		// g_pK		  = 0.0146;	  // Max I_pK conductance (nS/pF) 
	static const double g_pCa;		// g_pCa	  = 0.1238;	  // Max I_pCa conductance (nS/pF)
	static const double K_pCa;	    // K_pCa	  = 0.0005;	  // Half-sat const of I_pCa (mM)
#ifdef AJPNEW // AJP 2006
	// NONFAILING
    static const double V_maxup_NF; // V_maxup_NF = 0.006375; // Max I_up conductance NF (mM/ms) (AJP 2006)
    // HEART FAILURE
    static const double V_maxup_HF; // V_maxup_HF = 0.002125; // Max I_up conductance HF (mM/ms) (AJP 2006)
	static const double K_up;		// K_up		  = 0.00025;  // Half-sat const of I_up (mM) (AJP 2006)
	static const double V_rel;		// V_rel	  = 40.8;	  // Max I_rel conductance (mM/ms) (AJP 2006)
    // NONFAILING
    static const double V_leak_NF;  // V_leak_NF  = 0.00036;  // Max I_leak conductance NF (mM/ms) (AJP 2006)
    // HEART FAILURE
    static const double V_leak_HF;  // V_leak_HF  = 0.000235; // Max I_leak conductance HF (mM/ms) (AJP 2006)
	static const double V_xfer;		// V_xfer	  = 0.0038;	  // Max I_xfer conductance (mM/ms) (AJP 2006)
#else // AJP 2004
    static const double V_maxup;	// V_maxup    = 0.000425; // Max I_up conductance (mM/ms) (AJP 2004)
	static const double K_up;		// K_up		  = 0.00025;  // Half-sat const of I_up (mM) (AJP 2004)
    static const double a_rel;      // a_rel      = 16.464;   // Max Ca_sr-dependent I_rel (mM/s) (AJP 2004)
    static const double b_rel;      // b_rel      = 0.25;     // Ca_sr half sat const I_rel (mM) (AJP 2004)
    static const double c_rel;      // c_rel      = 8.232;    // Max Ca_sr-independent I_rel (mM/s) (AJP 2004)
    static const double V_leak;	    // V_leak     = 0.00008;  // Max I_leak conductance (ms-1) (AJP 2004)
#endif
    static const double K_mCa;      // K_mCa      = 1.38;     // [Ca2+]i halfsat const I_NaCa (mM)
    static const double K_mNai;     // K_mNai     = 87.5;     // [Na+]i half sat const I_NaCa (mM)
    static const double k_sat;      // k_sat      = 0.1;      // Saturation factor for I_NaCa
	static const double alpha_NaCa;	// alpha_NaCa = 2.5;	  // Factor enhancing outward nature of I_NaCa
    static const double K_mK;       // K_mK       = 1;        // [K+]e half-sat const I_NaK (mM)
    static const double K_mNa;      // K_mNa      = 40;       // [Na+]i half-sat const I_NaK (mM)
#ifdef AJPNEW // AJP 2006
	static const double k_1f;		// k_1f		  = 0.15;	  // R->O and RI->I I_rel trans rate (mM-2*ms-1)
	static const double k_2f;		// k_2f		  = 0.045;	  // O->I and R->RI I_rel trans rate (mM-1*ms-1)
	static const double k_3;		// k_3		  = 0.060;	  // O->R and I->RI I_rel trans rate (ms-1)
	static const double k_4;		// k_4		  = 0.000015; // I->O and RI->I I_rel trans rate (ms-1)
	static const double EC;			// EC		  = 1.5;	  // Casr half sat constant of k_Casr (mM)
	static const double max_sr;		// max_sr	  = 2.5;	  // Max value of Ca_sr ()
	static const double min_sr;		// min_sr	  = 1;		  // Min value of Ca_sr ()
	static const double Buf_c;		// Buf_c	  = 0.2;	  // Total cytoplasmic buffer conc (mM)
	static const double K_bufc;		// K_bufc	  = 0.001;	  // Ca_i half-sat const for cyto buffer (mM)
	static const double Buf_sr;		// Buf_sr	  = 10;		  // Total sacroplasmatic buffer conc (mM)
	static const double K_bufsr;	// K_bufsr	  = 0.3;	  // Ca_sr half-sat const for SR buffer (mM)
	static const double Buf_ss;		// Buf_ss	  = 0.4;	  // Total subspace buffer conc (mM)
	static const double K_bufss;	// K_bufss	  = 0.00025;  // Ca_ss half-sat const for SS buffer
#else // AJP 2004
	static const double Buf_c;		// Buf_c	  = 0.15;	  // Total cytoplasmic buffer conc (mM)
	static const double K_bufc;		// K_bufc	  = 0.001;	  // Ca_i half-sat const for cyto buffer (mM)
	static const double Buf_sr;		// Buf_sr	  = 10;		  // Total sacroplasmatic buffer conc (mM)
	static const double K_bufsr;	// K_bufsr	  = 0.3;	  // Ca_sr half-sat const for SR buffer (mM)
#endif

	// Derived constants for the human ventricle action potential model
	// Some commonly used combinations of constants
    static const double RT_F;         // RT_F         = (R*T)/F;
	static const double F_RT;         // F_RT         = F/(R*T);
	static const double Na_o3;        // Na_o3        = Na_o*Na_o*Na_o;
#ifndef AJPNEW // AJP 2004
	static const double I_Kr_const;   // I_Kr_const   = g_Kr * sqrt(K_o/5.4);
	static const double I_NaCa_const; // I_NaCa_const = k_NaCa/((K_mNai*K_mNai*K_mNai+Na_o3)*(K_mCa+Ca_o)); 
	static const double I_NaK_const;  // I_NaK_const  = (P_NaK*K_o) / (K_o+K_mK);
#endif
    static const double inverseVcF;   // inverseVcF   = 1/(V_c*F);
    static const double inverseVcF2;  // inverseVcF2  = 1/(2*V_c*F); 
    static const double inverseVssF2; // inverseVssF2 = 1/(2*V_ss*F);

	// Ion valences
    static const double z_Na;     // Na+ valence
    static const double z_K;      // K+ valence
    static const double z_Ca;     // Ca2+ valence

	// Functions to calculate tau and inf for different ion gates
	// only Vmem and cellType need to be given
	// other arguments are just variables required for temporary storage
	static double I_Na_mtau(double Vmem, double alpha, double beta);
	static double I_Na_minf(double Vmem, double power);
	static double I_Na_htau(double Vmem, double alpha, double beta);
	static double I_Na_hinf(double Vmem, double power);
	static double I_Na_jtau(double Vmem, double alpha, double beta);
	static double I_Na_jinf(double Vmem, double power);
	static double I_to_rtau(double Vmem, double power);
    static double I_to_rinf(double Vmem);
	static double I_to_stau(double Vmem, double cellType, double power, double temp1, double temp2);
	static double I_to_sinf(double Vmem, double cellType);
	static double I_Ks_x_stau(double Vmem, double alpha, double beta);
	static double I_Ks_x_sinf(double Vmem);
	static double I_Kr_x_r1tau(double Vmem, double alpha, double beta);
	static double I_Kr_x_r1inf(double Vmem);
	static double I_Kr_x_r2tau(double Vmem, double alpha, double beta);
	static double I_Kr_x_r2inf(double Vmem);
	static double I_Kl_x_Klinf(double Vmem_E_k, double alpha, double beta);
	static double I_Kl_total(double Vmem_E_K, double alpha, double betap);
	static double I_NaK_fNaK(double Vmem);
	static double I_CaL_dtau(double Vmem, double alpha, double beta, double gamma);
	static double I_CaL_dinf(double Vmem);
	static double I_CaL_ftau(double Vmem, double alpha, double beta, double gamma, double power);
	static double I_CaL_finf(double Vmem);
	static double I_CaL_f2tau(double Vmem, double alpha, double beta, double gamma, double power);
	static double I_CaL_f2inf(double Vmem);

	// Functions to calculate constants depending on cellType
	static double g_KsF(double cellType, double g_Ks[]);
	static double g_toF(double cellType, double g_to[]);

#ifdef _MEMBRANE_HUMAN_VENTRICLE_REMODEL_LUT_
	// Code only used when LookUpTables are used
	// See "LUT optimization, general information" in cpp file for info

    // Static variables for lookup tables
	static double LUT_use;        // is LUT used, -1 not, 0 not initialized, 1 used and initialized
	static const double LUT_VmemMin;
	static const double LUT_VmemMax;
	static const double LUT_resolution; // delta Vmem in mV
	static double LUT_timeStep[3]; // delta T's used
	static const double LUT_Vmem_Kmin;
	static const double LUT_Vmem_Kmax;
	static double LUT_Vmem_E_Kmin;
	static double LUT_Vmem_E_Kmax;
	static double *LUT_I_Na_tau[3][3]; //[timestep][gate][Vmem]
	static double *LUT_I_Na_inf[3]; //[gate][Vmem]
	static double *LUT_I_to_rtau[3]; //[timestep][Vmem]
	static double *LUT_I_to_stau[3][2]; //[timestep][endo/M/epi][Vmem]
	static double *LUT_I_to_rinf;
	static double *LUT_I_to_sinf;
	static double *LUT_I_Ks_tau[3];
	static double *LUT_I_Ks_inf; //[Vmem]
	static double *LUT_I_Kr_tau[3][2];
	static double *LUT_I_Kr_inf[2];
	static double *LUT_I_Kl_total;
	static double *LUT_I_NaCa_gamma;
	static double *LUT_I_NaCa_gamma_1;
	static double *LUT_I_NaK_fNaK;
	static double *LUT_I_CaL_tau[3][3];
	static double *LUT_I_CaL_inf[3];
	static double *LUT_I_CaL_drivingCaForce[2];//[SS/Ca_o][Vmem]

	// Initialization method for LUT
	static void LUT_Initialize(double *timestep, double g_K1);
	
	/// Override method to update membrane state and ion currents using LookUpTables
    // Updated membrane current will be returned
    // Input : membrane potential in mV
    // Input : simulation time step integer, 0/1/2
    // Output: membrane current in pA/pF or microA/cm2 (microseconds)
	double LUT_updateIonCurrents(double Vmem, double Istim, Time timestep, int LUTtime);

	/// Method to calculate interpolations for LUT
	double LUT_intpol(const double* LUT, int arrayIndex, double value1, double value2);
#endif // LUT functions

};
#endif
