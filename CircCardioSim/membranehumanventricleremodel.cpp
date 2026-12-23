#include <iostream>
#include <cmath>
#include "settings.h"
#include "error.h"
#include "scanner.h"
#include "membranehumanventricleremodel.h"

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
| Source code is available from:                                 |
| http://www-binf.bio.uu.nl/khwjtuss/SourceCodes/                |
|                                                                |
| Typo's in parameter values in AJP 2006 obtained from source    |
| code made available by K.H.W.J. ten Tusscher                   |
|   Vrel = 0.102 mM/ms (40.8 mM/ms in AJP 2006)                  |
|   k4   = 0.005 ms-1  (0.000015 ms-1 in AJP 2006)               |
|   Vc   = 16404 mum^3 (16.404 mum^3 in AJP 2006)                |
|   Vsr  = 1094  mum^3 (1.094 mum^3 in AJP 2006)                 |
|   Vss  = 54.68 mum^3 (0.05468 mum^3 in AJP 2006)               |
|                                                                |
| Possible error in AJP 2004 obtained from source code made      |
| available by K.H.W.J. ten Tusscher                             |
|  g_pCa = 0.825 nS/pF (0.025 nS/pF in AJP 2004)
|                                                                |
| Parameter settings obtained from source code made available by |
| K.H.W.J. ten Tusscher (AJP 2006 and AJP 2004):                 |
|   R     = 8314.472;   // Gas constant (R = 8.3143 J K-1 mol-1) |
|   T     = 310.0;      // Temperature (T = 310 K)               |
|   F     = 96485.3415; // Faraday constant (F = 96.4867 C/mmol) |
|   C_m   = 0.185;      // Membrane capacitance (2.0 uF/cm2)     |
|   V_c   = 0.016404;   // Cytoplasma vol (unit nl)              |
|   V_sr  = 0.001094;   // SR vol (unit nl)                      |
|   V_ss  = 0.00005468; // SS vol (unit nl)                      |
|                                                                |
| Parameter settings obtained from source code made available by |
| K.H.W.J. ten Tusscher (AJP 2004):                              |
|   a_rel = 0.016464 mM/ms (a_rel = 16.464 mM/s in AJP 2004)     |
|   b_rel = 0.25     mM    (b_rel = 0.25 mM in AJP 2004)         |
|   c_rel = 0.008232 mM/ms (c_rel = 8.323 mM/s in AJP 2004)      |
|                                                                |
| Note: C_m = 0.185 nF means capacitance of a single cell.       |
|                                                                |
| Initial values obtained from source code made available by     |
| K.H.W.J. ten Tusscher (AJP 2004):                              |
|   V_rest = -86.2     mV (-85.8 mV in AJP2006)                  |
|   Na_i   =  11.6     mM                                        |
|   K_i    = 138.3     mM                                        |
|   Ca_i   =   0.00008 mM                                        |
|   Ca_sr  =   0.56    mM                                        |
|                                                                |
| Initial values obtained from source code made available by     |
| K.H.W.J. ten Tusscher (AJP 2006):                              |
|   V_rest = -86.2     mV (-85.8 mV in AJP2006)                  |
|   Na_i   =   7.67    mM                                        |
|   K_i    = 138.3     mM                                        |
|   Ca_i   =   0.00007 mM                                        |
|   Ca_sr  =   1.3     mM                                        |
|   Ca_ss  =   0.00007 mM                                        |
|																 |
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


// Constants for the human ventricle action potential model
const double MembraneHumanVentricleRemodel::R          = 8314.472;   // Gas constant (unit mJ K-1 mol-1)
const double MembraneHumanVentricleRemodel::T          = 310.0;      // Temperature (unit K)
const double MembraneHumanVentricleRemodel::F          = 96485.3415; // Faraday constant (unit C mol-1)
const double MembraneHumanVentricleRemodel::C_m        = 0.185;      // Membrane capacitance (unit nF)
const double MembraneHumanVentricleRemodel::V_c        = 0.016404;   // Cytoplasma vol (unit nl) 
const double MembraneHumanVentricleRemodel::V_sr       = 0.001094;   // SR vol (unit nl)
const double MembraneHumanVentricleRemodel::V_ss       = 0.00005468; // SS vol (unit nl)
const double MembraneHumanVentricleRemodel::K_o        = 5.4;        // Extracellular K+ conc (mM)
const double MembraneHumanVentricleRemodel::Na_o       = 140;        // Extracellular Na+ conc (mM)
const double MembraneHumanVentricleRemodel::Ca_o       = 2.0;        // Extracellular Ca2+ conc (mM)
const double MembraneHumanVentricleRemodel::K_i_rest   = 137.25;     // Intracellular K+ conc at rest (mM)
const double MembraneHumanVentricleRemodel::Na_i_rest  = 8.3;        // Intracellular Na+ conc at rest (mM)
const double MembraneHumanVentricleRemodel::g_Na	   = 14.838;     // Max I_Na conductance (nS/pF)
#ifdef AJPNEW // AJP 2006
// NONFAILING
const double MembraneHumanVentricleRemodel::g_K1_NF    = 5.405;      // Max I_K1 conductance NF (nS/pF)
// HEAR FAILURE
const double MembraneHumanVentricleRemodel::g_K1_HF    = 4.324;      // Max I_K1 conductance HF (nS/pF)
#else // AJP 2004
const double MembraneHumanVentricleRemodel::g_K1       = 5.405;      // Max I_K1 conductance (nS/pF)
#endif
#ifdef AJPNEW // AJP 2006
// NONFAILING
const double MembraneHumanVentricleRemodel::g_to_NF[3] = {0.294, 0.294, 0.073}; // Max I_to conductance NF (nS/pF)
// HEART FAILURE
const double MembraneHumanVentricleRemodel::g_to_HF[3] = {0.1872,0.1872,0.0465}; // Max I_to conductance HF (nS/pF)
#else // AJP 2004
const double MembraneHumanVentricleRemodel::g_to[3]    = {0.294, 0.294, 0.073}; // Max I_to conductance (nS/pF)
#endif
#ifdef AJPNEW // AJP 2006
// NONFAILING
const double MembraneHumanVentricleRemodel::g_Kr_NF    = 0.153;    // Max I_Kr conductance NF (nS/pF)
// HEART FAILURE
const double MembraneHumanVentricleRemodel::g_Kr_HF    = 0.107;    // Max I_Kr conductance HF (nS/pF)
// NONFAILING
const double MembraneHumanVentricleRemodel::g_Ks_NF[3] = {0.392, 0.098, 0.392};  // Max I_ks conductance NF (nS/pF)
// HEART FAILURE
const double MembraneHumanVentricleRemodel::g_Ks_HF[3] = {0.2744,0.0686,0.2744}; // Max I_ks conductance HF (nS/pF)
// NONFAILING
const double MembraneHumanVentricleRemodel::P_NaK_NF   = 2.724;    // Max I_NaK NF (pA/pF)
// HEART FAILURE
const double MembraneHumanVentricleRemodel::P_NaK_HF   = 1.5715;   // Max I_NaK HF (pA/pF)
#else // AJP 2004
const double MembraneHumanVentricleRemodel::g_Kr       = 0.096;    // Max I_Kr conductance (nS/pF)
const double MembraneHumanVentricleRemodel::g_Ks[3] = {0.245, 0.062, 0.245}; // Max I_ks conductance (nS/pF)
const double MembraneHumanVentricleRemodel::P_NaK	   = 1.362;    // Max I_NaK (pA/pF)
#endif
const double MembraneHumanVentricleRemodel::p_KNa	   = 0.03;     // Relative I_Ks permeability to Na+
#ifdef AJPNEW // AJP 2006
// NONFAILING
const double MembraneHumanVentricleRemodel::k_NaCa_NF  = 1000;     // Max I_NaCa NF (pA/pF)
// HEART FAILURE
const double MembraneHumanVentricleRemodel::k_NaCa_HF  = 1650;     // Max I_NaCa HF (pA/pF)
#else // AJP 2004
const double MembraneHumanVentricleRemodel::k_NaCa	   = 1000;     // Max I_NaCa (pA/pF)
#endif
const double MembraneHumanVentricleRemodel::gamma_NaCa = 0.35;     // Voltage dependent par I_NaCa 
#ifdef AJPNEW // AJP 2006
const double MembraneHumanVentricleRemodel::g_CaL	   = 3.980e-5; // Max I_CaL conductance cm ms-1 uF-1 (AJP 2006)
#else // AJP 2004
const double MembraneHumanVentricleRemodel::g_CaL	   = 1.75e-4;  // Max I_CaL conductance cm3 uF-1 s-1 (AJP 2004)
#endif
#ifdef AJPNEW // AJP 2006
// NONFAILING
const double MembraneHumanVentricleRemodel::g_bCa_NF   = 0.000592; // Max I_bCa conductance NF (nS/pF)
// HEART FAILURE
const double MembraneHumanVentricleRemodel::g_bCa_HF   = 0.000905; // Max I_bCa conductance HF (nS/pF)
// NONFAILING
const double MembraneHumanVentricleRemodel::g_bNa_NF   = 0.000290; // Max I_bNa conductance NF (nS/pF)
// HEART FAILURE
const double MembraneHumanVentricleRemodel::g_bNa_HF   = 0.0;      // Max I_bNa conductance HF (nS/pF)
#else // AJP 2004
const double MembraneHumanVentricleRemodel::g_bCa      = 0.000592; // Max I_bCa conductance (nS/pF)
const double MembraneHumanVentricleRemodel::g_bNa      = 0.000290; // Max I_bNa conductance (nS/pF)
#endif
const double MembraneHumanVentricleRemodel::g_pK	   = 0.0146;   // Max I_pK conductance (nS/pF)
#ifdef AJPNEW // AJP 2006
const double MembraneHumanVentricleRemodel::g_pCa	   = 0.1238;   // Max I_pCa conductance (nS/pF)
#else
const double MembraneHumanVentricleRemodel::g_pCa	   = 0.825;    // Max I_pCa conductance (nS/pF) (source code)
#endif
const double MembraneHumanVentricleRemodel::K_pCa	   = 0.0005;   // Half-sat const of I_pCa (mM)
#ifdef AJPNEW // AJP 2006
// NONFAILING
const double MembraneHumanVentricleRemodel::V_maxup_NF = 0.006375; // Max I_up conductance (mM/ms) NF (AJP 2006)
// HEART FAILURE
const double MembraneHumanVentricleRemodel::V_maxup_HF = 0.002125; // Max I_up conductance (mM/ms) HF (AJP 2006)
const double MembraneHumanVentricleRemodel::K_up       = 0.00025;  // Half-sat const of I_up (mM) (AJP 2006)
const double MembraneHumanVentricleRemodel::V_rel      = 0.102;    // Max I_rel conductance (mM/ms) (Source code)
// NONFAILING
const double MembraneHumanVentricleRemodel::V_leak_NF  = 0.00036;  // Max I_leak conductance (mM/ms) NF (AJP 2006)
// HEART FAILURE
const double MembraneHumanVentricleRemodel::V_leak_HF  = 0.000235; // Max I_leak conductance (mM/ms) HF (AJP 2006)
const double MembraneHumanVentricleRemodel::V_xfer     = 0.0038;   // Max I_xfer conductance (mM/ms) (AJP 2006)
#else // AJP 2004
const double MembraneHumanVentricleRemodel::V_maxup	   = 0.000425; // Max I_up conductance (mM/ms) (AJP 2004)
const double MembraneHumanVentricleRemodel::K_up	   = 0.00025;  // Half-sat const of I_up (mM) (AJP 2004)
const double MembraneHumanVentricleRemodel::a_rel      = 0.016464; // Max Ca_sr-dependent I_rel (mM/ms) (AJP 2004)
const double MembraneHumanVentricleRemodel::b_rel      = 0.25;     // Ca_sr half sat const I_rel (mM) (AJP 2004)
const double MembraneHumanVentricleRemodel::c_rel      = 0.008232; // Max Ca_sr-independent I_rel (mM/ms) (AJP 2004)
const double MembraneHumanVentricleRemodel::V_leak	   = 0.00008;  // Max I_leak conductance (ms-1) (AJP 2004)
#endif
const double MembraneHumanVentricleRemodel::K_mCa      = 1.38;     // [Ca2+]i halfsat const I_NaCa (mM)
const double MembraneHumanVentricleRemodel::K_mNai     = 87.5;     // [Na+]i half sat const I_NaCa (mM)
const double MembraneHumanVentricleRemodel::k_sat      = 0.1;      // Saturation factor for I_NaCa
const double MembraneHumanVentricleRemodel::alpha_NaCa = 2.5;	   // Factor enhancing nature of outward I_NaCa
const double MembraneHumanVentricleRemodel::K_mK       = 1;        // [K+]e half-sat const I_NaK (mM)
const double MembraneHumanVentricleRemodel::K_mNa      = 40;       // [Na+]i half-sat const I_NaK (mM)
#ifdef AJPNEW // AJP 2006
const double MembraneHumanVentricleRemodel::k_1f	   = 0.15;	   // R->O and RI->I I_rel trans rate (mM-2*ms-1)
const double MembraneHumanVentricleRemodel::k_2f	   = 0.045;	   // O->I and R->RI I_rel trans rate (mM-1*ms-1)
const double MembraneHumanVentricleRemodel::k_3		   = 0.060;	   // O->R and I->RI I_rel trans rate (ms-1)
const double MembraneHumanVentricleRemodel::k_4		   = 0.005;    // I->O and RI->I I_rel trans rate (ms-1) (source code)
const double MembraneHumanVentricleRemodel::EC		   = 1.5;	   // Casr half sat constant of k_Casr (mM)
const double MembraneHumanVentricleRemodel::max_sr	   = 2.5;	   // Max value of Ca_sr ()
const double MembraneHumanVentricleRemodel::min_sr	   = 1;		   // Min value of Ca_sr ()
const double MembraneHumanVentricleRemodel::Buf_c	   = 0.2;	   // Total cytoplasmic buffer conc (mM)
const double MembraneHumanVentricleRemodel::K_bufc	   = 0.001;	   // Ca_i half-sat const for cyto buffer (mM)
const double MembraneHumanVentricleRemodel::Buf_sr	   = 10;       // Total sacroplasmatic buffer conc (mM)
const double MembraneHumanVentricleRemodel::K_bufsr	   = 0.3;      // Ca_sr half-sat const for SR buffer (mM)
const double MembraneHumanVentricleRemodel::Buf_ss	   = 0.4;      // Total subspace buffer conc (mM)
const double MembraneHumanVentricleRemodel::K_bufss	   = 0.00025;  // Ca_ss half-sat const for SS buffer
#else // AJP 2004
const double MembraneHumanVentricleRemodel::Buf_c	   = 0.15;	   // Total cytoplasmic buffer conc (mM)
const double MembraneHumanVentricleRemodel::K_bufc	   = 0.001;	   // Ca_i half-sat const for cyto buffer (mM)
const double MembraneHumanVentricleRemodel::Buf_sr	   = 10;       // Total sacroplasmatic buffer conc (mM)
const double MembraneHumanVentricleRemodel::K_bufsr	   = 0.3;      // Ca_sr half-sat const for SR buffer (mM)
#endif

// Derived constants for the human ventricle action potential model
// Some commonly used combinations of constants
const double MembraneHumanVentricleRemodel::RT_F         = (R*T)/F;
const double MembraneHumanVentricleRemodel::F_RT         = F/(R*T);
const double MembraneHumanVentricleRemodel::Na_o3        = Na_o*Na_o*Na_o;
#ifndef AJPNEW // AJP 2004
const double MembraneHumanVentricleRemodel::I_Kr_const   = g_Kr*sqrt(K_o/5.4);
const double MembraneHumanVentricleRemodel::I_NaCa_const = k_NaCa/((K_mNai*K_mNai*K_mNai+Na_o3)*(K_mCa+Ca_o)); 
const double MembraneHumanVentricleRemodel::I_NaK_const  = (P_NaK*K_o) / (K_o+K_mK);
#endif
const double MembraneHumanVentricleRemodel::inverseVcF   = 1/(V_c*F);
const double MembraneHumanVentricleRemodel::inverseVcF2  = 1/(2*V_c*F); 
const double MembraneHumanVentricleRemodel::inverseVssF2 = 1/(2*V_ss*F);


#ifdef _MEMBRANE_HUMAN_VENTRICLE_REMODEL_LUT_
// Configure LUT settins
// defines Vmem range for LUT. If Vmem goes outside this range, gate variables are calculated directly
// Its safe to set Vmem range to small, but less efficient. Standard -100 to +50 mV
const double MembraneHumanVentricleRemodel::LUT_VmemMin=-100; // standard -100 mV
const double MembraneHumanVentricleRemodel::LUT_VmemMax=50;   // standard +50 mV
// Resolution in mV for LUT, 0.001 mV is determined to be optimal (as of 01-01-2009)
const double MembraneHumanVentricleRemodel::LUT_resolution=0.001; // 0.001 is standard
// Range for intracellulair K+ in mM. K+ is NOT ALLOWED to get outside of this range during simulations,
// allways made sure this range is large enough otherwise array index out of bounds is possible!!!
const double MembraneHumanVentricleRemodel::LUT_Vmem_Kmin = 14;   // mM intracellulair K+, 14 is standard
const double MembraneHumanVentricleRemodel::LUT_Vmem_Kmax = 1400; // mM intracellulair K+, 1400 is standard

// Set all LookUpTables for the gates to zero
double MembraneHumanVentricleRemodel::LUT_use=0; // 0=not initialized, <0 dont use, >1 use and initialized
double MembraneHumanVentricleRemodel::LUT_timeStep[3]= {0.0, 0.0, 0.0};
double *MembraneHumanVentricleRemodel::LUT_I_Na_tau[3][3]; //[timestep][gate][Vmem]
double *MembraneHumanVentricleRemodel::LUT_I_Na_inf[3]; //[gate][Vmem]
double *MembraneHumanVentricleRemodel::LUT_I_to_rtau[3]; //[timestep][Vmem]
double *MembraneHumanVentricleRemodel::LUT_I_to_stau[3][2]; //[timestep][endo/M/epi][Vmem]
double *MembraneHumanVentricleRemodel::LUT_I_to_rinf;
double *MembraneHumanVentricleRemodel::LUT_I_to_sinf;
double *MembraneHumanVentricleRemodel::LUT_I_Ks_tau[3];
double *MembraneHumanVentricleRemodel::LUT_I_Ks_inf; //[Vmem]
double *MembraneHumanVentricleRemodel::LUT_I_Kr_tau[3][2];
double *MembraneHumanVentricleRemodel::LUT_I_Kr_inf[2];
double *MembraneHumanVentricleRemodel::LUT_I_Kl_total;
double *MembraneHumanVentricleRemodel::LUT_I_NaCa_gamma;
double *MembraneHumanVentricleRemodel::LUT_I_NaCa_gamma_1;
double *MembraneHumanVentricleRemodel::LUT_I_NaK_fNaK;
double *MembraneHumanVentricleRemodel::LUT_I_CaL_tau[3][3];
double *MembraneHumanVentricleRemodel::LUT_I_CaL_inf[3];
double *MembraneHumanVentricleRemodel::LUT_I_CaL_drivingCaForce[2];//[SS/Ca_o][Vmem]

// K+ converterd into voltage over membrane
double MembraneHumanVentricleRemodel::LUT_Vmem_E_Kmin;
double MembraneHumanVentricleRemodel::LUT_Vmem_E_Kmax;
#endif

// Ion valences
const double MembraneHumanVentricleRemodel::z_Na = 1.0;     // Na+ valence
const double MembraneHumanVentricleRemodel::z_K  = 1.0;     // K+ valence
const double MembraneHumanVentricleRemodel::z_Ca = 2.0;     // Ca2+ valence

// Constructor:
// CT_factor is cell type: epi = -1.0, mid = 0.0, and endo = 1.0
// CA_factor is remodeling factor between -1.0 and 1.0
// HF_factor is heart failure factor between 0.0 (nonfailing) and 1.0 (heart failure)
MembraneHumanVentricleRemodel::MembraneHumanVentricleRemodel
	                           (double CT_factor, double CA_factor, double HF_factor)
{
	// Consistency check: cell type factor
	if (CT_factor < MINCELLTYPE || CT_factor > MAXCELLTYPE)
	{
		// ERROR: cell type factor out of range
		cerr << "ERROR: Cell type " << CT_factor << " out of range\n";
		throw Error(ERR_OUT_OF_RANGE);
	}

	// Consistency check: remodeling factor
	if (CA_factor < MINREMODELINGFACTOR || CA_factor > MAXREMODELINGFACTOR)
	{
		// ERROR: Remodeling factor out of range
		cerr << "ERROR: Remodeling factor " << CA_factor << " out of range\n";
		throw Error(ERR_OUT_OF_RANGE);
	}

	// Consistency check: heart failure factor
	if (HF_factor < 0.0 || HF_factor > 1.0)
	{
		// ERROR: Heart failure factor out of range
		cerr << "ERROR: Heart failure factor " << HF_factor << " out of range\n";
		throw Error(ERR_OUT_OF_RANGE);
	}

	// Default initialization
    initialize();

    // Set membrane type for human ventricular membrane behavior (remodeling)
    setMembraneType(MEM_HUMAN_VENTRICLE_REM);

	// Set cell type
	setCellType(CT_factor);

	// Set remodeling factor
	setRemodeling(CA_factor);

	// Set heart failure factor
	heartfailure = HF_factor;

    // Initialize action potential time (last AP was one second before)
    aptime = INITAPTIME;

    // Initialize state variables of human ventricular AP model
	double power = 0; // helper variables to initialize at steady state

#ifdef AJPNEW // AJP 2006
    // Initialize heart failure-related max I_to conductance (nS/pF)
	// Do NOT use [0]! See g_to()
    g_to[0] = g_to_NF[0] + heartfailure * (g_to_HF[0] - g_to_NF[0]);
    g_to[1] = g_to_NF[1] + heartfailure * (g_to_HF[1] - g_to_NF[1]);
    g_to[2] = g_to_NF[2] + heartfailure * (g_to_HF[2] - g_to_NF[2]); 

    // Initialize heart failure-related max I_Ks conductance (nS/pF)
    g_Ks[0] = g_Ks_NF[0] + heartfailure * (g_Ks_HF[0] - g_Ks_NF[0]);
    g_Ks[1] = g_Ks_NF[1] + heartfailure * (g_Ks_HF[1] - g_Ks_NF[1]);
    g_Ks[2] = g_Ks_NF[2] + heartfailure * (g_Ks_HF[2] - g_Ks_NF[2]); 

	// Initialize remaining heart failure-related factors (AJP 2006 only)
    g_K1    = g_K1_NF    + heartfailure * (g_K1_HF    - g_K1_NF);
    g_Kr    = g_Kr_NF    + heartfailure * (g_Kr_HF    - g_Kr_NF);
    k_NaCa  = k_NaCa_NF  + heartfailure * (k_NaCa_HF  - k_NaCa_NF);
    P_NaK   = P_NaK_NF   + heartfailure * (P_NaK_HF   - P_NaK_NF);
    g_bCa   = g_bCa_NF   + heartfailure * (g_bCa_HF   - g_bCa_NF);
    g_bNa   = g_bNa_NF   + heartfailure * (g_bNa_HF   - g_bNa_NF);
    V_maxup = V_maxup_NF + heartfailure * (V_maxup_HF - V_maxup_NF);
    V_leak  = V_leak_NF  + heartfailure * (V_leak_HF  - V_leak_NF);

	// Set constants for the human ventricle action potential model
    // These constants are heart failure-related
    I_Kr_const   = g_Kr * sqrt(K_o/5.4);
    I_NaCa_const = k_NaCa/((K_mNai*K_mNai*K_mNai+Na_o3)*(K_mCa+Ca_o)); 
	I_NaK_const  = (P_NaK*K_o) / (K_o+K_mK);
#endif

#ifdef AJPNEW // AJP 2006
	// Values are adapted to reflect 1Hz equilibrium values, averaged for the endo/mid/epi cell types
	V_rest  = -86.0;     // Resting membrane potential (mV)
	Na_i    = Na_i_rest; // Intracellular concentration of Na+ (mM)
    K_i     = K_i_rest;  // Intracellular concentration of K+ (mM)
	// Ca values vary to much across the epi/mid/endo cell types, therefore separate initialisation
	// range gives initial value for {epi, midwall, endo}
    double Ca_i_range[3]  = {0.0000904, 0.000102, 0.0000884}; // Free cytoplasmic concentration of Ca2+ (mM)
	double Ca_sr_range[3] = {2.95, 3.58, 2.85};    // Free SR concentration of Ca2+ (mM)
	double Ca_ss_range[3] = {0.000213, 0.000236, 0.000211}; // Free SS concentration of Ca2+ (mM)
	// lineair interpolation for cells with mixed characteristics
	if(CT_factor<=0){ //epi to midwall cell
		Ca_i  = -CT_factor*Ca_i_range[0]  + (1.0+CT_factor)*Ca_i_range[1];
		Ca_sr = -CT_factor*Ca_sr_range[0] + (1.0+CT_factor)*Ca_sr_range[1];
		Ca_ss = -CT_factor*Ca_ss_range[0] + (1.0+CT_factor)*Ca_ss_range[1];
	} else { // endo to midwall cells
		Ca_i  = CT_factor*Ca_i_range[2]  + (1.0-CT_factor)*Ca_i_range[1];
		Ca_sr = CT_factor*Ca_sr_range[2] + (1.0-CT_factor)*Ca_sr_range[1];
		Ca_ss = CT_factor*Ca_ss_range[2] + (1.0-CT_factor)*Ca_ss_range[1];
	}
#else // AJP 2004
	V_rest  = -86.2;     // Resting membrane potential (mV)
	Na_i    =  11.6;     // Intracellular concentration of Na+ (mM)
    K_i     = 138.3;     // Intracellular concentration of K+ (mM)
	Ca_i    =   0.00008; // Free cytoplasmic concentration of Ca2+ (mM)
	Ca_sr   =   0.56;    // Free SR concentration of Ca2+ (mM)
	Ca_ss   =   0.00008; // Free SS concentration of Ca2+ (mM)
#endif
	m       = I_Na_minf(V_rest, power);    // I_Na 
	h       = I_Na_hinf(V_rest, power);    // I_Na
	j       = I_Na_jinf(V_rest, power);    // I_Na
	r       = I_to_rinf(V_rest);           // I_to
	s       = I_to_sinf(V_rest, cellType); // I_to, depends on cell type
	x_s     = I_Ks_x_sinf(V_rest);    // I_Ks activation gating variable
	x_r1    = I_Kr_x_r1inf(V_rest);   // I_Kr
	x_r2    = I_Kr_x_r2inf(V_rest);   // I_Kr
#ifdef AJPNEW // AJP 2006
	k_Casr  = max_sr - (max_sr-min_sr)/( 1+(EC/Ca_sr)*(EC/Ca_sr) );  // I_srrel
	k_1     = k_1f/k_Casr;            // I_srrel
	k_2     = k_2f*k_Casr;            // I_srrel
    R_rel   = k_4 / (k_2*Ca_ss+k_4);  // I_srrel
	O_rel   = (k_1*Ca_ss*Ca_ss*R_rel) / (k_3+k_1*Ca_ss*Ca_ss);   // I_srrel
#else // AJP 2004
	g       = 1.0; // I_srrel
#endif
#ifdef AJPNEW // AJP 2006
	d       = I_CaL_dinf(V_rest);    // I_CaL
	f       = I_CaL_finf(V_rest);    // I_CaL  
	f2      = I_CaL_f2inf(V_rest);   // I_CaL
	f_Cass  = 0.6/(1 + (Ca_ss/0.05)*(Ca_ss/0.05)) + 0.4; // I_CaL
#else // AJP 2004
	double alpha, beta, gamma;
	d       = 1 / (1 + exp((-5 - V_rest)/7.5)); // I_CaL
	f       = I_CaL_finf(V_rest); // I_CaL
	alpha   = 1 / (1 + pow((Ca_i/0.000325),8.0));
	beta    = 0.1 / (1 + exp((Ca_i - 0.0005)/0.0001));
	gamma   = 0.2 / (1 + exp((Ca_i - 0.00075)/0.0008));
	f_Ca    = (alpha + beta + gamma + 0.23) / 1.46; // I_CaL
#endif
	Ca_itotal  = Ca_i +  (Ca_i*Buf_c)   / (Ca_i+K_bufc);   // Ca buffering
    Ca_srtotal = Ca_sr + (Ca_sr*Buf_sr) / (Ca_sr+K_bufsr); // Ca buffering
#ifdef AJPNEW // AJP 2006
	Ca_sstotal = Ca_ss + (Ca_ss*Buf_ss) / (Ca_ss+K_bufss); // Ca buffering
#else // AJP 2004
	Ca_sstotal = Ca_itotal; // Ca buffering
#endif

	// Initialize ionic membrane currents of human ventricle AP model
    I_Na   = 0.0;       // Fast Na+ current
    I_Kl   = 0.0;       // Inward rectifier K+ current
    I_to   = 0.0;       // Transient outward K+ current
    I_Kr   = 0.0;       // Rapid delayed rectifier K+ current
    I_Ks   = 0.0;       // Slow delayed rectifier K+ current
    I_CaL  = 0.0;       // L-type Ca2+ current
    I_NaK  = 0.0;       // Na+ - K+ pump current
    I_NaCa = 0.0;       // Na+ / Ca2+ exchanger current
	I_pCa  = 0.0;       // Sarcolemmal Ca2+ pump current
	I_pK   = 0.0;       // Plateau K+ current
    I_bNa  = 0.0;       // Background Na+ current
    I_bCa  = 0.0;       // Background Ca2+ current
    I_ion  = 0.0;       // Total ionic current

    // Initialize Ca2+ related currents
    I_srleak = 0.0;     // Ca2+ leak current from the SR
    I_srup   = 0.0;     // Ca2+ uptake current by the SR
    I_srrel  = 0.0;     // CICR Ca2+ release current from the SR
	I_xfer   = 0.0;     // Diffusive current of Ca2+ from subspace (SS) to cytoplasma

    // Initialize intracellular calcium concentration (mM)
    setCalciumConcentration(Ca_i);

#ifdef _MEMBRANE_HUMAN_VENTRICLE_REMODEL_LUT_
	// only initialize LUT if not already done, ea this is the first cell
	if(LUT_use == 0){
		// timesteps uses the global protected variables
		// values are in microseconds
		double *timesteps=new double[3];
		timesteps[0]=small_mem_timestep; 
		timesteps[1]=medium_mem_timestep; 
		timesteps[2]=large_mem_timestep; 
		LUT_Initialize(timesteps, g_K1);
		delete timesteps;
	}
#endif
}

// Destructor
MembraneHumanVentricleRemodel::~MembraneHumanVentricleRemodel() 
{
    // Nothing
}


// Override method to update axial current (pA/pF)
void MembraneHumanVentricleRemodel::updateAxialCurrent (double Iax, double deltaT)
{    
    // Update ion concentrations for axial current
	// Update intracellular concentration of K+
	// Stimulus current is added to K+ by method updateIonCurrents()
	// NOTE: inverseVcF = 1/(V_c*F)
	K_i -= deltaT * Iax * inverseVcF * C_m;
}


// Override method to set remodeling factor
void MembraneHumanVentricleRemodel::setRemodeling (double value)
{
    // Set remodeling factor
    remodel = max(MINREMODELINGFACTOR,min(MAXREMODELINGFACTOR,value));
}


// Override method to increase remodeling factor
void MembraneHumanVentricleRemodel::increaseRemodeling()
{
    // Increase remodeling factor
    setRemodeling(remodel + INCREASEREMODELING);
}


// Override method to decrease remodeling factor
void MembraneHumanVentricleRemodel::decreaseRemodeling()
{
    // Decrease remodeling factor
    setRemodeling(remodel + DECREASEREMODELING);
}


// Override method to set cell type
void MembraneHumanVentricleRemodel::setCellType (double value)
{
    // Set cell type
    cellType = max(MINCELLTYPE,min(MAXCELLTYPE,value));
}


// Override method to increase cell type
void MembraneHumanVentricleRemodel::increaseCellType()
{
    // Distinguish between epi-midwall and midwill-endo
	if (cellType <= 0.0)
	{
		// Cell type between epi (-1.0) and midwall (0.0)
		// Increase Ca2+ transient by increasing cell type
		// such that cell type moves towards midwall
		// Ensure that cell type remains <= 0.0
		if (cellType + INCREASECELLTYPE <= 0.0)
		{
			setCellType(cellType + INCREASECELLTYPE);
		}
	}
	else
	{
		// Cell type between midwall (0.0) and endo (1.0)
		// Increase Ca2+ transient by decreasing cell type
		// such that cell type moves towards midwall
		// Ensure that cell type remains > 0.0
		if (cellType + DECREASECELLTYPE > 0.0)
		{
			setCellType(cellType + DECREASECELLTYPE);
		}
	}
}


// Override method to decrease cell type
void MembraneHumanVentricleRemodel::decreaseCellType()
{
    // Distinguish between epi-midwall and midwill-endo
	if (cellType <= 0.0)
	{
		// Cell type between epi (-1.0) and midwall (0.0)
		// Decrease Ca2+ transient by decreasing cell type
		// such that cell type moves towards epi
        setCellType(cellType + DECREASECELLTYPE);
	}
	else
	{
		// Cell type between midwall (0.0) and endo (1.0)
		// Decrease Ca2+ transient by increasing cell type
		// such that cell type moves towards endo
		setCellType(cellType + INCREASECELLTYPE);
	}
}


// Override method to update simulation accuracy
void MembraneHumanVentricleRemodel::updateAccuracy (double mempot, Time time)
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
double MembraneHumanVentricleRemodel::updateIonCurrents
                       (double Vmem, double Istim, Time timestep) 
{   
#ifdef _MEMBRANE_HUMAN_VENTRICLE_REMODEL_LUT_
	// check if LookUpTables are used for the gates, Vmem and timestep values are in range
	// if yes, use alternative updateIonCurrents otherwise use standard
	if( (LUT_use > 0) && (LUT_VmemMin<= Vmem) && (LUT_VmemMax>=Vmem) ){
		if(LUT_timeStep[0]==timestep){
			return LUT_updateIonCurrents(Vmem, Istim, timestep, 0);
		} else if (LUT_timeStep[1]==timestep){
			return LUT_updateIonCurrents(Vmem, Istim, timestep, 1);
		} else if (LUT_timeStep[2]==timestep){
			return LUT_updateIonCurrents(Vmem, Istim, timestep, 2);
		}
	}
#endif
	// Equilibrium potentials
    double E_Na;       // Equilibrium potential for Na+
    double E_K;        // Equilibrium potential for K+
    double E_Ca;       // Equilibrium potential for Ca+
	double E_Ks;	   // Equilibrium potential for I_Ks

    // Declaration human atrium AP model help variables
    double deltaT;     // Update time step in milliseconds
    double alpha=0;    // Forward rate constant for gating variable
    double beta=0;     // Backward rate constant for gating variable
	double gamma=0;    // To compute I_CaL
    double tau=0;      // Time constant for gating variable
    double inf=0;      // Steady-state relation for gating variable

    // Declaration of help vars to speed up computation
    //double aux;
	double power=0, temp=0, temp2=0;

    // Update action potential time
    aptime += timestep;

    // Update time step in milliseconds
    deltaT = 0.001 * timestep;

    // Compute equilibrium potentials
    E_Na  = RT_F * log (Na_o / Na_i);
    E_K   = RT_F * log (K_o  / K_i );
    E_Ca  = (1.0/z_Ca) * RT_F * log (Ca_o / Ca_i);
	E_Ks  = RT_F * log( (K_o + p_KNa*Na_o)/(K_i + p_KNa*Na_i) );

	{ // Update I_Na, fast inward Na+ current
		// Update activation gating variable m for I_Na
		tau=I_Na_mtau(Vmem, alpha, beta);
		inf=I_Na_minf(Vmem, power);
		m = inf + (m - inf) * exp( -(deltaT/tau));

		// Update fast inactivation gating variable h for I_Na
		tau=I_Na_htau(Vmem, alpha, beta);
		inf=I_Na_hinf(Vmem, power);
		h = inf + (h - inf) * exp(-(deltaT/tau));

		// Update slow inactivation gating variable j for I_Na
		tau=I_Na_jtau(Vmem, alpha, beta);
		inf=I_Na_jinf(Vmem, power);
		j = inf + (j - inf) * exp(-(deltaT/tau));

		// Update fast inward Na+ current
		I_Na = g_Na * m*m*m * h * j * (Vmem - E_Na);
	}
	
	{ // Update I_to, Transient outward K+ current
		// r
		tau = I_to_rtau(Vmem, power);
        inf = I_to_rinf(Vmem);
		r = inf + (r - inf) * exp(-(deltaT/tau));
		
		// s depends on cellType
		tau = I_to_stau(Vmem, cellType, power, temp, temp2);
		inf = I_to_sinf(Vmem, cellType);
		s = inf + (s - inf) * exp(-(deltaT/tau));

		// Update transient outward K+ current
		// g_to depends on cellType
		I_to = g_toF(cellType,g_to)*r*s*(Vmem-E_K);
	}

	{ // Update I_Ks, Slow delayed rectifier K+ current
		//x_s
		tau = I_Ks_x_stau(Vmem, alpha, beta);

		inf = I_Ks_x_sinf(Vmem);
		x_s = inf + (x_s - inf) * exp(-(deltaT/tau));

		// Update I_Ks
		// g_Ks depends on cellType
		I_Ks = g_KsF(cellType,g_Ks)*x_s*x_s*(Vmem-E_Ks);
	}
	
	{ // Update I_Kr, Rapid Delayed Rectifier K+ Current
		// x_r1
		tau = I_Kr_x_r1tau(Vmem, alpha, beta);
		inf = I_Kr_x_r1inf(Vmem);
		x_r1 = inf + (x_r1 - inf) * exp(-(deltaT/tau));

		// x_r2
		tau = I_Kr_x_r2tau(Vmem, alpha, beta);
		inf = I_Kr_x_r2inf(Vmem);
        x_r2 = inf + (x_r2 - inf) * exp(-(deltaT/tau));

		// Update
		I_Kr = g_Kr*sqrt(K_o/5.4)*x_r1*x_r2*(Vmem-E_K);
	}
	
	{ // I_Kl, inward Rectifier K+ Current
		// x_Kl_inf
		temp = Vmem - E_K;
		inf  = I_Kl_x_Klinf(temp, alpha, beta);

		// Update
		I_Kl = g_K1*sqrt(K_o/5.4)*inf*(Vmem - E_K);
	}

#ifdef AJPNEW // AJP 2006
	{ // I_CaL, L-type Ca2+ Current (AJP 2006)
		// Update d
		tau   = I_CaL_dtau(Vmem, alpha, beta, temp);
		inf   = I_CaL_dinf(Vmem);
		d = inf + (d - inf) * exp( -(deltaT/tau));

		// update f
		tau   = I_CaL_ftau(Vmem, alpha, beta, temp, power);
		inf   = I_CaL_finf(Vmem);
		f = inf + (f - inf) * exp( -(deltaT/tau));

		// update f2
		tau   = I_CaL_f2tau(Vmem, alpha, beta, temp, power);
		inf   = I_CaL_f2inf(Vmem);
		f2 = inf + (f2 - inf) * exp( -(deltaT/tau));

		// update fCass
		temp  = 1 + (Ca_ss/0.05)*(Ca_ss/0.05);
		tau   = 80/temp + 2;
		inf   = 0.6/temp + 0.4;
		f_Cass = inf + (f_Cass - inf) * exp( -(deltaT/tau));

		// Update I_CaL
		temp    = exp( 2*(Vmem-15)*F_RT );
		I_CaL   = g_CaL*d*f*f2*f_Cass*4*(Vmem-15)*F*F_RT*
			      (( 0.25*Ca_ss*temp - Ca_o ) / ( temp-1 ));

		// Multiply I_CaL with factor (1.0 + 0.2*remodel)
		I_CaL  *= 1.0 + 0.2*remodel;
	}
#else
	{ // I_CaL, L-type Ca2+ Current (AJP 2004)
		// Update d
		tau   = I_CaL_dtau(Vmem, alpha, beta, gamma);
		inf   = 1 / (1 + exp((-5-Vmem)/7.5));
		d = inf + (d - inf) * exp( -(deltaT/tau));

		// update f
		inf = 1 / (1 + exp((Vmem+20)/7));
		tau = 1125*exp(-((Vmem+27)*(Vmem+27))/240) +
			  165 / (1 + exp((25-Vmem)/10)) + 80;
		f = inf + (f - inf) * exp( -(deltaT/tau));

		// update f_Ca
		alpha = 1 / (1 + pow((Ca_i/0.000325),8.0));
		beta  = 0.1 / (1 + exp((Ca_i - 0.0005)/0.0001));
		gamma = 0.2 / (1 + exp((Ca_i - 0.00075)/0.0008));
		tau   = 2.0;
		inf   = (alpha + beta + gamma + 0.23) / 1.46;

		if (inf > f_Ca && Vmem > -60)
		{
			// d f_Ca / d t = 0
			// Do not update f_Ca
		}
		else
		{
			// Update f_Ca
		    f_Ca = inf + (f_Ca - inf) * exp( -(deltaT/tau));
		}

		// Update I_CaL
		temp    = exp( 2*Vmem*F_RT );
		I_CaL   = g_CaL*d*f*f_Ca*4*(Vmem*F*F_RT)*
			      ((Ca_i*temp - 0.341*Ca_o) / (temp-1));

		// Multiply I_CaL with factor (1.0 + 0.2*remodel)
		I_CaL  *= 1.0 + 0.2*remodel;
	}
#endif

	{ // I_NaCa, NA+/Ca2+ Exchanger Current
		temp  = Na_i*Na_i*Na_i; // (Na_i)^3
		temp2 = exp( (gamma_NaCa-1)*Vmem*F_RT ); // exp used twice 
		// I_NaCa_const = k_NaCa/((K_mNai*K_mNai*K_mNai+Na_o3)*(K_mCa+Ca_o))
		I_NaCa = (I_NaCa_const * 
			     ( exp( gamma_NaCa*Vmem*F_RT )*temp*Ca_o - temp2*Na_o3*Ca_i*alpha_NaCa ) )/
			     ( 1 + k_sat*temp2 );
	}

	{ // I_NaK, Na+/K+ Pump Current
		I_NaK = I_NaK_const * Na_i / ( I_NaK_fNaK(Vmem)*(Na_i+K_mNa) );
	}
	
	// I_pCa
	I_pCa = g_pCa* (Ca_i)/( K_pCa+Ca_i );

	// I_pK
	I_pK = g_pK * (Vmem-E_K)/(1+exp( (25-Vmem)/5.98 ) );

	{ // I_bNa & I_bCa, Background currents
		I_bNa = g_bNa*(Vmem-E_Na);
		I_bCa = g_bCa*(Vmem-E_Ca);
	}

	{ // Update intracellular concentration of Na+
	    // NOTE: inverseVcF = 1/(V_c*F)
		Na_i -= deltaT * (I_Na + I_bNa + 3*I_NaK + 3*I_NaCa) * inverseVcF * C_m;

		// Ensure stability
        Na_i = (1 - 0.001*deltaT)*Na_i + 0.001*deltaT*Na_i_rest;
	}

	{ // Update intracellular concentration of K+
		// Add stimulus current
		// Axial current is added to K+ by method setAxialCurrent()
		// NOTE: inverseVcF = 1/(V_c*F)
		K_i -= deltaT * (I_Kl + I_to + I_Kr +I_Ks -2*I_NaK + I_pK + Istim) *
			   inverseVcF * C_m;

		// Ensure stability
        K_i = (1 - 0.001*deltaT)*K_i + 0.001*deltaT*K_i_rest;
	}

	/// Calcium dynamics

	// I_srleak (AJP 2006 and AJP 2004)
	I_srleak = V_leak*(Ca_sr - Ca_i);
	
	// I_srup (AJP 2006 and AJP 2004)
	I_srup   = V_maxup / (1+( (K_up*K_up)/(Ca_i*Ca_i) ) );

#ifdef AJPNEW
	//I_xfer (AJP 2006)
	I_xfer   = V_xfer*(Ca_ss-Ca_i);
#endif

#ifdef AJPNEW
	{ // I_srrel (AJP 2006)
		power  = EC/Ca_sr; // to calculate k_Casr
		k_Casr = max_sr - (max_sr-min_sr)/( 1+power*power );
		k_1    = k_1f/k_Casr;
		k_2    = k_2f*k_Casr;
		// calculate Resting state gating variable
		R_rel += deltaT * (k_4*(1-R_rel) - k_2*Ca_ss*R_rel);
		// calculate Open state gating variable
		temp = k_1*Ca_ss*Ca_ss; // save some calculations in O_rel
		O_rel = (temp*R_rel) / (k_3+temp);
		
		// Update I_srrel
		I_srrel = V_rel*O_rel*(Ca_sr-Ca_ss);
	}
#else
    { // I_srrel (AJP 2004)
		// Compute gating variable g
		if (Ca_i <= 0.00035)
		{
			inf = 1 / (1 + pow((Ca_i/0.00035),6.0));
		}
		else
		{
			inf = 1 / (1 + pow((Ca_i/0.00035),16.0));
		}
		tau = 2.0;

		if (inf > g && Vmem > -60)
		{
			// dg/dt = 0
			// Do not update g
		}
		else
		{
			// Update g
			g = inf + (g - inf) * exp( -(deltaT/tau));
		}
		
		// Update I_srrel
		I_srrel = 
		(a_rel * ((Ca_sr*Ca_sr)/((b_rel*b_rel) + (Ca_sr*Ca_sr))) + c_rel) * d * g;
	}
#endif

#ifdef AJPNEW
	{ // Update Ca2+ dynamics (AJP 2006)
        // Update scheme for Ca2+ dynamics is based on source code 
		// made available by K.H.W.J. ten Tusscher
		double Ca_ibufc, Ca_srbuf, Ca_ssbuf;
		double dCa_itotal, dCa_srtotal, dCa_sstotal;
		double bc, cc;

		// Compute buffered Ca2+ concentration in cytoplasma
		Ca_ibufc = (Ca_i*Buf_c)/(Ca_i + K_bufc);

		// Update total Ca2+ concentration in cytoplasma
		// NOTE: inverseVcF2  = 1/(2*V_c*F)
		dCa_itotal = deltaT * 
			         ( -(I_bCa + I_pCa - 2*I_NaCa)*inverseVcF2*C_m - 
			           (I_srup - I_srleak)*(V_sr/V_c) + I_xfer );
		Ca_itotal += dCa_itotal;

        // Update free Ca2+ concentration in cytoplasma
		bc   = Buf_c - Ca_ibufc - dCa_itotal - Ca_i + K_bufc;
		cc   = K_bufc*(Ca_ibufc + dCa_itotal + Ca_i);
		Ca_i = (sqrt(bc*bc + 4*cc) - bc)/2;

		// Compute buffered Ca2+ concentration in SR
		Ca_srbuf = (Ca_sr*Buf_sr)/(Ca_sr + K_bufsr);

		// Update total Ca2+ concentration in SR
		dCa_srtotal = deltaT * (I_srup - I_srrel - I_srleak);
		Ca_srtotal += dCa_srtotal;

		// Update free Ca2+ concentration in SR
		bc    = Buf_sr - Ca_srbuf - dCa_srtotal - Ca_sr + K_bufsr;
		cc    = K_bufsr * (Ca_srbuf + dCa_srtotal + Ca_sr);
		Ca_sr = (sqrt(bc*bc + 4*cc) - bc)/2;

		// Compute buffered Ca2+ concentration in SS
		Ca_ssbuf = (Ca_ss*Buf_ss)/(Ca_ss + K_bufss);

		// Update total Ca2+ concentration in SS
		// NOTE: inverseVssF2 = 1/(2*V_ss*F)
		dCa_sstotal = deltaT * (- I_xfer*(V_c/V_ss) 
			                    + I_srrel*(V_sr/V_ss)
			                    - I_CaL*inverseVssF2*C_m);
		Ca_sstotal += dCa_sstotal;

		// Update free Ca2+ concentration in SS
		bc    = Buf_ss - Ca_ssbuf - dCa_sstotal - Ca_ss + K_bufss;
		cc    = K_bufss * (Ca_ssbuf + dCa_sstotal + Ca_ss);
		Ca_ss = (sqrt(bc*bc + 4*cc) - bc)/2;
	}
#else
    { // Update Ca2+ dynamics (AJP 2004)
        // Update scheme for Ca2+ dynamics is based on source code 
		// made available by K.H.W.J. ten Tusscher
		double Ca_ibufc, Ca_srbuf;
		double dCa_itotal, dCa_srtotal;
		double bc, cc;

		// Compute buffered Ca2+ concentration in cytoplasma
		Ca_ibufc = (Ca_i*Buf_c)/(Ca_i + K_bufc);

		// Update total Ca2+ concentration in cytoplasma
        // NOTE: inverseVcF2  = 1/(2*V_c*F)
		dCa_itotal = deltaT * 
			         ( -(I_CaL + I_bCa + I_pCa - 2*I_NaCa)*inverseVcF2*C_m + 
			             I_srleak - I_srup + I_srrel);
		Ca_itotal += dCa_itotal;

        // Update free Ca2+ concentration in cytoplasma
		bc   = Buf_c - Ca_ibufc - dCa_itotal - Ca_i + K_bufc;
		cc   = K_bufc*(Ca_ibufc + dCa_itotal + Ca_i);
		Ca_i = (sqrt(bc*bc + 4*cc) - bc)/2;

		// Compute buffered Ca2+ concentration in SR
		Ca_srbuf = (Ca_sr*Buf_sr)/(Ca_sr + K_bufsr);

		// Update total Ca2+ concentration in SR
		dCa_srtotal = deltaT * (V_c/V_sr)*(-I_srleak + I_srup - I_srrel);
		Ca_srtotal += dCa_srtotal;

		// Update free Ca2+ concentration in SR
		bc    = Buf_sr - Ca_srbuf - dCa_srtotal - Ca_sr + K_bufsr;
		cc    = K_bufsr * (Ca_srbuf + dCa_srtotal + Ca_sr);
		Ca_sr = (sqrt(bc*bc + 4*cc) - bc)/2;

		// Update total Ca2+ concentration in SS
		Ca_sstotal = Ca_itotal;
		
		// Update free Ca2+ concentration in SS
		Ca_ss = Ca_i;
	}
#endif

	// Set intracellular calcium concentration (mM)
    setCalciumConcentration(Ca_i);

	// I_ion, Calculate the total ionic current
    I_ion = I_Na + I_Kl + I_to + I_Kr + I_Ks + I_CaL + I_NaCa +
            I_NaK + I_pCa + I_pK + I_bCa + I_bNa;

    // Return total ionic current (in pA/pF or microA/cm2)
	// Add stimulus current
	return (I_ion + Istim);
}



// Override method to copy state from other membrane
void MembraneHumanVentricleRemodel::copyState (Membrane *membrane)
{
    // Check membrane type
    if (membrane->getMembraneType() == getMembraneType())
    {
        // Copy specific membrane state
        copyState((MembraneHumanVentricleRemodel*) membrane);
    }
    else
    {
        // Copy generic membrane state
        Membrane::copyState (membrane);
    }
}



// Method to copy state from similar human atrium membrane
void MembraneHumanVentricleRemodel::copyState (MembraneHumanVentricleRemodel *membrane)
{
	cout << "MembraneHumanVentricleRemodel.copyState is not implemented. Dummy method!\n";
/*    // Copy generic state from other membrane
    Membrane::copyState (membrane);

    // Copy action potential time from other membrane
    aptime = membrane->aptime;

    // Copy membrane currents of the human atrial action potential model
    I_Na   = membrane->I_Na;     // Fast inward Na+ current
    I_Kl   = membrane->I_Kl;     // Inward rectifier K+ current
    I_to   = membrane->I_to;     // Transient outward K+ current
    I_Kur  = membrane->I_Kur;    // Ultrarapid delayed rectifier K+ current
    I_Kr   = membrane->I_Kr;     // Rapid delayed outward rectifier K+ current
    I_Ks   = membrane->I_Ks;     // Slow delayed outward rectifier K+ current
    I_CaL  = membrane->I_CaL;    // L-type inward Ca2+ current
    I_pCa  = membrane->I_pCa;    // Sarcoplasmic Ca2+ pump current
    I_NaK  = membrane->I_NaK;    // Na+ - K+ pump current
    I_NaCa = membrane->I_NaCa;   // Na+ / Ca2+ exchanger current
    I_bNa  = membrane->I_bNa;    // Background Na+ current
    I_bCa  = membrane->I_bCa;    // Background Ca2+ current
    I_sac  = membrane->I_sac;    // Stretch-activated current
    I_ion  = membrane->I_ion;    // Total ionic current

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
    g_sac            = membrane->g_sac;             // Max I_sac conductance
    stretch          = membrane->stretch;           // Stretch
    sarcomere_length = membrane->sarcomere_length;  // Sarcomere length

    // Copy state variables for remodeling of I_CaL and I_to
    remodel          = membrane->remodel;           // Remodeling factor
*/
}



// Override method to print state
void MembraneHumanVentricleRemodel::print()
{
    // Print membrane state
    Membrane::print();

    // Print action potential time
    cout << "Action potential time : " << aptime << "\n";

    // Print ionic currents of human ventricular AP model
    cout << "I_Na   = " << I_Na   << "\n";
    cout << "I_Kl   = " << I_Kl   << "\n";
    cout << "I_to   = " << I_to   << "\n";
    cout << "I_Kr   = " << I_Kr   << "\n";
    cout << "I_Ks   = " << I_Ks   << "\n";
    cout << "I_CaL  = " << I_CaL  << "\n";
    cout << "I_pCa  = " << I_pCa  << "\n";
    cout << "I_NaK  = " << I_NaK  << "\n";
    cout << "I_NaCa = " << I_NaCa << "\n";
    cout << "I_bNa  = " << I_bNa  << "\n";
    cout << "I_bCa  = " << I_bCa  << "\n";
    cout << "I_ion  = " << I_ion  << "\n";
}



// Override method to write membrane information to file
void MembraneHumanVentricleRemodel::writeInfo (ostream *file)
{
	// Write membrane information to file
	*file << "% Human Ventricular AP membrane behaviour\n";
    *file << "% Membrane state information:\n";
	*file << "%     1. Fast Na+ current (I_Na)\n";
    *file << "%     2. Inward rectifier K+ current (I_K1)\n";
    *file << "%     3. Transient outward K+ current (I_to)\n";
    *file << "%     4. Rapid delayed rectifier K+ current (I_Kr)\n";
    *file << "%     5. Slow delayed rectifier K+ current (I_Ks)\n";
    *file << "%     6. L-type Ca2+ current (I_CaL)\n";
    *file << "%     7. Na+ - K+ pump current (I_NaK)\n";
    *file << "%     8. Na+ / Ca2+ exchanger current (I_NaCa)\n";
    *file << "%     9. Sarcolemmal Ca2+ pump current (I_pCa)\n";
	*file << "%    10. Plateau K+ current (I_pK)\n";
    *file << "%    11. Background Na+ current (I_bNa)\n";
    *file << "%    12. Background Ca2+ current (I_bCa)\n";
    *file << "%    13. Total ionic current (I_ion)\n";
    *file << "%    14. Calcium-induced calcium release current (I_srrel)\n";
    *file << "%    15. SR Ca2+ pump current(I_srup)\n";
    *file << "%    16. SR Ca2+ leak current(I_srleak)\n";
    *file << "%    17. Diffusive Ca2+ current between subspace (SS) and cytoplasma (I_xfer)\n";
	*file << "%    18. Intracellular Na+ concentration (Na_i)\n";
    *file << "%    19. Intracellular K+ concentration (K_i)\n";
	*file << "%    20. Free cytoplasmic Ca2+ concentration (Ca_i)\n";
	*file << "%    21. Free SR Ca2+ concentration (Ca_sr)\n";
	*file << "%    22. Free SS Ca2+ concentration (Ca_ss)\n";
	*file << "%    23. Total cytoplasmic Ca2+ concentration (Ca_itotal)\n";
	*file << "%    24. Total SR Ca2+ concentration (Ca_srtotal)\n";
	*file << "%    25. Total SS Ca2+ concentration (Ca_sstotal)\n";
    *file << "%    26. Action potential time (microseconds)\n";
    *file << "%    27. Remodeling parameter between -1.0 and 1.0\n";
}


// Override method to write membrane state to file
void MembraneHumanVentricleRemodel::writeState (ostream *file)
{
	// Write membrane state to file
    Membrane::writeState (file);

	// Write ionic currents of human ventricular  AP model to file
    *file << I_Na   << "\t" << I_Kl   << "\t";
    *file << I_to   << "\t" << I_Kr   << "\t";
    *file << I_Ks   << "\t" << I_CaL  << "\t";
    *file << I_NaK  << "\t" << I_NaCa << "\t";
    *file << I_pCa  << "\t" << I_pK   << "\t";
    *file << I_bNa  << "\t" << I_bCa  << "\t";
    *file << I_ion  << "\t";

	// Write SR Ca2+ currents to file
	*file << I_srrel << "\t" << I_srup << "\t";
	*file << I_srleak << "\t" << I_xfer << "\t";

	// Write intracellular Na+ and K+ concentrations to file
	*file << Na_i << "\t" << K_i << "\t";

	// Write free Ca2+ concentrations to file
	*file << Ca_i << "\t" << Ca_sr << "\t";
	*file << Ca_ss << "\t";

	// Write total Ca2+ concentrations to file
	*file << Ca_itotal << "\t" << Ca_srtotal << "\t";
	*file << Ca_sstotal << "\t";

    // Write action potential time to file
    *file << aptime << "\t";

    // Write remodeling parameter to file
    *file << remodel << "\t";
}



// Override method to write entire membrane state to log file
void MembraneHumanVentricleRemodel::writeLogFile (ostream *file)
{	
    // Write membrane state to file
    Membrane::writeLogFile (file);

    // Write action potential time to file
    *file << aptime << "\t";

	// Write type of ventricle cell to file
	*file << cellType << "\t";

	// Write remodeling factor to file
    *file << remodel << "\t";
 
	// Write heart failure factor to file
    *file << heartfailure << "\t";

    // Write ionic currents of human ventricular AP model to file
    *file << I_Na   << "\t" << I_Kl   << "\t";
    *file << I_to   << "\t" << I_Kr   << "\t";
	*file << I_Ks   << "\t" << I_CaL  << "\t"; 
    *file << I_NaK  << "\t" << I_NaCa << "\t";
    *file << I_pCa  << "\t" << I_pK   << "\t";
    *file << I_bNa  << "\t" << I_bCa  << "\t";
    *file << I_ion  << "\t";

    // Write Ca2+ related currents of ventricular AP model to file
    *file << I_srleak << "\t" << I_srup << "\t";
	*file << I_srrel  << "\t" << I_xfer << "\t";

    // Write state variables of human ventricular AP model to file
    *file << V_rest	<< "\t"		<< Na_i    << "\t"	<< K_i     << "\t";
    *file << Ca_i	<< "\t"		<< Ca_sr   << "\t"	<< Ca_ss   << "\t";
	*file << m		<< "\t"		<< h	   << "\t"	<< j	   << "\t";
	*file << r		<< "\t"		<< s	   << "\t"	<< x_s	   << "\t";
	*file << x_r1	<< "\t"		<< x_r2    << "\t";

	#ifdef AJPNEW // AJP 2006
		*file << k_Casr	<< "\t"		<< k_1	   << "\t"	<< k_2	   << "\t";
		*file << R_rel	<< "\t"		<< O_rel   << "\t"	<< d	   << "\t";
		*file << f		<< "\t"		<< f2	   << "\t"	<< f_Cass  << "\t";
	#else
		*file << g		<< "\t"		<< d	   << "\t"	<< f	  << "\t";
		*file << f_Ca   << "\t";
	#endif
	
	*file << Ca_itotal << "\t" << Ca_srtotal << "\t" << Ca_sstotal << "\t";
}


// Override method to read entire membrane state from log file
void MembraneHumanVentricleRemodel::readLogFile (Scanner *scanner)
{
	//cout << "MembraneHumanVentricleRemodel.readLogFile is not implemented. Dummy method!\n";
	
    // Read membrane state from file
    Membrane::readLogFile (scanner);

    // Read action potential time from file
    aptime = (Time) scanner->expectInt();

	// Read type of ventricle cell from file
	cellType = scanner->expectDouble();

	// Read remodeling factor from file
    remodel = scanner->expectDouble();
 
	// Read heart failure factor from file
    heartfailure = scanner->expectDouble();

    // Read ionic currents of human ventricular AP model from file
    I_Na   = scanner->expectDouble();
    I_Kl   = scanner->expectDouble();
    I_to   = scanner->expectDouble();
    I_Kr   = scanner->expectDouble();
    I_Ks   = scanner->expectDouble();
    I_CaL  = scanner->expectDouble();
    I_NaK  = scanner->expectDouble();
    I_NaCa = scanner->expectDouble();
	I_pCa  = scanner->expectDouble();
    I_pK   = scanner->expectDouble();
	I_bNa  = scanner->expectDouble();
    I_bCa  = scanner->expectDouble();
    I_ion  = scanner->expectDouble();

    // Read Ca2+ related currents of human ventricular AP model from file
    I_srleak  = scanner->expectDouble();
    I_srup    = scanner->expectDouble();
    I_srrel   = scanner->expectDouble();
    I_xfer    = scanner->expectDouble();
    
    // Read state variables of human ventricular AP model from file
    V_rest    = scanner->expectDouble();
    Na_i      = scanner->expectDouble();
    K_i       = scanner->expectDouble();
    Ca_i      = scanner->expectDouble();
    Ca_sr     = scanner->expectDouble();
    Ca_ss     = scanner->expectDouble();
    m	      = scanner->expectDouble();
	h	      = scanner->expectDouble();
	j	      = scanner->expectDouble();
	r	      = scanner->expectDouble();
	s	      = scanner->expectDouble();
	x_s	      = scanner->expectDouble();
	x_r1      = scanner->expectDouble();
	x_r2      = scanner->expectDouble();

	#ifdef AJPNEW // AJP 2006
		k_Casr    = scanner->expectDouble();
		k_1       = scanner->expectDouble();
		k_2       = scanner->expectDouble();
		R_rel     = scanner->expectDouble();
		O_rel     = scanner->expectDouble();
		d         = scanner->expectDouble();
		f         = scanner->expectDouble();
		f2        = scanner->expectDouble();
		f_Cass	  = scanner->expectDouble();
	#else
		g         = scanner->expectDouble();
		d         = scanner->expectDouble();
		f         = scanner->expectDouble();
		f_Ca      = scanner->expectDouble();
	#endif

    Ca_itotal       = scanner->expectDouble();
    Ca_srtotal      = scanner->expectDouble();
	Ca_sstotal      = scanner->expectDouble();

	// Set calcium concentration
	setCalciumConcentration(Ca_i);

#ifdef AJPNEW // AJP 2006
    // Initialize heart failure-related max I_to conductance (nS/pF)
	// Do NOT use [0]! See g_to()
    g_to[0] = g_to_NF[0] + heartfailure * (g_to_HF[0] - g_to_NF[0]);
    g_to[1] = g_to_NF[1] + heartfailure * (g_to_HF[1] - g_to_NF[1]);
    g_to[2] = g_to_NF[2] + heartfailure * (g_to_HF[2] - g_to_NF[2]); 

    // Initialize heart failure-related max I_Ks conductance (nS/pF)
    g_Ks[0] = g_Ks_NF[0] + heartfailure * (g_Ks_HF[0] - g_Ks_NF[0]);
    g_Ks[1] = g_Ks_NF[1] + heartfailure * (g_Ks_HF[1] - g_Ks_NF[1]);
    g_Ks[2] = g_Ks_NF[2] + heartfailure * (g_Ks_HF[2] - g_Ks_NF[2]); 

	// Initialize remaining heart failure-related factors (AJP 2006 only)
    g_K1    = g_K1_NF    + heartfailure * (g_K1_HF    - g_K1_NF);
    g_Kr    = g_Kr_NF    + heartfailure * (g_Kr_HF    - g_Kr_NF);
    k_NaCa  = k_NaCa_NF  + heartfailure * (k_NaCa_HF  - k_NaCa_NF);
    P_NaK   = P_NaK_NF   + heartfailure * (P_NaK_HF   - P_NaK_NF);
    g_bCa   = g_bCa_NF   + heartfailure * (g_bCa_HF   - g_bCa_NF);
    g_bNa   = g_bNa_NF   + heartfailure * (g_bNa_HF   - g_bNa_NF);
    V_maxup = V_maxup_NF + heartfailure * (V_maxup_HF - V_maxup_NF);
    V_leak  = V_leak_NF  + heartfailure * (V_leak_HF  - V_leak_NF);
#endif
}

inline double MembraneHumanVentricleRemodel::I_Na_mtau(double Vmem, double alpha, double beta){
	alpha = 1/(1 + exp((-60-Vmem)/5));
	beta  = 0.1/(1 + exp((Vmem+35)/5)) + 0.1/(1 + exp((Vmem-50)/200));
	return alpha*beta;
}

inline double MembraneHumanVentricleRemodel::I_Na_minf(double Vmem, double power){
	power = 1 + exp((-56.86-Vmem)/9.03);
	return 1/(power*power);
}

inline double MembraneHumanVentricleRemodel::I_Na_htau(double Vmem, double alpha, double beta){
	if(Vmem<-40){
		alpha = 0.057*exp(-(Vmem+80)/6.8);
		beta  = 2.7*exp(0.079*Vmem) + 3.1e5*exp(0.3485*Vmem);
	} else{ //Vmem >= -40mV
		alpha = 0;
		beta  = 0.77 / (0.13*(1 + exp(-(Vmem+10.66)/11.1)));
	}
	return 1/(alpha+beta);
}

inline double MembraneHumanVentricleRemodel::I_Na_hinf(double Vmem, double power){
	power = 1 + exp((Vmem + 71.55)/7.43);
	return 1/(power*power);
}


inline double MembraneHumanVentricleRemodel::I_Na_jtau(double Vmem, double alpha, double beta){
	if(Vmem < -40){
		alpha	= (( -2.5428e4*exp(0.2444*Vmem) -6.948e-6*exp(-0.04391*Vmem))*(Vmem+37.78)) /
			      (1 + exp(0.311*(Vmem+79.32)));
		beta	= (0.02424*exp(-0.01052*Vmem)) / (1 + exp(-0.1378*(Vmem + 40.14)));
	} else { // Vmem >= -40mV
		alpha   = 0;
		beta    = (0.6*exp(0.057*Vmem)) / (1 + exp(-0.1*(Vmem + 32)));
	}
	return 1/(alpha+beta);
}

inline double MembraneHumanVentricleRemodel::I_Na_jinf(double Vmem, double power){
	power = 1 + exp((Vmem + 71.55)/7.43);
	return 1/(power*power);
}

inline double MembraneHumanVentricleRemodel::I_to_rtau(double Vmem, double power){
	power = Vmem + 40;
	return 9.5*exp(-(power*power)/1800) + 0.8;
}

inline double MembraneHumanVentricleRemodel::I_to_rinf(double Vmem){
	return 1 / (1 + exp((20 - Vmem)/6));
}

inline double MembraneHumanVentricleRemodel::I_to_stau(double Vmem, double cellType,
									double power, double tau_epiM, double tau_endo){
	// For epicardial and M cells
	power    = Vmem + 45;
	tau_epiM = 85*exp( -(power*power)/320 ) + 5 / ( 1+exp((Vmem-20)/5) ) + 3;

	// Determine return value depending on cell type
    // Epicardial cell  : cellType = -1.0
    // M cell           : cellType =  0.0
    // Endocardial cell : cellType =  1.0
	if (cellType <= 0.0)
	{
		// Epicardial cell or M cell
		return tau_epiM;
	}
	else // 0.0 < cellType <= 1.0
	{   
        // For endocardial cells
	    power    = Vmem + 67;
	    tau_endo = 1000*exp( -(power*power)/1000 ) + 8;

		// Interpolate between M cell (0.0) and endocardial cell (1.0)
		return (1.0 - cellType)*tau_epiM + cellType*tau_endo;
	}
}

inline double MembraneHumanVentricleRemodel::I_to_sinf(double Vmem, double cellType){
    // Determine return value depending on cell type
    // Epicardial cell  : cellType = -1.0
    // M cell           : cellType =  0.0
    // Endocardial cell : cellType =  1.0
	if (cellType <= 0.0)
	{
		// Epicardial cell or M cell
		return 1 / (1 + exp((Vmem + 20)/5));
	}
	else // 0.0 < cellType <= 1.0
	{   
		// Interpolate between M cell (0.0) and endocardial cell (1.0)
		return 1 / (1 + exp((Vmem + 20 + cellType*8)/5));
	}
}

inline double MembraneHumanVentricleRemodel::I_Ks_x_stau(double Vmem, double alpha, double beta){
#ifdef AJPNEW // AJP 2006
	alpha = 1400/(sqrt( 1+exp( (5-Vmem)/6 ) ));
	beta = 1/( 1+exp( (Vmem-35)/15 ) );
	return alpha*beta+80;
#else
	alpha = 1100 / sqrt(1 + exp((-10 - Vmem)/6));
	beta  = 1 / (1 + exp((Vmem - 60)/20));
	tau   = alpha * beta;
#endif
}

inline double MembraneHumanVentricleRemodel::I_Ks_x_sinf(double Vmem){
	return 1/( 1+exp( (-5-Vmem)/14 ) );
}

inline double MembraneHumanVentricleRemodel::I_Kr_x_r1tau(double Vmem, double alpha, double beta){
	alpha = 450/( 1+exp( (-45-Vmem)/10 ) );
	beta = 6/( 1+exp( (Vmem+30)/11.5 ) );
	return alpha*beta;
}

inline double MembraneHumanVentricleRemodel::I_Kr_x_r1inf(double Vmem){
	return 1/( 1+exp( (-26-Vmem)/7 ) );
}

inline double MembraneHumanVentricleRemodel::I_Kr_x_r2tau(double Vmem, double alpha, double beta){
	alpha = 3/( (1+exp( (-60-Vmem)/20 ) ) );
	beta = 1.12/( 1+exp( (Vmem-60)/20 ) );
	return alpha*beta;
}

inline double MembraneHumanVentricleRemodel::I_Kr_x_r2inf(double Vmem){
	return 1/( 1+exp( (Vmem+88)/24 ) );
}

inline double MembraneHumanVentricleRemodel::I_Kl_x_Klinf(double VmemE_K, double alpha, double beta){
	alpha = 0.1/( 1+exp( 0.06*(VmemE_K-200) ) ) ;
	beta = (3*exp( 0.0002*(VmemE_K+100) ) + exp( 0.1*(VmemE_K-10) ))/
			(1+exp( -0.5*VmemE_K ));
	return alpha /(alpha+beta);
}

inline double MembraneHumanVentricleRemodel::I_NaK_fNaK(double Vmem){
	return 1 + 0.1245*exp( -0.1*Vmem*F_RT ) + 0.0353*exp(-Vmem*F_RT);
}

// Compute g_Ks based on cellType, use linear interpolation
inline double MembraneHumanVentricleRemodel::g_KsF(double cellType, double g_Ks[]){
    // Determine return value depending on cell type
    // Epicardial cell  : cellType = -1.0
    // M cell           : cellType =  0.0
    // Endocardial cell : cellType =  1.0
	if (cellType <= 0.0)
	{
		// Interpolate between epicardial (-1.0) and M cell (0.0)
		return -cellType*g_Ks[0] + (1+cellType)*g_Ks[1];
	}
	else // 0.0 < cellType <= 1.0
	{   
		// Interpolate between M cell (0.0) and endocardial cell (1.0)
		return (1-cellType)*g_Ks[1] + cellType*g_Ks[2];
	}
}

// Compute g_to based on cellType, use linear interpolation
inline double MembraneHumanVentricleRemodel::g_toF(double cellType, double g_to[]){
    // Determine return value depending on cell type
    // Epicardial cell  : cellType = -1.0
    // M cell           : cellType =  0.0
    // Endocardial cell : cellType =  1.0
	if (cellType <= 0.0)
	{
		// Interpolate between epicardial (-1.0) and M cell (0.0)
		// return -cellType*g_to[0] + (1+cellType)*g_to[1];
		// Assume g_to[0] == g_to[1]
		return g_to[1];
	}
	else // 0.0 < cellType <= 1.0
	{   
		// Interpolate between M cell (0.0) and endocardial cell (1.0)
		return (1-cellType)*g_to[1] + cellType*g_to[2];
	}
}

inline double MembraneHumanVentricleRemodel::I_CaL_dtau(double Vmem, double alpha, double beta, double gamma){
	alpha  = 1.4 /( 1+exp( (-35-Vmem)/13 ) ) + 0.25;;
	beta   = 1.4 / (1+exp( (Vmem+5)/5 ) );
	gamma  = 1 / (1+exp( (50-Vmem)/20 ) );
	return alpha*beta + gamma;
}

inline double MembraneHumanVentricleRemodel::I_CaL_dinf(double Vmem){
	return 1 / (1+exp( (-8-Vmem)/7.5 ) );
}

inline double MembraneHumanVentricleRemodel::I_CaL_ftau(double Vmem, double alpha, double beta, double gamma, double power){
	power  = Vmem+27;
    alpha  = 1102.5*exp(-(power*power)/225);
	beta   = 200/( 1+exp( (13-Vmem)/10 ) );
	gamma  = 180/( 1+exp( (Vmem+30)/10 ) ) + 20;
	return alpha + beta + gamma;
}

inline double MembraneHumanVentricleRemodel::I_CaL_finf(double Vmem){
	return 1/( 1+exp( (Vmem+20)/7 ) );
}

inline double MembraneHumanVentricleRemodel::I_CaL_f2tau(double Vmem, double alpha, double beta, double gamma, double power){
	power  = Vmem+25;
	alpha  = 600*exp(-(power*power)/170);
	beta   = 31/( 1+exp( (25-Vmem)/10 ) );
	gamma  = 16/( 1+exp( (Vmem+30)/10 ) );
	return alpha + beta + gamma;
}

inline double MembraneHumanVentricleRemodel::I_CaL_f2inf(double Vmem){
	return 0.67/( 1+exp( (Vmem+35)/7 ) ) + 0.33;
}


#ifdef _MEMBRANE_HUMAN_VENTRICLE_REMODEL_LUT_
/* LUT optimization, general information
To increase code speed if _MEMBRANE_HUMAN_VENTRICLE_REMODEL_LUT_ is defined lookup tables
are used for most gating variables instead of calculating a large number of expensive exp()
functions. Vmem is generally used index variable, except for I_Kl where (Vmem-E_K) is used.
*/

/* LUT_Initialize
Generates lookuptables for most gating variables, greatly speeding up calculations
Not viable for single cell simulations due to startup cost.

timeStep[3] = array containing step sizes in us
*/
void MembraneHumanVentricleRemodel::LUT_Initialize(double *timeStep, double g_K1){
	double temp=0, temp2=0;
	int nrOfTimeSteps=0, nrVmemSteps;
	
	// check if already initialized
	if(LUT_use>0){
		cerr << "ERROR: Function already initialized!\n";
        throw Error (ERR_FUNCERROR);
		return;
	}
	
	// check if NOT to use LUT
	if(LUT_VmemMin==LUT_VmemMax){
		LUT_use=-1; // don't use LUT
		return;
	}
	// check resoltion input
	if(LUT_resolution==0 || LUT_resolution < 0){
		cerr << "ERROR: Gate lookuptable resolution out of range!\n";
        throw Error (ERR_OUT_OF_RANGE);
	}

	// check if Min and Max are not swapped
	if(LUT_VmemMin>LUT_VmemMax){
		cerr << "ERROR: Vmem --> min > max in LUT settings!\n";
        throw Error (ERR_OUT_OF_RANGE);
	}

	if( LUT_Vmem_Kmin > LUT_Vmem_Kmax ){
		cerr << "ERROR: K_i --> min > max in LUT settings!\n";
        throw Error (ERR_OUT_OF_RANGE);
	}
	// Translate K_imin and K_imax concentrations to voltages and store
	// resulting Vmem-E_K(min/max) values
	LUT_Vmem_E_Kmin = LUT_VmemMin - log(K_o/LUT_Vmem_Kmin) / F_RT;
	LUT_Vmem_E_Kmax = LUT_VmemMax - log(K_o/LUT_Vmem_Kmax) / F_RT;

	// check timeStep, at least first value should be non zero
	if(timeStep[0]==0){
		cerr << "ERROR: Gate lookuptable first timestep has length zero!\n";
        throw Error (ERR_OUT_OF_RANGE);
	}
	// store timeStep locally, check no doubles are stored
	LUT_timeStep[0]=timeStep[0];
	nrOfTimeSteps=1;
	if(LUT_timeStep[0]!=timeStep[1]){
		LUT_timeStep[1]=timeStep[1];
		nrOfTimeSteps++;
	}
	if(LUT_timeStep[0]!=timeStep[2] && timeStep[2]!=0 && (nrOfTimeSteps==1 || LUT_timeStep[1]!=timeStep[2]) ){
		LUT_timeStep[nrOfTimeSteps]=timeStep[2];
		nrOfTimeSteps++;
	} 
	
	// All good to go, lookUpTables are used and will be initialized
	LUT_use=1;
	
	// Setup some helper variables
	double alpha=0, beta=0, gamma=0, power=0, inf1=0, tau1=0, gate1=0, inf2=0, tau2=0, gate2=0, inf3=0, tau3=0, gate3=0;
	
	// calculate nr of steps
	nrVmemSteps = static_cast<int> ( (LUT_VmemMax-LUT_VmemMin)/LUT_resolution + 1.0 ); 

	/// Initialize all LUT arrays
	for(int i=0; i<nrOfTimeSteps; i++){
		// create all arrays for particular timestepsize
		LUT_I_Na_tau[i][0]     = new double[nrVmemSteps];
		LUT_I_Na_tau[i][1]     = new double[nrVmemSteps];
		LUT_I_Na_tau[i][2]     = new double[nrVmemSteps];
		LUT_I_to_rtau[i]       = new double[nrVmemSteps];
		LUT_I_to_stau[i][0]    = new double[nrVmemSteps];
		LUT_I_to_stau[i][1]    = new double[nrVmemSteps];
		LUT_I_Ks_tau[i]        = new double[nrVmemSteps];
		LUT_I_Kr_tau[i][0]     = new double[nrVmemSteps];
		LUT_I_Kr_tau[i][1]     = new double[nrVmemSteps];
		LUT_I_CaL_tau[i][0]    = new double[nrVmemSteps];
		LUT_I_CaL_tau[i][1]    = new double[nrVmemSteps];
		LUT_I_CaL_tau[i][2]    = new double[nrVmemSteps];
	}
	LUT_I_Na_inf[0]            = new double[nrVmemSteps];
	LUT_I_Na_inf[1]            = new double[nrVmemSteps];
	LUT_I_Na_inf[2]            = LUT_I_Na_inf[1]; // h and j channel have same inf formula
	LUT_I_to_rinf              = new double[nrVmemSteps];
    // needs to be extended 8mV because result depends on cellType, giving 8mV shift!
	LUT_I_to_sinf              = new double[nrVmemSteps + static_cast<int>(8.0 / LUT_resolution)];
	LUT_I_Ks_inf               = new double[nrVmemSteps];
	// depends on (Vmem-E_K) therefore adjusted range
	LUT_I_Kl_total             = new double[ nrVmemSteps + static_cast<int> ((LUT_Vmem_E_Kmax-LUT_Vmem_E_Kmin)/LUT_resolution) ]; 
	LUT_I_NaCa_gamma           = new double[nrVmemSteps];
	LUT_I_NaCa_gamma_1         = new double[nrVmemSteps];
	LUT_I_NaK_fNaK             = new double[nrVmemSteps];
	LUT_I_Kr_inf[0]            = new double[nrVmemSteps];
	LUT_I_Kr_inf[1]            = new double[nrVmemSteps];
	LUT_I_CaL_inf[0]         = new double[nrVmemSteps];
	LUT_I_CaL_inf[1]         = new double[nrVmemSteps];
	LUT_I_CaL_inf[2]         = new double[nrVmemSteps];
	LUT_I_CaL_drivingCaForce[0] = new double[nrVmemSteps];
	LUT_I_CaL_drivingCaForce[1] = new double[nrVmemSteps];

	//// Calculate all the LUT for all Ionic gating variables, as far as possible
	// model time is in micro seconds, while all currents are in miliseconds
	// create a separate timeStemp list in miliseconds
	double timeStep_ms[3];
	for(int i=0; i<nrOfTimeSteps; i++) {timeStep_ms[i]=0.001*timeStep[i];}
	
	
	double Vmem=LUT_VmemMin; // start at lowest Vmem

	// run over entire Vmem span [Min, Max]
	for(int i=0; i<nrVmemSteps; i++){
		// Calculate I_Na gate
		tau1  = I_Na_mtau(Vmem, alpha, beta);
		tau2  = I_Na_htau(Vmem, alpha, beta);
		tau3  = I_Na_jtau(Vmem, alpha, beta);		
		for(int j=0;j<nrOfTimeSteps;j++){
			LUT_I_Na_tau[j][0][i]   = exp(-timeStep_ms[j]/tau1);
			LUT_I_Na_tau[j][1][i]   = exp(-timeStep_ms[j]/tau2);
			LUT_I_Na_tau[j][2][i]   = exp(-timeStep_ms[j]/tau3);
		}
		LUT_I_Na_inf[0][i]  = I_Na_minf(Vmem, power);
		LUT_I_Na_inf[1][i]  = I_Na_hinf(Vmem, power);

		// Calculate Ito
		tau1  = I_to_rtau(Vmem, power);
		tau2  = I_to_stau(Vmem, -1, power, alpha, beta);
		tau3  = I_to_stau(Vmem, 1, power, alpha, beta);
		for(int j=0;j<nrOfTimeSteps;j++){
			LUT_I_to_rtau[j][i]     = exp(-timeStep_ms[j]/tau1);
			LUT_I_to_stau[j][0][i]  = exp(-timeStep_ms[j]/tau2);
			LUT_I_to_stau[j][1][i]  = exp(-timeStep_ms[j]/tau3);
		}
		LUT_I_to_rinf[i]    = I_to_rinf(Vmem);
		// only 1 cellType needed here due to optimization using Vmem shift
		LUT_I_to_sinf[i]    = I_to_sinf(Vmem, -1);		

		// Calculate I_Ks
		tau1  = I_Ks_x_stau(Vmem, alpha, beta);
		for(int j=0;j<nrOfTimeSteps;j++){
			LUT_I_Ks_tau[j][i]   = exp(-timeStep_ms[j]/tau1);
		}
		LUT_I_Ks_inf[i]  = I_Ks_x_sinf(Vmem);

		// Calculate I_Kr
		tau1  = I_Kr_x_r1tau(Vmem, alpha, beta);
		tau2  = I_Kr_x_r2tau(Vmem, alpha, beta);
		for(int j=0;j<nrOfTimeSteps;j++){
			LUT_I_Kr_tau[j][0][i]   = exp(-timeStep_ms[j]/tau1);
			LUT_I_Kr_tau[j][1][i]   = exp(-timeStep_ms[j]/tau2);
		}
		LUT_I_Kr_inf[0][i]  = I_Kr_x_r1inf(Vmem);
		LUT_I_Kr_inf[1][i]  = I_Kr_x_r2inf(Vmem);
		
		// Calculate I_NaCa
		LUT_I_NaCa_gamma[i]   = exp( gamma_NaCa*Vmem*F_RT);
		LUT_I_NaCa_gamma_1[i] = exp( (gamma_NaCa-1)*Vmem*F_RT);


		// Calculate I_NaK
		LUT_I_NaK_fNaK[i]        = I_NaK_fNaK(Vmem);

		// Calculate I_CaL
		tau1  = I_CaL_dtau(Vmem, alpha, beta, gamma);
		tau2  = I_CaL_ftau(Vmem, alpha, beta, gamma, power);
		tau3  = I_CaL_f2tau(Vmem, alpha, beta, gamma, power);		
		for(int j=0;j<nrOfTimeSteps;j++){
			LUT_I_CaL_tau[j][0][i]   = exp(-timeStep_ms[j]/tau1);
			LUT_I_CaL_tau[j][1][i]   = exp(-timeStep_ms[j]/tau2);
			LUT_I_CaL_tau[j][2][i]   = exp(-timeStep_ms[j]/tau3);
		}
		LUT_I_CaL_inf[0][i]  = I_CaL_dinf(Vmem);
		LUT_I_CaL_inf[1][i]  = I_CaL_finf(Vmem);
		LUT_I_CaL_inf[2][i]  = I_CaL_f2inf(Vmem);

		// I_CaL driving force requires two separate lookuptables
		// one for Ca_ss and one for Ca_o (<- constant)
		temp = g_CaL*4*(Vmem-15)*F*F_RT;
		temp2 = exp( 2*(Vmem-15)*F_RT );
		LUT_I_CaL_drivingCaForce[0][i] = temp*0.25*temp2 / (temp2-1);
		LUT_I_CaL_drivingCaForce[1][i] = temp*Ca_o / (temp2-1);

		Vmem += LUT_resolution;
	}
	
	// LUT_I_to_sinf has its range extended by 8mV, calculate remaining
	// part of lookuptable.
	temp = nrVmemSteps + 8 / LUT_resolution;
	Vmem = LUT_VmemMax;
	for(int i=nrVmemSteps;i<temp;i++){
		LUT_I_to_sinf[i]    = I_to_sinf(Vmem, -1);
		Vmem+= LUT_resolution;
	}

	// LUT_I_Kl depends on (Vmem-E_K) instead of Vmem, therefore seperate
	// calculation and range is required
	Vmem = LUT_Vmem_E_Kmin; //is Vmem-E_Kmin
	temp = nrVmemSteps + (LUT_Vmem_E_Kmax - LUT_Vmem_E_Kmin) / LUT_resolution; 

	for(int i=0;i<temp;i++){
		LUT_I_Kl_total[i]    = g_K1*sqrt(K_o/5.4)*I_Kl_x_Klinf(Vmem, alpha, beta)*Vmem;
		Vmem += LUT_resolution; // is Vmem-E_K
	}
}

double MembraneHumanVentricleRemodel::LUT_updateIonCurrents(double Vmem, double Istim, Time timestep, int timeLUT){
	// Equilibrium potentials
    double E_Na;       // Equilibrium potential for Na+
    double E_K;        // Equilibrium potential for K+
    double E_Ca;       // Equilibrium potential for Ca+
	double E_Ks;	   // Equilibrium potential for Na+/K+

    // Declaration human atrium AP model help variables
    double deltaT;     // Update time step in milliseconds
	double tau;
	double inf;        // Steady-state relation for gating variable 
	int    arrayindex; // Index into LUT tables for current Vmem
	double intpol1, intpol2; // necessary when using interpolation
	double temp, temp2, power;
	int tempInt;

    // Update action potential time
    aptime += timestep;

    // Update time step in milliseconds
    deltaT = 0.001 * timestep;

	// Calculate array index for current Vmem
	arrayindex = static_cast<int> ( (Vmem - LUT_VmemMin) / LUT_resolution );

	// Calculate interpolation variables, if used
#ifdef _MEMBRANE_HUMAN_VENTRICLE_REMODEL_LUT_LINEAIRINTERPOLATE_
	intpol2 = ((Vmem - LUT_VmemMin) / LUT_resolution) - arrayindex;
	intpol1 = 1-intpol2;
#else
	// only required to keep the compiler from throwing errors
	intpol1 = 0;
	intpol2 = 0;
#endif

    // Compute equilibrium potentials
    E_Na  = RT_F * log (Na_o / Na_i);
    E_K   = RT_F * log (K_o  / K_i );
    E_Ca  = (1/z_Ca) * RT_F * log (Ca_o / Ca_i);
	E_Ks  = RT_F * log( (K_o + p_KNa*Na_o)/(K_i + p_KNa*Na_i) );

	{ // Update I_Na, fast inward Na+ current
		// Update activation gating variable m for I_Na
		inf = LUT_intpol(LUT_I_Na_inf[0], arrayindex, intpol1, intpol2);
		m = inf + (m - inf) * LUT_intpol(LUT_I_Na_tau[timeLUT][0], arrayindex, intpol1, intpol2);

		// Update fast inactivation gating variable h for I_Na
		inf = LUT_intpol(LUT_I_Na_inf[1], arrayindex, intpol1, intpol2);
		h = inf + (h - inf) * LUT_intpol(LUT_I_Na_tau[timeLUT][1], arrayindex, intpol1, intpol2);

		// Update slow inactivation gating variable j for I_Na
		inf = LUT_intpol(LUT_I_Na_inf[2], arrayindex, intpol1, intpol2);
		j = inf + (j - inf) * LUT_intpol(LUT_I_Na_tau[timeLUT][2], arrayindex, intpol1, intpol2);

		// Update fast inward Na+ current
		I_Na = g_Na * m*m*m * h * j * (Vmem - E_Na);
	}

	{ // Update I_to, Transient outward K+ current
		// r
		inf = LUT_intpol(LUT_I_to_rinf, arrayindex, intpol1, intpol2);
		r = inf + (r - inf) * LUT_intpol(LUT_I_to_rtau[timeLUT], arrayindex, intpol1, intpol2);
		// s, needs some special code due formula depending on cellType
		if(cellType <= 0){
			inf = LUT_intpol(LUT_I_to_sinf, arrayindex, intpol1, intpol2);
			tau = LUT_intpol(LUT_I_to_stau[timeLUT][0], arrayindex, intpol1, intpol2);
		} else {
			// adjust arrayindex (Vmem) for shift due to cellType
			tempInt = static_cast<int> ( arrayindex + (cellType*8)/LUT_resolution );
			inf = LUT_intpol(LUT_I_to_sinf, tempInt, intpol1, intpol2);
			if(cellType == 1) {
				tau = LUT_intpol(LUT_I_to_stau[timeLUT][1], arrayindex, intpol1, intpol2);
			} else{
				tau = (1-cellType) * LUT_intpol(LUT_I_to_stau[timeLUT][0], arrayindex, intpol1, intpol2)
					+ cellType * LUT_intpol(LUT_I_to_stau[timeLUT][1], arrayindex, intpol1, intpol2);
			}
		}

		s = inf + (s - inf) * tau;
		// Update transient outward K+ current
		I_to = g_toF(cellType,g_to)*r*s*(Vmem-E_K);
	}

	{ // Update I_Ks, Slow delayed rectifier K+ current
		//x_s
		inf = LUT_intpol(LUT_I_Ks_inf, arrayindex, intpol1, intpol2);
		x_s = inf + (x_s - inf) * LUT_intpol(LUT_I_Ks_tau[timeLUT], arrayindex, intpol1, intpol2);
		// Update
		I_Ks = g_KsF(cellType,g_Ks)*x_s*x_s*(Vmem-E_Ks);
	}
	
	{ // Update I_Kr, Rapid Delayed Rectifier K+ Current
		// x_r1
		inf = LUT_intpol(LUT_I_Kr_inf[0], arrayindex, intpol1, intpol2);
		x_r1 = inf + (x_r1 - inf) * LUT_intpol(LUT_I_Kr_tau[timeLUT][0], arrayindex, intpol1, intpol2);

		// x_r2
		inf = LUT_intpol(LUT_I_Kr_inf[1], arrayindex, intpol1, intpol2);
        x_r2 = inf + (x_r2 - inf) * LUT_intpol(LUT_I_Kr_tau[timeLUT][1], arrayindex, intpol1, intpol2);

		// Update
		I_Kr = I_Kr_const*x_r1*x_r2*(Vmem-E_K);
	}
	
	{ // I_Kl, inward Rectifier K+ Current
		// special index is required because (Vmem-E_K) gives the correct index
		I_Kl = LUT_intpol(LUT_I_Kl_total, static_cast<int>( (Vmem-E_K-LUT_Vmem_E_Kmin)/LUT_resolution ), intpol1, intpol2);
	}

	{ // I_NaCa, Na+/Ca2+ Exchanger Current
		temp  = Na_i*Na_i*Na_i; // (Na_i)^3
		temp2 = LUT_intpol(LUT_I_NaCa_gamma_1, arrayindex, intpol1, intpol2);

		I_NaCa = I_NaCa_const * 
			( LUT_intpol(LUT_I_NaCa_gamma, arrayindex, intpol1, intpol2) *temp*Ca_o - temp2*Na_o3*Ca_i*alpha_NaCa )/
			(1+k_sat*temp2);
	}

	{ // I_NaK, Na+/K+ Pump Current
		I_NaK =  I_NaK_const * Na_i / ( LUT_intpol(LUT_I_NaK_fNaK, arrayindex, intpol1, intpol2)
			*(Na_i+K_mNa) );
	}
	
	// I_pCa
	I_pCa = g_pCa* (Ca_i)/( K_pCa+Ca_i );

	// I_pK
	I_pK = g_pK * (Vmem-E_K)/(1+exp( (25-Vmem)/5.98 ) );

	{ // I_bNa & I_bCa, Background currents
		I_bNa = g_bNa*(Vmem-E_Na);
		I_bCa = g_bCa*(Vmem-E_Ca);
	}

	{ // Update intracellular concentration of Na+
	    // NOTE: inverseVcF = 1/(V_c*F)
		Na_i -= deltaT * (I_Na + I_bNa + 3*I_NaK + 3*I_NaCa) * inverseVcF * C_m;

		// Ensure stability
        Na_i = (1 - 0.001*deltaT)*Na_i + 0.001*deltaT*Na_i_rest;
	}

	{ // Update intracellular concentration of K+
		// Add stimulus current
		// Axial current is added to K+ by method setAxialCurrent()
		// NOTE: inverseVcF = 1/(V_c*F)
		K_i -= deltaT * (I_Kl + I_to + I_Kr +I_Ks -2*I_NaK + I_pK + Istim) *
			   inverseVcF * C_m;

		// Ensure stability
        K_i = (1 - 0.001*deltaT)*K_i + 0.001*deltaT*K_i_rest;
	}

	/// Calcium updating

	// I_srleak (AJP 2006 and AJP 2004)
	I_srleak = V_leak*(Ca_sr - Ca_i);
	
	// I_srup (AJP 2006 and AJP 2004)
	I_srup   = V_maxup / (1+( (K_up*K_up)/(Ca_i*Ca_i) ) );

#ifdef AJPNEW
	//I_xfer (AJP 2006)
	I_xfer   = V_xfer*(Ca_ss-Ca_i);
#endif

#ifdef AJPNEW
	{ // I_srrel (AJP 2006)
		power  = EC/Ca_sr; // to calculate k_Casr
		k_Casr = max_sr - (max_sr-min_sr)/( 1+power*power );
		k_1    = k_1f/k_Casr;
		k_2    = k_2f*k_Casr;
		// calculate Resting state gating variable
		R_rel += deltaT * (k_4*(1-R_rel) - k_2*Ca_ss*R_rel);
		// calculate Open state gating variable
		temp = k_1*Ca_ss*Ca_ss; // save some calculations in O_rel
		O_rel = (temp*R_rel) / (k_3+temp);
		
		// Update I_srrel
		I_srrel = V_rel*O_rel*(Ca_sr-Ca_ss);
	}
#else
    { // I_srrel (AJP 2004)
		// Compute gating variable g
		if (Ca_i <= 0.00035)
		{
			inf = 1 / (1 + pow((Ca_i/0.00035),6.0));
		}
		else
		{
			inf = 1 / (1 + pow((Ca_i/0.00035),16.0));
		}
		tau = 2.0;

		if (inf > g && Vmem > -60)
		{
			// dg/dt = 0
			// Do not update g
		}
		else
		{
			// Update g
			g = inf + (g - inf) * exp( -(deltaT/tau));
		}
		
		// Update I_srrel
		I_srrel = 
		(a_rel * ((Ca_sr*Ca_sr)/((b_rel*b_rel) + (Ca_sr*Ca_sr))) + c_rel) * d * g;
	}
#endif

	{ // I_CaL, L-type Ca2+ Current
		// Update d
		inf   = LUT_intpol(LUT_I_CaL_inf[0], arrayindex, intpol1, intpol2);
		d = inf + (d - inf) * LUT_intpol(LUT_I_CaL_tau[timeLUT][0], arrayindex, intpol1, intpol2);

		// update f 
		inf   = LUT_intpol(LUT_I_CaL_inf[1], arrayindex, intpol1, intpol2);
		f = inf + (f - inf) * LUT_intpol(LUT_I_CaL_tau[timeLUT][1], arrayindex, intpol1, intpol2);

		// update f2
		inf   = LUT_intpol(LUT_I_CaL_inf[2], arrayindex, intpol1, intpol2);
		f2 = inf + (f2 - inf) * LUT_intpol(LUT_I_CaL_tau[timeLUT][2], arrayindex, intpol1, intpol2);
	
		// update fCass
		temp  = 1 + (Ca_ss/0.05)*(Ca_ss/0.05);
		tau   = 80/temp + 2;
		inf   = 0.6/temp + 0.4;
		f_Cass = inf + (f_Cass - inf) * exp( -(deltaT/tau));

		// Update I_CaL
		I_CaL   = d*f*f2*f_Cass*(Ca_ss*LUT_intpol(LUT_I_CaL_drivingCaForce[0], arrayindex, intpol1, intpol2) 
			- LUT_intpol(LUT_I_CaL_drivingCaForce[1], arrayindex, intpol1, intpol2) );

		// Multiply I_CaL with factor (1.0 + 0.2*remodel)
		I_CaL  *= 1.0 + 0.2*remodel;
	}
	
#ifdef AJPNEW
	{ // Update Ca2+ dynamics (AJP 2006)
        // Update scheme for Ca2+ dynamics is based on source code 
		// made available by K.H.W.J. ten Tusscher
		double Ca_ibufc, Ca_srbuf, Ca_ssbuf;
		double dCa_itotal, dCa_srtotal, dCa_sstotal;
		double bc, cc;

		// Compute buffered Ca2+ concentration in cytoplasma
		Ca_ibufc = (Ca_i*Buf_c)/(Ca_i + K_bufc);

		// Update total Ca2+ concentration in cytoplasma
		// NOTE: inverseVcF2  = 1/(2*V_c*F)
		dCa_itotal = deltaT * 
			         ( -(I_bCa + I_pCa - 2*I_NaCa)*inverseVcF2*C_m - 
			           (I_srup - I_srleak)*(V_sr/V_c) + I_xfer );
		Ca_itotal += dCa_itotal;

        // Update free Ca2+ concentration in cytoplasma
		bc   = Buf_c - Ca_ibufc - dCa_itotal - Ca_i + K_bufc;
		cc   = K_bufc*(Ca_ibufc + dCa_itotal + Ca_i);
		Ca_i = (sqrt(bc*bc + 4*cc) - bc)/2;

		// Compute buffered Ca2+ concentration in SR
		Ca_srbuf = (Ca_sr*Buf_sr)/(Ca_sr + K_bufsr);

		// Update total Ca2+ concentration in SR
		dCa_srtotal = deltaT * (I_srup - I_srrel - I_srleak);
		Ca_srtotal += dCa_srtotal;

		// Update free Ca2+ concentration in SR
		bc    = Buf_sr - Ca_srbuf - dCa_srtotal - Ca_sr + K_bufsr;
		cc    = K_bufsr * (Ca_srbuf + dCa_srtotal + Ca_sr);
		Ca_sr = (sqrt(bc*bc + 4*cc) - bc)/2;

		// Compute buffered Ca2+ concentration in SS
		Ca_ssbuf = (Ca_ss*Buf_ss)/(Ca_ss + K_bufss);

		// Update total Ca2+ concentration in SS
		// NOTE: inverseVssF2 = 1/(2*V_ss*F)
		dCa_sstotal = deltaT * (- I_xfer*(V_c/V_ss) 
			                    + I_srrel*(V_sr/V_ss)
			                    - I_CaL*inverseVssF2*C_m);
		Ca_sstotal += dCa_sstotal;

		// Update free Ca2+ concentration in SS
		bc    = Buf_ss - Ca_ssbuf - dCa_sstotal - Ca_ss + K_bufss;
		cc    = K_bufss * (Ca_ssbuf + dCa_sstotal + Ca_ss);
		Ca_ss = (sqrt(bc*bc + 4*cc) - bc)/2;
	}
#else
    { // Update Ca2+ dynamics (AJP 2004)
        // Update scheme for Ca2+ dynamics is based on source code 
		// made available by K.H.W.J. ten Tusscher
		double Ca_ibufc, Ca_srbuf;
		double dCa_itotal, dCa_srtotal;
		double bc, cc;

		// Compute buffered Ca2+ concentration in cytoplasma
		Ca_ibufc = (Ca_i*Buf_c)/(Ca_i + K_bufc);

		// Update total Ca2+ concentration in cytoplasma
        // NOTE: inverseVcF2  = 1/(2*V_c*F)
		dCa_itotal = deltaT * 
			         ( -(I_CaL + I_bCa + I_pCa - 2*I_NaCa)*inverseVcF2*C_m + 
			             I_srleak - I_srup + I_srrel);
		Ca_itotal += dCa_itotal;

        // Update free Ca2+ concentration in cytoplasma
		bc   = Buf_c - Ca_ibufc - dCa_itotal - Ca_i + K_bufc;
		cc   = K_bufc*(Ca_ibufc + dCa_itotal + Ca_i);
		Ca_i = (sqrt(bc*bc + 4*cc) - bc)/2;

		// Compute buffered Ca2+ concentration in SR
		Ca_srbuf = (Ca_sr*Buf_sr)/(Ca_sr + K_bufsr);

		// Update total Ca2+ concentration in SR
		dCa_srtotal = deltaT * (V_c/V_sr)*(-I_srleak + I_srup - I_srrel);
		Ca_srtotal += dCa_srtotal;

		// Update free Ca2+ concentration in SR
		bc    = Buf_sr - Ca_srbuf - dCa_srtotal - Ca_sr + K_bufsr;
		cc    = K_bufsr * (Ca_srbuf + dCa_srtotal + Ca_sr);
		Ca_sr = (sqrt(bc*bc + 4*cc) - bc)/2;

		// Update total Ca2+ concentration in SS
		Ca_sstotal = Ca_itotal;
		
		// Update free Ca2+ concentration in SS
		Ca_ss = Ca_i;
	}
#endif
	
	// Set intracellulair calcium concentration (mM)
	setCalciumConcentration(Ca_i);

	// I_ion, Calculate the total ionic current
    I_ion = I_Na + I_Kl + I_to + I_Kr + I_Ks + I_CaL + I_NaCa +
            I_NaK +  I_pCa + I_pK + I_bCa + I_bNa;

    // Return total ionic current (in pA/pF or microA/cm2)
    return (I_ion + Istim);
}

inline double MembraneHumanVentricleRemodel::LUT_intpol(const double* LUT, int arrayIndex, double value1, double value2){
#ifdef _MEMBRANE_HUMAN_VENTRICLE_REMODEL_LUT_LINEAIRINTERPOLATE_
	return (LUT[arrayIndex]*value1 + LUT[arrayIndex+1]*value2);
#else
	return LUT[arrayIndex];
#endif
}
#endif
