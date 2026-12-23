#include <iostream>
#include <string>
#include <cmath>
#include <vector>
#include "defs.h"
#include "circsettings.h"
#include "error.h"
#include "tokens.h"
#include "scanner.h"
#include "circelement.h"
#include "sarcomere.h"

/*---------------------------------------------------------------+
| Class: Sarcomere                                               |
| Representation of mechanics of myocardium.                     |
| Inherits from CircElement.                                     |
|                                                                |
| Constants related to timing are mainly based on experimental   |
| findings.                                                      |
|                                                                |
| Nico Kuijpers and Theo Arts                                    |
| September 3, 2008                                              |
| Maastricht University                                          |
+---------------------------------------------------------------*/


// Constructor
Sarcomere::Sarcomere(string name)
{
	// Set name of circulation element
	setElementName(name);

	// Initialize specification parameters
	// DEBUG TO DO: Add some explanation
	ActivationDelay  = 0.0;
	LsRef            = 0.0;
	Ls0Pas           = 0.0;
	dLsPas           = 0.0;
	SfPas            = 0.0;
	Lsi0Act          = 0.0;  // Sarcomere length when active stress is zero
	LenSeriesElement = 0.0;  // Reference length of series elastic element
	SfAct            = 0.0;
	vMax             = 0.0;
	TimeAct          = 0.0;  // Time scale of contraction pulse
	TR               = 0.0;
	TD               = 0.0;
	CRest            = 0.0;
	Adapt_LsBe       = 0.0;  // For adaptation
    Adapt_LsEe       = 0.0;  // For adaptation
	Adapt_SfPasMax   = 0.0;  // For adaptation

    // Initialize simulation state variables
	// DEBUG TO DO: Add some explanation
	tCycle      = 0.0;  // Actual cycle time
	ElapsedTime = 0.0;  // Time since beginning of heart beat (ms)
	Ef          = 0.0;  // Fiber strain
	C           = 0.0;  // Contractility represents Calcium conc.
	CDot        = 0.0;  // d/dt Contractility 
	Lsi         = 0.0;  // Internal sarcomere length
	LsiDot      = 0.0;  // d/dt Internal sarcomere length
	Ls          = 0.0;  // Sarcomere length
	SfPasT      = 0.0;  // Fiber passive stress
	Sf          = 0.0;  // Fiber stress
	DSfDEf      = 0.0;  // Fiber stiffness

	// Initialize variables for adaptation
	LsMax        = 0.0;  // Maximum sarcomere length
	LsMin        = 0.0;  // Minimum sarcomere length
	SfActSum     = 0.0;  // Sum of active stress
	LsActSum     = 0.0;  // Sum of active stress-weighted sarc length
	SfPasTMax    = 0.0;  // Maximum SfPasT
	vectorIndex  = 0;    // Index for adaptation vectors

	// Initialize adaptation error
	errorSfPas   = 0.0;  // Error for passive stress adaptation

	// Create adaptation vectors
	LsiVector    = new vector<double>(ADAPTVECTORSIZE); // Store Lsi
	SfActVector  = new vector<double>(ADAPTVECTORSIZE); // Store active stress
	SfPasTVector = new vector<double>(ADAPTVECTORSIZE); // Store passive stress
}


// Destructor
Sarcomere::~Sarcomere()
{
	// Destroy adaptation vectors
	delete LsiVector;    // Store Lsi
	delete SfActVector;  // Store active stress
	delete SfPasTVector; // Store passive stress
	LsiVector    = NULL;
	SfActVector  = NULL;
	SfPasTVector = NULL;
}


// Method to initialize fiber mechanics
void Sarcomere::initFiberMechanics(double tCycleAct)
{
	// Set actual cycle time (s)
	tCycle = tCycleAct;

	// DEBUG TO DO: TimeAct depends on tCycle
	// See Matlab CircAdapt Timing.m

	// Initialize time since beginning of heart beat (s)
	ElapsedTime = 0.0;
}


// Method to update fiber mechanics
void Sarcomere::updateFiberMechanics (double fiber_strain, double deltaT)
{
	// Declarations
	// DEBUG TO DO: Add some explanation
	double tc;        // ??
	double L;         // Normalized sarcomere length
	double tA;        // Activation time
	double tR;        // Rise time
	double tD;        // Decay time
	double T;         // Tension ??
	double ft1;       // ??
	double FL;        // ??
	double SfIso;     // ??
	double kS;        // Sarcomere stiffness (titin?)
	double xEcm;      // Normalized ECM strain
	double xPos;      // ECM stress
	double xSarc;     // Sarcomere passive stress
	double DyDEf;     // ??
	double DSfPasDEf; // ??
	double LNormSe;   // Normalized length of Series Elastic element
	double NoBuckle;  // NoBuckle: Lsi follows Ls
	double x,y;       // Aux variables
	double m1,m2,m3;  // Aux variables
	double tanhx;     // ??

	// Update fiber strain
	Ef = fiber_strain;

	// Update time since beginning of heart beat (s)
	ElapsedTime += deltaT;

	// Update C
	C += deltaT * CDot;

	// Update internal sarcomere length (Lsi)
	Lsi += deltaT * LsiDot;

	// Compute current time during contraction
	if (ElapsedTime > ActivationDelay)
	{
		// Active after excitation during current beat
		tc = ElapsedTime - ActivationDelay;
	}
	else
	{
		// Not excited yet during current heart beat
		// Still active from former heart beat
		tc = tCycle + ElapsedTime - ActivationDelay;
	}

	// Series elasticity and sarcomere shortening velocity
	// Ef should be defined by patch
	Ls = exp(Ef) * LsRef;

	// Compute normalized sarcomere length for active contraction 
	L = max(Lsi - Lsi0Act,0.0001);
	
	// Compute activation time
	// Activation time lengthens with sarcomere length
	tA = TimeAct*(0.74 + 0.3*L);

	// Compute rise time
    tR = 0.45 * TR * TimeAct;

	// Compute decay time (default 0.3)
    tD = 0.30 * TD * TimeAct;

	// Compute active tension
	T  = tc/tR;

	// Compute ft1 (What is ft1 ??)
	x   = min(8.0,max(0.0,T));
    ft1 = pow(x,3) * exp(-x) * (8-x)*(8-x) * 0.020 / tR;

    // Determine rise of contraction ("amount of Ca++ release")
	// Integral T^n exp(-T) = Gamma(n+1) = n!
	// FL regulates increase of contractility with sarcomere length
	FL    = tanh(4.0 * L*L);
    x     = (tc - tA)/tD; 
	y     = min(3.0,max(-3.0,x));
    tanhx = 0.5 + 0.25*y - 9.2593e-3 * pow(y,3);

    // NOTE: Time confined approximation of 1/(1-e^x) function
    // Approximation of CDot = FL*ft1 - C/((1+exp(-x))*tD)
    // representing 1st order rise and decay of [Ca++]
    CDot = FL*ft1 - (C - CRest) * tanhx/tD;

	// Compute SfIso (??)
	SfIso = C * L * SfAct;

	/*------------------------------------------------------
	// BEGIN OLD CODE
	/*--- Passive stress and stiffness characteristics ---

	// Compute sarcomere stiffness (Titin?)
	kS  = Ls0Pas / dLsPas;
    aS  = 4.0 * kS*kS;
    a0S = 0.1; // Small linear sarcomere stiffness (can be <0)

	// Compute sarcomere strain EfS0
	// Sarcomere strain may be < 0 (pushing)
	EfS0 = log(Ls/Ls0Pas);

	// Compute sarcomere strain EfS
	if (Ls > Ls0Pas)
	{
		// Positive sarcomere stretch
		// Sarcomere strain EfS equals EfS0
		EfS = EfS0;
	}
	else
	{
		// Zero or negative sarcomere stretch
		// Zero sarcomere strain EfS
		EfS = 0.0;
	}

	// Compute passive stiffness of matrix
	kM        = 10 * kS;
	y         = aS * EfS*EfS + a0S * EfS0 +    exp(Ef*kM - 0.2*kM);
	DyDEf     = 2*aS*EfS     + a0S        + kM*exp(Ef*kM - 0.2*kM);
    SfPasT    = SfPas * y;
    DSfPasDEf = SfPas * DyDEf;
	// END OLD CODE
	----------------------------------------------*/

	// BEGIN NEW CODE
	/*--- Passive ECM and sarcomere ---*/
	
	// Compute sarcomere stiffness (Titin?)
	kS   = Ls0Pas / dLsPas;

	// Normalized ECM strain, may be < 0 (pushing)
	xEcm = kS * log(Ls/Ls0Pas);

	// ECM stress, buckling for negative strain
	if (Ls > Ls0Pas)
	{
		// Positive ECM stretch
		xPos = xEcm;
	}
	else
	{
		// Zero or negative ECM stretch
		xPos = 0.0;
	}

	// Compure sarcomere passive stress
	xSarc = log(Ls/LsRef) + 0.1;

	// Compute passive stiffness of matrix
	m1        = 5.0;
	m2        = 0.12;
	m3        = 1.0;
	y         = m2 * (cosh(m1 * xPos) - 1.0) + m3 * xSarc;
	DyDEf     = m2 * m1 * kS * sinh(m1*xPos) + m3;
	SfPasT    = SfPas * y;
	DSfPasDEf = SfPas * DyDEf;
	// END NEW CODE

    /*--- Stress/Ls and stiffness ---*/

	// Compute normalized length of Series Elastic element
	LNormSe = max(-0.01,(Ls-Lsi)/LenSeriesElement);

	// NoBuckle: Lsi follows Ls
	NoBuckle = tanh(10*C + max(0.0,1e-4 * SfPasT*SfPasT));
	LsiDot   = max(LNormSe-1,NoBuckle*(LNormSe-1)) * vMax;
    Sf       = SfPasT + SfIso * LNormSe;

	// Estimate fiber stiffness
    DSfDEf = DSfPasDEf + SfIso * (Ls/LenSeriesElement);
}


// Method to initialize adaptation variables
void Sarcomere::initAdaptation()
{
	// Initialize variables for adaptation
	LsMax       =  0.0;  // Maximum sarcomere length
	LsMin       = 10.0;  // Minimum sarcomere length
	SfActSum    =  0.0;  // Sum of active stress
	LsActSum    =  0.0;  // Sum of active stress-weighted sarc length
	SfPasTMax   =  0.0;  // Maximum SfPasT
	vectorIndex = 0;
}


// Method to update adaptation variables
void Sarcomere::updateAdaptation()
{
	// Declarations
	double SfActCur;  // Current active stress

	// Consistency check: check adaptation vectors
	if (LsiVector == NULL || SfActVector == NULL || SfPasTVector == NULL)
	{
		// Error: adaptation vectors not created
		cerr << "ERROR: Sarcomere::updateAdaptation()\n";
		cerr << "ERROR: Adaptation vectors not created\n";
		throw Error (ERR_NOTINITIALIZED);
	}

	// Consistency check: check vector index
	if (vectorIndex >= ADAPTVECTORSIZE)
	{
		// Error: vector index out of bound
		cerr << "ERROR: Sarcomere::updateAdaptation()\n";
		cerr << "ERROR: Adaptation vector index out of bound\n";
		throw Error (ERR_OUT_OF_RANGE);
	}

	// Update maximum internal sarcomere length
	LsMax = max(LsMax,Lsi);

	// Update minimum internal sarcomere length
	LsMin = min(LsMin,Lsi);

	// Compute current active stress
	SfActCur = max(0.0,Sf - SfPasT);

	// Compute sum of active stress
	SfActSum += SfActCur;

	// Compute sum of active stress-weighted sarc length
	LsActSum += SfActCur * Lsi;

	// Update maximum passive stress
	SfPasTMax = max(SfPasTMax,SfPasT);

	// Store internal sarcomere length in adaptation vector
	(*LsiVector)[vectorIndex] = Lsi;

	// Store active stress in adaptation vector
	(*SfActVector)[vectorIndex] = SfActCur;

	// Store passive stress in adaptation vector
	(*SfPasTVector)[vectorIndex] = SfPasT;

	// Increase vector index
	vectorIndex++;
}


// Method to perform adaptation and compute adaptation factors
void Sarcomere::adapt(bool adaptSL, double EAmRef, int nrAdaptUpdates,
					  double *pFacStrain, double *pFacSfPasM,
					  double *pFacLsAct, double *pFacSfPasAct)
{
	// Declarations
	double SfActCur;      // Current value of SfAct (in vector)
	double LsiCur;        // Current value of Lsi (in vector)
	double SfPasTCur;     // Current value of SfPasT (in vector)
	double SfActLsiSum;   // Sum of SfActCur * (Lsi - LsAct)^2 
	double SfPasActSum;   // Sum of (1 - (SfPasT / SfPasTMax)) * SfActCur
	double SfActMean;     // Mean active stress
	double LsActMean;     // Mean active stress-weighted sarc length
	double LsAct;         // Active stress-weighted sarc length
	double SfActLsiMean;  // Mean of SfActCur * (Lsi - LsAct)^2
	double DLs;           // Active stress-weighted strain (stdev Ls)
	double SfPasActMean;  // Mean of (1 - (SfPasT / SfPasTMax)) * SfActCur
	double SfPasAct;      // Active stress-weighted ECM stress
	double FacStrain;     // Ratio target strain / actual strain
	double FacSfPasM;     // Ratio target SfPas  / actual SfPas
	double FacSfPasAct;   // Ratio target SfPas  / actual SfPas
	double FacSfPas;      // Ratio target SfPas  / actual SfPas
	double FacLsAct;      // Ratio target LsAct  / actual LsAct
	double Tmax;          // Maximum passive stress (for safety)

	// Consistency check: vectorIndex should equal nrAdaptUpdates
	if (vectorIndex != nrAdaptUpdates)
	{
		// Error: vectorIndex not equal to nrAdaptUpdates
		cerr << "ERROR: Sarcomere::adapt()\n";
		cerr << "ERROR: Adaptation vector index out of bound\n";
		throw Error (ERR_OUT_OF_RANGE);
	}

	// Compute mean active stress
	SfActMean = SfActSum / nrAdaptUpdates;

	// Compute mean of active stress-weighted sarc length
	LsActMean = LsActSum / nrAdaptUpdates;

	// Compute active stress-weighted sarc length
	LsAct = LsActMean / SfActMean;

	// Compute sum of SfActCur * (Lsi - LsAct)^2
	// Compute sum of (1 - (SfPasT / SfPasTMax)) * SfActCur
	SfActLsiSum =  0.0;
	SfPasActSum =  0.0;
	for (int i = 0; i < nrAdaptUpdates; i++)
	{
		// Current values of SfAct, Lsi, SfPasT
		SfActCur  = (*SfActVector)[i];
		LsiCur    = (*LsiVector)[i];
		SfPasTCur = (*SfPasTVector)[i];

		// Compute sum of SfActCur * (Lsi - LsAct)^2
		SfActLsiSum += SfActCur * (LsiCur - LsAct)*(LsiCur - LsAct);

		// Compute sum of (1 - (SfPasT / SfPasTMax)) * SfActCur
		SfPasActSum += (1.0 - (SfPasTCur/SfPasTMax)) * SfActCur;
	}

	// Compute mean of SfActCur * (Lsi - LsAct)^2
	SfActLsiMean = SfActLsiSum / nrAdaptUpdates;

	// Compute active stress-weighted strain = stdev Ls
	DLs = 3.0 * sqrt(SfActLsiMean/SfActMean);

	// Compute mean of (1 - (SfPasT / SfPasTMax)) * SfAct
	SfPasActMean = SfPasActSum / nrAdaptUpdates;

	// Compute active stress-weighted ECM stress
	SfPasAct = 1.6 * (SfPasActMean / SfActMean);

	// Compute ratios target value / actual value
	FacStrain   = (Adapt_LsBe - Adapt_LsEe) / DLs;
	Tmax        = Adapt_SfPasMax * exp(-1.0*EAmRef); // Max pass stress, for safety
	FacSfPasM   = Tmax / sqrt(SfPasTMax*SfPasTMax + 0.01*Tmax*Tmax);
	FacLsAct    = (Adapt_LsEe + 0.6*(Adapt_LsBe - Adapt_LsEe)) / LsAct;
	FacSfPasAct = pow(SfPasAct,0.0); // 0.2

	// Clipping of factors around 1 with range +/- 0.2
	FacStrain   = exp(0.2*tanh(log(FacStrain)/0.2));
	FacSfPasM   = exp(0.2*tanh(log(FacSfPasM)/0.2));
	FacLsAct    = exp(0.2*tanh(log(FacLsAct)/0.2));
	FacSfPasAct = exp(0.2*tanh(log(FacSfPasAct)/0.2));

	// Calculate adaptation factor for sarcomere
	FacSfPas = pow(FacStrain,-0.55) * pow(FacSfPasM,0.51) * 
		       pow(FacLsAct,-4.40)  * pow(FacSfPasAct,-0.6);

	// Adapt sarcomere
	if (adaptSL)
	{
		// Shift active sarcomere range over passive matrix
		// Passive stress increases with same sarc length is equivalent with
		// decrease of sarcomere length with same passive stress
		SfPas = SfPas * FacSfPas;

		// Determine adaptation error for passive stress
		errorSfPas = abs(log(FacSfPas));
	}

	// Return adaptation factors
	*pFacStrain   = FacStrain;
	*pFacSfPasM   = FacSfPasM;
	*pFacLsAct    = FacLsAct;
	*pFacSfPasAct = FacSfPasAct;
}


// Implement method to print state
void Sarcomere::print()
{
	// Print specification parameters
	cout << "ActivationDelay  : " << ActivationDelay << "\n";
	cout << "LsRef            : " << LsRef           << "\n";
	cout << "Ls0Pas           : " << Ls0Pas << "\n";
	cout << "dLsPas           : " << dLsPas << "\n";
	cout << "SfPas            : " << SfPas << "\n";
	cout << "Lsi0Act          : " << Lsi0Act << "\n";
	cout << "LenSeriesElement : " << LenSeriesElement << "\n";
	cout << "SfAct            : " << SfAct << "\n";
	cout << "vMax             : " << vMax << "\n";
	cout << "TimeAct          : " << TimeAct << "\n";
	cout << "TR               : " << TR << "\n";
	cout << "TD               : " << TD << "\n";
	cout << "CRest            : " << CRest << "\n";
	cout << "Adapt_LsBe       : " << Adapt_LsBe << "\n";
	cout << "Adapt_LsEe       : " << Adapt_LsEe << "\n";
	cout << "Adapt_SfPasMax   : " << Adapt_SfPasMax << "\n";

	// Print state variables
	cout << "ElapsedTime : " << ElapsedTime << "\n";
	cout << "Ef          : " << Ef          << "\n";
	cout << "C           : " << C           << "\n";
	cout << "CDot        : " << CDot        << "\n";
	cout << "Lsi         : " << Lsi         << "\n";
	cout << "LsiDot      : " << LsiDot      << "\n";
	cout << "Ls          : " << Ls          << "\n";
	cout << "SfPasT      : " << SfPasT      << "\n";
	cout << "Sf          : " << Sf          << "\n";
	cout << "DSfDEf      : " << DSfDEf      << "\n";
}


// Implement method to write specificatioin to file
void Sarcomere::writeSpecification (ostream *file)
{
	// Write specification parameters to file
	// DEBUG TO DO: Add some explanation
	*file << "ActivationDelay  : " << ActivationDelay << "\t% Sarcomere\n";
	*file << "LsRef            : " << LsRef           << "\t% Sarcomere\n";
	*file << "Ls0Pas           : " << Ls0Pas << "\t% Sarcomere\n";
	*file << "dLsPas           : " << dLsPas << "\t% Sarcomere\n";
	*file << "SfPas            : " << SfPas << "\t% Sarcomere\n";
	*file << "Lsi0Act          : " << Lsi0Act << "\t% Sarcomere\n";
	*file << "LenSeriesElement : " << LenSeriesElement << "\t% Sarcomere\n";
	*file << "SfAct            : " << SfAct << "\t% Sarcomere\n";
	*file << "vMax             : " << vMax << "\t% Sarcomere\n";
	*file << "TimeAct          : " << TimeAct << "\t% Sarcomere\n";
	*file << "TR               : " << TR << "\t% Sarcomere\n";
	*file << "TD               : " << TD << "\t% Sarcomere\n";
	*file << "CRest            : " << CRest << "\t% Sarcomere\n";
	*file << "Adapt_LsBe       : " << Adapt_LsBe << "\t% Sarcomere\n";
	*file << "Adapt_LsEe       : " << Adapt_LsEe << "\t% Sarcomere\n";
	*file << "Adapt_SfPasMax   : " << Adapt_SfPasMax << "\t% Sarcomere\n";
}


// Implement method to read specification from file
void Sarcomere::readSpecification (Scanner *scanner)
{
	// Declarations
	string dummy; // Dummy string

	// Read specification parameter ActivationDelay
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	ActivationDelay = scanner->expectDouble();

	// Read specification parameter LsRef
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	LsRef = scanner->expectDouble();
	
	// Read specification parameter Ls0Pas
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	Ls0Pas = scanner->expectDouble();
	
	// Read specification parameter dLsPas
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	dLsPas = scanner->expectDouble();
	
	// Read specification parameter SfPas
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	SfPas = scanner->expectDouble();
	
	// Read specification parameter Lsi0Act
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	Lsi0Act = scanner->expectDouble();

	// Read specification parameter LenSeriesElement
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	LenSeriesElement = scanner->expectDouble();

	// Read specification parameter SfAct
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	SfAct = scanner->expectDouble();

	// Read specification parameter vMax
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	vMax = scanner->expectDouble();

	// Read specification parameter TimeAct
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	TimeAct = scanner->expectDouble();

	// Read specification parameter TR
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	TR = scanner->expectDouble();

	// Read specification parameter TD
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	TD = scanner->expectDouble();

	// Read specification parameter CRest
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	CRest = scanner->expectDouble();

	// Read specification parameter Adapt_LsBe
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	Adapt_LsBe = scanner->expectDouble();
	
	// Read specification parameter Adapt_LsEe
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	Adapt_LsEe = scanner->expectDouble();
	
	// Read specification parameter Adapt_SfPasMax
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	Adapt_SfPasMax = scanner->expectDouble();
}


// Implement method to write configuration to file
void Sarcomere::writeConfiguration (ostream *file)
{ 
	// No configuration parameters to write
}


// Implement of method to read configuration from file
void Sarcomere::readConfiguration (Scanner *scanner,
                                   list<Compliance*> *compliances)
{
	// No configuration parameters to read
}


// Implement method to write state to file
void Sarcomere::writeState (ostream *file)
{
    // Write state variables to file
	// DEBUG TO DO: Add some explanation
	*file << "ElapsedTime : " << ElapsedTime;
	*file << " % Time since beginning of heart beat [s]\n";
	*file << "Ef          : " << Ef;
	*file << " % Fiber strain [-]\n";
	*file << "C           : " << C;
	*file << " % []\n";
	*file << "CDot        : " << CDot;
	*file << " % []\n";
	*file << "Lsi         : " << Lsi;
	*file << " % Internal sarcomere length [um]\n";
	*file << "LsiDot      : " << LsiDot;
	*file << " % d/dt Internal sarcomere length [um/s]\n";
	*file << "Ls          : " << Ls;
	*file << " % Sarcomere length [um]\n";
	*file << "SfPasT      : " << SfPasT;
	*file << " % []\n";
	*file << "Sf          : " << Sf;
	*file << " % Fiber stress []\n";
	*file << "DSfDEf      : " << DSfDEf;
	*file << " % Fiber stiffness []\n";
}


// Implement method to read state from file
void Sarcomere::readState (Scanner *scanner)
{
	// Declarations
	string dummy;  // Dummy string

	// Read state variable ElapsedTime
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	ElapsedTime = scanner->expectDouble();

	// Read state variable Ef
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	Ef = scanner->expectDouble();

	// Read state variable C
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	C = scanner->expectDouble();

	// Read state variable CDot
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	CDot = scanner->expectDouble();

	// Read state variable Lsi
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	Lsi = scanner->expectDouble();

	// Read state variable LsiDot
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	LsiDot = scanner->expectDouble();

	// Read state variable Ls
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	Ls = scanner->expectDouble();

	// Read state variable SfPasT
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	SfPasT = scanner->expectDouble();

	// Read state variable Sf
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	Sf = scanner->expectDouble();

	// Read state variable DSfDEf
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	DSfDEf = scanner->expectDouble();
}


// Implement method to write information to monitor file
void Sarcomere::writeMonitorInfo (ostream *file, int *colnr)
{
	// Write information of simulation state variables to file
	*file << "% " << *colnr;
	*file << ". Time since beginning of heart beat (ElapsedTime) [s]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". Fiber strain (Ef) []\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". C []\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". CDot []\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". Internal sarcomere length (Lsi) [um]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". d/dt Internal sarcomere length (LsiDot) [um]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". Sarcomere length (Ls) [um]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". SfPasT []\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". Fiber stress (Sf) [Pa]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". Fiber stiffness (DSfDEf) [unit??]\n";
	(*colnr)++;
}


// Implement method to write state to monitor file
void Sarcomere::writeMonitorState (ostream *file)
{
	// Write state variables to file
	*file << ElapsedTime << "\t";
	*file << Ef << "\t" << C << "\t" << CDot << "\t";
	*file << Lsi << "\t" << LsiDot << "\t" << Ls << "\t";
	*file << SfPasT << "\t" << Sf << "\t";
	*file << DSfDEf << "\t";
}


// Implement method to write information to adaptation file
void Sarcomere::writeAdaptationInfo (ostream *file, int *colnr)
{
	// Write adaptation information of sarcomere to file
	*file << "% " << *colnr;
	*file << ". Reference passive stress (SfPas) [Pa]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". Error for passive stress adaptation (errorSfPas) [-]\n";
	(*colnr)++;
}


// Implement method to write state to adaptation file
void Sarcomere::writeAdaptationState (ostream *file)
{
	// Write adaptation state of sarcomere to file
	*file << SfPas << "\t" << errorSfPas << "\t";
}


// Method to set default parameters for left atrium
void Sarcomere::setParLeftAtrium()
{
	// Set specification parameters
	ActivationDelay  =  0.0200;   // Activation delay [s]
	// LsRef            =  2.0023;  // JOOST
	LsRef            =  2.0;      // ParRef.mat and ParExc.mat
	Ls0Pas           =  1.8000;
	// dLsPas           =  0.6000;  // JOOST
	dLsPas           =  1.0;      // ParRef.mat and ParExc.mat
	// SfPas            =  2.8495e+004; // JOOST
	SfPas            =  7.5075e+004;  // ParExc.mat
	Lsi0Act          =  1.5100;   // Sarcomere length when active stress is zero
	LenSeriesElement =  0.0400;   // Reference length of series elastic element
	SfAct            =  8.4e+004;
	// vMax             = 14.0;   // JOOST
	vMax             = 10.0;      // ParRef.mat and ParExc.mat
	// TimeAct          =  0.2000;   // Time scale of contraction pulse JOOST
	TimeAct          =  0.1300;   // Time scale of contraction pulse ParRef.mat
	TR               =  0.5000;
	TD               =  0.5000;
	CRest            =  0.0200;
	Adapt_LsBe       =  2.2000;   // For adaptation
    // Adapt_LsEe       =  1.6500;   // For adaptation JOOST
	Adapt_LsEe       =  1.7500;   // For adaptation
	Adapt_SfPasMax   =  100000;   // For adaptation

    // Set simulation state variables
	ElapsedTime =  0.0;           // Time since beginning of heart beat (ms)
	Ef          =  0.0168;        // Fiber strain
	C           =  0.0200;
	CDot        = -1.9055e-008;
	Lsi         =  1.9928;        // Internal sarcomere length
	LsiDot      =  1.1718;        // d/dt Internal sarcomere length
	Ls          =  2.0362;        // Sarcomere length
	SfPasT      =  1.6057e+004;
	Sf          =  1.6936e+004;   // Fiber stress
	DSfDEf      =  3.0055e+005;   // Fiber stiffness
}


// Method to set default parameters for right atrium
void Sarcomere::setParRightAtrium()
{
	// Set specification parameters
	ActivationDelay  =  0.0000;   // Activation delay [s]
	// LsRef            =  2.0018;  // JOOST
	LsRef            =  2.0;      // ParRef.mat and ParExc.mat
	Ls0Pas           =  1.8000;
	// dLsPas           =  0.6000;  // JOOST
	dLsPas           =  1.0;      // ParRef.mat and ParExc.mat
	// SfPas            =  3.6974e+004;  // JOOST
	SfPas            =  9.5406e+004;  // ParExc.mat
	Lsi0Act          =  1.5100;   // Sarcomere length when active stress is zero
	LenSeriesElement =  0.0400;   // Reference length of series elastic element
	SfAct            =  8.4e+004;
	// vMax             = 14.0;     // JOOST
	vMax             = 10.0;      // ParRef.mat and ParExc.mat
	// TimeAct          =  0.2000;   // Time scale of contraction pulse JOOST
	TimeAct          =  0.1300;   // Time scale of contraction pulse ParRef.mat
	TR               =  0.5000;
	TD               =  0.5000;
	CRest            =  0.0200;
	Adapt_LsBe       =  2.2000;   // For adaptation
    // Adapt_LsEe       =  1.6500;   // For adaptation JOOST
	Adapt_LsEe       =  1.7500;   // For adaptation
	Adapt_SfPasMax   =  100000;   // For adaptation

    // Set simulation state variables
	ElapsedTime =  0.0;           // Time since beginning of heart beat (ms)
	Ef          = -0.0312;        // Fiber strain
	C           =  0.0200;
	CDot        =  0.0095;
	Lsi         =  1.8955;        // Internal sarcomere length
	LsiDot      =  1.7319;        // d/dt Internal sarcomere length
	Ls          =  1.9404;        // Sarcomere length
	SfPasT      =  7.8231e+003;
	Sf          =  8.5512e+003;   // Fiber stress
	DSfDEf      =  2.3616e+005;   // Fiber stiffness
}


// Method to set default parameters for left ventricle
void Sarcomere::setParLeftVentricle (bool adaptexercise)
{
	// Set specification parameters
	ActivationDelay  =  0.2000;   // Activation delay [s]
	// LsRef            =  2.0002;  // JOOST
	LsRef            =  2.0;      // ParRef.mat and ParExc.mat
	Ls0Pas           =  1.8000;
	dLsPas           =  0.6000;
	// SfPas            =  3.8931e+003; // JOOST
	SfPas            =  5.2958e+003;  // ParExc.mat
	Lsi0Act          =  1.5100;   // Sarcomere length when active stress is zero
	LenSeriesElement =  0.0400;   // Reference length of series elastic element
	// SfAct            =  1.0e+005;  // JOOST
	SfAct            =  1.2e+005; // ParRef.mat and ParExc.mat
	vMax             =  7.0;
	if (adaptexercise)
	{
	    TimeAct      =  0.2554;   // Time scale of contraction pulse
	}
	else
	{
		TimeAct      =  0.4250;   // Time scale of contraction pulse
	}
	TR               =  0.2500;
	TD               =  0.2500;
	CRest            =  0.0200;
	Adapt_LsBe       =  2.2000;   // For adaptation
    Adapt_LsEe       =  1.7500;   // For adaptation
	Adapt_SfPasMax   =  10000;    // For adaptation

    // Set simulation state variables
	ElapsedTime =  0.0;           // Time since beginning of heart beat (ms)
	Ef          =  0.0030;        // Fiber strain
	C           =  0.0201;
	CDot        = -0.0032;
	Lsi         =  1.9669;        // Internal sarcomere length
	LsiDot      = -0.1306;        // d/dt Internal sarcomere length
	Ls          =  2.0062;        // Sarcomere length
	SfPasT      =  1.7006e+003;
	Sf          =  2.6019e+003;   // Fiber stress
	DSfDEf      =  7.7165e+004;   // Fiber stiffness
}


// Method to set default parameters for septum of ventricle
void Sarcomere::setParSeptumVentricle (bool adaptexercise)
{
	// Set specification parameters
	ActivationDelay  =  0.2000;   // Activation delay [s]
	// LsRef            =  2.0007;  // JOOST
	LsRef            =  2.0;      // ParRef.mat and ParExc.mat
	Ls0Pas           =  1.8000;
	dLsPas           =  0.6000;
	// SfPas            =  3.0297e+003;  // JOOST
	SfPas            =  5.6138e+003;  // ParExc.mat
	Lsi0Act          =  1.5100;   // Sarcomere length when active stress is zero
	LenSeriesElement =  0.0400;   // Reference length of series elastic element
	// SfAct            =  1.0e+005;  // JOOST
	SfAct            =  1.2e+005; // ParRef.mat and ParExc.mat
	vMax             =  7.0;
	if (adaptexercise)
	{
	    TimeAct      =  0.2554;   // Time scale of contraction pulse
	}
	else
	{
		TimeAct      =  0.4250;   // Time scale of contraction pulse
	}
	TR               =  0.2500;
	TD               =  0.2500;
	CRest            =  0.0200;
	Adapt_LsBe       =  2.2000;   // For adaptation
    Adapt_LsEe       =  1.7500;   // For adaptation
	// Adapt_SfPasMax   =  8.0e+003; // For adaptation JOOST
    Adapt_SfPasMax   =  10000; // For adaptation

    // Set simulation state variables
	ElapsedTime =  0.0;           // Time since beginning of heart beat (ms)
	Ef          =  0.0112;        // Fiber strain
	C           =  0.0201;
	CDot        = -0.0034;
	Lsi         =  1.9843;        // Internal sarcomere length
	LsiDot      = -0.1742;        // d/dt Internal sarcomere length
	Ls          =  2.0233;        // Sarcomere length
	SfPasT      =  1.5374e+003;
	Sf          =  2.4673e+003;   // Fiber stress
	DSfDEf      =  7.4364e+004;   // Fiber stiffness
}


// Method to set default parameters for right ventricle
void Sarcomere::setParRightVentricle (bool adaptexercise)
{
	// Set specification parameters
	ActivationDelay  =  0.2000;   // Activation delay [s]
	// LsRef            =  1.9980;  // JOOST
	LsRef            =  2.0;      // ParRef.mat and ParExc.mat
	Ls0Pas           =  1.8000;
	dLsPas           =  0.6000;
	// SfPas            =  8.4189e+003;  // JOOST
	SfPas            =  6.4545e+003;  // ParExc.mat
	Lsi0Act          =  1.5100;   // Sarcomere length when active stress is zero
	LenSeriesElement =  0.0400;   // Reference length of series elastic element
	// SfAct            =  1.0e+005;  // JOOST
	SfAct            =  1.2e+005; // ParRef.mat and ParExc.mat
	vMax             =  7.0;
	if (adaptexercise)
	{
	    TimeAct      =  0.2554;   // Time scale of contraction pulse
	}
	else
	{
		TimeAct      =  0.4250;   // Time scale of contraction pulse
	}
	TR               =  0.2500;
	TD               =  0.2500;
	CRest            =  0.0200;
	Adapt_LsBe       =  2.2000;   // For adaptation
    Adapt_LsEe       =  1.7500;   // For adaptation
	// Adapt_SfPasMax   =  2.0e+004; // For adaptation JOOST
	Adapt_SfPasMax   =  10000;    // For adaptation

    // Set simulation state variables
	ElapsedTime =  0.0;           // Time since beginning of heart beat (ms)
	Ef          = -0.0124;        // Fiber strain
	C           =  0.0201;
	CDot        = -0.0028;
	Lsi         =  1.9336;        // Internal sarcomere length
	LsiDot      = -0.0433;        // d/dt Internal sarcomere length
	Ls          =  1.9734;        // Sarcomere length
	SfPasT      =  2.6546e+003;
	Sf          =  3.5004e+003;   // Fiber stress
	DSfDEf      =  9.9001e+004;   // Fiber stiffness
}
 