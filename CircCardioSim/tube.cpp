#include <iostream>
#include <string>
#include <cmath>
#include <list>
#include "defs.h"
#include "circsettings.h"
#include "error.h"
#include "tokens.h"
#include "scanner.h"
#include "circelement.h"
#include "compliance.h"
#include "tube.h"

/*---------------------------------------------------------------+
| Class: Tube                                                    |
| Representation of the entrance of a compliant blood vessel.    |
| Inherits from Compliance.                                      |
|                                                                |
| Nico Kuijpers and Theo Arts                                    |
| September 7, 2008                                              |
| Maastricht University                                          |
+---------------------------------------------------------------*/


// Definition of model constants
const double Tube::rhob = BLOODDENSITY; // Density of blood


// Constructor
Tube::Tube(string name)
	: Compliance(name)
{
    // Default initialization

	// Set name of circulation element
	setElementName(name);

	// Initialize specification parameters
	k     = 0.0;  // Stiffness exponent of wall material
	q0    = 0.0;  // Mean flow at rest
	p0    = 0.0;  // Mean pressure at rest
	Len   = 0.0;  // Effective length of vessel (compliance)
	pMax  = 0.0;  // Maximum pressure
	AWall = 0.0;  // Cross-sectional area of wall
	A0    = 0.0;  // Mean cross-section at rest

	// Initialize specification parameters for adaptation
	WallStressAdapt = 0.0;  // Maximum wall stress
	vFlowMeanAdapt  = 0.0;  // Mean flow velocity
	vImpactAdapt    = 0.0;  // Shock wave velocity due to body movement

	// Initialize variables for adaptation
	qRemodSum         = 0.0;  // Sum of qRemod
	qPosRemodSum      = 0.0;  // Sum of max(0.0,qRemod)
	qNegRemodSum      = 0.0;  // Sum of max(0.0,-qRemod)
	areaSum           = 0.0;  // Sum of cross-sectional area
	pressureSquareSum = 0.0;  // Sum of square of pressure
	pMaxMax           = 0.0;  // Maximum pMax
	WallStressMax     = 0.0;  // Maximum wall stress
}


// Destructor
Tube::~Tube()
{
    // Nothing
}


// Method to update tube dynamics
void Tube::updateTubeDynamics (double deltaT)
{
	// Declarations
	double AWalld3;  // One-third of cross-sectional area of wall
	double aux;      // Help variable

	// Update volume of tube
	V += deltaT * VDot;

	// Compute one-third of cross-sectional area of wall
	AWalld3 = AWall/3.0;

	// Compute mean cross-section of tube (safe for A0 < 0)
	A = max(0.001*A0,V/Len);

	// Compute pressure (safe for collapse)
	aux = pow((A+AWalld3)/(A0+AWalld3),(k/3.0)-1.0);
	p   = p0 * (aux - 0.01*(A0/A));

	// Compute impedance
	// Avoid (too) high impedance for low pressure
	Z = sqrt(rhob * (k-3) * (max(1.0,p)/3.0)) / (A + AWalld3);

	// Initialize pressure at entrance
	pIn = p;

	// Initialize d/dt Volume
	VDot = 0.0;

	// Initialize through flow used for diameter adaptation
	qRemod = 0.0;
}


// Implement method to initialize adaptation variables
void Tube::initAdaptation()
{
	// Initialize variables for adaptation
	qRemodSum          = 0.0;  // Sum of qRemod
	qPosRemodSum       = 0.0;  // Sum of max(0.0,qRemod)
	qNegRemodSum       = 0.0;  // Sum of max(0.0,-qRemod)
	areaSum            = 0.0;  // Sum of cross-sectional area
	pressureSquareSum  = 0.0;  // Sum of square of pressure
	pMaxMax            = 0.0;  // Maximum pMax
	WallStressMax      = 0.0;  // Maximum wall stress
}


// Implement method to update adaptation variables
void Tube::updateAdaptation()
{
	// Declarations
	double pMaxVal; // Current value of maximum pressure 

	// Update sum of qRemod
	qRemodSum += qRemod;

	// Update sum of max(0.0,qRemod)
	qPosRemodSum += max(0.0,qRemod);

	// Update sum of max(0.0,-qRemod)
	qNegRemodSum += max(0.0,-qRemod);

	// Update sum of cross-sectional area
	areaSum += A;

	// Update sum of square of pressure
	pressureSquareSum += p*p;

	// Update maximum pMax
	// vImpactAdapt is shock wave velocity due to body movement
	pMaxVal = pIn + Z * A * vImpactAdapt;
	pMaxMax = max(pMaxMax,pMaxVal);

	// Update maximum wall stress
	WallStressMax = max(WallStressMax,pMaxVal*(1.0 + 3.0*(A/AWall)));
}


// Method to adapt diameter
void Tube::adaptDiameter(int nrAdaptUpdates)
{
	// Declarations
	double qPos;               // Mean of max(0.0,qRemod)
	double qNeg;               // Mean of max(0.0,-qRemod)
	double qMean;              // Mean of qRemod
	double qMedian;            // Median of qPos, qNeg and qMean
	double areaMean;           // Mean of cross-sectional area
	double vFlowMean;          // Mean flow velocity
	double Fac_vFlow;          // Factor to compute mean cross-section at rest
	double pressureSquareMean; // Mean of square of pressure
	double Fac_p0;             // Factor to compute mean pressure at rest

	// Consistency check: check validity of adaptation variables
	if (nrAdaptUpdates == 0)
	{
		// Error: adaptation variables not valid
		cerr << "ERROR: Adaptation variables not valid ";
		cerr << "in method call Tube::adaptDiameter()\n";
		throw Error(ERR_INVALIDCALL);
	}

	// Compute qPos, qNeg and qMean
	qPos  = qPosRemodSum / nrAdaptUpdates;
	qNeg  = qNegRemodSum / nrAdaptUpdates;
	qMean = absval(qRemodSum / nrAdaptUpdates);

	// Compute median of qPos, qNeg and qMean
	// to determine size of entering blood vessel
	qMedian = median(qPos,qNeg,qMean);

	// Compute mean of cross-sectional area
	areaMean = areaSum / nrAdaptUpdates;

	// Compute mean flow velocity
	vFlowMean = qMedian / areaMean;

	// Adapt mean cross-section at rest
	Fac_vFlow = vFlowMeanAdapt / vFlowMean;
	A0        = A0 / pow(Fac_vFlow,0.1);

	// Compute mean of square of pressure
	pressureSquareMean = pressureSquareSum / nrAdaptUpdates;

	// Adapt mean pressure at rest
	Fac_p0 = p0 / sqrt(pressureSquareMean);
	p0     = pow(Fac_p0,0.3) * sqrt(pressureSquareMean);
}


// Method to adapt wall volume
void Tube::adaptWallVolume(int nrAdaptUpdates)
{
	// Declarations
	double FacWallStress; // Wall stress factor

	// Consistency check: check validity of adaptation variables
	if (nrAdaptUpdates == 0)
	{
		// Error: adaptation variables not valid
		cerr << "ERROR: Adaptation variables not valid ";
		cerr << "in method call Tube::adaptWallVolume()\n";
		throw Error(ERR_INVALIDCALL);
	}

	// Compute wall stress factor
	FacWallStress = WallStressAdapt / WallStressMax;

	// Adapt cross-sectional area of wall
	AWall = AWall / pow(FacWallStress,0.5);

	// Adapt maximum pressure
	pMax = pMax * pow((pMaxMax/pMax),0.25);
}


// Implement method to print state
void Tube::print()
{
	// Print state of compliance
	Compliance::print();

	// Print specification parameters
	cout << "k     = " << k     << "\n";
	cout << "q0    = " << q0    << "\n";
	cout << "p0    = " << p0    << "\n";
	cout << "Len   = " << Len   << "\n";
	cout << "pMax  = " << pMax  << "\n";
	cout << "AWall = " << AWall << "\n";
	cout << "A0    = " << A0    << "\n";

	// Print specification parameters for adaptation
	cout << "WallStressAdapt = " << WallStressAdapt << "\n";
	cout << "vFlowMeanAdapt  = " << vFlowMeanAdapt  << "\n";
	cout << "vImpactAdapt    = " << vImpactAdapt    << "\n";
}


// Implement method to write specificatioin to file
void Tube::writeSpecification (ostream *file)
{
	// Write specification of compliance
	Compliance::writeSpecification(file);

	// Write specification parameters to file
	*file << "k               : " << k;
	*file << "\t\t% Stiffness exponent of wall material []\n";
	*file << "q0              : " << q0;
	*file << "\t% Mean flow at rest [m/s]\n";
	*file << "p0              : " << p0;
	*file << "\t% Mean pressure at rest [pA]\n";
	*file << "Len             : " << Len;
	*file << "\t% Effective length of vessel (compliance) []\n";
	*file << "pMax            : " << pMax;
	*file << "\t% Maximum pressure [pA]\n";
	*file << "AWall           : " << AWall;
	*file << "\t% Cross-sectional area of wall [m2]\n";
	*file << "A0              : " << A0;
	*file << "\t% Mean cross-section at rest [m2]\n";
	*file << "WallStressAdapt : " << WallStressAdapt;
	*file << "\t% Maximum wall stress [pA]\n";
	*file << "vFlowMeanAdapt  : " << vFlowMeanAdapt;
	*file << "\t% Mean flow velocity [m/s]\n";
	*file << "vImpactAdapt    : " << vImpactAdapt;
	*file << "\t% Shock wave velocity due to body movement [m/s]\n";
}


// Implement method to read specification from file
void Tube::readSpecification (Scanner *scanner)
{
	// Declarations
	string  dummy;  // Dummy string

	// Read specification of compliance
	Compliance::readSpecification(scanner);

	// Read specification parameter k
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	k = scanner->expectDouble();

	// Read specification parameter q0
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	q0 = scanner->expectDouble();

	// Read specification parameter p0
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	p0 = scanner->expectDouble();

	// Read specification parameter Len
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	Len = scanner->expectDouble();

	// Read specification parameter pMax
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	pMax = scanner->expectDouble();

	// Read specification parameter AWall
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	AWall = scanner->expectDouble();

	// Read specification parameter A0
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	A0 = scanner->expectDouble();

	// Read specification parameter WallStressAdapt
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	WallStressAdapt = scanner->expectDouble();

	// Read specification parameter vFlowMeanAdapt
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	vFlowMeanAdapt = scanner->expectDouble();

	// Read specification parameter vImpactAdapt
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	vImpactAdapt = scanner->expectDouble();
}


// Implement method to write state to file
void Tube::writeState (ostream *file)
{
	// Write state of compliance state parameters
	Compliance::writeState (file);

	// No simulation state variables
}


// Implement method to read state from file
void Tube::readState (Scanner *scanner)
{
	// Read state of compliance state variables
	Compliance::readState (scanner);

	// No simulation state variables
}


// Implement method to write information to monitor file
void Tube::writeMonitorInfo (ostream *file, int *colnr)
{
	// Write information of compliance
	Compliance::writeMonitorInfo(file,colnr);

	// No simulation state variables
}


// Implement method to write state to monitor file
void Tube::writeMonitorState (ostream *file)
{
	// Write state of compliance state parameters
	Compliance::writeMonitorState(file);

	// No simulation state variables
}


// Implement method to write information to adaptation file
void Tube::writeAdaptationInfo (ostream *file, int *colnr)
{
	// Write adaptation information of compliance to file
	Compliance::writeAdaptationInfo(file,colnr);

	// Write adaptation information of tube to file
	*file << "% " << *colnr;
	*file << ". Mean pressure at rest (p0) [Pa]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". Maximum pressure (pMax) [Pa]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". Cross-sectional area of wall (AWall) [m2]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". Mean cross-section at rest (A0) [m2]\n";
	(*colnr)++;
}


// Implement method to write state to adaptation file
void Tube::writeAdaptationState (ostream *file)
{
	// Write adaptation state of compliance to file
	Compliance::writeAdaptationState(file);

	// Write adaptation state of tube to file
	*file << p0    << "\t" << pMax << "\t";
	*file << AWall << "\t" << A0   << "\t";
}


// Method to set default parameters for aorta (LArt)
void Tube::setParLArt()
{
	// Set specification parameters
	k     =  8.0;          // Stiffness exponent of wall material
	q0    =  8.5000e-005;  // Mean flow at rest
	p0    =  1.2298e+004;  // Mean pressure at rest
	Len   =  0.4001;       // Effective length of vessel (compliance)
	pMax  =  3.1856e+004;  // Maximum pressure
	AWall =  1.1636e-004;  // Cross-sectional area of wall
	A0    =  5.0007e-004;  // Mean cross-section at rest

	// Set specification parameters for adaptation
	WallStressAdapt = 5.0e+005;  // Maximum wall stress
	vFlowMeanAdapt  = 0.1700;    // Mean flow velocity
	vImpactAdapt    = 3.0;       // Shock wave velocity due to body movement

	// Set simulation state variables for compliance
	V      =  1.9538e-004;   // Volume of compliance
	VDot   = -8.1000e-005;   // d/dt Volume
	A      =  4.8830e-004;   // Cross-section of compliance
	p      =  1.1728e+004;   // Pressure of compliance
	Z      =  8.5949e+006;   // Impedance
	pIn    =  1.1032e+004;   // Pressure at entrance
	qRemod =  6.0834e-007;   // Through flow used for diameter adaptation
}


// Method to set default parameters for pulmonary venes (LVen)
void Tube::setParLVen()
{
	// Set specification parameters
	k     =  10.0;          // Stiffness exponent of wall material
	q0    =   8.5000e-005;  // Mean flow at rest
	p0    = 805.3027;       // Mean pressure at rest
	Len   =   0.2001;       // Effective length of vessel (compliance)
	pMax  =   9.1520e+003;  // Maximum pressure
	AWall =   4.2827e-005;  // Cross-sectional area of wall
	A0    =   5.0362e-004;  // Mean cross-section at rest

	// Set specification parameters for adaptation
	WallStressAdapt = 5.0e+005;  // Maximum wall stress
	vFlowMeanAdapt  = 0.1700;    // Mean flow velocity
	vImpactAdapt    = 3.0;       // Shock wave velocity due to body movement

	// Set simulation state variables for compliance
	V      =   9.3671e-005;  // Volume of compliance
	VDot   =  -5.9875e-005;  // d/dt Volume
	A      =   4.6823e-004;  // Cross-section of compliance
	p      = 674.0319;       // Pressure of compliance
	Z      =   2.6633e+006;  // Impedance
	pIn    = 514.5642;       // Pressure at entrance
	qRemod =  -1.2156e-004;  // Through flow used for diameter adaptation
}


// Method to set default parameters for pulmonary artery (RArt)
void Tube::setParRArt()
{
	// Set specification parameters
	k     =   8.0;          // Stiffness exponent of wall material
	q0    =   8.5000e-005;  // Mean flow at rest
	p0    =   3.2594e+003;  // Mean pressure at rest
	Len   =   0.2001;       // Effective length of vessel (compliance)
	pMax  =   1.4347e+004;  // Maximum pressure
	AWall =   5.9533e-005;  // Cross-sectional area of wall
	A0    =   5.0612e-004;  // Mean cross-section at rest

	// Set specification parameters for adaptation
	WallStressAdapt = 5.0e+005;  // Maximum wall stress
	vFlowMeanAdapt  = 0.1700;    // Mean flow velocity
	vImpactAdapt    = 3.0;       // Shock wave velocity due to body movement

	// Set simulation state variables for compliance
	V      =  9.2891e-005;  // Volume of compliance
	VDot   = -6.1016e-005;  // d/dt Volume
	A      =  4.6433e-004;  // Cross-section of compliance
	p      =  2.8038e+003;  // Pressure of compliance
	Z      =  4.5750e+006;  // Impedance
	pIn    =  2.5246e+003;  // Pressure at entrance
	qRemod =  6.7001e-007;  // Through flow used for diameter adaptation
}


// Method to set default parameters for systemic venes (RVen)
void Tube::setParRVen()
{
	// Set specification parameters
	k     =  10.0;          // Stiffness exponent of wall material
	q0    =   8.5000e-005;  // Mean flow at rest
	p0    = 381.4712;       // Mean pressure at rest
	Len   =   0.4001;       // Effective length of vessel (compliance)
	pMax  =   6.2551e+003;  // Maximum pressure
	AWall =   2.9968e-005;  // Cross-sectional area of wall
	A0    =   5.0027e-004;  // Mean cross-section at rest

	// Set specification parameters for adaptation
	WallStressAdapt = 5.0e+005;  // Maximum wall stress
	vFlowMeanAdapt  = 0.1700;    // Mean flow velocity
	vImpactAdapt    = 3.0;       // Shock wave velocity due to body movement

	// Set simulation state variables for compliance
	V      =   1.9705e-004;  // Volume of compliance
	VDot   =  -1.1531e-004;  // d/dt Volume
	A      =   4.9250e-004;  // Cross-section of compliance
	p      = 364.1710;       // Pressure of compliance
	Z      =   1.8798e+006;  // Impedance
	pIn    = 147.4118;       // Pressure at entrance
	qRemod =  -2.0031e-004;  // Through flow used for diameter adaptation
}



 