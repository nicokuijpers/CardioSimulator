#include <iostream>
#include <string>
#include <cmath>
#include "defs.h"
#include "circsettings.h"
#include "error.h"
#include "tokens.h"
#include "scanner.h"
#include "circelement.h"
#include "compliance.h"
#include "sarcomere.h"
#include "patch.h"
#include "fiber.h"

/*---------------------------------------------------------------+
| Class: Patch                                                   |
| Representation of a patch of the sheet encapsulating a cavity. |
| Inherits from CircElement                                      |
|                                                                |
| Nico Kuijpers and Theo Arts                                    |
| September 3, 2008                                              |
| Maastricht University                                          |
|						                                         |
| Evelien Hermeling	                                             |
| Include reference to fiber (CardioSimulator)                   |
| October 12, 2009			                                     |
| Maastricht University                                          |
|                                                                |
| Adaptation factors saved to file                               |
| Nico Kuijpers                                                  |
| July 7, 2010                                                   |
| Maastricht University                                          |
|                                                                |
| Use delta stretch to update fiber mechanics                    |
| Nico Kuijpers, October 18, 2010                                |
|                                                                |
| Method updateWork()                                            |
| Nico Kuijpers, November 24, 2010                               |
|                                                                |
| Method readSpecification()                                     |
| Bug fix: fiber = NULL when sarcomere specified.                |
+---------------------------------------------------------------*/


// Constructor
Patch::Patch(string name, Fiber *patch_fiber)
{
	// Set name of circulation element
	setElementName(name);

	// Set pointer to fiber
	fiber = patch_fiber;

	// Initialize specification parameters
	AmRef = 0.0;  // Area of patch for reference sarcomere length
	VWall = 0.0;  // Wall volume of patch

    // Initialize simulation state variables
	Am     = 0.0;  // Current area of patch
	Cm     = 0.0;  // Curvature = 1/radius
	T      = 0.0;  // Wall tension (N/m)
	pTrans = 0.0;  // Transmural pressure
	DTDAm  = 0.0;  // Wall stiffness

	// Initialize simulation state variables of fiber
	Ef     = 0.0;  // Fiber strain (natural strain)
	Sf     = 0.0;  // Fiber stress (Cauchy stress)
	DSfDEf = 0.0;  // Fiber stiffness

	// Initialize variables for adaptation
	areaSum      = 0.0;  // Sum of area of wall laid as sheet
	curvatureSum = 0.0;  // Sum of curvature
	FacStrain    = 1.0;  // Ratio target strain / actual strain
	FacSfPasM    = 1.0;  // Ratio target SfPas  / actual SfPas
	FacLsAct     = 1.0;  // Ratio target LsAct  / actual LsAct
	FacSfPasAct  = 1.0;  // Ratio target SfPas  / actual SfPas
	FacVWall     = 1.0;  // Factor for wall volume adaptation
	FacAm        = 1.0;  // Factor for wall area adaptation

	// Initialize adaptation error
	errorWallVolume = 0.0;  // Error for wall volume adaptation
	errorWallArea   = 0.0;  // Error for wall area adaptation

	// Initialize pointer to sarcomere
	sarcomere = NULL;
}


// Destructor
Patch::~Patch()
{
    // Destroy sarcomere
	if (sarcomere != NULL)
	{
		delete sarcomere;
		sarcomere = NULL;
	}
}


// Method to initialize sheet mechanics
void Patch::initSheetMechanics( double tCycleAct)
{
	// Initialize sarcomere mechanics
	if (sarcomere != NULL)
	{
		// Initialize sarcomere mechanics
		// Set actual cycle time
		sarcomere->initFiberMechanics(tCycleAct);
	}
}


// Method to update sheet mechanics
void Patch::updateSheetMechanics (double area, double curvature, double deltaT)
{
	// Declarations
	double z, z2, z4;             // Ratio curvature / wall thickness
	double TDSf;                  // Best work balance TdA/SfdEf
	double fiber_delta_stretch;   // Change in fiber stretch (CardioSim)
	double dT;		              // Time step in milliseconds
	Time   timestep;              // Time step in microseconds

	/*-----------------------------------------------------------+
	| NOTE:                                                      |
	| Method Patch::updateSheetMechanics() may be called with    |
	| time step deltaT equal to zero during TriSeg computation.  |
	| Length of SE and PE are updated when deltaT = 0.           |
	|                                                            |
	| In CircAdapt:                                              |
	| Ef = log(Ls/LsRef) is natural strain of fiber              |
	| Sf is Cauchy stress of fiber                               |
	|                                                            |
	| In CardioSim:                                              |
	| fiber_stress  is 1st Piola Kirchhoff stress                |
	| fiber_stretch is fiber_length / fiber_ref_length           |
	|                                                            |
	| LsRef corresponds with sarcomere length 2.0 mu             |
	| fiber_ref_length corresponds with sarcomere length 1.7 mu  |
	| CircAdapt: LSREF       = 2.0 mu                            |
	| CardioSim: REFLENGTHPE = 1.7 mu                            |
	|                                                            |
	| Conversion from fiber stretch to natural strain:           |
	| Ef = log((REFLENGTHPE/LSREF) * fiber_stretch)              |
	|                                                            |
	| Conversion from natural strain to fiber stretch:           |
	| fiber_stretch = (LSREF/REFLENGTHPE) * exp(Ef)              |
	|                                                            |
	| Conversion from 1st Piola Kirchhoff to Cauchy stress:      |
	| Sf = fiber_stress * fiber_stretch                          |
	|                                                            |                                          |
	| Conversion from fiber stiffnes to Cauchy stiffness:        |
	| dSf/dEf = fiber_stiffness * fiber_stretch^2                |
	|                                                            |
	| Nico Kuijpers and Evelien Hermeling                        |
	| January 15, 2010                                           |
	| Maastricht University                                      |
	+-----------------------------------------------------------*/
	
	// Time step in microseconds
	timestep = (Time) (1000000 * deltaT);

	// Time step in milliseconds
	dT = deltaT*1000;

	// Update current area of patch
	Am = area;

	// Update curvature of patch
	Cm = curvature;
	
	// Compute ratio curvature / wall thickness 
	// Dimensionless z for wall thickness to cavity radius
	// For thick-walled sphere: z = VWall / (2*Vm)
	z  = 1.5 * (Cm/Am)*VWall; 
	z2 = z*z; 
	z4 = z2*z2;

	// Best work balance TdA/SfdEf
    // Polynomial approximate of ratio wall tension/fiber stress.
    // TDSf= 0.5 * VWall * (1+z2/3+z4/5+....)/Am
    TDSf = 0.5 * (1 + 0.27*z2) * (VWall/Am);

	// DEBUG Store current fiber strain
	double Ef_old = Ef;

    // Compute fiber strain
    Ef = 0.5 * log(Am/AmRef) - z2/12 -0.019*z4;

	// Update fiber mechanics in CardioSim
	if (fiber != NULL)
	{
		// Compute change in fiber stretch
		fiber_delta_stretch = (LSREF/REFLENGTHPE) * exp(Ef) - fiber->getStretch();

		/*----------- DEBUG LEAVE OUT ----------------------------*
		// Check whether 1.0 <= fiber_stretch <= 1.45
		if ((fiber->getStretch() + fiber_delta_stretch < 1.0) ||
			(fiber->getStretch() + fiber_delta_stretch > 1.45))
		{
			// Print warning message
			cerr << "WARNING: Patch " << getElementName() << "\n";
			cerr << " fiber stretch = " << fiber->getStretch();
			cerr << " delta stretch = " << fiber_delta_stretch;
			cerr << " new stretch = " << fiber->getStretch() + fiber_delta_stretch;
			cerr << "\n";

			// Ensure 1.0 < fiber_stretch <= 1.45
			// DEBUG LEAVE OUT
			// fiber_delta_stretch = 0.0;
		}
		*--------------------------------------------------------*/

		// Update fiber mechanics in CardioSim
		fiber->updateMechanics(fiber_delta_stretch, timestep);
		
		// Obtain stress from fiber mechanics in CardioSim
		// Convert from kPa to Pa
		// Convert from 1st Piola Kirchhoff stress to Cauchy stress
		Sf = 1000 * fiber->getStress() * fiber->getStretch();

		// Obtain stiffness from fiber mechanics in CardioSim
		// Convert from kPa to Pa
		// Convert from 1st Piola Kirchhoff stress to Cauchy stress
		DSfDEf = 1000 * fiber->getStretch() *
		  (fiber->getStiffness() * fiber->getStretch() + fiber->getStress());

		// Ensure minimal stiffness
		// DSfDEf = max(100000.0,DSfDEf);
	}

	// Update fiber mechanics of sarcomere
	if (sarcomere != NULL)
	{
		// Update fiber mechanics
		sarcomere->updateFiberMechanics(Ef,deltaT);
		
		// Obtain stress from fiber mechanics
		Sf = sarcomere->getFiberStress();
		
		// Obtain stiffness from fiber mechanics
		DSfDEf = sarcomere->getFiberStiffness();
	}

    // Compute wall tension (N/m)
    T = TDSf * Sf;

	// Compute transmural pressure
    pTrans = 2 * T * Cm;

	// Compute wall stiffness
    DTDAm = 0.5 * (TDSf * DSfDEf)/Am;
}


// Method to update work for all nodes in fiber
void Patch::updateWork()
{
	// Update work for fiber
	if (fiber != NULL)
	{
		// Update work for all nodes in fiber
		fiber->updateWork();
	}
}


// Method to initialize adaptation variables
void Patch::initAdaptation()
{
	// Initialize variables for adaptation
	areaSum       = 0.0;  // Sum of area of wall laid as sheet
	curvatureSum  = 0.0;  // Sum of curvature
	FacStrain     = 1.0;  // Ratio target strain / actual strain
	FacSfPasM     = 1.0;  // Ratio target SfPas  / actual SfPas
	FacLsAct      = 1.0;  // Ratio target LsAct  / actual LsAct
	FacSfPasAct   = 1.0;  // Ratio target SfPas  / actual SfPas
	FacVWall      = 1.0;  // Factor for wall volume adaptation
	FacAm         = 1.0;  // Factor for wall area adaptation

	// Initialize adaptation variables for sarcomere
	if (sarcomere != NULL)
	{
		sarcomere->initAdaptation();
	}

	// Initialize adaptation variables for fiber
	if (fiber != NULL)
	{
		fiber->initAdaptation();
	}
}


// Method to update adaptation variables
void Patch::updateAdaptation()
{
	// Update sum of area of wall laid as sheet
	areaSum += Am;

	// Update sum of curvature
	curvatureSum += Cm;

	// Update adaptation variables for sarcomere
	if (sarcomere != NULL)
	{
		sarcomere->updateAdaptation();
	}

	// Update adaptation variables for fiber
	if (fiber != NULL)
	{
		fiber->updateAdaptation();
	}
}


// Method to perform adaptation
void Patch::adapt (bool adaptWV, bool adaptSL, bool adaptWA, 
				   double EAmRef, int nrAdaptUpdates)
{
	// Declarations
	double areaMean;       // Mean of area of wall laid as sheet
	double curvatureMean;  // Mean of curvature

	// Compute mean of area of wall laid as sheet
	areaMean = areaSum / nrAdaptUpdates;

	// Compute mean of curvature
	curvatureMean = curvatureSum / nrAdaptUpdates;

	// Adapt sarcomere and compute adaptation factors
	if (sarcomere != NULL)
	{
		sarcomere->adapt(adaptSL,EAmRef,nrAdaptUpdates,
		             &FacStrain,&FacSfPasM,&FacLsAct,&FacSfPasAct);
	}

	// Adapt fiber and compute adaptation factors
	if (fiber != NULL)
	{
		fiber->adapt(adaptSL,EAmRef,nrAdaptUpdates,
		             &FacStrain,&FacSfPasM,&FacLsAct,&FacSfPasAct);
	}


	// Compute factors for adaptation
	FacVWall = pow(FacStrain,0.25) * pow(FacSfPasM,-0.19) *
		       pow(FacLsAct,-0.23) * pow(FacSfPasAct,0.13);
	FacAm    = pow(FacStrain,-0.35) * pow(FacSfPasM,-0.14) *
		       pow(FacLsAct,2.30) * pow(FacSfPasAct,-1.16);

	// Adapt wall volume
	if (adaptWV)
	{
		// Adapt wall volume
		// Hypertrophy by stretch of passive matrix,
		// preservation of fiber length
		VWall = VWall * FacVWall;

		// Determine adaptation error for wall volume
		errorWallVolume = abs(log(FacVWall));
	}

	// Adapt wall area
	if (adaptWA)
	{
		// Adapt wall area
		// Strain softening of passive matrix by creep
		AmRef = FacAm * AmRef;

		// Determine adaptation error for wall area
		errorWallArea = abs(log(FacAm));
	}
}


// Implement method to print state
void Patch::print()
{
	// Print specification parameters
	cout << "AmRef  = " << AmRef  << "\n";
	cout << "VWall  = " << VWall  << "\n";

    // Print simulation state variables
	cout << "Am     = " << Am     << "\n";
	cout << "Cm     = " << Cm     << "\n";
	cout << "T      = " << T      << "\n";
	cout << "pTrans = " << pTrans << "\n";
	cout << "DTDAm  = " << DTDAm  << "\n";

	// Print state of sarcomere
	if (sarcomere != NULL)
	{
		// Print state of sarcomere
		sarcomere->print();
	}

	// Print state of fiber
	if (fiber != NULL)
	{
		// Print state of fiber
		cout << "Ef     = " << Ef     << "\n";
		cout << "Sf     = " << Sf     << "\n";
		cout << "DSfDEf = " <<DSfDEf  << "\n";
	}
}


// Implement method to write specificatioin to file
void Patch::writeSpecification (ostream *file)
{
	// Write specification parameters to file
	*file << "AmRef     : " << AmRef;
	*file << "\t% Area of patch for reference sarcomere length [m2]\n";
	*file << "VWall     : " << VWall;
	*file << "\t% Wall volume of patch [m3]\n";

	// Write specification parameters of sarcomere to file
	if (sarcomere != NULL)
	{
		// Write specification of sarcomere
		*file << "Sarcomere :\n";
		sarcomere->writeSpecification(file);
	}

	// Write specification parameters of sarcomere to file
	if (fiber != NULL)
	{
		// Write specification of fiber
		*file << "Fiber :\n";
		fiber->writeSpecification(file);
	}
}


// Implement method to read specification from file
void Patch::readSpecification (Scanner *scanner)
{
	// Declarations
	string input; // Input string

	// Check name of patch
	input = scanner->expectString();
	scanner->expectSym(T_COLON);
	if (input != getElementName())
	{
		// Error: wrong patch
		cerr << "ERROR: " << getElementName();
		cerr << " expected at line ";
		cerr << scanner->getCurLine() << "\n";
		scanner->closeFile();
	}

	// Read specification parameter AmRef
	input = scanner->expectString();
	scanner->expectSym(T_COLON);
	AmRef = scanner->expectDouble();

	// Read specification parameter VWall
	input = scanner->expectString();
	scanner->expectSym(T_COLON);
	VWall = scanner->expectDouble();

	// Read specification parameters for sarcomere or fiber
	input = scanner->expectString();
	scanner->expectSym(T_COLON);
	if (input == "Sarcomere")
	{
		// Create sarcomere and read specification
		sarcomere = new Sarcomere();
		sarcomere->readSpecification(scanner);

		// Do not update fiber
		fiber = NULL;
	}
	else if (input == "Fiber")
	{
		// Read specification for fiber
		if (fiber != NULL)
		{
			fiber->readSpecification(scanner);
		}
		else
		{
			// Error: fiber does not exist
			cerr << "ERROR: Fiber not created\n";
			scanner->closeFile();
			throw Error (ERR_NOTINITIALIZED);
		}
	}
	else
	{
		// Error: Sarcomere or Fiber expected
		cerr << "ERROR: Sarcomere or Fiber expected ";
	    cerr << "at line " << scanner->getCurLine() << "\n";
		scanner->closeFile();
		throw Error (ERR_READERR);
	}
}


// Implement method to write configuration to file
void Patch::writeConfiguration (ostream *file)
{ 
	// No configuration parameters to write
}


// Implement of method to read configuration from file
void Patch::readConfiguration (Scanner *scanner,
                               list<Compliance*> *compliances)
{
	// No configuration parameters to read
}


// Implement method to write state to file
void Patch::writeState (ostream *file)
{
	// Write state variables to file
	*file << "Am     : " << Am;
	*file << " % Current area of patch [m2]\n";
	*file << "Cm     : " << Cm;
	*file << " % Curvature = 1/radius [m-1]\n";
	*file << "T      : " << T;
	*file << " % Wall tension [N/m]\n";
	*file << "pTrans : " << pTrans;
	*file << " % Transmural pressure [pA]\n";
	*file << "DTDAm  : " << DTDAm;
	*file << " % Wall stiffness [N]\n";

	// Write state variables of sarcomere to file
	if (sarcomere != NULL)
	{
		// Write state of sarcomere
		sarcomere->writeState(file);
	}
}


// Implement method to read state from file
void Patch::readState (Scanner *scanner)
{
	// Declarations
	string dummy;  // Dummy string

	// Read state variable Am
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	Am = scanner->expectDouble();

	// Read state variable Cm
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	Cm = scanner->expectDouble();

	// Read state variable T
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	T = scanner->expectDouble();

	// Read state variable pTrans
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	pTrans = scanner->expectDouble();

	// Read state variable DTDAm
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	DTDAm = scanner->expectDouble();

	// Read state variables of sarcomere
	if (sarcomere != NULL)
	{
		// Read state of sarcomere
		sarcomere->readState(scanner);
	}
	
	// Initialize fiber mechanics
	if (fiber != NULL)
	{
		/*--------------------------------------------------------+
		| Patch has a fiber (CardioSimulator).                    |
		| Intitialize reference length of each segment in fiber   |
		| depending on initial natural strain.                    |
		| Initial strain calculated using Am and AmRef.           |
		| Target stretch of fiber calculated from initial strain. | 
		+--------------------------------------------------------*/
		double stretchTarget;   // Target value of stretch
		double Ef_init;         // Initial natural strain
		double z, z2, z4;       // To compute fiber strain 

		// For thick-walled sphere: z = VWall / (2*Vm)
		z  = 1.5 * (Cm/Am)*VWall; 
		z2 = z*z; 
		z4 = z2*z2;

		// Compute initial fiber natural strain
		Ef_init = 0.5 * log(Am/AmRef) - z2/12 -0.019*z4;

		// Compute target value of stretch for fiber
		stretchTarget = exp(Ef_init) * (LSREF/REFLENGTHPE);

		// Initialize fiber
		fiber->initIsometricStretch(stretchTarget);
	}
}


// Implement method to write information to monitor file
void Patch::writeMonitorInfo (ostream *file, int *colnr)
{
	// Write information of simulation state variables to file
	*file << "% " << *colnr;
	*file << ". Current area of patch (Am) [m2]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". Curvature = 1/radius (Cm) [m-1]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". Wall tension (T) [N/m]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". Transmural pressure (pTrans) [Pa]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". dTension/dArea compliance (wall stiffness)  (DTDAm) [N]\n";
	(*colnr)++;

	// Write information of simulation state of sarcomere to file
	if (sarcomere != NULL)
	{
		// Write information of sarcomere
		sarcomere->writeMonitorInfo(file,colnr);
	}

	// Write information of simulation state of fiber to file
	if (fiber != NULL)
	{
		// Write information of fiber
		*file << "% " << *colnr;
		*file << ". Fiber natural strain (Ef) [-]\n";
		(*colnr)++;
		*file << "% " << *colnr;
		*file << ". Fiber Cauchy stress (Sf) [Pa]\n";
		(*colnr)++;
		*file << "% " << *colnr;
		*file << ". Fiber stiffness (DSfEf) [Pa]\n";
		(*colnr)++;
	}
}


// Implement method to write state to monitor file
void Patch::writeMonitorState (ostream *file)
{
	// Write state variables to file
	*file << Am << "\t" << Cm << "\t" << T  << "\t";
	*file << pTrans << "\t" << DTDAm << "\t";

	// Write state of sarcomere to file
	if (sarcomere != NULL)
	{
		// Write state of sarcomere
		sarcomere->writeMonitorState(file);
	}

	// Write state variables of fiber to file
	if (fiber != NULL)
	{
		// Write state of fiber to file
		*file << Ef << "\t" << Sf << "\t";
		*file << DSfDEf << "\t";
	}
}


// Implement method to write information to adaptation file
void Patch::writeAdaptationInfo (ostream *file, int *colnr)
{
	// Write adaptation information of patch to file
	*file << "% " << *colnr;
	*file << ". Area of patch for reference sarcomere length (AmRef) [m2]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". Error for wall area adaptation (errorWallArea) [-]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". Wall volume of patch (VWall) [m3]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". Error for wall volume adaptation (errorWallVolume) [-]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". Ratio target strain / actual strain (FacStrain) [-]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". Ratio target SfPas  / actual SfPas (FacSfPasM) [-]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". Ratio target LsAct  / actual LsAct (FacLsAct) [-]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". Ratio target SfPas  / actual SfPas (FacSfPasAct) [-]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". Factor for wall volume adaptation (FacVWall) [-]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". Factor for wall area adaptation (FacAm) [-]\n";
	(*colnr)++;
	
	// Write adaptation information of sarcomere to file
	if (sarcomere != NULL)
	{
		// Write adaptation information of sarcomere to file
		sarcomere->writeAdaptationInfo(file,colnr);
	}

	// Write adaptation information of fiber to file
	if (fiber != NULL)
	{
		// Write adaptation information of fiber to file
		fiber->writeAdaptationInfo(file,colnr);
	}
}


// Implement method to write state to adaptation file
void Patch::writeAdaptationState (ostream *file)
{
	// Write adaptation state of patch to file
	*file << AmRef  << "\t" << errorWallArea   << "\t";
	*file << VWall  << "\t" << errorWallVolume << "\t";
	*file << FacStrain << "\t" << FacSfPasM << "\t";
	*file << FacLsAct  << "\t" << FacSfPasAct << "\t";
	*file << FacVWall  << "\t" << FacAm << "\t";

	// Write adaptation state of sarcomere to file
	if (sarcomere != NULL)
	{
		// Write adaptation state of sarcomere to file
		sarcomere->writeAdaptationState(file);
	}

	// Write adaptation state of fiber to file
	if (fiber != NULL)
	{
		// Write adaptation state of fiber to file
		fiber->writeAdaptationState(file);
	}
}



// Method to set default parameters for left atrium
void Patch::setParLeftAtrium()
{
	// Set specification parameters
	AmRef     = 0.0094;       // Area of patch for reference sarcomere length
	VWall     = 1.2132e-005;  // Wall volume of patch

	// Set simulation state variables
	Am     =   0.0097;        // Current area of patch
	Cm     =  33.4295;        // Curvature = 1/radius
	T      =  10.5538;        // Wall tension [N/m]
	pTrans = 705.6142;        // Transmural pressure
	DTDAm  =   9.6099e+003;   // Wall stiffness

	// Create sarcomere and set parameters
	if (fiber == NULL)
	{
		// Create sarcomere and set parameters
		sarcomere = new Sarcomere();
		sarcomere->setParLeftAtrium();
	}
}


// Method to set default parameters for right atrium
void Patch::setParRightAtrium()
{
	// Set specification parameters
	AmRef     = 0.0088;       // Area of patch for reference sarcomere length
	VWall     = 4.6010e-006;  // Wall volume of patch

	// Set simulation state variables
	Am     =   0.0082;        // Current area of patch
	Cm     =  35.9257;        // Curvature = 1/radius
	T      =   2.3890;        // Wall tension [N/m]
	pTrans = 171.6516;        // Transmural pressure
	DTDAm  =   4.0053e+003;   // Wall stiffness

	// Create sarcomere and set parameters
	if (fiber == NULL)
	{
		// Create sarcomere and set parameters
		sarcomere = new Sarcomere();
		sarcomere->setParRightAtrium();
	}
}


// Method to set default parameters for left ventricle
void Patch::setParLeftVentricle (bool adaptexercise)
{
	// Set specification parameters
#ifdef TWINBUBBLE
	AmRef     = 0.0095;       // Area of patch for reference sarcomere length (TwinBubble) 
	VWall     = 1.0359e-004;  // Wall volume of patch (TwinBubble)
#else
	AmRef     = 0.0095 + 0.0041;   // Area of patch for reference sarcomere length (No TwinBubble) 
	VWall     = 1.0359e-004 + 3.6798e-005;  // Wall volume of patch (No TwinBubble)
#endif

	// Set simulation state variables
	Am     =   0.0098;        // Current area of patch
	Cm     = -27.3279;        // Curvature = 1/radius
	T      =  14.3749;        // Wall tension [N/m]
	pTrans =-785.6697;        // Transmural pressure
	DTDAm  =   2.1649e+004;   // Wall stiffness

	// Create sarcomere and set parameters
	if (fiber == NULL)
	{
		sarcomere = new Sarcomere();
		sarcomere->setParLeftVentricle(adaptexercise);
	}
}


// Method to set default parameters for septum of ventricle
void Patch::setParSeptumVentricle (bool adaptexercise)
{
	// Set specification parameters
	AmRef     = 0.0041;       // Area of patch for reference sarcomere length
#ifdef TWINBUBBLE
	VWall     = 3.6798e-005;  // Wall volume of patch (TwinBubble)
#else
	VWall     = 0.0;          // Wall volume of patch (No TwinBubble)
#endif

	// Set simulation state variables
	Am     =   0.0043;        // Current area of patch
	Cm     =  19.9584;        // Curvature = 1/radius
	T      =  10.8100;        // Wall tension [N/m]
	pTrans = 431.4993;        // Transmural pressure
	DTDAm  =   3.8108e+004;   // Wall stiffness

	// Create sarcomere and set parameters
	if (fiber == NULL)
	{
		// Create sarcomere and set parameters
		sarcomere = new Sarcomere();
		sarcomere->setParSeptumVentricle(adaptexercise);
	}
}


// Method to set default parameters for right ventricle
void Patch::setParRightVentricle (bool adaptexercise)
{
	// Set specification parameters
	AmRef     = 0.0116;       // Area of patch for reference sarcomere length
	VWall     = 4.3367e-005;  // Wall volume of patch

	// Set simulation state variables
	Am     =   0.0113;        // Current area of patch
	Cm     =  26.4037;        // Curvature = 1/radius
	T      =   6.7374;        // Wall tension [N/m]
	pTrans = 355.7847;        // Transmural pressure
	DTDAm  =   8.4051e+003;   // Wall stiffness

	// Create sarcomere and set parameters
	if (fiber == NULL)
	{
		// Create sarcomere and set parameters
		sarcomere = new Sarcomere();
		sarcomere->setParRightVentricle(adaptexercise);
	}
}

