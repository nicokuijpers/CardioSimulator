#include <iostream>
#include <string>
#include <cmath>
#include <list>
#include "defs.h"
#include "circsettings.h"
#include "error.h"
#include "tokens.h"
#include "scanner.h"
#include "chamber.h"
#include "circelement.h"
#include "compliance.h"
#include "sack.h"

/*---------------------------------------------------------------+
| Class: Sack                                                    |
| Representation of pericardial sack.                            |
| Inherits from Compliance.                                      |
|                                                                |
| Nico Kuijpers and Theo Arts                                    |
| September 20, 2008                                             |
| Maastricht University                                          |
+---------------------------------------------------------------*/

// Definition of model constants for pericardial sack
const double Sack::pAdaptSack = SACKPRESSADAPT; // ????
const double Sack::kSack      = SACKSTIFFNESS;  // Stiffness of pericardial sack


// Constructor
Sack::Sack(string name)
	: Compliance(name)
{
    // Default initialization

	// Set name of circulation element
	setElementName(name);

	// Initialize specification parameters
	VrefSack = 0.0;  // Reference volume of sack

    // Initialize simulation state variables
	pSack = 0.0;     // Pressure of sack
	VSack = 0.0;     // Volume of sack

	// Initialize variables for adaptation
	pSackMax = 0.0;  // Maximum pressure of sack

	// Initialize adaptation error
	errorSackVolume = 0.0;
}


// Destructor
Sack::~Sack()
{
    // Nothing
}


// Method to update mechanics for pericardial sack
void Sack::updateSackMechanics (Chamber *LA, Chamber *RA,
					            Chamber *LV, Chamber *SV, Chamber *RV)
{
	// Declarations
	double VnormSack;  // Normalized volume of pericardial sack

	// Compute volume of pericardial sack
	VSack = LA->getVolume() + LA->getWallVolume() + 
	        RA->getVolume() + RA->getWallVolume() +
		    LV->getVolume() + LV->getWallVolume() + 
	        RV->getVolume() + RV->getWallVolume();

	// Add wall volume of ventricular septum to sack volume
	if (SV != NULL)
	{
		// Add wall volume of ventricular septum
		VSack += SV->getWallVolume();
	}

	// Compute normalized volume of pericardial sack
	// VrefSack is constraint reference volume of pericardial sack
	VnormSack = VSack / VrefSack;

	// Compute pressure of pericardial sack
	// pAdaptSack is ???
	// kSack represents stiffness of pericardial sack
	pSack = pAdaptSack * pow(VnormSack,kSack);

	// Adjust cavity pressures for pericardial sack
	// In human: pericardium is half around left atrium
	LA->addPressure(0.5 * pSack);
	RA->addPressure(pSack);
	LV->addPressure(pSack);
	RV->addPressure(pSack);
}


// Implement method to initialize adaptation variables
void Sack::initAdaptation()
{
	// Initialize maximum pressure of pericardial sack
	pSackMax = 0.0;
}


// Implement method to update adaptation variables
void Sack::updateAdaptation()
{
	// Update maximum pressure of pericardial sack
	pSackMax = max(pSackMax,pSack);
}


// Method to perform adaptation
void Sack::adapt()
{
	// Declarations
	double Fac_pMax;  // Adaptation factor

	// Compute adaptation factor
	Fac_pMax = pAdaptSack / pSackMax;

	// Adapt volume of pericardial sack
	VrefSack = VrefSack / pow(Fac_pMax,(0.3/kSack));

	// Compute adaptation error for pericardial sack
	errorSackVolume = abs(log(Fac_pMax));
}


// Implement method to print state
void Sack::print()
{
	// Print state of compliance
	Compliance::print();

	// Print specification parameters
	cout << "VrefSack = " << VrefSack << "\n";

    // Simulation state variables
	cout << "pSack    = " << pSack << "\n";
	cout << "VSack    = " << VSack << "\n";   
}


// Implement method to write specificatioin to file
void Sack::writeSpecification (ostream *file)
{
	// Write specification of compliance
	Compliance::writeSpecification(file);

	// Write specification parameters to file
	*file << "VrefSack : " << VrefSack;
	*file << "\t% Reference volume of sack [m3]\n";
}


// Implement method to read specification from file
void Sack::readSpecification (Scanner *scanner)
{
	// Declarations
	string  dummy;  // Dummy string

	// Read specification of compliance
	Compliance::readSpecification(scanner);

	// Read specification parameter VrefSack
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	VrefSack = scanner->expectDouble();
}


// Implement method to write state to file
void Sack::writeState (ostream *file)
{
	// Write state of compliance state parameters
	Compliance::writeState (file);

	// Write state variables to file
	*file << "pSack  : " << pSack;
	*file << "\t% Pressure of sack [pA]\n";
	*file << "VSack  : " << VSack;
	*file << "\t% Volume of sack [m3]\n";
}


// Implement method to read state from file
void Sack::readState (Scanner *scanner)
{
	// Declarations
	string dummy;  // Dummy string

	// Read state of compliance
	Compliance::readState(scanner);

	// Read state variable pSack
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	pSack = scanner->expectDouble();

	// Read state variable VSack
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	VSack = scanner->expectDouble();
}


// Implement method to write information to monitor file
void Sack::writeMonitorInfo (ostream *file, int *colnr)
{
	// Write information of compliance
	Compliance::writeMonitorInfo(file,colnr);

	// Write information of simulation state variables to file
	*file << "% " << *colnr;
	*file << ". Pressure of sack (pSack) [pA]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". Volume of sack (VSack) [m3]\n";
	(*colnr)++;
}


// Implement method to write state to monitor file
void Sack::writeMonitorState (ostream *file)
{
	// Write state of compliance state parameters
	Compliance::writeMonitorState(file);

	// Write state variables to file
	*file << pSack << "\t";
	*file << VSack << "\t";
}


// Implement method to write information to adaptation file
void Sack::writeAdaptationInfo (ostream *file, int *colnr)
{
	// Write adaptation information of pericardial sack to file
	*file << "% " << *colnr;
	*file << ". Volume of pericardial sack (VrefSack) [m3]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". Error for sack volume adaptation (errorSackVolume) [-]\n";
	(*colnr)++;
}


// Implement method to write state to adaptation file
void Sack::writeAdaptationState (ostream *file)
{
	// Write adaptation state of pericardial sack to file
	*file << VrefSack << "\t" << errorSackVolume << "\t";
}


// Method to set default parameters for pericardium
void Sack::setParPericardium()
{
	// Set specification parameters
	VrefSack = 7.6856e-004;  // Reference volume of sack

    // Set simulation state variables
	pSack    = 58.5907;      // Pressure of sack
	VSack    =  6.2024e-004; // Volume of sack
}




