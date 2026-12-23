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

/*---------------------------------------------------------------+
| Class: Compliance                                              |
| Representation of a compliant chamber or blood vessel.         |
| Inherits from CircElement.                                     |
| Chamber and Tube inherit from Compliance.                      |
|                                                                |
| Nico Kuijpers and Theo Arts                                    |
| September 7, 2008                                              |
| Maastricht University                                          |
+---------------------------------------------------------------*/


// Constructor
Compliance::Compliance(string name)
{
	// Set name of circulation element
	setElementName(name);

    // Initialize simulation state variables
	V      = 0.0;   // Volume of compliance
	VDot   = 0.0;   // d/dt Volume
	A      = 0.0;   // Cross-section of compliance
	p      = 0.0;   // Pressure of compliance
	Z      = 0.0;   // Impedance
	pIn    = 0.0;   // Pressure at entrance
	qRemod = 0.0;   // Through flow used for diameter adaptation
}


// Destructor
Compliance::~Compliance()
{
    // Nothing
}


// Method to add pressure from pericardial sack
void Compliance::addPressure (double value)
{
	// Increase pressure with value
	p += value;
}


// Method to add incoming flow from peripheral resistance
void Compliance::addIncomingFlowFromResistance (double flow)
{
	// Add incoming flow to d/dt Volume
	VDot += flow;
}


// Method to subtract outgoing flow to peripheral resistance
void Compliance::subtractOutgoingFlowToResistance (double flow)
{
	// Subtract outgoing flow from d/dt Volume
	VDot -= flow;
}


// Method to add incoming flow from valve
void Compliance::addIncomingFlowFromValve (double flow)
{
	// Add incoming flow to d/dt Volume
	VDot += flow;

	// Update through flow used for diameter adaptation
	qRemod += flow;

	// Update pressure at entrance
	pIn = p + VDot*Z;
}


// Method to subtract outgoing flow to valve
void Compliance::subtractOutgoingFlowToValve (double flow)
{
	// Subtract outgoing flow from d/dt Volume
	VDot -= flow;

	// Update through flow used for diameter adaptation
	qRemod -= flow;

	// Update pressure at entrance
	pIn = p + VDot*Z;
}


// Virtual method to initialize adaptation variables
void Compliance::initAdaptation()
{
	// No adaptation variables
}


// Virtual method to update adaptation variables
void Compliance::updateAdaptation()
{
	// No adaptation variables
}


// Virtual implementation of method to print state
void Compliance::print()
{
	// Print name of circulation element
	cout << getElementName() << " :\n";

    // Print simulation state variables
	cout << "V      : " << V      << "\n";
	cout << "VDot   : " << VDot   << "\n";
	cout << "A      : " << A      << "\n";
	cout << "p      : " << p      << "\n";
	cout << "Z      : " << Z      << "\n";
	cout << "pIn    : " << pIn    << "\n";
	cout << "qRemod : " << qRemod << "\n";
}


// Virtual implementation of method to write specification to file
void Compliance::writeSpecification (ostream *file)
{
	// No specification parameters to write
}


// Virtual implementation of method to read specification from file
void Compliance::readSpecification (Scanner *scanner)
{
	// No specification parameters to read
}


// Virtual implementation of method to write configuration to file
void Compliance::writeConfiguration (ostream *file)
{ 
	// No configuration parameters to write
}


// Virtual implementation of method to read configuration from file
void Compliance::readConfiguration (Scanner *scanner,
								  list<Compliance*> *compliances)
{
	// No configuration parameters to read
}


// Virtual implemenation of method to write state to file
void Compliance::writeState (ostream *file)
{
    // Write simulation state variables to file
	*file << "V      : " << V      << "\t% Volume of compliance [m3]\n";
	*file << "VDot   : " << VDot   << "\t% d/dt Volume [m3/s]\n";
	*file << "A      : " << A      << "\t% Cross-section of compliance [m2]\n";
	*file << "p      : " << p      << "\t% Pressure of compliance [N/m2]\n";
	*file << "Z      : " << Z      << "\t\t% Impedance [unit ??]\n";
	*file << "pIn    : " << pIn    << "\t% Pressure at entrance [N/m2]\n";
	*file << "qRemod : " << qRemod << "\t% Through flow for adaptation [m/s]\n";
}


// Virtual implementation of method to read state from file
void Compliance::readState (Scanner *scanner)
{
	// Declarations
	string dummy;  // Dummy string

	// Read simulation state variable V
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	V = scanner->expectDouble();
	
	// Read simulation state variable VDot
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	VDot = scanner->expectDouble();
	
	// Read simulation state variable A
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	A = scanner->expectDouble();
	
	// Read simulation state variable p
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	p = scanner->expectDouble();
	
	// Read simulation state variable Z
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	Z = scanner->expectDouble();
	
	// Read simulation state variable pIn
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	pIn = scanner->expectDouble();
	
	// Read simulation state variable qRemod
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	qRemod = scanner->expectDouble();
}


// Virtual implementation of method to write information to monitor file
void Compliance::writeMonitorInfo (ostream *file, int *colnr)
{
	// Write information of simulation state variables to file
	*file << "% " << *colnr << ". Volume of compliance V [m3]\n";
	(*colnr)++;
	*file << "% " << *colnr << ". d/dt Volume VDot [m3/s]\n";
	(*colnr)++;
	*file << "% " << *colnr << ". Cross-section of compliance A [m2]\n";
	(*colnr)++;
	*file << "% " << *colnr << ". Pressure of compliance p [Pa]\n";
	(*colnr)++;
	*file << "% " << *colnr << ". Impedance Z [kg/m]\n";
	(*colnr)++;
	*file << "% " << *colnr << ". Pressure at entrance pIn [Pa]\n";
	(*colnr)++;
	*file << "% " << *colnr << ". Through flow for adaptation qRemod [m/s]\n";
	(*colnr)++;
}


// Virtual implementation of method to write state to monitor file
void Compliance::writeMonitorState (ostream *file)
{
	// Write simulation state variables to monitor file
	*file << V      << "\t" << VDot << "\t";
	*file << A      << "\t" << p    << "\t";
	*file << Z      << "\t" << pIn  << "\t";
	*file << qRemod << "\t";
}


// Virtual implementation of method to write information to adaptation file
void Compliance::writeAdaptationInfo (ostream *file, int *colnr)
{
	// No adaptation information to write
}


// Virtual implementation of method to write state to adaptation file
void Compliance::writeAdaptationState (ostream *file)
{
	// No adaptation state to write
}