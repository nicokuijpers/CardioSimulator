#include <iostream>
#include <string>
#include <cmath>
#include <list>
#include "defs.h"
#include "circsettings.h"
#include "error.h"
#include "tokens.h"
#include "scanner.h"
#include "compliance.h"
#include "circelement.h"
#include "resistance.h"

/*---------------------------------------------------------------+
| Class: Resistance                                              |
| Representation of microcirculation.                            |
| Connects an arterial to a venous tube.                         |
| Inherits from FlowDuct.                                        |
|                                                                |
| Nico Kuijpers and Theo Arts                                    |
| September 12, 2008                                             |
| Maastricht University                                          |
+---------------------------------------------------------------*/


// Constructor
Resistance::Resistance(string name)
	: FlowDuct(name)
{
	// Default initialization

	// Set name of circulation element
	setElementName(name);

	// Initialize specification parameters
	R = 1.0;      // Peripheral resistance
}


// Destructor
Resistance::~Resistance()
{
    // Nothing
}


// Method to control blood pressure
void Resistance::controlBloodPressure (double p0, double q0)
{
	// Set peripheral resistance
	R = (p0 - Dist->getPressure()) / q0;

	// Update flow
	q = (Prox->getPressure() - Dist->getPressure()) / R;

	// Update volume derivatives in proximal compliance
	Prox->subtractOutgoingFlowToResistance(q);
	
	// Update volume derivatives in distal compliance
	Dist->addIncomingFlowFromResistance(q0);
}


// Method to set flow
void Resistance::setFlow (double flow)
{
	// Set flow
	q = flow;

	// Update volume derivatives in proximate compliance
	Prox->subtractOutgoingFlowToResistance(q);
	
	// Update volume derivatives in distal compliance
	Dist->addIncomingFlowFromResistance(q);
}


// Method to update flow
void Resistance::updateFlow()
{
	// Update flow
	q = (Prox->getPressure() - Dist->getPressure()) / R;

	// Update volume derivatives in proximate compliance
	Prox->subtractOutgoingFlowToResistance(q);
	
	// Update volume derivatives in distal compliance
	Dist->addIncomingFlowFromResistance(q);
}



// Implement method to print state
void Resistance::print()
{
	// Print state of flow duct
	FlowDuct::print();

	// Print specification parameters
	cout << "R = " << R << "\n";
}


// Implement method to write specificatioin to file
void Resistance::writeSpecification (ostream *file)
{
	// Write specification of flow duct
	FlowDuct::writeSpecification(file);

	// Write specification parameters to file
	*file << "R     : " << R << "\t% Peripheral resistance [unit ??]\n";
}


// Implement method to read specification from file
void Resistance::readSpecification (Scanner *scanner)
{
	// Declarations
	string dummy; // Dummy string

	// Read specification of flow duct
	FlowDuct::readSpecification(scanner);

	// Read specification parameter R
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	R = scanner->expectDouble();
}


// Implement method to write state to file
void Resistance::writeState (ostream *file)
{
	// Write state of flow duct
	FlowDuct::writeState(file);

	// No simulation state variables for resistance
}


// Implement method to read state from file
void Resistance::readState (Scanner *scanner)
{
	// Read state of flow duct
	FlowDuct::readState(scanner);

	// No simulation state variables for resistance
}


// Implement method to write information to monitor file
void Resistance::writeMonitorInfo (ostream *file, int *colnr)
{
	// Write information of flow duct
	FlowDuct::writeMonitorInfo(file,colnr);

	// No simulation state variables for resistance
}


// Implement method to write state to monitor file
void Resistance::writeMonitorState (ostream *file)
{
	// Write state of flow duct
	FlowDuct::writeMonitorState(file);

	// No simulation state variables for resistance
}


// Method to set default parameters for systemic peripheral resistance (LRp)
void Resistance::setParLRp (Compliance *proximal, Compliance *distal)
{
	// Set pointer to proximal compliance
	Prox = proximal;

    // Set pointer to distal compliance
	Dist = distal;

	// Set specification parameters
	R = 1.3925e+008;     // Peripheral resistance

    // Set simulation state variables for flow duct
	q = 8.1608e-005;     // Flow
}


// Method to set default parameters for pulmonary peripheral resistance (RRp)
void Resistance::setParRRp (Compliance *proximal, Compliance *distal)
{
	// Set pointer to proximal compliance
	Prox = proximal;

    // Set pointer to distal compliance
	Dist = distal;

	// Set specification parameters
	R = 2.9412e+007;     // Peripheral resistance

    // Set simulation state variables for flow duct
	q = 6.1686e-005;     // Flow
}



 