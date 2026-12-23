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
#include "flowduct.h"

/*---------------------------------------------------------------+
| Class: FlowDuct                                                |
| Representation of a flow channel between compliances.          |
| Inherits from CircElement.                                     |
| Valve and Resistance inherit from FlowDuct.                    |
|                                                                |
| Nico Kuijpers and Theo Arts                                    |
| September 12, 2008                                             |
| Maastricht University                                          |
|                                                                |
| Sum of flow over heart beat added to determine stability       |
| criterion for adaptation.                                      |
| Nico Kuijpers                                                  |
| July 7, 2010                                                   |
| Maastricht University                                          |
+---------------------------------------------------------------*/


// Constructor
FlowDuct::FlowDuct (string name)
{
	// Set name of circulation element
	setElementName(name);

	// Initialize pointer to proximate compliance
	Prox = NULL;

    // Initialize pointer to distal compliance
	Dist = NULL;

    // Initialize simulation state variables
	q = 0.0;    // Flow

	// Initialize variables for adaptation
	flowSum = 0.0;  // Sum of flow
}


// Destructor
FlowDuct::~FlowDuct()
{
    // Nothing
}


// Method to set pointer to proximate compliance
void FlowDuct::setProxCompliance (Compliance *compliance)
{
	// Set pointer to proximate compliance
	Prox = compliance;
}


// Method to set pointer to distal compliance
void FlowDuct::setDistCompliance (Compliance *compliance)
{
	// Set pointer to distal compliance
	Dist = compliance;
}


// Virtual method to initialize adaptation variables
void FlowDuct::initAdaptation()
{
	// Initialize sum of flow
	flowSum = 0.0;
}


// Virtual method to update adaptation variables
void FlowDuct::updateAdaptation()
{
	// Update sum of flow
	flowSum += q;
}


// Virtual implementation of method to print state
void FlowDuct::print()
{
	// Print name of circulation element
	cout << getElementName() << " :\n";

	// Print name of proximate compliance
	cout << "    Proximate compliance : ";
	if (Prox != NULL)
	{
		cout << Prox->getElementName() << "\n";
	}
	else
	{
		cout << "not defined\n";
	}

	// Print name of distal compliance
	cout << "    Distal compliance    : ";
	if (Dist != NULL)
	{
		cout << Dist->getElementName() << "\n";
	}
	else
	{
		cout << "not defined\n";
	}
}


// Virtual implementation of method to write specification to file
void FlowDuct::writeSpecification (ostream *file)
{
	// No specification parameters to write
}


// Virtual implementation of method to read specification from file
void FlowDuct::readSpecification (Scanner *scanner)
{
	// No specification parameters to read
}


// Virtual implementation of method to write configuration to file
void FlowDuct::writeConfiguration (ostream *file)
{ 
	// Write name of proximate compliance to file
	*file << "    Prox : ";
	if (Prox != NULL)
	{
		*file << Prox->getElementName() << "\n";
	}
	else
	{
		*file << "NOTDEFINED\n";
	}

	// Write name of distal compliance to file
	*file << "    Dist : ";
	if (Dist != NULL)
	{
		*file << Dist->getElementName() << "\n";
	}
	else
	{
		*file << "NOTDEFINED\n";
	}
}


// Virtual implementation of method to read configuration from file
void FlowDuct::readConfiguration (Scanner *scanner,
								  list<Compliance*> *compliances)
{
	// Declarations
	string dummy;      // Dummy string
	string prox_name;  // Name of proximate compliance
	string dist_name;  // Name of distal compliance

	// Declaration of iterator
	list<Compliance*>::iterator co;

	// Read name of proximate compliance from file
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	prox_name = scanner->expectString();

	// Read name of distal compliance from file
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	dist_name = scanner->expectString();

	// Find pointers to proximate and distal compliance
	Prox = NULL;
	Dist = NULL;
	co = compliances->begin();
	while (co != compliances->end()) 
	{
		// Check name of compliance
		if ((*co)->getElementName() == prox_name)
		{
			// Proximate compliance found
			Prox = (*co);
		}

		// Check name of compliance
		if ((*co)->getElementName() == dist_name)
		{
			// Distal compliance found
			Dist = (*co);
		}
			
		// Next compliance
		co++;
	}

	// Consistency check on proximal compliance
	if (Prox == NULL)
	{
		// ERROR: Proximal compliance not found
		cerr << "ERROR: Proximal compliance ";
		cerr << prox_name << " does not exist\n";
		throw Error (ERR_READERR);
	}

	// Consistency check on distal compliance
	if (Dist == NULL)
	{
		// ERROR: Distal compliance not found
		cerr << "ERROR: Distal compliance ";
		cerr << dist_name << " does not exist\n";
		throw Error (ERR_READERR);
	}
}

// Virtual implementation of method to write state to file
void FlowDuct::writeState (ostream *file)
{
	// Write simulation state variables to file
	*file << "q     : " << q << " % Flow [m3/s]\n";
}


// Virtual implementation of method to read state from file
void FlowDuct::readState (Scanner *scanner)
{
	// Declarations
	string dummy;  // Dummy string

	// Read simulation state variable q
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	q = scanner->expectDouble();
}


// Virtual implementation of method to write information to monitor file
void FlowDuct::writeMonitorInfo (ostream *file, int *colnr)
{
	// Write information of simulation state variables to file
	*file << "% " << *colnr << ". Flow q [m3/s]\n";
	(*colnr)++;
}

// Virtual implementation of method to write state to monitor file
void FlowDuct::writeMonitorState (ostream *file)
{
	// Write state variables to monitor file
	*file << q << "\t";
}
