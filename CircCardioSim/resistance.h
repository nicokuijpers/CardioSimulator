#ifndef _RESISTANCE_CLASS_
#define _RESISTANCE_CLASS_

#include <iostream>
#include <string>
#include <cmath>
#include <list>
#include "circsettings.h"
#include "scanner.h"
#include "compliance.h"
#include "circelement.h"
#include "flowduct.h"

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

/**
Class for microcirculation. Inherits from FlowDuct.
*/
class Resistance: public FlowDuct {

public:
    /// Constructor
    Resistance (string name = CIRCELEMENTNAME);

    /// Destructor
    ~Resistance();

	/// Method to control blood pressure
	void controlBloodPressure (double p0, double q0);

	/// Method to set flow
	void setFlow (double flow);

	/// Method to update flow
	void updateFlow();

    /// Implement method to print state
    void print();

    /// Implement method to write specification to file
    void writeSpecification (ostream *file);

    /// Implement method to read specification from file
    void readSpecification (Scanner *scanner);

    /// Implement method to write state to file
    void writeState (ostream *file);

    /// Implement method to read state from file
    void readState (Scanner *scanner);

    /// Implement method to write information to monitor file
    void writeMonitorInfo (ostream *file, int *colnr);

	/// Implement method to write state to monitor file
	void writeMonitorState (ostream *file);

	/// Method to set default parameters for systemic peripheral resistance (LRp)
	void setParLRp (Compliance *proximal, Compliance *distal);

	/// Method to set default parameters for pulmonary peripheral resistance (RRp)
	void setParRRp (Compliance *proximal, Compliance *distal);

private:
	// Specification parameters
	double R; // Peripheral resistance
};

#endif
