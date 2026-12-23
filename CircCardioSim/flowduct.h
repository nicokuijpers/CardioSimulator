#ifndef _FLOWDUCT_CLASS_
#define _FLOWDUCT_CLASS_

#include <iostream>
#include <string>
#include <cmath>
#include <list>
#include "circsettings.h"
#include "scanner.h"
#include "compliance.h"
#include "circelement.h"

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

/**
Class for flow channel between compliances. Inherits from CircElement.
*/
class FlowDuct: public CircElement {

public:
    /// Constructor
    FlowDuct (string name = CIRCELEMENTNAME);

    /// Destructor
    ~FlowDuct();

	/// Method to get flow
	double getFlow() const { return q; }

	/// Method to get sum of flow
	double getFlowSum() const { return flowSum; }

	/// Method to set pointer to proximate compliance
	void setProxCompliance (Compliance *compliance);

	/// Method to set pointer to distal compliance
	void setDistCompliance (Compliance *compliance);

	/// Virtual method to initialize adaptation variables
	virtual void initAdaptation();

	/// Virtual method to update adaptation variables
	virtual void updateAdaptation();

    /// Virtual implementation of method to print state
    virtual void print();

	/// Virtual implementation of method to write specification to file
	virtual void writeSpecification (ostream *file);

	/// Virtual implementation of method to read specification from file
	virtual void readSpecification (Scanner *scanner);

	/// Virtual implementation of method to write configuration to file
	virtual void writeConfiguration (ostream *file);

	/// Virtual implementation of method to read configuration from file
	virtual void readConfiguration (Scanner *scanner,
	                                list<Compliance*> *compliances);

    /// Virtual implementation of method to write state to file
    virtual void writeState (ostream *file);

    /// Virtual implementation of method to read state from file
    virtual void readState (Scanner *scanner);

    /// Virtual implementation of method to write information to monitor file
    virtual void writeMonitorInfo (ostream *file, int *colnr);

	/// Virtual implementation of method to write state to monitor file
	virtual void writeMonitorState (ostream *file);

protected:
	// Configuration parameters
	Compliance *Prox;  // Pointer to proximate compliance
	Compliance *Dist;  // Pointer to distal compliance

    // Simulation state variables
	double q;          // Flow

	// Adaptation variables
	double flowSum;    // Sum of flow
};

#endif
