#ifndef _COMPLIANCE_CLASS_
#define _COMPLIANCE_CLASS_

#include <iostream>
#include <string>
#include <cmath>
#include <list>
#include "circsettings.h"
#include "scanner.h"
#include "circelement.h"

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

/**
Abstract class for compliant chamber or blood vessel. 
Inherits from CircElement.
*/
class Compliance: public CircElement {

public:
    /// Constructor
    Compliance (string name = CIRCELEMENTNAME);

    /// Destructor
    ~Compliance();

	/// Method to get cross-section
	double getArea() const { return A; }

	/// Method to get volume of compliance
	double getVolume() const { return V; }

	/// Method to get pressure of compliance
	double getPressure() const { return p; }

	/// Method to get pressure at entrance
	double getPressureAtEntrance() const { return pIn; }

	/// Method to add pressure from pericardial sack
	void addPressure (double value);

	/// Method to add incoming flow from peripheral resistance
	void addIncomingFlowFromResistance (double flow);

	/// Method to subtract outgoing flow to peripheral resistance
	void subtractOutgoingFlowToResistance (double flow);

	/// Method to add incoming flow from valve
	void addIncomingFlowFromValve (double flow);

	/// Method to subtract outgoing flow to valve
	void subtractOutgoingFlowToValve (double flow);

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

    /// Virtual implementation of method to write information to adaptation file
    virtual void writeAdaptationInfo (ostream *file, int *colnr);

	/// Virtual implementation of method to write state to adaptation file
	virtual void writeAdaptationState (ostream *file);

protected:
    // Simulation state variables
	double V;       // Volume of compliance
	double VDot;    // d/dt Volume
	double A;       // Cross-section of compliance
	double p;       // Pressure of compliance
	double Z;       // Impedance
	double pIn;     // Pressure at entrance
	double qRemod;  // Through flow used for diameter adaptation
};

#endif
