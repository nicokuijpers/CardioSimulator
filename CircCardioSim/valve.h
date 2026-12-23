#ifndef _VALVE_CLASS_
#define _VALVE_CLASS_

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
| Class: Valve                                                   |
| Representation of a flow duct where cross-sectional area       |
| depends on flow and transvalvular pressure.                    |
| Inherits from FlowDuct.                                        |
|                                                                |
| Nico Kuijpers and Theo Arts                                    |
| September 12, 2008                                             |
| Maastricht University                                          |
+---------------------------------------------------------------*/

/**
Class for valve. Inherits from FlowDuct.
*/
class Valve: public FlowDuct {

public:
    /// Constructor
    Valve (string name = CIRCELEMENTNAME);

    /// Destructor
    ~Valve();

	/// Method to set leak of valve
	void setLeak (double leak);

	/// Method to set cross-section of open valve
	void setOpenArea (double area);

    /// Method to compute volume derivatives in neighboring chambers/tubes
    void computeVolumeDerivatives (double deltaT);

    /// Method to compute flow derivative from pressure drop
    void computeFlowDerivative();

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

	/// Method to set default parameters for inlet left atrium (ValveLVen)
	void setParValveLVen (Compliance *proximal, Compliance *distal);

	/// Method to set default parameters for mitral valve (ValveLAv)
	void setParValveLAv (Compliance *proximal, Compliance *distal);

	/// Method to set default parameters for aortic valve (ValveLArt)
	void setParValveLArt (Compliance *proximal, Compliance *distal);

	/// Method to set default parameters for inlet right atrium (ValveRVen)
	void setParValveRVen (Compliance *proximal, Compliance *distal);

	/// Method to set default parameters for tricuspid valve (ValveRAv)
	void setParValveRAv (Compliance *proximal, Compliance *distal);

	/// Method to set default parameters for pulmonary valve (ValveRArt)
	void setParValveRArt (Compliance *proximal, Compliance *distal);

	/// Method to set default parameters for valve for ASD (ValveASD)
	void setParValveASD (Compliance *proximal, Compliance *distal);

	/// Method to set default parameters for valve for VSD (ValveVSD)
	void setParValveVSD (Compliance *proximal, Compliance *distal);

	/// Method to set default parameters for valve for DUCT (ValveDUCT)
	void setParValveDUCT (Compliance *proximal, Compliance *distal);

private:
	// Specification parameters
	double Len;        // Length DEBUG: What is Len??

    // Simulation state variables
	double AOpen;      // Cross-section of open valve
	double ALeak;      // Cross-section of closed valve
	double qDot;       // d/dt Flow
	double L;          // Channel length with inertia

	// Model constants
	static const double rhob;     // Density of blood
	static const double pMargin;  // Threshold for valve closure
	static const double vMargin;  // Velocity threshold for valve opening
};

#endif
