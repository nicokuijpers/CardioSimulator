#ifndef _TUBE_CLASS_
#define _TUBE_CLASS_

#include <iostream>
#include <string>
#include <cmath>
#include <list>
#include "circsettings.h"
#include "scanner.h"
#include "circelement.h"
#include "compliance.h"

/*---------------------------------------------------------------+
| Class: Tube                                                    |
| Representation of the entrance of a compliant blood vessel.    |
| Inherits from Compliance.                                      |
|                                                                |
| Nico Kuijpers and Theo Arts                                    |
| September 7, 2008                                              |
| Maastricht University                                          |
+---------------------------------------------------------------*/

/**
Class for compliant blood vessel. Inherits from Compliance.
*/
class Tube: public Compliance {

public:
    /// Constructor
    Tube (string name = CIRCELEMENTNAME);

    /// Destructor
    ~Tube();

    /// Method to update tube dynamics
    void updateTubeDynamics (double deltaT);

	/// Implement method to initialize adaptation variables
	void initAdaptation();

	/// Implement method to update adaptation variables
	void updateAdaptation();

	/// Method to adapt diameter
	void adaptDiameter(int nrAdaptUpdates);

	/// Method to adapt wall volume
	void adaptWallVolume(int nrAdaptUpdates);

    /// Override method to print state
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

	/// Implement method to write information to adaptation file
    void writeAdaptationInfo (ostream *file, int *colnr);

	/// Implement method to write state to adaptation file
	void writeAdaptationState (ostream *file);

	/// Method to set default parameters for aorta (LArt)
	void setParLArt();

	/// Method to set default parameters for pulmonary venes (LVen)
	void setParLVen();

	/// Method to set default parameters for pulmonary artery (RArt)
	void setParRArt();

	/// Method to set default parameters for systemic venes (RVen)
	void setParRVen();

private:
	// Specification parameters
	double k;          // Stiffness exponent of wall material
	double q0;         // Mean flow at rest
	double p0;         // Mean pressure at rest
	double Len;        // Effective length of vessel (compliance)
	double pMax;       // Maximum pressure
	double AWall;      // Cross-sectional area of wall
	double A0;         // Mean cross-section at rest

	// Specification parameters for adaptation
	double WallStressAdapt; // Maximum wall stress
	double vFlowMeanAdapt;  // Mean flow velocity
	double vImpactAdapt;    // Shock wave velocity due to body movement

	// Variables for adaptation
	double qRemodSum;          // Sum of qRemod
	double qPosRemodSum;       // Sum of max(0.0,qRemod)
	double qNegRemodSum;       // Sum of max(0.0,-qRemod)
	double areaSum;            // Sum of cross-sectional area
	double pressureSquareSum;  // Sum of square of pressure
	double pMaxMax;            // Maximum pMax
	double WallStressMax;      // Maximum wall stress

	// Model constants
	static const double rhob;  // Density of blood
};

#endif
