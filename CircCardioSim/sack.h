#ifndef _SACK_CLASS_
#define _SACK_CLASS_

#include <iostream>
#include <string>
#include <cmath>
#include <list>
#include "circsettings.h"
#include "scanner.h"
#include "patch.h"
#include "circelement.h"
#include "compliance.h"

/*---------------------------------------------------------------+
| Class: Sack                                                    |
| Representation of pericardial sack.                            |
| Inherits from Compliance.                                      |
|                                                                |
| Nico Kuijpers and Theo Arts                                    |
| September 20, 2008                                             |
| Maastricht University                                          |
+---------------------------------------------------------------*/

class Chamber; 

/**
Class for pericardial sack. Inherits from Compliance.
*/
class Sack: public Compliance {

public:
    /// Constructor
    Sack (string name = CIRCELEMENTNAME);

    /// Destructor
    ~Sack();

	/// Method to update mechanics for pericardial sack
    void updateSackMechanics (Chamber *LA, Chamber *RA,
		  			          Chamber *LV, Chamber *SV, Chamber *RV);

	/// Implement method to initialize adaptation variables
	void initAdaptation();

	/// Implement method to update adaptation variables
	void updateAdaptation();

	/// Method to perform adaptation
	void adapt();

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

	/// Implement method to write information to adaptation file
    void writeAdaptationInfo (ostream *file, int *colnr);

	/// Implement method to write state to adaptation file
	void writeAdaptationState (ostream *file);

	/// Method to set default parameters for pericardium
	void setParPericardium();

private:
	// Specification parameters
	double VrefSack;     // Reference volume of sack

    // Simulation state variables
	double pSack;        // Pressure of sack
	double VSack;        // Volume of sack

	// Variables for adaptation
	double pSackMax;     // Maximum pressure of sack

	// Adaptation error
	double errorSackVolume;

	// Model constants for pericardial sack
	static const double pAdaptSack;  // ????
	static const double kSack;       // Stiffness of pericardial sack
};

#endif
