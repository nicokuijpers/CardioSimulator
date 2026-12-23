#ifndef _SARCOMERE_CLASS_
#define _SARCOMERE_CLASS_

#include <iostream>
#include <string>
#include <cmath>
#include <vector>
#include "circsettings.h"
#include "scanner.h"
#include "circelement.h"
#include "compliance.h"

/*---------------------------------------------------------------+
| Class: Sarcomere                                               |
| Representation of mechanics of myocardium.                     |
| Inherits from CircElement.                                     |
|                                                                |
| Nico Kuijpers and Theo Arts                                    |
| September 3, 2008                                              |
| Maastricht University                                          |
+---------------------------------------------------------------*/

/**
Class for mechanics of myocardium. 
Inherits from CircElement.
*/
class Sarcomere: public CircElement {

public:
    /// Constructor
    Sarcomere (string name = CIRCELEMENTNAME);

    /// Destructor
    ~Sarcomere();

	/// Method to obtain fiber stress
	double getFiberStress() const { return Sf; }

	/// Method to obtain fiber stiffness
	double getFiberStiffness() const { return DSfDEf; }

    /// Method to initialize fiber mechanics
    void initFiberMechanics (double tCycleAct);

    /// Method to update fiber mechanics
    void updateFiberMechanics (double fiber_strain, double deltaT);

	/// Method to initialize adaptation variables
	void initAdaptation();

	/// Method to update adaptation variables
	void updateAdaptation();

	/// Method to perform adaptation and compute adaptation factors
	void adapt(bool adaptSL, double EAmRef, int nrAdaptUpdates,
		       double *pFacStrain, double *pFacSfPasM,
		       double *pFacLsAct, double *pFacSfPasAct);

    /// Implement method to print state
    void print();

    /// Implement method to write specification to file
    void writeSpecification (ostream *file);

    /// Implement method to read specification from file
    void readSpecification (Scanner *scanner);

	/// Implement method to write configuration to file
	void writeConfiguration (ostream *file);

	/// Implementation method to read configuration from file
	void readConfiguration (Scanner *scanner,
	                        list<Compliance*> *compliances);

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

	/// Method to set default parameters for left atrium
	void setParLeftAtrium();

	/// Method to set default parameters for right atrium
	void setParRightAtrium();
		
	/// Method to set default parameters for left ventricle
	void setParLeftVentricle (bool adaptexercise);

	/// Method to set default parameters for septum of ventricle
	void setParSeptumVentricle (bool adaptexercise);

	/// Method to set default parameters for right ventricle
	void setParRightVentricle (bool adaptexercise);

private:
	// Specification parameters
	// DEBUG TO DO: Add some explanation
	// DEBUG TO DO: List of activation times to replace ActivationDelay
	double ActivationDelay;
	double LsRef;
	double Ls0Pas;
	double dLsPas;
	double SfPas;
	double Lsi0Act;          // Sarcomere length when active stress is zero
	double LenSeriesElement; // Reference length of series elastic element
	double SfAct;
	double vMax;
	double TimeAct;          // Time scale of contraction pulse
	double TR;
	double TD;
	double CRest;
	double Adapt_LsBe;       // For adaptation
    double Adapt_LsEe;       // For adaptation
	double Adapt_SfPasMax;   // For adaptation

    // Simulation state variables
	double tCycle;      // Actual cycle time (s)
	double ElapsedTime; // Time since beginning of heart beat (s)
	double Ef;          // Fiber strain
	double C;           // Contraction
	double CDot;        // d/dt Contraction
	double Lsi;         // Internal sarcomere length
	double LsiDot;      // d/dt Internal sarcomere length
	double Ls;          // Sarcomere length
	double SfPasT;      // Fiber passive stress
	double Sf;          // Fiber stress
	double DSfDEf;      // Fiber stiffness

	// Variables for adaptation
	double LsMax;        // Maximum sarcomere length
	double LsMin;        // Minimum sarcomere length
	double SfActSum;     // Sum of active stress
	double LsActSum;     // Sum of active stress-weighted sarc length
	double SfPasTMax;    // Maximum SfPasT
	int    vectorIndex;  // Index for adaptation vectors

	// Adaptation error
	double errorSfPas;   // Error for passive stress adaptation

	// Adaptation vectors
	vector<double> *LsiVector;    // Store Lsi
	vector<double> *SfActVector;  // Store active stress
	vector<double> *SfPasTVector; // Store passive stress
};

#endif
