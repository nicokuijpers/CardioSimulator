#ifndef _PATCH_CLASS_
#define _PATCH_CLASS_

#include <iostream>
#include <string>
#include <cmath>
#include <list>
#include "circsettings.h"
#include "scanner.h"
#include "circelement.h"
#include "compliance.h"
#include "sarcomere.h"
#include "fiber.h"


/*---------------------------------------------------------------+
| Class: Patch                                                   |
| Representation of a patch of the sheet encapsulating a cavity. |
| Inherits from CircElement                                      |
|                                                                |
| Nico Kuijpers and Theo Arts                                    |
| September 3, 2008                                              |
| Maastricht University                                          |
|                                                                |                                                             
| Evelien Hermeling	                                             |
| Include reference to fiber (CardioSimulator)                   |
| October 12, 2009			                                     |
| Maastricht University                                          |
|                                                                |
| Adaptation factors saved to file                               |
| Nico Kuijpers                                                  |
| July 7, 2010                                                   |
| Maastricht University                                          |
|                                                                |
| Use delta stretch to update fiber mechanics                    |
| Nico Kuijpers, October 18, 2010                                |
|                                                                |
| Method updateWork()                                            |
| Nico Kuijpers, November 24, 2010                               |
+---------------------------------------------------------------*/

/**
Class for a patch of the sheet encapsulating a cavity. 
Inherits from CircElement.
*/
class Patch: public CircElement {

public:
    /// Constructor
	Patch (string name = CIRCELEMENTNAME, Fiber* patch_fiber = NULL);

    /// Destructor
    ~Patch();

	/// Method to obtain wall tension (N/m)
	double getWallTension() const { return T; }

	/// Method to obtain transmural pressure
	double getTransmuralPressure() const { return pTrans; }

	/// Method to obtain wall stiffness
	double getWallStiffness() const { return DTDAm; }

	/// Method to obtain wall volume
	double getWallVolume() const { return VWall; }

	/// Method to obtain reference patch area
	double getRefArea() const { return AmRef; }

    /// Method to initialize sheet mechanics
    void initSheetMechanics (double tCycleAct);

    /// Method to update sheet mechanics
    void updateSheetMechanics (double area, double curvature, double deltaT);

	/// Method to update work for all nodes in fiber
	void updateWork();

	/// Method to initialize adaptation variables
	void initAdaptation();

	/// Method to update adaptation variables
	void updateAdaptation();

	/// Method to perform adaptation
	void adapt (bool adaptWV, bool adaptSL, bool adaptWA, 
		        double EAmRef, int nrAdaptUpdates);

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
	double AmRef;  // Area of patch for reference sarcomere length
	double VWall;  // Wall volume of patch

    // Simulation state variables
	double Am;     // Current area of patch
	double Cm;     // Curvature = 1/radius
	double T;      // Wall tension (N/m)
	double pTrans; // Transmural pressure
	double DTDAm;  // Wall stiffness

	// Simulation state variables of fiber
	double Ef;     // Fiber strain (natural strain)
	double Sf;	   // Fiber stress (Cauchy stress)
	double DSfDEf; // Fiber stiffness

	// Variables for adaptation
	double areaSum;       // Sum of area of wall laid as sheet
	double curvatureSum;  // Sum of curvature
	double FacStrain;     // Ratio target strain / actual strain
	double FacSfPasM;     // Ratio target SfPas  / actual SfPas
	double FacLsAct;      // Ratio target LsAct  / actual LsAct
	double FacSfPasAct;   // Ratio target SfPas  / actual SfPas
	double FacVWall;      // Factor for wall volume adaptation
	double FacAm;         // Factor for wall area adaptation

	// Adaptation error
	double errorWallVolume;  // Error for wall volume adaptation
	double errorWallArea;    // Error for wall area adaptation

	// Pointer to sarcormere (CircAdapt)
	// Sarcomere describes mechanics of myocardium
	Sarcomere *sarcomere;

	// Pointer to fiber (CardioSim)
	// Fiber describes electrophysiology and mechanics of myocardium
	Fiber *fiber;
};

#endif

