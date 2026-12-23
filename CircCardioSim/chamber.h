#ifndef _CHAMBER_CLASS_
#define _CHAMBER_CLASS_

#include <iostream>
#include <string>
#include <cmath>
#include <list>
#include "circsettings.h"
#include "scanner.h"
#include "circelement.h"
#include "compliance.h"

class Fiber;
class Patch;

/*---------------------------------------------------------------+
| Class: Chamber                                                 |
| Representation of muscular chamber.                            |
| Inherits from Compliance.                                      |
|                                                                |
| Nico Kuijpers and Theo Arts                                    |
| Septermber 7, 2008                                             |
| Maastricht University                                          |
|                                                                |
| Evelien Hermeling	                                             |
| Include reference to fiber (CardioSimulator)                   |
| October 12, 2009			                                     |
| Maastricht University                                          |
|                                                                |
| Method updateWork()                                            |
| Nico Kuijpers, November 24, 2010                               |
+---------------------------------------------------------------*/

/**
Class for muscular chamber. Inherits from Compliance.
*/
class Chamber: public Compliance {

public:
    /// Constructor
    Chamber (string name = CIRCELEMENTNAME, list<Fiber*> *fiberList = NULL);

    /// Destructor
    ~Chamber();

	/// Method to get wall volume
	double getWallVolume() const { return VWall; }

	/// Method to estimate mitral/tricuspid leak signal
	double estimateLeakSignal (double leak_par) const
	{ return (T/Am)*(leak_par * AmRef*AmRef / VWall); }

    /// Method to initialize cavity pressure and cross-section
    void initCavityMechanics (double tCycleAct);

    /// Method to update cavity pressure and cross-section
    void updateCavityMechanics (double deltaT);

	/// Method to update cavity hemodynamics for TriSeg computation
	void updateCavityHemodynamics();

	/// Method to update work for all nodes in fiber
	void updateWork();

	/// Implement method to initialize adaptation variables
	void initAdaptation();

	/// Implement method to update adaptation variables
	void updateAdaptation();

	/// Method to perform adaptation
	void adapt (bool adaptWV, bool adaptSL, bool adaptWA, int nrAdaptUpdates);

	/// Static method to update cavity pressures and cross-sections for ventricles
    static void updateVentricleMechanics (Chamber *LV, Chamber *SV, 
		                                  Chamber *RV, double deltaT);

	/// Static method to initialize adaption variables for sheets at junctions
    static void initAdaptJunction (Chamber *LV, Chamber *SV, Chamber *RV);

	/// Static method to update adaptation variables for sheets at junctions
    static void updateAdaptJunction (Chamber *LV, Chamber *SV, Chamber *RV);

	/// Static method to adapt sheets at junctions
    static void adaptJunction (Chamber *LV, Chamber *SV, Chamber *RV, 
		                       int nrAdaptUpdates);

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
	/// Method to update sheet mechanics
	void updateSheetMechanics (double deltaT);

	/// Method to compute Am, Cm and Xm from Vm and Ym
	void computeAmCmXm();

	/// Static method to estimate Tx and Ty using linear approximation
	static void estimateTxTy (double Vm, double Ym, double AmOld, double AmDead,
	                          double TOld, double DTDAm, double *Tx, double *Ty);

	// Specification parameters
	double AmRef;     // Reference area of wall laid as sheet
	double AmDead;    // Non-contractile area (Valve openings)
	double VWall;     // Wall volume
	int    nrPatches; // Number of patches

    // Simulation state variables
	double Vm;        // Volume enclosed by midwall
	double Xm;        // Central bulge distance of midwall surface
	double Ym;        // Radius of midwall at the junctional edge
	double Am;        // Area of wall laid as sheet
	double Cm;        // Curvature = 1/radius of midwall
	double T;         // Wall tension [N/m]
	double pTrans;    // Transmural pressure
	double DTDAm;     // dTension/dArea compliance (wall stiffness)
	double Y;         // State variable Y for TriSeg computation
	double YDot;      // d/dt Y for TriSeg computation
	double LRef;      // Mean over Y during former beat

	// Variables for TriSeg computation
	int    nrUpdates; // Number of state updates during current beat
	double YSum;      // Sum over Y during current beat

	// Variables for adaptation
	double EAmRef;    // Enlarge septum to anatomical size

	// Static variables for adaptation of sheets at junction
	static double kL1, kL2;       // Tension direction vector left ventricle
	static double kS1, kS2;       // Tension direction vector septum
	static double kR1, kR2;       // Tension direction vector right ventricle
	static double TensionSum;     // Sum of tensions at junction

	// List of pointers to patches
	// Patches form the sheet encapsulating the cavity
	list<Patch*> *patches;

	// List of pointers to fibers in Cardiostimulator
	list<Fiber*> *fibers;
};

#endif
