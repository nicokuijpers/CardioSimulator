#ifndef _FIBER_CLASS_
#define _FIBER_CLASS_

#include <iostream>
#include <list>
#include "settings.h"
#include "scanner.h"
//#include "node.h"
#include "specification.h"

class Node;
/*---------------------------------------------------------------+
| Class: Fiber                                                   |
| Class for simulation of mechanical behaviour.                  |
| A fiber represents a number of nodes connected to one another, |
| generating the same force.                                     |
|                                                                |
| Nico Kuijpers, August 15, 2005                                 |
| Eindhoven University of Technology                             |
|                                                                |
| Update: method remodelElectrophysiology()                      |
| Nico Kuijpers, March 13, 2007                                  |
|                                                                |
| Method updateMechanics() adapted for TriSeg computation        |
| (CircAdapt). Zero timestep is possible.                        |
| Nico Kuijpers, January 7, 2009                                 |
|                                                                |                                                               |
| Implementation of adaptation for CircAdapt                     |
| Nico Kuijpers, July 9, 2010                                    |
|                                                                |
| Method to get estimate of fiber stiffness                      |
| Use delta stretch to update fiber mechanics                    |
| Nico Kuijpers, October 18, 2010                                |
|                                                                |
| Method updateWork()                                            |
| Nico Kuijpers, November 24, 2010                               |
|                                                                |
| New numerical scheme for segment mechanics                     |
| Nico Kuijpers, January 14, 2011                                |
+---------------------------------------------------------------*/

/**
Class for the simulation of mechanical behaviour.
A fiber represents a number of nodes connected to one another,
generating the same force.
*/
class Fiber {

public:
    /// Constructor
    Fiber();

    /// Destructor
    ~Fiber();

    /// Method to add node to fiber
    void addNode(Node *node);

    /// Method to initialize mechanical state for isotonic simulation
    void initIsotonicForce(double force);

    /// Method to initialize mechanical state for isometric simulation
    void initIsometricStretch(double stretch);

    /// Method to initialize mechanical state for isosarcometric simulation
    void initIsosarcometricLength(double sarclength);

    /// Method to update mechanical state of fiber
    void updateMechanics(double delta_stretch, Time timestep);

    /// Method to update conductivities of edges for stretch
    void updateConductivities();

    /// Method to reset contraction parameters for all nodes
    void resetContraction();

    /// Method to compute work for all nodes
    void computeWork();

	/// Method to update work for all nodes
    void updateWork();

    /// Method to remodel electrophysiology for all nodes
    void remodelElectrophysiology(double target_work, bool useactivework, 
		                          bool remodel_celltype);

    /// Method to get fiber length (cm)
    double getFiberLength() const { return fiber_length; }

    /// Method to get reference length (cm)
    double getReferenceLength() const { return fiber_ref_length; }

    /// Method to get fiber force (mN)
    double getForce() const { return fiber_force; }

	/// Method to get fiber stress (kPa)
    double getStress() const { return fiber_force; }

    /// Method to get fiber stretch
    double getStretch() const { return fiber_length/fiber_ref_length; }

	/// Method to get fiber strain
    double getStrain() const { return (fiber_length/fiber_ref_length) - 1.0; }

	/// Method to get fiber stiffness
	double getStiffness() const { return 1.0 / alpha_sum; }

    /// Method to get sum over alpha of all nodes
    double getAlphaSum() const { return alpha_sum; }

    /// Metod to get sum over beta of all nodes
    double getBetaSum() const { return beta_sum; }

    /// Method to get sum over error of all nodes
    double getErrorSum() const { return error_sum; }

    /// Method to get number of nodes in fiber
    int getNrNodes() const { return (int) nodes->size(); }

	/// Method to print state
    void print();

	/// Static method to set correction for isotonic force applied to node
    static void setIsotonicCorrectionNode (double correction);

    /// Static method to set flag to update position of nodes
    static void setUpdateNodePositionFlag();

    /// Static method to reset flag to update position of nodes
    static void resetUpdateNodePositionFlag();

	/// Method to write specification to file
    void writeSpecification (ostream *file);

    /// Method to read specification from file
    void readSpecification (Scanner *scanner);

	/// Method to initialize adaptation variables (CircAdapt)
	void initAdaptation();

	/// Method to update adaptation variables (CircAdapt)
	void updateAdaptation();

	/// Method to perform adaptation and compute adaptation factors (CircAdapt)
	void adapt(bool adaptSL, double EAmRef, int nrAdaptUpdates,
		       double *pFacStrain, double *pFacSfPasM,
		       double *pFacLsAct, double *pFacSfPasAct);

	/// Method to write information to adaptation file (CircAdapt)
    void writeAdaptationInfo (ostream *file, int *colnr);

	/// Method to write state to adaptation file (CircAdapt)
	void writeAdaptationState (ostream *file);

private:
    /// Method for default initialization
    void initialize();

	/// Method to set scaling factor for passive stress (CircAdapt)
	void setSfPas (double val);

    // Fiber length (cm)
    double fiber_length;

    // Fiber reference length (cm)
    double fiber_ref_length;

    // Fiber force (mN)
    double fiber_force;

    // Sum over alpha and beta of all nodes
    double alpha_sum;
    double beta_sum;

    // Sum over error of all nodes
    double error_sum;

    // List of pointers to nodes in fiber
    list<Node*> *nodes;

	// Correction parameter for isotonic force applied to node
    static double isotoniccorrectnode;

    // Flag to update position of nodes during simulation
    static bool updatenodeposition;

	// Specification parameters (CircAdapt)
	double SfPas;          // Scaling factor for passive stress
	double Adapt_LsBe;     // For adaptation
    double Adapt_LsEe;     // For adaptation
	double Adapt_SfPasMax; // For adaptation

	// Variables for adaptation (CircAdapt)
	double LsMax;        // Maximum sarcomere length
	double LsMin;        // Minimum sarcomere length
	double SfActSum;     // Sum of active stress
	double LsActSum;     // Sum of active stress-weighted sarc length
	double SfPasTMax;    // Maximum SfPasT
	int    vectorIndex;  // Index for adaptation vectors

	// Adaptation error (CircAdapt)
	double errorSfPas;   // Error for passive stress adaptation

	// Adaptation vectors (CircAdapt)
	vector<double> *LsiVector;    // Store Lsi
	vector<double> *SfActVector;  // Store active stress
	vector<double> *SfPasTVector; // Store passive stress
};

#endif
