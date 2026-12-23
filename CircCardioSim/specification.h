#ifndef _SPECIFICATION_CLASS_
#define _SPECIFICATION_CLASS_

#include <iostream>
#include <string>
#include <vector>
#include "tissuetype.h"
#include "random.h"
#include "scanner.h"
#include "membrane.h"
#include "mechanics.h"
#include "edge.h"

/*----------------------------------------------------------------+
| Class: Specification                                            |
| Class to store specification parameters                         |
|                                                                 |
| Nico Kuijpers, August 7, 2003                                   |
| Eindhoven University of Technology                              |
|                                                                 |
| Update: method remodelActiveWork()   added                      |
| Update: method remodelTotalWork()    added                      |
| Update: method remodelTargetWork()   added                      |
| Update: method getTargetActiveWork() added                      |
| Update: method getTargetTotalWork()  added                      |
| Nico Kuijpers, March 13, 2007                                   |
|                                                                 |
| Parameter for maximum I_Na conductance (Courtemanche 1998)      |
| Nico Kuijpers, May 10, 2007                                     |
|                                                                 |
| Stimulation time and stimulation intervals for A, B and C       |
| Nico Kuijpers, May 10, 2007                                     |
|                                                                 |
| Parameter for maximum I_sac conductance                         |
| Nico Kuijpers, May 11, 2007                                     |
|                                                                 |
| Parameter for I_CaL activation                                  |
| Nico Kuijpers, May 11, 2007                                     |
|                                                                 |
| Parameters for maximum I_to and I_Ca,L conductance              |
| Nico Kuijpers, June 25, 2007                                    |
|                                                                 |
| Parameters for CircAdapt							              |
| Evelien Hermeling, Sept 24, 2009                                |
|                                                                 |
| Parameter CircAdapt filename removed                            |
| Nico Kuijpers, December 31, 2009                                |
|                                                                 |
| Parameter for heart failure                                     |
| Nico Kuijpers, January 3, 2010                                  |
|                                                                 |
| Parameters for mechanical behaviour (tissue type)               |
| Nico Kuijpers, January 17, 2010                                 |
|                                                                 |
| Parameters for remodeling factor                                |
| Nico Kuijpers, March 26, 2010                                   |
|                                                                 |
| Parameter for maximum I_k1 conductance                          |
| Nico Kuijpers, April 23, 2010  								  |
|                                                                 |
| Parameters for Rice Model 4 and 5 (tissue type)                 |
| Nico Kuijpers, June 19, 2010                                    |
|                                                                 |
| Parameter remodel_celltype to choose between changing cell type |
| and remodeling factor for electrophysiological remodeling       |
| Nico Kuijpers, November 1, 2010                                 |
+----------------------------------------------------------------*/

class Membrane;

class BrickNode;

/**
Class to store specification parameters.
*/
class Specification {

public:
    /// Constructor: initialization only
    Specification();

    /// Constructor: read specification parameters from file
    Specification(string filename);

    /// Destructor
    ~Specification();

    /// Get specified tissue length
    double getTissueLength() const { return tissue_length; }

    /// Get specified tissue width
    double getTissueWidth() const { return tissue_width; }

    /// Get specified tissue height
    double getTissueHeight() const { return tissue_height; }

    /// Get tissue thickness
    double getTissueThickness() const { return tissue_thickness; }

    /// Get tissue stiffness
    double getTissueStiffness() const { return tissue_stiffness; }

    /// Use look-up tables to simulate membrane behaviour ?
    bool useLookupTables() const { return uselookuptables; }

    /// Create cylinder tissue ?
    bool createCylinderTissue() const { return create_cylinder; }

    /// Get stimulation time for stimulation nodes A
    Time getStimTimeA() const { return stimulation_time_A; }

    /// Get stimulation interval for stimulation nodes A
    Time getStimIntervalA() const { return stimulation_interval_A; }

    /// Get stimulation time for stimulation nodes B
    Time getStimTimeB() const { return stimulation_time_B; }

    /// Get stimulation interval for stimulation nodes B
    Time getStimIntervalB() const { return stimulation_interval_B; }

    /// Get stimulation time for stimulation nodes C
    Time getStimTimeC() const { return stimulation_time_C; }

    /// Get stimulation interval for stimulation nodes C
    Time getStimIntervalC() const { return stimulation_interval_C; }

    /// Check whether defibrillation shock is defined
    bool defibDefined() const { return defib_defined; }

    /// Get defibrillation start time
    Time getDefibStarttime() const { return defib_starttime; }

    /// Get defibrillation end time
    Time getDefibEndtime() const { return defib_endtime; }

    /// Get anodal potential (mV)
    double getAnodalPotential() const { return anodal_potential; }

    /// Get cathodal potential (mV)
    double getCathodalPotential() const { return cathodal_potential; }

    /// Get interval time for simulation of fibrosis (microsecs)
    Time getFibrosisInterval() const { return intervaltime_fibrosis; }

    /// Get end time for simulation of fibrosis (microsecs)
    Time getFibrosisEndtime() const { return endtime_fibrosis; }
    
    /// Get interval time for remodeling of longitudinal gap junctions (micros)
    Time getLongGapInterval() const { return intervaltime_longgap; }

    /// Get end time for remodeling of longitudinal gap junctions (microsecs)
    Time getLongGapEndtime() const { return endtime_longgap; }
    
    /// Get interval time for remodeling of transverse gap junctions (micros)
    Time getTransGapInterval() const { return intervaltime_transgap; }

    /// Get end time for remodeling of transverse gap junctions (microsecs)
    Time getTransGapEndtime() const { return endtime_transgap; }

    /// Remodel transverse edge to simulate fibrosis
    void remodelFibrosis (Time time, Edge *edge);
    
    /// Remodel longitudinal edge to simulate gap junction remodeling
    void remodelLongGapJunction (Time time, Edge *edge);
    
    /// Remodel transverse edge to simulate gap junction remodeling
    void remodelTransGapJunction (Time time, Edge *edge);
    
    /// Get pointer to current tissue type
    TissueType *getCurrentTissueType() const { return tt; }

    /// Get number of tissue types
    int getNrTissueTypes() const { return nr_tissuetypes; }

    /// Add tissue type
    void addTissueType (TissueType *tissuetype);

    /// Set tissue type
    void setTissueType (int nr);

    /// Get number of different types of membrane behaviour
    int getNrMembraneTypes() const { return nr_membranetypes; }

    /// Get type of membrane behaviour
    MemType getMembraneType() const { return membrane_index; }

    /// Set type of membrane behaviour
    void setMembraneType (MemType nr);

    /// Get brickwall start parameter for the creation of brickwall tissue
    int getBrickwallStart() const { return brickwall_start; }

    /// Create new brick node that fits in (x,y,z)-position
    BrickNode *createBrickNode (double xpos, double ypos, double zpos);

    /// Create new membrane behaviour object depending on x-position
    Membrane *createMembraneBehaviour (double xpos);

    /// Create new membrane behaviour object
    Membrane *createMembraneBehaviour();

    /// Create new mechanical behaviour object
    Mechanics *createMechanicalBehaviour();

    /** 
       Determine dimensions and conductivities for new node
       depending on tissue type
    */
    void newNode();

    /** 
       Determine dimensions and conductivities for new node
       depending on tissue type and (x,y,z)-position
    */
    void newNode(double xpos, double ypos, double zpos);

    /** 
       Determine dimensions and conductivities for new compound node
       depending on tissue type
    */
    void newCompoundNode (int step_length, int step_width, int step_height);

    /// Get node length in cm
    double getNodeLength() const { return node_length; }

    /// Get node width in cm
    double getNodeWidth() const { return node_width; }

    /// Get node height in cm
    double getNodeHeight() const { return node_height; }

    /// Get membrane surface for node in cm2
    double getMembraneSurface() const
    { return (node_volume * tt->getMembraneRatio()); }

    /// Get membrane surface for node in cm2 for given node area
    double getMembraneSurface (double area) const
    { return (area * node_height * tt->getMembraneRatio()); }

    /// Get membrane capacitance (unit microF/cm2)
    double getMembraneCapacitance() const 
    { return tt->getMembraneCapacitance(); }

    /// Get membrane surface to volume ratio (unit 1/cm)
    double getMembraneRatio() const { return tt->getMembraneRatio(); }

    /// Get ratio gap junctional resistance / internal resistance (no unit)
    double getGapJunctionRatio() const { return tt->getGapJunctionRatio(); }

    /// Get rest value membrane potential for node in mV
    double getMemPotRest() const { return tt->getMemPotRest(); }

    /// Get rest value internal potential for node in mV
    double getIntPotRest() const { return tt->getIntPotRest(); }

    /// Get rest value external potential for node in mV
    double getExtPotRest() const { return tt->getExtPotRest(); }

    /// Get refractory period for node
    Time getRefracPeriod() const { return tt->getRefracPeriod(); }

    /// Get maximum simulation time step for node in milliseconds
    double getDeltaTmax() const { return deltaTmax; }

    /// Get longitidunal internal conductivity for given area and distance
    double getLongIntConduct (double area, double distance) const 
    { return (tt->getLongIntConduct() * (area / distance)); }

    /// Get transverse internal conductivity for given area and distance
    double getTransIntConduct (double area, double distance) const 
    { return (tt->getTransIntConduct() * (area / distance)); }

    /// Get transmural internal conductivity for given area and distance
    double getTransmurIntConduct (double area, double distance) const 
    { return (tt->getTransmurIntConduct() * (area / distance)); }

    /// Get longitidunal external conductivity for given area and distance
    double getLongExtConduct (double area, double distance) const 
    { return (tt->getLongExtConduct() * (area / distance)); }

    /// Get transverse external conductivity for given area and distance
    double getTransExtConduct (double area, double distance) const 
    { return (tt->getTransExtConduct() * (area / distance)); }

    /// Get transmural external conductivity for given area and distance
    double getTransmurExtConduct (double area, double distance) const 
    { return (tt->getTransmurExtConduct() * (area / distance)); }

    /// Simulation of electrophysiological remodeling ?
    bool remodelElectrophysiology() const { return remodel_electro; }

	/// Change cell type for electrophysiological remodeling ?
	bool remodelCellType() const { return remodel_celltype; }

    /// Use active work for electrophysiological remodeling ?
    bool remodelActiveWork() const { return remodel_activework; }

    /// Use total work for electrophysiological remodeling ?
    bool remodelTotalWork() const { return !remodel_activework; }

    /// Use specified target for electrophysiological remodeling ?
    bool remodelTargetWork() const { return remodel_targetwork; }

    /// Get target active work for electrophysiological remodeling
    double getTargetActiveWork() const { return target_activework; }

    /// Get target total work for electrophysiological remodeling
    double getTargetTotalWork() const { return target_totalwork; }

    /// Simulation of mechanical behavior ?
    bool simulateMechanics() const 
    { return mechanical_behavior != NOMECHANICS; }

    /// Isotonic simulation ?
    bool isotonicSimulation() const 
    { return mechanical_behavior == ISOTONIC; }

    /// Isometric simulation ?
    bool isometricSimulation() const 
    { return mechanical_behavior == ISOMETRIC; }

    /// Isosarcometric simulation ?
    bool isosarcometricSimulation() const 
    { return mechanical_behavior == ISOSARCOMETRIC; }

    /// Simulation of cardiac cycle?
    bool cardiacCycleSimulation() const 
    { return mechanical_behavior == CARDIACCYCLE; }

	 /// Simulation of circAdapt?
    bool circAdaptSimulation() const 
    { return mechanical_behavior == CIRCADAPT; }

	 /// Adjust conductivity
    bool adjustConduct() const { return adjust_conductivity; }
	
    /// Get force applied to tissue for isotonic simulation (mN)
    double getIsotonicForce(Time time) const 
         { return min(0.000005*time,1.0) * isotonic_force; }

    /// Get stretch applied to tissue for isometric simulation
    double getIsometricStretch(Time time) const 
         { return 1.0 + min(0.000005*time,1.0) * (isometric_stretch - 1.0); }

    /// Get sarcomere length for isosarcometric simulation (mu)
    double getIsosarcometricLength() const 
           { return isosarcometric_length; }

    /// Get resting force for cardiac cycle simulation (mN)
    double getRestingForce() const { return resting_force; }

    /// Get preload force for cardiac cycle simulation (mN)
    double getPreloadForce() const { return preload_force; }

    /// Get afterload force for cardiac cycle simulation (mN)
    double getAfterloadForce() const { return afterload_force; }

    /// Get time based resting force for cardiac cycle simulation (mN)
    double getRestingForce(Time time) const
         { return min(0.0000025*time,1.0) * resting_force; }

    /// Get time based preload force for cardiac cycle simulation (mN)
    double getPreloadForce(Time time) const
         { return resting_force + 
                  min(0.00000333*time,1.0) * (preload_force - resting_force); }

    /// Get time based afterload force for cardiac cycle simulation (mN)
    double getAfterloadForce(Time time) const
         { return max(afterload_force * (-3e-10*time*time + 3e-05*time + 1),
                      resting_force); }

    /// Print contents on screen
    void print();

    /// Write contents to file
    void write (string filename);

    /// Read contents from file
    void read (string filename);

private:
    /// Default initialization
    void initialize();

    /// Private method to update specification parameters
    void updateSpecification();

    /// Private method to update pacemaker factor
    void updatePacemakerFactor();

    /// Private method to update tissue thickness
    void updateTissueThickness();

    /// Private method to update tissue stiffness
    void updateTissueStiffness();

    // Tissue dimensions
    double  tissue_length; // Specified tissue length in cm
    double  tissue_width;  // Specified tissue width in cm
    double  tissue_height; // Specified tissue height in cm

    // Use look-up tables to simulate membrane behaviour ?
    bool uselookuptables;  // Use look-up tables when TRUE

    // Create cylinder tissue ?
    bool create_cylinder;  // Create cylinder tissue when TRUE

    // Node position in tissue
    double node_xpos;      // x-position of center of node (cm)
    double node_ypos;      // y-position of center of node (cm)
    double node_zpos;      // z-position of center of node (cm)

    // Node dimensions
    double  node_length;   // Length for node in cm
    double  node_width;    // Width for node in cm
    double  node_height;   // Height for node in cm
    double  node_volume;   // Volume for node in cm3

    // Maximum simulation time step for node in milliseconds
    double deltaTmax;

    // Brickwall start parameter for the creation of brickwall tissue
    int brickwall_start;

    // Pacemaker factor for Human Atrial AP Model with pacemaker current
    // and Human Atrial AP Model with stretch-activated current
    double pacemaker_factor;

    // Tissue thickness
    double tissue_thickness;

    // Tissue stiffness
    double tissue_stiffness;
    
    // Parameters to initialize stimulation nodes
    Time stimulation_time_A;        // Stimulation time A
    Time stimulation_interval_A;    // Stimulation interval A
    Time stimulation_time_B;        // Stimulation time B
    Time stimulation_interval_B;    // Stimulation interval B
    Time stimulation_time_C;        // Stimulation time C
    Time stimulation_interval_C;    // Stimulation interval C

    // Parameters for defibrillation shock
    bool   defib_defined;      // Indicates whether defibrillation is defined
    Time   defib_starttime;    // Start of defibrillation shock
    Time   defib_endtime;      // End of defibrillation shock
    double anodal_potential;   // Anodal potential during defibrillation (mV)
    double cathodal_potential; // Cathodal potential during defibrillation (mV)

    // Parameters for the distribution of the  pacemaker factor
    double min_pacemaker_factor;   // Minimum pacemaker factor
    double max_pacemaker_factor;   // Maximum pacemaker factor
    double aver_pacemaker_factor;  // Average pacemaker factor
    double var_pacemaker_factor;   // Variance in pacemaker factor
    double xpos_start_increase_pm; // Start x-position to increase pm factor
    double xpos_end_increase_pm;   // End x-position to increase pm factor

    // Parameters to control thickness of tissue
    double min_tissue_thickness;  // Minimum tissue thickness
    double max_tissue_thickness;  // Maximum tissue thickness

    // Parameters to control stiffness of tissue
    double min_tissue_stiffness;  // Minimum tissue stiffness
    double max_tissue_stiffness;  // Maximum tissue stiffness

	// Parameters for the distribution of cell type
	bool   homogeneous_cell_type; // Flag for homogeneous cell type
	double cell_type;             // Homogeneous cell type
	double end_endo_cells;		  // end of "100%" endo cells
	double start_midwall_cells;   // start of "100%" midwall cells
	double end_midwall_cells;     // end of "100%" midwall cells
	double start_epi_cells;       // start of "100%" epi cells

    // Parameters for edge remodeling to simulate fibrosis
    double initial_fibrosis_factor; // Initial fibrosis factor
    double final_fibrosis_factor;   // Final fibrosis factor
    double current_fibrosis_factor; // Current fibrosis factor
    double fibrosis_factor;         // Fibrosis factor for unaffected edges
    Time   intervaltime_fibrosis;   // Interval time for fibrosis
    Time   endtime_fibrosis;        // Time when remodeling fibrosis stops
    Time   lastupdatetime_fibrosis; // Last update time of current fib factor

    // Parameters for remodeling longitudinal gap junctions
    double max_longgap_factor;   // Maximum factor to decrease conductivity
    double min_longgap_factor;   // Minimum factor to decrease conductivity
    double aver_longgap_factor;  // Average factor to decrease conductivity
    double var_longgap_factor;   // Variance in factor to decr conductivity
    Time   intervaltime_longgap; // Interval time remodeling long gap (ms)
    Time   endtime_longgap;      // Time when remodeling long gap stops (ms)

    // Parameters for remodeling transverse gap junctions
    double max_transgap_factor;   // Maximum factor to decrease conductivity
    double min_transgap_factor;   // Minimum factor to decrease conductivity
    double aver_transgap_factor;  // Average factor to decrease conductivity
    double var_transgap_factor;   // Variance in factor to decr conductivity
    Time   intervaltime_transgap; // Interval time remodeling trans gap (ms)
    Time   endtime_transgap;      // Time when remodeling trans gap stops (ms)

    // Parameters for electrophysiological remodeling
	bool   adjust_conductivity;   // Initialize adjust conductivity to stretch
    bool   remodel_electro;       // Flag for electrophysiological remodeling
	bool   remodel_celltype;      // Change cell type for remodeling
    bool   remodel_activework;    // Use active work for remodeling
    bool   remodel_targetwork;    // Use specified target for remodeling
    double target_activework;     // Specified target for active work
    double target_totalwork;      // Specified target for total work

    // Mechanical behavior: isotonic, isometric or none
    int mechanical_behavior;

    // Force applied to tissue for isotonic simulation (mN)
    double isotonic_force;

    // Stretch applied to tissue for isometric simulation
    double isometric_stretch;

    // Sarcomere length for isosarcometric simulation (mu)
    double isosarcometric_length;

    // Resting force for cardiac cycle simulation (mN)
    double resting_force;

    // Preload force for cardiac cycle simulation (mN)
    double preload_force;

    // Afterload force for cardiac cycle simulation (mN)
    double afterload_force;

    // Relative permeabilities for stretch-activated current I_sac
    double perm_sac_Na;  // Relative permeability to Na+
    double perm_sac_K;   // Relative permeability to K+
    double perm_sac_Ca;  // Relative permeability to Ca2+

    // Maximum conductance for stretch-activated current I_sac
    double max_Isac_conductance;

    // Maximum conductance for I_Na (Courtemanche 1998)
    double max_INa_conductance;

    // Maximum conductance for I_to (Courtemanche 1998)
    double max_Ito_conductance;

    // Maximum conductance for I_Ca,L (Courtemanche 1998)
    double max_ICaL_conductance;

	// Maximum conductance for I_K1 (Courtemanche 1998)
    double max_IKone_conductance;

    // Parameter for I_CaL activation (Kuijpers 2007)
    double I_CaL_activation;

	// Parameter for heart failure
	double heart_failure_factor;

    // Seeds to initialize random number generators
    int seed_nodedim;    // Distribution of node dimensions
    int seed_pacemaker;  // Distribution of pacemake current
    int seed_fibrosis;   // Edge remodeling to simulate fibrosis
    int seed_longgap;    // Remodeling of longitudinal gap junctions
    int seed_transgap;   // Remodeling of transverse gap junctions

    // Pointers to random number generators
    Random *random_nodedim;    // Distribution of node dimensions
    Random *random_pacemaker;  // Distribution of pacemake current
    Random *random_fibrosis;   // Edge remodeling to simulate fibrosis
    Random *random_longgap;    // Remodeling of longitudinal gap junctions
    Random *random_transgap;   // Remodeling of transverse gap junctions

    // Number of tissue types
    int  nr_tissuetypes;

    // Pointer to current tissue type
    TissueType *tt;

    // Vector of pointers to tissue types
    vector<TissueType *> *tissuetypes;

    // Number of different types of membrane behaviour
    int nr_membranetypes;

    // Index to current type of membrane behaviour
    MemType membrane_index;

    // Vector of membrane indices for each tissue type
    vector<int> *membraneindices;
};

#endif
