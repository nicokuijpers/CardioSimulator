#ifndef _MEMBRANE_CLASS_
#define _MEMBRANE_CLASS_

#include <iostream>
#include <string>
#include "settings.h"
#include "scanner.h"
#include "lookuptablemanager.h"

/*---------------------------------------------------------------+
| Class: Membrane                                                |
| Abstract base class for simulation of membrane behavior.       |
|                                                                |
| Nico Kuijpers, January 26, 2001                                |
| Eindhoven University of Technology                             |
|                                                                |
| Updated for new inheritance tree                               |
| Nico Kuijpers, December 24, 2001                               |
|                                                                |
| Updated for stimulus and axial currents                        |
| Nico Kuijpers, August 18, 2008                                 |
+---------------------------------------------------------------*/

class LookupTableManager;

/**
Abstract base class for the simulation of membrane behaviour.
*/
class Membrane {

public:
    /// Constructor
    Membrane();

    /// Virtual destructor
    virtual ~Membrane();

	/// Method to check membrane type
	bool isMembraneType (MemType type) const { return type == memtype; }

    /// Method to get membrane type
    MemType getMembraneType() const { return memtype; }

    /// Method to check type of node
    bool isType (NodeType tp) const { return (type & tp) > 0; }

    /// Method to set type of node
    void setType (NodeType tp);

    /// Method to reset type of node
    void resetType (NodeType tp);

    /// Method to set stimulation time
    void setStimulation (Time stimulationtime);

    /// Method to get next stimulation time
    Time getStimTime() const { return nextstim; }

    /// Method to set next stimulation time and stimulation interval
    void setStimulation (Time stimulationtime, Time intervaltime);

    /// Method to get stimulation interval
    Time getStimInterval() const { return stiminterval; }

    /// Method to set length of refractory period
    void setRefracPeriod (Time refrac);

    /// Method to get length of refractory period
    Time getRefracPeriod() const { return refracperiod; }

    /// Method to change membrane state to refractory
    void setRefractory();

    /// Method to change membrane state to excitable
    void setExcitable();

    /// Method to check whether membrane is refractory
    bool isRefractory() const { return (polstate == REFRACTORY); }

    /// Method to check whether membrane is excitable
    bool isExcitable() const { return (polstate == EXCITABLE); }

    /// Method to check whether membrane is probably refractory in future
    bool isRefractory (Time time) const;

    /// Method to set membrane state
    void setState (MemState state);

    /// Method to get membrane state
    MemState getState() const { return polstate; }

    /// Virtual method to set last update time
    virtual void setLastUpdateTime (Time time);

    /// Method to get last update time
    Time getLastUpdateTime() const { return lastupdate; }

    /// Method to get simulation accuracy
    int getAccuracy() const { return accuracy; }

    /// Method to get membrane current
    double getMemCurrent() const { return memcurrent; }

    /// Method to compute membrane current
    double getMemCurrent (double mempot, Time time);

    /// Method to get intracellular calcium concentration (mM)
    double getCalciumConcentration() const { return calcium; }

    /// Method to set intracellular calcium concentration (mM)
    void setCalciumConcentration (double value);

	/// Virtual method to update axial current (pA/pF)
	virtual void updateAxialCurrent (double Iax, double deltaT);

    /// Virtual method to set stretch for stretch-act current
    virtual void setStretch (double value); 

    /// Virtual method to set sarcomere length for stretch-act current
    virtual void setSarcomereLength (double value);

    /// Virtual method to get remodeling factor
    virtual double getRemodeling() const { return DEFREMODELINGFACTOR; }

    /// Virtual method to set remodeling factor
    virtual void setRemodeling (double value);

    /// Virtual method to increase remodeling factor
    virtual void increaseRemodeling();

    /// Virtual method to decrease remodeling factor
    virtual void decreaseRemodeling();

	/// Virtual method to get cell type
    virtual double getCellType() const { return EPICELLTYPE; }

    /// Virtual method to set cell type
    virtual void setCellType (double value);

    /// Virtual method to increase cell type
    virtual void increaseCellType();

    /// Virtual method to decrease cell type
    virtual void decreaseCellType();

    /// Virtual method to set look-up table manager for action potential
    virtual void setLookupTableManager (LookupTableManager *ltm);

    /// Virtual method to update look-up table
    virtual void updateLookupTable (double mempotin, double mempot);

    /// Virtual method to copy state from other membrane
    virtual void copyState (Membrane *membrane);

    /// Virtual method to print state
    virtual void print();

    /// Virtual method to write membrane information to file
    virtual void writeInfo (ostream *file);

    /// Virtual method to write membrane state to file
    virtual void writeState (ostream *file);

    /// Virtual method to write entire membrane state to log file
    virtual void writeLogFile (ostream *file);

    /// Virtual method to read entire membrane state from log file
    virtual void readLogFile (Scanner *scanner);

    /// Static method to set electroporation flag
    static void setElectroporation();

    /// Static method to reset electroporation flag
    static void resetElectroporation();

	/// Static method to set time steps for look-up tables for gating vars
	static void setLutTimesteps (Time small, Time medium, Time large);

protected:
    /// Default initialization
    void initialize();

    /// Method to set membrane type
    void setMembraneType (MemType typenr);

    /// Method to set simulation accuracy
    void setAccuracy (int new_accuracy);

    /// Virtual method to update simulation accuracy
    virtual void updateAccuracy (double mempot, Time time);

    // Pointer to look-up table manager
    LookupTableManager *lutman;

	// Time steps for look-up tables for gating variables
	static Time small_mem_timestep;
	static Time medium_mem_timestep;
	static Time large_mem_timestep;

private:
    /// Virtual method to update membrane state and ion currents
    // Updated membrane current will be returned 
    // Input : membrane potential in mV
	// Input : stimulus current in pA/pF or microA/cm2
    // Input : simulation time step in microseconds
    // Output: membrane current in pA/pF or microA/cm2 (microseconds)
    virtual double updateIonCurrents (double Vmem, double Istim, Time timestep);

    // Membrane behaviour type
    MemType memtype;

    // Membrane current in pA/pF per microsecond
    // For membrane capacitance of 1 microF/cm2: microA/cm2 per microsecond
    double memcurrent;

    // Polarization state:
    // Excitable, Refractory, Active or Inactive
    MemState polstate;

    // Time when membrane behaviour was last updated
    Time lastupdate;

    // Type of node:
    // Default node, stimulation node, dead node, refractory node
    // monitor node, sinus node or accurate node
    NodeType type;

    // Time for next stimulation 
    // Only defined for stimulation nodes and sinus nodes
    Time nextstim;

    // Stimulation interval time
    // Only defined for stimulation nodes and sinus nodes
    Time stiminterval;  

    // Refractory period:
    // Period during which a membrane cannot be (re-)stimulated
    // Refractory nodes are in their refractory period from the start of the
    // simulation.
    Time refracperiod;

    // Start of refractory period
    Time refracperiod_start;

    // Simulation accuracy required for membrane behaviour
    int accuracy;

    // Intracellular calcium concentration (mM)
    double calcium;

    // Parameters for electroporation (defibrillation)
    static bool electroporation;  // Simulate electroporation when TRUE
    double      Gdefib;           // Conductivity due to electroporation
};

#endif
