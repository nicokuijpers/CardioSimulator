#ifndef _CIRCULATION_CLASS_
#define _CIRCULATION_CLASS_

#include <iostream>
#include <string>
#include <list>
#include "circsettings.h"
#include "circelement.h"
#include "compliance.h"
#include "chamber.h"
#include "tube.h"
#include "flowduct.h"
#include "valve.h"
#include "resistance.h"
#include "sack.h"
#include "fiber.h"
#include "tissue.h"

/*---------------------------------------------------------------+
| Class: Circulation                                             |
| Representation of heart and circulation to simulate beat to    |
| beat hemodynamics and mechanics.                               |
|                                                                |
| Nico Kuijpers and Theo Arts                                    |
| August 29, 2008                                                |
| Maastricht University                                          |
|                                                                |
| Evelien Hermeling	                                             |
| Include reference to fiber (CardioSimulator)                   |
| October 12, 2009			                                     |
| Maastricht University                                          |
|                                                                |
| Nico Kuijpers and Evelien Hermeling                            |
| Set reference to fiber for each cavity                         |
| December 28, 2009                                              |
| Maastricht University                                          |
|                                                                |
| Parameters adapt_wallvolume, adapt_wallarea, adapt_sarclength  |
| added to control adaptation during exercise                    |
| Nico Kuijpers, November 1, 2010                                |
|                                                                |
| Write ErrFlow in adaptation files.                             |
| Nico Kuijpers, November 9, 2010                                |
|                                                                |
| Set control parameters in method readSpecification()           |
| Nico Kuijpers, November 16, 2010                               |
|                                                                |
| Update work of all nodes in fibers each 0.1 ms                 |
| Nico Kuijpers, November 24, 2010                               |
+---------------------------------------------------------------*/
/**
Class to simulate heart and circulation
*/
class Fiber;

class Circulation {

public:
    /// Constructor: initialization only
    Circulation();

	/// Constructor: read circulation parameters from file, including tissue list
	Circulation (string filename, list<Tissue*> *tissueList = NULL);

    /// Destructor
    ~Circulation();

	/// Perform adaptation
	bool performAdaptation() const { return adaptrest || adaptexercise; }

	// At end diastole
	bool atEndDiastole() { return endDiastole; }

	// At end systole
	bool atEndSystole() { return endSystole; }

	/// Get current heart beat
	int getCurrentHeartbeat() const { return current_heartbeat; }

	/// Get actual cycle time (s)
	double getActualCycleTime() const { return tCycle; }

	/// Get base name for output files
	string getOutputfilename() const { return outputfilename; }

	/// Set simulation time
    void setSimulationTime (Time time);

	/// Set adaptation time step
	void setAdaptTimestep (Time time);

	/// Set monitor time step
	void setMonitorTimestep (Time time);

	/// Set start time for monitor files
    void setStartMonitorTime (Time time);
    
	/// Start simulation of new heart beat
	void startHeartbeat();

	/// Simulate one time step
	void simulate (Time timestep);

	/// Perform one adaptation step
	void adapt();

	/// Print circulation parameters on screen
	void print();

    /// Write circulation parameters to file
    void write (string filename);

    /// Read circulation parameters from file
    void read (string filename);

	/// Write specification to file
	void writeSpecification (string filename);

	/// Read specification from file
	void readSpecification (string filename);

	/// Write configuation to file
	void writeConfiguration (string filename);

	/// Read configuration from file
	void readConfiguration (string filename);

	/// Write circulation state to file
	void writeState (string filename);

	/// Read circulation state from file
	void readState (string filename);

	/// Open monitor files to write
	void openMonitorFiles (string filename);

	/// Update monitor files
	void updateMonitorFiles();

	/// Close monitor files
	void closeMonitorFiles();

	/// Open adaptation files to write
	void openAdaptationFiles (string filename);

	/// Update adaptation files
	void updateAdaptationFiles();

	/// Close adaptation files
	void closeAdaptationFiles();

	/// Method to create default circulation
	void create();

private:
    /// Default initialization
    void initialize();

	/// Private method to add chamber to circulation
	void addChamber (Chamber *chamber);

	/// Private method to add pericardial sack to circulation
	void addSack (Sack *sack);

	/// Private method to add tube to circulation
	void addTube (Tube *tube);

	/// Private method to add valve to circulation
	void addValve (Valve *valve);

	/// Private method to add resistance to circulation
	void addResistance (Resistance *resistance);

	// Simulation parameters
	Time   sim_time;            // Current simulation time
	int    current_heartbeat;   // Current heart beat

    // Adaptation and monitor time steps
	Time   adapt_timestep;      // Time step to update adaptation vars
    Time   mon_timestep;        // Time step to update monitor files
	Time   startmonitortime;    // Start monitor time

    // Flags 
    bool   loadspecfile;        // Load specification file when TRUE
    bool   loadconfigfile;      // Load configuration file when TRUE
	bool   loadstatefile;       // Load initial state file when TRUE
	bool   pressurecontrol;     // Control blood pressure when TRUE
	bool   adaptrest;           // Adaptation for rest when TRUE
	bool   adaptexercise;       // Adaptation for exercise when TRUE
	bool   adaptWV;             // Adaptation of wall volume when TRUE
	bool   adaptWA;             // Adaptation of wall area when TRUE
	bool   adaptSL;             // Adaptation of sarcomere length when TRUE

    // Input/output file names
    string  specfilename;       // Specification file name
    string  configfilename;     // Configuration file name
    string  statefilename;      // Initial state file name
    string  outputfilename;     // Base name for output files

    // List of pointers to monitor files
    list<ofstream *> *monfiles;

	// List of pointers to adaptation files
    list<ofstream *> *adaptfiles;

	// List of pointers to all circulation elements
    list<CircElement*> *circ_elements;

	// List of pointers to all compliances
	list<Compliance*> *compliances;

	// List of pointers to all flow ducts
	list<FlowDuct*> *flowducts;

	// List of pointers to all chambers
	list<Chamber*> *chambers;

	// List of pointers to all tubes
	list<Tube*> *tubes;

	// List of pointers to all valves
	list<Valve*> *valves;

	// List of pointers to all resistances
	list<Resistance*> *resistances;

	// Pointers to lists of fibers in CardioSimulator
	list<Fiber*> *fibers_LA;    // Left atrium
	list<Fiber*> *fibers_RA;    // Right atrium
	list<Fiber*> *fibers_LV;    // Left ventricle
	list<Fiber*> *fibers_SV;    // Septum of ventricles
	list<Fiber*> *fibers_RV;    // Right ventricle

	// Pointers to specific chambers
	Chamber *LeftAtrium;        // Left atrium
	Chamber *RightAtrium;       // Right atrium
	Chamber *LeftVentricle;     // Left ventricle
	Chamber *SeptumVentricle;   // Septum of ventricles
	Chamber *RightVentricle;    // Right ventricle

	// Pointer to pericardial sack
	Sack *Pericardium;          // Pericardium

	// Pointers to specific tubes
	Tube *LArt;                 // Aorta
	Tube *LVen;                 // Pulmonary venes
	Tube *RArt;                 // Pulmonary artery
	Tube *RVen;                 // Systemic venes

	// Pointers to specific valves
	Valve *ValveLVen;           // Inlet left atrium
	Valve *ValveLAv;            // Mitral valve
	Valve *ValveLArt;           // Aortic valve
	Valve *ValveRVen;           // Inlet right atrium
	Valve *ValveRAv;            // Tricuspid valve
	Valve *ValveRArt;           // Pulmonary valve
	Valve *ValveASD;            // Valve for ASD
	Valve *ValveVSD;            // Valve for VSD
	Valve *ValveDUCT;           // Valve for DUCT

	// Pointers to specific resistances
	Resistance *LRp;            // Systemic peripheral resistance
	Resistance *RRp;            // Pulmonary peripheral resistance

	// Circulation control parameters
	double q0;                  // Actual systemic flow
	double p0;                  // Actual systemic pressure
	double tCycle;              // Actual cycle time

	// Specification parameters
	double qSpec;               // Specific systemic flow
	double pSpec;               // Specific systemic pressure
	double tCycleSpec;          // Specific cycle time
	double pDropPulm;           // Pulmonary pressure drop
	double pResp;               // Pressure from respiration

	// Specification parameters for adaptation at rest
	double qRest;               // Systemic flow for adaptation
	double pRest;               // Systemic pressure for adaptation
	double tCycleRest;          // Cycle time for adaptation

	// Specification parameters for adaptation to exercise
	double qExc;                // Systemic flow for adaptation
	double pExc;                // Systemic pressure for adaptation
	double tCycleExc;           // Cycle time for adaptation

	// Variables for adaptation
	int    nrAdaptUpdates;      // Number of adaptation updates
	double RVenFlowPrev;        // Flow through inlet right atrium
	double RArtFlowPrev;        // Flow through pulmonary valve
	double LVenFlowPrev;        // Flow through inlet left atrium
	double LArtFlowPrev;        // Flow through aortic valve
	double MeanFlowPrev;        // Mean flow through valves
	double ErrFlow;             // Criterium for flow stationarity

	//variable for determining end-diastolic and end systolic time points
	bool endDiastole;			// If currently in end diastole
	bool endSystole;			// If currently in end systole
	double normp_minus_v_old;
	bool normp_minus_v_increasing;
	Time work_time;
};

#endif
