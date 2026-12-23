#ifndef _CONTROL_CLASS_
#define _CONTROL_CLASS_

#include <iostream>
#include <string>
#include "settings.h"

/*---------------------------------------------------------------+
| Class: Control                                                 |
| Class to store simulation control parameters.                  |
|                                                                |
| Nico Kuijpers, November 10, 2000                               |
| Eindhoven University of Technology                             |
|                                                                |
| Parameter maxdiffvmem added                                    |
| Nico Kuijpers, May 10, 2007                                    |
|                                                                |
| Parameter startmonitortime added                               |
| Parameter acttimestep added                                    |
| Nico Kuijpers, August 15, 2008                                 |
|                                                                |
| Adapted for multiple tissues in one simulation                 |
| Nico Kuijpers, December 29, 2009                               |
|                                                                |
| Adapted for simulation of circulation (CircAdapt)              |
| Nico Kuijpers, December 31, 2009                               |
|                                                                |
| File name for Rice Model parameters                            |
| Nico Kuijpers, June 19, 2010                                   |
+---------------------------------------------------------------*/
/**
Class to store simulation control parameters.
*/
class Control {

public:
    /// Constructor: initialization only
    Control();

    /// Constructor: read simulation control parameters from file
    Control (string filename);

    /// Destructor
    ~Control();

    /// Get time when simulation starts
    Time getStarttime() const { return start_time; }

    /// Get total simulation time
    Time getTotaltime() const { return total_time; }

    /// Get small simulation time step
    Time getSmalltimestep() const { return small_timestep; }

    /// Get medium simulation time step
    Time getMediumtimestep() const { return medium_timestep; }

    /// Get large simulation time step
    Time getLargetimestep() const { return large_timestep; }

    /// Get small simulation time step for membrane behaviour
    Time getSmallMembranetimestep() const { return small_mem_timestep; }

    /// Get medium simulation time step for membrane behaviour
    Time getMediumMembranetimestep() const { return medium_mem_timestep; }

    /// Get large simulation time step for membrane behaviour
    Time getLargeMembranetimestep() const { return large_mem_timestep; }

    /// Get simulation time step for mechanical behaviour
    Time getMechanicstimestep() const { return mechanics_timestep; }

    /// Get display update time
    Time getDisplaytimestep() const { return display_timestep; }

    /// Get time between two simulation files
    Time getSavetimestep() const { return save_timestep; }

    /// Get time between two activation files
    Time getActtimestep() const { return act_timestep; }

    /// Get time between two log files
    Time getLogtimestep() const { return log_timestep; }

	/// Get start time for monitor files
	Time getStartMonitortime() const { return start_monitor_time; }

    /// Get maximum number of extra iterations to update potentials
    int getMaxNrIter() const { return maxnriter; }

    /// Get medium number of extra iterations to update potentials
    int getMedNrIter() const { return mednriter; }

    /// Get minimum number of extra iterations to update potentials
    int getMinNrIter() const { return minnriter; }

    /// Get iteration factor for explicit Jacobi iteration method
    double getJacobiIterationFactor() const { return iterfactor; }

    /// Get membrane current factor to control influence of adjacent nodes
    double getMembraneCurrentFactor() const { return memcurfactor; }

    /// Get tolerance for maximum error (iterative methods)
    double getMaxTolerance() const { return maxtolerance; }

    /// Get tolerance for average error (iterative methods)
    double getAverTolerance() const { return avertolerance; }

    /// Get maximum difference in membrane potential (implicit methods)
    double getMaxDiffVmem() const { return maxdiffvmem; }

    /// Get correction parameter for isometric simulation
    double getIsometricCorrection() const { return isometriccorrect; }

    /// Get correction parameter for isotonic simulation
    double getIsotonicCorrection() const { return isotoniccorrect; }

    /// Get correction parameter for isotonic force applied to node
    double getIsotonicCorrectionNode() const { return isotoniccorrectnode; }

    /// Use bidomain equations ?
    bool useMonodomain() const { return !usebidomain; }

    /// Use bidomain equations ?
    bool useBidomain() const { return usebidomain; }

    /// Use Jacobi Iteration method to solve bidomain equations ?
    bool useJacobiIteration() const { return !useconjgrad; }

    /// Use Conjugate Gradient method to solve bidomain equations ?
    bool useConjugateGradient() const { return useconjgrad; }

    /// Use explicit numerical scheme ?
    bool useExplicitScheme() const { return !useimplicitscheme; }

    /// Use implicit numerical scheme ?
    bool useImplicitScheme() const { return useimplicitscheme; }

    /// Use solver to solve bidomain equations ?
    bool useSolver() const { return usesolver; }

	/// Load circulation file (CircAdapt) ?
    bool loadCirculationfile() const { return loadcirculationfile; }

    /// Load specification file ?
    bool loadSpecfile() const { return loadspecfile; }

    /// Load configuration file ?
    bool loadConfigfile() const { return loadconfigfile; }

    /// Load simulation graph ?
    bool loadSimulationgraph() const { return loadsimulationgraph; }

    /// Load triangular mesh from file ?
    bool loadTriangularmesh() const { return loadtriangularmesh; }

    /// Load remodeling state from file ?
    bool loadRemodelingState() const { return loadremodelingstate; }

    /// Load simulation log file ?
    bool loadLogfile() const { return loadlogfile; }

    /// Load look-up table file ?
    bool loadLutfile() const { return loadlutfile; }

	/// Load rice model parameters from file ?
	bool loadRiceModelfile() const { return loadricemodelfile; }

    /// Load simulation state files to display simulation states ?
    bool loadStatefiles() const { return loadstatefiles; }

    /// Show simulation state on display ?
    bool showDisplay() const { return showdisplay; }

    /// Save simulation state state file
    bool saveStatefiles() const { return savestatefiles; }

    /// Save simulation log file
    bool saveLogfiles() const { return savelogfiles; }

	/// Get circulation file name (CircAdapt)
    string getCirculationfilename() const { return circulationfilename; }

    /// Get specification file name
    string getSpecfilename() const { return specfilename; }

    /// Get configuration file name
    string getConfigfilename() const { return configfilename; }

    /// Get simulation graph file name
    string getSimgraphfilename() const { return simgraphfilename; }

    /// Get triangular mesh file name
    string getMeshfilename() const { return meshfilename; }

	/// Get number of tissues in simulation
	int getNrTissues() const { return nrtissues; }

    /// Get number of layers in simulation graph
    int getNrLayers() const { return nrlayers; }

    /// Get number of levels in hierarchical simulation graph
    int getNrLevels() const { return nrlevels; }

    /// Get frequency to create hierarchical simulation graph
    int getFrequency() const { return frequency; }

    /// Get remodeling state file name
    string getRemodelingfilename() const { return remodelingfilename; }

    /// Get simulation state file name
    string getStatefilename() const { return statefilename; }

    /// Get simulation log file name
    string getLogfilename() const { return logfilename; }

    /// Get look-up table file name
    string getLutfilename() const { return lutfilename; }

	/// Get rice model file name
	string getRiceModelfilename() const { return ricemodelfilename; }

    /// Get base name for output files
    string getOutputfilename() const { return outputfilename; }

    /// Get choice for displaying state
    int getDisplayChoice() const { return displaychoice; }

    /// Get display zoom factor
    double getDisplayZoom() const { return displayzoom; }

    /// Get x-position of display center
    double getDisplayCenterX() const { return displaycenterx; }

    /// Get y-position of display center
    double getDisplayCenterY() const { return displaycentery; }

    /// Update position of nodes (cardiomechanics)
    bool updateNodePosition() const { return updatenodeposition; }

    /// Print simulation control parameters on screen
    void print();

    /// Write simulation control parameters file
    void write(string filename);

    /// Read simulation control parameters file
    void read(string filename);

private:
    /// Default initialization
    void initialize();

    // Simulation control parameters
    Time   start_time;          // Time when simulation starts
    Time   total_time;          // Total simulation time
    Time   small_timestep;      // Small simulation time step
    Time   medium_timestep;     // Medium simulation time step
    Time   large_timestep;      // Large simulation time step
    Time   small_mem_timestep;  // Small membrane simulation time step
    Time   medium_mem_timestep; // Medium membrane simulation time step
    Time   large_mem_timestep;  // Large membrane simulation time step
    Time   mechanics_timestep;  // Simulation time step for mechanics
    Time   display_timestep;    // Display update time
    Time   save_timestep;       // Time between two simulation files
    Time   act_timestep;        // Time between two activation files
    Time   log_timestep;        // Time between two log files
	Time   start_monitor_time;  // Start time for monitor files
    int    maxnriter;           // Maximum number of iterations
    int    mednriter;           // Medium number of iterations
    int    minnriter;           // Minimum number of iterations
    double iterfactor;          // Jacobi iteration factor
    double memcurfactor;        // Membrane current factor
    double maxtolerance;        // Tolerance for maximum error
    double avertolerance;       // Tolerance for average error
    double maxdiffvmem;         // Maximum difference membrane potential
    double isometriccorrect;    // Correction for isometric simulation
    double isotoniccorrect;     // Correction for isotonic simulation
    double isotoniccorrectnode; // Correction for isotonic force to node
	int    nrtissues;           // Number of tissues in simulation
    int    nrlayers;            // Number of layers in simulation graph
    int    nrlevels;            // Number of levels in hierarchical sim graph
    int    frequency;           // Frequency to create hierarchical sim graph
    bool   usebidomain;         // Use bidomain equations when TRUE
    bool   useconjgrad;         // Use Conjugate Gradient scheme when TRUE
    bool   useimplicitscheme;   // Use implicit numerical scheme when TRUE
    bool   usesolver;           // Use solver to solve bidomain eqns when TRUE
	bool   loadcirculationfile; // Load circulation file (CircAdapt) when TRUE
    bool   loadspecfile;        // Load specification file when TRUE
    bool   loadconfigfile;      // Load configuration file when TRUE
    bool   loadsimulationgraph; // Load simulation graph when TRUE
    bool   loadtriangularmesh;  // Load triangular mesh file when TRUE
    bool   loadremodelingstate; // Load remodeling state when TRUE
    bool   loadlogfile;         // Load simulation log file when TRUE
    bool   loadlutfile;         // Load look-up table file when TRUE
	bool   loadricemodelfile;   // Load Rice Model file when TRUE
    bool   loadstatefiles;      // Load simulation state files when TRUE
    bool   showdisplay;         // Show display when TRUE
    bool   savestatefiles;      // Save simulation state files when TRUE
    bool   savelogfiles;        // Save simulation log files when TRUE

    // Input/output file names
	string  circulationfilename; // Circulation file name (CircAdapt)
    string  specfilename;        // Specification file name
    string  configfilename;      // Configuration file name
    string  simgraphfilename;    // Simulation graph file name
    string  meshfilename;        // Triangular mesh file name
    string  remodelingfilename;  // Remodeling state file name
    string  statefilename;       // Simulation state file name
    string  logfilename;         // Simulation log file name
    string  lutfilename;         // Look-up table file name
	string  ricemodelfilename;   // Rice Model file name
    string  outputfilename;      // Base name for output files

    // Display settings
    int    displaychoice;        // Choice for displaying state
    double displayzoom;          // Display zoom factor
    double displaycenterx;       // X-position of display center
    double displaycentery;       // Y-position of display center
    bool   updatenodeposition;   // Update position of nodes (cardiomechanics)
};

#endif
