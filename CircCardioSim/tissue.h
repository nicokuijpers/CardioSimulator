#ifndef _TISSUE_CLASS_
#define _TISSUE_CLASS_

#include <iostream>
#include <string>
#include <vector>
#include <list>
#include "settings.h"
//#include "node.h"
//#include "edge.h"
//#include "membrane.h"
//#include "mechanics.h"
//#include "fiber.h"
#include "display.h"
#include "monitor.h"
#include "specification.h"
#include "control.h"
#include "configuration.h"
#include "scheduler.h"
#include "lookuptablemanager.h"
#include "random.h"
#include "communicator.h"

class Node;
class Fiber;
class Circulation;
class Membrane;
class Mechanics;
class Edge;

/*---------------------------------------------------------------+
| Class: Tissue                                                  |
| Base class to store tissue pameters.                           |
|                                                                |
| Nico Kuijpers, November 6, 2000                                |
| Eindhoven University of Technology                             |
|                                                                |
| Updated for event driven simulation (July 5, 2001)             |
|                                                                |
| Reading and writing log state files                            |
| Nico Kuijpers, 8 January 2002                                  |
|                                                                |
| Adapted for hierarchical simulation graphs.                    |
| Nico Kuijpers, 5 August 2002                                   |
|                                                                |
| Method configureStimTimes(config,spec)                         |
| Method configureStimTimes(config,display)                      |
| Method configureStimTimes(idlist,stimtime,stiminterval,layer)  |
| Stimulation time and stimulation intervals for stimulation     |
| nodes A, B and C                                               |
| Nico Kuijpers, May 11, 2007                                    |
|                                                                |
| Parameter startmonitortime added                               |
| Nico Kuijpers, August 15, 2008                                 |
|                                                                |
| Get list of fibers added for communication with CircAdapt      |
| Evelien Hermeling, October 12, 2009                            |
|                                                                |
| Use delta stretch to update fiber mechanics                    |
| Nico Kuijpers, October 18, 2010                                |
|                                                                |
| Write cell type to state file and activation file              |
| Nico Kuijpers, November 24, 2010                               |
|                                                                |
| Update work of all nodes in fibers each 0.1 ms                 |
| Method updateWork()                                            |
| Nico Kuijpers, November 24, 2010                               |
+---------------------------------------------------------------*/

class Scheduler;

class Monitor;

/**
Base class to store tissue parameters
*/
class Tissue {

public:
    /// Constructor: initialization only
    Tissue();

    /// Constructor: read tissue parameters from file
    Tissue (string filename);

    /// Virtual destructor
    virtual ~Tissue();

    /// Virtual  method to create tissue
    virtual void create (Specification *spec, Control *control, 
                         Communicator *comm);

    /// Set length, width and height of tissue
    void setDimensions (double l, double w, double h);

    /// Get tissue length
    double getLength() const { return length; }

    /// Get tissue width
    double getWidth() const { return width; }

    /// Get tissue height
    double getHeight() const { return height; }

    /// Method to get tissue force (mN)
    double getForce() const { return tissue_force; }

    /// Method to get tissue stretch
    double getStretch() const { return tissue_stretch; }

    /// Method to get mechanics error
    double getMechanicsError() const { return mechanics_error; }

    /// Configure tissue after creation
    void configure (Configuration *config);

    /// Configure tissue after creation using display
    void configure (Configuration *config, Display *display);

    /// Configure stimulation times
    void configureStimTimes (Configuration *config, Specification *spec);

    /// Configure stimulation times using display
    void configureStimTimes (Configuration *config, Display *display);

    /// Virtual method to configure spiral (implemented for class BlockTissue)
    virtual void configureSpiral (Specification *spec);

    /// Set simulation time steps
    void setTimesteps (Time small, Time medium, Time large);

    /// Set simulation time steps for membrane behaviour
    void setMembraneTimesteps (Time small, Time medium, Time large);

    /// Set number of extra iterations to update potentials
    void setIterations (int maxiter, int mediter, int miniter);

    /// Isometric simulation ?
    bool isometricSimulation() const { return isometric; }

    /// Isometric simulation for a certain period of time ?
    bool isometricSimulation(Time period) const 
         { return isometric && simtime >= lastswitchtime + period; }

    /// Isotonic simulation ?
    bool isotonicSimulation() const { return !isometric; }

    /// Isotonic simulation for a certain period of time ?
    bool isotonicSimulation(Time period) const 
         { return !isometric && simtime >= lastswitchtime + period; }

    /// Set isometric simulation
    void setIsometricSimulation();

    /// Set isotonic simulation
    void setIsotonicSimulation();

    /// Get state of cardiac cycle simulation
    int getCardiacCycleState() const { return cardiac_cycle_state; }

    /// Set state for cardiac cycle simulation
    void setCardiacCycleState (int state);

    /// Set time step for mechanical behaviour
    void setMechanicsTimestep (Time mech_timestep);

    /// Set correction parameter for isometric simulation
    void setIsometricCorrection (double correction);

    /// Set correction parameter for isotonic simulation
    void setIsotonicCorrection (double correction);

    /// Update conductivity factor for all nodes
    void updateConductFactors();

    /// Perform simulation till given simulation time (Jacobi Iteration)
    void simulateJacobi (Time endtime, bool bidomain, bool implicit,
               Monitor *monitor, Specification *spec, Communicator *comm, Circulation *circulation);

    /// Perform simulation till given simulation time (Conjugate Gradient)
    void simulateConjGrad (Time endtime, bool bidomain, bool implicit,
               Monitor *monitor, Specification *spec, Communicator *comm, Circulation *circulation);

    /// Initialize mechanical state of tissue
    void initializeMechanics (Specification *spec, Communicator *comm);

    /// Update mechanical state of tissue
    void updateMechanics (Specification *spec, Communicator *comm, Circulation *circulation);

    /// Set refractory period for all nodes
    void setRefracPeriod (Time refrac);

    /// Reset accuracy for all nodes to membrane accuracy level
    void resetAccuracy();

    /// Get number of layers in simulation graph
    int getNrLayers() const { return nr_layers; }

    /// Get number of levels in hierarchical simulation graph
    int getNrLevels() const { return nr_levels; }

    /// Set maximum time step for level in hierarchical simulation graph
    void setDeltaTmax (int level, double val);

    /// Get maximum time step for level in hierarchical simulation graph
    double getDeltaTmax (int level) const { return deltaTmax[level]; }

    // Get start time for monitor files
	Time getStartMonitorTime() const { return startmonitortime; }

    // Set start time for monitor files
    void setStartMonitorTime (Time time);

    /// Get current simulation time
    Time getSimulationTime() const { return simtime; }

    /// Set simulation time
    void setSimulationTime (Time time);

    /// Draw state of tissue
    void drawState (Display *display, int choice);

    /// Draw tissue configuration
    void drawConfig (Display *display);

    /// Draw activation times for entire tissue
    void drawActive (Display *display);

    /// Draw action potential fronts
    void drawApFronts (Display *display);

    /// Draw schedule sets
    void drawScheduleSets (Display *display);

    /// Draw maximum difference in membrane potential
    void drawMaxDiffMempot (Display *display);

    /// Update action potential fronts
    void updateApFronts();

    /// Get number of action potential fronts
    int getNrApFronts() const { return nr_ap_fronts; }

    /// Reset activation times
    void resetActivationTimes();

    /// Add new node
    void addNode(Node *node, bool local, int layer, int level);

    /// Add new edge in longitudinal direction
    void addLongitudinalEdge(Edge *edge, int level);

    /// Add new edge in transverse direction
    void addTransverseEdge(Edge *edge, int level);

    /// Add new edge in transmural direction
    void addTransmuralEdge(Edge *edge, int level);

    /// Add new fiber
    void addFiber(Fiber *fiber);

    /// Virtual method to select node within tissue
    virtual Node *selectNode(Display *display, int color);

    /// Get pointer to first node in tissue
    Node *firstNode();

    /// Get pointer to next node in tissue
    Node *nextNode();

    /// Virtual method to get pointer to node depending on id, layer and level
    virtual Node *getNode(NodeId id, int layer, int level);

    /// Get number of nodes simulated by this processor
    int getNrNodes() const { return nr_nodes; }

    /// Get total number of nodes in tissue
    int getTotalNrNodes() const { return total_nr_nodes; }

    /// Get number of edges in longitudinal direction on certain level
    int getNrLongEdges(int level) const 
        { return total_nr_long_edges[level]; }

	/// Get list of fibers of tissue
	list<Fiber*> *getFiberList() {return fibers; }

    /// Get number of edges in transverse direction on certain level
    int getNrTransEdges(int level) const 
        { return total_nr_trans_edges[level]; }

    /// Get number of edges in transmural direction on certain level
    int getNrTransmurEdges(int level) const 
        { return total_nr_transmur_edges[level]; }

    /// Defibrillation tissue
    void defibrillate (Time time, Specification *spec);

    /// Remodel edges to simulate fibrosis and gap junction remodeling
    void remodelEdges (Time time, Specification *spec);

    /// Reset contraction parameters
    void resetContraction();

    /// Compute work
    void computeWork();

	/// Update work
    void updateWork();

    /// Remodel electrophysiology
    void remodelElectrophysiology (Specification *spec);

    /// Compute weighted average of internal and external potential
    void computeAveragePotentials (Communicator *comm);

    /// Get weighted average of internal potential
    double getAverageInternalPotential() const { return average_intpot; }

    /// Get weighted average of external potential
    double getAverageExternalPotential() const { return average_extpot; }

    /// Compute total internal and external current
    double totalCurrent() const;

    /// Compute total error
    double totalError() const;

    /// Get active tissue work
    double getActiveTissueWork() const { return total_active_tissue_work; }

    /// Get total tissue work
    double getTotalTissueWork() const { return total_tissue_work; }

    /// Get average active work per node
    double getAverageActiveWork() const { return average_active_work; }

    /// Get average total work per node
    double getAverageTotalWork() const { return average_total_work; }

    /// Get number of iterations
    int getNrIterations() const { return nr_iterations; }

    /// Get maximum error of single node
    double getMaxNodeError() const;

    /// Get average error of single node
    double getAverNodeError() const;

    /// Get number of large time step updates
    int getNrLargeUpdates() const;

    /// Reset number of large time step updates
    void resetNrLargeUpdates();

    /// Get number of small time step updates
    int getNrSmallUpdates() const;

    /// Reset number of small time step updates
    void resetNrSmallUpdates();

    /// Write position of all nodes of certain layer and level to file
    void writePosition (Communicator *comm, string filename,
                        int layer, int level);

    /// Write simulation state of certain layer and level to file
    void writeState (Communicator *comm, string filename,
                     int layer, int level);

    /// Write activation time for each node to file
    void writeActive (Communicator *comm, string filename);

    /// Write entire simulation state to log file
    void writeLogFile (Communicator *comm, string filename);

    /// Read remodeling parameters from simulation state file
    void readRemodeling (string filename, int layer, int level);

    /// Read simulation state from file
    void readState (string filename, int layer, int level);

    /// Read entire simulation state from log file
    void readLogFile (string filename);

    /// Print tissue parameters and simulation status on screen
    void print();

    /// Write tissue parameters to file
    void write(string filename);

    /// Read tissue parameters from file
    void read(string filename);

    /// Static method to set membrane capacitance
    static void setMembraneCapacitance (double memcap);

    /// Method to set reference to scheduler
    void setScheduler (Scheduler *s);

    /// Static method to set reference to look-up table manager
    static void setLookupTableManager (LookupTableManager *ltm);

    /// Static method to get pointer to look-up table manager
    static LookupTableManager *getLookupTableManager();

protected:
    /// Default initialization
    void initialize();

    /// Method to destroy all vectors of pointers to nodes
    void destroyNodes();

    /// Method to destroy all vectors of pointers to edges
    void destroyEdges();

    /// Method to destroy fibers
    void destroyFibers();

    // Dummy membrane behaviour for remote nodes (parallel computing)
    Membrane *dummymembrane;

    // Dummy mechanical behaviour for remote nodes (parallel computing)
    Mechanics *dummymechanics;

private:
    // Method to configure stimulation times for nodes in id list
    void configureStimTimes (list<NodeId> *idlist, Time stimtime,
                             Time stiminterval, int layer);

    // Method to configure nodes from list of node id's
    void configureIdlist (list<NodeId> *idlist, NodeType type, int layer);

    // Recursive method to set action potential front
    void setApFront (Node *node, int ap_front);

    // Tissue dimensions
    double length;    // Tissue length in cm
    double width;     // Tissue width in cm
    double height;    // Tissue height in cm

    // Tissue mechanics
    bool   isometric;               // Isometric simulation flag
    Time   lastswitchtime;          // Time of last switch isometric/isotonic
    int    cardiac_cycle_state;     // Cardiac cycle state
    double tissue_force;            // Actual tissue force
    double tissue_stretch;          // Actual tissue stretch
    double tissue_force_target;     // Target tissue force
    double tissue_stretch_target;   // Target tissue stretch
    double isometric_stretch;       // Isometric contraction/relaxation stretch
    double mechanics_error;         // Mechanics error

    // Number of nodes simulated by this processor
    int nr_nodes;  

    // Total number of nodes in tissue
    int total_nr_nodes;
 
    // Number of nodes on each layer and level simulated by this processor
    int nr_levelnodes[MAXNRLAYERS][MAXNRLEVELS];

    // Total number of nodes in tissue on each layer and level
    int total_nr_levelnodes[MAXNRLAYERS][MAXNRLEVELS];

    // Total number of edges in longitudinal direction on each level
    int total_nr_long_edges[MAXNRLEVELS];

    // Total number of edges in transverse direction on each level
    int total_nr_trans_edges[MAXNRLEVELS];

    // Total number of edges in transmural direction on each level
    int total_nr_transmur_edges[MAXNRLEVELS];

    // Simulation time steps
    Time small_timestep;   // Small time step (microseconds)
    Time medium_timestep;  // Medium time step (microseconds)
    Time large_timestep;   // Large time step (microseconds)

    // Simulation time steps for membrane behaviour
    Time small_mem_timestep;   // Small time step (microseconds)
    Time medium_mem_timestep;  // Medium time step (microseconds)
    Time large_mem_timestep;   // Large time step (microseconds)

    // Number of extra iterations to update potentials
    int maxnriter;  // Maximum (high accuracy nodes)
    int mednriter;  // Medium (medium accuracy nodes)
    int minnriter;  // Minimum (remaining nodes)

    // Simulaton time step for mechanical behaviour
    Time mechanics_timestep;

    // Correction parameters for mechanical behaviour
    double isometriccorrect;  // Isometric simulation
    double isotoniccorrect;   // Isotonic simulation

    // Weighted average of potentials
    double average_intpot;   // Weighted average of internal potentials
    double average_extpot;   // Weighted average of external potentials

    // Average work per node
    double average_active_work;       // Average active work
    double average_total_work;        // Average total work

    // Tissue work
    double passive_tissue_work;       // Passive part of tissue work
    double active_tissue_work;        // Active part of tissue work
    double total_active_tissue_work;  // Total active tissue work
    double total_tissue_work;         // Total tissue work

    // Number of layers in simulation graph
    int nr_layers;

    // Number of levels in hierarchical simulation graph
    int nr_levels;

    // Number of action potential fronts
    int nr_ap_fronts;

    // Maximum simulation time step for each level (milliseconds)
    double deltaTmax[MAXNRLEVELS];

	// Start time for monitor files
	Time startmonitortime;

    // Current simulation time for electrophysiological state
    Time simtime;

    // Number of iterations for current simulation time
    int nr_iterations;

    // Index to node to support methods firstNode() and nextNode()
    int node_index;

    // Vector of pointers to all nodes on level 0 in tissue
    vector<Node*> *all_nodes;

    // Vector of pointers to nodes on level 0 simulated by this processor
    vector<Node*> *nodes;

    // 3D vector of pointers to nodes on all layers and levels
    // simulated by this processor
    vector< vector< vector<Node*> > > *levelnodes;

    // 3D vector of pointers to all nodes on all layers and levels
    vector< vector< vector<Node*> > > *all_levelnodes;

    // 2D vector of pointers to all longitudinal edges on all levels
    vector< vector<Edge*> > *long_edges;

    // 2D vector of pointers to all transverse edges on all levels
    vector< vector<Edge*> > *trans_edges;

    // 2D vector of pointers to all transmural edges on all levels
    vector< vector<Edge*> > *transmur_edges;

    // List of pointers to fibers
    list<Fiber*> *fibers;

    // Reference to scheduler
    Scheduler *scheduler;

    // Static reference to look-up table manager
    static LookupTableManager *lutman;
};

#endif
