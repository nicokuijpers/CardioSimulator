#ifndef _NODE_CLASS_
#define _NODE_CLASS_

#include <list>
#include <iostream>
#include <string>
#include "settings.h"
//#include "edge.h"
#include "display.h"
//#include "membrane.h"
//#include "mechanics.h"
#include "scanner.h"
#include "scheduler.h"
#include "lookuptablemanager.h"
#include "communicator.h"

class Mechanics;
class Membrane;
class Edge;
/*---------------------------------------------------------------+
| Class: Node                                                    |
| Base class for nodes.                                          |
|                                                                |
| Nico Kuijpers, November 6, 2000                                |
| Eindhoven University of Technology                             |
|                                                                |
| Adapted for event driven simulation.                           |
| Nico Kuijpers, 5 July 2001                                     |
|                                                                |
| Adapted for hierarchical simulation graphs.                    |
| Nico Kuijpers, 5 August 2002                                   |
|                                                                |
| New methods setStretchMembrane(), setSarcomereLengthMembrane() |
| and setStretchMechanics().                                     |
| Nico Kuijpers, 31 January 2007                                 |
|                                                                |
| New methods setHeight(), setThickness(), getThickness()        |
| New protected field thickness                                  |
| Nico Kuijpers, Roel Rijken, 10 May 2007                        |
|                                                                |
| Parameter maxdiffvmem as stop criterion for implicit methods   |
| Nico Kuijpers, May 30, 2007                                    |
|                                                                |
| Write cell type to state file and activation file              |
| Nico Kuijpers, November 24, 2010                               |
+---------------------------------------------------------------*/

class CompoundNode;

class Scheduler;

/**
Base class for nodes.
*/
class Node {

public:
    /// Constructor
    Node();

    /// Virtual destructor
    virtual ~Node();

    /// Method to get node id
    NodeId getId() const { return (node_id); }

    /// Method to set node id
    void setId (NodeId id);

    /// Method to get pointer to membrane behaviour
    Membrane *getMembrane() const { return membrane; }

    /// Method to set pointer to membrane behaviour
    void setMembrane (Membrane *mem);

    /// Method to get pointer to mechanical behaviour
    Mechanics *getMechanics() const { return mechanics; }

    /// Method to set pointer to mechanical behaviour
    void setMechanics (Mechanics *mech);

    /// Method to get action potential front
    int getApFront() const { return ap_front; }

    /// Method to set action potential front
    void setApFront (int af);

    /// Virtual method to reset action potential front
    virtual void resetApFront();

    /// Virtual method to reset activation time
    virtual void resetActivationTime();

    /// Virtual method to set look-up table manager for membrane behaviour
    virtual void setLookupTableManager (LookupTableManager *lutman);

    /// Method to set position
    void setPosition (double x, double y, double z);

    /// Method to get x-position
    double getXpos() const { return posx; }

    /// Method to get x-position
    double getYpos() const { return posy; }

    /// Method to get x-position
    double getZpos() const { return posz; }

    /// Method to compute distance to other node
    double getDistance(Node *node) const;

    /// Method to compute area between this node and two other nodes
    double getArea (Node *node1, Node *node2) const;

    /// Method to set dimensions
    void setDimensions (double l, double w, double h);

    /// Method to set height
    void setHeight (double h);

    /// Method to set thickness
    void setThickness (double tn);

    /// Method to get actual length
    double getActLength() const 
        { return ref_length * mechanics->getStretch(); }

    /// Method to get reference length
    double getRefLength() const { return ref_length; }

    /// Method to get width
    double getWidth() const { return width; }

    /// Method to get height
    double getHeight() const { return height; }

    /// Method to get thickness
    double getThickness() const { return thickness; }

    /// Method to set layer in simulation graph
    void setLayer (int lay);

    /// Method to get layer in simulation graph
    int getLayer() const { return layer; }

    /// Virtual method to set level in hierarchical simulation graph
    virtual void setLevel (int lev);

    /// Virtual method to get level in hierarchical simulation graph
    virtual int getLevel() const { return lowest_level; }

    /// Method to get lowest level in hierarchical simulation graph
    int getLowestLevel() const { return lowest_level; }

    /// Virtual method to set maximum simulation time step (milliseconds)
    virtual void setDeltaTmax (double dt_max);

    /// Virtual method to get maximum simulation time step (milliseconds)
    virtual double getDeltaTmax() const { return deltaTmax_lowest_level; }

    /// Check type of node
    bool isType (NodeType tp) const { return (type & tp) > 0; }

    /// Virtual method to set type of node
    virtual void setType (NodeType tp);

    /// Virtual method to reset type of node
    virtual void resetType (NodeType tp);

    /// Virtual method to set stimulation time and stimulation interval
    virtual void setStimulation (Time stimulationtime, Time intervaltime);

    /// Method to get refractory period
    Time getRefracPeriod() const { return membrane->getRefracPeriod(); }

    /// Virtual method to set refractory period
    virtual void setRefracPeriod (Time refrac);

    /// Method to get membrane state
    MemState getMembraneState() const { return membrane->getState(); }

    /// Virtual method to set membrane state
    virtual void setMembraneState (MemState memstate);

    /// Virtual method to set currents
    virtual void setCurrents (double imem, double iint, double iext);

    /// Method to initialize potentials for current and former iteration
    void initPotentials (double vmem, double vint, double vext);

    /// Virtual method to set potentials
    virtual void setPotentials (double vmem, double vint, double vext);

    /// Virtual method to set potentials and update time
    virtual void setPotentialsTime
        (double vmem, double vint, double vext, double new_vext, Time time);

    /// Virtual method to set stretch for membrane behaviour
    virtual void setStretchMembrane (double stretch);

    /// Virtual method to set sarcomere length for membrane behaviour
    virtual void setSarcomereLengthMembrane (double sarclength);

    /// Virtual method to set stretch for mechanical behaviour
    virtual void setStretchMechanics (double stretch);

    /// Virtual method to add child node (compound nodes)
    virtual void addChildNode (Node *node);

    /** Virtual method to get pointer to child node with given id 
        (compound nodes)
    */
    virtual Node *getChildNode (int id);

    /// Virtual method to get number of child nodes
    virtual int getNrChildNodes() const { return 0; }

    /// Virtual method to set pointer to center child node
    virtual void setCenterChildNode (Node *node);

    /// Virtual method to get pointer to center child node
    virtual Node *getCenterChildNode() const { return NULL; }

    /// Method to set pointer to parent node
    void setParent (CompoundNode *p);

    /// Method to get pointer to parent node
    CompoundNode *getParent() const { return parent; }

    /// Method to set membrane surface
    void setMembraneSurface (double surface);

    /// Method to obtain membrane surface
    double getMembraneSurface() const { return (memsurface); }

    /// Method to adjust membrane membrane surfuce to maximum allowed time step 
    void adjustMembraneSurface();

    /// Method to obtain membrane potential
    double getMemPotential() const { return (mempot); }

    /// Method to obtain internal potential
    double getIntPotential() const { return (intpot); }

    /// Method to obtain external potential
    double getExtPotential() const { return (extpot); }

    /// Method to obtain new external potential
    double getNewExtPotential() const { return (new_extpot); }

    /// Method to obtain membrane current
    double getMemCurrent() const { return (memcur); }

    /// Method to obtain internal current
    double getIntCurrent() const { return (intcur); }

    /// Method to obtain external current
    double getExtCurrent() const { return (extcur); }

    /// Method to obtain last update time
    Time getLastUpdateTime() const { return (lastupdate); }

    /// Method to obtain activation time
    Time getActivationTime() const { return (activationtime); }

    /// Method to get pointer to list of adjacent nodes
    list<Node*> *getAdjacentNodes() const { return adj_nodes; }

    /// Method to get pointer to list of adjacent nodes
    list<Edge*> *getAdjacentEdges() const { return adj_edges; }

    /// Method to check whether a given node is adjacent
    bool isAdjacent (Node *node) const;

    /// Method to add adjacent edge and node
    void addAdjacent (Edge *edge, Node *node);

    /// Virtual method to update conductivity factor
    virtual void updateConductFactor();

    /// Virtual method to update conductivities of edges for stretch
    virtual void updateConductivities();

    /// Virtual method to update membrane current and simulation accuracy
    virtual void updateMembraneCurrent (Time time);

    /// Virtual method to update currents and membrane potential (implicit)
    virtual void updateCurrentsImplicit (Time time, bool bidomain);

    /// Virtual method to update currents and membrane potential
    virtual void updateCurrents (Time time);

    /// Virtual method to update internal and external potential
    virtual void updatePotentials (Time time, bool first_iteration);

    /// Virtual method to update internal and external potential (Conj Grad)
    virtual void updatePotentialsConjGrad (Time time, bool first_iteration);

    /// Virtual method to defibrillate
    virtual void defibrillate (double potential);

    /// Virtual method to compute contribution to alpha (Conj Grad Method)
    virtual void contributeToAlpha();

    /// Virtual method to update search direction (Conj Grad Method)
    virtual void updateDirection();

    /// Virtual method to exchange potentials in between two iterations
    virtual void exchangePotentials (Communicator *comm, bool bidomain);

    /// Virtual method to shift internal and external potential
    virtual void shiftPotentials (Communicator *comm, double shift);

    /// Virtual method to update error
    virtual void updateError();

    /// Method to get error
    double getError() const { return error; }

    /// Abstract method to draw node on display
    virtual void drawNode (Display *display, int color) = 0;

    /// Virtual method to draw state on display
    virtual void drawState (Display *display);

    /// Virtual method to draw membrane potential on display
    virtual void drawMemPotential (Display *display);

    /// Virtual method to draw internal potential on display
    virtual void drawIntPotential (Display *display);

    /// Virtual method to draw external potential on display
    virtual void drawExtPotential (Display *display);

    /// Virtual method to draw membrane current on display
    virtual void drawMemCurrent (Display *display);

    /// Virtual method to draw internal current on display
    virtual void drawIntCurrent (Display *display);

    /// Virtual method to draw external current on display
    virtual void drawExtCurrent (Display *display);

    /// Virtual method to draw force on display
    virtual void drawForce (Display *display);

    /// Virtual method to draw stretch on display
    virtual void drawStretch (Display *display);

    /// Virtual method to draw sarcomere length on display
    virtual void drawSarcomereLength (Display *display);

    /// Virtual method to draw calcium concentration on display
    virtual void drawCalciumConcentration (Display *display);

    /// Virtual method to draw configuration type on display
    virtual void drawConfig (Display *display);

    /// Virtual method to draw accuracy on display
    virtual void drawAccuracy (Display *display);

    /// Virtual method to draw activation time on display
    virtual void drawActive (Display *display);

    /// Virtual method to draw action potential front on display
    virtual void drawApFront (Display *display);

    /// Virtual method to draw schedule set on display
    virtual void drawScheduleSet (Display *display);

    /// Virtual method to draw maximum difference in membrane potential
    virtual void drawMaxDiffMempot (Display *display);

    /// Method to highlight node on display
    void drawHighlight (Display *display);

    /// Abstract method to check whether node covers a position on display
    virtual bool onPosition (int x, int y) = 0;

    /// Virtual method to compute weighted average of internal potential
    virtual double averageInternalPotential() const { return (intpot); }

    /// Virtual method to compute weighted average of external potential
    virtual double averageExternalPotential() const { return (extpot); }

    /// Virtual method to compute total internal and external current
    virtual double totalCurrent() const { return (intcur + extcur); }

    /// Virtual method to write node information to file
    virtual void writeInfo (ostream *file);

    /// Virtual method to write node position to file
    virtual void writePosition (ostream *file);

    /// Virtual method to write activation time to file
    virtual void writeActive (ostream *file);

    /// Virtual method to write state of node to file
    virtual void writeState (ostream *file);

    /// Virtual method to write entire node/membrane state to log file
    virtual void writeLogFile (ostream *file);

    /// Virtual method to read remodeling parameter from simulation state file
    virtual void readRemodeling (Scanner *scanner);

    /// Virtual method to read state of node from file
    virtual void readState (Scanner *scanner);

    /// Virtual method to read entire node/membrane state from log file
    virtual void readLogFile (Scanner *scanner);

    /// Virtual method to print contents on screen
    virtual void print ();

    /// Method to get accuracy level
    int getAccuracy() const { return accuracy; }

    /// Method to get accuracy level of membrane
    int getMemAccuracy() const { return membrane->getAccuracy(); }

    /// Method to update accuracy level and schedule node
    void updateAccuracy (int new_accuracy, Time time);
    
    /// Virtual method to set accuracy level and inform adjacent nodes
    virtual void setAccuracy (int new_accuracy, Time time);

    /// Virtual method to try to reset accuracy level to membrane accuracy
    virtual void resetAccuracy (Time time);

    /// Method to check accuracy invariant
    bool checkAccuracy() const;

    /// Method to wake up node
    void wakeupCall (Time time);

    /// Method to check whether node state is updated by this processor
    bool isLocal() const { return local; }

    /// Method to check whether node state is updated by remote processor
    bool isRemote() const { return !local; }

    /// Method to indicate that node state is updated by this processor
    void setLocal();

    /// Method to indicate that node state is updated by remote processor
    void setRemote();

    /// Method to get processor id of processor that updates this node
    int getProcId() const { return (procid); }

    /// Method to set processor id of processor that updates this node
    void setProcId (int proc);

    /// Method to check whether neighbour processor is subscribed to node state
    bool isSubscribed (int proc) const { return (subscribed & proc) > 0; }

    /// Method to subscribe neighbour processor to node state
    void subscribeProc (int proc);

    /// Method to unsubscribe neighbour processor to node state
    void unsubscribeProc (int proc);

    /// Static method to set membrane capacitance
    static void setMembraneCapacitance (double mcap);

    /// Static method to set tolerance for maximum error (iterative methods)
    static void setMaxTolerance (double tolerance);

    /// Static method to set tolerance for average error (iterative methods)
    static void setAverTolerance (double tolerance);

    /// Static method to set maximum difference in Vmem (implicit methods)
    static void setMaxDiffVmem (double tolerance);

    /// Static method to get maximum difference in Vmem (implicit methods)
    static double getMaxDiffVmem() { return maxdiffvmem; }

    /// Static method to check stop criterion (iterative methods)
    static bool checkStopCriterion();

    /// Static method to reset stop criterion (iterative methods)
    static void resetStopCriterion();

    /// Static method to get maximum error
    static double getMaxError() { return maxerror; }

    /// Static method to get average error
    static double getAverError() { return avererror; }

    /// Static method to get value of alpha (Conjugate Gradient Method)
    static double getAlpha() { return alpha; }

    /// Static method to get value of beta (Conjugate Gradient Method)
    static double getBeta() { return beta; }

    /// Static method to reset alpha nominator and denominator (Conj Grad Meth)
    static void resetAlpha();

    /// Static method to reset beta nominator and denominator (Conj Grad Meth)
    static void resetBeta();

    /// Static method to compute alpha (Conjugate Gradient Method)
    static void computeAlpha();

    /// Static method to compute beta (Conjugate Gradient Method)
    static void computeBeta();

    /// Static method to set reference to scheduler
    static void setScheduler (Scheduler *s);

    /// Static method to set Jacobi iteration factor
    static void setJacobiIterationFactor (double factor);

    /// Static method to set membrane current factor
    static void setMembraneCurrentFactor (double factor);

    /// Static method to get number of large time step updates
    static int getNrLargeUpdates();

    /// Static method to reset number of large time step updates
    static void resetNrLargeUpdates();

    /// Static method to get number of small time step updates
    static int getNrSmallUpdates();

    /// Static method to reset number of small time step updates
    static void resetNrSmallUpdates();

    /// Static method to set display dimensions
    static void setDisplayDimensions (int width, int height);

    /// Static method to set display offset and scale
    static void setDisplayScale (int offsetx, int offsety, double scale);

    /// Method to print adjacent edge and node id's (debugging)
    void printAdjacent();

protected:
    // Default initialization
    void initialize();

    // Potentials
    double mempot;     // Membrane potential in mV
    double intpot;     // Internal potential in mV
    double extpot;     // External potential in mV
    double new_extpot; // New external potential in mV

    // Position of center of node
    double posx, posy, posz;

    // Dimensions
    double ref_length, width, height, thickness;

    // Display dimensions in pixels
    static int displaywidth;
    static int displayheight;

    // Display offset in pixels
    static int displayoffsetx;
    static int displayoffsety;

    // Display scale to convert cm to pixels
    static double displayscale;

private:
    // Node identification
    NodeId node_id;

    // Type of node:
    // Default node, stimulation node, dead node, refractory node
    // monitor node, sinus node or accurate node
    NodeType type;

    // Layer in simulation graph
    int layer;

    // Times
    Time lastupdate;     // Time when node state was last updated
    Time timestep;       // Time step before last update
    Time activationtime; // Time when node was active for the first time

    // X-position at time of activation
    double activationxpos;

    // Currents
    double memcur;       // Membrane current in pA/pF or microA/cm2
    double intcur;       // Internal node current in microA
    double extcur;       // External node current in microA

    // Error defined as square of sum of internal and external current
    double error;

    // Help variable to estimate external potential
    double help_mempot;

    // Conductivity factor
    double conductfactor;

    // Residue (Conjugate Gradient Method)
    double residue;

    // Search direction (Conjugate Gradient Method)
    double direction;

    // Membrane surface in cm2
    double memsurface;

    // Accuracy level
    int accuracy;

    // Time when node registered as high accuracy node
    Time accuratetime;

    // Action potential front to which node belongs
    int ap_front;

    // Membrane potential during former iteration
    double old_mempot;

    // Time step for implicit scheme (milliseconds) (implicit scheme)
    double deltaTimplicit;

    // Keep track of maximum difference in membrane potential
    double max_diff_mempot;   // Maximum difference in membrane potential
    double max_mempot;        // Membrane potential when maximum diff occurred

    // Parallel implementation
    bool local;       // Indicates whether node state is updated locally
    int  procid;      // Processor id of processor that updates this node
    int  subscribed;  // Neighbour processors subscribed to node state

    // Membrane behaviour
    Membrane *membrane;

    // Mechanical behaviour
    Mechanics *mechanics;

    // Parent node
    CompoundNode *parent;

    // Adjacent edges
    list<Edge*> *adj_edges;

    // Adjacent nodes
    list<Node*> *adj_nodes;

    // Membrane capacitance (unit microF/cm2)
    static double memcap;

    // Maximum error, average error, total error and error counter
    static double maxerror;
    static double avererror;
    static double totalerror;
    static int errorcounter;

    // Tolerance for maximum and average error (iterative methods)
    static double maxtolerance;
    static double avertolerance;

    // Maximum difference in Vmem (implicit methods)
    static double maxdiffvmem;

    // Alpha (Conjugate Gradient Method)
    static double alpha;
    static double alpha_nominator;
    static double alpha_denominator;

    // Beta (Conjugate Gradient Method)
    static double beta;
    static double beta_nominator;
    static double beta_denominator;

    // Reference to scheduler
    static Scheduler *scheduler;

    // Jacobi iteration factor
    static double iterfactor;

    // Membrane current factor
    static double memcurfactor;

    // Lowest level in hierarchical simulation graph
    static int lowest_level;

    // Maximum simulation time step (milliseconds) for lowest level
    static double deltaTmax_lowest_level;

    // Counter for large time step update scheme
    static int counter_large_update;

    // Counter for small time step update scheme
    static int counter_small_update;

};

#endif
