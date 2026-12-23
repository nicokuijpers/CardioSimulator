#ifndef _COMPOUND_NODE_CLASS_
#define _COMPOUND_NODE_CLASS_

#include <list>
#include <iostream>
#include "settings.h"
#include "node.h"
#include "edge.h"
#include "display.h"
#include "membrane.h"
#include "scanner.h"
#include "lookuptablemanager.h"
#include "communicator.h"

/*---------------------------------------------------------------+
| Class: CompoundNode                                            |
| Node that may be unfolded in a number of smaller nodes         |
| depending on the required simulation accuracy.                 |
| This class is prepared for event driven simulation.            |
| Inherits from Node.                                            |
|                                                                |
| Nico Kuijpers, August 13, 2001                                 |
| Eindhoven University of Technology                             |
|                                                                |
| New methods setStretchMembrane(), setSarcomereLengthMembrane() |
| and setStretchMechanics().                                     |
| Nico Kuijpers, 31 January 2007                                 |
+---------------------------------------------------------------*/


/**
Node that may be unfolded in a number of smaller nodes
depending on the required simulation accuracy.
*/
class CompoundNode: public Node {

public:
    /// Constructor
    CompoundNode();

    /// Destructor
    ~CompoundNode();

    /// Method to check whether compound node is folded
    bool isFolded() const { return folded; }

    /// Override method to reset action potential front
    void resetApFront();

    /// Override method to reset activation time
    void resetActivationTime();

    /// Override method to set look-up table manager for membrane behaviour
    void setLookupTableManager (LookupTableManager *lutman);

    /// Override method to set level in hierarchical simulation graph
    void setLevel (int lev);

    /// Override method to get level in hierarchical simulation graph
    int getLevel() const { return level; }

    /// Override method to set maximum simulation time step (milliseconds)
    void setDeltaTmax (double dt_max);

    /// Override method to get maximum simulation time step (milliseconds)
    double getDeltaTmax() const { return deltaTmax; }

    /// Override method to set type of node (membrane behaviour)
    void setType (NodeType tp);

    /// Override method to reset type of node (membrane behaviour)
    void resetType (NodeType tp);

    /// Override method to set stimulation time and stimulation interval
    void setStimulation (Time stimulationtime, Time intervaltime);

    /// Override method to set refractory period
    void setRefracPeriod (Time refrac);

    /// Override method to set membrane state
    void setMembraneState (MemState memstate);

    /// Override method to set currents
    void setCurrents (double imem, double iint, double iext);

    /// Override method to set potentials
    void setPotentials (double vmem, double vint, double vext);

    /// Override method to set potentials and update time
    void setPotentialsTime 
        (double vmem, double vint, double vext, double new_vext, Time time);

    /// Override method to set stretch for membrane behaviour
    void setStretchMembrane (double stretch);

    /// Override method to set sarcomere length for membrane behaviour
    void setSarcomereLengthMembrane (double sarclength);

    /// Override method to set stretch for mechanical behaviour
    void setStretchMechanics (double stretch);

    /// Implement method to add child node to compound node
    void addChildNode (Node *node);

    /// Implement method to get pointer to child node with given id
    Node *getChildNode (NodeId id);

    /// Implement method to get number of child nodes
    int getNrChildNodes() const { return child_nodes->size(); }

    /// Implement method to set pointer to center child node
    void setCenterChildNode (Node *node);

    /// Implement method to get pointer to center child node
    Node *getCenterChildNode() const { return center_child; }

    /// Override method to update conductivity factor
    void updateConductFactor();

    /// Override method to update conductivities of edges for stretch
    void updateConductivities();

    /// Override method to update membrane current and simulation accuracy
    void updateMembraneCurrent (Time time);

    /// Override method to update currents and membrane potential (implicit)
    void updateCurrentsImplicit (Time time, bool bidomain);

    /// Override method to update currents and membrane potential
    void updateCurrents (Time time);

    /// Override method to update internal and external potential
    void updatePotentials (Time time, bool first_iteration);

    /// Override method to defibrillate
    void defibrillate (double potential);

    /// Override method to exchange potentials in between two iterations
    void exchangePotentials (Communicator *comm, bool bidomain);

    /// Override method to shift internal and external potential
    void shiftPotentials (Communicator *comm, double shift);

    /// Override method to update error
    void updateError();

    /// Override method to compute average internal potential
    double averageInternalPotential() const;
    
    /// Override method to compute average external potential
    double averageExternalPotential() const;

    /// Override method to compute total internal and external current
    double totalCurrent() const;

    /// Implement method to check whether node covers position on display
    bool onPosition (int x, int y);

    /// Implement method to draw node on display
    void drawNode (Display *display, int color);

    /// Override method to draw state on display
    void drawState (Display *display);

    /// Override method to draw membrane potential on display
    void drawMemPotential (Display *display);

    /// Override method to draw internal potential on display
    void drawIntPotential (Display *display);

    /// Override method to draw external potential on display
    void drawExtPotential (Display *display);

    /// Override method to draw membrane current on display
    void drawMemCurrent (Display *display);

    /// Override method to draw internal current on display
    void drawIntCurrent (Display *display);

    /// Override method to draw external current on display
    void drawExtCurrent (Display *display);

    /// Override method to draw force on display
    void drawForce (Display *display);

    /// Override method to draw stretch on display
    void drawStretch (Display *display);

    /// Override method to draw sarcomere length on display
    void drawSarcomereLength (Display *display);

    /// Override method to draw calcium concentration on display
    void drawCalciumConcentration (Display *display);

    /// Override method to draw configuration type on display
    void drawConfig (Display *display);

    /// Override method to draw accuracy on display
    void drawAccuracy (Display *display);

    /// Override method to draw activation time on display
    void drawActive (Display *display);

    /// Override method to draw action potential front on display
    void drawApFront (Display *display);

    /// Override method to draw schedule set on display
    void drawScheduleSet (Display *display);

    /// Override method to write node information to file
    void writeInfo (ostream *file);

    /// Override method to write node position to file
    void writePosition (ostream *file);

    /// Override method to write activation time to file
    void writeActive (ostream *file);

    /// Override method to write state of node to file
    void writeState (ostream *file);

    /// Override method to write entire node/membrane state to log file
    void writeLogFile (ostream *file);

    /// Override method to read entire node/membrane state from log file
    void readLogFile (Scanner *scanner);

    /// Override method to print contents on screen
    void print ();

    /// Override method to set accuracy level
    void setAccuracy (int new_accuracy, Time time);

    /// Override method to try to reset accuracy level to membrane accuracy
    void resetAccuracy (Time time);

    /// Method to increase number of high accuracy child nodes
    void incNrHighAccuracyChilds(Time time);

    /// Method to decrease number of high accuracy child nodes
    void decNrHighAccuracyChilds(Time time);

    /// Method to increase number of medium accuracy child nodes
    void incNrMediumAccuracyChilds(Time time);

    /// Method to decrease number of medium accuracy child nodes
    void decNrMediumAccuracyChilds(Time time);

private:
    /// Private method to update state of compound node
    void updateState();

    /// Private method to fold compound node
    void fold();

    /// Private method to unfold compound node
    void unfold();

    // Level in hierarchical simulation graph
    int level;

    // Maximum simulation time step (milliseconds)
    double deltaTmax;

    // Compound node is folded when true, else unfolded
    bool folded;

    // Number of high accuracy child nodes
    int nr_high_accuracy_childs;

    // Number of medium accuracy child nodes
    int nr_medium_accuracy_childs;

    // Pointer to center child node
    Node *center_child;

    // Child nodes
    list<Node*> *child_nodes;
};

#endif
