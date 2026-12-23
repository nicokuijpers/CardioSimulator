#include <iostream>
#include <list>
#include <cmath>
#include "settings.h"
#include "error.h"
#include "node.h"
#include "edge.h"
#include "scanner.h"
#include "scheduler.h"
#include "lookuptablemanager.h"
#include "communicator.h"
#include "compoundnode.h"

/*---------------------------------------------------------------+
| Class: CompoundNode                                            |
| Node that may be unfolded in a number of smaller nodes         |
| depending on the required simulation accuracy.                 |
| This class is prepared for event driven simulation.            |
| Inherits from node.                                            |
|                                                                |
| Nico Kuijpers, August 10, 2001                                 |
| Eindhoven University of Technology                             |
|                                                                |
| New method setLevel() and Method addChildNode() adapted for    |
| multi-level hierarchical simulation graph.                     |
| New implementation of method setAccuracy().                    |
| Nico Kuijpers, 17 July, 2003                                   |
|                                                                |
| Methods setStretchMembrane(), setSarcomereLengthMembrane()     |
| and setStretchMechanics() implemented.                         |
| Nico Kuijpers, 31 January 2007                                 |
+---------------------------------------------------------------*/


// Constructor
CompoundNode::CompoundNode() 
{
    // Default initialization
    initialize();

    // Initialize level in hierarchical simulation graph
    setLevel(1);

    // Initialize maximum simulation time step (milliseconds)
    setDeltaTmax(0.001*SMALLTIMESTEP);

    // Initialize boolean folded
    folded = true;

    // Initialize number of high accuracy child nodes
    nr_high_accuracy_childs = 0;

    // Initialize number of medium accuracy child nodes
    nr_medium_accuracy_childs = 0;

    // Initialize pointer to center child node
    center_child = NULL;

    // Create list of child nodes
    child_nodes = new list<Node*>();
}


// Destructor
CompoundNode::~CompoundNode() 
{
    // Destroy child nodes
    list<Node*>::iterator n = child_nodes->begin();
    while (n != child_nodes->end())
    {
        delete *n;
        *n = NULL;
        n++;
    }

    // Destroy list of child nodes
    delete child_nodes;
}


// Override method to reset action potential front
void CompoundNode::resetApFront()
{
    // Reset action potential front for compound node
    Node::resetApFront();

    // Reset action potential front for child nodes
    list<Node*>::iterator n = child_nodes->begin();
    while (n != child_nodes->end())
    {
        (*n)->resetApFront();
        n++;
    }
}


// Override method to reset activation time
void CompoundNode::resetActivationTime()
{
    // Reset activation time for compound node
    Node::resetActivationTime();

    // Reset activation time for child nodes
    list<Node*>::iterator n = child_nodes->begin();
    while (n != child_nodes->end())
    {
        (*n)->resetActivationTime();
        n++;
    }
}


// Override method to set look-up table manager for membrane behaviour
void CompoundNode::setLookupTableManager (LookupTableManager *lutman)
{
    // Set look-up table manager for compound node
    CALL (Node::setLookupTableManager(lutman),ERR_FUNCERROR);

    // Set look-up table manager for child nodes
    list<Node*>::iterator n = child_nodes->begin();
    while (n != child_nodes->end())
    {
        CALL((*n)->setLookupTableManager(lutman),ERR_FUNCERROR);
        n++;
    }
}


// Override method to set level in hierarchical simulation graph
void CompoundNode::setLevel (int lev)
{
    // Set level for compound node
    level = lev;
}


// Override method to set maximum simulation time step (milliseconds)
void CompoundNode::setDeltaTmax (double dt_max)
{
    // Set maximum simulation time step for compound node
    deltaTmax = dt_max;
}


// Override method to set type of node (membrane behaviour)
void CompoundNode::setType (NodeType tp)
{
    // Set type of compound node
    Node::setType (tp);

    // Set type of child nodes
    list<Node*>::iterator n = child_nodes->begin();
    while (n != child_nodes->end())
    {
        (*n)->setType (tp);
        n++;
    }
}


// Override method to reset type of node (membrane behaviour)
void CompoundNode::resetType (NodeType tp)
{
    // Reset type of compound node
    Node::resetType (tp);

    // Reset type of child nodes
    list<Node*>::iterator n = child_nodes->begin();
    while (n != child_nodes->end())
    {
        (*n)->resetType (tp);
        n++;
    }
}


// Override method to set stimulation time and stimulation interval
void CompoundNode::setStimulation (Time stimulationtime, Time intervaltime)
{
    // Set stimulation time and stimulation interval for compound node
    Node::setStimulation (stimulationtime, intervaltime);

    // Set stimulation time and stimulation interval for child nodes
    list<Node*>::iterator n = child_nodes->begin();
    while (n != child_nodes->end())
    {
        (*n)->setStimulation (stimulationtime, intervaltime);
        n++;
    }
}


// Override method to set refractory period
void CompoundNode::setRefracPeriod (Time refrac)
{
    // Set refractory period for compound node
    Node::setRefracPeriod (refrac);

    // Set refractory period for child nodes
    list<Node*>::iterator n = child_nodes->begin();
    while (n != child_nodes->end())
    {
        (*n)->setRefracPeriod (refrac);
        n++;
    }
}


// Override method to set membrane state
void CompoundNode::setMembraneState (MemState memstate)
{
    // Set membrane state for compound node
    Node::setMembraneState (memstate);

    // Set membrane state for child nodes
    list<Node*>::iterator n = child_nodes->begin();
    while (n != child_nodes->end())
    {
        (*n)->setMembraneState (memstate);
        n++;
    }
}


// Override method to set currents
void CompoundNode::setCurrents (double imem, double iint, double iext)
{
    // Set currents for compound node
    Node::setCurrents (imem,iint,iext);

    // Set currents for child nodes
    list<Node*>::iterator n = child_nodes->begin();
    while (n != child_nodes->end())
    {
        (*n)->setCurrents (imem,iint,iext);
        n++;
    }
}


// Override method to set potentials
void CompoundNode::setPotentials (double vmem, double vint, double vext)
{
    // Set potentials for compound node
    Node::setPotentials (vmem,vint,vext);

    // Set potentials for child nodes
    list<Node*>::iterator n = child_nodes->begin();
    while (n != child_nodes->end())
    {
        (*n)->setPotentials (vmem,vint,vext);
        n++;
    }
}


// Override method to set potentials and update time
void CompoundNode::setPotentialsTime
    (double vmem, double vint, double vext, double new_vext, Time time)
{
    // Set potentials and update time for compound node
    Node::setPotentialsTime (vmem,vint,vext,new_vext,time);

    // Set potentials and update time for child nodes when folded
    if (isFolded())
    {
        list<Node*>::iterator n = child_nodes->begin();
        while (n != child_nodes->end())
        {
            (*n)->setPotentialsTime (vmem,vint,vext,new_vext,time);
            n++;
        }
    }
}


// Override method to set stretch for membrane behaviour
void CompoundNode::setStretchMembrane (double stretch)
{
    // Set stretch for membrane behaviour of compound node
    Node::setStretchMembrane (stretch);

    // Set stretch for membrane behaviour of child nodes
    list<Node*>::iterator n = child_nodes->begin();
    while (n != child_nodes->end())
    {
        (*n)->setStretchMembrane (stretch);
        n++;
    }
}


// Override method to set sarcomere length for membrane behaviour
void CompoundNode::setSarcomereLengthMembrane (double sarclength)
{
    // Set sarcomere length for membrane behaviour of compound node
    Node::setSarcomereLengthMembrane (sarclength);

    // Set sarcomere length for membrane behaviour of child nodes
    list<Node*>::iterator n = child_nodes->begin();
    while (n != child_nodes->end())
    {
        (*n)->setSarcomereLengthMembrane (sarclength);
        n++;
    }
}


// Override method to set stretch for mechanical behaviour
void CompoundNode::setStretchMechanics (double stretch)
{
    // Set stretch for mechanical behaviour of compound node
    Node::setStretchMechanics (stretch);

    // Set stretch for mechanical behaviour of child nodes
    list<Node*>::iterator n = child_nodes->begin();
    while (n != child_nodes->end())
    {
        (*n)->setStretchMechanics (stretch);
        n++;
    }
}


// Implement method to add child node
void CompoundNode::addChildNode (Node *node) 
{
    // Range check
    int size = child_nodes->size();
    if (size >= MAXNRCHILDNODES)
    {
        cout << "Maximum number of child nodes for compound node ";
        cout << getId() << "\n";
        throw Error (ERR_MAXNRNODES);
    }
    else
    {
        // Define child node identification number when not defined
        // Note that NodeId is unsigned, so we cast constant NOTDEFINED
        if (node->getId() == (NodeId) NOTDEFINED)
        {
            // Define identification number of child node
            NodeId child_id = 
                (getLevel() + 1) * OFFSET_CHILDNODE_ID + 
                (getId() % OFFSET_CHILDNODE_ID) * MAXNRCHILDNODES +
                child_nodes->size();

            // Set identification number for child node
            node->setId(child_id);
        }

        // Add child node at end of list of child nodes
        child_nodes->insert (child_nodes->end(),node);

	// Set parent node
	node->setParent(this);
    }
}


// Implement method to get pointer to child node with given id
Node *CompoundNode::getChildNode (NodeId id)
{
    // Compute level of requested node in simulation graph
    int l = id / OFFSET_CHILDNODE_ID;

    if (l == getLevel() + 1)
    {
        // Linear search for child node with given id
        list<Node*>::iterator n = child_nodes->begin();
        while (n != child_nodes->end())
        {
            if ((*n)->getId() == id)
            {
                return (*n);
            }
            n++;
        }

        // Child node not found
        throw Error (ERR_OUT_OF_RANGE);
        return (NULL);
    }
    else
    {
        // Recover parent node on level + 1
        CompoundNode *parent;
        NodeId parent_id;
        parent_id = (l-1) * OFFSET_CHILDNODE_ID + 
                    (id - l*OFFSET_CHILDNODE_ID) / MAXNRCHILDNODES;
        parent = (CompoundNode *) getChildNode(parent_id);
        
        // Return child node from recovered parent node
        return (parent->getChildNode(id));
    }
}


// Implement method to set pointer to center child node
void CompoundNode::setCenterChildNode (Node *node)
{
    // Set pointer to center child node
    center_child = node;
}


// Override method to update conductivity factor
void CompoundNode::updateConductFactor()
{
    // Update conductivity factor for compound node
    Node::updateConductFactor();

    // Update conductivity factor for child nodes
    list<Node*>::iterator n = child_nodes->begin();
    while (n != child_nodes->end())
    {
        // Update conductivity factor
        (*n)->updateConductFactor();
        n++;
    }
}


// Override method to update conductivities of edges for stretch
void CompoundNode::updateConductivities()
{
    // Update conductivities for compound node
    Node::updateConductivities();

    // Update conductivities for child nodes
    list<Node*>::iterator n = child_nodes->begin();
    while (n != child_nodes->end())
    {
        // Update conductivities
        (*n)->updateConductivities();
        n++;
    }
}


// Override method to update membrane current and simulation accuracy
void CompoundNode::updateMembraneCurrent (Time time)
{
    // Update membrane current and simulation accuracy for compound node
    Node::updateMembraneCurrent (time);

    // Update membrane current and simulation accuracy for child nodes
    list<Node*>::iterator n = child_nodes->begin();
    while (n != child_nodes->end())
    {
        // Update membrane current and simulation accuracy for child node
        // REMARK: membrane current for accurate nodes is already updated
        if (!(*n)->isType(ACCURATENODE))
        {
            // Update membrane current
            (*n)->updateMembraneCurrent (time);
        }

        // Next child node
        n++;
    }
}


// Override method to update currents and membrane potential (implicit)
void CompoundNode::updateCurrentsImplicit (Time time, bool bidomain)
{
    /*----------------------------------------------------------+
    | Update currents and membrane potential for compound nodes.|
    |                                                           |
    | When compound node is folded:                             |
    | 1. Update currents and membrane potential for compound    |
    |    node.                                                  |
    | 2. Set currents for child nodes.
    |                                                           |
    | When compound node is unfolded:                           |
    | 1. Update currents (and membrane potential) for compound  |
    |    nodes.                                                 |
    | 2. Update currents and membrane potential for all child   |
    |    nodes.                                                 |
    | 3. Compute weighted average potentials of child nodes.    |
    | 4. Set potentials and update time of compound node to     |
    |    weighted average potentials.                           |
    |                                                           |
    | Note that when a compound node is unfolded, the computed  |
    | node potentials are determined by the average potentials  |
    | of child nodes. The time when the node is active for the  |
    | first time is not registerered.                           |
    |                                                           |
    | Nico Kuijpers, February 6, 2004.                          |
    +----------------------------------------------------------*/

    // Update currents and membrane potential for compound node
    Node::updateCurrentsImplicit(time,bidomain);

    // Update currents and membrane potential depending on state
    if (isFolded())
    {
        // Set membrane, internal and external current for child nodes
        setCurrents(getMemCurrent(),getIntCurrent(),getExtCurrent());
    }
    else // Compound node is unfolded
    {
        // Compute weighted average potentials of child nodes
        double node_memsurface;
        double total_memsurface = 0.0;
        double av_mempot = 0.0;
        double av_intpot = 0.0;
        double av_extpot = 0.0;
        double av_new_extpot = 0.0;

        // Update currents and membrane potentials for all child nodes
        // and compute average internal, external and membrane potential
        list<Node*>::iterator n = child_nodes->begin();
        while (n != child_nodes->end())
        {
            // Update currents and membrane potential for child node
            // REMARK: State for accurate nodes is already updated
            if (!(*n)->isType(ACCURATENODE))
            {
                (*n)->updateCurrentsImplicit(time,bidomain);
            }

            // Compute weighted average potentials of child nodes
            node_memsurface = (*n)->getMembraneSurface();
            total_memsurface += node_memsurface;
            av_mempot += node_memsurface * (*n)->getMemPotential();
            av_intpot += node_memsurface * (*n)->getIntPotential();
            av_extpot += node_memsurface * (*n)->getExtPotential();
            av_new_extpot += node_memsurface * (*n)->getNewExtPotential();

            // Next child node
            n++;
        }

        // Compute weighted average potentials of child nodes
        av_mempot /= total_memsurface;
        av_intpot /= total_memsurface;
        av_extpot /= total_memsurface;
        av_new_extpot /= total_memsurface;

        // Set potentials and update time for compound node
        Node::setPotentialsTime
            (av_mempot,av_intpot,av_extpot,av_new_extpot,time);
    }
}

// Override method to update currents and membrane potential
void CompoundNode::updateCurrents (Time time)
{
    /*----------------------------------------------------------+
    | Update currents and membrane potential for compound nodes.|
    |                                                           |
    | When compound node is folded:                             |
    | 1. Update currents and membrane potential for compound    |
    |    node.                                                  |
    | 2. Set currents for child nodes.
    |                                                           |
    | When compound node is unfolded:                           |
    | 1. Update currents (and membrane potential) for compound  |
    |    nodes.                                                 |
    | 2. Update currents and membrane potential for all child   |
    |    nodes.                                                 |
    | 3. Compute weighted average potentials of child nodes.    |
    | 4. Set potentials and update time of compound node to     |
    |    weighted average potentials.                           |
    |                                                           |
    | Note that when a compound node is unfolded, the computed  |
    | node potentials are determined by the average potentials  |
    | of child nodes. The time when the node is active for the  |
    | first time is not registerered.                           |
    |                                                           |
    | Nico Kuijpers, February 6, 2004.                          |
    +----------------------------------------------------------*/

    // Update currents and membrane potential for compound node
    Node::updateCurrents(time);

    // Update currents and membrane potential depending on state
    if (isFolded())
    {
        // Set membrane, internal and external current for child nodes
        setCurrents(getMemCurrent(),getIntCurrent(),getExtCurrent());
    }
    else // Compound node is unfolded
    {
        // Compute weighted average potentials of child nodes
        double node_memsurface;
        double total_memsurface = 0.0;
        double av_mempot = 0.0;
        double av_intpot = 0.0;
        double av_extpot = 0.0;
        double av_new_extpot = 0.0;

        // Update currents and membrane potentials for all child nodes
        // and compute average internal, external and membrane potential
        list<Node*>::iterator n = child_nodes->begin();
        while (n != child_nodes->end())
        {
            // Update currents and membrane potential for child node
            // REMARK: State for accurate nodes is already updated
            if (!(*n)->isType(ACCURATENODE))
            {
                (*n)->updateCurrents(time);
            }

            // Compute weighted average potentials of child nodes
            node_memsurface = (*n)->getMembraneSurface();
            total_memsurface += node_memsurface;
            av_mempot += node_memsurface * (*n)->getMemPotential();
            av_intpot += node_memsurface * (*n)->getIntPotential();
            av_extpot += node_memsurface * (*n)->getExtPotential();
            av_new_extpot += node_memsurface * (*n)->getNewExtPotential();

            // Next child node
            n++;
        }

        // Compute weighted average potentials of child nodes
        av_mempot /= total_memsurface;
        av_intpot /= total_memsurface;
        av_extpot /= total_memsurface;
        av_new_extpot /= total_memsurface;

        // Set potentials and update time for compound node
        Node::setPotentialsTime
            (av_mempot,av_intpot,av_extpot,av_new_extpot,time);
    }
}


// Override method to update internal and external potential
void CompoundNode::updatePotentials (Time time, bool first_iteration) 
{
    /*----------------------------------------------------------+
    | Update internal and external potential for compound nodes.|
    |                                                           |
    | When compound node is folded:                             |
    | 1. Update internal and external potential for compound    |
    |    node.                                                  |
    |                                                           |
    | When compound node is unfolded:                           |
    | 1. Update internal and external potentials for all child  |
    |    nodes.                                                 |
    | 2. Compute weighted average potentials of child nodes.    |
    | 3. Set potentials and update time of compound node to     |
    |    weighted average potentials.                           |
    |                                                           |
    | Note that when a compound node is unfolded, the computed  |
    | node potentials are determined  by the average potentials |
    | of child nodes. The time when the node is active for the  |
    | first time is not registerered.                           |
    |                                                           |
    | Nico Kuijpers, July 15, 2003.                             |
    +----------------------------------------------------------*/

    // Update node potentials depending on state (folded/unfolded)
    if (isFolded())
    {
        // Update internal and external potential for compound node
        Node::updatePotentials(time,first_iteration);
    }
    else // Compound node is unfolded
    {
        // Compute weighted average potentials of child nodes
        double node_memsurface;
        double total_memsurface = 0.0;
        double av_mempot = 0.0;
        double av_intpot = 0.0;
        double av_extpot = 0.0;
        double av_new_extpot = 0.0;

        // Update potentials for all child nodes and compute average
        list<Node*>::iterator n = child_nodes->begin();
        while (n != child_nodes->end())
        {
            // Update potentials for child node
            // REMARK: State for accurate nodes is already updated
            if (!(*n)->isType(ACCURATENODE))
            {
                (*n)->updatePotentials(time,first_iteration);
            }

            // Compute weighted average potentials of child nodes
            node_memsurface = (*n)->getMembraneSurface();
            total_memsurface += node_memsurface;
            av_mempot += node_memsurface * (*n)->getMemPotential();
            av_intpot += node_memsurface * (*n)->getIntPotential();
            av_extpot += node_memsurface * (*n)->getExtPotential();
            av_new_extpot += node_memsurface * (*n)->getNewExtPotential();

            // Next child node
            n++;
        }

        // Compute weighted average potentials of child nodes
        av_mempot /= total_memsurface;
        av_intpot /= total_memsurface;
        av_extpot /= total_memsurface;
        av_new_extpot /= total_memsurface;

        // Set potentials and update time for compound node
        Node::setPotentialsTime 
            (av_mempot,av_intpot,av_extpot,av_new_extpot,time);
    }
}


// Override method to defibrillate
void CompoundNode::defibrillate (double potential)
{
    // Defibrillate compound node
    Node::defibrillate(potential);

    // Defibrillate all child nodes
    list<Node*>::iterator n = child_nodes->begin();
    while (n != child_nodes->end())
    {
        (*n)->defibrillate(potential);
        n++;
    }
}


// Override method to exchange potentials in between two iterations
void CompoundNode::exchangePotentials (Communicator *comm, bool bidomain)
{
    // Set potentials and last update time for child nodes depending on state
    setPotentialsTime(mempot,intpot,extpot,new_extpot,getLastUpdateTime());

    // Exchange potentials for compound node
    Node::exchangePotentials(comm,bidomain);

    // Exchange potentials for child nodes
    list<Node*>::iterator n = child_nodes->begin();
    while (n != child_nodes->end())
    {
        (*n)->exchangePotentials(comm,bidomain);
        n++;
    }
}


// Override method to shift internal and external potential
void CompoundNode::shiftPotentials (Communicator *comm, double shift)
{
    // Shift internal and external potential for compound node
    Node::shiftPotentials(comm,shift);

    // Shift internal and external potential for child nodes
    list<Node*>::iterator n = child_nodes->begin();
    while (n != child_nodes->end())
    {
        (*n)->shiftPotentials(comm,shift);
        n++;
    }
}


// Override method to update error
void CompoundNode::updateError()
{
    // Update error for compound node
    Node::updateError();

    // Update error for child nodes
    list<Node*>::iterator n = child_nodes->begin();
    while (n != child_nodes->end())
    {
        (*n)->updateError();
        n++;
    }
}


// Override method to compute weighted average of internal potential
double CompoundNode::averageInternalPotential() const
{
    /*-----------------------------------------------------+
    | Compute average of internal potential using membrane |
    | surface as weight.                                   |
    +-----------------------------------------------------*/

    // Declarations
    double total_intpot;
    double average_intpot;
    double total_memsurface;
    double node_memsurface;

    // Compute total internal potential
    list<Node*>::iterator n = child_nodes->begin();
    total_intpot = 0.0;
    total_memsurface = 0.0;
    while (n != child_nodes->end())
    {
        // Add membrane surface of child node to total membrane surface
        node_memsurface = (*n)->getMembraneSurface();
        total_memsurface += node_memsurface;

        // Add total internal potential of child  node
        total_intpot += node_memsurface * (*n)->averageInternalPotential();

        // Next child node
        n++;
    }

    // Compute weighted average of internal potential
    if (total_memsurface != 0)
    {
        average_intpot = total_intpot / total_memsurface;
    }
    else
    {
        average_intpot = total_intpot;
    }

    // Return weighted average of internal potential
    return (average_intpot);
}


// Override method to compute weighted average of external potential
double CompoundNode::averageExternalPotential() const
{
    /*-----------------------------------------------------+
    | Compute average of external potential using membrane |
    | surface as weight.                                   |
    +-----------------------------------------------------*/

    // Declarations
    double total_extpot;
    double average_extpot;
    double total_memsurface;
    double node_memsurface;

    // Compute total external potential
    list<Node*>::iterator n = child_nodes->begin();
    total_extpot = 0.0;
    total_memsurface = 0.0;
    while (n != child_nodes->end())
    {
        // Add membrane surface of child node to total membrane surface
        node_memsurface = (*n)->getMembraneSurface();
        total_memsurface += node_memsurface;

        // Add total external potential of child node
        total_extpot += node_memsurface * (*n)->averageExternalPotential();

        // Next child node
        n++;
    }

    // Compute weighted average of external potential
    if (total_memsurface != 0)
    {
        average_extpot = total_extpot / total_memsurface;
    }
    else
    {
        average_extpot = total_extpot;
    }

    // Return weighted average of external potential
    return (average_extpot);
}


// Override method to compute total internal and external current
double CompoundNode::totalCurrent() const
{
    if (isFolded())
    {
        // Compute total internal and external current for compound node
        return (Node::totalCurrent());
    }
    else
    {
        // Compute total internal and external current of child nodes
        list<Node*>::iterator n = child_nodes->begin();
        double total_current = 0.0;
        while (n != child_nodes->end())
        {
            // Add total current of child node
            total_current += (*n)->totalCurrent();
            n++;
        }

        // Return total internal and external current
        return (total_current);
    }
}


// Implement method to check whether node covers a certain position on display
bool CompoundNode::onPosition (int x, int y)
{
    // Check whether position (x,y) is covered by node
    if ( (displayscale * (posx - 0.5 * ref_length) <= x) && 
         (x < displayscale * (posx + 0.5 * ref_length)) &&
         (displayscale * (posy - 0.5 * width)  <= y) && 
         (y < displayscale * (posy + 0.5 * width)) )
    {
        // Compound node covers position (x,y)
        return (true);
    }
    else
    {
        // Compound node does not cover position (x,y)
        return (false);
    }
}


// Implement method to draw node on display
void CompoundNode::drawNode (Display *display, int color)
{
    // Declarations
    int bx, by, bw, bh;

    // Determine position and dimensions of box
    bx = (int) floor(displayscale * (posx - 0.5 * ref_length)); // x-position
    by = (int) floor(displayscale * (posy - 0.5 * width));      // y-position
    bw = (int) ceil(displayscale * ref_length);                 // length
    bh = (int) ceil(displayscale * width);                      // width

    // Draw (filled) box on display
    CALL(display->drawBox(bx,by,bw,bh,color,true),ERR_FUNCERROR);
}
 

// Override method to draw state on display
void CompoundNode::drawState (Display *display) 
{
    // Declarations
    int bx, by, bw, bh;

    // Determine position and dimensions of rectangle
    bx = (int) floor(displayscale * (posx - 0.5 * ref_length)); // x-position
    by = (int) floor(displayscale * (posy - 0.5 * width));      // y-position
    bw = (int) ceil(displayscale * ref_length);                 // length
    bh = (int) ceil(displayscale * width);                      // width

    if (isFolded())
    {
        // Draw state of compound node on display
        Node::drawState (display);

        // Draw black rectangle around compound node
        CALL (display->drawBox(bx,by,bw,bh,BLACK,false),ERR_FUNCERROR);
    }
    else
    {
        // Draw state of child nodes on display
        list<Node*>::iterator n = child_nodes->begin();
        while (n != child_nodes->end())
        {
            (*n)->drawState (display);
            n++;
        }

        // Draw white rectangle around compound node
        CALL (display->drawBox(bx,by,bw,bh,WHITE,false),ERR_FUNCERROR);
    }
}


// Override method to draw membrane potential on display
void CompoundNode::drawMemPotential (Display *display)
{
    if (isFolded())
    {
        // Draw membrane potential of compound node on display
        Node::drawMemPotential (display);
    }
    else
    {
        // Draw membrane potential of child nodes on display
        list<Node*>::iterator n = child_nodes->begin();
        while (n != child_nodes->end())
        {
            (*n)->drawMemPotential (display);
            n++;
        }
    }
}


// Override method to draw internal potential on display
void CompoundNode::drawIntPotential (Display *display)
{
    if (isFolded())
    {
        // Draw internal potential of compound node on display
        Node::drawIntPotential (display);
    }
    else
    {
        // Draw internal potential of child nodes on display
        list<Node*>::iterator n = child_nodes->begin();
        while (n != child_nodes->end())
        {
            (*n)->drawIntPotential (display);
            n++;
        }
    }
}


// Override method to draw external potential on display
void CompoundNode::drawExtPotential (Display *display)
{
    if (isFolded())
    {
        // Draw external potential of compound node on display
        Node::drawExtPotential (display);
    }
    else
    {
        // Draw external potential of child nodes on display
        list<Node*>::iterator n = child_nodes->begin();
        while (n != child_nodes->end())
        {
            (*n)->drawExtPotential (display);
            n++;
        }
    }
}


// Override method to draw membrane current on display
void CompoundNode::drawMemCurrent (Display *display)
{
    if (isFolded())
    {
        // Draw membrane current of compound node on display
        Node::drawMemCurrent (display);
    }
    else
    {
        // Draw membrane current of child nodes on display
        list<Node*>::iterator n = child_nodes->begin();
        while (n != child_nodes->end())
        {
            (*n)->drawMemCurrent (display);
            n++;
        }
    }
}


// Override method to draw internal current on display
void CompoundNode::drawIntCurrent (Display *display)
{
    if (isFolded())
    {
        // Draw internal current of compound node on display
        Node::drawIntCurrent (display);
    }
    else
    {
        // Draw internal current of child nodes on display
        list<Node*>::iterator n = child_nodes->begin();
        while (n != child_nodes->end())
        {
            (*n)->drawIntCurrent (display);
            n++;
        }
    }
}


// Override method to draw external current on display
void CompoundNode::drawExtCurrent (Display *display)
{
    if (isFolded())
    {
        // Draw external current of compound node on display
        Node::drawExtCurrent (display);
    }
    else
    {
        // Draw external current of child nodes on display
        list<Node*>::iterator n = child_nodes->begin();
        while (n != child_nodes->end())
        {
            (*n)->drawExtCurrent (display);
            n++;
        }
    }
}


// Override method to draw force on display
void CompoundNode::drawForce (Display *display)
{
    if (isFolded())
    {
        // Draw force of compound node on display
        Node::drawForce (display);
    }
    else
    {
        // Draw force of child nodes on display
        list<Node*>::iterator n = child_nodes->begin();
        while (n != child_nodes->end())
        {
            (*n)->drawForce (display);
            n++;
        }
    }
}


// Override method to draw stretch on display
void CompoundNode::drawStretch (Display *display)
{
    if (isFolded())
    {
        // Draw stretch of compound node on display
        Node::drawStretch (display);
    }
    else
    {
        // Draw stretch of child nodes on display
        list<Node*>::iterator n = child_nodes->begin();
        while (n != child_nodes->end())
        {
            (*n)->drawStretch (display);
            n++;
        }
    }
}


// Override method to draw sarcomere length on display
void CompoundNode::drawSarcomereLength (Display *display)
{
    if (isFolded())
    {
        // Draw sarcomere length of compound node on display
        Node::drawSarcomereLength (display);
    }
    else
    {
        // Draw sarcomere length of child nodes on display
        list<Node*>::iterator n = child_nodes->begin();
        while (n != child_nodes->end())
        {
            (*n)->drawSarcomereLength (display);
            n++;
        }
    }
}


// Override method to draw calcium concentration on display
void CompoundNode::drawCalciumConcentration (Display *display)
{
    if (isFolded())
    {
        // Draw calcium concentration of compound node on display
        Node::drawCalciumConcentration (display);
    }
    else
    {
        // Draw calcium concentration of child nodes on display
        list<Node*>::iterator n = child_nodes->begin();
        while (n != child_nodes->end())
        {
            (*n)->drawCalciumConcentration (display);
            n++;
        }
    }
}


// Override method to draw configuration type on display
void CompoundNode::drawConfig (Display *display)
{
    // Draw configuration type of child nodes on display
    list<Node*>::iterator n = child_nodes->begin();
    while (n != child_nodes->end())
    {
        (*n)->drawConfig (display);
        n++;
    }
}


// Override method to draw accuracy on display
void CompoundNode::drawAccuracy (Display *display)
{
    if (isFolded())
    {
        // Draw accuracy of compound node on display
        Node::drawAccuracy (display);
    }
    else
    {
        // Draw accuracy of child nodes on display
        list<Node*>::iterator n = child_nodes->begin();
        while (n != child_nodes->end())
        {
            (*n)->drawAccuracy (display);
            n++;
        }
    }
}


// Override method to draw activation time on display
void CompoundNode::drawActive (Display *display)
{
    // Draw activation times of child nodes on display
    list<Node*>::iterator n = child_nodes->begin();
    while (n != child_nodes->end())
    {
        (*n)->drawActive (display);
        n++;
    }
}


// Override method to draw action potential front on display
void CompoundNode::drawApFront (Display *display)
{
    if (isFolded())
    {
        // Child nodes do not belong to any action potential front
        Node::drawApFront (display);
    }
    else
    {
        // Draw action potential front of child nodes on display
        list<Node*>::iterator n = child_nodes->begin();
        while (n != child_nodes->end())
        {
            (*n)->drawApFront (display);
            n++;
        }
    }
}


// Override method to draw schedule set on display
void CompoundNode::drawScheduleSet (Display *display)
{
    if (isFolded())
    {
        // Child nodes belong to the same schedule set
        Node::drawScheduleSet (display);
    }
    else
    {
        // Draw schedule set of child nodes on display
        list<Node*>::iterator n = child_nodes->begin();
        while (n != child_nodes->end())
        {
            (*n)->drawScheduleSet (display);
            n++;
        }
    }
}


// Override method to write node information to file
void CompoundNode::writeInfo (ostream *file) 
{
    // Compound node
    *file << "% Compound node\n";
    *file << "% Number of child nodes: " << child_nodes->size() << "\n";

    // Write default node information to file
    Node::writeInfo (file);

    // Write data specific for compound nodes to file
    *file << "% Position (x,y,z)     : ";
    *file << "(" << posx << "," << posy << "," << posz << ")\n";
    *file << "% Dimensions (l,w,h)   : ";
    *file << "(" << ref_length << "," << width << "," << height << ")\n";
}


// Override method to write node postion to to file
void CompoundNode::writePosition (ostream *file)
{
    // Write position of child nodes to file
    list<Node*>::iterator n = child_nodes->begin();
    while (n != child_nodes->end())
    {
        (*n)->writePosition (file);
        n++;
    }
}


// Override method to write activation times of node to file
void CompoundNode::writeActive (ostream *file) 
{
    /*-------------------------------------------------------+
    |  The activation time for compound nodes is usually     |
    |  not defined. Therefore only the activation times for  |
    |  for child nodes on the lowest level of the simulation |
    |  graph are written to file.                            |
    |                                                        |
    |  Nico Kuijpers, August 27, 2002.                       |
    +-------------------------------------------------------*/

    // Write activation times of child nodes to file
    list<Node*>::iterator n = child_nodes->begin();
    while (n != child_nodes->end())
    {
        (*n)->writeActive (file);
        n++;
    }
}


// Override method to write state of node to file
void CompoundNode::writeState (ostream *file) 
{
    /*----------------------------------------
    if (isFolded())
    {
        *file << "% Compound node folded\n";
    }
    else
    {
        *file << "% Compound node unfolded\n";
    }
    ----------------------------------------*/

    // Write state of compound node to file
    Node::writeState (file);

    /*----------------------------------------
    // Write state of child nodes to file
    list<Node*>::iterator n = child_nodes->begin();
    while (n != child_nodes->end())
    {
        (*n)->writeState (file);
        n++;
    }
    ----------------------------------------*/
}


// Override method to write entire node/membrane state to log file
void CompoundNode::writeLogFile (ostream *file)
{
    // Write entire node/membrane state of compound node to file
    Node::writeLogFile (file);

    // Write level, nr high and nr medium accuracy childs to file
    *file << level << "\t" << nr_high_accuracy_childs << "\t";
    *file << nr_medium_accuracy_childs << "\n";

    // Write folded/unfolded to file
    if (isFolded())
    {
        // folded: write string "folded"
        *file << "folded\n";
    }
    else
    {
        // unfolded: write string "unfolded"
        *file << "unfolded\n";
    }

    // Write entire node/membrane state of child nodes to file
    list<Node*>::iterator n = child_nodes->begin();
    while (n != child_nodes->end())
    {
        (*n)->writeLogFile (file);
        n++;
    }
}


// Override method to read entire node/membrane state from log file
void CompoundNode::readLogFile (Scanner *scanner)
{
    // Read entire node/membrane state of compound node from file
    Node::readLogFile (scanner);

    // Read level, nr high and nr medium accuracy childs from file
    level = scanner->expectInt();
    nr_high_accuracy_childs = scanner->expectInt();
    nr_medium_accuracy_childs = scanner->expectInt();

    // Read folded/unfolded from log file
    string f = scanner->expectString();
    if (f == "folded")
    {
        // Compound node is folded
        folded = true;
    }
    else
    {
        // Compound node is unfolded
        folded = false;
    }

    // Read entire node/membrane state of child nodes from file
    list<Node*>::iterator n = child_nodes->begin();
    while (n != child_nodes->end())
    {
        (*n)->readLogFile (scanner);
        n++;
    }
}


// Override method to print contents on screen
void CompoundNode::print () 
{
    // Print contents of compound node
    Node::print();

    // Print whether compound node is folded or unfolded
    cout << "State of compound node : ";
    if (isFolded())
    {
        cout << "folded\n";
    }
    else
    {
        cout << "unfolded\n";
    }

    // Print number of child nodes
    cout << "Number of child nodes  : " << child_nodes->size() << "\n";

    // Print number of high accuracy child nodes
    cout << "High accuracy childs   : " << nr_high_accuracy_childs << "\n";

    // Print number of medium accuracy child nodes
    cout << "Medium accuracy childs : " << nr_medium_accuracy_childs << "\n";
}


// Private method to update state of compound node
void CompoundNode::updateState()
{
    /*---------------------------------------------------------+
    |  Accuracy Invariant for compound nodes:                  |
    |  1. nr_high_accuracy_childs > 0 ==>                      |
    |             accuracy == HIGACCURACY                      |
    |  2. nr_high_accuracy_childs == 0 and                     |
    |     nr_medium_accuracy_childs > 0 ==>                    |
    |             accuracy == MEDIUMACCURACY                   |
    |  3. nr_high_accuracy_childs == 0 and                     |
    |     nr_medium_accuracy_childs == 0 ==>                   |
    |             accuracy == LOWACCURACY                      |
    |  4. MEDIUMACCURACY <= accuracy < HIGHACCURACY ==>        |
    |         node (or parent node) is registered as           |
    |         medium accuracy node                             |
    |  5. accuracy >= HIGHACCURACY ==>                         |
    |         node (or parent node) is registered as           |
    |         high accuracy node                               |
    |  6. folded == (level == 0 and accuracy < MEDIUMACCURACY  |
    |                           and Vmem < -75 mV)             |
    |            or (level == 1 and accuracy < MEDIUMACCURACY) |
    |            or (level == 2 and accuracy < HIGHACCURACY)   |
    |     and depends on the number of levels in the           |
    |     hierarchical simulation graph.                       |
    +---------------------------------------------------------*/

    // Determine whether compound node should be folded
    switch (getLevel() + (MAXNRLEVELS - 1 - getLowestLevel()))
    {
        case 0:
            // Folded when low accuracy is required and
            // membrane potential is lower than -75 mV
            // Prevent too much switching between folded and unfolded
            // when membrane potential is approximately -75 mV
            if (!isFolded() && getAccuracy() < MEDIUMACCURACY && 
                mempot < LOWMEMPOT-0.5)
            {
                fold();
            }
            else
            {
                if (isFolded() && (getAccuracy() >= MEDIUMACCURACY || 
                                   mempot > LOWMEMPOT+0.5))
                {
                    unfold();
                }
            }
            break;
        case 1:
            // Folded when low accuracy is required
            if (getAccuracy() < MEDIUMACCURACY)
            {
                fold();
            }
            else
            {
                unfold();
            }
            break;
        case 2:
            // Folded when either low or medium accuracy is required
            if (getAccuracy() < HIGHACCURACY)
            {
                fold();
            }
            else
            {
                unfold();
            }
            break;
        default:
            // Wrong level for compound node
            cerr << "WARNING: wrong level for compound node ";
            cerr << getId() << "!\n";
            break;
    }
}


// Override method to set accuracy level
void CompoundNode::setAccuracy (int new_accuracy, Time time)
{
    // Update accuracy level only if new accuracy is larger than
    // current accuracy
    if (new_accuracy > getAccuracy())
    {
        // Update accuracy level and schedule node
        updateAccuracy(new_accuracy,time);

        // Update state of compound node
        updateState();

        // Notify child nodes when high accuracy is required
        if (new_accuracy >= HIGHACCURACY)
        {
            // High accuracy level for all child nodes
            list<Node*>::iterator n = child_nodes->begin();
            while (n != child_nodes->end())
            {
                (*n)->setAccuracy(HIGHACCURACY,time);
                n++;
            }
        }
                
        // Notify adjacent nodes when high accuracy is required
        if (new_accuracy > HIGHACCURACY)
        {
            // Send accuracy notification to adjacent nodes
            int adj_accuracy = min(new_accuracy-1,COMPOUNDMAXACCURACY-1);
            list<Node*>::iterator n = getAdjacentNodes()->begin();
            while (n != getAdjacentNodes()->end())
            {
                (*n)->setAccuracy(adj_accuracy,time);
                n++;
            }
        }
    }
}


// Override method to try to reset accuracy level to membrane accuracy
void CompoundNode::resetAccuracy (Time time)
{
    // Check if high accuracy is required
    if (getAccuracy() >= HIGHACCURACY && nr_high_accuracy_childs == 0)
    {
        // Try to reset accuracy level to membrane accuracy
        Node::resetAccuracy(time);
    }

    // Check if medium accuracy is required
    if (getAccuracy() >= MEDIUMACCURACY && 
        nr_high_accuracy_childs == 0 && nr_medium_accuracy_childs == 0)
    {
        // Try to reset accuracy level to membrane accuracy
        Node::resetAccuracy(time);
    }

    // Update state of compound node
    updateState();
}


// Method to increase number of high accuracy child nodes
void CompoundNode::incNrHighAccuracyChilds (Time time)
{
    // Increase number of high accuracy child nodes
    nr_high_accuracy_childs++;

    // High simulation accuracy required
    updateAccuracy(HIGHACCURACY,time);

    // Update state of compound node
    updateState();
}

   
// Method to decrease number of high accuracy child nodes
void CompoundNode::decNrHighAccuracyChilds (Time time)
{
    // Decrease number of high accuracy child nodes
    nr_high_accuracy_childs--;

    // Check simulation accuracy and state (folded/unfolded)
    if (nr_high_accuracy_childs == 0 && nr_medium_accuracy_childs > 0)
    {
        // Medium simulation accuracy required
        updateAccuracy(MEDIUMACCURACY,time);

        // Update state of compound node
        updateState();
    }
}
   

// Method to increase number of medium accuracy child nodes
void CompoundNode::incNrMediumAccuracyChilds (Time time)
{
    // Increase number of medium accuracy child nodes
    nr_medium_accuracy_childs++;

    // Check simulation accuracy and state (folded/unfolded)
    if (nr_high_accuracy_childs == 0 && nr_medium_accuracy_childs > 0)
    {
        // Medium simulation accuracy required
        updateAccuracy(MEDIUMACCURACY,time);

        // Update state of compound node
        updateState();
    }
}
   

// Method to decrease number of medium accuracy child nodes
void CompoundNode::decNrMediumAccuracyChilds (Time time)
{
    // Decrease number of medium accuracy child nodes
    nr_medium_accuracy_childs--;

    // Check simulation accuracy and state (folded/unfolded)
    if (nr_high_accuracy_childs == 0 && nr_medium_accuracy_childs == 0)
    {
        // Low simulation accuracy required
        updateAccuracy(LOWACCURACY,time);

        // Update state of compound node
        updateState();
    }
}


// Private method to fold compound node
void CompoundNode::fold()
{
    // Check state
    if (!isFolded())
    {
        // Copy membrane state from center child node
        if (center_child != NULL)
        {
            // Copy membrane state from center child node
            (getMembrane())->copyState(center_child->getMembrane());
        }

        // Change state to folded
        folded = true;
    }
}


// Private method to unfold compound node
void CompoundNode::unfold()
{
    // Check state
    if (isFolded())
    {
        // Change state to unfolded
        folded = false;
    }
}

