#include <iostream>
#include <cmath>
#include <list>
#include "settings.h"
#include "error.h"
#include "edge.h"
#include "scanner.h"
#include "scheduler.h"
#include "lookuptablemanager.h"
#include "node.h"
#include "compoundnode.h"
#include "membrane.h"
#include "membranehumanatriumacc.h"
#include "membranesinus.h"
#include "mechanics.h"
#include "communicator.h"

/*---------------------------------------------------------------+
| Class: Node                                                    |
| Base class for nodes.                                          |
|                                                                |
| Nico Kuijpers, November 6, 2000                                |
| Eindhoven University of Technology                             |
|                                                                |
| Updated for event driven simulation.                           |
| Nico Kuijpers, July 5, 2001                                    |
|                                                                |
| Simulation scheme for long time steps implemented.             |
| Methods setAccuracy() and resetAccuracy() adapted.             |
| New method updateAccuracy().                                   |
| Nico Kuijpers, 2 August, 2002                                  |
|                                                                |
| Type of node identification number changed to NodeId.          |
| Methods setLevel() and getLevel() implemented.                 |
| Nico Kuijpers, 5 August 2002                                   |
|                                                                |
| Wake-up call mechanism implemented for stimulation nodes.      |
| Nico Kuijpers, 7 August 2002                                   |
|                                                                |
| Methods setStretchMembrane(), setSarcomereLengthMembrane()     |
| and setStretchMechanics() implemented.                         |
| Nico Kuijpers, 31 January 2007                                 |
|                                                                |
| Write total work and total active work in unit kW/m3           |
| Nico Kuijpers, 13 March 2007                                   |
|                                                                |
| Crank-Nicolson scheme updated                                  |
| Nico Kuijpers, 13 April 2007                                   |
|                                                                |
| Error computation for stop criterion updated                   |
| Nico Kuijpers, 1 May 2007                                      |
|                                                                |
| Methods setHeight and setThickness implemented                 |
| Nico Kuijpers, Roel Rijken, 10 May 2007                        |
|                                                                |
| Stimulation nodes A, B, and C                                  |
| Nico Kuijpers, 11 May 2007                                     |
|                                                                |
| Parameter maxdiffvmem as stop criterion for implicit methods   |
| Nico Kuijpers, May 30, 2007                                    |
|                                                                |
| Write cell type to state file and activation file              |
| Nico Kuijpers, November 24, 2010                               |
+---------------------------------------------------------------*/


// Definition of membrane capacitance (microF/cm2)
double Node::memcap = MEMBRANECAPACITANCE;

// Definition of maximum error, average error, total error  and error counter
double Node::maxerror = 0.0;
double Node::avererror = 0.0;
double Node::totalerror = 0.0;
int Node::errorcounter = 0;

// Definition of tolerance for maximum and average error (iterative methods)
double Node::maxtolerance = MAXTOLERANCE;
double Node::avertolerance = AVERTOLERANCE;

// Definition of maximum difference in Vmem (implicit methods)
double Node::maxdiffvmem = MAXDIFFVMEM;

// Definition of alpha (Conjugate Gradient Method)
double Node::alpha = 0.0;
double Node::alpha_nominator = 0.0;
double Node::alpha_denominator = 0.0;

// Definition of beta (Conjugate Gradient Method)
double Node::beta = 0.0;
double Node::beta_nominator = 0.0;
double Node::beta_denominator = 0.0;

// Definition of static reference to scheduler
Scheduler *Node::scheduler = NULL;

// Definition of Jacobi iteration factor
double Node::iterfactor = ITERFACTOR;

// Definition of membrane current factor
double Node::memcurfactor = MEMCURFACTOR;

// Definition of lowest level in hierarchical simulation graph
int Node::lowest_level = 0;

// Definition of maximum simulation time step (milliseconds) for lowest level
double Node::deltaTmax_lowest_level = 0.001*SMALLTIMESTEP;

// Definition of counter for large time step update scheme
int Node::counter_large_update = 0;

// Definition of counter for small time step update scheme
int Node::counter_small_update = 0;

// Definition of display dimensions
int Node::displaywidth = 0;
int Node::displayheight = 0;

// Definition of display offset
int Node::displayoffsetx = 0;
int Node::displayoffsety = 0;

// Definition of display scale to convert cm to pixels
double Node::displayscale = DISPLAYSCALE;


// Constructor
Node::Node() 
{
    // Default initialization
    initialize();
}


// Destructor
Node::~Node() 
{
    // Destroy membrane behaviour
    if (isLocal() && membrane != NULL)
    {
        // Only destroy membrane when local
        delete membrane;
    }
    membrane = NULL;

    // Destroy mechanical behaviour
    if (isLocal() && mechanics != NULL)
    {
        // Only destroy mechanical behaviour when local
        delete mechanics;
    }
    mechanics = NULL;

    // Destroy list of adjacent nodes
    delete adj_nodes;

    // Destroy list of adjacent edges
    delete adj_edges;
}


// Protected method for default initialization
// This method should be called by constructors only
void Node::initialize()
{
    // Initialize node id 
    // Node id must be unsigned, so we cast the constant NOTDEFINED
    node_id = (NodeId) NOTDEFINED;

    // Initialize type of node as default
    type = NODE;

    // Initialize position
    setPosition(0.0,0.0,0.0);

    // Initialize dimensions
    setDimensions(1.0,1.0,1.0);

    // Initialize layer in simulation graph
    layer = 0;

    // Initialize last update time
    lastupdate = DEFSTARTTIME;

    // Initialize activation time
    activationtime = NOTDEFINED;

    // Initialize x-position at time of activation
    activationxpos = posx;

    // Initialize currents
    memcur = INITMEMCUR;
    intcur = INITINTCUR;
    extcur = INITEXTCUR;

    // Initialize potentials
    mempot = INITMEMPOT;
    intpot = INITINTPOT;
    extpot = INITEXTPOT;

    // Initialize new external potential
    new_extpot = INITEXTPOT;

    // Initialize help variable to estimate external potential
    help_mempot = 0.0;

    // Initialize conductivity factor
    conductfactor = CONDUCTFACTOR;

    // Initialize residue (Conjugate Gradient Method)
    residue = 0.0;

    // Initialize search direction (Conjugate Gradient Method)
    direction = 0.0;

    // Initialize membrane surface
    memsurface = MEMBRANESURFACE;

    // Initialize accuracy level
    accuracy = MINACCURACY;

    // Initialize time when node registered as high accuracy node
    accuratetime = NOTDEFINED;

    // Initialize action potential front to which node belongs
    ap_front = NOTDEFINED;

    // Initialize membrane potential during former iteration
    old_mempot = INITMEMPOT;

    // Initialize time step for implicit scheme (milliseconds, implicit scheme)
    deltaTimplicit = 0.0;

    // Keep track of maximum difference in membrane potential
    max_diff_mempot = 0.0; // Maximum difference in membrane potential
    max_mempot      = 0.0; // Membrane potential when maximum diff occurred

    // Parallel implementation
    local      = true;            // Node state will be updated locally
    procid     = NOTDEFINED;      // Processor id of this node is not defined
    subscribed = NOSUBSCRIPTIONS; // No neighbour processors subscribed

    // Initially no membrane behaviour
    membrane = NULL;

    // Initially no mechanical behaviour
    mechanics = NULL;

    // Initially no parent node
    parent = NULL;

    // Create list of adjacent nodes
    adj_nodes = new list<Node*>();

    // Create list of adjacent edges
    adj_edges = new list<Edge*>();
}


// Method to set node id
void Node::setId (NodeId id)
{
    // Consistency check
    if (id < MAX_NODE_ID)
    {
        node_id = id;
    }
    else
    {
        // Identification number too large
        cerr << "WARNING: Too large identification number " << id;
        cerr << " for node!\n";
        node_id = (NodeId) MAX_NODE_ID;
    }
}


// Method to set pointer to membrane behaviour
void Node::setMembrane (Membrane *mem)
{
    // Consistency check
    if (mem == NULL)
    {
        throw Error (ERR_NOTINITIALIZED);
    }

    // Set pointer to membrane behaviour
    membrane = mem;
}


// Method to set pointer to mechanical  behaviour
void Node::setMechanics (Mechanics *mech)
{
    // Consistency check
    if (mech == NULL)
    {
        throw Error (ERR_NOTINITIALIZED);
    }

    // Set pointer to mechanical behaviour
    mechanics = mech;
}


// Method to set action potential front
void Node::setApFront (int af)
{
    // Set action potential front to which node belongs
    ap_front = af;
}


// Virtual method to reset action potential front
void Node::resetApFront()
{
    // reset action potential front
    ap_front = NOTDEFINED;
}


// Virtual method to reset activation time
void Node::resetActivationTime()
{
    // Reset activation time
    activationtime = NOTDEFINED;

    // Reset x-position at time of activation
    activationxpos = posx;

    // Reset maximum difference in membrane potential
    max_diff_mempot = 0.0; // Maximum difference in membrane potential
    max_mempot      = 0.0; // Membrane potential when maximum diff occurred
}


// Virtual method to set look-up table manager for membrane behaviour
void Node::setLookupTableManager (LookupTableManager *lutman)
{
    // Set look-up table manager when node is simulated locally 
    // and membrane behaviour exists
    if (isLocal() && membrane != NULL)
    {
        // Set look-up table manager for membrane behaviour
        CALL (membrane->setLookupTableManager(lutman),ERR_FUNCERROR);
    }
}


// Method to set position of node
void Node::setPosition (double x, double y, double z)
{
    posx = x;
    posy = y;
    posz = z;
}


// Method to compute distance to other node
double Node::getDistance (Node *node) const
{
   // Compute Euclidean distance between the two nodes
   double dist;
   dist = (posx - node->posx) * (posx - node->posx)
        + (posy - node->posy) * (posy - node->posy)
        + (posz - node->posz) * (posz - node->posz);

   // Return Euclidean distance
   return (sqrt(dist));
}


// Method to compute area between this node and two other nodes
double Node::getArea (Node *node1, Node *node2) const
{
   /*------------------------------------------------------+
   |  For the algorithm used in this method we refer to    |
   |  http://geometryalgorithms.com/Archive/algorithm_0101 |
   |                                                       |
   |  Nico Kuijpers, 23 December 2003                      |
   +------------------------------------------------------*/
   // Declarations
   double a, b, c, s, area;

   // Compute the lengths of the three sides of the triangle
   a = getDistance(node1);
   b = node1->getDistance(node2);
   c = getDistance(node2);

   // Compute the semiperimeter of the triangle
   s = 0.5 * (a + b + c);

   // Compute the area of the triangle
   area = sqrt(s * (s - a) * (s - b) * (s - c));

   // Return the area of the triangle
   return (area);
}


// Method to set dimensions of node
void Node::setDimensions (double l, double w, double h)
{
    ref_length = l;
    width      = w;
    height     = h;
}


// Method to set height
void Node::setHeight (double h)
{
    height = h;
}


// Method to set thickness
void Node::setThickness (double tn)
{
    thickness = tn;
}


// Method to set layer in simulation graph
void Node::setLayer (int lay)
{
    // Set layer in simulation graph
    layer = lay;
}


// Virtual method to set level in hierarchical simulation graph
void Node::setLevel (int lev)
{
    // Set lowest level in hierarchical simulation graph
    // Static int lowest_level represents the level of all
    // non-compound nodes in the simulation graph
    lowest_level = lev;
}


// Virtual method to set maximum simulation time step (milliseconds)
void Node::setDeltaTmax (double dt_max)
{
    // Set maximum simulation time step (milliseconds) for lowest level
    // Static double deltaTmax_lowest_level represents the
    // maximum simulation time step for all non-compound nodes 
    // in the simulation graph
    deltaTmax_lowest_level = dt_max;
}


// Method to set type of node
void Node::setType (NodeType tp)
{
    // Consistency check
    if (tp != NODE && tp != STIMNODEA && tp != STIMNODEB && 
        tp != STIMNODEC && tp != SEMIDEADNODE && tp != FULLDEADNODE &&
        tp != REFRACNODE && tp != REENTRYNODE && tp != MONITORNODE &&
        tp != SINUSNODE && tp != ACCURATENODE && tp != ANODALNODE && 
        tp != CATHODALNODE)
    {
        // Wrong type
        throw Error (ERR_OUT_OF_RANGE);
    }
    else
    {
        // Set type for node (use bitwise OR to set bit)
        type |= tp;
    }

    // Disconnect semi-dead or full-dead node from adjacent nodes
    if (tp == SEMIDEADNODE || tp == FULLDEADNODE)
    {
        // Set conductivities of adjacent edges to zero
        list<Edge*>::iterator e = adj_edges->begin();
        while (e != adj_edges->end())
        {
            // Set internal conductivities to zero
            (*e)->setIntConduct(0.0);

            // Set external conductivities to zero for full-dead node
            if (tp == FULLDEADNODE)
            {
                (*e)->setExtConduct(0.0);
            }

            // Next adjacent edge
            e++;
        }
    }

    // Set type for membrane when node is simulated locally and
    // membrane behaviour exists
    if (isLocal() && membrane != NULL)
    {
        // Replace membrane behaviour for accurate nodes
        if (tp == ACCURATENODE)
        {
            // Consistency check: accurate node must be at lowest level
            if (getLevel() == lowest_level)
            {
                // Consistency check: accurate node cannot be center node
                if (parent != NULL) 
                {
                    if (parent->getCenterChildNode() != this)
                    {
                        // Replace current membrane by accurate membrane
                        MembraneHumanAtriumAcc *acc_membrane;
                        acc_membrane = new MembraneHumanAtriumAcc();
                        acc_membrane->copyState(membrane);
                        delete membrane;
                        membrane = acc_membrane;

                        // Set type of node
                        membrane->setType(tp);

                        // Register node as accurate node
                        scheduler->registerAccurateNode(this);

                        // Unregister node as high or medium accuracy node
                        scheduler->unregisterHighAccuracy(this);
                        scheduler->unregisterMediumAccuracy(this);

                        // Accurate simulation accuracy required
                        setAccuracy(ACCURATEACCURACY,NOTDEFINED);
                    }
                    else // Node is center node of parent
                    {
                        // Print warning message
                        cerr << "WARNING: Ignoring accurate node " << getId();
                        cerr << " which is center of compound node ";
                        cerr << parent->getId() << "!\n";
                    }
                }
                else // No parent node
                {
                    // Replace current membrane by accurate membrane
                    MembraneHumanAtriumAcc *acc_membrane;
                    acc_membrane = new MembraneHumanAtriumAcc();
                    acc_membrane->copyState(membrane);
                    delete membrane;
                    membrane = acc_membrane;

                    // Set type of node
                    membrane->setType(tp);

                    // Register node as accurate node
                    scheduler->registerAccurateNode(this);

                    // Unregister node as high or medium accuracy node
                    scheduler->unregisterHighAccuracy(this);
                    scheduler->unregisterMediumAccuracy(this);

                    // Accurate simulation accuracy required
                    setAccuracy(ACCURATEACCURACY,NOTDEFINED);
                }
            }
            else // Node is not at lowest level of simulation graph
            {
                // Print warning message
                cerr << "WARNING: Ignoring accurate node " << getId();
                cerr << " at level " << getLevel() << "!\n";
            }
        }
        else // tp != ACCURATENODE
        {
            // Replace membrane behaviour for sinus nodes
            if (tp == SINUSNODE)
            {
                // DEBUG: TO DO: 
                // Use Specification as factory to create membrane behavior

                // Replace current membrane by sinoatrial node membrane
                MembraneSinus *sinus_membrane;
                sinus_membrane = new MembraneSinus();
                sinus_membrane->copyState(membrane);
                delete membrane;
                membrane = sinus_membrane;

                // Set type of node
                membrane->setType(tp);
            }

            // Set type of node for membrane behaviour
            membrane->setType(tp);
        }
    }
}


// Method to reset type of node
void Node::resetType (NodeType tp)
{
    // Consistency check
    if (tp != NODE && tp != STIMNODEA && tp != STIMNODEB && 
        tp != STIMNODEC && tp != SEMIDEADNODE && tp != FULLDEADNODE &&
        tp != REFRACNODE && tp != REENTRYNODE && tp != MONITORNODE &&
        tp != SINUSNODE && tp != ACCURATENODE && tp != ANODALNODE && 
        tp != CATHODALNODE)
    {
        // Wrong type
        throw Error (ERR_OUT_OF_RANGE);
    }
    else
    {
        if (tp == NODE)
        {
            // Reset all type settings
            type = tp;
        }
        else
        {
            // Reset type for node only when set
            if (isType(tp))
            {
                // Use bitwise XOR to reset bit
                type ^= tp;
            }
        }
    }

    // Reset type for membrane when node is simulated locally and
    // membrane behaviour exists
    if (isLocal() && membrane != NULL)
    {
        // Reset type for membrane behaviour
        membrane->resetType(tp);
    }
}


// Method to set stimulation time and stimulation interval
void Node::setStimulation (Time stimulationtime, Time intervaltime)
{
    // Consistency check: check if scheduler exists
    if (scheduler == NULL)
    {
        throw Error (ERR_NOTINITIALIZED);
    }

    // Consistency check: check type of node
    if (isType(STIMNODEA) || isType(STIMNODEB) || isType(STIMNODEC))
    {
        // Set stimulation parameters when node is simulated locally and
        // membrane behaviour exists
        if (isLocal() && membrane != NULL)
        {
            // Set stimulation time and stimulation interval
            membrane->setStimulation(stimulationtime,intervaltime);

            // Register wake-up call
            scheduler->registerWakeupCall(this,stimulationtime-LARGETIMESTEP);
        }
    }
    else
    {
        // Generate error message
        cerr << "ERROR: Set stimulation time and stimulation interval ";
        cerr << "for wrong type of node\n";
        throw Error (ERR_WRONGTYPE);
    }
}


// Method to set refractory period
void Node::setRefracPeriod (Time refrac)
{
    // Set refractory period when node is simulated locally and
    // membrane behaviour exists
    if (isLocal() && membrane != NULL)
    {
        // Set refractory period
        membrane->setRefracPeriod (refrac);
    }
}


// Method to set membrane state
void Node::setMembraneState (MemState memstate)
{
    // Set membrane state when node is simulated locally and
    // membrane behaviour exists
    if (isLocal() && membrane != NULL)
    {
        // Set membrane state
        membrane->setState (memstate);
    }
}


// Method to set currents
void Node::setCurrents (double imem, double iint, double iext)
{
    memcur = imem;  // membrane current
    intcur = iint;  // internal current
    extcur = iext;  // external current
}


// Method to initialize potentials for current and former iteration
void Node::initPotentials (double vmem, double vint, double vext)
{
    // Initialize potentials for current iteration
    mempot = vmem;  // membrane potential
    intpot = vint;  // internal potential
    extpot = vext;  // external potential

    // Initialize new external potential
    new_extpot = vext;

    // Initialize membrane potential during former iteration
    old_mempot = vmem;
}


// Method to set potentials
void Node::setPotentials (double vmem, double vint, double vext)
{
    mempot = vmem;  // membrane potential
    intpot = vint;  // internal potential
    extpot = vext;  // external potential
}


// Virtual method to set potentials and update time
void Node::setPotentialsTime 
    (double vmem, double vint, double vext, double new_vext, Time time)
{
    // Set potentials
    mempot = vmem;          // membrane potential
    intpot = vint;          // internal potential
    extpot = vext;          // external potential
    new_extpot = new_vext;  // new external potential

    // Set update time
    lastupdate = time;
}


// Virtual method to set stretch for membrane behaviour
void Node::setStretchMembrane (double stretch)
{
    // Set stretch when node is simulated locally and
    // membrane behaviour exists
    if (isLocal() && membrane != NULL)
    {
        // Set stretch for membrane behaviour
        membrane->setStretch (stretch);
    }
}


// Virtual method to set sarcomere length for membrane behaviour
void Node::setSarcomereLengthMembrane (double sarclength)
{
    // Set sarcomere length when node is simulated locally and
    // membrane behaviour exists
    if (isLocal() && membrane != NULL)
    {
        // Set sarcomere length for membrane behaviour
        membrane->setSarcomereLength (sarclength);
    }
}


// Virtual method to set stretch for mechanical behaviour
void Node::setStretchMechanics (double stretch)
{
    // Set stretch when node is simulated locally and
    // mechanical behaviour exists
    if (isLocal() && mechanics != NULL)
    {
        // Set stretch for mechanical behaviour
        mechanics->setStretch (stretch);
    }
}


// Virtual method to add child node (compound nodes)
void Node::addChildNode (Node *node)
{
    // DEBUG: Print warning message
    cerr << "WARNING: ";
    cerr << "Method addChildNode() implemented for compound nodes only!\n";
}


// Virtual method to get pointer to child node with given id (compound nodes)
Node *Node::getChildNode (int id)
{
    // DEBUG: Print warning message
    cerr << "WARNING: ";
    cerr << "Method getChildNode() implemented for compound nodes only!\n";

    // Return NULL pointer
    return (NULL);
}


// Virtual method to set pointer to center child node (compound nodes)
void Node::setCenterChildNode (Node *node)
{
    // DEBUG: Print warning message
    cerr << "WARNING: Method ";
    cerr << "setCenterChildNode() implemented for compound nodes only!\n";
}


// Method to set parent node
void Node::setParent (CompoundNode *p)
{
    // Set pointer to parent node
    parent = p;
}


// Method to set membrane surface
void Node::setMembraneSurface (double surface)
{
    // Set membrane surface
    memsurface = surface;
}


// Method to adjust membrane surface to maximum allowed time step
void Node::adjustMembraneSurface()
{
    /*-------------------------------------------------------------+
    | Nodes with too small membrane surface may start oscillating  |
    | when update times are too large. In case of a very small     |
    | membrane surface even a time step of 10 microseconds can be  |
    | too large. In that case it is wise to adjust the membrane    |
    | surface of the node such that oscillations cannot occur      |
    | during the simulation. It is expected that these adjustments |
    | only marginally influence the simulation results.            |
    |                                                              |
    | After method invocation of adjustMembraneSurface() it is     |
    | ensured that                                                 |
    |                                                              |
    | (getDeltaTmax() * Sum(intconduct)) / memsurface < 0.5        |
    | (getDeltaTmax() * Sum(extconduct)) / memsurface < 0.5        |
    |                                                              |
    | Nico Kuijpers, 9 February, 2004.                             |
    +-------------------------------------------------------------*/
    
    // Compute total internal and external conductivities
    double total_intconduct = 0.0;
    double total_extconduct = 0.0;
    list<Edge*>::iterator e = adj_edges->begin();
    while (e != adj_edges->end())
    {
        // Add internal and external conductivity of adjacent edge
        total_intconduct += (*e)->getIntConduct();
        total_extconduct += (*e)->getExtConduct();

        // Next adjacent edge
        e++;
    }

    // Check membrane surface for internal conductivities
    if ((getDeltaTmax() * total_intconduct) / memsurface > 0.45)
    {
        // Adjust membrane surface for internal conductivities
        memsurface = (getDeltaTmax() * total_intconduct) / 0.45;
    }

    // Check membrane surface for external conductivities
    if ((getDeltaTmax() * total_extconduct) / memsurface > 0.45)
    {
        // Adjust membrane surface for external conductivities
        memsurface = (getDeltaTmax() * total_extconduct) / 0.45;
    }
}


// Method to check whether a given node is adjacent
bool Node::isAdjacent (Node *node) const
{
    // Use linear search to check whether given node is adjacent
    bool adjacent = false;
    list<Node*>::iterator n = adj_nodes->begin();
    while (n != adj_nodes->end() && !adjacent)
    {
        // Check whether adjacent node is the same as given node
        if ((*n) == node)
        {
            // Adjacent node is the same as given node
            adjacent = true;
        }

        // Next adjacent node
        n++;
    }

    // Return true when given node is adjacent
    return (adjacent);
}


// Method to add adjacent edge and node
void Node::addAdjacent (Edge *edge, Node *node) 
{
    // Add adjacent edge
    adj_edges->insert (adj_edges->end(),edge);

    // Add adjacent node
    adj_nodes->insert (adj_nodes->end(),node);
}


// Virtual method to update conductivity factor
void Node::updateConductFactor()
{
    // Declarations
    double totalconduct;       // Sum of conductivities of adjacent edges
    list<Edge*>::iterator e;   // Iterator over adjacent edges

    // Compute sum of conductivities of adjacent edges
    totalconduct = 0.0;
    e = adj_edges->begin();
    while (e != adj_edges->end())
    {
        // Add internal and external conductivity of adjacent edge
        totalconduct += (*e)->getIntConduct() + (*e)->getExtConduct();

        // Next adjacent edge
        e++;
    }

    // Compute conductivity factor
    if (totalconduct != 0.0)
    {
        // Conductivity factor defined
        conductfactor = 1 / totalconduct;
    }
    else
    {
        // Conductivity factor not defined
        conductfactor = CONDUCTFACTOR;
    }
}


// Virtual method to update conductivities of edges for stretch
void Node::updateConductivities()
{
    // Declarations
    double stretch;            // Stretch ratio
    list<Node*>::iterator n;   // Iterator over adjacent nodes
    list<Edge*>::iterator e;   // Iterator over adjacent edges

    // Update conductivities of adjacent edges in longitudinal direction
    n = adj_nodes->begin();
    e = adj_edges->begin();
    while (n != adj_nodes->end())
    {
        // Check whether adjacent edge is longitudinal
        if ((*e)->isLongitudinal())
        {
            // Compute stretch ratio
            stretch = 0.5 * (getMechanics()->getStretch() + 
                            ((*n)->getMechanics())->getStretch());

            // Update conductivity of adjacent edge
            (*e)->setStretch(stretch);
        }

        // Next adjacent node and edge
        n++;
        e++;
    }

    // Update conductivity factor
    updateConductFactor();
}


// Virtual method to update membrane current and simulation accuracy
void Node::updateMembraneCurrent (Time time)
{
    // Consistency check
    if (membrane == NULL)
    {
        // Membrane behaviour does not exist
        cerr << "ERROR: No membrane behaviour for node " << node_id << "\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Compute membrane current
    memcur = membrane->getMemCurrent (mempot,time);

    // Try to reset accuracy level to membrane accuracy level
    resetAccuracy(time);
}


// Virtual method to update currents and membrane potential (implicit scheme)
void Node::updateCurrentsImplicit (Time time, bool bidomain)
{
    /*---------------------------------------------------------+
    | Since the computation of the internal and external node  |
    | current depends on the internal and external potentials  |
    | of this node and adjacent nodes, the method              |
    | updateCurrentsImplicit() should be invoked for all nodes |
    | that have to be updated before invocation of the method  |
    | updatePotentials().                                      |
    |                                                          |
    | Nico Kuijpers, 20 February 2004.                         |
    +---------------------------------------------------------*/

    // Declarations
    double diff_mempot;       // Difference between former and current mempot
    list<Node*>::iterator n;  // Iterator over adjacent nodes
    list<Edge*>::iterator e;  // Iterator over adjacent edges

    // Distinguish between first and later iterations
    if (time - lastupdate != 0)
    {
        // Update time step in microseconds
        timestep = time - lastupdate;

        // Update last update time
        lastupdate = time;

        // Determine implicit time step in milliseconds
        deltaTimplicit = 0.001 * timestep;

        // Store membrane potential
        old_mempot = mempot;

        // Compute internal and external node current
        intcur = 0.0;
        extcur = 0.0;
        n = adj_nodes->begin();
        e = adj_edges->begin();
        while (n != adj_nodes->end())
        {
            // Update internal node current for adjacent node
            intcur += (*e)->getIntConduct() * ((*n)->intpot - intpot);

            // Update external node current for adjacent node (bidomain)
            if (bidomain)
            {
                // Update external node current for adjacent node
                extcur += (*e)->getExtConduct() * ((*n)->extpot - extpot);
            }

            // Next adjacent node and edge
            n++;
            e++;
        }
    }
    else // later iteration
    {
        // Compute external node current
        extcur = 0.0;
        n = adj_nodes->begin();
        e = adj_edges->begin();
        while (n != adj_nodes->end())
        {
            // Update internal or external node current for adjacent node
            if (bidomain)
            {
                // Update external node current for adjacent node (bidomain)
                extcur += (*e)->getExtConduct() * ((*n)->extpot - extpot);
            }
            else // monodomain
            {
                // Update internal node current for adjacent node (monodomain)
                intcur += (*e)->getIntConduct() * ((*n)->intpot - intpot);
            }

            // Next adjacent node and edge
            n++;
            e++;
        }
    }

	// Update axial current (intracellular current) for membrane
	// Convert internal node current to pA/pF or microA/cm2
	membrane->updateAxialCurrent(intcur/memsurface,deltaTimplicit);

    // Compute new membrane potential
    if (bidomain)
    {
        // Crank-Nicolson
        mempot = old_mempot + (deltaTimplicit/memcap) *
                 ((intcur - extcur)/(2*memsurface) - memcur);
    }
    else // monodomain
    {
        // Implicit Euler
        mempot = old_mempot + 
                 (deltaTimplicit/memcap) * (intcur/memsurface - memcur);
    }

    // Keep track of maximum difference membrane potential
    diff_mempot = (mempot - old_mempot)/timestep;
    if (diff_mempot > max_diff_mempot)
    {
        // Define maximum difference in membrane potential
        max_diff_mempot = diff_mempot;


        // Define membrane potential when maximum diff occurred
        max_mempot = (old_mempot + mempot)/2;
    }

    // Update look-up table (local accurate nodes only)
    if (isType(ACCURATENODE) && isLocal())
    {
        // Consistency check: accurate node must have membrane behaviour
        if (membrane != NULL)
        {
            // Store input and output membrane potential in look-up table
            membrane->updateLookupTable(old_mempot,mempot);
        }
        else
        {
            // Membrane behaviour does not exist
            cerr << "ERROR: No membrane behaviour for accurate node ";
            cerr << node_id << "\n";
            throw Error (ERR_NOTINITIALIZED);
        }
    }

    // Update activation time and x-position at activation time
    if ((activationtime == NOTDEFINED) && mempot >= THRESHOLDVAL)
    {
        // Node has just become active
        activationtime = time;
        activationxpos = posx;
    }

    // DEBUG: CHECK ACCURACY LEVEL
    // INVARIANT: node.accuracy >= membrane.accuracy
    //         or node.accuracy >= HIGHACCURACY (for compound nodes)
    // TO DO: Replace by assertions
    if (accuracy < HIGHACCURACY && accuracy < membrane->getAccuracy())
    {
        // DEBUG
        cout << "Time " << time << ": node ";
        cout << node_id << " has accuracy  ";
        cout << accuracy << " and membrane accuracy ";
        cout << membrane->getAccuracy() << "\n";
    }

    // DEBUG
    // TO DO: Replace by assertions
    // Report exceptional state
    if (mempot < MINNODEVAL || mempot > MAXNODEVAL)
    {
         // DEBUG
         // Exceptional state for node
         cout << "Time " << time << " node " << node_id;
         cout << " Vmem " << mempot << " Vint " << intpot;
         cout << " Vext " << extpot << "\n";
         cout << "Time " << time << " node " << node_id;
         cout << " Imem " << memcur << " Iint " << intcur;
         cout << " Iext " << extcur << "\n";
    }
}


// Virtual method to update currents and membrane potential
void Node::updateCurrents (Time time) 
{
    /*-------------------------------------------------------------+
    | Since the computation of the internal and external node      |
    | current depends on the internal and external potentials      |
    | of this node and adjacent nodes, the method updateCurrents() |
    | should be invoked for all nodes that have to be updated      |
    | before invocation of the method updatePotentials().          |
    |                                                              |
    | Nico Kuijpers, 16 April 2003.                                |
    +-------------------------------------------------------------*/

    // Declarations
    double deltaT;            // Time step in milliseconds
    double diff_mempot;       // Difference between former and current mempot
    double total_memcur;      // Sum of membrane current adjacent nodes
    double eff_memcur;        // Effective membrane current for node
    list<Node*>::iterator n;  // Iterator over adjacent nodes
    list<Edge*>::iterator e;  // Iterator over adjacent edges

    // Determine time step in microseconds
    timestep = time - lastupdate;

    // Update last update time
    lastupdate = time;

    // Consistency check: check time step
    if (timestep == 0)
    {
        // Report that node is updated twice during same time step
        cerr << "WARNING: Time " << time << ": Node " << node_id;
        cerr << " was updated more than once (updateCurrents)!\n";
    }

    // Determine time step in milliseconds
    deltaT = 0.001 * timestep;

    // Compute internal and external node current
    // and sum of membrane current of adjacent nodes
    intcur = 0.0;
    extcur = 0.0;
    total_memcur = 0.0;
    n = adj_nodes->begin();
    e = adj_edges->begin();
    while (n != adj_nodes->end()) 
    {
        // Update internal node current for adjacent node
        intcur += (*e)->getIntConduct() * ((*n)->intpot - intpot);

        // Update external node current for adjacent node
        extcur += (*e)->getExtConduct() * ((*n)->extpot - extpot);

        // Update sum of membrane current of adjacent nodes
        total_memcur += (*n)->memcur;

        // Next adjacent node and edge
        n++;
        e++;
    }

    // Limit internal node current to prevent oscillating
    if (deltaT > getDeltaTmax())
    {
        // Limit internal node current
        intcur *= getDeltaTmax() / deltaT;

        // Count number of times large update scheme is used
        counter_large_update++;
    }
    else
    {
        // Count number of times small update scheme is used
        counter_small_update++;
    }

	// Update axial current (intracellular current) for membrane
	// Convert internal node current to pA/pF or microA/cm2
	membrane->updateAxialCurrent(intcur/memsurface,deltaT);

    // Compute effective membrane current
    if (adj_nodes->size() > 0)
    {
        // Adjacent nodes contribute to effective membrane current
        eff_memcur = memcurfactor * (total_memcur / adj_nodes->size()) + 
                     (1 - memcurfactor) * memcur;
    }
    else
    {
        // No adjacent nodes
        eff_memcur = memcur;
    }

    // Compute new membrane potential
    mempot += (deltaT/memcap) * (intcur/memsurface - eff_memcur);

    // Keep track of maximum difference membrane potential
    diff_mempot = (mempot - old_mempot)/timestep;
    if (diff_mempot > max_diff_mempot)
    {
        // Define maximum difference in membrane potential
        max_diff_mempot = diff_mempot;

        // Define membrane potential when maximum diff occurred
        max_mempot = (old_mempot + mempot)/2;
    }

    // Update look-up table (local accurate nodes only)
    if (isType(ACCURATENODE) && isLocal())
    {
        // Consistency check: accurate node must have membrane behaviour
        if (membrane != NULL)
        {
            // Store input and output membrane potential in look-up table
            membrane->updateLookupTable(old_mempot,mempot);
        }
        else
        {
            // Membrane behaviour does not exist
            cerr << "ERROR: No membrane behaviour for accurate node ";
            cerr << node_id << "\n";
            throw Error (ERR_NOTINITIALIZED);
        }
    }

    // Store membrane potential for next time step
    old_mempot = mempot;

    // Update activation time and x-position at activation time
    if ((activationtime == NOTDEFINED) && mempot >= THRESHOLDVAL)
    {
        // Node has just become active
        activationtime = time;
        activationxpos = posx;
    }

    // DEBUG: CHECK ACCURACY LEVEL
    // INVARIANT: node.accuracy >= membrane.accuracy 
    //         or node.accuracy >= HIGHACCURACY (for compound nodes)
    // TO DO: Replace by assertions
    if (accuracy < HIGHACCURACY && accuracy < membrane->getAccuracy())
    {
        // DEBUG
        cout << "Time " << time << ": node ";
        cout << node_id << " has accuracy  ";
        cout << accuracy << " and membrane accuracy ";
        cout << membrane->getAccuracy() << "\n";
    }

    // DEBUG
    // TO DO: Replace by assertions
    // Report exceptional state
    // DEBUG DEFIBRILLATION
    // if (mempot < MINNODEVAL || mempot > MAXNODEVAL)
    if (mempot < MINNODEVAL-1000000 || mempot > MAXNODEVAL+1000000)
    {
         // DEBUG
         // Exceptional state for node
         cout << "Time " << time << " node " << node_id;
         cout << " Vmem " << mempot << " Vint " << intpot;
         cout << " Vext " << extpot << "\n";
         cout << "Time " << time << " node " << node_id;
         cout << " Imem " << memcur << " Iint " << intcur;
         cout << " Iext " << extcur << "\n";
    }
}


// Virtual method to update internal and external potential
void Node::updatePotentials (Time time, bool first_iteration)
{
    /*-------------------------------------------------------------+
    | Since the computation of the internal and external node      |
    | current depends on the internal and external potentials      |
    | of this node and adjacent nodes, the method updateCurrents() |
    | should be invoked for all nodes that have to be updated      |
    | before invocation of the method updatePotentials().          |
    |                                                              |
    | Nico Kuijpers, 16 April 2003.                                |
    +-------------------------------------------------------------*/

    // Declarations
    double help_extpot;      // Help variable to estimate external potential
    list<Node*>::iterator n; // Iterator over adjacent nodes
    list<Edge*>::iterator e; // Iterator over adjacent edges

    // Distinguish between first and later iterations
    if (first_iteration)
    {
        // Estimate external potential (first iteration)
        help_extpot = 0.0;
        help_mempot = 0.0;
        n = adj_nodes->begin();
        e = adj_edges->begin();
        while (n != adj_nodes->end()) 
        {
            // Add external potential contribution to help variable
            help_extpot += ((*e)->getIntConduct() + (*e)->getExtConduct()) * 
                           (*n)->extpot;

            // Add membrane potential contribution to help variable
            help_mempot += (*e)->getIntConduct() * (mempot - (*n)->mempot);

            // Next adjacent node and edge
            n++;
            e++;
        }
    }
    else // later iteration
    {
        // Estimate external potential (later iteration)
        help_extpot = 0.0;
        n = adj_nodes->begin();
        e = adj_edges->begin();
        while (n != adj_nodes->end()) 
        {
            // Add external potential contribution to help variable
            help_extpot += ((*e)->getIntConduct() + (*e)->getExtConduct()) * 
                           (*n)->extpot;

            // Next adjacent node and edge
            n++;
            e++;
        }
    }

    // Estimate new external potential
    new_extpot = iterfactor * extpot + 
                 (1-iterfactor) * conductfactor * (help_extpot - help_mempot);

    // Update internal potential
    intpot = mempot + new_extpot;
}


// Virtual method to update internal and external potential (Conj Grad Meth)
void Node::updatePotentialsConjGrad (Time time, bool first_iteration)
{
    /*-------------------------------------------------------------+
    | Since the computation of the internal and external node      |
    | current depends on the internal and external potentials      |
    | of this node and adjacent nodes, the method updateCurrents() |
    | should be invoked for all nodes that have to be updated      |
    | before invocation of the method updatePotentials().          |
    |                                                              |
    | Nico Kuijpers, 18 November 2004.                             |
    +-------------------------------------------------------------*/

    // Declarations
    double contribution;     // Contribution from adjacent nodes
    list<Node*>::iterator n; // Iterator over adjacent nodes
    list<Edge*>::iterator e; // Iterator over adjacent edges

    // Distinguish between first and later iterations
    if (first_iteration)
    {
        // Initialize residue (Conjugate Gradient Method)
        // residue = -Dint*Vmem - (Dint+Dext)*Vext
        residue = 0.0;
        n = adj_nodes->begin();
        e = adj_edges->begin();
        while (n != adj_nodes->end())
        {
            // Add external potential contribution to residue
            residue += ((*e)->getIntConduct() + (*e)->getExtConduct()) *
                       (extpot - (*n)->extpot);

            // Add membrane potential contribution to residue
            residue += (*e)->getIntConduct() * (mempot - (*n)->mempot);

            // Next adjacent node and edge
            n++;
            e++;
        }

        // Initialize search direction (Conjugate Gradient Method)
        // Preconditioner P = -diag(Dint + Dext)
        // direction = inv(P) * residue
        direction = -conductfactor * residue;

        // New external potential equals current external potential
        new_extpot = extpot;

        // DEBUG LEAVE OUT
        /*--------------------------------------------
        {
            cerr << "Node id = " << node_id;
            cerr << " Vmem = " << mempot << " Vext = " << extpot;
            cerr << " residue = " << residue << " direction = " << direction;
            cerr << "\n";
        }
        ----------------------------------------------*/
    }
    else // later iteration
    {
        /*-----------------------------------------------------------------
       // Estimate new external potential
        new_extpot = iterfactor * extpot +
              (1-iterfactor) * conductfactor * (help_extpot - help_mempot);
        ------------------------------------------------------------------*/

        // Compute new external potential
        new_extpot = extpot + alpha * direction;

        // Compute contribution to alpha denominator and residue
        // from adjacent nodes (Conjugate Gradient Method)
        // contribution = (Dint + Dext) * direction
        contribution = 0.0;
        n = adj_nodes->begin();
        e = adj_edges->begin();
        while (n != adj_nodes->end())
        {
            // Compute contribution from adjacent node
            contribution += ((*n)->direction - direction)
                          * ((*e)->getIntConduct() + (*e)->getExtConduct());

            // Next adjacent node and edge
            n++;
            e++;
        }

        // Update beta denominator using old residue (Conjugate Gradient Method)
        // beta_denominator = transpose(residue) * inv(P) * residue
        beta_denominator += -conductfactor * residue * residue;

        // Update residue (Conjugate Gradient Method)
        // residue = residue - alpha * (Dint + Dext) * direction
        residue -= alpha * contribution;

        // Update beta nominator using new residue (Conjugate Gradient Method)
        // beta_nominator = transpose(residue) * inv(P) * residue
        beta_nominator += -conductfactor * residue * residue;

        // Update internal potential
        intpot = mempot + new_extpot;
    }
}


// Virtual method to defibrillate
void Node::defibrillate (double potential)
{
    // Consistency check
    if (!isType(ANODALNODE) && !isType(CATHODALNODE))
    {
        // Generate error message
        cerr << "ERROR: Defibrillation for wrong type of node\n";
        throw Error (ERR_WRONGTYPE);
    }

    // Set external and internal potential
    new_extpot = potential;
    intpot = mempot + new_extpot;
}


// Virtual method to compute contribution to alpha nominator and denominator
// Conjugate Gradient Method
void Node::contributeToAlpha()
{
    // Declarations
    double contribution;

    // Update alpha denominator (Conjugate Gradient Method)
    // alpha_denominator = transpose(direction) * (Dint + Dext) * direction
    contribution = 0.0;
    list<Node*>::iterator n = adj_nodes->begin();
    list<Edge*>::iterator e = adj_edges->begin();
    while (n != adj_nodes->end())
    {
        // Update alpha denominator (Conjugate Gradient Method)
        contribution += ((*n)->direction - direction)
                      * ((*e)->getIntConduct() + (*e)->getExtConduct());

        // Next adjacent node and edge
        n++;
        e++;
    }
    alpha_denominator += direction * contribution;

    // Update alpha nominator (Conjugate Gradient Method)
    // alpha_nominator = transpose(residue) * inv(P) * residue
    alpha_nominator += -conductfactor * residue * residue;
}


// Virtual method to update search direction (Conjugate Gradient Method)
void Node::updateDirection()
{
    // Compute new search direction (Conjugate Gradient Method)
    // direction = inv(P) * residue + beta * direction
    direction = -conductfactor * residue + beta * direction;
}


// Virtual method to exchange potentials in between two iterations
void Node::exchangePotentials (Communicator *comm, bool bidomain)
{
    // Distinguish between monodomain and bidomain
    if (bidomain)
    {
        // Update external potential
        extpot = new_extpot;

    }
    else // monodomain
    {
        // Update internal potential
        intpot = mempot;
    }

    // Communicate node state in ring
    if (comm != NULL && isSubscribed(RINGPROC))
    {
        // Send node state to subscribed ring processors
        comm->sendToRing(this);
    }

    // Communicate node state in torus
    if (comm != NULL && isSubscribed(TORUSPROC))
    {
        // Send node state to subscribed torus processors
        comm->sendToTorus(this);
    }
}


// Virtual method to shift internal and external potential
void Node::shiftPotentials (Communicator *comm, double shift)
{
    // Shift internal potential
    intpot -= shift;

    // Shift external potential
    extpot -= shift;

    // Communicate node state in ring
    if (comm != NULL && isSubscribed(RINGPROC))
    {
        // Send node state to subscribed ring processors
        comm->sendToRing(this);
    }

    // Communicate node state in torus
    if (comm != NULL && isSubscribed(TORUSPROC))
    {
        // Send node state to subscribed torus processors
        comm->sendToTorus(this);
    }
}


// Virtual method to update error
void Node::updateError()
{
    // Declarations
    list<Node*>::iterator n;  // Iterator over adjacent nodes
    list<Edge*>::iterator e;  // Iterator over adjacent edges

    // Error is defined as the absolulate value of the sum of the internal
    // and the external current
    error = 0.0;
    n = adj_nodes->begin();
    e = adj_edges->begin();
    while (n != adj_nodes->end()) 
    {
        // Update error for internal node current to adjacent node
        error += (*e)->getIntConduct() * ((*n)->intpot - intpot);

        // Update error for external node current to adjacent node
        error += (*e)->getExtConduct() * ((*n)->extpot - extpot);

        // Next adjacent node and edge
        n++;
        e++;
    }

    // Compute error
    error = abs(error);

    // Update total error
    totalerror += error;

    // Update error counter
    errorcounter++;

    // Update maximum error
    maxerror = max(maxerror,error);
}


// Virtual method to draw state on display
void Node::drawState (Display *display) 
{
    // Draw state of node depending on node type
    if (isType(SEMIDEADNODE))
    {
        // Semi-dead node
        drawNode (display,SEMIDEADNODECOLOR);
    }
    else if (isType(FULLDEADNODE))
    {
        // Full-dead node
        drawNode (display,FULLDEADNODECOLOR);
    }
    else
    {
        // Draw membrane potential for other nodes
        drawMemPotential(display);
    }
}


// Virtual method to draw membrane potential on display
void Node::drawMemPotential (Display *display) 
{
    // Define color to display node
    int color;
    color = display->colorMap (mempot,MINVISMEMPOT,MAXVISMEMPOT);

    // Draw node on display
    drawNode (display,color);
}


// Virtual method to draw internal potential on display
void Node::drawIntPotential (Display *display) 
{
    // Define color to display node
    int color;
    color = display->colorMap (intpot,MINVISINTPOT,MAXVISINTPOT);

    // Draw node on display
    drawNode (display,color);
}


// Virtual method to draw external potential on display
void Node::drawExtPotential (Display *display) 
{
    // Define color to display node
    int color;
    color = display->colorMap (extpot,MINVISEXTPOT,MAXVISEXTPOT);

    // Draw node on display
    drawNode (display,color);
}


// Virtual method to draw membrane current on display
void Node::drawMemCurrent (Display *display) 
{
    // Define color to display node
    int color;
    color = display->colorMap (memcur,MINVISMEMCUR,MAXVISMEMCUR);

    // Draw node on display
    drawNode (display,color);
}


// Virtual method to draw internal current on display
void Node::drawIntCurrent (Display *display) 
{
    // Define color to display node
    int color;
    color = display->colorMap (intcur,MINVISINTCUR,MAXVISINTCUR);

    // Draw node on display
    drawNode (display,color);
}


// Virtual method to draw external current on display
void Node::drawExtCurrent (Display *display) 
{
    // Define color to display node
    int color;
    color = display->colorMap (extcur,MINVISEXTCUR,MAXVISEXTCUR);

    // Draw node on display
    drawNode (display,color);
}


// Virtual method to draw force on display
void Node::drawForce (Display *display) 
{
    // Declarations
    double force;
    int    color;

    // Define color to display node
    force = mechanics->getForce();
    color = display->colorMap (force,MINVISFORCE,MAXVISFORCE);

    // Draw node on display
    drawNode (display,color);
}


// Virtual method to draw stretch on display
void Node::drawStretch (Display *display) 
{
    // Declarations
    double stretch;
    int    color;

    // Define color to display node
    stretch = mechanics->getStretch();
    color = display->colorMap (stretch,MINVISSTRETCH,MAXVISSTRETCH);

    // Draw node on display
    drawNode (display,color);
}


// Virtual method to draw sarcomere length on display
void Node::drawSarcomereLength (Display *display) 
{
    // Declarations
    double sarcomere_length;
    int    color;

    // Define color to display node
    sarcomere_length = mechanics->getSarcomereLength();
    color = display->colorMap (sarcomere_length,
                               MINSARCOMERELENGTH,MAXSARCOMERELENGTH);

    // Draw node on display
    drawNode (display,color);
}


// Virtual method to draw calcium concentration on display
void Node::drawCalciumConcentration (Display *display) 
{
    // Declarations
    double calcium;
    int    color;

    // Define color to display node
    calcium = membrane->getCalciumConcentration();
    color = display->colorMap (calcium,0.0,MAXCALCIUMCONC);

    // Draw node on display
    drawNode (display,color);
}


// Virtual method to draw configuration type on display
void Node::drawConfig (Display *display)
{
    // Define color to display node
    int color = DEFAULTNODECOLOR;
    if (isType(STIMNODEA))    color = STIMNODEACOLOR;
    if (isType(STIMNODEB))    color = STIMNODEBCOLOR;
    if (isType(STIMNODEC))    color = STIMNODECCOLOR;
    if (isType(SEMIDEADNODE)) color = SEMIDEADNODECOLOR;
    if (isType(FULLDEADNODE)) color = FULLDEADNODECOLOR;
    if (isType(REFRACNODE))   color = REFRACNODECOLOR;
    if (isType(REENTRYNODE))  color = REENTRYNODECOLOR;
    if (isType(SINUSNODE))    color = SINUSNODECOLOR;
    if (isType(ACCURATENODE)) color = ACCURATENODECOLOR;
    if (isType(ANODALNODE))   color = ANODALNODECOLOR;
    if (isType(CATHODALNODE)) color = CATHODALNODECOLOR;
    if (isType(MONITORNODE))  color = MONITORNODECOLOR;

    // Draw node on display
    drawNode (display,color);
}


// Virtual method to draw accuracy on display
void Node::drawAccuracy (Display *display)
{
    // Define color based on node accuracy
    int color;
    if (getAccuracy() == MEDIUMACCURACY)
    {
        // Medium accuracy nodes are white
        color = WHITE;
    }
    else
    {
        // Use color palet for low and high accuracy
        color = display->colorMap (getAccuracy(),MINACCURACY,MAXACCURACY);
    }

    // Draw node on display
    drawNode (display,color);
}


// Virtual method to draw activation time on display
void Node::drawActive (Display *display)
{
    // Node color
    int color;

    // Determine color to display node
    if (activationtime == NOTDEFINED)
    {
        // If node has not been active, color is white
        color = WHITE;
    }
    else
    {
        // If node has been active, color depends on 
        // activation time and last update time
        color = display->colorMap (lastupdate - activationtime,0,lastupdate);
    }
 
    // Draw node on display
    drawNode (display,color);
}


// Virtual method to draw action potential front on display
void Node::drawApFront (Display *display)
{
    // Node color
    int color;

    // Determine color to display node
    if (ap_front == NOTDEFINED)
    {
        // Node does not belong to any AP front
        color = WHITE;
    }
    else
    {
        // Node belongs to one of the AP fronts
        // At most eight AP fronts can be distinguished
        switch (ap_front % 8)
        {
            case 0: color = BLUE;
                    break;
            case 1: color = GREEN;
                    break;
            case 2: color = RED;
                    break;
            case 3: color = YELLOW;
                    break;
            case 4: color = BLACK;
                    break;
            case 5: color = MAGENTA;
                    break;
            case 6: color = CYAN;
                    break;
            case 7: color = ORANGE;
                    break;
           default: color = ORANGE;
                    break;
        }
    }

    // Draw node on display
    drawNode (display,color);
}


// Virtual method to draw schedule set on display
void Node::drawScheduleSet (Display *display)
{
    // Node color
    int color;

    // Determine color to display node
    if (getAccuracy() < MEDIUMACCURACY)
    {
        // Node is scheduled as low accuracy node
        color = BLUE;
    }
    else if(getAccuracy() < HIGHACCURACY)
    {
        // Node is scheduled as medium accuracy node
        color = GREEN;
    }
    else
    {
        // Node is scheduled as high accuracy node
        color = RED;
    }

    // Draw node on display
    drawNode (display,color);
}


// Virtual method to draw maximum difference in membrane potential on display
void Node::drawMaxDiffMempot (Display *display) 
{
    // Node color
    int color;

    // Determine color to display node
    if (activationtime == NOTDEFINED)
    {
        // If node has not been active, color is white
        color = WHITE;
    }
    else
    {
        // Color depends on maximum difference in membrane potential
        color = display->colorMap(max_diff_mempot,MINDIFFMEMPOT,MAXDIFFMEMPOT);
    }

    // Draw node on display
    drawNode (display,color);
}


// Method to highlight node on display
void Node::drawHighlight (Display *display) 
{
    // Draw magenta node on display
    drawNode (display,MAGENTA);
}


// Method to write node information to file
void Node::writeInfo (ostream *file) 
{
    // Write meaning of node state to file
    *file << "% Node state information:\n";
    *file << "%     1. Node identification number\n";
    *file << "%     2. Time when node was last updated (microseconds)\n";
    *file << "%     3. Membrane potential (mV)\n";
    *file << "%     4. Internal potential (mV)\n";
    *file << "%     5. External potential (mV)\n";
    *file << "%     6. Membrane current (microA/cm2 or pA/pF)\n";
    *file << "%     7. Internal node current (microA)\n";
    *file << "%     8. External node current (microA)\n";
    *file << "%     9. Stress (kPa)\n";
    *file << "%    10. Stretch (-)\n";
    *file << "%    11. Sarcomere length (micrometer)\n";
    *file << "%    12. Intracellular calcium concentration (mM)\n";
    *file << "%    13. Error: abs val of sum internal and external current\n";
    *file << "%    14. Membrane surface\n";
    *file << "%    15. Simulation accuracy\n";
    *file << "%    16. Remodeling parameter\n";
	*file << "%    17. Cell type\n";
    *file << "%    18. Total work (kW/m3)\n";
    *file << "%    19. Total active work (kW/m3)\n";
    *file << "%\n";

    // Write membrane information to file
    if (membrane != NULL)
    {
        // Write membrane information to file
        membrane->writeInfo(file);
    }
    else
    {
        // No membrane behaviour for this node
        *file << "% No membrane behaviour\n";
    }

    // New line
    *file << "%\n";

    // Write mechanical information to file
    if (mechanics != NULL)
    {
        // Write mechanical information to file
        mechanics->writeInfo(file);
    }
    else
    {
        // No memchanical behaviour for this node
        *file << "% No mechanical behaviour\n";
    }

    // Write initial state of adjacent edges to file
    *file << "%\n";
    list<Edge*>::iterator e = adj_edges->begin();
    while (e != adj_edges->end()) 
    {
        // Write direction of edge to file
        if ((*e)->isLongitudinal())
        {
            *file << "% Adjacent edge in longitudinal direction:\n";
        }
        else if ((*e)->isTransverse())
        {
            *file << "% Adjacent edge in transverse direction:\n";
        }
        else
        {
            *file << "% Adjacent edge in transmural direction:\n";
        }

        // Write internal and external conductivity of edge to file
        *file << "% Internal conductivity : " << (*e)->getIntConduct() << "\n";
        *file << "% External conductivity : " << (*e)->getExtConduct() << "\n";

        // Next adjacent edge
        e++;
    }

    // Write initial state of node to file
    *file << "%\n";
    *file << "% Identificaton number      : " << getId() << "\n";
    *file << "% Layer in simulation graph : " << getLayer() << "\n";
    *file << "% Level in simulation graph : " << getLevel() << "\n";
    *file << "% Conductivity factor       : " << conductfactor << "\n";
    *file << "% Membrane surface          : " << getMembraneSurface() << "\n";
    *file << "% Reference length          : " << getRefLength() << "\n";
    *file << "% Width                     : " << getWidth() << "\n";
    *file << "% Height                    : " << getHeight() << "\n";
    *file << "% X-position                : " << getXpos() << "\n";
    *file << "% Y-position                : " << getYpos() << "\n";
    *file << "% Z-position                : " << getZpos() << "\n";

    // Write processor id to file (if defined)
    if (procid != NOTDEFINED)
    {
        *file << "% Processor identification  : " << getProcId() << "\n";
    }
}


// Method to write node position to file
void Node::writePosition (ostream *file)
{
    // Write node id to file
    *file << node_id << "\t";

    // Write position of center of node to file
    *file << posx << "\t" << posy << "\t" << posz << "\t";

    // Write dimensions to file
    *file << ref_length << "\t" << width << "\t" << height << "\t";

    // Write membrane surface to file
    *file << memsurface << "\n";
}


// Method to write activation time of node to file
void Node::writeActive (ostream *file) 
{
    // Write time of last update and node id to file
    *file << lastupdate << "\t" << node_id << "\t";

    // Write activation time to file
    *file << activationtime << "\t";

    // Write refractory period to file
    *file << getRefracPeriod() << "\t";

    // Write maximum difference in membrane potential to file
    *file << max_diff_mempot << "\t";

    // Write membrane potential when maximum difference occurred to file
    *file << max_mempot << "\t";

    // Write remodeling factor to file
    *file << membrane->getRemodeling() << "\t";

	// Write cell type to file
	*file << membrane->getCellType() << "\t";

    // Write x-position at time of activation to file
    *file << activationxpos << "\t";

	// Write total work to file (kW/m3)
    *file << mechanics->getTotalWork() << "\t";

    // Write total active work to file (kW/m3)
    *file << mechanics->getTotalActiveWork() << "\n";
}


// Method to write state of node to file
void Node::writeState (ostream *file) 
{
    // Write node id and time of last update to file
    *file << node_id << "\t" << lastupdate << "\t";

    // Write membrane, internal and external potential to file
    *file << mempot << "\t" << intpot << "\t" << extpot << "\t";

    // Write membrane, internal and external current to file
    *file << memcur << "\t" << intcur << "\t" << extcur << "\t";

    // Write force to file
    *file << mechanics->getForce() << "\t";

    // Write stretch to file
    *file << mechanics->getStretch() << "\t";

    // Write sarcomere length to file
    *file << mechanics->getSarcomereLength() << "\t";

    // Write intracellular calcium concentration to file
    *file << membrane->getCalciumConcentration() << "\t";

    // Write absolute value of sum of internal and external current to file
    *file << FACTORVISERROR * abs(totalCurrent()) << "\t"; 

    // Write membrane surface to file
    *file << memsurface << "\t";

    // Write accuracy to file
    *file << accuracy << "\t";

    // Write remodeling factor to file
    *file << membrane->getRemodeling() << "\t";

	// Write cell type to file
    *file << membrane->getCellType() << "\t";

    // Write total work to file (kW/m3)
    *file << mechanics->getTotalWork() << "\t";

    // Write total active work to file (kW/m3)
    *file << mechanics->getTotalActiveWork() << "\t";
}


// Mehod to write entire node/membrane state to log file
void Node::writeLogFile (ostream *file)
{
    // Write node_id and node type to file 
    *file << node_id << "\t" << type << "\t";

    // Write last update time to file
    *file << lastupdate << "\t";

    // Write membrane, internal and external potential to file
    *file << mempot << "\t" << intpot << "\t" << extpot << "\t";

    // Write membrane, internal and external current to file
    *file << memcur << "\t" << intcur << "\t" << extcur << "\t";

    // Write accuracy to file
    *file << accuracy << "\t" << accuratetime << "\t";

    // Write activation time to file
    *file << activationtime << "\t";

    // Write x-position at time of activation to file
    *file << activationxpos << "\t";

    // Write action potential front to file
    *file << ap_front << "\t";

    // Write maximum difference in membrane potential to file
    *file << max_diff_mempot << "\t";

    // Write membrane potential when maximum difference occurred to file
    *file << max_mempot << "\t";

    // Write old membrane potential to file
    *file << old_mempot << "\t";

    // Write entire membrane state to file when node is simulated
    // locally and membrane behavior exists
    if (isLocal() && membrane != NULL)
    {
        // Write entire membrane state to file
        membrane->writeLogFile (file);
    }

    // Write entire mechanics state to file when node is simulated
    // locally and mechanical behavior exists
    if (isLocal() && mechanics != NULL)
    {
        // Write entire mechanical state to file
        mechanics->writeLogFile (file);
    }

    // New line
    *file << "\n";
}


// Method to read remodeling factor from simulation state file
void Node::readRemodeling (Scanner *scanner)
{
    // Declarations
    NodeId node_id_from_file;  // Node id read from file
    double value;              // Value read from file

    // Read node id from file and check for consistency
    node_id_from_file = (NodeId) scanner->expectInt();
    if (node_id_from_file != node_id)
    {
		// Print error message
		cerr << "ERROR: Wrong node id " << node_id_from_file;
		cerr << ", node id " << node_id << " expected!\n";
		cerr << "DEBUG: Note that node id is unsigned long int!\n";
    }
 
    // Skip last update time 
    value = (Time) scanner->expectInt();

    // Skip membrane, internal and external potential
    value = scanner->expectDouble();
    value = scanner->expectDouble();
    value = scanner->expectDouble();

    // Skip membrane, internal and external current
    value = scanner->expectDouble();
    value = scanner->expectDouble();
    value = scanner->expectDouble();

    // Skip force, stretch and sarcomere length
    value = scanner->expectDouble();
    value = scanner->expectDouble();
    value = scanner->expectDouble();

    // Skip intracellular calcium concentration
    value = scanner->expectDouble();

    // Skip error
    value = scanner->expectDouble();

    // Skip membrane surface 
    value = scanner->expectDouble();

    // Skip simulation accuracy
    value = scanner->expectInt();

    // Read remodeling parameter from file
    value = scanner->expectDouble();
    membrane->setRemodeling(value);

	// Read cell type from file
    value = scanner->expectDouble();
    membrane->setCellType(value);

    // Skip total work and total active work
    value = scanner->expectDouble();
    value = scanner->expectDouble();
}


// Method to read state of node from file
void Node::readState (Scanner *scanner)
{
    // Declarations
    NodeId node_id_from_file;  // Node id read from file
    double value;              // Value read from file

    // Read node id from file and check for consistency
    node_id_from_file = (NodeId) scanner->expectInt();
    if (node_id_from_file != node_id)
    {
		// Print error message
		cerr << "ERROR: Wrong node id " << node_id_from_file;
		cerr << ", node id " << node_id << " expected!\n";
		cerr << "DEBUG: Note that node id is unsigned long int!\n";
    }
 
    // Read last update time from file
    lastupdate = (Time) scanner->expectInt();

    // Read membrane, internal and external potential from file
    mempot = scanner->expectDouble();
    intpot = scanner->expectDouble();
    extpot = scanner->expectDouble();

    // Read membrane, internal and external current from file
    memcur = scanner->expectDouble();
    intcur = scanner->expectDouble();
    extcur = scanner->expectDouble();

    // Read force from file
    value = scanner->expectDouble();
    mechanics->setForce(value);

    // Read stretch from file
    value = scanner->expectDouble();
    setStretchMembrane(value);
    setStretchMechanics(value);

    // Read sarcomere length from file
    value = scanner->expectDouble();
    mechanics->setSarcomereLength(value);

    // Read intracellular calcium concentration from file
    value = scanner->expectDouble();
    membrane->setCalciumConcentration(value);

    // Skip error
    value = scanner->expectDouble();

    // Read membrane surface from file
    memsurface = scanner->expectDouble();

    // Read simulation accuracy from file
    accuracy = scanner->expectInt();

    // Read remodeling parameter from file
    value = scanner->expectDouble();
    membrane->setRemodeling(value);

	// Read cell type from file
    value = scanner->expectDouble();
    membrane->setCellType(value);

    // Skip total work and total active work
    value = scanner->expectDouble();
    value = scanner->expectDouble();
}


// Method to read entire node/membrane state from log file
void Node::readLogFile (Scanner *scanner)
{
    // Read node id from file and check for consistency
    NodeId node_id_from_file = (NodeId) scanner->expectInt();
    if (node_id_from_file != node_id)
    {
		// Print error message
		cerr << "ERROR: Wrong node id " << node_id_from_file;
		cerr << ", node id " << node_id << " expected!\n";
		cerr << "DEBUG: Note that node id is unsigned long int!\n";
    }

    // Read node type from file
    type = (NodeType) scanner->expectInt();

    // Read last update time from file
    lastupdate = (Time) scanner->expectInt();

    // Read membrane, internal and external potential from file
    mempot = scanner->expectDouble();
    intpot = scanner->expectDouble();
    extpot = scanner->expectDouble();

    // Read membrane, internal and external current from file
    memcur = scanner->expectDouble();
    intcur = scanner->expectDouble();
    extcur = scanner->expectDouble();

    // Read accuracy from file
    int accuracy_from_file = scanner->expectInt();

    // Update simulation accuracy and schedule node
    updateAccuracy (accuracy_from_file, lastupdate);

    // Read time when node registered as high accuracy node
    accuratetime = (Time) scanner->expectInt();

    // Read activation time from file
    activationtime = (Time) scanner->expectInt();

    // Read x-position at time of activation from file
    activationxpos = scanner->expectDouble();

    // Read action potential front from file
    ap_front = scanner->expectInt();

    // Read maximum difference in membrane potential from file
    max_diff_mempot = scanner->expectDouble();

    // Read membrane potential when maximum difference occurred from file
    max_mempot = scanner->expectDouble();

    // Read old membrane potential from file
    old_mempot = scanner->expectDouble();

    // Read state of membrane from file
    if (membrane != NULL)
    {
        // Read state of membrane
        // Note that membrane might be a dummy membrane
        membrane->readLogFile(scanner);
    }
    else
    {
        // Error: no (dummy) membrane behaviour
        cerr << "ERROR: No (dummy) membrane behaviour for node ";
        cerr << node_id << "\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Read mechanical state from file
    if (mechanics != NULL)
    {
        // Read mechanical state
        // Note that mechanics might be a dummy mechanics
        mechanics->readLogFile(scanner);
    }
    else
    {
        // Error: no (dummy) mechanical behavior
        cerr << "ERROR: No (dummy) mechanical behavior for node ";
        cerr << node_id << "\n";
        throw Error (ERR_NOTINITIALIZED);
    }
}


// Method to print contents on screen
void Node::print () 
{
    // Print node identification
    cout << "State of node " << node_id << ":\n";

    // Print node currents
    cout << "Node currents                : ";
    cout << memcur << "\t" << intcur << "\t" << extcur << "\n";

    // Print node potentials 
    cout << "Node potentials              : ";
    cout << mempot << "\t" << intpot << "\t" << extpot << "\n";

    // Print conductivity factor
    cout << "Conductivity factor          : " << conductfactor << "\n";

    // Print membrane surface
    cout << "Membrane surface             : " << memsurface << "\n";

    // Print number of adjacent edges and nodes
    cout << "Number adjacent nodes/edges  : ";
    cout << adj_nodes->size() << "\t" << adj_edges->size() << "\n";

    // Print state of membrane behaviour (local nodes only)
    if (isLocal() && membrane != NULL)
    {
        // Print membrane state
        cout << "Membrane state of node " << node_id << ":\n";
        membrane->print();
    }
    else
    {
        // No membrane behaviour for this node
        cout << "No membrane behaviour for node " << node_id << "\n";
    }
}


// Method to wake up node
void Node::wakeupCall (Time time)
{
    // Consistency check
    if (isRemote() || membrane == NULL)
    {
        // Wake up call for node without membrane behaviour
        cerr << "ERROR: Wake up call for node without membrane behaviour\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Register next wake-up call when stimulation interval is defined
    if (membrane->getStimInterval() != NOTDEFINED)
    {
        // Register next wake-up call
        scheduler->registerWakeupCall(this,time+membrane->getStimInterval());
    }

    // Maximum accuracy level required
    setAccuracy(MAXACCURACY,time);
}


// Method to indicate that node state is updated by this processor
void Node::setLocal()
{
    // Node state is updated by this processor
    local = true;
}


// Method to indicate that node state is updated by remote processor
void Node::setRemote()
{
    // Node state is updated by remote processor
    local = false;
}


// Method to set processor id of processor that updates this node
void Node::setProcId (int proc)
{
    // Set processor identification number
    procid = proc;
}


// Method to subscribe neighbour processor to node state
void Node::subscribeProc (int proc)
{
    // Consistency check
    if (proc != NEXTPROC && proc != PREVPROC && proc != NORTHPROC &&
        proc != EASTPROC && proc != SOUTHPROC && proc != WESTPROC)
    {
        // Wrong neighbour processor
        throw Error (ERR_OUT_OF_RANGE);
    }
    else
    {
        // Set flag for neighbour processor
        subscribed |= proc;

        // Set flag for ring or torus processor
        if (proc == NEXTPROC || proc == PREVPROC)
        {
            // Set flag for ring processor
            subscribed |= RINGPROC;
        }
        else
        {
            // Set flag for torus processor
            subscribed |= TORUSPROC;
        }
    }
}


// Method to unsubscribed neighbour processor to node state
void Node::unsubscribeProc (int proc)
{
    // Consistency check
    if (proc != NEXTPROC && proc != PREVPROC && proc != NORTHPROC &&
        proc != EASTPROC && proc != SOUTHPROC && proc != WESTPROC)
    {
        // Wrong neighbour processor
        throw Error (ERR_OUT_OF_RANGE);
    }
    else
    {
        // Reset flag for neighbour processor when set
        if (isSubscribed(proc))
        {
            // Use bitwise XOR to reset bit
            subscribed ^= proc;
        }

        // Update flag for ring processor
        if (isSubscribed(RINGPROC) && 
            !isSubscribed(NEXTPROC) && !isSubscribed(PREVPROC))
        {
            // Reset flag for ring processor 
            // Use bitwise XOR to reset bit
            subscribed ^= RINGPROC;
        }

        // Update flag for torus processor
        if (isSubscribed(TORUSPROC) && 
            !isSubscribed(NORTHPROC) && !isSubscribed(EASTPROC) && 
            !isSubscribed(SOUTHPROC) && !isSubscribed(WESTPROC))
        {
            // Reset flag for torus processor 
            // Use bitwise XOR to reset bit
            subscribed ^= TORUSPROC;
        }
    }
}


// Method to update accuracy level and schedule node
void Node::updateAccuracy (int new_accuracy, Time time)
{
    /*-------------------------------------------------------+
    |  Accuracy Invariant:                                   |
    |  1. accuracy >= membrane->getAccuracy()                |
    |  2. accuratetime == NOTDEFINED ==>                     |
    |         accuracy == membrane->getAccuracy()            |
    |  3. accuracy > membrane->getAccuracy() ==>             |
    |         time - accuratetime < MAXACCURATETIME and      |
    |         membrane is excitable or will be excitable     |
    |         within MINACCURATIME microseconds              |
    |  4. MEDIUMACCURACY <= accuracy < HIGHACCURACY ==>      |
    |         node (or parent node) is registered as         |
    |         medium accuracy node                           |
    |  5. accuracy >= HIGHACCURACY ==>                       |
    |         node (or parent node) is registered as         |
    |         high accuracy node                             |
    |  6. accuracy >= HIGHACCURACY ==>                       |
    |         accuratetime is time when node was registered  | 
    |         as high accuracy node                          |
    |  7. accuracy == MAXACCURACY ==>                        |
    |         accuracy of parent node is MAXACCURACY         |
    +-------------------------------------------------------*/

    // Update accuracy and schedule only when new
    // accuracy is different from current accuracy
    // Scheduler ignores the scheduling of accurate nodes
    // Only nodes are registered when simulated locally
    if (new_accuracy != accuracy)
    {
        // Update accuracy and reschedule if necessary
        if (new_accuracy > accuracy)
        {
            // New accuracy is larger: reschedule if necessary
            if (new_accuracy >= HIGHACCURACY)
            {
                // Node should be registered as high accuracy node
                if (accuracy < HIGHACCURACY)
                {
                    // Notify parent of registering as high accuracy node
                    if (parent != NULL)
                    {
                        // Increase number of high accuracy child nodes
                        parent->incNrHighAccuracyChilds(time);
                    }
                    else
                    {
                        // Register only when simulated locally
                        if (isLocal())
                        {
                            // Register as high accuracy node
                            scheduler->registerHighAccuracy(this);
                        }
                    }
                }

                // Node should be unregistered as medium accuracy node
                if (accuracy >= MEDIUMACCURACY && accuracy < HIGHACCURACY)
                {
                    // Notify parent of unregistering as medium accuracy node
                    if (parent != NULL)
                    {
                        // Decrease number of medium accuracy child nodes
                        parent->decNrMediumAccuracyChilds(time);
                    }
                    else
                    {
                        // Nodes are only registered when simulated locally
                        if (isLocal())
                        {
                            // Node is registered as medium accuracy node
                            // Unregister as medium accuracy node
                            scheduler->unregisterMediumAccuracy(this);
                        }
                    }
                }

                // Notify parent of maximum accuracy
                if (new_accuracy == MAXACCURACY && parent != NULL)
                {
                    // Maximum accuracy required for parent node
                    parent->setAccuracy(MAXACCURACY,time);
                }
            }
            else // new_accuracy < HIGHACCURACY
            {
                if (new_accuracy >= MEDIUMACCURACY)
                {
                    // Node should be registered as medium accuracy node
                    if (accuracy < MEDIUMACCURACY)
                    {
                        // Notify parent of registering as medium accuracy node
                        if (parent != NULL)
                        {
                            // Increase number of medium child nodes
                            parent->incNrMediumAccuracyChilds(time);
                        }
                        else
                        {
                            // Node is currently not registered at all
                            // Register only when simulated locally
                            if (isLocal())
                            {
                                // Register as medium accuracy node
                                scheduler->registerMediumAccuracy(this);
                            }
                        }
                    }
                }
            }
        }
        else // new_accuracy < accuracy
        {
            // New accuracy is smaller: reschedule if necessary
            if (accuracy >= HIGHACCURACY && new_accuracy < HIGHACCURACY)
            {
                if (new_accuracy >= MEDIUMACCURACY)
                {
                    // Notify parent of registering as medium accuracy node
                    if (parent != NULL)
                    {
                        // Increase number of medium accuracy child nodes
                        parent->incNrMediumAccuracyChilds(time);
                    }
                    else
                    {
                        // Register only when simulated locally
                        if (isLocal())
                        {
                            // Register node as medium accuracy node
                            scheduler->registerMediumAccuracy(this);
                        }
                    }
                }

                // Notify parent of unregistering as high accuracy node
                if (parent != NULL)
                {
                    // Decrease number of high accuracy child nodes
                    parent->decNrHighAccuracyChilds(time);
                }
                else
                {
                    // Node is only registered when simulated locally
                    if (isLocal())
                    {
                        // Node is registered as high accuracy node
                        // Unregister node as high accuracy node
                        scheduler->unregisterHighAccuracy(this);
                    }
                }
            }
            else
            {
                // new_accuracy < accuracy < HIGHACCURACY
                if (accuracy >= MEDIUMACCURACY &&
                    new_accuracy < MEDIUMACCURACY)
                {
                    // Notify parent of unregistering as medium accuracy node
                    if (parent != NULL)
                    {
                        // Decrease number of medium accuracy child nodes
                        parent->decNrMediumAccuracyChilds(time);
                    }
                    else
                    {
                        // Node is only registered when simulated locally
                        if (isLocal())
                        {
                            // Node is registered as medium accuracy node
                            // Unregister node as medium accuracy node
                            scheduler->unregisterMediumAccuracy(this);
                        }
                    }
                }
            }
        }

        // Update simulation accuracy
        accuracy = new_accuracy;
    }
}


// Virtual method to set accuracy level and inform adjacent nodes
void Node::setAccuracy (int new_accuracy, Time time)
{
    /*----------------------------------------------------+
    | Update accuracy and schedule only when new accuracy |
    | is maximum accuracy or new accuracy is larger than  |
    | current accuracy and the membrane is probably not   |
    | refractory after MINACCURATETIME microseconds.      |
    +----------------------------------------------------*/
    if (new_accuracy == MAXACCURACY || new_accuracy > accuracy)
    {
        // Update accuracy level only when node state is
        // updated by this processor
        // Check if membrane behaviour exists
        if (isLocal() && membrane != NULL)
        {
            // Update accuracy level and schedule node 
            if (new_accuracy == MAXACCURACY || 
                !(membrane->isRefractory(time+MINACCURATETIME)))
            {
                // Update accuracy level and schedule node
                updateAccuracy (new_accuracy, time);
    
                // Keep track of high accuracy period
                if (accuratetime == NOTDEFINED && 
                    new_accuracy > membrane->getAccuracy())
                {
                    accuratetime = time;
                }
            }
        }

        // Notify local adjacent nodes when high accuracy is required
        if (new_accuracy > HIGHACCURACY)
        {
            // Send accuracy notification to local adjacent nodes
            list<Node*>::iterator n = adj_nodes->begin();
            while (n != adj_nodes->end())
            {
                // Send accuracy notifaction only to local nodes
                if ((*n)->isLocal())
                {
                    (*n)->setAccuracy(new_accuracy-1,time);
                }
                n++;
            }
        }
    }
}


// Virtual method to try to reset accuracy level to membrane accuracy
void Node::resetAccuracy (Time time)
{
    // Try to reset to membrane accuracy level
    int mem_accuracy = membrane->getAccuracy();
    if (mem_accuracy > accuracy)
    {
        // Set accuracy level to membrane accuracy and
        // notify adjacent nodes
        setAccuracy(mem_accuracy,time);
    }
    else
    {
        if (mem_accuracy < accuracy)
        {
            // Check if membrane stays refractory or 
            // if end of high accuracy period is reached
            if (membrane->isRefractory(time+MINACCURATETIME) ||
                (accuratetime != NOTDEFINED && 
                 time - accuratetime >= MAXACCURATETIME) )
            {
                // Set accuracy level to membrane accuracy
                updateAccuracy(mem_accuracy,time);
 
                // High accuracy period is not defined
                accuratetime = NOTDEFINED;
            }
        }
    }
}


// Virtual method to check accuracy invariant
bool Node::checkAccuracy() const
{
    /*-------------------------------------------------+
    | Strong Accuracy Invariant:                       |
    | 1. Required node accuracy is at least membrane   |
    |    accuracy                                      |
    | 2. If membrane is excitable, then required node  |
    |    accuracy one less than maximum accuracy of    |
    |    adjacent nodes with accuracy > HIGHACCURACY   |
    +-------------------------------------------------*/

    // Required accuracy is at least membrane accuracy
    int required = getMemAccuracy();

    // Update required accuracy when membrane is excitable
    if (membrane->isExcitable())
    {
        // Update required accuracy for adjacent nodes
        list<Node*>::iterator n = adj_nodes->begin();
        while (n != adj_nodes->end())
        {
            // Update required is when adjacent node has
            // accuracy > HIGHACCURACY
            if ((*n)->getAccuracy() > HIGHACCURACY)
            {
                required = max(required,(*n)->getAccuracy()-1);
            }

            // Next adjacent node
            n++;
        }
    }

    // Determine whether accuracy invariant is violated
    return (getAccuracy() >= required);
}


// Static method to set membrane capacitance
void Node::setMembraneCapacitance (double mcap)
{
    // Set membrane capacitance (unit microF/cm2)
    memcap = mcap;
}


// Static method to set tolerance for maximum error (iterative methods)
void Node::setMaxTolerance (double tolerance)
{
    // Set tolerance for maximum error
    maxtolerance = tolerance;
}


// Static method to set tolerance for average error (iterative methods)
void Node::setAverTolerance (double tolerance)
{
    // Set tolerance for average error
    avertolerance = tolerance;
}


// Static method to set maximum difference in Vmem (implicit methods)
void Node::setMaxDiffVmem (double tolerance)
{
    // Set maximum difference in membrane potential
    maxdiffvmem = tolerance;
}


// Static method to check stop criterion (iterative methods)
bool Node::checkStopCriterion()
{
    // Consistency check
    if (errorcounter == 0)
    {
        // Print warning message
        cerr << "WARNING: zero number of nodes to determine error!\n";

        // Define average error
        avererror = 0.0;
    }
    else
    {
        // Compute average error
        avererror = totalerror / errorcounter;
    }

    // Return stop criterion
    return (maxerror < maxtolerance && avererror < avertolerance);
}


// Static method to reset stop criterion
void Node::resetStopCriterion()
{
    // Reset maximum error, average error, total error and error counter
    maxerror = 0.0;
    avererror = 0.0;
    totalerror = 0.0;
    errorcounter = 0;
}


// Static method to reset alpha nominator and denom (Conjugate Gradient Method)
void Node::resetAlpha()
{
    // Reset alpha nominator and denominator
    alpha_nominator = 0.0;
    alpha_denominator = 0.0;
}


// Static method to reset beta nominator and denom (Conjugate Gradient Method)
void Node::resetBeta()
{
    // Reset beta nominator and denominator
    beta_nominator = 0.0;
    beta_denominator = 0.0;
}


// Static method to compute alpha (Conjugate Gradient Method)
void Node::computeAlpha()
{
    // Consistency check: check for zero division
    if (abs(alpha_denominator) < 10e-10)
    {
        // Avoid division by zero
        alpha = alpha_nominator;
    }
    else
    {
        // Compute alpha when denominator is non-zero
        alpha = alpha_nominator / alpha_denominator;
    }

    // Reset alpha nominator and denominator
    Node::resetAlpha();
}


// Static method to compute alpha (Conjugate Gradient Method)
void Node::computeBeta()
{
    // Consistency check: check for zero division
    if (abs(beta_denominator) < 10e-10)
    {
        // Avoid division by zero
        beta = beta_nominator;
    }
    else
    {
        // Compute beta when denominator is non-zero
        beta = beta_nominator / beta_denominator;
    }

    // Reset beta nominator and denominator
    Node::resetBeta();
}


// Static method to set static reference to scheduler
void Node::setScheduler (Scheduler *s)
{
    // Set reference to scheduler
    scheduler = s;
}


// Static method to set Jacobi iteration factor
void Node::setJacobiIterationFactor (double factor)
{
    // Set Jacobi iteration factor
    iterfactor = factor;
}


// Static method to set membrane current factor
void Node::setMembraneCurrentFactor (double factor)
{
    // Set membrane current factor
    memcurfactor = factor;
}


// Static method to get number of large time step updates
int Node::getNrLargeUpdates()
{
    return (counter_large_update);
}


// Static method to reset number of large time step updates
void Node::resetNrLargeUpdates()
{
    // Reset counter
    counter_large_update = 0;
}


// Static method to get number of small time step updates
int Node::getNrSmallUpdates()
{
    return (counter_small_update);
}


// Static method to reset number of small time step updates
void Node::resetNrSmallUpdates()
{
    // Reset counter
    counter_small_update = 0;
}


// Static method to set display dimensions
void Node::setDisplayDimensions (int width, int height)
{
    // Set display dimensions
    displaywidth = width;
    displayheight = height;
}


// Static method to set display offset and scale
void Node::setDisplayScale (int offsetx, int offsety, double scale)
{
    // Set offset and scale
    displayoffsetx = offsetx;
    displayoffsety = offsety;
    displayscale   = scale;
}


// DEBUG Method to print adjacent edge and node id's
void Node::printAdjacent ()
{
    cout << "Node " << node_id << " had adjacent nodes:\n";
    list<Node*>::iterator n = adj_nodes->begin();
    while (n != adj_nodes->end())
    {
        cout << "node " << (*n)->getId() << "\n";
        n++;
    }
}
