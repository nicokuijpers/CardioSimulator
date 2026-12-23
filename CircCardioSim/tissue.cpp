#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <list>
#include <cmath>
#include <ctime>
#include "settings.h"
#include "error.h"
#include "tokens.h"
#include "scanner.h"
#include "node.h"
#include "edge.h"
#include "membrane.h"
#include "mechanics.h"
#include "fiber.h"
#include "display.h"
#include "monitor.h"
#include "specification.h"
#include "configuration.h"
#include "scheduler.h"
#include "lookuptablemanager.h"
#include "compoundnode.h"
#include "communicator.h"
#include "tissue.h"
#include "circulation.h"

/*---------------------------------------------------------------+
| Class: Tissue                                                  |
| Class to store tissue parameters.                              |
|                                                                |
| Nico Kuijpers, November 6, 2000                                |
| Eindhoven University of Technology                             |
|                                                                |
| Update: event driven simulation                                |
| Nico Kuijpers, July 5, 2001                                    |
|                                                                |
| Bug fix: destroy scanner in methods read() and readState()     |
| Nico Kuijpers, December 14, 2001                               |
|                                                                |
| Update: configuration of sinus nodes                           |
| Nico Kuijpers, January 7, 2002                                 |
|                                                                |
| Update: method remodelElectrophysiology()                      |
| Nico Kuijpers, March 13, 2007                                  |
|                                                                |
| Write data to monitor files from start of simulation           |
| Nico Kuijpers, May 10, 2007                                    |
|                                                                |
| Method configureStimTimes(config,spec)                         |
| Method configureStimTimes(config,display)                      |
| Method configureStimTimes(idlist,stimtime,stiminterval,layer)  |
| Stimulation time and stimulation intervals for stimulation     |
| nodes A, B and C                                               |
| Nico Kuijpers, May 11, 2007                                    |
|                                                                |
| Stop criterion for implicit methods                            |
| Nico Kuijpers, May 30, 2007                                    |
|                                                                |
| Parameter startmonitortime added                               |
| Nico Kuijpers, August 15, 2008                                 |
|																 |
| Link to circAdapt is added	                                 |
| Evelien Hermeling, Okt 4, 2009                                 |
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

// Create files containing number of iterations for 
// Jacobi's iteration method and Conjugate Gradient method 
// when defined
// #define MEASURE


// Definition of static reference to look-up table manager
LookupTableManager *Tissue::lutman = NULL;


// Constructor
Tissue::Tissue() 
{
    // Default initialization
    initialize();
}


// Constructor
Tissue::Tissue(string filename)
{
    // Default initialization
    initialize();

    // Read tissue parameters from file
    CALL (read(filename),ERR_READERR);
}


// Protected method for default initialization
// This method should be called by constructors only
void Tissue::initialize()
{
    // Initialize tissue dimensions
    length = DEFTISSUELENGTH;
    width  = DEFTISSUEWIDTH;
    height = DEFTISSUEHEIGHT;

    // Initialize tissue mechanics
    tissue_force            = 0.0;
    tissue_stretch          = 1.0;
    tissue_force_target     = 0.0;
    tissue_stretch_target   = 1.0;
    isometric_stretch       = 1.0;
    mechanics_error         = 0.0;

    // Initialize number of nodes simulated by this processor
    nr_nodes = 0;

    // Initialize total number of nodes on level 0
    total_nr_nodes = 0;

    // Initialize simulation timesteps
    setTimesteps (SMALLTIMESTEP,MEDIUMTIMESTEP,LARGETIMESTEP);

    // Initialize simulation timesteps for membrane behaviour
    setMembraneTimesteps (SMALLMEMTIMESTEP,MEDIUMMEMTIMESTEP,LARGEMEMTIMESTEP);

    // Initialize number of extra iterations to update potentials
    setIterations (MAXNRITER,MEDNRITER,MINNRITER);

    // Initialize time step for mechanical behaviour
    setMechanicsTimestep (MECHANICSTIMESTEP);

    // Initialize correction parameter for isometric simulation
    setIsometricCorrection (ISOMETRICCORRECT);

    // Initialize correction parameter for isotonic simulation
    setIsotonicCorrection (ISOTONICCORRECT);

    // Initialize weighted average of potentials
    average_intpot = INITINTPOT;
    average_extpot = INITEXTPOT;

    // Initialize average work per node
    average_active_work = 0.0;
    average_total_work  = 0.0;

    // Initialize tissue work
    passive_tissue_work      = 0.0;
    active_tissue_work       = 0.0;
    total_active_tissue_work = 0.0;
    total_tissue_work        = 0.0;

    // Initialize number of layers in simulation graph
    nr_layers = NRLAYERS;

    // Initialize number of levels in hierarchical simulation graph
    nr_levels = NRLEVELS;

    // Initialize number of action potential fronts
    nr_ap_fronts = 0;

    // Initialize maximum simulation time step for each level
    for (int i = 0; i < MAXNRLEVELS; i++)
    {
        // Maximum simulation timestep in milliseconds
        deltaTmax[i] = 0.001*SMALLTIMESTEP;
    }

	// Initialize start time for monitor files
	startmonitortime = DEFSTARTMONITORTIME;

    // Initialize current simulation time for electrophysiological state
    simtime = DEFSTARTTIME;

    // Initialize number of iterations for current simulation time
    nr_iterations = 0;

    // Initialize cardiac cycle state
    setCardiacCycleState(RESTING);

    // Initialize numbers of nodes and edges on all layers and levels
    for (int level = 0; level < MAXNRLEVELS; level++)
    {
        // Number of nodes on each layer
        for (int layer = 0; layer < MAXNRLAYERS; layer++)
        {
            // Number of nodes simulated by this processor
            nr_levelnodes[layer][level] = 0;

            // Total number of nodes in tissue
            total_nr_levelnodes[layer][level] = 0;
        }

        // Total number of edges in longitudinal direction on each level
        total_nr_long_edges[level] = 0;

        // Total number of edges in transverse direction on each level
        total_nr_trans_edges[level] = 0;

        // Total number of edges in transmural direction on each level
        total_nr_transmur_edges[level] = 0;
    }

    // Initialize pointer to vector of pointers to all nodes on level 0
    all_nodes = NULL; 

    // Initialize pointer to vector of pointers to nodes on level 0 
    // simulated by this processor
    nodes = NULL;

    // Initialize pointer to 3D vector of pointers to nodes on all
    // layers and levels simulated by this processor
    levelnodes = NULL;

    // Initialize pointer to 3D vector of pointers to all nodes on all
    // layers and levels
    all_levelnodes = NULL;

    // Initialize pointer to 2D vector of pointers to all edges on all levels
    // in longitudinal direction
    long_edges = NULL;

    // Initialize pointer to 2D vector of pointers to all edges on all levels
    // in transverse direction
    trans_edges = NULL;

    // Initialize pointer to 2D vector of pointers to all edges on all levels
    // in transmural direction
    transmur_edges = NULL;

    // Initialize list of pointers to fibers
    fibers = NULL;

    // Initialize pointer to dummy membrane behaviour for remote nodes
    dummymembrane = NULL;

    // Initialize pointer to dummy mechanical behaviour for remote nodes
    dummymechanics = NULL;

	// Initialize reference to scheduler
	scheduler = NULL;
}


// Destructor
Tissue::~Tissue() 
{
    // Destroy vector of nodes
    destroyNodes();

    // Destroy vector of edges
    destroyEdges();

    // Destroy list of fibers
    destroyFibers();

    // Destroy dummy membrane behaviour for remote nodes
    if (dummymembrane != NULL)
    {
        delete dummymembrane;
        dummymembrane = NULL;
    }

    // Destroy dummy mechanical behaviour for remote nodes
    if (dummymechanics != NULL)
    {
        delete dummymechanics;
        dummymechanics = NULL;
    }
}


// Protected method to destroy all vectors of pointers to nodes
// This method should be called by destructors only
void Tissue::destroyNodes()
{
    // Destroy all nodes in tissue
    if (all_nodes != NULL)
    {
        // Delete all nodes in vector
        vector<Node*>::iterator n = all_nodes->begin();
        for (int i = 0; i < total_nr_nodes; i++) 
        {
            delete *n;
            n++;
        }

        // Delete vector of nodes
        delete all_nodes;
        all_nodes = NULL;

        // Update total number of nodes
        total_nr_nodes = 0;
    }

    // Destroy vector of nodes
    if (nodes != NULL)
    {
        // Update number of nodes
        nr_nodes = 0;

        // Destroy vector of nodes
        delete nodes;
        nodes = NULL;
    }

    // Destroy 3D vector of pointers to nodes on all 
    // layers and levels simulated by this processor
    if (levelnodes != NULL)
    {
        // Destroy 3D vector of pointers to nodes
        delete levelnodes;
        levelnodes = NULL;
    }

    // Destroy 3D vector of pointers to all nodes on all
    // layers and levels
    if (all_levelnodes != NULL)
    {
        // Destroy 3D vector of pointers to nodes
        delete all_levelnodes;
        all_levelnodes = NULL;
    }
}


// Protected method to destroy all vectors of pointers to edges
// This method should be called by destructors only
void Tissue::destroyEdges()
{
    // Destroy 2D vector of edges in longitudinal direction
    if (long_edges != NULL)
    {
        // Delete all edges in vector
        for (int level = 0; level < nr_levels; level++)
        {
            vector<Edge*>::iterator e = ((*long_edges)[level]).begin();
            for (int i = 0; i < total_nr_long_edges[level]; i++) 
            {
                delete *e;
                e++;
            }

            // Update number of edges in longitudinal direction
            total_nr_long_edges[level] = 0;
        }

        // Destroy 2D vector of edges in longitudinal direction
        delete long_edges;
        long_edges = NULL;
    }

    // Destroy 2D vector of edges in transverse direction
    if (trans_edges != NULL)
    {
        // Delete all edges in vector
        for (int level = 0; level < nr_levels; level++)
        {
            vector<Edge*>::iterator e = ((*trans_edges)[level]).begin();
            for (int i = 0; i < total_nr_trans_edges[level]; i++) 
            {
                delete *e;
                e++;
            }

            // Update number of edges in transverse direction
            total_nr_trans_edges[level] = 0;
        }

        // Destroy 2D vector of edges in transverse direction
        delete trans_edges;
        trans_edges = NULL;
    }

    // Destroy 2D vector of edges in transmural direction
    if (transmur_edges != NULL)
    {
        // Delete all edges in vector
        for (int level = 0; level < nr_levels; level++)
        {
            vector<Edge*>::iterator e = ((*transmur_edges)[level]).begin();
            for (int i = 0; i < total_nr_transmur_edges[level]; i++) 
            {
                delete *e;
                e++;
            }

            // Update number of edges in transmural direction
            total_nr_transmur_edges[level] = 0;
        }

        // Destroy 2D vector of edges in transmural direction
        delete transmur_edges;
        transmur_edges = NULL;
    }
}


// Protected method to destroy fibers
// This method should be called by destructors only
void Tissue::destroyFibers()
{
    // Destroy all fibers
    if (fibers != NULL)
    {
        // Destroy all fibers in list
        list<Fiber*>::iterator f = fibers->begin();
        while (f != fibers->end())
        {
            delete *f;
            f++;
        }

        // Destroy list of pointers to fibers
        delete fibers;
        fibers = NULL;
    }
}


// Virtual method to create tissue
void Tissue::create (Specification *spec, Control *control,
                     Communicator *comm)
{
    // Consistency check: check whether specification parameters exist
    if (spec == NULL)
    {
        // ERROR: No specification parameters
        cerr << "ERROR: No specification parameters\n";

        // Generate error message
        throw Error (ERR_NOTINITIALIZED);
    }

    // Consistency check: check whether control parameters exist
    if (control == NULL)
    {
        // ERROR: No control parameters
        cerr << "ERROR: No control parameters\n";

        // Generate error message
        throw Error (ERR_NOTINITIALIZED);
    }

    // Set number of layers in simulation graph
    if (control->getNrLayers() <= MAXNRLAYERS)
    {
        // Set number of layers
        nr_layers = control->getNrLayers();
    }
    else
    {
        // Print warning message
        cerr << "WARNING: Maximum number of layers is ";
        cerr << MAXNRLAYERS << "!\n";

        // Set number of layers to maximum
        nr_layers = MAXNRLAYERS;
    }

    // Set number of levels in hierarchical simulation graph
    if (control->getNrLevels() <= MAXNRLEVELS)
    {
        // Set number of levels
        nr_levels = control->getNrLevels();
    }
    else
    {
        // Print warning message
        cerr << "WARNING: Maximum number of levels is ";
        cerr << MAXNRLEVELS << "!\n";

        // Set number of levels to maximum
        nr_levels = MAXNRLEVELS;
    }

    // Allocate memory for vector of pointers to all nodes on level 0
    all_nodes = new vector<Node *>(MAXNRNODES);

    // Allocate memory for vector of pointers to nodes on level 0 
    // simulated by this processor
    nodes = new vector<Node *>(MAXNRNODES);

    // Allocate memory for 3D vector of pointers to nodes on all
    // layers and levels simulated by this processor
    levelnodes = new vector< vector< vector<Node*> > >(nr_layers,
                             vector< vector<Node*> >(nr_levels,
                             vector<Node*>(MAXNRNODES)));

    // Allocate memory for 3D vector of pointers to all nodes on all
    // layers and levels
    all_levelnodes = new vector< vector< vector<Node*> > >(nr_layers,
                                 vector< vector<Node*> >(nr_levels,
                                 vector<Node*>(MAXNRNODES)));

    // Allocate memory for 2D vector of pointers to all edges on all levels
    // in longitudinal direction
    long_edges = new vector< vector<Edge*> >(nr_levels,
                             vector<Edge*>(MAXNREDGES));

    // Allocate memory for 2D vector of pointers to all edges on all levels
    // in transverse direction
    trans_edges = new vector< vector<Edge*> >(nr_levels,
                              vector<Edge*>(MAXNREDGES));

    // Allocate memory for 2D vector of pointers to all edges on all levels
    // in transmural direction
    transmur_edges = new vector< vector<Edge*> >(nr_levels,
                                 vector<Edge*>(MAXNREDGES));

    // Create list of pointers to fibers
    fibers = new list<Fiber*>();

    // Set Jacobi iteration factor for explicit Jacobi iteration method
    Node::setJacobiIterationFactor(control->getJacobiIterationFactor());

    // Set membrane current factor to control influence of adjacent nodes
    Node::setMembraneCurrentFactor(control->getMembraneCurrentFactor());

    // Set tolerance for maximum error (iterative methods)
    Node::setMaxTolerance(control->getMaxTolerance());

    // Set tolerance for average error (iterative methods)
    Node::setAverTolerance(control->getAverTolerance());

    // Set maximum difference in membrane potential (implicit methods)
    Node::setMaxDiffVmem(control->getMaxDiffVmem());

    // Distinguish between isometric and isotonic simulation
    // Cardiac cycle simulation is initially isotonic
    if (spec->isometricSimulation())
    {
        // Isometric simulation
        setIsometricSimulation();
    }
	else if (spec->circAdaptSimulation())
	{
		// CircAdapt cardiac cycle simulations are considered to be 
		// quasi-static, i.e. quasi-isometric
		setIsometricSimulation();
	}
    else
    {
        // Isotonic simulation
        setIsotonicSimulation();
    }

    // Set correction parameter for isometric simulation
    setIsometricCorrection(control->getIsometricCorrection());

    // Set correction parameter for isotonic simulation
    setIsotonicCorrection(control->getIsotonicCorrection());

    // Set correction parameter for isotonic force applied to node
    Fiber::setIsotonicCorrectionNode(control->getIsotonicCorrectionNode());

    // Set or reset electroporation flag for membrane
    if (spec->defibDefined())
    {
        // Set electroporation flag
        Membrane::setElectroporation();
    }
    else
    {
        // Reset electroporation flag
        Membrane::resetElectroporation();
    }

    // Set or reset flag to update position of nodes
    if (control->updateNodePosition())
    {
        // Set flag to update position of nodes
        Fiber::setUpdateNodePositionFlag();
    }
    else
    {
        // Reset flag to update position of nodes
        Fiber::resetUpdateNodePositionFlag();
    }
}


// Method to set length, width and height of tissue
void Tissue::setDimensions (double l, double w, double h) 
{
    length = l;
    width  = w;
    height = h;
}


// Method to draw state of tissue
void Tissue::drawState (Display *display, int choice) 
{
    // Check whether tissue is created
    if (nr_nodes == 0) 
    {
        throw Error (ERR_NOTINITIALIZED);
    }

    // Check whether display exists
    if (display == NULL) 
    {
        throw Error (ERR_NODISPLAY);
    }

    // Draw state of all nodes depending on choice
    vector<Node*>::iterator n;
    switch (choice)
    {
        case DISPLAYSTATE:
             // Draw state of all nodes
             n = nodes->begin();
             for (int i = 0; i < nr_nodes; i++) 
             {
                 (*n)->drawState(display);
                 n++;
             }
             break;
        case DISPLAYMEMPOT:
             // Draw membrane potential of all nodes
             n = nodes->begin();
             for (int i = 0; i < nr_nodes; i++) 
             {
                 (*n)->drawMemPotential(display);
                 n++;
             }
             break;
        case DISPLAYINTPOT:
             // Draw internal potential of all nodes
             n = nodes->begin();
             for (int i = 0; i < nr_nodes; i++) 
             {
                 (*n)->drawIntPotential(display);
                 n++;
             }
             break;
        case DISPLAYEXTPOT:
             // Draw external potential of all nodes
             n = nodes->begin();
             for (int i = 0; i < nr_nodes; i++) 
             {
                 (*n)->drawExtPotential(display);
                 n++;
             }
             break;
        case DISPLAYMEMCUR:
             // Draw membrane current of all nodes
             n = nodes->begin();
             for (int i = 0; i < nr_nodes; i++) 
             {
                 (*n)->drawMemCurrent(display);
                 n++;
             }
             break;
        case DISPLAYINTCUR:
             // Draw internal current of all nodes
             n = nodes->begin();
             for (int i = 0; i < nr_nodes; i++) 
             {
                 (*n)->drawIntCurrent(display);
                 n++;
             }
             break;
        case DISPLAYEXTCUR:
             // Draw external current of all nodes
             n = nodes->begin();
             for (int i = 0; i < nr_nodes; i++) 
             {
                 (*n)->drawExtCurrent(display);
                 n++;
             }
             break;
        case DISPLAYFORCE:
             // Draw force of all nodes
             n = nodes->begin();
             for (int i = 0; i < nr_nodes; i++) 
             {
                 (*n)->drawForce(display);
                 n++;
             }
             break;
        case DISPLAYSTRETCH:
             // Draw stretch of all nodes
             n = nodes->begin();
             for (int i = 0; i < nr_nodes; i++) 
             {
                 (*n)->drawStretch(display);
                 n++;
             }
             break;
        case DISPLAYSARCOMERELENGTH:
             // Draw sarcomere length of all nodes
             n = nodes->begin();
             for (int i = 0; i < nr_nodes; i++) 
             {
                 (*n)->drawSarcomereLength(display);
                 n++;
             }
             break;
        case DISPLAYCALCIUM:
             // Draw intracellular calcium concentration of all nodes
             n = nodes->begin();
             for (int i = 0; i < nr_nodes; i++) 
             {
                 (*n)->drawCalciumConcentration(display);
                 n++;
             }
             break;
        case DISPLAYACCURACY:
             // Draw simulation accuracy of all nodes
             n = nodes->begin();
             for (int i = 0; i < nr_nodes; i++) 
             {
                 (*n)->drawAccuracy(display);
                 n++;
             }
             break;
        default:
             // Draw state of all nodes
             n = nodes->begin();
             for (int i = 0; i < nr_nodes; i++) 
             {
                 (*n)->drawState(display);
                 n++;
             }
             break;
    } // switch (choice)
}


// Method to draw tissue configuration
void Tissue::drawConfig (Display *display) 
{
    // Check whether tissue is created
    if (nr_nodes == 0) 
    {
        throw Error (ERR_NOTINITIALIZED);
    }

    // Check whether display exists
    if (display == NULL) 
    {
        throw Error (ERR_NODISPLAY);
    }

    // Draw configuration type of all nodes
    vector<Node*>::iterator n = nodes->begin();
    for (int i = 0; i < nr_nodes; i++) 
    {
        (*n)->drawConfig(display);
        n++;
    }
}


// Method to draw first active times for entire tissue
void Tissue::drawActive (Display *display) 
{
    // Check whether tissue is created
    if (nr_nodes == 0) 
    {
        throw Error (ERR_NOTINITIALIZED);
    }

    // Check whether display exists
    if (display == NULL) 
    {
        throw Error (ERR_NODISPLAY);
    }

    // Draw first active time for all nodes
    vector<Node*>::iterator n = nodes->begin();
    for (int i = 0; i < nr_nodes; i++) 
    {
        (*n)->drawActive(display);
        n++;
    }
}


// Method to draw action potential fronts
void Tissue::drawApFronts (Display *display) 
{
    // Check whether tissue is created
    if (nr_nodes == 0) 
    {
        throw Error (ERR_NOTINITIALIZED);
    }

    // Check whether display exists
    if (display == NULL) 
    {
        throw Error (ERR_NODISPLAY);
    }

    // Draw action potential front for all nodes
    vector<Node*>::iterator n = nodes->begin();
    for (int i = 0; i < nr_nodes; i++) 
    {
        (*n)->drawApFront(display);
        n++;
    }
}


// Method to draw schedule sets
void Tissue::drawScheduleSets (Display *display) 
{
    // Check whether tissue is created
    if (nr_nodes == 0) 
    {
        throw Error (ERR_NOTINITIALIZED);
    }

    // Check whether display exists
    if (display == NULL) 
    {
        throw Error (ERR_NODISPLAY);
    }

    // Draw schedule set for all nodes
    vector<Node*>::iterator n = nodes->begin();
    for (int i = 0; i < nr_nodes; i++) 
    {
        (*n)->drawScheduleSet(display);
        n++;
    }
}


// Method to draw schedule sets
void Tissue::drawMaxDiffMempot (Display *display) 
{
    // Check whether tissue is created
    if (nr_nodes == 0) 
    {
        throw Error (ERR_NOTINITIALIZED);
    }

    // Check whether display exists
    if (display == NULL) 
    {
        throw Error (ERR_NODISPLAY);
    }

    // Draw maximum difference in membrane potential for all nodes
    vector<Node*>::iterator n = nodes->begin();
    for (int i = 0; i < nr_nodes; i++) 
    {
        (*n)->drawMaxDiffMempot(display);
        n++;
    }
}


// Private, recursive method to set action potential front
void Tissue::setApFront (Node *node, int ap_front)
{
    // Declarations
    list<Node*> *adj_nodes;
    list<Node*>::iterator a;

    // Set AP front for node
    node->setApFront(ap_front);

    // Set AP front for maximum accuracy adjacent nodes
    adj_nodes = node->getAdjacentNodes();
    a = adj_nodes->begin();
    while (a != adj_nodes->end())
    {
        // Set AP front for adjacent node when not defined
        if ((*a)->getAccuracy() == MAXACCURACY && 
            (*a)->getApFront() == NOTDEFINED)
        {
            // Recursively set AP front for adjacent node
            setApFront(*a,ap_front);
        }

        // Next adjacent node
        a++;
    }
}

                
// Method to update action potential fronts
void Tissue::updateApFronts()
{
    /*----------------------------------------------------+
    | After completion of invocation of this method, each |
    | node which has a maximum simulation accuracy is     |
    | assigned to an action potential front. Maximum      |
    | accuracy nodes that are connected to each other     |
    | belong to the same action potential front.          |
    +----------------------------------------------------*/
    // Consistency check
    if (scheduler == NULL)
    {
        // Error: no scheduler
        cerr << "ERROR: No scheduler\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Declarations
    list<Node*> *highaccuracylist;    // reference to high accuracy nodes
    list<Node*> *accuratenodeslist;   // reference to accurate nodes
    list<Node*> *nodelist;            // list of nodes to be updated
    list<Node*>::iterator p;          // iterator over list of nodes

    // Reset action potential front for all nodes
    vector<Node*>::iterator n = nodes->begin();
    for (int i = 0; i < nr_nodes; i++) 
    {
        (*n)->resetApFront();
        n++;
    }

    // Create list of maximum accuracy nodes
    nodelist = new list<Node*>;

    // List begins with maximum accuracy nodes from list of high accuracy nodes
    highaccuracylist = scheduler->getHighAccuracy();
    p = highaccuracylist->begin();
    while (p != highaccuracylist->end())
    {
        if ((*p)->getAccuracy() == MAXACCURACY)
        {
            // Add maximum accuracy node to list
            nodelist->insert(nodelist->end(),*p);
        }
        p++;
    }

    // Add maximum accuracy nodes from list of accurate nodes
    accuratenodeslist = scheduler->getAccurateNodes();
    p = accuratenodeslist->begin();
    while (p != accuratenodeslist->end())
    {
        if ((*p)->getAccuracy() == MAXACCURACY)
        {
            // Add maximum accuracy node to list
            nodelist->insert(nodelist->end(),*p);
        }
        p++;
    }

    // Reset number of action potential fronts
    nr_ap_fronts = 0;

    // Set AP front for all maximum accuracy nodes
    p = nodelist->begin();
    while (p != nodelist->end())
    {
        // Set AP front when not defined
        if ((*p)->getApFront() == NOTDEFINED)
        {
            // Set AP front
            setApFront(*p,nr_ap_fronts);

            // Increase number of AP fronts
            nr_ap_fronts++;
        }

        // Next maximum accuracy node
        p++;
    }

    // Destroy list of maximum accuracy nodes
    delete nodelist;
}


// Private method to configure nodes from list of node id's
void Tissue::configureIdlist (list<NodeId> *idlist, NodeType type, int layer)
{
    // Consistency check
    if (idlist == NULL)
    {
        throw Error (ERR_NOTINITIALIZED);
    }

    // Declarations
    Node *node;

    // Configure nodes from list
    list<NodeId>::iterator i = idlist->begin();
    while (i != idlist->end())
    {
        // Recover pointer to node (level 0)
        node = getNode(*i,layer,0);

        // Set type for node
        if (node != NULL) 
        {
            node->setType(type);
        }

        // Next node id in list
        i++;
    }
}


// Method to configure tissue
void Tissue::configure (Configuration *config) 
{
    // Declarations
    list<NodeId> *idlist;  // Pointer to list of node id's

    // Check whether tissue is created
    if (nr_nodes == 0) 
    {
        cerr << "ERROR: Tissue not created\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Check whether configuration exists
    if (config == NULL) 
    {
        cerr << "ERROR: Configuration does not exist\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Check whether scheduler exists
    if (scheduler == NULL)
    {
        cerr << "ERROR: Scheduler does not exist\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Configure all layers of the simulation graph
    for (int layer = 0; layer < getNrLayers(); layer++)
    {
        // Configure stimulation nodes A from list
        idlist = config->getStimnodesA(layer);
        CALL(configureIdlist(idlist,STIMNODEA,layer),ERR_FUNCERROR);

        // Configure stimulation nodes B from list
        idlist = config->getStimnodesB(layer);
        CALL(configureIdlist(idlist,STIMNODEB,layer),ERR_FUNCERROR);

        // Configure stimulation nodes C from list
        idlist = config->getStimnodesC(layer);
        CALL(configureIdlist(idlist,STIMNODEC,layer),ERR_FUNCERROR);

        // Configure semi-dead nodes from list
        idlist = config->getSemiDeadnodes(layer);
        CALL(configureIdlist(idlist,SEMIDEADNODE,layer),ERR_FUNCERROR);

        // Configure full-dead nodes from list
        idlist = config->getFullDeadnodes(layer);
        CALL(configureIdlist(idlist,FULLDEADNODE,layer),ERR_FUNCERROR);

        // Configure refractory nodes from list
        idlist = config->getRefracnodes(layer);
        CALL(configureIdlist(idlist,REFRACNODE,layer),ERR_FUNCERROR);

        // Configure reentry nodes from list
        idlist = config->getReentrynodes(layer);
        CALL(configureIdlist(idlist,REENTRYNODE,layer),ERR_FUNCERROR);

        // Configure monitor nodes from list
        idlist = config->getMonitornodes(layer);
        CALL(configureIdlist(idlist,MONITORNODE,layer),ERR_FUNCERROR);

        // Configure sinus nodes from list
        idlist = config->getSinusnodes(layer);
        CALL(configureIdlist(idlist,SINUSNODE,layer),ERR_FUNCERROR);

        // Configure accurate nodes from list
        idlist = config->getAccuratenodes(layer);
        CALL(configureIdlist(idlist,ACCURATENODE,layer),ERR_FUNCERROR);

        // Configure anodal nodes from list
        idlist = config->getAnodalnodes(layer);
        CALL(configureIdlist(idlist,ANODALNODE,layer),ERR_FUNCERROR);

        // Configure cathodal nodes from list
        idlist = config->getCathodalnodes(layer);
        CALL(configureIdlist(idlist,CATHODALNODE,layer),ERR_FUNCERROR);
    }

    // Update conductivity factor for all nodes
    CALL(updateConductFactors(),ERR_FUNCERROR);
}


// Method to configure tissue after creation using display
void Tissue::configure (Configuration *config, Display *display) 
{
    // Declarations
    Node *node;

    // Check whether tissue is created
    if (nr_nodes == 0) 
    {
        throw Error (ERR_NOTINITIALIZED);
    }

    // Check whether configuration exists
    if (config == NULL) 
    {
        throw Error (ERR_NOTINITIALIZED);
    }

    // Check whether display exists
    if (display == NULL) 
    {
        throw Error (ERR_NODISPLAY);
    }

    // Configure tissue
    CALL (configure(config),ERR_FUNCERROR);

    // Draw tissue configuration
    CALL (drawConfig(display),ERR_FUNCERROR);

    // Configure stimulation nodes A
    cout << "\nSelect stimulation nodes A by pressing left mouse button\n";
    cout << "Press right mouse button when done\n";
    do
    {
        node = selectNode (display,STIMNODEACOLOR);
        if (node != NULL)
        {
            // The same node should not appear twice in list of stimnodes A
            if (!node->isType(STIMNODEA)) 
            {
                // Add stimulation node to layer 0
                node->setType(STIMNODEA);
                config->addStimnodeA(node,0);
            }
        }
    } 
    while (node != NULL);

    // Configure stimulation nodes B
    cout << "\nSelect stimulation nodes B by pressing left mouse button\n";
    cout << "Press right mouse button when done\n";
    do
    {
        node = selectNode (display,STIMNODEBCOLOR);
        if (node != NULL)
        {
            // The same node should not appear twice in list of stimnodes B
            if (!node->isType(STIMNODEB)) 
            {
                // Add stimulation node to layer 0
                node->setType(STIMNODEB);
                config->addStimnodeB(node,0);
            }
        }
    } 
    while (node != NULL);

    // Configure stimulation nodes C
    cout << "\nSelect stimulation nodes C by pressing left mouse button\n";
    cout << "Press right mouse button when done\n";
    do
    {
        node = selectNode (display,STIMNODECCOLOR);
        if (node != NULL)
        {
            // The same node should not appear twice in list of stimnodes C
            if (!node->isType(STIMNODEC)) 
            {
                // Add stimulation node to layer 0
                node->setType(STIMNODEC);
                config->addStimnodeC(node,0);
            }
        }
    } 
    while (node != NULL);

    // Configure semi-dead nodes
    cout << "\nSelect semi-dead nodes by pressing left mouse button\n";
    cout << "Press right mouse button when done\n";
    do
    {
        node = selectNode (display,SEMIDEADNODECOLOR);
        if (node != NULL)
        {
            // The same node should not appear twice in list of semi-dead nodes
            if (!node->isType(SEMIDEADNODE))
            {
                // Add dead node to layer 0
                node->setType(SEMIDEADNODE);
                config->addSemiDeadnode(node,0);
            }
        }
    } 
    while (node != NULL);

    // Configure full-dead nodes
    cout << "\nSelect full-dead nodes by pressing left mouse button\n";
    cout << "Press right mouse button when done\n";
    do
    {
        node = selectNode (display,FULLDEADNODECOLOR);
        if (node != NULL)
        {
            // The same node should not appear twice in list of full-dead nodes
            if (!node->isType(FULLDEADNODE))
            {
                // Add dead node to layer 0
                node->setType(FULLDEADNODE);
                config->addFullDeadnode(node,0);
            }
        }
    } 
    while (node != NULL);

    // Configure refractory nodes
    cout << "\nSelect refractory nodes by pressing left mouse button\n";
    cout << "Press right mouse button when done\n";
    do
    {
        node = selectNode (display,REFRACNODECOLOR);
        if (node != NULL)
        {
            // The same node should not appear twice in list of refractory nodes
            if (!node->isType(REFRACNODE))
            {
                // Add refractory node to layer 0
                node->setType(REFRACNODE);
                config->addRefracnode(node,0);
            }
        }
    } 
    while (node != NULL);

    // Configure reentry nodes
    cout << "\nSelect reentry nodes by pressing left mouse button\n";
    cout << "Press right mouse button when done\n";
    do
    {
        node = selectNode (display,REENTRYNODECOLOR);
        if (node != NULL)
        {
            // The same node should not appear twice in list of reentry nodes
            if (!node->isType(REENTRYNODE))
            {
                // Add reentry node to layer 0
                node->setType(REENTRYNODE);
                config->addReentrynode(node,0);
            }
        }
    } 
    while (node != NULL);

    // Configure sinus nodes (sino-atrial node)
    cout << "\nSelect sino-atrial node by pressing left mouse button\n";
    cout << "Press right mouse button when done\n";
    do
    {
        node = selectNode (display,SINUSNODECOLOR);
        if (node != NULL)
        {
            // The same node should not appear twice in list of sinus nodes
            if (!node->isType(SINUSNODE))
            {
                // Add sinus node to layer 0
                node->setType(SINUSNODE);
                config->addSinusnode(node,0);
            }
        }
    } 
    while (node != NULL);

    // Configure accurate nodes
    cout << "\nSelect accurate nodes by pressing left mouse button\n";
    cout << "Press right mouse button when done\n";
    do
    {
        node = selectNode (display,ACCURATENODECOLOR);
        if (node != NULL)
        {
            // The same node should not appear twice in list of accurate nodes
            if (!node->isType(ACCURATENODE))
            {
                // Add accurate node to layer 0
                node->setType(ACCURATENODE);
                config->addAccuratenode(node,0);
            }
        }
    } 
    while (node != NULL);

    // Configure anodal nodes
    cout << "\nSelect anodal nodes (defibrillation) by pressing ";
    cout << "left mouse button\n";
    cout << "Press right mouse button when done\n";
    do
    {
        node = selectNode (display,ANODALNODECOLOR);
        if (node != NULL)
        {
            // The same node should not appear twice in list of anodal nodes
            if (!node->isType(ANODALNODE))
            {
                // Add accurate node to layer 0
                node->setType(ANODALNODE);
                config->addAnodalnode(node,0);
            }
        }
    } 
    while (node != NULL);

    // Configure cathodal nodes
    cout << "\nSelect cathodal nodes (defibrillation) by pressing ";
    cout << "left mouse button\n";
    cout << "Press right mouse button when done\n";
    do
    {
        node = selectNode (display,CATHODALNODECOLOR);
        if (node != NULL)
        {
            // The same node should not appear twice in list of cathodal nodes
            if (!node->isType(CATHODALNODE))
            {
                // Add cathodal node to layer 0
                node->setType(CATHODALNODE);
                config->addCathodalnode(node,0);
            }
        }
    } 
    while (node != NULL);

    // Configure monitor nodes
    cout << "\nSelect monitor nodes by pressing left mouse button\n";
    cout << "Press right mouse button when done\n";
    do
    {
        node = selectNode (display,MONITORNODECOLOR);
        if (node != NULL)
        {
            // The same node should not appear twice in list of monitor nodes
            if (!node->isType(MONITORNODE))
            {
                // Add monitor node to layer 0
                node->setType(MONITORNODE);
                config->addMonitornode(node,0);
            }
        }
    } 
    while (node != NULL);
}


// Private method to configure stimulation times for nodes in id list
void Tissue::configureStimTimes(list<NodeId> *idlist, Time stimtime,
                                Time stiminterval, int layer)
{
    // Declarations
    Node *node;

    // Consistency check
    if (idlist == NULL)
    {
        throw Error (ERR_NOTINITIALIZED);
    }

    // Consistency check: check layer
    if (layer < 0 || layer >= nr_layers)
    {
        cerr << "ERROR: Request for layer " << layer;
        cerr << " while number of layers is " << nr_layers << "\n";
        throw Error (ERR_OUT_OF_RANGE);
    }

    // Set stimulation time and stimulation interval
    list<NodeId>::iterator i = idlist->begin();
    while (i != idlist->end())
    {
        // Recover stimulation node (level 0)
        node = getNode(*i,layer,0);
        if (node != NULL)
        {
            // Set stimulation time and stimulation interval
            CALL(node->setStimulation(stimtime,stiminterval),
                 ERR_FUNCERROR);
        }

        // Next stimulation node id
        i++;
    }
}


// Method to configure stimulation times
void Tissue::configureStimTimes(Configuration *config, Specification *spec) 
{
    // Declarations
    Time          stimtime, stiminterval;
    list<NodeId> *idlist;

    // Check whether tissue is created
    if (nr_nodes == 0) 
    {
        throw Error (ERR_NOTINITIALIZED);
    }

    // Check whether configuration exists
    if (config == NULL) 
    {
        throw Error (ERR_NOTINITIALIZED);
    }

    // Check whether specification exists
    if (spec == NULL) 
    {
        throw Error (ERR_NOTINITIALIZED);
    }

    // Configure stimulation nodes for all layers
    for (int layer = 0; layer < getNrLayers(); layer++)
    {
        // Define stimulation time and interval for stimulation nodes A
        idlist       = config->getStimnodesA(layer);
        stimtime     = spec->getStimTimeA();
        stiminterval = spec->getStimIntervalA();
        configureStimTimes(idlist,stimtime,stiminterval,layer);

        // Define stimulation time and interval for stimulation nodes B
        idlist       = config->getStimnodesB(layer);
        stimtime     = spec->getStimTimeB();
        stiminterval = spec->getStimIntervalB();
        configureStimTimes(idlist,stimtime,stiminterval,layer);

        // Define stimulation time and interval for stimulation nodes C
        idlist       = config->getStimnodesC(layer);
        stimtime     = spec->getStimTimeC();
        stiminterval = spec->getStimIntervalC();
        configureStimTimes(idlist,stimtime,stiminterval,layer);
    }
}


// Method to configure stimulation times using display
void Tissue::configureStimTimes(Configuration *config, Display *display) 
{
    // Declarations
    Node         *node;
    list<NodeId> *idlist;
    list<NodeId>::iterator i;
    bool leftpressed, rightpressed;
    int  xpos, ypos;
    bool inputstimtimes;
    Time stimtime, stiminterval;

    // Check whether tissue is created
    if (nr_nodes == 0) 
    {
        throw Error (ERR_NOTINITIALIZED);
    }

    // Check whether configuration exists
    if (config == NULL) 
    {
        throw Error (ERR_NOTINITIALIZED);
    }

    // Check whether display exists
    if (display == NULL) 
    {
        throw Error (ERR_NODISPLAY);
    }

    // Get pointer to list of stimulation nodes A (layer 0)
    idlist = config->getStimnodesA(0);

    // Ask user whether configuration times should be entered
    // for each individual node
    cout << "\nEnter stimulation times for each node? ";
    cout << "(left mouse = yes, right mouse = no)\n";
    do
    {
        CALL (display->mouseInput(&leftpressed,&rightpressed,&xpos,&ypos),
              ERR_FUNCERROR);
    } 
    while (leftpressed == false && rightpressed == false);

    // User input when left mouse button is pressed
    inputstimtimes = leftpressed;
    if (inputstimtimes)
    {
        // Define stimulation times for all stimulation nodes
        i = idlist->begin();
        while (i != idlist->end())
        {
            // Recover pointer to node (layer 0 and level 0)
            node = getNode(*i,0,0);
            if (node != NULL)
            {
                // Highlight current node on display
                CALL (node->drawHighlight(display),ERR_FUNCERROR);

                // Print message on screen
                cout << "Stimulation time for highlighted ";
                cout << "stimulation node in microsecs: ";

                // User input stimulation time
                cin >> stimtime;

                // Print message on screen
                cout << "Stimulation interval for highlighted ";
                cout << "stimulation node in microsecs: ";

                // User input stimulation interval
                cin >> stiminterval;

                // Set stimulation time and stimulation interval
                CALL(node->setStimulation(stimtime,stiminterval),
                     ERR_FUNCERROR);

                // Draw configuration type for current node
                CALL (node->drawConfig(display),ERR_FUNCERROR);
            }
        }

        // Next stimulation node id
        i++;
    }
    else
    {
        // User input: stimulation time
        cout << "Stimulation time in microseconds: ";
        cin >> stimtime;
 
        // User input: stimulation interval
        cout << "Stimulation interval in microseconds: ";
        cin >> stiminterval;

        // Configure stimulation times for all nodes in list (layer 0)
        configureStimTimes(idlist,stimtime,stiminterval,0);
    }
}


// Virtual method to configure spiral (implemented for class BlockTissue)
void Tissue::configureSpiral(Specification *spec)
{
    // This method is only implemented for class BlockTissue
    cerr << "WARNING: Method configureSpiral() implemented for ";
    cerr << "class BlockTissue only!\n";
}


// Method to select node within tissue 
Node *Tissue::selectNode(Display *display, int color) 
{
    // Declarations 
    bool  leftpressed;   // True when left mouse button pressed
    bool  rightpressed;  // True when right mouse button pressed
    int   xpos;          // X-position of mouse on display
    int   ypos;          // Y-position of mouse on display
    Node *node;          // Pointer to selected node 
    Node *prevnode;      // Pointer to previously selected node
    
    // Check if display exists
    if (display == NULL) 
    {
        throw Error (ERR_NODISPLAY);
    }

    // Draw state of tissue
    CALL (drawConfig(display),ERR_FUNCERROR);

    // Initialize boolean variables to indicate mouse state
    leftpressed = false;
    rightpressed = false;

    // Initialize pointer to selected node
    node = NULL;

    // Initialize pointer to previously selected node
    prevnode = NULL;

    // Select node
    while ((leftpressed == false) && (rightpressed == false)) 
    {
        // Recover mouse input
        CALL (display->mouseInput(&leftpressed,&rightpressed,&xpos,&ypos),
              ERR_FUNCERROR);

        // Find node in tissue
        node = firstNode();
        bool found = false;
        while ((node != NULL) && (found == false)) 
        {
             if (node->onPosition(xpos,ypos)) 
             {
                 found = true;
                 if (node != prevnode) 
                 {
                     // Redraw previously selected node
                     if (prevnode != NULL) 
                     {
                         CALL (prevnode->drawConfig(display),ERR_FUNCERROR);
                     }

                     // Highlight currently selected node
                     CALL (node->drawHighlight(display),ERR_FUNCERROR);

                     // Update previously selected node
                     prevnode = node;
                 }
             }
             else 
             {
                 node = nextNode();
             }
        }
    }

    if (node != NULL) 
    {
        if (leftpressed) 
        {
            // Node selected
            // Color node
            CALL (node->drawNode(display,color),ERR_FUNCERROR);
        }
        else 
        {  
            // Node not selected
            // Draw configuration type of node
            CALL (node->drawConfig(display),ERR_FUNCERROR);
            node = NULL;
        }
    }

    return (node);
}


// Static method to set membrane capacitance
void Tissue::setMembraneCapacitance (double memcap)
{
    // Consistency check
    if (memcap == 0.0)
    {
        // Error: zero membrane capacitance
        cerr << "ERROR: Zero membrane capacitance\n";
        throw Error (ERR_PARAMETER);
    }
    else
    {
        // Set membrane capacitance for nodes (static)
        Node::setMembraneCapacitance(memcap);
    }
}


// Static method to set static reference to scheduler
void Tissue::setScheduler (Scheduler *s)
{
    // Consistency check
    if (s == NULL)
    {
        // Error: scheduler not initialized
        cerr << "ERROR: Scheduler not initialized\n";
        throw Error (ERR_NOTINITIALIZED);
    }
    else
    {
        // Set reference to scheduler
        scheduler = s;

        // Set reference to scheduler for nodes (static)
        Node::setScheduler(scheduler);
    }
}


// Static method to set static reference to look-up table manager
void Tissue::setLookupTableManager (LookupTableManager *ltm)
{
    // Consistency check
    if (ltm == NULL)
    {
        // Error: look-up table manager not initialized
        cerr << "ERROR: Look-up table manager not initialized\n";
        throw Error (ERR_NOTINITIALIZED);
    }
    else
    {
        // Set reference to look-up table manager
        lutman = ltm;
    }
}


// Static method to get reference to look-up table manager
LookupTableManager *Tissue::getLookupTableManager()
{
    // Return reference to look-up table manager
    return (lutman);
}


// Method to set simulation time steps
void Tissue::setTimesteps (Time small, Time medium, Time large)
{
    // Consistency check: 
    // Small simulation time step must be equal to AP_LUT_TIMESTEP
    // to get correct look-up tables
    if (lutman != NULL && small != AP_LUT_TIMESTEP)
    {
        cerr << "ERROR: Small time step must be ";
        cerr << AP_LUT_TIMESTEP << "\n";
        throw Error (ERR_PARAMETER);
    }
  
    // Consistency check
    if (large % medium != 0 || medium % small != 0)
    {
        cerr << "ERROR: Wrong simulation time steps\n";
        throw Error (ERR_PARAMETER);
    }

    // Set time steps
    small_timestep  = small;
    medium_timestep = medium;
    large_timestep  = large;
}


// Method to set simulation time steps for membrane behaviour
void Tissue::setMembraneTimesteps (Time small, Time medium, Time large)
{
    // Consistency check: 
    // Small simulation time step must be equal to AP_LUT_TIMESTEP
    // to get correct look-up tables
    if (lutman != NULL && small != AP_LUT_TIMESTEP)
    {
        cerr << "ERROR: Small time step for membrane behaviour must be ";
        cerr << AP_LUT_TIMESTEP << "\n";
        throw Error (ERR_PARAMETER);
    }
  
    // Consistency check
    if (large % medium != 0 || medium % small != 0)
    {
        cerr << "ERROR: Wrong simulation time steps for membrane behaviour\n";
        throw Error (ERR_PARAMETER);
    }

	// Set time steps for look-up tables for the gating variables
	CALL(Membrane::setLutTimesteps(small,medium,large),ERR_PARAMETER);

    // Set time steps for membrane behaviour
    small_mem_timestep  = small;
    medium_mem_timestep = medium;
    large_mem_timestep  = large;
}


// Method to set number of extra iterations to update potentials
void Tissue::setIterations (int maxiter, int mediter, int miniter)
{
    // Consistency check: mediter must divide maxiter
    if (maxiter % mediter != 0)
    {
        cerr << "ERROR: Wrong settings for number of iterations: ";
        cerr << "mediumnriter must divide maxnriter!\n";
        throw Error (ERR_PARAMETER);
    }

    // Consistency check: miniter must divide mediter
    if (mediter % miniter != 0)
    {
        cerr << "ERROR: Wrong settings for number of iterations: ";
        cerr << "minimumnriter must divide mediumnriter!\n";
        throw Error (ERR_PARAMETER);
    }

    // Consistency check: miniter must be at least one
    if (miniter < 1)
    {
        cerr << "ERROR: Wrong settings for number of iterations: ";
        cerr << "minimumnriter must be at least one!\n";
        throw Error (ERR_PARAMETER);
    }

    // Set number of iterations to update potentials
    maxnriter = maxiter;
    mednriter = mediter;
    minnriter = miniter;
}


// Method to set isometric simulation
void Tissue::setIsometricSimulation()
{
    if (!isometricSimulation())
    {
        // Set time of last switch
        lastswitchtime = simtime;
 
        // Set isometric simulation flag
        isometric = true;
    }
}


// Method to set isotonic simulation
void Tissue::setIsotonicSimulation()
{
    if (!isotonicSimulation())
    {
        // Set time of last switch
        lastswitchtime = simtime;

        // Reset isometric simulation flag
        isometric = false;
    }
}


// Method to set state for cardiac cycle simulation
void Tissue::setCardiacCycleState(int state)
{
    if (state != cardiac_cycle_state)
    {
        // Set time of last switch
        lastswitchtime = simtime;

        // Set cardiac cycle state
        cardiac_cycle_state = state;

        // Set/reset isometric simulation flag
        if (state == ISOMETRICCONTRACTION || state == ISOMETRICRELAXATION)
        {
            // Set isometric simulation flag
            isometric = true;
        }
        else
        {
            // Reset isometric simulation flag
            isometric = false;
        }
    }
}


// Method to set time step for mechanical behaviour
void Tissue::setMechanicsTimestep (Time mech_timestep)
{
    // Consistency check: mechanical time step must be
    // multiple of large simulation time step
    if (mech_timestep % large_timestep != 0)
    {
        cerr << "ERROR: Time step for mechanical behaviour must be ";
        cerr << "multiple of large simulation time step\n";
        throw Error (ERR_PARAMETER);
    }

    // Set time step for mechanical behaviour
    mechanics_timestep = mech_timestep;
}


// Method to set correction parameter for isometric simulation
void Tissue::setIsometricCorrection (double correction)
{
    // Consistency check: correction parameter between 0.0 and 1.0
    if (correction < MINCORRECTION || correction > MAXCORRECTION)
    {
        cerr << "ERROR: Correction parameter for isometric simulation";
        cerr << " between " << MINCORRECTION;
        cerr << " and " << MAXCORRECTION << "\n";
        throw Error (ERR_PARAMETER);
    }

    // Set correction parameter for isometric simulation
    isometriccorrect = correction;
}


// Method to set correction parameter for isotonic simulation
void Tissue::setIsotonicCorrection (double correction)
{
    // Consistency check: correction parameter between 0.0 and 1.0
    if (correction < MINCORRECTION || correction > MAXCORRECTION)
    {
        cerr << "ERROR: Correction parameter for isotonic simulation";
        cerr << " between " << MINCORRECTION;
        cerr << " and " << MAXCORRECTION << "\n";
        throw Error (ERR_PARAMETER);
    }

    // Set correction parameter for isotonic simulation
    isotoniccorrect = correction;
}


// Method to update conductivity factor for all nodes
void Tissue::updateConductFactors()
{
    // Update conductivity factor for all nodes
    vector<Node*>::iterator n = nodes->begin();
    for (int i = 0; i < nr_nodes; i++) 
    {
        // Update conductivity factor
        (*n)->updateConductFactor();
        n++;
    }
}


// Method to perform simulation till given simulation time (Jacobi Iteration)
void Tissue::simulateJacobi (Time endtime, bool bidomain, bool implicit,
                   Monitor *monitor, Specification *spec, Communicator *comm, 
				   Circulation *circulation)
{
    // Declarations
    list<Node*> *nodelist;      // List of nodes to be updated
    list<Node*>::iterator p;    // Iterator over list of nodes
    vector<Node*>::iterator n;  // Iterator over vector of nodes
    double maxdiffVmem;         // Maximum difference in membrane potential
    double old_mempot;          // Store old membrane potential for node
    int i;                      // General loop variable

#ifdef MEASURE
    // DEBUG MEASURE ITERATIONS
    ofstream *iterfile = NULL;
#endif

    // Consistency checks
    if (nr_nodes == 0) 
    {
        cerr << "ERROR: Tissue not created\n";
        throw Error (ERR_NOTINITIALIZED);
    }
    if (scheduler == NULL)
    {
        cerr << "ERROR: No scheduler\n";
        throw Error (ERR_NOTINITIALIZED);
    }
    if (spec == NULL)
    {
        cerr << "ERROR: No specification parameters\n";
        throw Error (ERR_NOTINITIALIZED);
    }
	if (spec->circAdaptSimulation() && circulation == NULL)
    {
        cerr << "ERROR: No circulation (CircAdapt)\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Create list of nodes to be updated
    nodelist = new list<Node*>();

    // Proceed till endtime
    while (simtime < endtime)
    {
        // Increase simulation time
        simtime += small_timestep;

        // Reset number of iterations for current simulation time
        nr_iterations = 0;

        // Perform wake-up calls
        while (!scheduler->emptyWakeupCalls() &&
                scheduler->getWakeupTime() <= simtime)
        {
            // Wake up node
            (scheduler->getWakeupNode())->wakeupCall(simtime);

            // Next wake-up call
            scheduler->nextWakeupCall();
        }

        // Update membrane current and accuracy for accurate nodes
        p = (scheduler->getAccurateNodes())->begin();
        while (p != (scheduler->getAccurateNodes())->end())
        {
            // Update membrane current and accuracy
            (*p)->updateMembraneCurrent(simtime);
            p++;
        }

        // Update membrane current and accuracy for remaining
        // nodes depending on membrane time steps
        if (simtime % large_mem_timestep == 0)
        {
            // Update membrane current and accuracy for all nodes
            n = nodes->begin();
            for (i = 0; i < nr_nodes; i++) 
            {
                // Skip accurate nodes
                if (!(*n)->isType(ACCURATENODE))
                {
                    // Update membrane current and accuracy
                    (*n)->updateMembraneCurrent(simtime);
                }
                n++;
            }
        }
        else // simtime % large_mem_timestep != 0
        {
            /*-------------------------------------------------+
            | Note that the accuracy of a node may change      |
            | during method invocation updateMembraneCurrent() |
            | of that node, or any of the other nodes in       |
            | the neighbourhood. Therefore a list of nodes     |
            | to be updated is created up front.               |
            |                                                  |
            | Nico Kuijpers, July 24, 2003                     |
            +-------------------------------------------------*/

            if (simtime % small_mem_timestep == 0)
            {
                // Generate list of nodes to be updated
                // Add high accuracy nodes to list
                p = (scheduler->getHighAccuracy())->begin();
                while (p != (scheduler->getHighAccuracy())->end())
                {
                    nodelist->insert(nodelist->end(),*p);
                    p++;
                }

                // Add medium accuracy nodes to list at medium time steps
                if (simtime % medium_timestep == 0)
                {
                    // Add medium accuracy nodes to list
                    p = (scheduler->getMediumAccuracy())->begin();
                    while (p != (scheduler->getMediumAccuracy())->end())
                    {
                        nodelist->insert(nodelist->end(),*p);
                        p++;
                    }
                }
            
                // Update membrane current and accuracy for all nodes in list
                p = nodelist->begin();
                while (p != nodelist->end())
                {
                    // Update membrane current and accuracy
                    (*p)->updateMembraneCurrent(simtime);
                    p++;
                }

                // Clear list of nodes to be updated
                nodelist->clear();
            }
        }

        // Update currents and potentials depending on simulation time steps
        if (simtime % large_timestep == 0)
        {
            // Distingquish between implicit and explicit computation scheme
            if (implicit)
            {
                // Use implicit computation scheme
                do
                {
                    // Initialize maximum difference in Vmem
                    maxdiffVmem = 0.0;

                    // Update currents and membrane potential for all nodes
                    n = nodes->begin();
                    for (i = 0; i < nr_nodes; i++)
                    {
                        // Store membrane potential to determine difference
                        old_mempot = (*n)->getMemPotential();

                        // Update currents and membrane potential
                        (*n)->updateCurrentsImplicit(simtime,bidomain);

                        // Update maximum difference in Vmem
                        maxdiffVmem = max(maxdiffVmem,
                                  abs((*n)->getMemPotential() - old_mempot));

                        // Next node
                        n++;
                    }

                    // Exchange potentials for all nodes
                    n = nodes->begin();
                    for (i = 0; i < nr_nodes; i++)
                    {
                        // Exchange potentials and communicate new potentials
                        (*n)->exchangePotentials(comm,bidomain);

                        // Next node
                        n++;
                    }

                    // Communicate with other processors (membrane potential)
                    if (comm != NULL)
                    {
                        // Communicate with other processors
                        comm->communicate(this,simtime);
                    }

                    // Update internal and external pot for bidomain simulation
                    if (bidomain)
                    {
                        // Update internal and external potential for all nodes
                        n = nodes->begin();
                        for (i = 0; i < nr_nodes; i++)
                        {
                            // Update int and ext potential (first iteration)
                            (*n)->updatePotentials(simtime,true);
                            n++;
                        }

                        // Check whether defibrillation shock is defined
                        if (spec->defibDefined())
                        {
                            // Apply defibrillation shock
                            CALL (defibrillate(simtime,spec),ERR_FUNCERROR);
                        }

                        // Exchange potentials for all nodes
                        n = nodes->begin();
                        for (i = 0; i < nr_nodes; i++)
                        {
                            // Exchange potentials in between two iterations
                            (*n)->exchangePotentials(comm,bidomain);
                            n++;
                        }

                        // Communicate with other processors
                        if (comm != NULL)
                        {
                            // Communicate with other processors
                            comm->communicate(this,simtime);
                        }
                    } // bidomain
                }
                while (maxdiffVmem > Node::getMaxDiffVmem());

            } // implicit computation scheme
            else
            {

#ifdef MEASURE
                // DEBUG BEGIN MEASURE ITERATIONS
                // Open iterations file
                if (simtime % 1000 == 0 && 
                   (simtime < 10000 || simtime % 5000 == 0))
                {
                    // Construct iterations file name
                    char c_iterfilename[MAXNAMLEN];
                    string iterfilename;
                    sprintf(c_iterfilename,"iterfilejacobi_%d",(int)simtime);
                    iterfilename = string(c_iterfilename);

                    // Print message
                    cout << "Open iterations file " << iterfilename << "\n";

                    // Open iterations file
                    iterfile = new ofstream(iterfilename.c_str());
                    if (!*iterfile)
                    {
                        cerr << "Cannot open file " << iterfilename << "\n";
                        throw Error (ERR_OPENERR);
                    }

                    // Set precision for iterations file
                    iterfile->precision(LOGPRECISION);

                    // Write iterations file header
                    *iterfile << "% Iterations file: " << iterfilename << "\n";
                    *iterfile << "% Created by method ";
                    *iterfile << "Tissue::simulateJacobi()\n";
                    *iterfile << "% Simulation time: " << simtime << "\n";
                    *iterfile << "%\n";
                    *iterfile << "% The columns contain the following ";
                    *iterfile << "information:\n";
                    *iterfile << "%    1. Iteration number\n";
                    *iterfile << "%    2. Maximum error of single node\n";
                    *iterfile << "%    3. Average error of single node\n";
                    *iterfile << "%\n";

                    // Compute initial error
                    Node::resetStopCriterion();
                    n = nodes->begin();
                    for (i = 0; i < nr_nodes; i++)
                    {
                        (*n)->updateError();
                        n++;
                    }

                    // Write initial error to file
                    bool stop = Node::checkStopCriterion();
                    *iterfile << nr_iterations << "\t";
                    *iterfile << Node::getMaxError() << "\t";
                    *iterfile << Node::getAverError() << "\n";
                }
                // DEBUG END MEASURE ITERATIONS
#endif

                // Use explicit computation scheme
                // Update currents and membrane potential for all nodes
                n = nodes->begin();
                for (i = 0; i < nr_nodes; i++) 
                {
                    // Update currents and membrane potential
                    (*n)->updateCurrents(simtime);

                    // Next node
                    n++;
                }

                // Exchange potentials for all nodes
                n = nodes->begin();
                for (i = 0; i < nr_nodes; i++) 
                {
                    // Exchange potentials and communicate new potentials
                    (*n)->exchangePotentials(comm,bidomain);
    
                    // Next node
                    n++;
                }

                // Communicate with other processors
                if (comm != NULL)
                {
                    // Communicate with other processors
                    comm->communicate(this,simtime);
                }

                // Update internal and external potential for
                // bidomain simulation
                if (bidomain)
                {
                    // Update internal and external potential for all nodes
                    n = nodes->begin();
                    for (i = 0; i < nr_nodes; i++) 
                    {
                        // Update internal and external potential
                        // (first iteration)
                        (*n)->updatePotentials(simtime,true);
                        n++;
                    }

                    // Check whether defibrillation shock is defined
                    if (spec->defibDefined())
                    {
                        // Apply defibrillation shock
                        CALL (defibrillate(simtime,spec),ERR_FUNCERROR);
                    }

                    // Exchange potentials for all nodes
                    n = nodes->begin();
                    for (i = 0; i < nr_nodes; i++) 
                    {
                        // Exchange potentials in between two iterations
                        (*n)->exchangePotentials(comm,bidomain);
                        n++;
                    }

                    // Communicate with other processors
                    if (comm != NULL) 
                    {
                        // Communicate with other processors
                        comm->communicate(this,simtime);
                    }
                } // bidomain
            } // explicit computation scheme
        }
        else // simtime % large_timestep != 0
        {
            // Update currents and membrane potential (accurate nodes)
            p = (scheduler->getAccurateNodes())->begin();
            while (p != (scheduler->getAccurateNodes())->end())
            {
                // Update currents and membrane potential
                (*p)->updateCurrents(simtime);

                // Next node
                p++;
            }

            // Update currents and membrane potentials (high accuracy nodes)
            p = (scheduler->getHighAccuracy())->begin();
            while (p != (scheduler->getHighAccuracy())->end())
            {
                // Update currents and membrane potential
                (*p)->updateCurrents(simtime);

                // Next node
                p++;
            }

            // Update currents and membrane potentials (medium accuracy nodes)
            if (simtime % medium_timestep == 0)
            {
                // Update currents and membrane potentials (medium accuracy)
                p = (scheduler->getMediumAccuracy())->begin();
                while (p != (scheduler->getMediumAccuracy())->end())
                {
                    // Update currents and membrane potential
                    (*p)->updateCurrents(simtime);

                    // Next node
                    p++;
                }
            }

            // Exchange potentials (accurate nodes)
            p = (scheduler->getAccurateNodes())->begin();
            while (p != (scheduler->getAccurateNodes())->end())
            {
                // Exchange potentials and communicate new potentials
                (*p)->exchangePotentials(comm,bidomain);

                // Next node
                p++;
            }

            // Exchange potentials (high accuracy nodes)
            p = (scheduler->getHighAccuracy())->begin();
            while (p != (scheduler->getHighAccuracy())->end())
            {
                // Exchange potentials and communicate new potentials
                (*p)->exchangePotentials(comm,bidomain);

                // Next node
                p++;
            }

            // Exchange potentials (medium accuracy nodes)
            if (simtime % medium_timestep == 0)
            {
                // Exchange potentials (medium accuracy)
                p = (scheduler->getMediumAccuracy())->begin();
                while (p != (scheduler->getMediumAccuracy())->end())
                {
                    // Exchange potentials and communicate new potentials
                    (*p)->exchangePotentials(comm,bidomain);

                    // Next node
                    p++;
                }
            }

            // Communicate with other processors (membrane potential)
            if (comm != NULL) 
            {
                // Communicate with other processors
                comm->communicate(this,simtime);
            }

            // Update internal and external potential for bidomain simulation
            if (bidomain)
            {
                // Update internal and external potential (accurate nodes)
                p = (scheduler->getAccurateNodes())->begin();
                while (p != (scheduler->getAccurateNodes())->end())
                {
                    // Update internal and external potential (first iteration)
                    (*p)->updatePotentials(simtime,true);
                    p++;
                }

                // Update internal and external potential (high accuracy nodes)
                p = (scheduler->getHighAccuracy())->begin();
                while (p != (scheduler->getHighAccuracy())->end())
                {
                    // Update internal and external potential (first iteration)
                    (*p)->updatePotentials(simtime,true);
                    p++;
                }

                // Update internal and external potential (medium acc nodes)
                if (simtime % medium_timestep == 0)
                {
                    // Update internal and external potential (medium accuracy)
                    p = (scheduler->getMediumAccuracy())->begin();
                    while (p != (scheduler->getMediumAccuracy())->end())
                    {
                        // Update internal and external potential (first iter)
                        (*p)->updatePotentials(simtime,true);
                        p++;
                    }
                }

                // Check whether defibrillation shock is defined
                if (spec->defibDefined())
                {
                    // Apply defibrillation shock
                    CALL (defibrillate(simtime,spec),ERR_FUNCERROR);
                }

                // Exchange potentials between two iterations (accurate nodes)
                p = (scheduler->getAccurateNodes())->begin();
                while (p != (scheduler->getAccurateNodes())->end())
                {
                    // Exchange potentials between two iterations
                    (*p)->exchangePotentials(comm,bidomain);
                    p++;
                }

                // Exchange potentials between two iterations (high acc nodes)
                p = (scheduler->getHighAccuracy())->begin();
                while (p != (scheduler->getHighAccuracy())->end())
                {
                    // Exchange potentials between two iterations
                    (*p)->exchangePotentials(comm,bidomain);
                    p++;
                }

                // Exchange potentials between two iterations (medium acc nodes)
                if (simtime % medium_timestep == 0)
                {
                    // Exchange potentials between two iters (med acc nodes)
                    p = (scheduler->getMediumAccuracy())->begin();
                    while (p != (scheduler->getMediumAccuracy())->end())
                    {
                        // Exchange potentials between two iterations
                        (*p)->exchangePotentials(comm,bidomain);
                        p++;
                    }
                }

                // Communicate with other processors
                if (comm != NULL) 
                {
                    // Communicate with other processors
                    comm->communicate(this,simtime);
                }

            } // bidomain
        } // simtime % large_timestep != 0

        // Extra iterations and shift potentials for bidomain simulation
        if (bidomain)
        {

#ifdef MEASURE
            // DEBUG BEGIN MEASURE ITERATIONS
            if (simtime % 1000 == 0 && (simtime < 10000 || simtime % 5000 == 0))
            {
                // Compute error after first iteration
                Node::resetStopCriterion();
                n = nodes->begin();
                for (i = 0; i < nr_nodes; i++)
                {
                    (*n)->updateError();
                    n++;
                }

                // Write error after first iteration to file
                bool stop = Node::checkStopCriterion();
                *iterfile << nr_iterations+1 << "\t";
                *iterfile << Node::getMaxError() << "\t";
                *iterfile << Node::getAverError() << "\n";
            }
            // DEBUG END MEASURE ITERATIONS
#endif

            // Perform extra iterations over internal and external potential
            nr_iterations++;
            do 
            {
                if (nr_iterations % (maxnriter/minnriter) == 0)
                {
                    // Extra iteration for all nodes
                    n = nodes->begin();
                    for (i = 0; i < nr_nodes; i++) 
                    {
                        // Extra iteration over internal and external potential
                        (*n)->updatePotentials(simtime,false);
                        n++;
                    }

                    // Check whether defibrillation shock is defined
                    if (spec->defibDefined())
                    {
                        // Apply defibrillation shock
                        CALL (defibrillate(simtime,spec),ERR_FUNCERROR);
                    }

                    // Exchange potentials for all nodes
                    n = nodes->begin();
                    for (i = 0; i < nr_nodes; i++) 
                    {
                        // Exchange potentials in between two iterations
                        (*n)->exchangePotentials(comm,bidomain);
                        n++;
                    }

                    // Communicate with other processors
                    if (comm != NULL) 
                    {
                        // Communicate with other processors
                        comm->communicate(this,simtime);
                    }
                }
                else // nr_iterations % (maxnriter/minnriter) != 0
                {
                    // Extra iteration for accurate nodes
                    p = (scheduler->getAccurateNodes())->begin();
                    while (p != (scheduler->getAccurateNodes())->end())
                    {
                        // Extra iteration over internal and external potential
                        (*p)->updatePotentials(simtime,false);
                        p++;
                    }

                    // Extra iteration for high accuracy nodes
                    p = (scheduler->getHighAccuracy())->begin();
                    while (p != (scheduler->getHighAccuracy())->end())
                    {
                        // Extra iteration over internal and external potential
                        (*p)->updatePotentials(simtime,false);
                        p++;
                    }

                    // Extra iteration for medium accuracy nodes
                    if (nr_iterations % (maxnriter/mednriter) == 0)
                    {
                        // Extra iteration for medium accuracy nodes
                        p = (scheduler->getMediumAccuracy())->begin();
                        while (p != (scheduler->getMediumAccuracy())->end())
                        {
                            // Extra iteration over internal and
                            // external potential
                            (*p)->updatePotentials(simtime,false);
                            p++;
                        }
                    }

                    // Check whether defibrillation shock is defined
                    if (spec->defibDefined())
                    {
                        // Apply defibrillation shock
                        CALL (defibrillate(simtime,spec),ERR_FUNCERROR);
                    }

                    // Exchange potentials for accurate nodes
                    p = (scheduler->getAccurateNodes())->begin();
                    while (p != (scheduler->getAccurateNodes())->end())
                    {
                        // Exchange potentials in between two iterations
                        (*p)->exchangePotentials(comm,bidomain);
                        p++;
                    }

                    // Exchange potentials for high accuracy nodes
                    p = (scheduler->getHighAccuracy())->begin();
                    while (p != (scheduler->getHighAccuracy())->end())
                    {
                        // Exchange potentials in between two iterations
                        (*p)->exchangePotentials(comm,bidomain);
                        p++;
                    }

                    // Exchange potentials for medium accuracy nodes
                    if (nr_iterations % (maxnriter/mednriter) == 0)
                    {
                        // Exchange potentials for medium accuracy nodes
                        p = (scheduler->getMediumAccuracy())->begin();
                        while (p != (scheduler->getMediumAccuracy())->end())
                        {
                            // Exchange potentials in between two iterations
                            (*p)->exchangePotentials(comm,bidomain);
                            p++;
                        }
                    }

#ifdef MEASURE
                    // DEBUG BEGIN MEASURE ITERATIONS
                    // Compute weighted average of internal and
                    // external potential
                    CALL(computeAveragePotentials(comm),ERR_FUNCERROR);

                    // Ensure that weighted average of external potential
                    // equals zero 
                    n = nodes->begin();
                    for (i = 0; i < nr_nodes; i++) 
                    {
                        // Shift internal and external potential
                        (*n)->shiftPotentials(comm,average_extpot);
                        n++;
                    }
                    // DEBUG END MEASURE ITERATIONS
#endif

                    // Communicate with other processors
                    if (comm != NULL) 
                    {
                        // Communicate with other processors
                        comm->communicate(this,simtime);
                    }

                } // nr_iterations % (maxnriter/minnriter) != 0

                // Compute error to check stop criterion
                Node::resetStopCriterion();
                n = nodes->begin();
                for (i = 0; i < nr_nodes; i++)
                {
                    (*n)->updateError();
                    n++;
                }

#ifdef MEASURE
                // DEBUG BEGIN MEASURE ITERATIONS
                if (simtime % 1000 == 0 &&
                    (simtime < 10000 || simtime % 5000 == 0))
                {
                    // Write information to file
                    bool stop = Node::checkStopCriterion();
                    *iterfile << nr_iterations+1 << "\t";
                    *iterfile << Node::getMaxError() << "\t";
                    *iterfile << Node::getAverError() << "\n";
                }
                // DEBUG END MEASURE ITERATIONS
#endif

                // Count number of iterations
                nr_iterations++;
            }
            while (nr_iterations <= maxnriter && 
                   !(Node::checkStopCriterion()));

#ifdef MEASURE
            // DEBUG MEASURE ITERATIONS
            if (simtime % 1000 == 0 && (simtime < 10000 || simtime % 5000 == 0))
            {
                // Close iterations file
                if (*iterfile)
                {
                    iterfile->close();
                }
            }
            // DEBUG END MEASURE ITERATIONS
#endif

#ifdef MEASURE
            // DEBUG PRINT NUMBER OF ITERATIONS
            if (simtime % 1000 == 0)
            {
                cerr << "Time: " << simtime;
                cerr << " nr iterations: " << nr_iterations;
                cerr << " maximum error " << Node::getMaxError();
                cerr << " average error " << Node::getAverError();
                cerr << "\n";
            }
            // DEBUG END PRINT NUMBER OF ITERATIONS
#endif

            // Shift internal and external potential each 0.1 ms 
            // (medium time step)
            if (simtime % MEDIUMTIMESTEP == 0 && SHIFTPOTENTIALS)
            {
                // Compute weighted average of internal and external potential
                CALL(computeAveragePotentials(comm),ERR_FUNCERROR);

                // Ensure that weighted average of external potential
                // equals zero 
                n = nodes->begin();
                for (i = 0; i < nr_nodes; i++) 
                {
                    // Shift internal and external potential
                    (*n)->shiftPotentials(comm,average_extpot);
                    n++;
                }

                // Communicate with other processors
                if (comm != NULL) 
                {
                    // Communicate with other processors
                    comm->communicate(this,simtime);
                }
            }
        } // bidomain

        // Update mechanical state of tissue
        if (simtime % mechanics_timestep == 0 && spec->simulateMechanics())
        {
			// Update mechanical state of tissue
            CALL (updateMechanics(spec,comm,circulation),ERR_FUNCERROR);
        }

        // Update monitor files with time step 0.1 ms (medium time step)
        if (monitor != NULL && simtime % MEDIUMTIMESTEP == 0 &&
            simtime >= startmonitortime)
        {
			// Update monitor files
            CALL (monitor->updateFiles(),ERR_FUNCERROR);
        }

        // Remodel edges each ms (large time step)
        if (simtime % LARGETIMESTEP == 0)
        {
            // Remodel edges
            CALL (remodelEdges(simtime,spec),ERR_FUNCERROR);

            // Update conductivity factor for all nodes
            CALL (updateConductFactors(),ERR_FUNCERROR);
        }
    }

    // Destroy list of nodes to be updated
    delete nodelist;
}


// Method to perform simulation till given simulation time (Conjugate Gradient)
void Tissue::simulateConjGrad (Time endtime, bool bidomain, bool implicit,
                   Monitor *monitor, Specification *spec, Communicator *comm, 
				   Circulation *circulation)
{
    // Declarations
    list<Node*> *nodelist;      // List of nodes to be updated
    list<Node*>::iterator p;    // Iterator over list of nodes
    vector<Node*>::iterator n;  // Iterator over vector of nodes
    double maxdiffVmem;         // Maximum difference in membrane potential
    double old_mempot;          // Store old membrane potential for node
    int i;                      // General loop variable

#ifdef MEASURE
    // DEBUG MEASURE ITERATIONS
    ofstream *iterfile = NULL;
#endif

    // Consistency checks
    if (nr_nodes == 0) 
    {
        cerr << "ERROR: Tissue not created\n";
        throw Error (ERR_NOTINITIALIZED);
    }
    if (scheduler == NULL)
    {
        cerr << "ERROR: No scheduler\n";
        throw Error (ERR_NOTINITIALIZED);
    }
    if (spec == NULL)
    {
        cerr << "ERROR: No specification parameters\n";
        throw Error (ERR_NOTINITIALIZED);
    }
	if (spec->circAdaptSimulation() && circulation == NULL)
    {
        cerr << "ERROR: No circulation (CircAdapt)\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Create list of nodes to be updated
    nodelist = new list<Node*>();

    // Proceed till endtime
    while (simtime < endtime)
    {
        // Increase simulation time
        simtime += small_timestep;

        // Reset number of iterations for current simulation time
        nr_iterations = 0;

        // Perform wake-up calls
        while (!scheduler->emptyWakeupCalls() &&
                scheduler->getWakeupTime() <= simtime)
        {
            // Wake up node
            (scheduler->getWakeupNode())->wakeupCall(simtime);

            // Next wake-up call
            scheduler->nextWakeupCall();
        }

        // Update membrane current and accuracy for accurate nodes
        p = (scheduler->getAccurateNodes())->begin();
        while (p != (scheduler->getAccurateNodes())->end())
        {
            // Update membrane current and accuracy
            (*p)->updateMembraneCurrent(simtime);
            p++;
        }

        // Update membrane current and accuracy for remaining
        // nodes depending on membrane time steps
        if (simtime % large_mem_timestep == 0)
        {
            // Update membrane current and accuracy for all nodes
            n = nodes->begin();
            for (i = 0; i < nr_nodes; i++) 
            {
                // Skip accurate nodes
                if (!(*n)->isType(ACCURATENODE))
                {
                    // Update membrane current and accuracy
                    (*n)->updateMembraneCurrent(simtime);
                }
                n++;
            }
        }
        else // simtime % large_mem_timestep != 0
        {
            /*-------------------------------------------------+
            | Note that the accuracy of a node may change      |
            | during method invocation updateMembraneCurrent() |
            | of that node, or any of the other nodes in       |
            | the neighbourhood. Therefore a list of nodes     |
            | to be updated is created up front.               |
            |                                                  |
            | Nico Kuijpers, July 24, 2003                     |
            +-------------------------------------------------*/

            if (simtime % small_mem_timestep == 0)
            {
                // Generate list of nodes to be updated
                // Add high accuracy nodes to list
                p = (scheduler->getHighAccuracy())->begin();
                while (p != (scheduler->getHighAccuracy())->end())
                {
                    nodelist->insert(nodelist->end(),*p);
                    p++;
                }

                // Add medium accuracy nodes to list at medium time steps
                if (simtime % medium_timestep == 0)
                {
                    // Add medium accuracy nodes to list
                    p = (scheduler->getMediumAccuracy())->begin();
                    while (p != (scheduler->getMediumAccuracy())->end())
                    {
                        nodelist->insert(nodelist->end(),*p);
                        p++;
                    }
                }
            
                // Update membrane current and accuracy for all nodes in list
                p = nodelist->begin();
                while (p != nodelist->end())
                {
                    // Update membrane current and accuracy
                    (*p)->updateMembraneCurrent(simtime);
                    p++;
                }

                // Clear list of nodes to be updated
                nodelist->clear();
            }
        }

        // Update currents and potentials depending on simulation time steps
        if (simtime % large_timestep == 0)
        {
            // Distingquish between implicit and explicit computation scheme
            if (implicit)
            {
                // Use implicit computation scheme
                do
                {
                    // Initialize maximum difference in Vmem
                    maxdiffVmem = 0.0;

                    // Update currents and membrane potential for all nodes
                    n = nodes->begin();
                    for (i = 0; i < nr_nodes; i++)
                    {
                        // Store membrane potential to determine difference
                        old_mempot = (*n)->getMemPotential();

                        // Update currents and membrane potential
                        (*n)->updateCurrentsImplicit(simtime,bidomain);

                        // Update maximum difference in Vmem
                        maxdiffVmem = max(maxdiffVmem,
                                  abs((*n)->getMemPotential() - old_mempot));

                        // Next node
                        n++;
                    }

                    // Exchange potentials for all nodes
                    n = nodes->begin();
                    for (i = 0; i < nr_nodes; i++)
                    {
                        // Update search direction (Conj Grad Method)
                        (*n)->updateDirection();

                        // Exchange potentials and communicate new potentials
                        (*n)->exchangePotentials(comm,bidomain);

                        // Next node
                        n++;
                    }

                    // Communicate with other processors (membrane potential)
                    if (comm != NULL)
                    {
                        // Communicate with other processors
                        comm->communicate(this,simtime);
                    }

                    // Update internal and external pot for bidomain simulation
                    if (bidomain)
                    {
                        // Update internal and external potential for all nodes
                        n = nodes->begin();
                        for (i = 0; i < nr_nodes; i++)
                        {
                            // Update int and ext potential (first iteration)
                            (*n)->updatePotentialsConjGrad(simtime,true);
                            n++;
                        }

                        // Check whether defibrillation shock is defined
                        if (spec->defibDefined())
                        {
                            // Apply defibrillation shock
                            CALL (defibrillate(simtime,spec),ERR_FUNCERROR);
                        }

                        // Exchange potentials for all nodes
                        n = nodes->begin();
                        for (i = 0; i < nr_nodes; i++)
                        {
                            // Update search direction (Conj Grad Method)
                            (*n)->updateDirection();

                            // Exchange potentials in between two iterations
                            (*n)->exchangePotentials(comm,bidomain);
                            n++;
                        }

                        // Communicate with other processors
                        if (comm != NULL)
                        {
                            // Communicate with other processors
                            comm->communicate(this,simtime);
                        }
                    } // bidomain
                }
                while (maxdiffVmem > Node::getMaxDiffVmem());

            } // implicit computation scheme
            else
            {

#ifdef MEASURE
                // DEBUG BEGIN MEASURE ITERATIONS
                // Open iterations file
                if (simtime % 1000 == 0 && 
                   (simtime < 10000 || simtime % 5000 == 0))
                {
                    // Construct iterations file name
                    char c_iterfilename[MAXNAMLEN];
                    string iterfilename;
                    sprintf(c_iterfilename,"iterfileconjgrad_%d",(int)simtime);
                    iterfilename = string(c_iterfilename);

                    // Print message
                    cout << "Open iterations file " << iterfilename << "\n";

                    // Open iterations file
                    iterfile = new ofstream(iterfilename.c_str());
                    if (!*iterfile)
                    {
                        cerr << "Cannot open file " << iterfilename << "\n";
                        throw Error (ERR_OPENERR);
                    }

                    // Set precision for iterations file
                    iterfile->precision(LOGPRECISION);

                    // Write iterations file header
                    *iterfile << "% Iterations file: " << iterfilename << "\n";
                    *iterfile << "% Created by method ";
                    *iterfile << "Tissue::simulateConjGrad()\n";
                    *iterfile << "% Simulation time: " << simtime << "\n";
                    *iterfile << "%\n";
                    *iterfile << "% The columns contain the following ";
                    *iterfile << "information:\n";
                    *iterfile << "%    1. Iteration number\n";
                    *iterfile << "%    2. Maximum error of single node\n";
                    *iterfile << "%    3. Average error of single node\n";
                    *iterfile << "%\n";

                    // Compute initial error
                    Node::resetStopCriterion();
                    n = nodes->begin();
                    for (i = 0; i < nr_nodes; i++)
                    {
                        (*n)->updateError();
                        n++;
                    }

                    // Write initial error to file
                    bool stop = Node::checkStopCriterion();
                    *iterfile << nr_iterations << "\t";
                    *iterfile << Node::getMaxError() << "\t";
                    *iterfile << Node::getAverError() << "\n";
                }
                // DEBUG END MEASURE ITERATIONS
#endif

                // Use explicit computation scheme
                // Update currents and membrane potential for all nodes
                n = nodes->begin();
                for (i = 0; i < nr_nodes; i++) 
                {
                    // Update currents and membrane potential
                    (*n)->updateCurrents(simtime);

                    // Next node
                    n++;
                }

                // Exchange potentials for all nodes
                n = nodes->begin();
                for (i = 0; i < nr_nodes; i++) 
                {
                    // Update search direction (Conj Grad Method)
                    (*n)->updateDirection();

                    // Exchange potentials and communicate new potentials
                    (*n)->exchangePotentials(comm,bidomain);
    
                    // Next node
                    n++;
                }

                // Communicate with other processors
                if (comm != NULL)
                {
                    // Communicate with other processors
                    comm->communicate(this,simtime);
                }

                // Update internal and external potential for
                // bidomain simulation
                if (bidomain)
                {
                    // Update internal and external potential for all nodes
                    n = nodes->begin();
                    for (i = 0; i < nr_nodes; i++) 
                    {
                        // Update internal and external potential
                        // (first iteration)
                        (*n)->updatePotentialsConjGrad(simtime,true);
                        n++;
                    }

                    // Check whether defibrillation shock is defined
                    if (spec->defibDefined())
                    {
                        // Apply defibrillation shock
                        CALL (defibrillate(simtime,spec),ERR_FUNCERROR);
                    }

                    // Exchange potentials for all nodes
                    n = nodes->begin();
                    for (i = 0; i < nr_nodes; i++) 
                    {
                        // Update search direction (Conj Grad Method)
                        (*n)->updateDirection();

                        // Exchange potentials in between two iterations
                        (*n)->exchangePotentials(comm,bidomain);
                        n++;
                    }

                    // Communicate with other processors
                    if (comm != NULL) 
                    {
                        // Communicate with other processors
                        comm->communicate(this,simtime);
                    }
                } // bidomain
            } // explicit computation scheme
        }
        else // simtime % large_timestep != 0
        {
            // Update currents and membrane potential (accurate nodes)
            p = (scheduler->getAccurateNodes())->begin();
            while (p != (scheduler->getAccurateNodes())->end())
            {
                // Update currents and membrane potential
                (*p)->updateCurrents(simtime);

                // Next node
                p++;
            }

            // Update currents and membrane potentials (high accuracy nodes)
            p = (scheduler->getHighAccuracy())->begin();
            while (p != (scheduler->getHighAccuracy())->end())
            {
                // Update currents and membrane potential
                (*p)->updateCurrents(simtime);

                // Next node
                p++;
            }

            // Update currents and membrane potentials (medium accuracy nodes)
            if (simtime % medium_timestep == 0)
            {
                // Update currents and membrane potentials (medium accuracy)
                p = (scheduler->getMediumAccuracy())->begin();
                while (p != (scheduler->getMediumAccuracy())->end())
                {
                    // Update currents and membrane potential
                    (*p)->updateCurrents(simtime);

                    // Next node
                    p++;
                }
            }

            // Exchange potentials (accurate nodes)
            p = (scheduler->getAccurateNodes())->begin();
            while (p != (scheduler->getAccurateNodes())->end())
            {
                // Update search direction (Conj Grad Method)
                (*p)->updateDirection();

                // Exchange potentials and communicate new potentials
                (*p)->exchangePotentials(comm,bidomain);

                // Next node
                p++;
            }

            // Exchange potentials (high accuracy nodes)
            p = (scheduler->getHighAccuracy())->begin();
            while (p != (scheduler->getHighAccuracy())->end())
            {
                // Update search direction (Conj Grad Method)
                (*p)->updateDirection();

                // Exchange potentials and communicate new potentials
                (*p)->exchangePotentials(comm,bidomain);

                // Next node
                p++;
            }

            // Exchange potentials (medium accuracy nodes)
            if (simtime % medium_timestep == 0)
            {
                // Exchange potentials (medium accuracy)
                p = (scheduler->getMediumAccuracy())->begin();
                while (p != (scheduler->getMediumAccuracy())->end())
                {
                    // Update search direction (Conj Grad Method)
                    (*p)->updateDirection();

                    // Exchange potentials and communicate new potentials
                    (*p)->exchangePotentials(comm,bidomain);

                    // Next node
                    p++;
                }
            }

            // Communicate with other processors (membrane potential)
            if (comm != NULL) 
            {
                // Communicate with other processors
                comm->communicate(this,simtime);
            }

            // Update internal and external potential for bidomain simulation
            if (bidomain)
            {
                // Update internal and external potential (accurate nodes)
                p = (scheduler->getAccurateNodes())->begin();
                while (p != (scheduler->getAccurateNodes())->end())
                {
                    // Update internal and external potential (first iteration)
                    (*p)->updatePotentialsConjGrad(simtime,true);
                    p++;
                }

                // Update internal and external potential (high accuracy nodes)
                p = (scheduler->getHighAccuracy())->begin();
                while (p != (scheduler->getHighAccuracy())->end())
                {
                    // Update internal and external potential (first iteration)
                    (*p)->updatePotentialsConjGrad(simtime,true);
                    p++;
                }

                // Update internal and external potential (medium acc nodes)
                if (simtime % medium_timestep == 0)
                {
                    // Update internal and external potential (medium accuracy)
                    p = (scheduler->getMediumAccuracy())->begin();
                    while (p != (scheduler->getMediumAccuracy())->end())
                    {
                        // Update internal and external potential (first iter)
                        (*p)->updatePotentialsConjGrad(simtime,true);
                        p++;
                    }
                }

                // Check whether defibrillation shock is defined
                if (spec->defibDefined())
                {
                    // Apply defibrillation shock
                    CALL (defibrillate(simtime,spec),ERR_FUNCERROR);
                }

                // Exchange potentials between two iterations (accurate nodes)
                p = (scheduler->getAccurateNodes())->begin();
                while (p != (scheduler->getAccurateNodes())->end())
                {
                    // Update search direction (Conj Grad Method)
                    (*p)->updateDirection();

                    // Exchange potentials between two iterations
                    (*p)->exchangePotentials(comm,bidomain);
                    p++;
                }

                // Exchange potentials between two iterations (high acc nodes)
                p = (scheduler->getHighAccuracy())->begin();
                while (p != (scheduler->getHighAccuracy())->end())
                {
                    // Update search direction (Conj Grad Method)
                    (*p)->updateDirection();

                    // Exchange potentials between two iterations
                    (*p)->exchangePotentials(comm,bidomain);
                    p++;
                }

                // Exchange potentials between two iterations (medium acc nodes)
                if (simtime % medium_timestep == 0)
                {
                    // Exchange potentials between two iters (med acc nodes)
                    p = (scheduler->getMediumAccuracy())->begin();
                    while (p != (scheduler->getMediumAccuracy())->end())
                    {
                        // Update search direction (Conj Grad Method)
                        (*p)->updateDirection();

                        // Exchange potentials between two iterations
                        (*p)->exchangePotentials(comm,bidomain);
                        p++;
                    }
                }

                // Communicate with other processors
                if (comm != NULL) 
                {
                    // Communicate with other processors
                    comm->communicate(this,simtime);
                }

            } // bidomain
        } // simtime % large_timestep != 0

        // Extra iterations and shift potentials for bidomain simulation
        if (bidomain)
        {

#ifdef MEASURE
            // DEBUG BEGIN MEASURE ITERATIONS
            // Write error after first iteration
            if (simtime % 1000 == 0 && (simtime < 10000 || simtime % 5000 == 0))
            {
                // Compute error after first iteration
                Node::resetStopCriterion();
                n = nodes->begin();
                for (i = 0; i < nr_nodes; i++)
                {
                    (*n)->updateError();
                    n++;
                }

                // Write error after first iteration to file
                bool stop = Node::checkStopCriterion();
                *iterfile << nr_iterations+1 << "\t";
                *iterfile << Node::getMaxError() << "\t";
                *iterfile << Node::getAverError() << "\n";
            }
            // DEBUG END MEASURE ITERATIONS
#endif

            // Perform extra iterations over internal and external potential
            nr_iterations++;
            do 
            {
                if (nr_iterations % (maxnriter/minnriter) == 0)
                {
                    // Reset alpha nominators and denominators
                    // for Conjugate Gradient Method
                    CALL(Node::resetAlpha(),ERR_FUNCERROR);

                    // Compute contribution to alpha nominator and
                    // denominator (Conjugate Gradient Method)
                    n = nodes->begin();
                    for (i = 0; i < nr_nodes; i++) 
                    {
                        // Compute contribution to alpha nominator
                        // and denominator (Conjugate Gradient Method)
                        (*n)->contributeToAlpha();
                        n++;
                    }

                    // Compute alpha (Conjugate Gradient Method)
                    // DEBUG USE PARALLEL SUMMATION (TO DO)
                    CALL(Node::computeAlpha(),ERR_FUNCERROR);

                    // Reset beta nominators and denominators
                    // for Conjugate Gradient Method
                    CALL(Node::resetBeta(),ERR_FUNCERROR);

                    // Extra iteration for all nodes
                    n = nodes->begin();
                    for (i = 0; i < nr_nodes; i++) 
                    {
                        // Extra iteration over internal and external potential
                        (*n)->updatePotentialsConjGrad(simtime,false);
                        n++;
                    }

                    // Check whether defibrillation shock is defined
                    if (spec->defibDefined())
                    {
                        // Apply defibrillation shock
                        CALL (defibrillate(simtime,spec),ERR_FUNCERROR);
                    }

                    // Compute beta (Conjugate Gradient Method)
                    // DEBUG USE PARALLEL SUMMATION (TO DO)
                    CALL(Node::computeBeta(),ERR_FUNCERROR);

                    // Exchange potentials for all nodes
                    n = nodes->begin();
                    for (i = 0; i < nr_nodes; i++) 
                    {
                        // Update search direction (Conj Grad Method)
                        (*n)->updateDirection();

                        // Exchange potentials in between two iterations
                        (*n)->exchangePotentials(comm,bidomain);
                        n++;
                    }

                    // Communicate with other processors
                    if (comm != NULL) 
                    {
                        // Communicate with other processors
                        comm->communicate(this,simtime);
                    }
                }
                else // nr_iterations % (maxnriter/minnriter) != 0
                {
                    // Extra iteration for accurate nodes
                    p = (scheduler->getAccurateNodes())->begin();
                    while (p != (scheduler->getAccurateNodes())->end())
                    {
                        // Extra iteration over internal and external potential
                        (*p)->updatePotentialsConjGrad(simtime,false);
                        p++;
                    }

                    // Extra iteration for high accuracy nodes
                    p = (scheduler->getHighAccuracy())->begin();
                    while (p != (scheduler->getHighAccuracy())->end())
                    {
                        // Extra iteration over internal and external potential
                        (*p)->updatePotentialsConjGrad(simtime,false);
                        p++;
                    }

                    // Extra iteration for medium accuracy nodes
                    if (nr_iterations % (maxnriter/mednriter) == 0)
                    {
                        // Extra iteration for medium accuracy nodes
                        p = (scheduler->getMediumAccuracy())->begin();
                        while (p != (scheduler->getMediumAccuracy())->end())
                        {
                            // Extra iteration over internal and
                            // external potential
                            (*p)->updatePotentials(simtime,false);
                            p++;
                        }
                    }

                    // Check whether defibrillation shock is defined
                    if (spec->defibDefined())
                    {
                        // Apply defibrillation shock
                        CALL (defibrillate(simtime,spec),ERR_FUNCERROR);
                    }

                    // Exchange potentials for accurate nodes
                    p = (scheduler->getAccurateNodes())->begin();
                    while (p != (scheduler->getAccurateNodes())->end())
                    {
                        // Update search direction (Conj Grad Method)
                        (*p)->updateDirection();

                        // Exchange potentials in between two iterations
                        (*p)->exchangePotentials(comm,bidomain);
                        p++;
                    }

                    // Exchange potentials for high accuracy nodes
                    p = (scheduler->getHighAccuracy())->begin();
                    while (p != (scheduler->getHighAccuracy())->end())
                    {
                        // Update search direction (Conj Grad Method)
                        (*p)->updateDirection();

                        // Exchange potentials in between two iterations
                        (*p)->exchangePotentials(comm,bidomain);
                        p++;
                    }

                    // Exchange potentials for medium accuracy nodes
                    if (nr_iterations % (maxnriter/mednriter) == 0)
                    {
                        // Exchange potentials for medium accuracy nodes
                        p = (scheduler->getMediumAccuracy())->begin();
                        while (p != (scheduler->getMediumAccuracy())->end())
                        {
                            // Update search direction (Conj Grad Method)
                            (*p)->updateDirection();

                            // Exchange potentials in between two iterations
                            (*p)->exchangePotentials(comm,bidomain);
                            p++;
                        }
                    }

#ifdef MEASURE
                    // DEBUG BEGIN MEASURE ITERATIONS
                    // Compute weighted average of internal and
                    // external potential
                    CALL(computeAveragePotentials(comm),ERR_FUNCERROR);

                    // Ensure that weighted average of external potential
                    // equals zero 
                    n = nodes->begin();
                    for (i = 0; i < nr_nodes; i++) 
                    {
                        // Shift internal and external potential
                        (*n)->shiftPotentials(comm,average_extpot);
                        n++;
                    }
                    // DEBUG END MEASURE ITERATIONS
#endif

                    // Communicate with other processors
                    if (comm != NULL) 
                    {
                        // Communicate with other processors
                        comm->communicate(this,simtime);
                    }

                } // nr_iterations % (maxnriter/minnriter) != 0

                // Compute error to check stop criterion
                Node::resetStopCriterion();
                n = nodes->begin();
                for (i = 0; i < nr_nodes; i++)
                {
                    (*n)->updateError();
                    n++;
                }

#ifdef MEASURE
                // DEBUG BEGIN MEASURE ITERATIONS
                if (simtime % 1000 == 0 &&
                    (simtime < 10000 || simtime % 5000 == 0))
                {
                    // Write information to file
                    bool stop = Node::checkStopCriterion();
                    *iterfile << nr_iterations+1 << "\t";
                    *iterfile << Node::getMaxError() << "\t";
                    *iterfile << Node::getAverError() << "\n";
                }
                // DEBUG END MEASURE ITERATIONS
#endif

                // Count number of iterations
                nr_iterations++;
            }
            while (nr_iterations <= maxnriter && 
                   !(Node::checkStopCriterion()));

#ifdef MEASURE
            // DEBUG MEASURE ITERATIONS
            if (simtime % 1000 == 0 && (simtime < 10000 || simtime % 5000 == 0))
            {
                // Close iterations file
                if (*iterfile)
                {
                    iterfile->close();
                }
            }
            // DEBUG END MEASURE ITERATIONS
#endif

#ifdef MEASURE
            // DEBUG PRINT NUMBER OF ITERATIONS
            if (simtime % 1000 == 0)
            {
                cerr << "Time: " << simtime;
                cerr << " nr iterations: " << nr_iterations;
                cerr << " maximum error " << Node::getMaxError();
                cerr << " average error " << Node::getAverError();
                cerr << "\n";
            }
            // DEBUG END PRINT NUMBER OF ITERATIONS
#endif

            // Shift internal and external potential each 0.1 ms 
            // (medium time step)
            if (simtime % MEDIUMTIMESTEP == 0 && SHIFTPOTENTIALS)
            {
                // Compute weighted average of internal and external potential
                CALL(computeAveragePotentials(comm),ERR_FUNCERROR);

                // Ensure that weighted average of external potential
                // equals zero 
                n = nodes->begin();
                for (i = 0; i < nr_nodes; i++) 
                {
                    // Shift internal and external potential
                    (*n)->shiftPotentials(comm,average_extpot);
                    n++;
                }

                // Communicate with other processors
                if (comm != NULL) 
                {
                    // Communicate with other processors
                    comm->communicate(this,simtime);
                }
            }
        } // bidomain

        // Update mechanical state of tissue
        if (simtime % mechanics_timestep == 0 && spec->simulateMechanics())
        {
            // Update mechanical state of tissue
            CALL (updateMechanics(spec,comm,circulation),ERR_FUNCERROR);
        }

        // Update monitor files with time step 0.1 ms (medium time step)
        if (monitor != NULL && simtime % MEDIUMTIMESTEP == 0 &&
            simtime >= startmonitortime)
        {
			// Update monitor files
            CALL (monitor->updateFiles(),ERR_FUNCERROR);
        }
        
        // Remodel edges each ms (large time step)
        if (simtime % LARGETIMESTEP == 0)
        {
            // Remodel edges
            CALL (remodelEdges(simtime,spec),ERR_FUNCERROR);

            // Update conductivity factor for all nodes
            CALL (updateConductFactors(),ERR_FUNCERROR);
        }
    }

    // Destroy list of nodes to be updated
    delete nodelist;
}


// Method to initialize mechanical state of tissue
void Tissue::initializeMechanics (Specification *spec, Communicator *comm)
{
    // Declarations
    double fiber_force;       // Isotonic force applied to each fiber
    double fiber_stretch;     // Isometric stretch applied to each fiber
    double fiber_sarclength;  // Sarcomere length for each fiber
    double fiber_stretch_sum; // Sum over stretch of all fibers
    double fiber_error_sum;   // Sum over error of all fibers
    int    fiber_nodes_sum;   // Sum over number nodes of all fibers


    // Consistency checks
    if (nr_nodes == 0) 
    {
        cerr << "ERROR: Tissue not created\n";
        throw Error (ERR_NOTINITIALIZED);
    }
    if (spec == NULL)
    {
        cerr << "ERROR: No specification parameters\n";
        throw Error (ERR_NOTINITIALIZED);
    }
    if (fibers == NULL)
    {
        cerr << "ERROR: No fibers created\n";
        throw Error (ERR_NOTINITIALIZED);
    }
    if (!spec->simulateMechanics())
    {
        cerr << "ERROR: No specification of cardiomechanics\n";
        throw Error (ERR_INVALIDCALL);
    }

    // Parallel mechanics computation not supported
    if (comm != NULL)
    {
        // Print warning message
        cout << "WARNING: Parallel mechanics computation not supported!\n";
        cerr << "WARNING: Parallel mechanics computation not supported!\n";
    }

    // DEBUG TO DO: Parallel implementation

    // Isotonic simulation: divide force equally over the fibers
    fiber_force = spec->getIsotonicForce(simtime) / fibers->size();

    // Isometric simulation: assume equal stretch for all fibers
    fiber_stretch = spec->getIsometricStretch(simtime);

    // Isosarcometric simulation: assume equal sarcomere length for all fibers
    fiber_sarclength = spec->getIsosarcometricLength();

    // Initialize sum over stretch of all fibers
    fiber_stretch_sum = 0.0;

    // Initialize sum over error of all fibers
    fiber_error_sum = 0.0;

    // Initialize sum over number of nodes of all fibers
    fiber_nodes_sum = 0;

    // Reset tissue force
    tissue_force = 0.0;

    // Initialize mechanical state of all fibers
    list<Fiber*>::iterator f = fibers->begin();
    while (f != fibers->end())
    {
        // Distinguish between isotonic, isometric, isosarcometric 
        // and cardiac cycle simulation
        if (spec->isotonicSimulation())
        {
            // Initialize mechanical state of fiber (isotonic simulation)
            (*f)->initIsotonicForce(fiber_force);
        }
        else if (spec->isometricSimulation())
        {
            // Initialize mechanical state of fiber (isometric simulation)
            (*f)->initIsometricStretch(fiber_stretch);
        }
        else if (spec->isosarcometricSimulation())
        {
            // Initialize mechanical state of fiber (isosarcometric simulation)
            (*f)->initIsosarcometricLength(fiber_sarclength);
        }
        else if (spec->cardiacCycleSimulation())
        {
            // Cardiac cycle simulation (initialize as isotonic simulation)
            // Initialize mechanical state of fiber (isotonic simulation)
            (*f)->initIsotonicForce(fiber_force);
        }
		else
		{
			// Circadapt simulation (initialize to reference  stretch =1 )
			// Initialize mechanical state of fiber (isometric simulation)
			(*f)->initIsometricStretch(1);
		}


        // Update tissue force
        tissue_force += (*f)->getForce();

        // Update sum of fiber stretch
        fiber_stretch_sum += (*f)->getStretch();

        // Update sum over error of all fibers
        fiber_error_sum += (*f)->getErrorSum();

        // Update sum over number of nodes of all fibers
        fiber_nodes_sum += (*f)->getNrNodes();

        // Next fiber
        f++;
    }

    // Tissue stretch is defined as average fiber stretch
    tissue_stretch = fiber_stretch_sum / fibers->size();

    // Compute mechanics error
    mechanics_error = sqrt(fiber_error_sum/fiber_nodes_sum);
}


// Method to update mechanical state of tissue
void Tissue::updateMechanics (Specification *spec, Communicator *comm, Circulation *circulation)
{

	// Declarations
    double deltaT;                     // Time step in milliseconds
    double tissue_delta_stretch;       // Isometric and isotonic simulation
    double tissue_stretch_target_old;  // Isometric simulation
    double tissue_force_target_old;    // Isotonic simulation
    double tissue_delta_force;         // Isotonic simulation
    double sum_beta_over_alpha;        // Isotonic simulation
    double sum_one_over_alpha;         // Isotonic simulation
    double tissue_stretch_old;         // Cardiac cycle simulation
    double fiber_stretch_sum;          // Sum over stretch of all fibers
    double fiber_error_sum;            // Sum over error of all fibers
    int    fiber_nodes_sum;            // Sum over number nodes of all fibers
    double former_tissue_force;        // Tissue force (former timestep)
    double former_tissue_stretch;      // Tissue stretch (former timestep)
    list<Fiber*>::iterator f;          // Iterator over list of fibers

    // Consistency checks
    if (nr_nodes == 0) 
    {
        cerr << "ERROR: Tissue not created\n";
        throw Error (ERR_NOTINITIALIZED);
    }
    if (spec == NULL)
    {
        cerr << "ERROR: No specification parameters\n";
        throw Error (ERR_NOTINITIALIZED);
    }
    if (fibers == NULL)
    {
        cerr << "ERROR: No fibers created\n";
        throw Error (ERR_NOTINITIALIZED);
    }
    if (!spec->simulateMechanics())
    {
        cerr << "ERROR: No specification of cardiomechanics\n";
        throw Error (ERR_INVALIDCALL);
    }

    // Parallel mechanics computation not supported
    if (comm != NULL)
    {
        // Print warning message
        cout << "WARNING: Parallel mechanics computation not supported!\n";
        cerr << "WARNING: Parallel mechanics computation not supported!\n";
    }

    // DEBUG TO DO: Parallel implementation

    // Define time step in milliseconds
    deltaT = 0.001 * mechanics_timestep;

    // Set target isotonic force (isotonic simulation)
    tissue_force_target_old = tissue_force_target;
    tissue_force_target = spec->getIsotonicForce(simtime);

    // Set isometric stretch (isometric simulation)
    tissue_stretch_target_old = tissue_stretch_target;
    tissue_stretch_target = spec->getIsometricStretch(simtime);

    // Set isotonic force and isometric stretch for cardiac cycle simulation
    if (spec->cardiacCycleSimulation())
    {
        // Determine state in cardiac cycle
        switch (cardiac_cycle_state)
        {
            case RESTING:
                 // Resting state till 700 ms, 1700 ms, 2700 ms, etc. 
                 // (isotonic simulation)
                 tissue_force_target = spec->getRestingForce(simtime);

                 // Determine end of resting state
                 if ((simtime % 1000000) >= 700000)
                 {
                     // Switch to passive loading
                     setCardiacCycleState(PASSIVELOADING);

                     // Reset contraction parameters
                     CALL (resetContraction(),ERR_FUNCERROR);

                     // DEBUG
                     cerr << "Time: " << simtime;
                     cerr << " switch to passive loading\n";
                 }
                 break;

            case PASSIVELOADING:
                 // Passive loading till 1000 ms (isotonic simulation)
                 tissue_force_target = 
                     spec->getPreloadForce((simtime % 1000000) - 700000);

                 // Update isometric stretch
                 isometric_stretch = tissue_stretch;

                 // Determine end of passive loading
                 if ((simtime % 1000000) == 0)
                 {
                     // Switch to isometric contraction
                     setCardiacCycleState(ISOMETRICCONTRACTION);

                     // Applied stretch equals isometric stretch
                     tissue_stretch_target = isometric_stretch;
                     tissue_stretch_target_old = tissue_stretch_target;

                     // DEBUG
                     cerr << "Time: " << simtime;
                     cerr << " switch to isometric contraction\n";
                 }
                 break;

            case ISOMETRICCONTRACTION:
                 // Applied stretch equals isometric stretch
                 tissue_stretch_target = isometric_stretch;

                 // Determine end of isometric contraction state
                 if (tissue_force >= spec->getAfterloadForce())
                 {
                     // Switch to isotonic contraction
                     setCardiacCycleState(ISOTONICCONTRACTION);
 
                     // Applied force equals afterload
                     tissue_force_target = spec->getAfterloadForce();
                     tissue_force_target_old = tissue_force_target;

                     // DEBUG
                     cerr << "Time: " << simtime;
                     cerr << " switch to isotonic contraction\n";
                 }
                 break;

            case ISOTONICCONTRACTION:
                 // Applied force equals afterload
                 tissue_force_target = spec->getAfterloadForce();

                 // Update isometric stretch
                 tissue_stretch_old = isometric_stretch;
                 isometric_stretch = tissue_stretch;

                 // Determine end of isotonic contraction state
                 // Isotonic contraction lasts at least 100 ms
                 if (simtime - lastswitchtime > 100000 &&
                     tissue_stretch > tissue_stretch_old)
                 {
                     // Switch to isometric relaxation
                     setCardiacCycleState(ISOMETRICRELAXATION);

                     // Applied stretch equals isometric stretch
                     tissue_stretch_target = isometric_stretch;
                     tissue_stretch_target_old = tissue_stretch_target;

                     // Compute work
                     CALL (computeWork(),ERR_FUNCERROR);

                     // DEBUG
                     cerr << "Time: " << simtime;
                     cerr << " switch to isometric relaxation\n";
                 }
                 break;

            case ISOMETRICRELAXATION:
                 // Applied stretch equals isometric stretch
                 tissue_stretch_target = isometric_stretch;

                 // Determine end of isometric relaxation state
                 if ((simtime % 1000000) < 700000)
                 {
                     if (tissue_force <= spec->getRestingForce(simtime))
                     {
                         // Switch to resting state
                         setCardiacCycleState(RESTING);
 
                         // Applied force equals resting load
                         tissue_force_target = spec->getRestingForce(simtime);
                         tissue_force_target_old = tissue_force_target;

                         // DEBUG
                         cerr << "Time: " << simtime;
                         cerr << " switch to resting state\n";
                     }
                 }
                 else // (simtime % 1000000) >= 700000
                 {
		     if (tissue_force <= 
                         spec->getPreloadForce((simtime % 1000000) - 700000))
                     {
                         // Switch to passive loading
                         setCardiacCycleState(PASSIVELOADING);

                         // Reset contraction parameters
                         CALL (resetContraction(),ERR_FUNCERROR);

                         // Applied force equals time dependent passive load
                         tissue_force_target = 
                             spec->getPreloadForce((simtime % 1000000) - 700000);
                         tissue_force_target_old = tissue_force_target;
	
                         // DEBUG
                         cerr << "Time: " << simtime;
                         cerr << " switch to passive loading\n";
                     }
                 }
                 break;

            default:
                 // Wrong state
                 cerr << "WARNING: Wrong state for cardiac cycle simulation!\n";
                 setCardiacCycleState(RESTING);
                 break;
        } // switch
    }
	

    // Determine change in tissue stretch
    if (spec->isosarcometricSimulation())
    {
        // Isosarcometric simulation:
        // Change in tissue stretch is zero
        tissue_delta_stretch = 0.0;
    }
    else // Isotonic, isometric or carciac cycle simulation
    {
        // Compute tissue lengthening velocity
        if (isometricSimulation())
        {
    		// Isometric simulation (or isometric part of cardiac cycle)
            // Compute change in applied tissue stretch
            tissue_delta_stretch = 
				tissue_stretch_target - tissue_stretch_target_old;

            // Correct for deviation between applied stretch and actual stretch
            tissue_delta_stretch += isometriccorrect *
                (tissue_stretch_target_old - tissue_stretch);
        }
        else
        {
            // Isotonic simulation (or isotonic part of cardiac cycle)
            // Compute change in applied tissue force
            tissue_delta_force = tissue_force_target - tissue_force_target_old;

            // Correct for deviation between applied force and actual force
            tissue_delta_force += isotoniccorrect *
                (tissue_force_target_old - tissue_force);

            // Compute sum of beta over alpha and sum of one over alpha
            sum_beta_over_alpha = 0.0;
            sum_one_over_alpha = 0.0;
            f = fibers->begin();
            while (f != fibers->end())
            {
                sum_beta_over_alpha += (*f)->getBetaSum()/(*f)->getAlphaSum();
                sum_one_over_alpha  += 1.0/(*f)->getAlphaSum();
                f++;
            }

            // Compute change in applied tissue stretch
            tissue_delta_stretch = 
                (tissue_delta_force + sum_beta_over_alpha * deltaT) / 
                 sum_one_over_alpha;
        }
    }

    // Store tissue force and tissue stretch to compute tissue work
    former_tissue_force   = tissue_force;
    former_tissue_stretch = tissue_stretch;

    // Initialize sum over stretch of all fibers
    fiber_stretch_sum = 0.0;

    // Initialize sum over error of all fibers
    fiber_error_sum = 0.0;

    // Initialize sum over number of nodes of all fibers
    fiber_nodes_sum = 0;

    // Reset tissue force
    tissue_force = 0.0;

	// Update mechanical state of tissue
	if (spec->circAdaptSimulation())
	{
		// Fiber mechanics is updated by CircAdapt
		if (circulation->atEndDiastole())
		{
			// Reset contraction parameters
			CALL (resetContraction(),ERR_FUNCERROR);
			
			// DEBUG
			cerr << "Time " << simtime << " resetContraction()\n";
		}
		if (circulation->atEndSystole())
		{
            // Compute work
			CALL (computeWork(),ERR_FUNCERROR);

			// DEBUG
			cerr << "Time " << simtime << " computeWork()\n";
		}
		
		// Update mechanical state of all fibers
		f = fibers->begin();
		while (f != fibers->end())
		{
			// Update conductivities of edges for stretch
			if (spec->adjustConduct())
			{
				(*f)->updateConductivities();
			}

			// Update tissue force
			tissue_force += (*f)->getForce();

			// Update sum of fiber stretch
			fiber_stretch_sum += (*f)->getStretch();

			// Update sum over error of all fibers
			fiber_error_sum += (*f)->getErrorSum();

			// Update sum over number of nodes of all fibers
			fiber_nodes_sum += (*f)->getNrNodes();

			// Next fiber
		    ++f;
		}
	}
	else // no circadapt simulation
	{
		// Update mechanical state of all fibers
		f = fibers->begin();
		while (f != fibers->end())
		{
			// Update mechanical state
			(*f)->updateMechanics(tissue_delta_stretch,mechanics_timestep);

			// Update work each 0.1 ms
			if (simtime % MECHANICSTIMESTEP == 0)
			{
				// Update work
				(*f)->updateWork();
			}

			// Update conductivities of edges for stretch
			if (spec->adjustConduct())
			{
				(*f)->updateConductivities();
			}

			// Update tissue force
			tissue_force += (*f)->getForce();

			// Update sum of fiber stretch
			fiber_stretch_sum += (*f)->getStretch();

			// Update sum over error of all fibers
			fiber_error_sum += (*f)->getErrorSum();

			// Update sum over number of nodes of all fibers
			fiber_nodes_sum += (*f)->getNrNodes();

			// Next fiber
		    f++;
	   }
	}

    // Tissue stretch is defined as average fiber stretch
    tissue_stretch = fiber_stretch_sum / fibers->size();

    // Compute mechanics error
    mechanics_error = sqrt(fiber_error_sum/fiber_nodes_sum);

    // Update active part of tissue work
    // Substract average force times difference in strain
    // Average force is 0.5 * (force + former_force)
    // Difference in strain is (stretch - former_stretch)
    active_tissue_work -= 0.5 * (tissue_force + former_tissue_force) * 
                          (tissue_stretch - former_tissue_stretch);
}


// Method to set refractory period for all nodes
void Tissue::setRefracPeriod (Time refrac) 
{

    // Set refractory period for all nodes 
    vector<Node*>::iterator n = nodes->begin();
    for (int i = 0; i < nr_nodes; i++) 
    {
        (*n)->setRefracPeriod(refrac);
        n++;
    }
}


// Method to reset accuracy for all nodes to membrane accuracy
void Tissue::resetAccuracy()
{
    // Update accuracy to membrane accuracy level
    vector<Node*>::iterator n = nodes->begin();
    for (int i = 0; i < nr_nodes; i++) 
    {
        (*n)->updateAccuracy((*n)->getMemAccuracy(),getSimulationTime());
        n++;
    }

    // Set accuracy level and inform adjacent nodes
    n = nodes->begin();
    for (int i = 0; i < nr_nodes; i++) 
    {
        (*n)->setAccuracy((*n)->getMemAccuracy(),getSimulationTime());
        n++;
    }
}


// Method to set maximum time step for level in hierarchical simulation graph
void Tissue::setDeltaTmax (int level, double val)
{
    // Range check
    if (level < 0 || level >= MAXNRLEVELS)
    {
        // Out of range
        throw Error (ERR_OUT_OF_RANGE);
    }
    else
    {
        // Consistency check
        if (level >= nr_levels)
        {
            // Print warning message
            cerr << "WARNING: Trying to set maximum time step for level ";
            cerr << level << " while number of levels is " << nr_levels;
            cerr << "!\n";
        }

        // Set maximum time step for level
        deltaTmax[level] = val;
    }
}


// Method to set start time for monitor files
void Tissue::setStartMonitorTime (Time time)
{
    // Set start time for monitor files
    startmonitortime = time;
}


// Method to set simulation time
void Tissue::setSimulationTime (Time time)
{
    // Set simulation time
    simtime = time;
}


// Method to reset activation times
void Tissue::resetActivationTimes()
{
    // Reset activation times for all nodes 
    vector<Node*>::iterator n = nodes->begin();
    for (int i = 0; i < nr_nodes; i++) 
    {
        (*n)->resetActivationTime();
        n++;
    }
}


// Method to add new node at certain level
void Tissue::addNode(Node *node, bool local, int layer, int level) 
{
    // Consistency check: check if node is initialized
    if (node == NULL)
    {
        cerr << "ERROR: Node not initialized\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Consistency check: check if membrane behaviour is initialized
    if (node->getMembrane() == NULL)
    {
        cerr << "ERROR: Membrane behaviour not initialized for node ";
        cerr << " at layer " << layer << " and level " << level << "\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Consistency check: check if mechanical behaviour is initialized
    if (node->getMechanics() == NULL)
    {
        cerr << "ERROR: Membrane behaviour not initialized for node ";
        cerr << " at layer " << layer << " and level " << level << "\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Consistency check: check layer
    if (layer < 0 || layer >= nr_layers)
    {
        cerr << "ERROR: Request for layer " << layer;
        cerr << " while number of layers is " << nr_layers << "\n";
        throw Error (ERR_OUT_OF_RANGE);
    }

    // Consistency check: check level
    if (level < 0 || level >= nr_levels)
    {
        cerr << "ERROR: Request for level " << level;
        cerr << " while number of levels is " << nr_levels << "\n";
        throw Error (ERR_OUT_OF_RANGE);
    }

    // Consistency check: check number of nodes
    if (total_nr_levelnodes[layer][level] >= MAXNRNODES) 
    {
        cerr << "ERROR: Maximum number of nodes ";
        cerr << " on layer " << layer << " and level " << level << "\n";
        throw Error (ERR_MAXNRNODES);
    }

    // Set layer of node
    node->setLayer(layer);

    // Set level of node
    node->setLevel(level);

    // Add node to vector of pointers to all nodes corresponding to level
    (*all_levelnodes)[layer][level][total_nr_levelnodes[layer][level]] = node;

    // Increase total number of nodes for this layer and level in tissue
    total_nr_levelnodes[layer][level]++;

    // Add local nodes to 3D vector of pointers to nodes
    if (local)
    {
        // Node state will be updated by this processor
        node->setLocal();

        // Add node to 3D vector of pointers to nodes
        if (nr_levelnodes[layer][level] < MAXNRNODES)
        {
            // Add node to vector of pointers to nodes corresponding to level
            (*levelnodes)[layer][level][nr_levelnodes[layer][level]] = node;
            nr_levelnodes[layer][level]++;
        }
        else
        {
            // ERROR: Maximum number of nodes reached on this level
            cerr << "ERROR: Maximum number of nodes reached on ";
            cerr << " layer " << layer << " and level " << level << "\n";
            throw Error (ERR_MAXNRNODES);
        }
    }
    else
    {
        // Node will be updated by remote processor
        node->setRemote();
    }

    // Set id and add nodes on level 0 to vectors of nodes
    if (level == 0)
    {
        // Set id for node when not defined
        // Note that NodeId is unsigned, so we cast the constant NOTDEFINED
        if (node->getId() == (NodeId) NOTDEFINED)
        {
            // Set id for node based on total number of nodes in tissue
            node->setId((NodeId) total_nr_nodes);
        }

        // Add new node to vector of pointers to all nodes in tissue
        (*all_nodes)[total_nr_nodes] = node;
        total_nr_nodes++;

        // Add new node to vector of pointers to nodes to be simulated
        if (local)
        {
            // Add node to list of nodes simulated by this processor
            (*nodes)[nr_nodes] = node;
            nr_nodes++;

            // Set look-up table manager for local node
            if (lutman != NULL)
            {
                // Set look-up table manager for membrane behaviour of node
                CALL(node->setLookupTableManager(lutman),ERR_FUNCERROR);
            }
        }
    }
}


// Method to add new edge in longitudinal direction
void Tissue::addLongitudinalEdge (Edge *edge, int level) 
{
    // Consistency check: check if edge is initialized
    if (edge == NULL)
    {
        cerr << "ERROR: Edge not initialized\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Consistency check: edge must be longitudinal
    if (!edge->isLongitudinal())
    {
        cerr << "ERROR: Edge in longitudinal direction is not longitudinal\n";
        throw Error (ERR_PARAMETER);
    }

    // Consistency check: check level
    if (level < 0 || level >= nr_levels)
    {
        cerr << "ERROR: Request for level " << level;
        cerr << " while number of levels is " << nr_levels << "\n";
        throw Error (ERR_OUT_OF_RANGE);
    }

    // Consistency check: check number of edges
    if (total_nr_long_edges[level] >= MAXNREDGES) 
    {
        cerr << "ERROR: Maximum number of longitudinal edges ";
        cerr << " on level " << level << "\n";
        throw Error (ERR_MAXNREDGES);
    }

    // Add new edge to 2D vector of longitudinal edges
    (*long_edges)[level][total_nr_long_edges[level]] = edge;

    // Update number of edges in longitudinal direction
    total_nr_long_edges[level]++;
}


// Method to add new edge in transverse direction
void Tissue::addTransverseEdge (Edge *edge, int level) 
{
    // Consistency check: check if edge is initialized
    if (edge == NULL)
    {
        cerr << "ERROR: Edge not initialized\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Consistency check: edge must be transverse
    if (!edge->isTransverse())
    {
        cerr << "ERROR: Edge in transverse direction is not transverse\n";
        throw Error (ERR_PARAMETER);
    }

    // Consistency check: check level
    if (level < 0 || level >= nr_levels)
    {
        cerr << "ERROR: Request for level " << level;
        cerr << " while number of levels is " << nr_levels << "\n";
        throw Error (ERR_OUT_OF_RANGE);
    }

    // Consistency check: check number of edges
    if (total_nr_trans_edges[level] >= MAXNREDGES) 
    {
        cerr << "ERROR: Maximum number of transverse edges ";
        cerr << " on level " << level << "\n";
        throw Error (ERR_MAXNREDGES);
    }

    // Add new edge to 2D vector of transverse edges
    (*trans_edges)[level][total_nr_trans_edges[level]] = edge;

    // Update number of edges in transverse direction
    total_nr_trans_edges[level]++;
}


// Method to add new edge in transmural direction
void Tissue::addTransmuralEdge (Edge *edge, int level) 
{
    // Consistency check: check if edge is initialized
    if (edge == NULL)
    {
        cerr << "ERROR: Edge not initialized\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Consistency check: edge must be transmural
    if (!edge->isTransmural())
    {
        cerr << "ERROR: Edge in transmural direction is not transmural\n";
        throw Error (ERR_PARAMETER);
    }

    // Consistency check: check level
    if (level < 0 || level >= nr_levels)
    {
        cerr << "ERROR: Request for level " << level;
        cerr << " while number of levels is " << nr_levels << "\n";
        throw Error (ERR_OUT_OF_RANGE);
    }

    // Consistency check: check number of edges
    if (total_nr_transmur_edges[level] >= MAXNREDGES) 
    {
        cerr << "ERROR: Maximum number of transmural edges ";
        cerr << " on level " << level << "\n";
        throw Error (ERR_MAXNREDGES);
    }

    // Add new edge to 2D vector of transmural edges
    (*transmur_edges)[level][total_nr_transmur_edges[level]] = edge;

    // Update number of edges in transmural direction
    total_nr_transmur_edges[level]++;
}


// Method to add new fiber
void Tissue::addFiber (Fiber* fiber)
{
    // Consistency check: check if fiber is initialized
    if (fiber == NULL)
    {
        cerr << "ERROR: Fiber not initialized\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Add fiber to list of pointers to fibers
    fibers->insert(fibers->end(),fiber);
}


// Method to get pointer to first node
Node *Tissue::firstNode () 
{
    // Reset node index
    node_index = 0;

    // Return pointer to first node
    if (nr_nodes > 0)
    {
        // First node exists
        return ((*nodes)[node_index]);
    }
    else
    {
        // First node does not exist
        return(NULL);
    }
}


// Method to get pointer to next node
Node *Tissue::nextNode () 
{
    // Increase node index
    node_index++;

    // Return pointer to next node
    if (node_index < nr_nodes)
    {
        // Next node exists
        return ((*nodes)[node_index]);
    }
    else
    {
        // Next node does not exist
        return (NULL);
    }
}


// Virtual method to get pointer to node depending on id, layer and level
Node *Tissue::getNode(NodeId id, int layer, int level)
{
    // Check whether given id is within range
    if (id >= 0 && id < (NodeId) total_nr_levelnodes[layer][level])
    {
        // Return pointer to node
        return (*all_levelnodes)[layer][level][id];
    }
    else
    {
        // Check whether given id is from a child node
        if (id >= OFFSET_CHILDNODE_ID)
        {
            // Compute level of child node in hierarchical simulation graph
            int lev = id / OFFSET_CHILDNODE_ID;

            // Recover parent node on level 0
            NodeId parent_id = 
                (id % OFFSET_CHILDNODE_ID) / 
                ((int) std::pow((double)MAXNRCHILDNODES,(double)lev));
            CompoundNode *parent_node;
            parent_node = (CompoundNode *) getNode(parent_id,layer,0);

            // Return pointer to requested child node
            if (parent_node != NULL)
            {
                // Obtain pointer to requested child node from parent node
                return((parent_node)->getChildNode(id));
            }
            else
            {
                // Parent node cannot be recovered
                cerr << "ERROR: Cannot recover parent node ";
                cerr << parent_id << " for node " << id << "\n";
                throw Error (ERR_FUNCERROR);
            }
        }
        else
        {
            // Request for node which is not within range
            cerr << "ERROR: Request for node id " << id;
            cerr << " while number of nodes on layer " << layer;
            cerr << " and level " << level << " is ";
            cerr << total_nr_levelnodes[layer][level] << "\n";
            throw Error (ERR_OUT_OF_RANGE);
            return (NULL);
        }
    }
}


// Method to defibrillate tissue
void Tissue::defibrillate(Time time, Specification *spec)
{
    // Consistency check: check if specification exists
    if (spec == NULL)
    {
        throw Error (ERR_NOTINITIALIZED);
    }

    // Defibrillate within defibrillation start and end time
    if (spec->defibDefined() && time >= spec->getDefibStarttime() && 
        time < spec->getDefibEndtime())
    {
        // Defibrillate all anodal and cathodal nodes
        vector<Node*>::iterator n = nodes->begin();
        for (int i = 0; i < nr_nodes; i++) 
        {
            // Defibrillate anodal nodes
            if ((*n)->isType(ANODALNODE))
            {
                // Apply specified anodal potential to defibrillate
                (*n)->defibrillate(spec->getAnodalPotential());
            }

            // Defibrilate cathodal nodes
            if ((*n)->isType(CATHODALNODE))
            {
                // Apply specified cathodal potential to defibrillate
                (*n)->defibrillate(spec->getCathodalPotential());
            }

            // Next node
            n++;
        }
    }
}


// Method to remodel edges to simulate fibrosis and gap junction remodeling
void Tissue::remodelEdges(Time time, Specification *spec)
{
    // Consistency check: check if specification exists
    if (spec == NULL)
    {
        throw Error (ERR_NOTINITIALIZED);
    }

    // Consistency check: check number of levels
    if (nr_levels < 1 || nr_levels > MAXNRLEVELS)
    {
        throw Error (ERR_NOTINITIALIZED);
    }

    // Consistency check: check if edges exist
    if (long_edges == NULL && trans_edges == NULL)
    {
        throw Error (ERR_NOTINITIALIZED);
    }

    // Simulation of fibrosis
    if (time <= spec->getFibrosisEndtime() && 
        time % spec->getFibrosisInterval() == 0)
    {
        // Remodel transverse edges to simulate fibrosis
        // Remodel edges on lowest level only
        vector<Edge*>::iterator e = ((*trans_edges)[nr_levels-1]).begin();
        for (int i = 0; i < total_nr_trans_edges[nr_levels-1]; i++) 
        {
            spec->remodelFibrosis(time,(*e));
            e++;
        }
    }

    // Simulation of gap junction remodeling in longitudinal direction
    if (time <= spec->getLongGapEndtime() && 
        time % spec->getLongGapInterval() == 0)
    {
        // Remodel longitudinal edges to simulate gap junction remodeling
        // Remodel edges on lowest level only
        vector<Edge*>::iterator e = ((*long_edges)[nr_levels-1]).begin();
        for (int i = 0; i < total_nr_long_edges[nr_levels-1]; i++) 
        {
            spec->remodelLongGapJunction(time,(*e));
            e++;
        }
    }
 
    // Simulation of gap junction remodeling in transverse direction
    if (time <= spec->getTransGapEndtime() && 
        time % spec->getTransGapInterval() == 0)
    {
        // Remodel transverse edges to simulate gap junction remodeling
        // Remodel edges on lowest level only
        vector<Edge*>::iterator e = ((*trans_edges)[nr_levels-1]).begin();
        for (int i = 0; i < total_nr_trans_edges[nr_levels-1]; i++) 
        {
            spec->remodelTransGapJunction(time,(*e));
            e++;
        }
    }
}


// Method to reset contraction parameters
void Tissue::resetContraction()
{
    // Consistency checks
    if (nr_nodes == 0) 
    {
        cerr << "ERROR: Tissue not created\n";
        throw Error (ERR_NOTINITIALIZED);
    }
    if (fibers == NULL)
    {
        cerr << "ERROR: No fibers created\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Reset contraction parameters for all fibers
    list<Fiber*>::iterator f = fibers->begin();
    while (f != fibers->end())
    {
        // Reset contraction parameters for all nodes in fiber
        (*f)->resetContraction();

        // Next fiber
        f++;
    }

    // Compute average active work per node
    average_active_work = 0.0;
    vector<Node*>::iterator n = nodes->begin();
    for (int i = 0; i < nr_nodes; i++) 
    {
        average_active_work += ((*n)->getMechanics())->getTotalActiveWork();
        n++;
    }
    average_active_work /= nr_nodes;

    // Determine total active tissue work
    total_active_tissue_work = active_tissue_work;

    // Initialize passive part of tissue work
    passive_tissue_work = -0.5 * tissue_force * (tissue_stretch - 1);

    // Initialize active part of tissue work
    active_tissue_work = 0.0;
}


// Method to compute work
void Tissue::computeWork()
{
    // Consistency checks
    if (nr_nodes == 0) 
    {
        cerr << "ERROR: Tissue not created\n";
        throw Error (ERR_NOTINITIALIZED);
    }
    if (fibers == NULL)
    {
        cerr << "ERROR: No fibers created\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Compute work for all fibers
    list<Fiber*>::iterator f = fibers->begin();
    while (f != fibers->end())
    {
        // Compute work for all nodes in fiber
        (*f)->computeWork();

        // Next fiber
        f++;
    }

    // Compute average total work per node
    average_total_work = 0.0;
    vector<Node*>::iterator n = nodes->begin();
    for (int i = 0; i < nr_nodes; i++) 
    {
        average_total_work += ((*n)->getMechanics())->getTotalWork();
        n++;
    }
    average_total_work /= nr_nodes;

    // Update passive part of tissue work
    passive_tissue_work += 0.5 * tissue_force * (tissue_stretch - 1);

    // Compute total tissue work
    total_tissue_work = passive_tissue_work + active_tissue_work;
}


// Method to update work for each node
void Tissue::updateWork()
{
    // Consistency checks
    if (nr_nodes == 0) 
    {
        cerr << "ERROR: Tissue not created\n";
        throw Error (ERR_NOTINITIALIZED);
    }
    if (fibers == NULL)
    {
        cerr << "ERROR: No fibers created\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Update work for all fibers
    list<Fiber*>::iterator f = fibers->begin();
    while (f != fibers->end())
    {
        // Update work for all nodes in fiber
        (*f)->updateWork();

        // Next fiber
        f++;
    }
}


// Method to remodel electrophysiology
void Tissue::remodelElectrophysiology(Specification *spec)
{
    // Declarations
    bool   useactivework;        // Use active work when true
	bool   remodel_celltype;     // Remodel cell type when true
    double target_work;          // Target active/total work
    vector<Node*>::iterator n;   // Iterator over nodes
    list<Fiber*>::iterator  f;   // Iterator over fibers

    // Consistency checks
    if (nr_nodes == 0) 
    {
        cerr << "ERROR: Tissue not created\n";
        throw Error (ERR_NOTINITIALIZED);
    }
    if (spec == NULL)
    {
        cerr << "ERROR: No specification parameters\n";
        throw Error (ERR_NOTINITIALIZED);
    }
    if (fibers == NULL)
    {
        cerr << "ERROR: No fibers created\n";
        throw Error (ERR_NOTINITIALIZED);
    }
    if (!spec->simulateMechanics())
    {
        cerr << "ERROR: No specification of cardiomechanics\n";
        throw Error (ERR_INVALIDCALL);
    }

    // Determine whether target work is specified
    if (spec->remodelTargetWork() && spec->remodelActiveWork())
    {
        // Use specified active work for remodeling
        useactivework = true;
        target_work   = spec->getTargetActiveWork();
    }
    else if (spec->remodelTargetWork() && spec->remodelTotalWork())
    {
        // Use specified total work for remodeling
        useactivework = false;
        target_work   = spec->getTargetTotalWork();
    }
    else
    {		
		// Use active work or total work for remodeling
        if (spec->remodelActiveWork())
        {
            // Use average active work for remodeling
            useactivework = true;
			target_work = average_active_work;
        }
        else
        {
            // Use average total work for remodeling
            useactivework = false;
            target_work = average_total_work;
        }
    }

	// Determine whether cell type should be remodeled
	remodel_celltype = spec->remodelCellType();

    // Electrophysiological remodeling after twenty seconds
    if (simtime > 20000000)
    {
        // Remodel electrophysiology for all fibers
        f = fibers->begin();
        while (f != fibers->end())
        {
            // Remodel electrophysiology for all nodes in fiber
            (*f)->remodelElectrophysiology(target_work,useactivework,
				                           remodel_celltype);

            // Next fiber
            f++;
        }
    }
}


// Method to compute weighted average of internal and external potential
void Tissue::computeAveragePotentials (Communicator *comm)
{
    /*------------------------------------------------------+
    | Compute weighted average of the internal and external |
    | potential of the entire tissue where the membrane     |
    | surface functions as weight.                          |
    +------------------------------------------------------*/

    // Declarations
    double node_memsurface;
    double sum_intpot, sum_extpot, sum_memsurface;
    double total_intpot, total_extpot, total_memsurface;

    // Compute sum of internal potential, sum of external potential
    // and sum of membrane surface of all local nodes
    sum_intpot = 0.0;
    sum_extpot = 0.0;
    sum_memsurface = 0.0;
    vector<Node*>::iterator n = nodes->begin();
    for (int i = 0; i < nr_nodes; i++) 
    {
        // Add membrane surface of individual node to sum of membrane surface
        node_memsurface = (*n)->getMembraneSurface();
        sum_memsurface += node_memsurface;

        // Add total internal potential of individual node to sum of intpot
        sum_intpot += node_memsurface * (*n)->averageInternalPotential();

        // Add total external potential of individual node to sum of extpot
        sum_extpot += node_memsurface * (*n)->averageExternalPotential();

        // Next node
        n++;
    }

    // Compute total sum of membrane surface and potentials
    if (comm != NULL)
    {
        // Multiple processors
        // Compute total sum of membrane surface
        total_memsurface = comm->computeSum(sum_memsurface);

        // Compute total sum of internal potential
        total_intpot = comm->computeSum(sum_intpot);

        // Compute total sum of external potential
        total_extpot = comm->computeSum(sum_extpot);
    }
    else
    {
        // Single processor
        total_memsurface = sum_memsurface;
        total_intpot     = sum_intpot;
        total_extpot     = sum_extpot;
    }

    // Compute weighted average of internal and external potential
    if (total_memsurface != 0)
    {
        // Compute weighted average
        average_intpot = total_intpot / total_memsurface;
        average_extpot = total_extpot / total_memsurface;
    }
    else
    {
        // Error: total membrane surface is zero
        cerr << "WARNING: Total membrane surface is zero!\n";
        average_intpot = total_intpot;
        average_extpot = total_extpot;
    }
}


// Method to compute total internal and external current
double Tissue::totalCurrent() const
{
    /*----------------------------------------------------+
    | According to the Cellular Atrium Model, the sum of  |
    | internal and external node currents should be zero. |
    +----------------------------------------------------*/

    // Declarations
    double total_current;
    vector<Node*>::iterator n;
    int i;

    // Compute total internal and external current
    total_current = 0.0;
    n = nodes->begin();
    for (i = 0; i < nr_nodes; i++) 
    {
        // Add total current of individual node
        total_current += (*n)->totalCurrent();
        n++;
    }

    // Return total current
    return total_current;
}


// Method to compute total error
double Tissue::totalError() const
{
    /*----------------------------------------------------+
    | According to the Cellular Bidomain Model, the sum of|
    | internal and external node current should be zero   |  
    | for each node. The total error gives an indication  |
    | of the deviation of the total current from zero.    |
    +----------------------------------------------------*/

    // Declarations
    double total_current;
    double total_error;
    vector<Node*>::iterator n;
    int i;

    // Compute total error
    total_error = 0.0;
    n = nodes->begin();
    for (i = 0; i < nr_nodes; i++) 
    {
        // Compute total current of individual node
        total_current = (*n)->totalCurrent();

        // Add error of individual node
        total_error += total_current * total_current;

        // Next node
        n++;
    }

    // Return total error
    return (sqrt(total_error/nr_nodes));
}


// Method to get maximum error of single node
double Tissue::getMaxNodeError() const
{
    // Return maximum error of single node
    return (Node::getMaxError());
}


// Method to get average error of single node
double Tissue::getAverNodeError() const
{
    // Return average error of single node
    return (Node::getAverError());
}


// Method to get number of large time step updates
int Tissue::getNrLargeUpdates() const
{
    // Return total number of large time step updates
    return (Node::getNrLargeUpdates());
}


// Method to reset number of large time step updates
void Tissue::resetNrLargeUpdates()
{
    // Reset number of large time step updates
    Node::resetNrLargeUpdates();
}


// Method to get total number of small time step updates
int Tissue::getNrSmallUpdates() const
{
    // Return total number of small time step updates
    return (Node::getNrSmallUpdates());
}


// Method to reset number of small time step updates
void Tissue::resetNrSmallUpdates()
{
    // Reset number of small time step updates
    Node::resetNrSmallUpdates();
}


// Method to write position of all nodes of certain layer and level to file
void Tissue::writePosition(Communicator *comm, string filename,
                           int layer, int level) 
{
    // Declarations
    bool      finished, ready;     // Boolean help variables
    int       count;               // Count number of local nodes written to file
    time_t    timestamp;           // Date and time
    char      datetime[MAXNAMLEN]; // String to store date and time
    ofstream *file;                // File pointer to simulation status file

    // Consistency check: check layer in simulation graph
    if (layer < 0 || layer >= getNrLayers())
    {
        // Error: layer out of range
        throw Error (ERR_OUT_OF_RANGE);
    }

    // Consistency check: check level in hierarchical simulation graph
    if (level < 0 || level >= getNrLevels())
    {
        // Error: level out of range
        throw Error (ERR_OUT_OF_RANGE);
    }

    // Initialize file pointer
    file = NULL;

    // Root processor opens simulation status file and writes header
    if (comm == NULL || comm->isRoot())
    {
        // Write message to screen
        cout << "Write positions of nodes in layer " << layer;
        cout << " level " << level << " to file " << filename << "\n";

        // Open simulation status file to write
        file = new ofstream (filename.c_str());
        if (!*file) 
        {
            cerr << "ERROR: Cannot open file " << filename << "\n";
            throw Error (ERR_OPENERR);
        }

        // Set precision for simulation status file
        file->precision(PRECISION);

        // Determine date and time
        datetime[0] = '\0';
        if (time(&timestamp) != -1)
        {
            char *timeString = std::ctime(&timestamp);
            if (timeString != NULL)
            {
                std::snprintf(datetime, MAXNAMLEN, "%s", timeString);
            }
        }

        // Write file header
        *file << "% Position file for layer " << layer;
        *file << " and level " << level << ":\n";
        *file << "% " << filename << "\n";
        *file << "% Created by CardioSimulator\n";
        *file << "% " << datetime << "\n";

        // Write tissue dimensions to file
        *file << "% Tissue parameters:\n";
        *file << "% Length   : " << length << "\n";
        *file << "% Width    : " << width << "\n";
        *file << "% Height   : " << height << "\n";
        *file << "%\n";

        // Write number of layers, levels, nodes and edges to file
        *file << "% Number of layers        : " << nr_layers << "\n";
        *file << "% Number of levels        : " << nr_levels << "\n";
        *file << "% Number of nodes         : " << total_nr_nodes << "\n";
        *file << "% Number of nodes on level: ";
        *file << total_nr_levelnodes[layer][level] << "\n";
        *file << "% Nr longitudinal edges   : ";
        *file << total_nr_long_edges[level] << "\n";
        *file << "% Nr transverse edges     : ";
        *file << total_nr_trans_edges[level] << "\n";
        *file << "% Nr transmural edges     : ";
        *file << total_nr_transmur_edges[level] << "\n";
        *file << "%\n";

        // Write information to file
        *file << "% This file contains the following data for each node:\n";
        *file << "%     1. Node identification number\n";
        *file << "%     2. X-position\n";
        *file << "%     3. Y-position\n";
        *file << "%     4. Z-position\n";
        *file << "%     5. Reference length (cm)\n";
        *file << "%     6. Width (cm)\n";
        *file << "%     7. Height (cm)\n";
        *file << "%     8. Membrane surface (cm2)\n";
        *file << "%\n";
    }

    // Write position of each node to file
    if (comm == NULL)
    {
        // No communication with other processors
        for (int i = 0; i < nr_levelnodes[layer][level]; i++) 
        {
            // Write state of node to file
            ((*levelnodes)[layer][level][i])->writePosition(file);
        }
    }
    else  // Communication with other processors
    {
        // Distinguish between root and network processor
        if (comm->isRoot())
        {
            // Create vector to store node id's received from each processor
            vector<int> received_nodeid(comm->getNrProcs());

            // Initialize first entry in array with own first node id
            if (nr_nodes > 0)
            {
                // Smallest node id is id of first local node
                received_nodeid[0] = 
                    (int) ((*levelnodes)[layer][level][0])->getId();
            }
            else
            {
                // No local nodes
                received_nodeid[0] = NOTDEFINED;
            }
           
            // Receive integer containing node id from each processor
            for (int p = 1; p < comm->getNrProcs(); p++)
            {
                received_nodeid[p] = comm->receiveInt(p);
            }

            // Count number of local nodes for which state is written to file
            count = 0;

            // Collect node states and write to file
            finished = false;
            while (!finished)
            {
                // Find processor with smallest node id
                int smallest_nodeid = NOTDEFINED;
                int procid = NOTDEFINED;
                for (int p = 0; p < comm->getNrProcs(); p++)
                {
                    // Update smallest node id and processor id
                    if (received_nodeid[p] != NOTDEFINED &&
                        (procid == NOTDEFINED || 
                         received_nodeid[p] < smallest_nodeid))
                    {
                        // Replace smallest node id and processor id
                        smallest_nodeid = received_nodeid[p];
                        procid = p;
                    }
                }

                // Finished when processor with smallest node id is not found
                if (procid == NOTDEFINED)
                {
                    // All local and remote nodes are written to file
                    finished = true;
                }
                else // Processor with smallest node id is found
                {
                    // Check if smallest node id comes from root processor
                    if (procid == 0)
                    {
                        // Write local node states to file
                        // Proceed till all local nodes are written to file or
                        // next node id differs more than one with current id
                        ready = false;
                        while (count < nr_levelnodes[layer][level] && !ready)
                        {
                            // Set pointer to local node
                            Node *node = (*levelnodes)[layer][level][count];

                            // Write position of local node to file
                            node->writePosition(file);

                            // Compare node id of next node to current node id
                            NodeId curr_id = (int) node->getId();

                            // Count number of local nodes written to file
                            count++;

                            // Check if current batch ready
                            if (count < nr_levelnodes[layer][level])
                            {
                                // Check if next node id differs more
                                // than one with current node id
                                node = (*levelnodes)[layer][level][count];
                                if (node->getId() != curr_id+1)
                                {
                                    // Next node id differs more
                                    // than one with current id
                                    ready = true;
                                }
                                else
                                {
                                    // Not all local nodes are written to file
                                    received_nodeid[0] = (int) node->getId();
                                }
                            }
                            else // count >= nr_levelnodes[layer][level]
                            {
                                // All local nodes are written to file
                                received_nodeid[0] = NOTDEFINED;
                            }
                        }
                    }
                    else  // Smallest node id comes from remote processor
                    {
                        // Receive string from remote processor 
                        // and write to file
                        *file << comm->receiveString(procid);

                        // Receive smallest node id from remote processor
                        received_nodeid[procid] = comm->receiveInt(procid);
                    }
                }
            }  // while (!finished)
        }
        else  // Network processor
        {
            // Send smallest node id to root processor
            if (nr_levelnodes[layer][level] > 0)
            {
                // Smallest node id is id of first local node
                comm->sendIntToRoot(((*levelnodes)[layer][level][0])->getId());
                finished = false;
            }
            else
            {
                // No local nodes
                comm->sendIntToRoot(NOTDEFINED);
                finished = true;
            }

            // Count number of local nodes for which state is written to file
            count = 0;

            // Send node states of all local nodes to root processor
            while (!finished)
            {
                // Write local node states to string stream
                ostringstream *ost = new ostringstream();

                // Set precision for string stream
                ost->precision(PRECISION);

                // Write local node positions to string stream
                // Proceed till all local nodes are written to string stream or
                // next node id differs more than one with current node id
                ready = false;
                while (count < nr_levelnodes[layer][level] && !ready)
                {
                    // Set pointer to node
                    Node *node = (*levelnodes)[layer][level][count];

                    // Write position of node to string stream
                    node->writePosition(ost);

                    // Compare node id of next node to current node id
                    NodeId curr_id = (int) node->getId();

                    // Count number of local nodes written to string stream
                    count++;

                    // Check if next node id differs more than one with 
                    // current node id
                    if (count < nr_levelnodes[layer][level])
                    {
                        node = (*levelnodes)[layer][level][count];
                        if (node->getId() != curr_id)
                        {
                            // Next node id differs more than one
                            // with current id
                            ready = true;
                        }
                    }
                } // while (count < nr_levelnodes[layer][level] && !ready)

                // Send string stream as string to root processor
                comm->sendStringToRoot(ost->str());

                // Destroy stream string
                delete ost;
                    
                // Check if all local nodes are written to file
                if (count == nr_levelnodes[layer][level])
                {
                    // All local nodes are written to file
                    comm->sendIntToRoot(NOTDEFINED);
                    finished = true;
                }
                else
                {
                    // Not all local nodes are written to file
                    Node *node = (*levelnodes)[layer][level][count];
                    int next_id = (int) node->getId();
                    comm->sendIntToRoot(next_id);
                }
            } // while (!finished)
        }
    }
        
    // Close position file (root processor)
    if (file != NULL)
    {
        // End of file
        *file << "% End of position file: " << filename << "\n";

        // Close position file
        file->close();
    }
}


// Method to write simulation state of certain level to file
void Tissue::writeState(Communicator *comm, string filename,
                        int layer, int level) 
{
    // Declarations
    bool      finished, ready;     // Boolean help variables
    int       count;               // Count number of local nodes written to file
    time_t    timestamp;           // Date and time
    char      datetime[MAXNAMLEN]; // String to store date and time
    ofstream *file;                // File pointer to simulation status file

    // Consistency check: check layer in simulation graph
    if (layer < 0 || layer >= getNrLayers())
    {
        // Error: layer out of range
        throw Error (ERR_OUT_OF_RANGE);
    }

    // Consistency check: check level in hierarchical simulation graph
    if (level < 0 || level >= getNrLevels())
    {
        // Error: level out of range
        throw Error (ERR_OUT_OF_RANGE);
    }

    // Initialize file pointer
    file = NULL;

    // Root processor opens simulation status file and writes header
    if (comm == NULL || comm->isRoot())
    {
        // Write message to screen
        cout << "Write status of layer " << layer;
        cout << " level " << level << " to file " << filename << "\n";

        // Open simulation status file to write
        file = new ofstream (filename.c_str());
        if (!*file) 
        {
            cerr << "ERROR: Cannot open file " << filename << "\n";
            throw Error (ERR_OPENERR);
        }

        // Set precision for simulation status file
        file->precision(PRECISION);

        // Determine date and time
        datetime[0] = '\0';
        if (time(&timestamp) != -1)
        {
            char *timeString = std::ctime(&timestamp);
            if (timeString != NULL)
            {
                std::snprintf(datetime, MAXNAMLEN, "%s", timeString);
            }
        }

        // Write file header
        *file << "% Simulation status file for layer " << layer;
        *file << " and level " << level << ":\n";
        *file << "% " << filename << "\n";
        *file << "% Created by CardioSimulator\n";
        *file << "% " << datetime << "\n";

        // Write tissue dimensions to file
        *file << "% Tissue parameters:\n";
        *file << "% Length   : " << length << "\n";
        *file << "% Width    : " << width << "\n";
        *file << "% Height   : " << height << "\n";
        *file << "%\n";

        // Write number of layers, levels, nodes and edges to file
        *file << "% Number of layers        : " << nr_layers << "\n";
        *file << "% Number of levels        : " << nr_levels << "\n";
        *file << "% Number of nodes         : " << total_nr_nodes << "\n";
        *file << "% Number of nodes on level: ";
        *file << total_nr_levelnodes[layer][level] << "\n";
        *file << "% Nr longitudinal edges   : ";
        *file << total_nr_long_edges[level] << "\n";
        *file << "% Nr transverse edges     : ";
        *file << total_nr_trans_edges[level] << "\n";
        *file << "% Nr transmural edges     : ";
        *file << total_nr_transmur_edges[level] << "\n";
        *file << "%\n";

        // Write simulation time steps and current time to file
        *file << "% Simulation time steps and current simulation time:\n";
        *file << "% Small timestep          : " << small_timestep << "\n";
        *file << "% Medium timestep         : " << medium_timestep << "\n";
        *file << "% Large timestep          : " << large_timestep << "\n";
        *file << "% Small membrane timestep : " << small_mem_timestep << "\n";
        *file << "% Medium membrane timestep: " << medium_mem_timestep << "\n";
        *file << "% Large membrane timestep : " << large_mem_timestep << "\n";
        *file << "% Maximum nr iterations   : " << maxnriter << "\n";
        *file << "% Medium nr iterations    : " << mednriter << "\n";
        *file << "% Minimum nr iterations   : " << minnriter << "\n";
        *file << "% Current simulation time : " << simtime << "\n";
        *file << "%\n";

        // Compute minimum and maximum membrane surface
        double min_memsurf = 2000.0;
        double max_memsurf = 0.0;
        for (int i = 0; i < total_nr_levelnodes[layer][level]; i++) 
        {
            // Update minimum membrane surface
            min_memsurf =
            min(min_memsurf,
                ((*all_levelnodes)[layer][level][i])->getMembraneSurface());

            // Update maximum membrane surface
            max_memsurf =
            max(max_memsurf,
                ((*all_levelnodes)[layer][level][i])->getMembraneSurface());
        }

        // Write meaning of parameters and bounds to file
        *file << "% This file contains the following data for each node\n";
        *file << "node_id\t\t\t" << 0 << "\t";
        *file << (total_nr_levelnodes[layer][level]-1) << "\n";
        *file << "last_update_time\t";
        *file << (simtime - large_timestep) << "\t" << simtime << "\n";
        *file << "membrane_potential\t";
        *file << MINVISMEMPOT << "\t" << MAXVISMEMPOT << "\n";
        *file << "internal_potential\t";
        *file << MINVISINTPOT << "\t" << MAXVISINTPOT << "\n";
        *file << "external_potential\t";
        *file << MINVISEXTPOT << "\t" << MAXVISEXTPOT << "\n";
        *file << "membrane_current\t";
        *file << MINVISMEMCUR << "\t" << MAXVISMEMCUR << "\n";
        *file << "internal_current\t";
        *file << MINVISINTCUR << "\t" << MAXVISINTCUR << "\n";
        *file << "external_current\t";
        *file << MINVISEXTCUR << "\t" << MAXVISEXTCUR << "\n";
        *file << "force\t";
        *file << MINVISFORCE << "\t" << MAXVISFORCE << "\n";
        *file << "stretch_ratio\t";
        *file << MINVISSTRETCH << "\t" << MAXVISSTRETCH << "\n";
        *file << "sarcomere_length\t";
        *file << MINSARCOMERELENGTH << "\t" << MAXSARCOMERELENGTH << "\n";
        *file << "calcium_concentration\t";
        *file << MINCALCIUMCONC << "\t" << MAXCALCIUMCONC << "\n";
        *file << "error\t"; 
        *file << MINVISERROR << "\t" << MAXVISERROR << "\n";
        *file << "membrane_surface\t"; 
        *file << min_memsurf << "\t" << max_memsurf << "\n";
        *file << "simulation_accuracy\t"; 
        *file << MINACCURACY << "\t" << MAXACCURACY << "\n";
        *file << "remodeling_factor\t"; 
        *file << MINREMODELINGFACTOR << "\t" << MAXREMODELINGFACTOR << "\n";
		*file << "cell_type\t"; 
        *file << MINCELLTYPE << "\t" << MAXCELLTYPE << "\n";
        *file << "total_work\t"; 
        *file << MINVISTOTALWORK << "\t" << MAXVISTOTALWORK << "\n";
        *file << "total_active_work\t"; 
        *file << MINVISACTIVEWORK << "\t" << MAXVISACTIVEWORK << "\n";
        if (comm != NULL)
        {
            // Parallel simulation
            *file << "processor_id\t";
            *file << ROOTID << "\t" << (comm->getNrProcs() - 1) << "\n";
        }
        *file << "\n% State of each node:\n";
    }

    // Write state of each node to file
    if (comm == NULL)
    {
        // No communication with other processors
        for (int i = 0; i < nr_levelnodes[layer][level]; i++) 
        {
            // Write state of node to file
            ((*levelnodes)[layer][level][i])->writeState(file);

            // New line
            *file << "\n";
        }
    }
    else  // Communication with other processors
    {
        // Distinguish between root and network processor
        if (comm->isRoot())
        {
            // Create vector to store node id's received from each processor
            vector<int> received_nodeid(comm->getNrProcs());

            // Initialize first entry in array with own first node id
            if (nr_nodes > 0)
            {
                // Smallest node id is id of first local node
                received_nodeid[0] = 
                    (int) ((*levelnodes)[layer][level][0])->getId();
            }
            else
            {
                // No local nodes
                received_nodeid[0] = NOTDEFINED;
            }
           
            // Receive integer containing node id from each processor
            for (int p = 1; p < comm->getNrProcs(); p++)
            {
                received_nodeid[p] = comm->receiveInt(p);
            }

            // Count number of local nodes for which state is written to file
            count = 0;

            // Collect node states and write to file
            finished = false;
            while (!finished)
            {
                // Find processor with smallest node id
                int smallest_nodeid = NOTDEFINED;
                int procid = NOTDEFINED;
                for (int p = 0; p < comm->getNrProcs(); p++)
                {
                    // Update smallest node id and processor id
                    if (received_nodeid[p] != NOTDEFINED &&
                        (procid == NOTDEFINED || 
                         received_nodeid[p] < smallest_nodeid))
                    {
                        // Replace smallest node id and processor id
                        smallest_nodeid = received_nodeid[p];
                        procid = p;
                    }
                }

                // Finished when processor with smallest node id is not found
                if (procid == NOTDEFINED)
                {
                    // All local and remote nodes are written to file
                    finished = true;
                }
                else // Processor with smallest node id is found
                {
                    // Check if smallest node id comes from root processor
                    if (procid == 0)
                    {
                        // Write local node states to file
                        // Proceed till all local nodes are written to file or
                        // next node id differs more than one with current id
                        ready = false;
                        while (count < nr_levelnodes[layer][level] && !ready)
                        {
                            // Set pointer to local node
                            Node *node = (*levelnodes)[layer][level][count];

                            // Write state of local node to file
                            node->writeState(file);

                            // Write processor id of local node to file
                            *file << node->getProcId();
                            *file << "\n";

                            // Compare node id of next node to current node id
                            NodeId curr_id = (int) node->getId();

                            // Count number of local nodes written to file
                            count++;

                            // Check if current batch ready
                            if (count < nr_levelnodes[layer][level])
                            {
                                // Check if next node id differs more
                                // than one with current node id
                                node = (*levelnodes)[layer][level][count];
                                if (node->getId() != curr_id+1)
                                {
                                    // Next node id differs more
                                    // than one with current id
                                    ready = true;
                                }
                                else
                                {
                                    // Not all local nodes are written to file
                                    received_nodeid[0] = (int) node->getId();
                                }
                            }
                            else // count >= nr_levelnodes[layer][level]
                            {
                                // All local nodes are written to file
                                received_nodeid[0] = NOTDEFINED;
                            }
                        }
                    }
                    else  // Smallest node id comes from remote processor
                    {
                        // Receive string from remote processor 
                        // and write to file
                        *file << comm->receiveString(procid);

                        // Receive smallest node id from remote processor
                        received_nodeid[procid] = comm->receiveInt(procid);
                    }
                }
            }  // while (!finished)
        }
        else  // Network processor
        {
            // Send smallest node id to root processor
            if (nr_levelnodes[layer][level] > 0)
            {
                // Smallest node id is id of first local node
                comm->sendIntToRoot(((*levelnodes)[layer][level][0])->getId());
                finished = false;
            }
            else
            {
                // No local nodes
                comm->sendIntToRoot(NOTDEFINED);
                finished = true;
            }

            // Count number of local nodes for which state is written to file
            count = 0;

            // Send node states of all local nodes to root processor
            while (!finished)
            {
                // Write local node states to string stream
                ostringstream *ost = new ostringstream();

                // Set precision for string stream
                ost->precision(PRECISION);

                // Write local node states to string stream
                // Proceed till all local nodes are written to string stream or
                // next node id differs more than one with current node id
                ready = false;
                while (count < nr_levelnodes[layer][level] && !ready)
                {
                    // Set pointer to node
                    Node *node = (*levelnodes)[layer][level][count];

                    // Write state of node to string stream
                    node->writeState(ost);

                    // Write processor id to string stream
                    *ost << node->getProcId() << "\n";

                    // Compare node id of next node to current node id
                    NodeId curr_id = (int) node->getId();

                    // Count number of local nodes written to string stream
                    count++;

                    // Check if next node id differs more than one with 
                    // current node id
                    if (count < nr_levelnodes[layer][level])
                    {
                        node = (*levelnodes)[layer][level][count];
                        if (node->getId() != curr_id)
                        {
                            // Next node id differs more than one
                            // with current id
                            ready = true;
                        }
                    }
                } // while (count < nr_levelnodes[layer][level] && !ready)

                // Send string stream as string to root processor
                comm->sendStringToRoot(ost->str());

                // Destroy stream string
                delete ost;
                    
                // Check if all local nodes are written to file
                if (count == nr_levelnodes[layer][level])
                {
                    // All local nodes are written to file
                    comm->sendIntToRoot(NOTDEFINED);
                    finished = true;
                }
                else
                {
                    // Not all local nodes are written to file
                    Node *node = (*levelnodes)[layer][level][count];
                    int next_id = (int) node->getId();
                    comm->sendIntToRoot(next_id);
                }
            } // while (!finished)
        }
    }
        
    // Close simulation status file (root processor)
    if (file != NULL)
    {
        // End of file
        *file << "% End of simulation status file: " << filename << "\n";

        // Close simulation status file
        file->close();
    }
}


// Method to write activation times for entire tissue to file
void Tissue::writeActive (Communicator *comm, string filename) 
{
    // Declarations
    bool      finished, ready;     // Boolean help variables
    int       count;               // Count number of local nodes written to file
    time_t    timestamp;           // Date and time
    char      datetime[MAXNAMLEN]; // String to store date and time
    ofstream *file;                // File pointer to activation times file

    // Initialize file pointer
    file = NULL;

    // Root processor opens activation times file and writes header
    if (comm == NULL || comm->isRoot())
    {
        // Write message to screen
        cout << "Write activation times to file " << filename << "\n";

        // Open activation times file to write
        file = new ofstream (filename.c_str());
        if (!*file) 
        {
            cerr << "ERROR: Cannot open file " << filename << "\n";
            throw Error (ERR_OPENERR);
        }

        // Set precision for activation times file
        file->precision(PRECISION);

        // Determine date and time
        datetime[0] = '\0';
        if (time(&timestamp) != -1)
        {
            char *timeString = std::ctime(&timestamp);
            if (timeString != NULL)
            {
                std::snprintf(datetime, MAXNAMLEN, "%s", timeString);
            }
        }

        // Write file header
        *file << "% Activation times file: " << filename << "\n";
        *file << "% Created by CardioSimulator\n";
        *file << "% " << datetime << "%\n";

        // Write tissue dimensions to file
        *file << "% Tissue parameters:\n";
        *file << "% Length   : " << length << "\n";
        *file << "% Width    : " << width << "\n";
        *file << "% Height   : " << height << "\n";
        *file << "%\n";

        // Write number of nodes and edges to file (level 0)
        *file << "% Number of nodes         : " << total_nr_nodes << "\n";
        *file << "% Nr longitudinal edges   : ";
        *file << total_nr_long_edges[0] << "\n";
        *file << "% Nr transverse edges     : ";
        *file << total_nr_trans_edges[0] << "\n";
        *file << "% Nr transmural edges     : ";
        *file << total_nr_transmur_edges[0] << "\n";
        *file << "%\n";

        // Write general simulation status to file
        *file << "% Current simulation time :\n";
        *file << "% simtime : " << simtime <<"\n";
        *file << "%\n";

        // Write general data to file
        *file << "% This file contains the following data for each node:\n";
        *file << "%     1. Time of last state update\n";
        *file << "%     2. Node identification number\n";
        *file << "%     3. Activation time\n";
        *file << "%     4. Refractory period (microseconds)\n";
        *file << "%     5. Maximum difference in membrane potential ";
        *file << "(mV/microsec)\n";
        *file << "%     6. Membrane potential when maximum difference ";
        *file << "occurred\n";
        *file << "%     7. Remodeling factor between -1 and 1\n";
		*file << "%     8. Cell type between -1 and 1\n";
        *file << "%     9. X-position (cm) at time of activation\n";
		*file << "%    10. Total stroke work density (kW/m3)\n";
		*file << "%    11. External stroke work density (kW/m3)\n";
        *file << "%\n";
    }

    // Write activation data of each node to file
    if (comm == NULL)
    {
        // No communication with other processors
        vector<Node*>::iterator n = nodes->begin();
        for (int i = 0; i < nr_nodes; i++) 
        {
            // Write activation data of node to file
            (*n)->writeActive(file);

            // Next node
            n++;
        }
    }
    else  // Communication with other processors
    {
        // Distinguish between root and network processor
        if (comm->isRoot())
        {
            // Create vector to store node id's received from each processor
            vector<int> received_nodeid(comm->getNrProcs());

            // Initialize first entry in array with own first node id
            vector<Node*>::iterator n = nodes->begin();
            if (nr_nodes > 0)
            {
                // Smallest node id is id of first local node
                received_nodeid[0] = (int) (*n)->getId();
            }
            else
            {
                // No local nodes
                received_nodeid[0] = NOTDEFINED;
            }
           
            // Receive integer containing node id from each processor
            for (int p = 1; p < comm->getNrProcs(); p++)
            {
                received_nodeid[p] = comm->receiveInt(p);
            }

            // Count number of local nodes for which state is written to file
            count = 0;

            // Collect node states and write to file
            finished = false;
            while (!finished)
            {
                // Find processor with smallest node id
                int smallest_nodeid = NOTDEFINED;
                int procid = NOTDEFINED;
                for (int p = 0; p < comm->getNrProcs(); p++)
                {
                    // Update smallest node id and processor id
                    if (received_nodeid[p] != NOTDEFINED &&
                        (procid == NOTDEFINED || 
                         received_nodeid[p] < smallest_nodeid))
                    {
                        // Replace smallest node id and processor id
                        smallest_nodeid = received_nodeid[p];
                        procid = p;
                    }
                }

                // Finished when processor with smallest node id is not found
                if (procid == NOTDEFINED)
                {
                    // All local and remote nodes are written to file
                    finished = true;
                }
                else // Processor with smallest node id is found
                {
                    // Check if smallest node id comes from root processor
                    if (procid == 0)
                    {
                        // Write local node states to file
                        // Proceed till all local nodes are written to file or
                        // next node id differs more than one with current id
                        ready = false;
                        while (count < nr_nodes && !ready)
                        {
                            // Write activation data of local node to file
                            (*n)->writeActive(file);

                            // Count number of local nodes written to file
                            count++;

                            // Compare node id of next node to current node id
                            NodeId curr_id = (int) (*n)->getId();

                            // Next node
                            n++;

                            // Check if next node id differs more than one
                            // with current node id
                            if (count < nr_nodes && (*n)->getId() != curr_id+1)
                            {
                                // Next node id differs more than one 
                                // with current id
                                ready = true;
                            }
                        }

                        // Check if all local nodes are written to file
                        if (count == nr_nodes)
                        {
                            // All local nodes are written to file
                            received_nodeid[0] = NOTDEFINED;
                        }
                        else
                        {
                            // Not all local nodes are written to file
                            received_nodeid[0] = (int) (*n)->getId();
                        }
                    }
                    else  // Smallest node id comes from remote processor
                    {
                        // Receive string from remote processor 
                        // and write to file
                        *file << comm->receiveString(procid);

                        // Receive smallest node id from remote processor
                        received_nodeid[procid] = comm->receiveInt(procid);
                    }
                }
            }  // while (!finished)
        }
        else  // Network processor
        {
            // Send smallest node id to root processor
            vector<Node*>::iterator n = nodes->begin();
            if (nr_nodes > 0)
            {
                // Smallest node id is id of first local node
                comm->sendIntToRoot((int) (*n)->getId());
                finished = false;
            }
            else
            {
                // No local nodes
                comm->sendIntToRoot(NOTDEFINED);
                finished = true;
            }

            // Count number of local nodes for which state is written to file
            count = 0;

            // Send node states of all local nodes to root processor
            while (!finished)
            {
                // Write local node states to string stream
                ostringstream *ost = new ostringstream();

                // Set precision for string stream
                ost->precision(PRECISION);

                // Write local node states to string stream
                // Proceed till all local nodes are written to string stream or
                // next node id differs more than one with current node id
                ready = false;
                while (count < nr_nodes && !ready)
                {
                    // Write activation data of node to string stream
                    (*n)->writeActive(ost);

                    // Count number of local nodes written to string stream
                    count++;

                    // Compare node id of next node to current node id
                    NodeId curr_id = (int) (*n)->getId();

                    // Next node
                    n++;

                    // Check if next node id differs more than one with 
                    // current node id
                    if (count < nr_nodes && (*n)->getId() != curr_id+1)
                    {
                         // Next node id differs more than one with current id
                         ready = true;
                    }
                }

                // Send string stream as string to root processor
                comm->sendStringToRoot(ost->str());

                // Destroy stream string
                delete ost;
                    
                // Check if all local nodes are written to file
                if (count == nr_nodes)
                {
                    // All local nodes are written to file
                    comm->sendIntToRoot(NOTDEFINED);
                    finished = true;
                }
                else
                {
                    // Not all local nodes are written to file
                    comm->sendIntToRoot((int) (*n)->getId());
                }
            } // while (!finished)
        }
    }
        
    // Close activation times file (root processor)
    if (file != NULL)
    {
        // End of file
        *file << "% End of activiation times file: " << filename << "\n";

        // Close activation times file
        file->close();
    }
}


// Method to write entire simulation state to log file
void Tissue::writeLogFile(Communicator *comm, string filename) 
{
    // Declarations
    bool      finished, ready;     // Boolean help variables
    int       count;               // Count number of local nodes written to file
    time_t    timestamp;           // Date and time
    char      datetime[MAXNAMLEN]; // String to store date and time
    ofstream *file;                // File pointer to activation times file

    // Initialize file pointer
    file = NULL;

    // Root processor opens log file and writes header
    if (comm == NULL || comm->isRoot())
    {
        // Write message to screen
        cout << "Write log file " << filename << "\n";

        // Open log file to write
        file = new ofstream (filename.c_str());
        if (!*file) 
        {
           cerr << "ERROR: Cannot open file " << filename << "\n";
           throw Error (ERR_OPENERR);
        }

        // Set precision for log file
        file->precision(LOGPRECISION);

        // Determine date and time
        datetime[0] = '\0';
        if (time(&timestamp) != -1)
        {
            char *timeString = std::ctime(&timestamp);
            if (timeString != NULL)
            {
                std::snprintf(datetime, MAXNAMLEN, "%s", timeString);
            }
        }

        // Write file header
        *file << "% Log file: " << filename << "\n";
        *file << "% Created by CardioSimulator\n";
        *file << "% " << datetime << "%\n";

        // Write general tissue parameters to file
        *file << "% Tissue parameters:\n";

        // Write tissue dimensions to file
        *file << "length   : " << length << "\n";
        *file << "width    : " << width << "\n";
        *file << "height   : " << height << "\n";

        // Write number of nodes and edges to file (level 0)
        *file << "total_nr_nodes    : " << total_nr_nodes << "\n";
        *file << "nr_long_edges     : " << total_nr_long_edges[0] << "\n";
        *file << "nr_trans_edges    : " << total_nr_trans_edges[0] << "\n";
        *file << "nr_transmur_edges : " << total_nr_transmur_edges[0] << "\n";
        *file << "\n";

        // Write general simulation status to file
        *file << "% Current simulation time:\n";
        *file << "simtime : " << simtime <<"\n";
        *file << "\n";
        *file << "% Log data for each node:\n";
    }

    // Write log data of each node to file
    if (comm == NULL)
    {
        // No communication with other processors
        vector<Node*>::iterator n = nodes->begin();
        for (int i = 0; i < nr_nodes; i++) 
        {
            // Write log data of node to file
            (*n)->writeLogFile(file);

            // Next node
            n++;
        }
    }
    else  // Communication with other processors
    {
        // Distinguish between root and network processor
        if (comm->isRoot())
        {
            // Create vector to store node id's received from each processor
            vector<int> received_nodeid(comm->getNrProcs());

            // Initialize first entry in array with own first node id
            vector<Node*>::iterator n = nodes->begin();
            if (nr_nodes > 0)
            {
                // Smallest node id is id of first local node
                received_nodeid[0] = (int) (*n)->getId();
            }
            else
            {
                // No local nodes
                received_nodeid[0] = NOTDEFINED;
            }
           
            // Receive integer containing node id from each processor
            for (int p = 1; p < comm->getNrProcs(); p++)
            {
                received_nodeid[p] = comm->receiveInt(p);
            }

            // Count number of local nodes for which state is written to file
            count = 0;

            // Collect node states and write to file
            finished = false;
            while (!finished)
            {
                // Find processor with smallest node id
                int smallest_nodeid = NOTDEFINED;
                int procid = NOTDEFINED;
                for (int p = 0; p < comm->getNrProcs(); p++)
                {
                    // Update smallest node id and processor id
                    if (received_nodeid[p] != NOTDEFINED &&
                        (procid == NOTDEFINED || 
                         received_nodeid[p] < smallest_nodeid))
                    {
                        // Replace smallest node id and processor id
                        smallest_nodeid = received_nodeid[p];
                        procid = p;
                    }
                }

                // Finished when processor with smallest node id is not found
                if (procid == NOTDEFINED)
                {
                    // All local and remote nodes are written to file
                    finished = true;
                }
                else // Processor with smallest node id is found
                {
                    // Check if smallest node id comes from root processor
                    if (procid == 0)
                    {
                        // Write local node states to file
                        // Proceed till all local nodes are written to file or
                        // next node id differs more than one with current id
                        ready = false;
                        while (count < nr_nodes && !ready)
                        {
                            // Write log data of local node to file
                            (*n)->writeLogFile(file);

                            // Count number of local nodes written to file
                            count++;

                            // Compare node id of next node to current node id
                            NodeId curr_id = (int) (*n)->getId();

                            // Next node
                            n++;

                            // Check if next node id differs more than one
                            // with current node id
                            if (count < nr_nodes && (*n)->getId() != curr_id+1)
                            {
                                // Next node id differs more than one with 
                                // current node id
                                ready = true;
                            }
                        }

                        // Check if all local nodes are written to file
                        if (count == nr_nodes)
                        {
                            // All local nodes are written to file
                            received_nodeid[0] = NOTDEFINED;
                        }
                        else
                        {
                            // Not all local nodes are written to file
                            received_nodeid[0] = (int) (*n)->getId();
                        }
                    }
                    else  // Smallest node id comes from remote processor
                    {
                        // Receive string from remote processor
                        // and write to file
                        *file << comm->receiveString(procid);

                        // Receive smallest node id from remote processor
                        received_nodeid[procid] = comm->receiveInt(procid);
                    }
                }
            }  // while (!finished)
        }
        else  // Network processor
        {
            // Send smallest node id to root processor
            vector<Node*>::iterator n = nodes->begin();
            if (nr_nodes > 0)
            {
                // Smallest node id is id of first local node
                comm->sendIntToRoot((int) (*n)->getId());
                finished = false;
            }
            else
            {
                // No local nodes
                comm->sendIntToRoot(NOTDEFINED);
                finished = true;
            }

            // Count number of local nodes for which state is written to file
            count = 0;

            // Send node states of all local nodes to root processor
            while (!finished)
            {
                // Write local node states to string stream
                ostringstream *ost = new ostringstream();

                // Set precision for string stream
                ost->precision(LOGPRECISION);

                // Write local node states to string stream
                // Proceed till all local nodes are written to string stream or
                // next node id differs more than one with current node id
                ready = false;
                while (count < nr_nodes && !ready)
                {
                    // Write log data of node to string stream
                    (*n)->writeLogFile(ost);

                    // Count number of local nodes written to string stream
                    count++;

                    // Compare node id of next node to current node id
                    NodeId curr_id = (int) (*n)->getId();

                    // Next node
                    n++;

                    // Check if next node id differs more than one with 
                    // current node id
                    if (count < nr_nodes && (*n)->getId() != curr_id+1)
                    {
                         // Next node id differs more than one with current id
                         ready = true;
                    }
                }

                // Send string stream as string to root processor
                comm->sendStringToRoot(ost->str());

                // Destroy stream string
                delete ost;
                    
                // Check if all local nodes are written to file
                if (count == nr_nodes)
                {
                    // All local nodes are written to file
                    comm->sendIntToRoot(NOTDEFINED);
                    finished = true;
                }
                else
                {
                    // Not all local nodes are written to file
                    comm->sendIntToRoot((int) (*n)->getId());
                }
            } // while (!finished)
        }
    }

    // Close log file (root processor)
    if (file != NULL)
    {
        // End of file
        *file << "% End of log file: " << filename << "\n";

        // Close log file
        file->close();
    }
}


// Method to read remodeling parameters from simulation state file
void Tissue::readRemodeling(string filename, int layer, int level)
{
    // Declarations
    Scanner *scanner;   // Scanner
    Node    *node;      // Node

    // Open simulation state file and initialize scanner
    scanner = new Scanner();
    CALL (scanner->openFile(filename),ERR_OPENERR);

    // Skip simulation state file header (19 lines)
    string text;
    double minval, maxval;
    for (int i = 0; i < 19; i++)
    {
        text   = scanner->expectString();
        minval = scanner->expectDouble();
        maxval = scanner->expectDouble();
    }

    // Read remodeling parameter of each node on layer and level from file
    for (int i = 0; i < total_nr_levelnodes[layer][level]; i++) 
    {
        node = (*all_levelnodes)[layer][level][i];
        node->readRemodeling(scanner);
    }

    // Close simulation state file
    CALL (scanner->closeFile(),ERR_FUNCERROR);

    // Destroy scanner
    delete scanner;
    scanner = NULL;
}


// Method to read simulation state from file
void Tissue::readState(string filename, int layer, int level)
{
    // Declarations
    Scanner *scanner;   // Scanner
    Node    *node;      // Node

    // Open simulation state file and initialize scanner
    scanner = new Scanner();
    CALL (scanner->openFile(filename),ERR_OPENERR);

    // Skip simulation state file header (19 lines)
    string text;
    double minval, maxval;
    for (int i = 0; i < 19; i++)
    {
        text   = scanner->expectString();
        minval = scanner->expectDouble();
        maxval = scanner->expectDouble();
    }

    // Read state of each node on layes and level from file 
    for (int i = 0; i < total_nr_levelnodes[layer][level]; i++) 
    {
        node = (*all_levelnodes)[layer][level][i];
        node->readState(scanner);
    }

    // Close simulation state file
    CALL (scanner->closeFile(),ERR_FUNCERROR);

    // Destroy scanner
    delete scanner;
    scanner = NULL;
}


// Method to read entire simulation state from log file
void Tissue::readLogFile(string filename) 
{
    // Declarations
    Scanner *scanner;           // Scanner
    int nr_nodes_file;          // Nr of nodes according to log file
    int nr_long_edges_file;     // Nr of longitudinal edges in log file
    int nr_trans_edges_file;    // Nr of transverse edges in log file
    int nr_transmur_edges_file; // Nr of transmural edges in log file

    // Open log file and initialize scanner
    scanner = new Scanner();
    CALL (scanner->openFile(filename),ERR_OPENERR);

    // Read simulation status file header
    nr_nodes_file = 0;
    nr_long_edges_file = 0;
    nr_trans_edges_file = 0;
    nr_transmur_edges_file = 0;
    if (scanner->expectString() == "length")
    {
        scanner->expectSym (T_COLON);
        length = scanner->expectDouble();
    }
    else
    {
        cerr << "ERROR: length expected at line ";
        cerr << scanner->getCurLine() << "\n";
    }
    if (scanner->expectString() == "width")
    {
        scanner->expectSym (T_COLON);
        width = scanner->expectDouble();
    }
    else
    {
        cerr << "ERROR: width expected at line ";
        cerr << scanner->getCurLine() << "\n";
    }
    if (scanner->expectString() == "height")
    {
        scanner->expectSym (T_COLON);
        height = scanner->expectDouble();
    }
    else
    {
        cerr << "ERROR: height expected at line ";
        cerr << scanner->getCurLine() << "\n";
    }
    if (scanner->expectString() == "total_nr_nodes")
    {
        scanner->expectSym (T_COLON);
        nr_nodes_file = scanner->expectInt();
    }
    else
    {
        cerr << "ERROR: total_nr_nodes expected at line ";
        cerr << scanner->getCurLine() << "\n";
    }
    if (scanner->expectString() == "nr_long_edges")
    {
        scanner->expectSym (T_COLON);
        nr_long_edges_file = scanner->expectInt();
    }
    else
    {
        cerr << "ERROR: nr_long_edges expected at line ";
        cerr << scanner->getCurLine() << "\n";
    }
    if (scanner->expectString() == "nr_trans_edges")
    {
        scanner->expectSym (T_COLON);
        nr_trans_edges_file = scanner->expectInt();
    }
    else
    {
        cerr << "ERROR: nr_trans_edges expected at line ";
        cerr << scanner->getCurLine() << "\n";
    }
    if (scanner->expectString() == "nr_transmur_edges")
    {
        scanner->expectSym (T_COLON);
        nr_transmur_edges_file = scanner->expectInt();
    }
    else
    {
        cerr << "ERROR: nr_transmur_edges expected at line ";
        cerr << scanner->getCurLine() << "\n";
    }
    if (scanner->expectString() == "simtime")
    {
        scanner->expectSym (T_COLON);
        simtime = (Time) scanner->expectInt();
    }
    else
    {
        cerr << "ERROR: simtime expected at line ";
        cerr << scanner->getCurLine() << "\n";
    }

    // Check number nodes and number of edges according to
    // log file with actual number of nodes in tissue
    if (nr_nodes_file != total_nr_nodes || 
        nr_long_edges_file != total_nr_long_edges[0] || 
        nr_trans_edges_file != total_nr_trans_edges[0] ||
        nr_transmur_edges_file != total_nr_transmur_edges[0])
    {
        // Destroy scanner
        delete scanner;

        // Print error message
        cerr << "ERROR: Wrong log file!\n";
        throw Error (ERR_READERR);
    }

    // Read state of each node from file 
    vector<Node*>::iterator n = all_nodes->begin();
    for (int i = 0; i < total_nr_nodes; i++) 
    {
        (*n)->readLogFile(scanner);
        n++;
    }

    // Close log file
    CALL (scanner->closeFile(),ERR_FUNCERROR);

    // Destroy scanner
    delete scanner;
    scanner = NULL;
}


// Method to print tissue parameters and simulation status on screen
void Tissue::print() 
{
    // Print tissue dimensions on screen
    cout << "Tissue length         : " << length << "\n";
    cout << "Tissue width          : " << width << "\n";
    cout << "Tissue height         : " << height << "\n";

    // Print number of nodes, edges and levels on screen
    cout << "Total number of nodes : " << total_nr_nodes << "\n";
    cout << "Number of local nodes : " << nr_nodes << "\n";
    cout << "Number of long edges  : " << total_nr_long_edges[0] << "\n";
    cout << "Number of trans edges : " << total_nr_trans_edges[0] << "\n";
    cout << "Number of trmur edges : " << total_nr_transmur_edges[0] << "\n";
    cout << "Number of levels      : " << nr_levels << "\n";

    // Print simulation time steps on screen
    cout << "Small time step       : " << small_timestep << "\n";
    cout << "Medium time step      : " << medium_timestep << "\n";
    cout << "Large time step       : " << large_timestep << "\n";

    // Print simulation time steps for membrane behaviour on screen
    cout << "Small membrane step   : " << small_mem_timestep << "\n";
    cout << "Medium membrane step  : " << medium_mem_timestep << "\n";
    cout << "Large membrane step   : " << large_mem_timestep << "\n";

    // Print number of extra iterations to update potentials
    cout << "Maximum nr.iterations : " << maxnriter << "\n";
    cout << "Medium nr.iterations  : " << mednriter << "\n";
    cout << "Minimum nr.iterations : " << minnriter << "\n";

    // Print simulation time on screen
    cout << "Current simulation time : " << simtime << "\n";
}


// Method to write tissue parameters to file
void Tissue::write(string filename) 
{
    // Declarations
    time_t  timestamp;             // Date and time
    char    datetime[MAXNAMLEN];   // String to store date and time


    // DEBUG Print warning message
    cout << "WARNING: method Tissue::write() not maintained!\n";

    // Write message to screen
    cout << "Write tissue parameters to file " << filename << "\n";

    // Open tissue parameters file to write
    std::ofstream file (filename.c_str());
    if (!file) 
    {
       cerr << "ERROR: Cannot open file " << filename << "\n";
       throw Error (ERR_OPENERR);
    }

    // Determine date and time
    datetime[0] = '\0';
    if (time(&timestamp) != -1)
    {
        char *timeString = std::ctime(&timestamp);
        if (timeString != NULL)
        {
            std::snprintf(datetime, MAXNAMLEN, "%s", timeString);
        }
    }

    // Write file header
    file << "% Tissue parameters file: " << filename << "\n";
    file << "% Created by CardioSimulator\n";
    file << "% " << datetime << "\n";

    // Write general tissue parameters to file
    file << "% Tissue parameters:\n";

    // Write tissue dimensions to file
    file << " length   : " << length << "\n";
    file << " width    : " << width << "\n";
    file << " height   : " << height << "\n";

    // Write number of nodes and edges to file
    file << " total_nr_nodes : " << total_nr_nodes << "\n";
    file << " nr_long_edges  : " << total_nr_long_edges[0] << "\n";
    file << " nr_trans_edges : " << total_nr_trans_edges[0] << "\n";
    file << " nr_trmur_edges : " << total_nr_transmur_edges[0] << "\n";
    file << "\n";

    // End of file
    file << "% End of tissue parameters file: " << filename << "\n";

    // Close tissue parameters file
    file.close();
}


// Method to read tissue parameters from file
void Tissue::read(string filename) 
{
    // Declarations
    Scanner *scanner;       // Scanner
    int      CurSym;        // Internal reference to Current Symbol

    // DEBUG Print warning message
    cout << "WARNING: method Tissue::read() not maintained!\n";

    // Write message to screen
    cout << "Read tissue parameters from file " << filename << "\n";

    // Open tissue parameters file and initialize scanner
    scanner = new Scanner();
    CALL (scanner->openFile(filename),ERR_OPENERR);

    // Parse tissue parameters file
    CurSym = scanner->getNextSym();
    while (CurSym != T_EOF) 
    {
        if (scanner->getCurToken() == "length")
        {
            scanner->expectSym (T_COLON);
            length = scanner->expectInt();
        }
        else if (scanner->getCurToken() == "width")
        {
            scanner->expectSym (T_COLON);
            width = scanner->expectInt();
        }
        else if (scanner->getCurToken() == "height")
        {
            scanner->expectSym (T_COLON);
            height = scanner->expectInt();
        }
        else if (scanner->getCurToken() == "total_nr_nodes")
        {
            scanner->expectSym (T_COLON);
            total_nr_nodes = scanner->expectInt();
        }
        else if (scanner->getCurToken() == "nr_long_edges")
        {
            scanner->expectSym (T_COLON);
            total_nr_long_edges[0] = scanner->expectInt();
        }
        else if (scanner->getCurToken() == "nr_trans_edges")
        {
            scanner->expectSym (T_COLON);
            total_nr_trans_edges[0] = scanner->expectInt();
        }
        else if (scanner->getCurToken() == "nr_trmur_edges")
        {
            scanner->expectSym (T_COLON);
            total_nr_transmur_edges[0] = scanner->expectInt();
        }
        else if (scanner->getCurToken() == "simtime")
        {
            scanner->expectSym (T_COLON);
            simtime = scanner->expectInt();
        }
        else 
        {
            cerr << "length, width, height, total_nr_nodes, nr_long_edges, ";
            cerr << "nr_trans_edges or nr_trmur_edges expected at line ";
            cerr << scanner->getCurLine() << "\n";
        }
        CurSym = scanner->getNextSym();
    } // while

    // Close tissue parameters file
    CALL (scanner->closeFile(),ERR_FUNCERROR);

    // Destroy scanner
    delete scanner;
}
