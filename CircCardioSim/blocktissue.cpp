#include <vector>
#include <list>
#include <cmath>
#include "settings.h"
#include "error.h"
#include "edge.h"
#include "bricknode.h"
#include "compoundnode.h"
#include "membrane.h"
#include "specification.h"
#include "configuration.h"
#include "display.h"
#include "membranehumanatriumacc.h"
#include "communicator.h"
#include "blocktissue.h"


/*---------------------------------------------------------------+
| Class: BlockTissue                                             |
| Class to store tissue parameters for block tissue.             |
| At each level all nodes have equal length, width and height.   |
| Node length and width are converted to integers.               |
| Inherits from tissue.                                          |
|                                                                |
| Nico Kuijpers, July 30, 2002                                   |
| Eindhoven University of Technology                             |
|                                                                |
| Method configureSpiral() implemented.                          |
| Nico Kuijpers, November 19, 2002                               |
+---------------------------------------------------------------*/

// Constructor
BlockTissue::BlockTissue() 
{
    // Default initialization
    initialize();
}


// Destructor
BlockTissue::~BlockTissue() 
{
    // Default destructor Tissue class
}


// Method to create block tissue
void BlockTissue::create (Specification *spec, Control *control,
                          Communicator *comm) 
{
    // Variable declarations
    int           level, stepsize;
    int           nr_layers, nr_rows, nr_cols;
    int           i, j, k, ci, cj, ck;
    int           node_index, parent_index;
    int           step_length, step_width, step_height;
    double        spec_length, spec_width, spec_height;
    double        node_length, node_width, node_height;
    double        compound_length, compound_width, compound_height;
    double        node_posx, node_posy, node_posz;
    double        node_mempot, node_intpot, node_extpot;
    double        membrane_surface;
    double        edge_long_int_conduct, edge_trans_int_conduct;
    double        edge_long_ext_conduct, edge_trans_ext_conduct;
    Time          refrac_period;
    char          userinput;
    bool          brickwallpattern, cylinderpattern;
    BrickNode    *brick_node;
    CompoundNode *compound_node;
    Node         *node, *adj_node, *parent_node;
    Edge         *edge;
    Membrane     *membrane;

    // Temporary storage to store pointers to nodes
    vector<Node*> *current = NULL;
    vector<Node*> *former  = NULL;

    // Initialize parameters and allocate memory
    CALL(Tissue::create(spec,control,comm),ERR_FUNCERROR);

    // Parallel implementation not supported
    if (comm != NULL)
    {
        // Print warning message
        cout << "WARNING: Parallel block tissue not supported!\n";
        cerr << "WARNING: Parallel block tissue not supported!\n";
    }

    // Define number of levels and step size through user interaction
    // DEBUG: Should be specified by specification
    cout << "Number of levels for hierarchical simulation graph : ";
    cout << getNrLevels() << "\n";;
    cout << "USER INPUT: step size for hierarchical simulation graph        : ";
    cin >> stepsize;
    cout << "USER INPUT: create brickwall pattern on lowest level (y/n)     : ";
    cin >> userinput;
    brickwallpattern = (userinput == 'y' || userinput == 'Y');
    cout << "USER INPUT: create cylinder pattern (y/n)                      : ";
    cin >> userinput;
    cylinderpattern = (userinput == 'y' || userinput == 'Y');

    // Set tissue type
    CALL(spec->setTissueType(0),ERR_FUNCERROR);

    // Initialize specified tissue size
    spec_length = spec->getTissueLength();
    spec_width  = spec->getTissueWidth();
    spec_height = spec->getTissueHeight();

    // Determine dimensions of node on lowest level
    CALL(spec->newCompoundNode(1,1,1),ERR_FUNCERROR);
    node_length = spec->getNodeLength();
    node_width = spec->getNodeWidth();
    node_height = spec->getNodeHeight();

    // Compute dimensions of compound nodes on highest level
    compound_length = node_length * pow((double) stepsize,getNrLevels() - 1);
    compound_width  = node_width * pow((double) stepsize,getNrLevels() - 1);
    compound_height = node_height;  // Cannot handle more than one layer

    // Update specified tissue dimensions
    spec_length = floor(spec_length/compound_length) * compound_length;
    spec_width  = floor(spec_width/compound_length)  * compound_width;
    spec_height = compound_height; // Cannot handle more than one layer

    // Set updated tissue dimensions
    setDimensions (spec_length, spec_width, spec_height);

    // Set membrane capacitance
    CALL(setMembraneCapacitance(spec->getMembraneCapacitance()),ERR_FUNCERROR);

    // Create hierarchical simulation graph
    for (level = 0; level < getNrLevels(); level++)
    {
        // Set dimensions, capacitances and resistances
        step_length = (int) pow((double) stepsize,(getNrLevels() - level - 1));
        step_width  = (int) pow((double) stepsize,(getNrLevels() - level - 1));
        step_height = 1;
        CALL(spec->newCompoundNode(step_length,step_width,step_height),
             ERR_FUNCERROR);

        // Determine dimensions for nodes on current level
        node_length = spec->getNodeLength();
        node_width  = spec->getNodeWidth();
        node_height = spec->getNodeHeight();

        // Specify initial potentials for nodes
        node_mempot = spec->getMemPotRest();
        node_intpot = spec->getIntPotRest();
        node_extpot = spec->getExtPotRest();

        // Specify membrane surface
        membrane_surface = spec->getMembraneSurface();

        // Specify refractory period
        refrac_period = spec->getRefracPeriod();

        // Specify internal and external conductivities for edges
        edge_long_int_conduct = 
            spec->getLongIntConduct(node_width*node_height,node_length);
        edge_trans_int_conduct = 
            spec->getTransIntConduct(node_length*node_height,node_width);
        edge_long_ext_conduct = 
            spec->getLongExtConduct(node_width*node_height,node_length);
        edge_trans_ext_conduct = 
            spec->getTransExtConduct(node_length*node_height,node_width);

        // Specify maximum time step for current level
        CALL(setDeltaTmax(level,spec->getDeltaTmax()),ERR_FUNCERROR);

        // DEBUG: print maximum time step
        cout << "Maximum time step for level " << level;
        cout << " is " << getDeltaTmax(level) << " milliseconds\n";

        // Determine number of layers, rows and columns
        nr_layers = (int) floor(spec_height / node_height);
        nr_rows   = (int) floor(spec_width / node_width);
        nr_cols   = (int) floor(spec_length / node_length);

        // DEBUG: cannot handle more than one layer
        if (nr_layers > 1)
        {
            cerr << "WARNING: too many layers for block tissue!\n";
        }

        // Initialize pointer to adjacent node
        adj_node = NULL;

        // Delete storage of pointers to nodes to former level
        if (former != NULL) delete former;

        // Set pointer to storage of pointers to nodes on former level
        former = current;

        // Allocate memory for storage of pointers on current level
        current = new vector<Node *>(nr_layers * nr_rows * nr_cols);
        if (current == NULL) throw Error(ERR_CANNOTALLOCATE);

        // Create block tissue for current level
        for (i = 0; i < nr_layers; i++)
        {
            for (j = 0; j < nr_rows; j++)
            {
                for (k = 0; k < nr_cols; k++)
                {
                    // Determine position for new node
                    node_posx   = (k + 0.5) * node_length;
                    node_posy   = (j + 0.5) * node_width;
                    node_posz   = (i + 0.5) * node_height;

                    // Create membrane behaviour depending on x-position
                    membrane = spec->createMembraneBehaviour(node_posx);

                    // Set look-up table manager for membrane (if exists)
                    if (getLookupTableManager() != NULL)
                    {
                        // Set look-up table manager for membrane
                        membrane->setLookupTableManager(getLookupTableManager());
                    }

                    // Set refractory period for new node
                    membrane->setRefracPeriod(refrac_period);

                    // Create new node
                    if (level < getNrLevels() - 1)
                    {
                        // Create new compound node
                        compound_node = new CompoundNode();

			// Set level for compound node
			compound_node->setLevel(level);

                        // Set maximum simulation time step (milliseconds)
                        compound_node->setDeltaTmax(getDeltaTmax(level));

			// Set pointer to compound node
			node = compound_node;
                    }
                    else
                    {
                        // Create new brick node
                        brick_node = new BrickNode();

                        // Set level for brick node
                        brick_node->setLevel(level);

                        // Set maximum simulation time step (milliseconds)
                        brick_node->setDeltaTmax(getDeltaTmax(level));

			// Set pointer to brick node
			node = brick_node;
                    }

		    // Initialize new node
                    node->setMembrane (membrane);
                    node->setMembraneSurface (membrane_surface);
                    node->setPosition (node_posx, node_posy, node_posz);
                    node->setDimensions (node_length, node_width, node_height);
                    node->initPotentials (node_mempot,node_intpot,node_extpot);

                    // Add new node to tissue (layer 0)
                    CALL(addNode(node,true,0,level),ERR_FUNCERROR);

                    // Recover parent node
                    if (level > 0)
                    {
                        // Recover pointer to compound node from storage
                        ci = i/stepsize;
                        cj = j/stepsize;
                        ck = k/stepsize;
                        parent_index = 
                            ci * (nr_rows/stepsize) * (nr_cols/stepsize) + 
                            cj * (nr_cols/stepsize) + ck;
                        parent_node = (*former)[parent_index];

                        // Add node as child node to compound node
                        CALL(parent_node->addChildNode(node),ERR_FUNCERROR);

                        // Determine whether node is center child node
                        // DEBUG: Do not take layers into account
                        if (j == cj * stepsize + (stepsize-1)/2 &&
                            k == ck * stepsize + (stepsize-1)/2)
                        {
                            // Set pointer to center child node
                            CALL(parent_node->setCenterChildNode(node),
                                 ERR_FUNCERROR);
                        }
                    }

                    // Store pointer to node for later use
                    node_index = i*nr_rows*nr_cols + j*nr_cols + k;
                    (*current)[node_index] = node;

                    // Create edge in longitudinal direction
                    if (k > 0)
                    {
                        // Recover adjacent node in longitudinal direction
                        adj_node = (*current)[node_index-1];
                        if (adj_node != NULL)
                        {
                            // Create new edge in longitudinal direction
                            edge = new Edge();
                            edge->setLongitudinal();
                            edge->setIntConduct(edge_long_int_conduct);
                            edge->setExtConduct(edge_long_ext_conduct);

                            // Add adjacent edge and node
                            adj_node->addAdjacent(edge,node);
                            node->addAdjacent(edge,adj_node);

                            // Add new longitudinal edge to tissue
                            CALL(addLongitudinalEdge(edge,level),ERR_FUNCERROR);
                        }
                        else
                        {
                            // Cannot recover adjacent node
                            cerr << "WARNING: Cannot recover adjacent node ";
                            cerr << "in longitudinal direction!\n";
                        }
                    }

                    // Create edge in transverse direction
                    if (j > 0)
                    {
                        // Recover adjacent node in transverse direction
                        adj_node = (*current)[node_index - nr_cols];
                        if (adj_node != NULL)
                        {
                            // Create new edge in transverse direction
                            edge = new Edge();
                            edge->setTransverse();

                            // Internal conductivity for new edge
                            if (brickwallpattern)
                            {
                                // Internal conductivity depends on level
                                if (level < getNrLevels() - 1)
                                {
                                    // Not lowest level
                                    edge->setIntConduct(edge_trans_int_conduct);
                                }
                                else
                                {
                                    // Lowest level: determine internal
                                    // conductivity for brickwall
                                    if ((j % 2 == 1 && (k+1) % 4 == 0) ||
                                        (j % 2 == 0 && (k+3) % 4 == 0))
                                    {
                                        // Normal conductivity
                                        edge->setIntConduct
                                                  (edge_trans_int_conduct);
                                    }
                                    else
                                    {
                                        // Zero conductivity 
                                        edge->setIntConduct(0.0);
                                    }
                                }
                            }
                            else
                            {
                                // No brickwall pattern
                                edge->setIntConduct(edge_trans_int_conduct);
                            }

                            // External conductivity for new edge
                            edge->setExtConduct(edge_trans_ext_conduct);

                            // Add adjacent edge and node
                            adj_node->addAdjacent(edge,node);
                            node->addAdjacent(edge,adj_node);

                            // Add new transverse edge to tissue
                            CALL(addTransverseEdge(edge,level),ERR_FUNCERROR);
                        }
                        else
                        {
                            // Cannot recover adjacent node
                            cerr << "WARNING: Cannot recover adjacent node ";
                            cerr << "in transvere direction!\n";
                        }
                    }

                    // Create edge in transverse direction to create cylinder
                    if (j == nr_rows-1 && cylinderpattern)
                    {
                        // Recover adjacent node in transverse direction
                        adj_node = (*current)[i*nr_rows*nr_cols + k];
                        if (adj_node != NULL)
                        {
                            // Create new edge in transverse direction
                            edge = new Edge();
                            edge->setTransverse();

                            // Internal conductivity for new edge
                            if (brickwallpattern)
                            {
                                // Internal conductivity depends on level
                                if (level < getNrLevels() - 1)
                                {
                                    // Not lowest level
                                    edge->setIntConduct(edge_trans_int_conduct);
                                }
                                else
                                {
                                    // Lowest level: determine internal
                                    // conductivity for brickwall
                                    if ((j % 2 == 1 && (k+1) % 4 == 0) ||
                                        (j % 2 == 0 && (k+3) % 4 == 0))
                                    {
                                        // Normal conductivity
                                        edge->setIntConduct
                                                  (edge_trans_int_conduct);
                                    }
                                    else
                                    {
                                        // Zero conductivity 
                                        edge->setIntConduct(0.0);
                                    }
                                }
                            }
                            else
                            {
                                // No brickwall pattern
                                edge->setIntConduct(edge_trans_int_conduct);
                            }

                            // External conductivity for new edge
                            edge->setExtConduct(edge_trans_ext_conduct);

                            // Add adjacent edge and node
                            adj_node->addAdjacent(edge,node);
                            node->addAdjacent(edge,adj_node);

                            // Add new transverse edge to tissue
                            CALL(addTransverseEdge(edge,level),ERR_FUNCERROR);
                        }
                        else
                        {
                            // Cannot recover adjacent node
                            cerr << "WARNING: Cannot recover adjacent node ";
                            cerr << "in transverse direction ";
                            cerr << "to create cylinder!\n";
                        }
                    }

                } // for k
            } // for j
        } // for i
    } // for level

    // Destroy storage of pointers to nodes
    if (former != NULL) { delete former; former = NULL; }
    if (current != NULL) { delete current; current = NULL; }
}


// Override method to configure spiral
void BlockTissue::configureSpiral(Specification *spec)
{
    // Declarations
    Scheduler *sched;             // Temporary scheduler
    Membrane  *membrane;          // Temporary membrane behaviour
    Node      *node;              // Pointer to node
    BrickNode *bricknode;         // Pointer to brick node
    double     halflength;        // Half of tissue length
    double     halfwidth;         // Half of tissue width
    double     x, y;              // Position of node
    double     angle;             // Angle of node w.r.t x-axis
    double     distance;          // Euclidean distance of node from center
    double     Vmem, Vint, Vext;  // Potentials
    double     Imem;              // Membrane current in pA/pF (microseconds)
    double     Pi;                // Pi = 3.14 = acos(-1)
    Time       aptime;            // Action potential time for node
    Time       sim_time;          // Simulation time (microseconds)
    Time       offset_sim_time;   // Offset simulation time (microseconds)
    int        nr_nodes_set;      // Number of nodes for which state is set
    int        nr_accuratenodes;  // Number of accurate nodes

    // Declaration and initialization of two accurate membrane behaviours
    MembraneHumanAtriumAcc *accuratemembrane1 = NULL;
    MembraneHumanAtriumAcc *accuratemembrane2 = NULL;

    // Consistency check: check whether specification exists
    if (spec == NULL)
    {
        // Error: no tissue specification
        cerr << "ERROR: No tissue specification\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Consistency check: check whether look-up table manager exists
    if (getLookupTableManager() == NULL)
    {
        // Error: no look-up table manager
        cerr << "ERROR: No look-up table manager\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Consistency check: check whether tissue is created
    if (getNrNodes() == 0)
    {
        // Error: tissue not created
        cerr << "ERROR: Tissue not created\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Method implemented for one level only
    if (getNrLevels() != 1)
    {
        // Print warning
        cerr << "WARNING: Method configureSpiral() implemented for ";
        cerr << "one level only!\n";
    }

    // Create temporary scheduler to use as priority queue
    sched = new Scheduler();

    // Define Pi
    Pi = acos((double) -1);

    // Define half of tissue length and width
    halflength = getLength() / 2;
    halfwidth  = getWidth() / 2;

    /*-------------------------------------------------+
    | Determine initial aptime for each node and store |
    | pointers to nodes in priority queue according to |
    | the initial aptime.                              |
    | Note that the initial aptime varies between 0    |
    | and the current simulation time and is dependent |
    | on the angle w.r.t the x-axis and distance to    |
    | the center. The result is a spiral.              |
    +-------------------------------------------------*/
    bricknode = (BrickNode*) firstNode();
    while (bricknode != NULL)
    {
        // Determine node position
        x = bricknode->getXpos();
        y = bricknode->getYpos();

        // Determine angle w.r.t. x-axis
        angle = atan2(y-halfwidth,x-halflength);

        // Compute euclidean distance from center of tissue
        distance = sqrt((x-halflength)*(x-halflength) +
                        (y-halfwidth)*(y-halfwidth));

        // Determine ap time depending on angle and distance
        aptime = (Time) (SMALLTIMESTEP * 
           floor((angle/(2*Pi) + (halflength-distance)/(2*halflength)) * 
                 (getSimulationTime()/SMALLTIMESTEP)));

        // Ap time must be between zero and current simulation time
        aptime = (aptime + getSimulationTime()) % getSimulationTime();

        // Store pointer of node in priority queue
        node = (Node*) bricknode;
        sched->registerWakeupCall (node,aptime);

        // Next brick node in tissue
        bricknode = (BrickNode*) nextNode();
    }

    /*-------------------------------------------------------+
    |  Create two accurate membrane behaviours to initialize |
    |  look-up tables and to store intermediate state.       |
    +-------------------------------------------------------*/
    accuratemembrane1 = new MembraneHumanAtriumAcc();
    accuratemembrane2 = new MembraneHumanAtriumAcc();

    // Check accurate membrane behaviours
    if (accuratemembrane1 == NULL || accuratemembrane2 == NULL)
    {
        // Print error message
        cerr << "ERROR: Cannot create accurate membrane behaviours\n";
        throw Error (ERR_CANNOTALLOCATE);
    }

    // Set node type for accurate membrane behaviour
    CALL(accuratemembrane1->setType(ACCURATENODE),ERR_FUNCERROR);
    CALL(accuratemembrane2->setType(ACCURATENODE),ERR_FUNCERROR);

    // Set look-up table manager for accurate membrane behaviours
    CALL(accuratemembrane1->setLookupTableManager(getLookupTableManager()),
         ERR_FUNCERROR);
    CALL(accuratemembrane2->setLookupTableManager(getLookupTableManager()),
         ERR_FUNCERROR);

    /*---------------------------------------------------------+
    |  Set stimulation of first accurate membrane after 1 ms   |
    |  and set stimulation interval to current simulation time |
    +---------------------------------------------------------*/
    CALL(accuratemembrane1->setType(STIMNODEA),ERR_FUNCERROR);
    CALL(accuratemembrane1->setStimulation(LARGETIMESTEP,getSimulationTime()),
         ERR_FUNCERROR);

    // Initialize potentials
    Vmem = spec->getMemPotRest();   // Rest membrane potential
    Vint = spec->getIntPotRest();   // Rest internal potential
    Vext = spec->getExtPotRest();   // Rest external potential

    /*-------------------------------------------------------------+ 
    |  Simulate first accurate membrane behaviour during ten times |
    |  the current simulation time to initialize look-up tables.   |
    |  Save state in the second accurate membrane behaviour after  |
    |  current simulation time.                                    |
    +-------------------------------------------------------------*/
    sim_time = (Time) 0;
    while (sim_time < 10 * getSimulationTime())
    {
        // Update simulation state
        sim_time += SMALLTIMESTEP;
        Imem = accuratemembrane1->getMemCurrent(Vmem,sim_time);
        Vint -= 0.5 * SMALLTIMESTEP * Imem;
        Vext += 0.5 * SMALLTIMESTEP * Imem;

        // Update look-up table
        accuratemembrane1->updateLookupTable(Vmem,Vint-Vext);

        // Update membrane potential
        Vmem = Vint - Vext;

        // Save state in second accurate membrane behaviour
        if (sim_time == getSimulationTime() - SMALLTIMESTEP)
        {
            // Save state of accurate membrane
            accuratemembrane2->copyState(accuratemembrane1);
        }
    }

    // Create membrane behaviour (type depends on specification)
    membrane = NULL;
    membrane = spec->createMembraneBehaviour();

    // Check membrane behaviour
    if (membrane == NULL)
    {
        // Print error message
        cerr << "ERROR: Cannot create membrane behaviour\n";
        throw Error (ERR_CANNOTALLOCATE);
    }


    // Set look-up table manager
    CALL(membrane->setLookupTableManager(getLookupTableManager()),
         ERR_FUNCERROR);

    // Initialize potentials
    Vmem = INITMEMPOT;   // Rest membrane potential
    Vint = INITINTPOT;   // Rest internal potential
    Vext = INITEXTPOT;   // Rest external potential

    // Set stimulation type
    CALL(membrane->setType(STIMNODEA),ERR_FUNCERROR);

    // Set stimulation after 1 ms
    CALL(membrane->setStimulation(LARGETIMESTEP),ERR_FUNCERROR);

    // Count number of nodes for which state is set
    nr_nodes_set = 0;

    // Count number of accurate nodes
    nr_accuratenodes = 0;

    // Initialize simulation time
    sim_time = (Time) 0;

    /*-------------------------------------------------------+
    |  Simulate till membrane reaches threshold of -60 mV    |
    |  to ensure that the number of stimulations equals one. |
    +-------------------------------------------------------*/
    while (Vmem <= THRESHOLDVAL)
    {
        // Update simulation state
        sim_time += SMALLTIMESTEP;
        Imem = membrane->getMemCurrent(Vmem,sim_time);
        Vint -= 0.5 * SMALLTIMESTEP * Imem;
        Vext += 0.5 * SMALLTIMESTEP * Imem;
        Vmem = Vint - Vext;
    }

    // Store current simulation time as offset
    offset_sim_time = sim_time;
 
    // Simulate till state of all nodes in priority queue is set
    while (!sched->emptyWakeupCalls())
    {
        // Define state of all nodes with ap time equal to sim_time
        while (!sched->emptyWakeupCalls() && 
               sched->getWakeupTime() == sim_time - offset_sim_time)
        {
            // Get pointer to node
            node = sched->getWakeupNode();

            // Set potentials and update time for node
            node->setPotentialsTime(Vmem,Vint,Vext,Vext,
                      getSimulationTime() - SMALLTIMESTEP);

            // Last nodes will be accurate nodes
            // DEBUG: NO ACCURATE NODES
            // if (nr_nodes_set >= getNrNodes() - MAXNRACCURATENODES)
            if (nr_nodes_set >= getNrNodes())
            {
                // Set accurate type for node
                node->setType(ACCURATENODE);

                // Copy accurate membrane state from second
                // accurate membrane behaviour
                (node->getMembrane())->copyState(accuratemembrane2);

                // Reset stimulation type
                node->resetType(STIMNODEA);

                // Count number of accurate nodes
                nr_accuratenodes++;
            }
            else
            {
                // Copy current membrane state
                (node->getMembrane())->copyState(membrane);

                // Set last update time for membrane
                (node->getMembrane())->
                    setLastUpdateTime(getSimulationTime() - SMALLTIMESTEP);

                // Reset stimulation type
                node->resetType(STIMNODEA);
            }

            // Count number of nodes for which state is set
            nr_nodes_set++;

            // Next node in priority queue
            sched->nextWakeupCall();
        }

        // Update simulation state
        sim_time += SMALLTIMESTEP;
        Imem = membrane->getMemCurrent(Vmem,sim_time);
        Vint -= 0.5 * SMALLTIMESTEP * Imem;
        Vext += 0.5 * SMALLTIMESTEP * Imem;

        // Update membrane potential
        Vmem = Vint - Vext;
    }

    // Establish accuracy invariant
    resetAccuracy();

    // Destroy temporary scheduler
    delete sched;

    // Destroy membrane behaviours
    delete accuratemembrane1;
    delete accuratemembrane2;
    delete membrane;
}



// Override method to select node within tissue
Node *BlockTissue::selectNode (Display *display, int color)
{
    // Declarations
    Node *compound;  // Pointer to compound node
    Node *child;     // Pointer to child node
    int   child_id;  // Child node identification
    int   lev;       // Level in simulation graph

    // Select compound node in display
    compound = Tissue::selectNode (display,color);

    if (getNrLevels() == 1)
    {
        // One level in simulation graph
        return (compound);
    }
    else
    {
        // More than one level in simulation graph
        if (compound != NULL)
        {
            // Enter level of node to select
            do
            {
                cout << "Enter level (0 .. " << getNrLevels()-1 << "): ";
                cin >> lev;
            }
            while (lev < 0 || lev >= getNrLevels());
        
            // Enter child node on each level
            child = compound;
            for (int l=1; l <= lev; l++)
            {
                do 
                {
                    cout << "Enter child node at level " << l << " (0 .. ";
                    cout << child->getNrChildNodes() - 1 << "): ";
                    cin >> child_id;
                }
                while (child_id < 0 || child_id >= child->getNrChildNodes());

                // Recover child node at next level
                child_id = l * OFFSET_CHILDNODE_ID +
                    (child->getId() % OFFSET_CHILDNODE_ID) * MAXNRCHILDNODES +
                    child_id;
                child = getNode(child_id,0,0);

                if (child != NULL)
                {
                    // Draw configuration type of compound node
                    CALL (compound->drawConfig(display),ERR_FUNCERROR);

                    // Color selected child node
                    CALL (child->drawNode(display,color),ERR_FUNCERROR);
                }
                else
                {
                    // Child node not recovered
                    return (NULL);
                }
            }
            // Return pointer to selected child node
            return (child);
        }
        else // compound == NULL
        {
            // Compound node not recovered
            return (NULL);
        }
    }
}


