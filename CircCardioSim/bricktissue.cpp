#include <vector>
#include <list>
#include <cmath>
#include "settings.h"
#include "error.h"
#include "edge.h"
#include "stretchedge.h"
#include "node.h"
#include "bricknode.h"
#include "membrane.h"
#include "mechanics.h"
#include "fiber.h"
#include "specification.h"
#include "configuration.h"
#include "display.h"
#include "communicator.h"
#include "bricktissue.h"

/*---------------------------------------------------------------+
| Class: BrickTissue                                             |
| Class to store tissue parameters for brick tissue.             |
| Inherits from tissue.                                          |
|                                                                |
| Nico Kuijpers, August 19, 2003                                 |
| Eindhoven University of Technology                             |
+---------------------------------------------------------------*/

// Constructor
BrickTissue::BrickTissue() 
{
    // Default initialization
    initialize();

    // Initialize list of lists of pointers to brick nodes
    bricknodes = NULL;
}


// Destructor
BrickTissue::~BrickTissue() 
{
    // Destroy list of lists of pointers to brick nodes
    if (bricknodes != NULL)
    {
        list< list<BrickNode*>* >::iterator row_it = bricknodes->begin();
        while (row_it != bricknodes->end())
        {
            if ((*row_it) != NULL)
            {
                delete (*row_it);
            }
            row_it++;
        }
        bricknodes = NULL;
    }
}


// Method to create brick wall tissue
void BrickTissue::create (Specification *spec, Control *control, 
                          Communicator *comm)
{
    // Variable declarations
    int          brickwallstart;
    int          nr_rows;
    double       spec_length, spec_width, spec_height;
    double       actual_length, actual_width, actual_height;
    double       curr_length, curr_width, curr_height;
    double       node_length, node_width, node_height;
    double       node_posx, node_posy, node_posz;
    double       edge_area, distance;
    double       edge_int_conduct, edge_ext_conduct;
    double       deltaTmaximum;
    int          procid;
    bool         local;
    double       proc_width, band_width;
    Fiber       *fiber;
    BrickNode   *node, *former_node;
    Edge        *edge;
    Membrane    *membrane;
    Mechanics   *mechanics;

    // Pointer to list of brick nodes in former row
    list<BrickNode*> *former_row = NULL;

    // Pointer to list of brick nodes in current row
    list<BrickNode*> *current_row = NULL;

    // Initialize parameters and allocate memory
    CALL(Tissue::create(spec,control,comm),ERR_FUNCERROR);

    // Consistency check: brickwall start parameter must be at least one
    brickwallstart = spec->getBrickwallStart();
    if (brickwallstart < 1)
    {
        cerr << "ERROR: Brickwall parameter must be at least one\n";
        throw Error (ERR_PARAMETER);
    }

    // Set tissue type to atrial muscle
    CALL (spec->setTissueType(ATRIALMUSCLE),ERR_FUNCERROR);

    // Create dummy membrane behaviour for remote nodes
    if (comm != NULL)
    {
        dummymembrane = spec->createMembraneBehaviour();
    }

    // Initialize specified tissue size
    spec_length = spec->getTissueLength();
    spec_width  = spec->getTissueWidth();
    spec_height = spec->getTissueHeight();

    // Initialize actual tissue size
    actual_length = 0.0;
    actual_width  = 0.0;
    actual_height = 0.0;

    // Enable ring configuration and initialize processor width and band width
    if (comm != NULL)
    {
        // Enable ring configuration for communication between processors
        comm->enableRing();

        // Determine width of band to be communicated to other processors
        band_width = (spec->getCurrentTissueType())->getMaxNodeLength();

        // Determine width of piece of tissue simulated by one processor
        proc_width = (spec_length + EPSILON) / comm->getNrProcs();

        // Initialize flag for local or remote simulation
        local = false;
    }
    else
    {
        // No communication
        proc_width = 0.0;
        band_width = 0.0;
        local = true;
    }

    // Initialize node length, width and height
    node_length = 0.0;
    node_width  = 0.0;
    node_height = 0.0;

    // Initialize maximum allowed time step (milliseconds)
    deltaTmaximum = 1.0;

    // Create list of lists of pointers to brick nodes
    bricknodes = new list< list<BrickNode*>* >();

    // Set membrane capacitance
    CALL(setMembraneCapacitance(spec->getMembraneCapacitance()),ERR_FUNCERROR);

    // Create brick wall of nodes
    curr_height = 0.0;
    while (curr_height < spec_height - EPSILON) 
    {
        curr_width = 0.0;
        nr_rows = 0;
        while (curr_width < spec_width - EPSILON) 
        {
            // Create new fiber and add new fiber to tissue
            fiber = new Fiber();
            addFiber(fiber);

            // Initialize current row of nodes as empty list
            current_row = new list<BrickNode*>();

            // Determine start position of current row of nodes
            // depending on parameter brickwallstart
            if (nr_rows % brickwallstart == 0)
            {
                // Start position is zero
                curr_length = 0.0;
            }
            else
            {
                // Start position depends on length of last node
                // in former row.
                curr_length = (nr_rows % brickwallstart) *
                              (node_length / brickwallstart);
            }

            // Initialize pointer to former node in current row
            former_node = NULL;

            // Count number of rows
            nr_rows++;

            while (curr_length < spec_length - EPSILON) 
            {
                // Create new brick node
                node = spec->createBrickNode
                       (curr_length,curr_width,curr_height);

                // Position of new brick node
                node_posx = node->getXpos();
                node_posy = node->getYpos();
                node_posz = node->getZpos();

                // Dimensions of new brick node
                node_length = node->getRefLength();
                node_width = node->getWidth();
                node_height = node->getHeight();

                // Update maximum allowed time step (milliseconds)
                if (spec->getDeltaTmax() < deltaTmaximum)
                {
                    deltaTmaximum = spec->getDeltaTmax();
                }

                // Distribute nodes over processor network
                if (comm != NULL)
                {
                    // Determine processor id depending on x-position
                    procid = (int) (ceil(node_posx / proc_width) - 1);

                    // Check if 0 <= procid < number of processors
                    if (procid < 0 || procid >= comm->getNrProcs()) 
                    {
                        // Print warning message
                        cerr << "WARNING: Wrong processor id ";
                        cerr << procid << "\n";

                        // Ensure 0 <= procid < number of processors
                        if (procid < 0)
                        {
                            procid = 0;
                        }
                        else
                        {
                            procid = comm->getNrProcs() - 1;
                        }
                    }

                    // Set processor id
                    node->setProcId(procid);

                    // Determine whether node will simulated locally
                    local = (procid == comm->getProcId());

                    // Determine whether next proc should be subscribed
                    if (ceil((node_posx + band_width) / proc_width) - 1 >
                        procid)
                    {
                        // Subscribe next processor to this node
                        node->subscribeProc(NEXTPROC);
                    }

                    // Determine whether prev proc should be subscribed
                    if (ceil((node_posx - band_width) / proc_width) - 1 <
                        procid)
                    {
                        // Subscribe previous processor to this node
                        node->subscribeProc(PREVPROC);
                    }
                }


                // Create membrane behaviour and mechanical behaviour
                // when executed by this processor
                if (local)
                {
                    // Create membrane behaviour
                    membrane = spec->createMembraneBehaviour();

                    // Set look-up table manager for membrane
                    if (getLookupTableManager() != NULL)
                    {
                        membrane->setLookupTableManager
                                 (getLookupTableManager());
                    }

                    // Set refractory period for new node
                    membrane->setRefracPeriod(spec->getRefracPeriod());

                    // Connect membrane behaviour to node
                    node->setMembrane (membrane);

                    // Create mechanical behaviour
                    mechanics = spec->createMechanicalBehaviour();

                    // Connect mechanical behaviour to node
                    node->setMechanics (mechanics);
                }
                else
                {
                    // Set dummy membrane for remote node
                    node->setMembrane (dummymembrane);

                    // Set dummy mechanical behaviour for remote node
                    node->setMechanics (dummymechanics);
                }

                // Check if former row exists
                if (former_row != NULL)
                {
                    // Find adjacent nodes in former row and 
                    // create edges in transverse direction
                    list<BrickNode*>::iterator n = former_row->begin();
                    while (n != former_row->end()) 
                    {
                        edge_area = (*n)->overlapArea(node);
                        if (edge_area > 0.0) 
                        {
                            // Specify transverse edge conductivities
                            distance = node->getYpos() - (*n)->getYpos();
                            edge_int_conduct = 
                                spec->getTransIntConduct(edge_area,distance);
                            edge_ext_conduct =
                                spec->getTransExtConduct(edge_area,distance);

                            // Create new edge in transverse direction
                            edge = new Edge();
                            edge->setTransverse();
                            edge->setIntConduct(edge_int_conduct);
                            edge->setExtConduct(edge_ext_conduct);

                            // Add adjacent edge and node
                            (*n)->addAdjacent(edge,node);
                            node->addAdjacent(edge,(*n));

                            // Add new transverse edge to tissue (level 0)
                            CALL(addTransverseEdge(edge,0),ERR_FUNCERROR);
                        }
                        // Next node
                        n++;
                    }
                }

                // Find adjacent node in current row and 
                // create edge in longitudinal direction
                if (former_node != NULL)
                {
                    edge_area = former_node->overlapArea(node);
                    if (edge_area > 0.0) 
                    {
                        // Specify longitudinal edge conductivities
                        distance = node->getXpos() - former_node->getXpos();
                        edge_int_conduct = 
                            spec->getLongIntConduct(edge_area,distance);
                        edge_ext_conduct =
                            spec->getLongExtConduct(edge_area,distance);

                        // Create new edge in longitudinal direction
                        // Conductivities of edge may change due to stretch
                        edge = new StretchEdge();
                        edge->setLongitudinal();
                        edge->setIntConduct(edge_int_conduct);
                        edge->setExtConduct(edge_ext_conduct);

                        // Add adjacent edge and node
                        former_node->addAdjacent(edge,node);
                        node->addAdjacent(edge,former_node);

                        // Add new longitudinal edge to tissue (level 0)
                        CALL(addLongitudinalEdge(edge,0),ERR_FUNCERROR);
                    }
                }

                // Add new node to tissue (layer 0, level 0)
                addNode(node,local,0,0);

                // Add new node to fiber
                fiber->addNode(node);

                // Add new node to current row
                current_row->insert(current_row->end(),node);

                // Set pointer to former node
                former_node = node;

                // Update current length of tissue
                curr_length += node_length;

            } // while (curr_length < spec_length)

            // Add current row to list of lists of pointers to brick nodes
            bricknodes->insert(bricknodes->end(),current_row);

            // Former row becomes the current row
            former_row = current_row;

            // Update actual length of tissue
            actual_length = max(curr_length,actual_length);

            // Update current width of tissue
            curr_width += node_width;

        } // while (curr_width < spec_width)

        // Connect first and last row for cylinder tissue
        if (spec->createCylinderTissue())
        {
            // Check if first row exists
            list<BrickNode*> *first_row = *(bricknodes->begin());
            if (first_row != NULL)
            {
                // Find adjacent nodes in last row and 
                // create edges in transverse direction
                list<BrickNode*>::iterator n = first_row->begin();
                while (n != first_row->end()) 
                {
                    // Store position
                    node_posx = (*n)->getXpos();
                    node_posy = (*n)->getYpos();
                    node_posz = (*n)->getZpos();

                    // Set postion
                    (*n)->setPosition
                        (node_posx, curr_width+0.5*node_width, node_posz);

                    // Loop over all nodes in last row
                    list<BrickNode*>::iterator cn = current_row->begin();
                    while (cn != current_row->end()) 
                    {
                        node = *cn;
                        edge_area = (*n)->overlapArea(node);
                        if (edge_area > 0.0) 
                        {
                            // Specify transverse edge conductivities
                            distance = node_width;
                            edge_int_conduct = 
                                spec->getTransIntConduct(edge_area,distance);
                            edge_ext_conduct =
                                spec->getTransExtConduct(edge_area,distance);

                            // Create new edge in transverse direction
                            edge = new Edge();
                            edge->setTransverse();
                            edge->setIntConduct(edge_int_conduct);
                            edge->setExtConduct(edge_ext_conduct);

                            // Add adjacent edge and node
                            (*n)->addAdjacent(edge,node);
                            node->addAdjacent(edge,(*n));

                            // Add new transverse edge to tissue (level 0)
                            CALL(addTransverseEdge(edge,0),ERR_FUNCERROR);
                        }
                        // Next node in last row
                        cn++;
                    }

                    // Reset position of node in first row
                    (*n)->setPosition(node_posx,node_posy,node_posz);

                    // Next node in first row
                    n++;
                }
            }
        }

        // Update actual width of tissue
        actual_width = max(curr_width,actual_width);

        // Update current height of tissue
        curr_height += node_height;

        // DEBUG: ONLY ONE LAYER
        curr_height = spec_height;

    } // while (curr_height < spec_height)

    // Update actual height of tissue
    actual_height = max(curr_height,actual_height);

    // Set actual length, width and height of tissue
    CALL(setDimensions(actual_length,actual_width,actual_height),
         ERR_FUNCERROR);

    // Set maximum time step for lowest level (milliseconds)
    CALL(setDeltaTmax(getNrLevels()-1,deltaTmaximum),ERR_FUNCERROR);

    // DEBUG: print maximum time step (root processor)
    if (comm == NULL || comm->isRoot())
    {
        // DEBUG
        cout << "Maximum time step is " << deltaTmaximum << " milliseconds\n";
    }
}


// Method to select node within tissue
Node *BrickTissue::selectNode (Display *display, int color)
{
    // Declarations
    bool  leftpressed;      // True when left mouse button pressed
    bool  rightpressed;     // True when right mouse button pressed
    int   xpos;             // X-position of mouse on display
    int   ypos;             // Y-position of mouse on display
    bool  rowfound, found;  // Boolean help variables
    BrickNode *node;        // Pointer to selected brick node
    BrickNode *prevnode;    // Pointer to previously selected brick node
    list<BrickNode*> *row;  // Pointer to row of brick nodes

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

    // Initialize pointer to row of brick nodes
    row = NULL;

    // Select node
    while ((leftpressed == false) && (rightpressed == false))
    {
        // Recover mouse input
        CALL (display->mouseInput(&leftpressed,&rightpressed,&xpos,&ypos),
              ERR_FUNCERROR);

        // Find selected node in tissue
        node = NULL;
        rowfound = false;
        list< list<BrickNode*>* >::iterator row_it = bricknodes->begin();
        while (row_it != bricknodes->end() && !rowfound)
        {
            // Check row of brick nodes
            row = *row_it;
            if (row != NULL)
            {
                // Check y-position of first node in row
                node = *(row->begin());
                if (node->onYPosition(ypos))
                {
                    // Row found
                    rowfound = true;
                }
                else
                {
                    // Next row
                    row_it++;
                }
            }
            else
            {
                // No row of brick nodes
                row_it++;
            }
        }

        // Find node in row
        if (rowfound)
        {
            found = false;
            list<BrickNode*>::iterator node_it = row->begin();
            while (node_it != row->end() && !found)
            {
                node = *node_it;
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
                    // Next node in row
                    node_it++;
                }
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


