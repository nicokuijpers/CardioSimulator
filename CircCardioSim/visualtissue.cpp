#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <list>
#include <ctime>
#include <cmath>
#include "settings.h"
#include "error.h"
#include "tokens.h"
#include "scanner.h"
#include "visualnode.h"
#include "compoundnode.h"
#include "edge.h"
#include "membrane.h"
#include "specification.h"
#include "configuration.h"
#include "communicator.h"
#include "visualtissue.h"

/*---------------------------------------------------------------+
| Class: VisualTissue                                            |
| Class to store tissue parameters for visual tissue to be used  |
| together with 3D Visual.                                       |
| Inherits from tissue.                                          |
|                                                                |
| Nico Kuijpers, July 9, 2001                                    |
| Eindhoven University of Technology                             |
+---------------------------------------------------------------*/

// Constructor
VisualTissue::VisualTissue() 
{
    // Default initialization
    initialize();
}


// Destructor
VisualTissue::~VisualTissue() 
{
    // Default destructor Tissue class
}


// Method to create visual tissue
void VisualTissue::create (Specification *spec, Control *control,
                           Communicator *comm)
{
    // Variable declarations
    bool local;        // Local or remote simulation of layer

    // Declaration of strings in C++ and C style to construct file names
    string filename;                 // File name (C++)
    char   c_filename[MAXNAMLEN];    // File name (C)

    // Initialize parameters and allocate memory
    CALL(Tissue::create(spec,control,comm),ERR_FUNCERROR);

    // Set tissue type for nodes (layer = 0)
    CALL(spec->setTissueType(0),ERR_FUNCERROR);

    // Establish communication between processors
    if (comm != NULL)
    {
        // Enable ring configuration
        comm->enableRing();

        // Create dummy membrane behaviour for remote nodes
        dummymembrane = spec->createMembraneBehaviour();
    }

    // Set membrane capacitance
    CALL(setMembraneCapacitance(spec->getMembraneCapacitance()),ERR_FUNCERROR);

    // Read nodes and edges for all layers
    for (int layer = 0; layer < getNrLayers(); layer++)
    {
        // Determine whether current layer will be simulated locally
        if (comm == NULL || layer % comm->getNrProcs() == comm->getProcId())
        {
            // Local simulation of entire layer
            local = true;
        }
        else
        {
            // Remote simulation of entire layer
            local = false;
        }

        // Read nodes and edges for all levels of current layer
        for (int level = 0; level < getNrLevels(); level++)
        {
            // Construct file name to read nodes
            snprintf (c_filename, MAXNAMLEN, "%s-layer%d-level%d%s",
                      control->getSimgraphfilename().c_str(), layer, level, NODEXT);
            filename = string(c_filename);

            // Read nodes for current layer and level from file
            CALL (createNodes(spec,layer,level,local,filename),ERR_FUNCERROR);

            // Construct file name to read longitudinal and transverse edges
            snprintf (c_filename, MAXNAMLEN, "%s-layer%d-level%d%s",
                      control->getSimgraphfilename().c_str(), layer, level, EDGEXT);
            filename = string(c_filename);

            // Read longitudinal and transverse edges from file
            CALL (createEdges(spec,layer,level,filename),ERR_FUNCERROR);

        } // for all levels
    } // for all layers

    // Create transmural edges to connect layers for each level
    for (int level = 0; level < getNrLevels(); level++)
    {
        // Construct file name to read transmural edges
        snprintf (c_filename, MAXNAMLEN, "%s-connections-level%d%s",
                  control->getSimgraphfilename().c_str(), level, EDGEXT);
        filename = string(c_filename);

        // Read transmural edges to connect layers
        CALL (createTransmuralEdges(spec,level,filename),ERR_FUNCERROR);
    }

    // Write multi-layer and multi-level mesh file (root processor)
    if (comm == NULL || comm->isRoot())
    {
        // Print message on screen (root processor)
        cout << "Write multi-layer and multi-level mesh to file ";
        cout << control->getOutputfilename() << MSHEXT << "\n";

        // Write multi-level mesh file (root processor)
        CALL (writeMesh(control->getOutputfilename()),ERR_WRITEERR);
    }
}


// Create nodes for certain layer and level
void VisualTissue::createNodes(Specification *spec, int layer, int level,
                               bool local, string filename)
{
    // Variable declarations
    CompoundNode *compound_node;      // Compound node
    VisualNode   *visual_node;        // Visual node
    Node         *node;               // Node
    CompoundNode *parent_node;        // Parent node
    Node         *center_node;        // Center child node
    Membrane     *membrane;           // Membrane behaviour for node
    Scanner      *scanner;            // Scanner
    int           nr_nodes_file;      // Number of nodes in file
    int           node_id;            // Node id read from file
    int           parent_id;          // Parent node id read from file
    double        node_area;          // Node area read from file
    int           node_type;          // Node type read from file
    double        node_xpos;          // Node x-position read from file
    double        node_ypos;          // Node y-position read from file
    double        node_zpos;          // Node z-position read from file
    double        node_length;        // Specified node length
    double        node_width;         // Specified node width
    double        node_height;        // Specified node height
    double        node_mempot;        // Initial membrane potential for node
    double        node_intpot;        // Initial internal potential for node
    double        node_extpot;        // Initial external potential for node
    double        membrane_surface;   // Membrane surface
    double        deltaTmaximum;      // Maximum time step in milliseconds
    double        factor;             // Factor to update maximum time step

    // Consistency check: check whether specification exists
    if (spec == NULL)
    {
        // Error: no tissue specification
        cerr << "ERROR: No tissue specification\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Set tissue type for current layer
    // Note that the corresponding membrane type is also set
    CALL(spec->setTissueType(layer),ERR_FUNCERROR);

    // Write message to screen
    cout << "Read nodes from file " << filename << "\n";

    // Open nodes file and initialize scanner
    scanner = new Scanner();
    CALL (scanner->openFile(filename),ERR_OPENERR);

    // Read number of nodes from file
    nr_nodes_file = scanner->expectInt();

    // Check if number of nodes is within range
    if (nr_nodes_file > MAXNRNODES)
    {
        cout << "Too many nodes in file " << filename << "\n";
        throw Error (ERR_MAXNRNODES);
    }

    // Initialize maximum allowed time step (milliseconds)
    deltaTmaximum = 1.0;

    // Create nodes
    for (int i = 0; i < nr_nodes_file; i++)
    {
        // Read node id, parent id, node area and node type from file
        node_id   = scanner->expectInt();
        parent_id = scanner->expectInt();
        node_area = scanner->expectDouble();
        node_type = scanner->expectInt();

        // Read x, y and z-position of node from file
        node_xpos = scanner->expectDouble();
        node_ypos = scanner->expectDouble();
        node_zpos = scanner->expectDouble();

        // Check node id read from file
        if (node_id != i)
        {
            // Wrong node identifation number
            cout << "Wrong node identification at line ";
            cout << scanner->getCurLine() << "\n";
            throw Error (ERR_READERR);
        }

        // Check node area read from file
        if (node_area < 0.01)
        {
            // Node area too small: print warning on screen
            cout << "WARNING: node " << node_id;
            cout << " has area " << node_area << "\n";

            // DEBUG: Change node area
            node_area = 0.01;
        }

        // Set tissue properties for new node
        CALL (spec->newNode(),ERR_FUNCERROR);

        // Specify node dimensions depending on tissue type
        node_length = spec->getNodeLength();
        node_width  = spec->getNodeWidth();
        node_height = spec->getNodeHeight();

        // Specify initial potentials for new node
        node_mempot = spec->getMemPotRest();
        node_intpot = spec->getIntPotRest();
        node_extpot = spec->getExtPotRest();

        // Specify membrane surface
        membrane_surface = spec->getMembraneSurface(node_area);

        // Update maximum simulation timestep
        // using node area read from file
        factor = node_area / (node_width * node_length);
        deltaTmaximum = min(factor*spec->getDeltaTmax(),deltaTmaximum);

        // Create new node
        if (level < getNrLevels() - 1)
        {
            // Create new compound node
            compound_node = new CompoundNode();

            // Set level for compound node
            compound_node->setLevel(level);

            // Set pointer to compound node
            node = compound_node;
        }
        else
        {
            // Create new visual node
            visual_node = new VisualNode();

            // Set level for visual node
            visual_node->setLevel(level);

            // Set pointer to visual node
            node = visual_node;
        }

        // Initialize new node
        node->setId(node_id);
        node->setDeltaTmax(deltaTmaximum);
        node->setMembraneSurface (membrane_surface);
        node->setPosition (node_xpos, node_ypos, node_zpos);
        node->setDimensions (node_length, node_width, node_height);
        node->initPotentials (node_mempot, node_intpot, node_extpot);
        node->setType (node_type);

        // Create membrane behaviour and establish communication
        if (local)
        {
            // Create membrane behaviour for local node
            membrane = spec->createMembraneBehaviour();

            // Set look-up table manager for membrane (if exists)
            if (getLookupTableManager() != NULL)
            {
                // Set look-up table manager for membrane
                membrane->setLookupTableManager(getLookupTableManager());
            }

            // Set refractory period
            membrane->setRefracPeriod(spec->getRefracPeriod());

            // Connect membrane behaviour to local node
            node->setMembrane(membrane);

            // Subscribe previous processor to this node
            if (layer > 0)
            {
                node->subscribeProc(PREVPROC);
            }

            // Subscribe next processor to this node
            if (layer < getNrLayers() - 1)
            {
                node->subscribeProc(NEXTPROC);
            }
        }
        else
        {
            // Connect dummy membrane behaviour to remote node
            node->setMembrane(dummymembrane);
        }

        // Add lower level nodes as child node to compound nodes
        if (level > 0)
        {
            // Recover pointer to parent node (if defined)
            if (parent_id != NOTDEFINED)
            {
                // Recover pointer to parent node
                parent_node = (CompoundNode*) getNode(parent_id,layer,level-1);
            }
            else
            {
                // Parent node not defined
                parent_node = NULL;
            }

            // Add node as child node to compound node (if defined)
            if (parent_node != NULL)
            {
                // Add node as child node to compound node
                parent_node->addChildNode(node);

                // Determine whether node is center child node
                center_node = parent_node->getCenterChildNode();
                if (center_node == NULL || 
                    parent_node->getDistance(node) < 
                    parent_node->getDistance(center_node))
                {
                    // Set pointer to center child node
                    parent_node->setCenterChildNode(node);
                }
            }
            else // No parent node
            {
                // Generate warning message
                cerr << "WARNING: No parent node for node " << node_id;
                cerr << " on layer " << layer;
                cerr << " and level " << level << "\n";
            }
        }

        // Add new node to tissue
        addNode (node,local,layer,level);
    }

    // Close nodes file
    CALL (scanner->closeFile(),ERR_FUNCERROR);

    // Destroy scanner
    delete scanner;
    scanner = NULL;

    // DEBUG
    cout << "Layer " << layer << " level " << level;
    cout << " deltaTmaximum " << deltaTmaximum << "\n";

    // Update maximum time step for current level
    if (deltaTmaximum < getDeltaTmax(level))
    {
        setDeltaTmax(level,deltaTmaximum);
    }
}


// Create edges for certain layer and level
void VisualTissue::createEdges(Specification *spec, int layer, int level,
                               string filename)
{
    // Variable declarations
    Scanner    *scanner;              // Scanner
    Edge       *edge;                 // Edge
    Node       *node1, *node2;        // Adjacent nodes
    int         nr_edges_file;        // Number of edges in file
    int         edge_id;              // Edge id read from file
    int         edge_dir;             // Edge direction read from file
    double      edge_length;          // Edge length read from file
    int         node_id1, node_id2;   // Adjacent node id's read from file
    double      distance;             // Distance between two adjacent nodes
    double      edge_height;          // Height for edge
    double      edge_area;            // Area for edge
    double      edge_int_conduct;     // Internal conductivity for edge
    double      edge_ext_conduct;     // External conductivity for edge

    // Consistency check: check whether specification exists
    if (spec == NULL)
    {
        // Error: no tissue specification
        cerr << "ERROR: No tissue specification\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Write message to screen
    cout << "Read edges from file " << filename << "\n";

    // Open edges file and initialize scanner
    scanner = new Scanner();
    CALL (scanner->openFile(filename),ERR_OPENERR);

    // Read number of edges from file
    nr_edges_file = scanner->expectInt();

    // Check if number of edges is within range
    if (nr_edges_file > MAXNREDGES)
    {
        cout << "Too many edges in file " << filename << "\n";
        throw Error (ERR_MAXNREDGES);
    }

    // Set tissue type for current layer
    CALL(spec->setTissueType(layer),ERR_FUNCERROR);

    // Create edges
    for (int i = 0; i < nr_edges_file; i++)
    {
        // Read edge id, direction, length and id's of adjacent nodes
        edge_id     = scanner->expectInt();
        edge_dir    = scanner->expectInt();
        edge_length = scanner->expectDouble();
        node_id1    = scanner->expectInt();
        node_id2    = scanner->expectInt();

        // Check edge id read from file
        if (edge_id != i)
        {
            // Wrong edge identifation number
            cout << "Wrong edge identification at line ";
            cout << scanner->getCurLine() << "\t";
            cout << "Edge identification " << edge_id << " expected\n";
            throw Error (ERR_READERR);
        }

        // Create edge and connect to adjacent nodes
        if (node_id1 == NOTDEFINED || node_id2 == NOTDEFINED
            || edge_length < 0.001)
        {
            // Ignore edges with one or zero adjacent nodes
            // and edges with length smaller than 0.01
            if (edge_length < 0.001)
            {
                // Edge length too small: print warning on screen
                cout << "WARNING: Ignoring edge " << edge_id;
                cout << " with length " << edge_length << "\n";
            }
        }
        else
        {
            // Recover pointers to adjacent nodes
            node1 = getNode(node_id1,layer,level);
            node2 = getNode(node_id2,layer,level);

            // Determine area for new edge
            edge_height = (node1->getHeight() + node2->getHeight()) / 2;
            edge_area   = edge_length * edge_height;

            // Specify internal and external resistance for new edge
            if (edge_dir == LONGITUDINAL)
            {
                // Determine distance between adjacent nodes
                // in longitudinal direction using the distance
                // between the centroids of the two bricks
                distance = node1->getDistance(node2);

                // Edge connects two nodes in longitudinal direction
                edge_int_conduct = 
                    spec->getLongIntConduct(edge_area,distance);
                edge_ext_conduct = 
                    spec->getLongExtConduct(edge_area,distance);

                // Create new edge in longitudinal direction
                edge = new Edge();
                edge->setLongitudinal();
                edge->setIntConduct(edge_int_conduct);
                edge->setExtConduct(edge_ext_conduct);
            }
            else // edge_dir == TRANSVERSE
            {
                // Determine distance between adjacent nodes
                // Note that we cannot use the distance between the
                // centroids of the two bricks here, thus we use
                // the average node width in stead
                distance = (node1->getWidth() + node2->getWidth()) / 2;

                // Edge connects two nodes in transverse direction
                edge_int_conduct = 
                    spec->getTransIntConduct(edge_area,distance);
                edge_ext_conduct = 
                    spec->getTransExtConduct(edge_area,distance);

                // Create new edge in transverse direction
                edge = new Edge();
                edge->setTransverse();
                edge->setIntConduct(edge_int_conduct);
                edge->setExtConduct(edge_ext_conduct);
            }

            // Add adjacent edge and node
            node1->addAdjacent(edge,node2);
            node2->addAdjacent(edge,node1);

            // Add new edge to tissue
            if (edge_dir == LONGITUDINAL)
            {
                // Add new edge in longitudinal direction
                CALL(addLongitudinalEdge(edge,level),ERR_FUNCERROR);
            }
            else // edge_dir == TRANSVERSE
            {
                // Add new edge in transverse direction
                CALL(addTransverseEdge(edge,level),ERR_FUNCERROR);
            }
        }
    }

    // Close edges file
    CALL (scanner->closeFile(),ERR_FUNCERROR);

    // Destroy scanner
    delete scanner;
    scanner = NULL;
}


// Create transmural edges for certain level
void VisualTissue::createTransmuralEdges(Specification *spec, int level,
                                         string filename)
{
    // Variable declarations
    Scanner    *scanner;              // Scanner
    Edge       *edge;                 // Edge
    Node       *node1, *node2;        // Adjacent nodes
    int         nr_edges_file;        // Number of edges in file
    int         edge_id;              // Edge id read from file
    int         edge_dir;             // Edge direction read from file
    double      edge_length;          // Edge length read from file
    int         node_id1;             // First adjacent node id
    int         node_id2;             // Second adjacent node id
    int         node_layer1;          // Layer number of first adjacent node
    int         node_layer2;          // Layer number of second adjacent node
    double      distance;             // Distance between two adjacent nodes
    double      edge_area;            // Area for edge
    double      edge_int_conduct;     // Internal conductivity for edge
    double      edge_ext_conduct;     // External conductivity for edge

    // Consistency check: check whether specification exists
    if (spec == NULL)
    {
        // Error: no tissue specification
        cerr << "ERROR: No tissue specification\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Write message to screen
    cout << "Read transmural edges from file " << filename << "\n";

    // Open edges file and initialize scanner
    scanner = new Scanner();
    CALL (scanner->openFile(filename),ERR_OPENERR);

    // Read transmural edges for all inter-layer connections
    for (int layer = 0; layer < getNrLayers()-1; layer++)
    {
        // Set tissue type for current layer
        CALL(spec->setTissueType(layer),ERR_FUNCERROR);

        // Read number of edges connecting current layer to next layer
        nr_edges_file = scanner->expectInt();

        // Check if number of edges is within range
        if (nr_edges_file > MAXNREDGES)
        {
            cout << "Too many transmural edges connecting layer ";
            cout << layer << " to layer " << layer+1 << "\n";
            throw Error (ERR_MAXNREDGES);
        }

        // Create transmural edges connecting current layer to next layer
        for (int i = 0; i < nr_edges_file; i++)
        {
            // Read edge id, direction and length of edge
            edge_id     = scanner->expectInt();
            edge_dir    = scanner->expectInt();
            edge_length = scanner->expectDouble();

            // Read layer number and id of adjacent nodes
            node_layer1 = scanner->expectInt();
            node_id1    = scanner->expectInt();
            node_layer2 = scanner->expectInt();
            node_id2    = scanner->expectInt();

            // Check edge id read from file
            if (edge_id != i)
            {
                // Wrong edge identifation number
                cout << "Wrong edge identification at line ";
                cout << scanner->getCurLine() << "\t";
                cout << "Edge identification " << edge_id << " expected\n";
                throw Error (ERR_READERR);
            }

            // Check edge length read from file
            if (edge_length < 0.001)
            {
                // Edge length too small: print warning on screen
                cout << "WARNING: edge " << edge_id;
                cout << " has length " << edge_length << "\n";
            }

            // Create edge and connect to adjacent nodes
            if (node_id1 == NOTDEFINED || node_id2 == NOTDEFINED
                || edge_length < 0.001)
            {
                // Ignore edges with one or zero adjacent nodes
                // Ignore edges with length smaller than 0.001
                cout << "Edge " << edge_id << " between " << node_id1;
                cout << " and " << node_id2 << " ignored\n";
            }
            else
            {
                // Recover pointers to adjacent nodes
                node1 = getNode(node_id1,node_layer1,level);
                node2 = getNode(node_id2,node_layer2,level);

                // Determine area for new edge
                // The edge area is equal to the area of the first node
                // The area of the first node is computed using
                // membrane surface = node volume * surface-volume ratio
                // and node volume = node area * node height
                edge_area = 
                (node1->getMembraneSurface() / spec->getMembraneRatio()) /
                node1->getHeight();

                // Determine distance between adjacent nodes
                // Note that we cannot use the distance between the
                // centroids of the two bricks here, thus we use
                // the average node height in stead
                distance = (node1->getHeight() + node2->getHeight()) / 2;

                // Specify internal and external resistance for new edge
                // Edge connects two nodes in transmural direction
                edge_int_conduct = 
                    spec->getTransmurIntConduct(edge_area,distance);
                edge_ext_conduct = 
                    spec->getTransmurExtConduct(edge_area,distance);

                // Create new edge in transmural direction
                edge = new Edge();
                edge->setTransmural();
                edge->setIntConduct(edge_int_conduct);
                edge->setExtConduct(edge_ext_conduct);

                // Add adjacent edge and node
                node1->addAdjacent(edge,node2);
                node2->addAdjacent(edge,node1);

                // Add new edge to tissue in transmural direction
                CALL(addTransmuralEdge(edge,level),ERR_FUNCERROR);
            }
        }
    }

    // Close edges file
    CALL (scanner->closeFile(),ERR_FUNCERROR);

    // Destroy scanner
    delete scanner;
    scanner = NULL;
}


// Method to write multi-layer and multi-level mesh file
void VisualTissue::writeMesh (string outputmesh)
{
    // Variable declarations
    ofstream *file;          // File pointer to mesh file

    // Declaration of strings in C++ and C style to construct file name
    string   meshfilename;                 // Output mesh file name (C++)
    char     c_meshfilename[MAXNAMLEN];    // Output mesh file name (C)

    // Construct file name for multi-level mesh file
    snprintf (c_meshfilename, MAXNAMLEN, "%s%s", outputmesh.c_str(), MSHEXT);
    meshfilename = string(c_meshfilename);

    // Open mesh file to write
    file = NULL;
    file = new ofstream(meshfilename.c_str());
    if (file == NULL)
    {
        // ERROR: cannot open file
        cerr << "ERROR: Cannot open file " << meshfilename << "\n";

        // Generate error message
        throw Error (ERR_OPENERR);
    }

    // Write product of number of levels and number of layers to file
    *file << getNrLevels() * getNrLayers() << "\n";

    // Write file names of geometry files
    if (getNrLayers() == 1 && getNrLevels() == 1)
    {
        // Write file name for single layer/level
        *file << outputmesh << GEOEXT << "\n";
    }
    else
    {
        // Write file names for all levels and layers
        for (int level = 0; level < getNrLevels(); level++)
        {
            for (int layer = 0; layer < getNrLayers(); layer++)
            {
                // Write file name
                *file << outputmesh << "-layer" << layer;
                *file << "-level" << level << GEOEXT << "\n";
            }
        }
    }

    // Close mesh file
    if (file != NULL)
    {
        file->close();
        file = NULL;
    }
}


