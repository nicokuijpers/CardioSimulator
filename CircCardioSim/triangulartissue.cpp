#include <iostream>
#include <fstream>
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
#include "visualnode.h"
#include "compoundnode.h"
#include "edge.h"
#include "stretchedge.h"
#include "membrane.h"
#include "mechanics.h"
#include "fiber.h"
#include "specification.h"
#include "configuration.h"
#include "communicator.h"
#include "triangulartissue.h"

/*---------------------------------------------------------------+
| Class: TriangularTissue                                        |
| Class to store tissue parameters for triangular tissue.        |
| Simulation results can be viewed with Meshvisualizer.          |
| Inherits from tissue.                                          |
|                                                                |
| Nico Kuijpers, December 16, 2003                               |
| Eindhoven University of Technology                             |
|                                                                |
| Only one layer is supported for triangular mesh.               |
| File names for geometry files are constructed assuming that    |
| number of layers equals 1.                                     |
| Nico Kuijpers, Roel Rijken, January 31, 2007                   |
|                                                                |
| Support of mechanics by introducing a single fiber at the      |
| highest level in the hierarchy.                                | 
| Nico Kuijpers, Roel Rijken, January 31, 2007                   |
|                                                                |
| Note that all distances in the .tri file are converted to cm   |
| by multiplying the distances by 100. So use distances of       |
| 0.0001 between coordinates in the .tri file                    | 
| to get a distance of 0.1 mm  for sgl layer and frequency 1     |
+---------------------------------------------------------------*/

// Constructor
TriangularTissue::TriangularTissue() 
{
    // Default initialization
    initialize();

    // Initialize number of points
    nr_points = 0;

    // Initialize number of triangles
    nr_triangles = 0;

    // Initialize vector of pointers to points
    points = NULL;

    // Initialize list of pointers to triangles of node ids
    triangles = NULL;
}


// Destructor
TriangularTissue::~TriangularTissue() 
{
    // Destroy vector of points
    destroyPoints();

    // Destroy list of triangles
    destroyTriangles();

    // Destroy thicknessarray
    delete [] thickness_array;

    // Destroy stiffness
    delete [] stiffness_array;
}


// Private method to destroy list of points
void TriangularTissue::destroyPoints()
{
    // Destroy all points
    if (points != NULL)
    {
         // Destroy all points in list
         vector<Point*>::iterator p = points->begin();
         while (p != points->end())
         {
             delete *p;
             p++;
         }
    }

    // Destroy vector of points
    delete points;
    points = NULL;

    // Reset number of points
    nr_points = 0;
}


// Private method to destroy list of triangles
void TriangularTissue::destroyTriangles()
{
    // Destroy all triangles
    if (triangles != NULL)
    {
         // Destroy all triangles in list
         list<Triangle*>::iterator t = triangles->begin();
         while (t != triangles->end())
         {
             delete *t;
             t++;
         }
    }

    // Destroy list of triangles
    delete triangles;
    triangles = NULL;

    // Reset number of triangles
    nr_triangles = 0;
}


// Private method to compute Euclidean distance between two points
double TriangularTissue::distance (Point *p, Point *q) const
{
    // Compute Euclidean distance between p and q
    double dist;
    dist = (p->xpos - q->xpos) * (p->xpos - q->xpos)
         + (p->ypos - q->ypos) * (p->ypos - q->ypos)
         + (p->zpos - q->zpos) * (p->zpos - q->zpos);

    // Return Euclidean distance
    return (sqrt(dist));
}    


// Private method to compute area of triangle defined by three points
double TriangularTissue::area (Point *p, Point *q, Point *r) const
{
   /*------------------------------------------------------+
   |  For the algorithm used in this method we refer to    |
   |  http://geometryalgorithms.com/Archive/algorithm_0101 |
   |                                                       |
   |  Nico Kuijpers, 29 January 2004                       |
   +------------------------------------------------------*/
   // Declarations
   double a, b, c, s, area;

   // Compute the lengths of the three sides of the triangle
   a = distance(p,q);
   b = distance(q,r);
   c = distance(r,p);

   // Compute the semiperimeter of the triangle
   s = 0.5 * (a + b + c);

   // Compute the area of the triangle
   area = sqrt(s * (s - a) * (s - b) * (s - c));

   if (area > MINTRIANGLEAREA)
   {
       // Return the area of the triangle
       return (area);
   }
   else
   {
       // Return zero area
       return (0.0);
   }
}


// Method to create triangular tissue
void TriangularTissue::create (Specification *spec, Control *control,
                               Communicator *comm)
{
    // Variable declarations
    CompoundNode *compound_node;             // Compound node
    VisualNode   *visual_node;               // Visual node
    Node         *node;                      // Node
    Point        *point1, *point2, *point3;  // Points of triangle
    Edge         *edge1, *edge2, *edge3;     // Edges
    Node         *node1, *node2, *node3;     // Adjacent nodes
    CompoundNode *parent_node;               // Parent node
    Membrane     *membrane;                  // Membrane behaviour for node
    Mechanics    *mechanics;                 // Mechanical behaviour for node
    Fiber        *fiber;                     // Fiber for mechanical behaviour
    double        node_xpos;                 // Node x-position 
    double        node_ypos;                 // Node y-position 
    double        node_zpos;                 // Node z-position
    double        node_area;                 // Area for node
    int           node_type;                 // Type for node
    double        node_length;               // Node length (n/a)
    double        node_width;                // Node width (n/a)
    double        node_height;               // Node height (thickness)
    double        node_mempot;               // Initial membrane potential
    double        node_intpot;               // Initial internal potential
    double        node_extpot;               // Initial external potential

    //ROEL
    double        node_thickness;            // Thickness of a node

    double        memsurface;                // Membrane surface for node
    int           point_id1;                 // Point id of first point
    int           point_id2;                 // Point id of second point
    int           point_id3;                 // Point id of third point
    double        edge_length1;              // Edge length of first edge
    double        edge_length2;              // Edge length of second edge
    double        edge_length3;              // Edge length of third edge
    double        distance1;                 // Distance for first edge
    double        distance2;                 // Distance for second edge
    double        distance3;                 // Distance for third edge
    double        edge_height1;              // Height for first edge
    double        edge_height2;              // Height for second edge
    double        edge_height3;              // Height for third edge
    double        edge_area1;                // Area for first edge
    double        edge_area2;                // Area for second edge
    double        edge_area3;                // Area for third edge
    double        edge_int_conduct1;         // Int conductivity first edge
    double        edge_int_conduct2;         // Int conductivity second edge
    double        edge_int_conduct3;         // Int conductivity third edge
    double        edge_ext_conduct1;         // Ext conductivity first edge
    double        edge_ext_conduct2;         // Ext conductivity second edge
    double        edge_ext_conduct3;         // Ext conductivity third edge
    double        triangle_area;             // Area of triangle
    int           triangle_nr;               // Triangle number (message)
    int           level;                     // Level in hierarchical sim graph
    int           smallest_point_id;         // Smallest point id (parent)
    int           count_noparent;            // Count nr nodes without parent
    int           count_nrloops;             // Count number of loops
    double        deltaTmaximum;             // Maximum allowed time step
    double        min_xpos;                  // Minimum x-position for point
    double        max_xpos;                  // Maximum x-position for point
    double        max_distance;              // Maximum distance between points
    int           procid;                    // Processor id
    int           nextprocid;                // Decide on subscription next proc
    int           prevprocid;                // Decide on subscription prev proc
    bool          local;                     // Local or remote node
    double        proc_width;                // Locally simulated tissue width
    double        band_width;                // Width of band to be communicated
    int           nr_changed_memsurface;     // Count nr changed membrane surfs
    double        old_memsurface;            // Old membrane surface

    // Declaration of strings in C++ and C style to construct file names
    string   geometryfilename;               // Output geometry file name (C++)
    char     c_geometryfilename[MAXNAMLEN];  // Output geometry file name (C)

    // Temporary storage to store pointers to nodes
    vector<Node*> *current = NULL;
    vector<Node*> *former = NULL;

    // Consistency check: number of layers is limited to 1
    if (getNrLayers() > 1)
    {
        // Only 1 layer supported for triangular mesh
        cerr << "ERROR: Multiple layers not supported for triangular mesh\n";

    	// Generate error message
    	throw Error (ERR_PARAMETER);
    }

    /*----------------------------------------------------------+
    | DEBUG ROEL TO DO:                                         |
    | 1. Read thickness/stiffness parameters from file          |
    |    Define thickness and stiffness as a factor >= 1.0      |
    |    for each point in the mesh (level 0)                   |
    | 2. Height of a node is determined by thickness            |
    | 3. Conductivity of an edge is dependent on average height |
    |    of the two adjacent nodes                              |
    | 4. Membrane surface of a node is determined by            |
    |    height of that node                                    |
    | 5. Mechanical behaviour of a node is determined by        |
    |    thickness as well as stiffness                         |
    |                                                           |
    | Nico Kuijpers, 31 January 2007                            |
    +----------------------------------------------------------*/

    // Initialize parameters and allocate memory
    CALL(Tissue::create(spec,control,comm),ERR_FUNCERROR);

    // Print message on screen (root processor)
    if (comm == NULL || comm->isRoot())
    {
        // Print message
        cout << "Read triangular mesh from file ";
        cout << control->getMeshfilename() << "\n";
    }

    // Read triangular mesh from file (all processors)
    CALL (readMesh(control->getMeshfilename()),ERR_READERR);

    // Consistency check: check number of points and triangles
    if (nr_points == 0 || nr_triangles == 0)
    {
        // Error: mesh not initialized
        cerr << "ERROR: Mesh not initialized\n";

        // Generate error message
        throw Error (ERR_NOTINITIALIZED);
    }

    // Write multi-level mesh file (root processor)
    if (comm == NULL || comm->isRoot())
    {
        // Print message on screen (root processor)
        cout << "Write multi-level mesh to file ";
        cout << control->getOutputfilename() << MSHEXT << "\n";

        // Write multi-level mesh file (root processor)
        CALL (writeMesh(control->getOutputfilename()),ERR_WRITEERR);
    }

    // Refine mesh when number of levels = 1 and frequency > 1
    if (getNrLevels() == 1 && control->getFrequency() > 1)
    {
        // Refine mesh
        CALL (refineMesh(control->getFrequency()),ERR_FUNCERROR);
    }

    // Set atrial muscle tissue type for nodes
    CALL (spec->setTissueType(ATRIALMUSCLE),ERR_FUNCERROR);

    // Enable ring configuration and initialize processor width and band width
    if (comm != NULL)
    {
        // Compute minimum and maximum x-position of all points
        min_xpos = ((*points)[0])->xpos;
        max_xpos = ((*points)[0])->xpos;
        for (int i = 1; i < nr_points; i++)
        {
            // Update minimum and maximum x-position
            min_xpos = min(min_xpos,((*points)[i])->xpos);
            max_xpos = max(max_xpos,((*points)[i])->xpos);
        }

        // Compute maximum distance between two points of any triangle
        max_distance = 0.0;
        list<Triangle*>::iterator t = triangles->begin();
        while (t != triangles->end())
        {
            // Recover the three points for this triangle
            point1 = (*points)[(*t)->id1];
            point2 = (*points)[(*t)->id2];
            point3 = (*points)[(*t)->id3];

            // Update maximum distance
            max_distance = max(max_distance,distance(point1,point2));
            max_distance = max(max_distance,distance(point2,point3));
            max_distance = max(max_distance,distance(point3,point1));

            // Next triangle
            t++;
        }

        // Enable ring configuration for communication between processors
        comm->enableRing();

        // Determine width of band to be communicated to other processors
        band_width = max_distance + EPSILON;

        // Determine width of piece of tissue simulated by one processor
        proc_width = ((max_xpos - min_xpos) + 2*EPSILON) / comm->getNrProcs();

        // Ensure proc_width > band_width
        while (proc_width <= band_width)
        {
            proc_width *= 2;
        }

        // Try to decrease proc_width for load-balancing
        if (comm->getNrProcs() > 1)
        {
            // Improve load-balancing by decreasing proc_width
            while (proc_width > (MAXNRLEVELS+1-getNrLevels())*2*band_width)
            {
                proc_width /= 2;
            }
        }
        else
        {
            // Only one processor
            band_width = 0.0;
        }

        // Initialize flag for local or remote simulation
        local = false;

        // Create dummy membrane behaviour for remote nodes
        dummymembrane = spec->createMembraneBehaviour();

        // Create dummy mechanical behaviour for remote nodes
        dummymechanics = spec->createMechanicalBehaviour();
    }
    else
    {
        // No communication
        proc_width = 0.0;
        band_width = 0.0;
        local = true;

        // Create dummy mechanical behaviour for nodes at lower levels
        if (getNrLevels() > 1)
        {
            // Create dummy mechanical behaviour
            dummymechanics = spec->createMechanicalBehaviour();
        }
    }

    // Set membrane capacitance
    CALL(setMembraneCapacitance(spec->getMembraneCapacitance()),ERR_FUNCERROR);

    // Create single fiber and add fiber to tissue
    fiber = new Fiber();
    addFiber(fiber);

    // Create hierarchical simulation graph
    for (level = 0; level < getNrLevels(); level++)
    {
        // Refine mesh for lower levels
        if (level > 0)
        {
            // Refine mesh
            CALL (refineMesh(control->getFrequency()),ERR_FUNCERROR);
        }

        // Write geometry of current level to file (root processor)
        if (comm == NULL || comm->isRoot())
        {
            // Construct file name for output geometry file (root processor)
            if (getNrLevels() == 1 && getNrLayers() == 1)
            {
                // Geometry file depends on output mesh file name
                snprintf (c_geometryfilename, MAXNAMLEN, "%s%s", control->getOutputfilename().c_str(), GEOEXT);
            }
            else
            {
                // Geometry file name depends on output mesh file name
                // and level. 
                // Assume number of layers is 1.node->getParent())->getThickness
                snprintf (c_geometryfilename, MAXNAMLEN, "%s-layer0-level%d%s",
                          control->getOutputfilename().c_str(), level, GEOEXT);
                geometryfilename = string(c_geometryfilename);
            }

            // Print message on screen (root processor)
            cout << "Write geometry to file " << geometryfilename << "\n";

            // Write geometry of current level to file (root processor)
            CALL (writeGeometry(geometryfilename),ERR_WRITEERR);
        }

        // Number of edges is at most three times number of triangles
        // Check if number of edges is within range
        if (3 * nr_triangles > MAXNREDGES)
        {
            // ERROR: Too many triangles in mesh
            cerr << "ERROR: Too many triangles in mesh\n";

            // Generate error message
            throw Error (ERR_MAXNREDGES);
        }

        // Destroy storage of pointers to nodes of former level
        if (former != NULL)
        {
            // Destroy vector of nodes
            delete former;
        }

        // Set pointer to storage of pointers to nodes of former level
        former = current;

        // Create storage of pointers to nodes for current level
        current = new vector<Node*>(nr_points);

        // Create nodes for all points in mesh
        for (int i = 0; i < nr_points; i++)
        {
            // Define x, y and z-position for node
            node_xpos = ((*points)[i])->xpos;
            node_ypos = ((*points)[i])->ypos;
            node_zpos = ((*points)[i])->zpos;

            // Define initial node area
            node_area = 0.0;

            // Define node type
            node_type = NODE;

            // Set tissue properties for new node
            CALL (spec->newNode(),ERR_FUNCERROR);

            node_length = spec->getNodeLength(); // n/a
            node_width  = spec->getNodeWidth();  // n/a
	
            // ROEL            
            // level0 nodes get their height in relation to thickness_array
            // non level0 nodes are set later when their parents are available 
            if (level == 0)
            {
                node_thickness = thickness_array[i];
                node_height = spec->getNodeHeight() * node_thickness; 
            }
            else 
            {
                //set default values
                node_thickness = 1.0; 
                node_height = spec->getNodeHeight();
            }
                  
            // Specify initial potentials for new node
            node_mempot = spec->getMemPotRest();
            node_intpot = spec->getIntPotRest();
            node_extpot = spec->getExtPotRest();

            // Specify membrane surface
            memsurface = spec->getMembraneSurface(node_area);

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
            node->setMembraneSurface (memsurface);
            node->setPosition (node_xpos, node_ypos, node_zpos);
            node->setDimensions (node_length, node_width, node_height);
            node->initPotentials (node_mempot, node_intpot, node_extpot);
            node->setType (node_type);

            // Roel
            // Initialize new node thickness
            node->setThickness(node_thickness);

            // Store pointer to node for later use
            (*current)[i] = node;
        }

        // Create edges for all triangles in mesh
        triangle_nr = 0;
        list<Triangle*>::iterator trit = triangles->begin();
        while (trit != triangles->end())
        {
            // Define the three point id's for this triangle
            point_id1 = (*trit)->id1;
            point_id2 = (*trit)->id2;
            point_id3 = (*trit)->id3;

            // Recover the three points for this triangle
            point1 = (*points)[point_id1];
            point2 = (*points)[point_id2];
            point3 = (*points)[point_id3];

            // Recover the three adjacent nodes for this triangle
            node1 = (*current)[point_id1];
            node2 = (*current)[point_id2];
            node3 = (*current)[point_id3];

            // Consistency check
            if (node1 == NULL || node2 == NULL || node3 == NULL)
            {
                // ERROR: Wrong point id's
                cerr << "ERROR: Wrong point id " << point_id1;
                cerr << ", " << point_id2 << " or " << point_id3 << "\n";

                // Generate error message
                throw Error(ERR_FUNCERROR);
            }

            // Determine the distance between two points for each side
            distance1 = distance(point1,point2);
            distance2 = distance(point2,point3);
            distance3 = distance(point3,point1);

            // Determine the length of each edge which equals
            // tan(pi/6) times the distance
            // use tan(pi/6) = 0.57735
            edge_length1 = 0.57735 * distance1;
            edge_length2 = 0.57735 * distance2;
            edge_length3 = 0.57735 * distance3;

            // Consistency check: check the length of each edge
            if (edge_length1 < 0.001 || edge_length2 < 0.001 || 
                edge_length3 < 0.001)
            {
                // Edge length too small: print warning (root processor)
                if (comm == NULL || comm->isRoot())
                {
                    // Print warning message
                    cout << "WARNING: edges of triangle " << triangle_nr;
                    cout << " have length " << edge_length1 << ", ";
                    cout << edge_length2 << " and " << edge_length3 << "\n";
                }

                // Adjust length of each edge
                edge_length1 = 0.001;
                edge_length2 = 0.001;
                edge_length3 = 0.001;

                // Adjust distance for each edge
                distance1 = edge_length1/0.57735;
                distance2 = edge_length2/0.57735;
                distance3 = edge_length3/0.57735;
            }

            // Determine height for the three edges
            // Height is defined as average height of the two adjacent nodes
            edge_height1 = 0.5 * (node1->getHeight() + node2->getHeight());
            edge_height2 = 0.5 * (node2->getHeight() + node3->getHeight());
            edge_height3 = 0.5 * (node3->getHeight() + node1->getHeight());

            // Determine area for the three edges
            edge_area1 = edge_length1 * edge_height1;
            edge_area2 = edge_length2 * edge_height2;
            edge_area3 = edge_length3 * edge_height3;

            // Specify internal conductivity for each edge
            edge_int_conduct1 = spec->getLongIntConduct(edge_area1,distance1);
            edge_int_conduct2 = spec->getLongIntConduct(edge_area2,distance2);
            edge_int_conduct3 = spec->getLongIntConduct(edge_area3,distance3);

            // Specify external conductivity for each edge
            edge_ext_conduct1 = spec->getLongExtConduct(edge_area1,distance1);
            edge_ext_conduct2 = spec->getLongExtConduct(edge_area2,distance2);
            edge_ext_conduct3 = spec->getLongExtConduct(edge_area3,distance3);

            // Create three new edges in longitudinal direction
            edge1 = new StretchEdge();
            edge2 = new StretchEdge();
            edge3 = new StretchEdge();
            edge1->setLongitudinal();
            edge2->setLongitudinal();
            edge3->setLongitudinal();
            edge1->setIntConduct(edge_int_conduct1);
            edge2->setIntConduct(edge_int_conduct2);
            edge3->setIntConduct(edge_int_conduct3);
            edge1->setExtConduct(edge_ext_conduct1);
            edge2->setExtConduct(edge_ext_conduct2);
            edge3->setExtConduct(edge_ext_conduct3);

            // Connect node1 and node2 by edge1 if nodes are not adjacent
            if (!(node1->isAdjacent(node2)))
            {
                // Connect node1 and node2 by edge1
                node1->addAdjacent(edge1,node2);
                node2->addAdjacent(edge1,node1);

                // Add edge1 to tissue in longitudinal direction
                CALL(addLongitudinalEdge(edge1,level),ERR_FUNCERROR);
            }
            else
            {
                // Destroy edge1
                delete edge1;
            }

            // Connect node2 and node3 by edge2 if nodes are not adjacent
            if (!(node2->isAdjacent(node3)))
            {
                // Connect node2 and node3 by edge2
                node2->addAdjacent(edge2,node3);
                node3->addAdjacent(edge2,node2);

                // Add edge2 to tissue in longitudinal direction
                CALL(addLongitudinalEdge(edge2,level),ERR_FUNCERROR);
            }
            else
            {
                // Destroy edge2
                delete edge2;
            }

            // Connect node3 and node1 by edge3 if nodes are not adjacent
            if (!(node3->isAdjacent(node1)))
            {
                // Connect node3 and node1 by edge3
                node3->addAdjacent(edge3,node1);
                node1->addAdjacent(edge3,node3);

                // Add edge3 to tissue in longitudinal direction
                CALL(addLongitudinalEdge(edge3,level),ERR_FUNCERROR);
            }
            else
            {
                // Destroy edge3
                delete edge3;
            }

            // Compute area of tissue between three points of the triangle
            triangle_area = area(point1,point2,point3);

            // Compute one third of membrane surface belonging to the triangle
            memsurface = spec->getMembraneSurface(triangle_area) / 3.0;

            // Update membrane surface for the three nodes
            node1->setMembraneSurface(node1->getMembraneSurface()+memsurface);
            node2->setMembraneSurface(node2->getMembraneSurface()+memsurface);
            node3->setMembraneSurface(node3->getMembraneSurface()+memsurface);

            
            // Add lower level nodes as child node to compound nodes
            if (level > 0)
            {
                // Initially no parent node defined
                parent_node = NULL;

                // Determine smallest id of the three points of the triangle
                smallest_point_id = min(min(point_id1,point_id2),point_id3);

                // Choose smallest point id to recover parent node
                if (smallest_point_id < (int) former->size())
                {
                    // Recover pointer to parent node
                    parent_node = (CompoundNode *) (*former)[smallest_point_id];
                }

                // Add the nodes as child node to compound node
                if (parent_node != NULL)
                {
                    // Set parent for node1
                    if (node1->getParent() == NULL)
                    {
                        // Add node1 as child node to compound node
                        parent_node->addChildNode(node1);

                        // Determine whether node1 is center child node
                        if (point_id1 < (int) former->size())
                        {
                            // Set pointer to center child node
                            parent_node->setCenterChildNode(node1);
                        }
                    }

                    // Set parent for node2
                    if (node2->getParent() == NULL)
                    {
                        // Add node2 as child node to compound node
                        parent_node->addChildNode(node2);

                        // Determine whether node2 is center child node
                        if (point_id2 < (int) former->size())
                        {
                            // Set pointer to center child node
                            parent_node->setCenterChildNode(node2);
                        }
                    }

                    // Set parent for node3
                    if (node3->getParent() == NULL)
                    {
                        // Add node3 as child node to compound node
                        parent_node->addChildNode(node3);

                        // Determine whether node3 is center child node
                        if (point_id3 < (int) former->size())
                        {
                            // Set pointer to center child node
                            parent_node->setCenterChildNode(node3);
                        }
                    }
                }
            }

            // Next triangle in mesh
            trit++;
            triangle_nr++;
        }

        // Some nodes on level > 0 may not have a parent
        // These nodes will get the parent from one of the adjacent nodes
        if (level > 0)
        {
            // Prevent infinite loop:
            // Number of loops should not exceed frequency
            count_nrloops = 0;

            // Continue till all nodes have a parent node
            do 
            {
                // Count number of loops
                count_nrloops++;

                // Count number of nodes without a parent
                count_noparent = 0;

                // Check all nodes on current level
                for (int i = 0; i < (int) current->size(); i++)
                {
                    // Set pointer to current node
                    node = (*current)[i];

                    // Check whether current node has parent
                    if (node->getParent() == NULL)
                    {
                        // Count number of nodes without a parent
                        count_noparent++;

                        // Recover parent node from one of the adjacent nodes
                        parent_node = NULL;
                        list<Node*>::iterator n;
                        n = node->getAdjacentNodes()->begin();
                        while (n != node->getAdjacentNodes()->end() &&
                               parent_node == NULL)
                        {
                            // Recover parent node from adjacent node
                            parent_node = (*n)->getParent();

                            // Next adjacent node in list
                            n++;
                        }

                        // Set parent-child relation when parent node found
                        if (parent_node != NULL)
                        {
                            // Add node as child node to compound node
                            parent_node->addChildNode(node);
                        }
                    }
                }
            } while (count_noparent > 0 && 
                     count_nrloops < control->getFrequency());

            // Print warning message when at least one node has no parent
            if (count_noparent > 0)
            {
                // Print warning message
                cerr << "WARNING: " << count_noparent << " nodes without ";
                cerr << "parent on level " << level << "!\n";
            }
        } // if (level > 0)

        // Compute maximum allowed time step for current level (milliseconds)
        // Lowest level will have maximum allowed time step 0.01 ms
        // Each level the maximum allowed time step increases factor frequency
        deltaTmaximum = 0.001 * SMALLTIMESTEP * 
            std::pow((double)control->getFrequency(),
                     (double)((getNrLevels()-1)-level));

        // Count number of nodes for which membrane surface changes
        nr_changed_memsurface = 0;

        // Set maximum time step and adjust membrane surface if necessary
        // Create membrane behaviour and distribute nodes of processor network
        // Add node to tissue
        for (int i = 0; i < nr_points; i++)
        {
            double thickness;
            
            // Recover pointer to node
            node = (*current)[i];

            // Set maximum allowed time step
            node->setDeltaTmax(deltaTmaximum);

            // DEBUG ROEL TO DO
            // Update thickness and height 
            if (level > 0) 
            {
                thickness = (node->getParent())->getThickness();
                node->setThickness(thickness);
                node->setHeight(node->getHeight() * thickness);     
 
                // Update membrane surface for thickness
                old_memsurface = node->getMembraneSurface();
                thickness = node->getThickness();
                node->setMembraneSurface(old_memsurface * thickness);

                // Adjust membrane surface if necessary
                node->adjustMembraneSurface();

                // Count number of nodes for which membrane surface changes
                if (node->getMembraneSurface() != old_memsurface)
                {
                    // Membrane surface was changed for this node
                    nr_changed_memsurface++;
                }
            }
            else
            {
                // Update membrane surface for thickness
                old_memsurface = node->getMembraneSurface();
                thickness = node->getThickness();
                node->setMembraneSurface(old_memsurface * thickness);
            }
            

            // Distribute nodes over processor network
            if (comm != NULL)
            {
                // Recover x-position of node
                node_xpos = ((*points)[i])->xpos;

                // Distinguish between upper level and lower levels
                if (level == 0)
                {
                    // Determine processor id depending on x-position
                    procid = (int) 
                    (ceil(((node_xpos - min_xpos) + EPSILON) / proc_width) - 1);

                    // Determine whether next processor should be subscribed
                    nextprocid = (int)
                    (ceil(((node_xpos + band_width - min_xpos)
                           + EPSILON) / proc_width) - 1);
                    if (nextprocid > procid)
                    {
                        // Subscribe next processor to this node
                        node->subscribeProc(NEXTPROC);
                    }

                    // Determine whether prev processor should be subscribed
                    prevprocid = (int)
                    (ceil(((node_xpos - band_width - min_xpos)
                           + EPSILON) / proc_width) - 1);
                    if (prevprocid < procid)
                    {
                        // Subscribe previous processor to this node
                        node->subscribeProc(PREVPROC);
                    }

                    // Ensure 0 <= procid < number of processors
                    procid = procid % comm->getNrProcs();
                }
                else // lower level in hierarchical simulation graph
                {
                    // Use same processor id as parent node
                    procid = (node->getParent())->getProcId();

                    // Determine whether next processor should be subscribed
                    if ((node->getParent())->isSubscribed(NEXTPROC))
                    {
                        // Subscribe next processor to this node
                        node->subscribeProc(NEXTPROC);
                    }

                    // Determine whether prev processor should be subscribed
                    if ((node->getParent())->isSubscribed(PREVPROC))
                    {
                        // Subscribe previous processor to this node
                        node->subscribeProc(PREVPROC);
                    }
                }

                // Consistency check: 0 <= procid < number of processors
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
            }

            // Create new membrane and mechanical behaviour for local nodes
            if (local)
            {
                // Create membrane behaviour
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
                node->setMembrane (membrane);

                // Create mechanical behaviour for nodes on level 0
                if (level == 0)
                {
                    // Create mechanical behaviour
                    mechanics = spec->createMechanicalBehaviour();

                    // Roel
                    // Set thickness and stiffness
                    // local thickness and stiffness
                    mechanics->setThicknessAndStiffness(thickness_array[i],
                                                        stiffness_array[i]);
                    
                    // Connect mechanical behaviour to node
                    node->setMechanics (mechanics);
                }
                else // level > 0
                {
                    // Set dummy mechanical behaviour for level > 0
                    node->setMechanics (dummymechanics);
                }
            }
            else // not local
            {
                // Set dummy membrane behaviour for remote node
                node->setMembrane (dummymembrane);

                // Set dummy mechanical behaviour for remote node
                node->setMechanics (dummymechanics);
            }

            // Add new node to tissue
            // DEBUG TO DO: Support multiple layers
            // Assume layer = 0
            CALL (addNode(node,local,0,level),ERR_FUNCERROR);

            // Overrule identification number given by method addNode()
            node->setId((NodeId) i);

            // Add nodes on level 0 to fiber
            if (level == 0)
            {
                // Add new node to fiber
                fiber->addNode(node);
            }
        }

        // Print warning message when membrane surface is changed 
        // for some nodes
        if (nr_changed_memsurface > 0)
        {
            // Root processor prints warning message
            if (comm == NULL || comm->isRoot())
            {
                cerr << "WARNING: Membrane surface of ";
                cerr << nr_changed_memsurface;
                cerr << " nodes was changed on level " << level << "\n";
            }
        }
        
        if (level > 0)
        {
            //Adjust edges between nodes depending on thickness of nodes
            for (int i = 0; i < nr_points; i++)
            { 
                // Recover pointer to node
                node = (*current)[i];

                double thi;
                double external, internal;
                NodeId id1, id2;

                list<Edge*>::iterator ed = node->getAdjacentEdges()->begin();
                list<Node*>::iterator no = node->getAdjacentNodes()->begin();
                while (no != node->getAdjacentNodes()->end())
                {
                    // get the id of the adjacent node
                    id1 = (*no)->getId();

                    // get the id of the current node
                    id2 = node->getId();

                    // compare the adjacent node id with the current node id
                    if (id1 > id2)
                    {
                        // set the thickness to the average of the thickness
                        // of the  two nodes
                        thi = (node->getThickness() + (*no)->getThickness())/2;

                        // get the corresponding edge conductance (internal
                        // and external)
                        external = (*ed)->getExtConduct();
                        internal = (*ed)->getIntConduct();

                        // scale the conductance depending on thickness
                        (*ed)->scaleIntConduct(thi);
                        (*ed)->scaleExtConduct(thi);
                    }

                    // next adjacent node
                    ed++;
                    no++;
                }
            } // for nr_points
        }
    } // for level
}


// Method to read triangular mesh from file
void TriangularTissue::readMesh (string inputmesh)
{
    // Variable declarations
    Scanner  *scanner;               // Scanner
    Point    *point;                 // Point
    Triangle *triangle;              // Triangle
    int       nr_points_file;        // Number of points in file
    int       point_id;              // Point id read from file
    double    xpos, ypos, zpos;      // x, y and z-position read from file
    int       nr_triangles_file;     // Number of triangles in file
    int       triangle_id;           // Triangle id read from file
    int       id1, id2, id3;         // Point numbers read from file
    double    triangle_area;         // Triangle area
    double 	  in;	                 // thickness and stiffness

    // Destroy vector of points
    if (points != NULL)
    {
        destroyPoints();
    }

    // Destroy list of triangles
    if (triangles != NULL)
    {
        destroyTriangles();
    }

    // Create vector of points
    points = new vector<Point*>(MAXNRNODES);
    nr_points = 0;

    // Create list of triangles
    triangles = new list<Triangle*>();
    nr_triangles = 0;

    // Open triangular mesh file and initialize scanner
    scanner = new Scanner();
    CALL (scanner->openFile(inputmesh),ERR_OPENERR);

    // Read number of points from triangular mesh file
    nr_points_file = scanner->expectInt();

    // Check if number of nodes is within range
    if (nr_points_file > MAXNRNODES)
    {
        // ERROR: Too many points in triangular mesh file
        cerr << "ERROR: Too many points in triangular mesh file ";
        cerr << inputmesh << "\n";

        // Close triangular mesh file
        scanner->closeFile();
        delete scanner;
        scanner = NULL;

        // Generate error message
        throw Error (ERR_MAXNRNODES);
    }

    // Read points from file
    for (int i = 0; i < nr_points_file; i++)
    {
        // Read point id from file
        point_id = scanner->expectInt();

        // Read x, y and z-position of point from file
        // Note the order of the co-ordinates in the input file
        ypos = -scanner->expectDouble();
        xpos = scanner->expectDouble();
        zpos = scanner->expectDouble();

        // Convert x, y and z-position to cm
        xpos *= 100;
        ypos *= 100;
        zpos *= 100;

        // Check point id read from file
        if (point_id != i+1)
        {
            // ERROR: Wrong point identifation number
            cerr << "ERROR: Wrong point identification at line ";
            cerr << scanner->getCurLine() << "\n";

            // Close triangular mesh file
            scanner->closeFile();
            delete scanner;
            scanner = NULL;

            // Generate error message
            throw Error (ERR_READERR);
        }

        // Create new point
        point = new Point();
        point->xpos = xpos;
        point->ypos = ypos;
        point->zpos = zpos;

        // Add point to vector of points
        (*points)[nr_points] = point;

        // Update number of points
        nr_points++;
    }

    // Read number of triangles from file
    nr_triangles_file = scanner->expectInt();

    // Number of edges is at most three times number of triangles
    // Check if number of edges is within range
    if (3 * nr_triangles_file > MAXNREDGES)
    {
        // ERROR: Too many triangles in file
        cerr << "ERROR: Too many triangles in file ";
        cerr << inputmesh << "\n";

        // Close triangular mesh file
        scanner->closeFile();
        delete scanner;
        scanner = NULL;

        // Generate error message
        throw Error (ERR_MAXNREDGES);
    }

    // Read triangles from file
    for (int i = 0; i < nr_triangles_file; i++)
    {
        // Read triangle id and three point id's from file
        triangle_id = scanner->expectInt();
        id1         = scanner->expectInt() - 1;
        id2         = scanner->expectInt() - 1;
        id3         = scanner->expectInt() - 1;

        // Check triangle id read from file
        if (triangle_id != i+1)
        {
            // ERROR: Wrong triangle identifation number
            cerr << "ERROR: Wrong triangle identification at line ";
            cerr << scanner->getCurLine() << "\n";
            cerr << "       Triangle identification ";
            cerr << triangle_id << " expected\n";

            // Close triangular mesh file
            scanner->closeFile();
            delete scanner;
            scanner = NULL;

            // Generate error message
            throw Error (ERR_READERR);
        }

        // Compute area of new triangle
        triangle_area = area((*points)[id1],(*points)[id2],(*points)[id3]);

        // Add triangle only when area is positive
        if (triangle_area > MINTRIANGLEAREA)
        { 
            // Create new triangle
            triangle = new Triangle();
            triangle->id1 = id1;
            triangle->id2 = id2;
            triangle->id3 = id3;

            // Add triangle to list of triangles
            triangles->insert(triangles->end(),triangle);

            // Update number of triangles
            nr_triangles++;
        }
        else
        {
            // Print warning message
            cerr << "WARNING: skipping triangle " << triangle_id;
            cerr << " with points " << id1 << " " << id2 << " " << id3;
            cerr << " and area " << triangle_area << "\n";
        }
    }

    // initialize arrays as number of points are now known
    thickness_array = new double[nr_points_file];
    stiffness_array = new double[nr_points_file];

    // Read thickness from file
    for (int i = 0; i < nr_points_file; i++)
    {
        in = scanner->expectDouble();
 
        if (in < MINTHICKNESS) 
        {
            /*
            // ERROR: Wrong thickness value
	        cerr << "ERROR: Wrong thickness value at line ";
	        cerr << scanner->getCurLine() << "\n";

	        // Close triangular mesh file
	        scanner->closeFile();
	        delete scanner;
	        scanner = NULL;

	        // Generate error message
	        throw Error (ERR_READERR);
            */
            thickness_array[i] = 1.0;
        }
        else thickness_array[i] = in;
    }

    // DEBUG: stiffness is equal to one
    for (int i = 0; i < nr_points_file; i++)
    {
        stiffness_array[i] = 1.0;
    }

    /* DEBUG LEAVE OUT
    // Read stiffness from file
    for (int i = 0; i < nr_points_file; i++)
    {
        in = scanner->expectDouble();
        
        if (in < MINSTIFFNESS) 
        {
            // ERROR: Wrong stiffness value
	        cerr << "ERROR: Wrong stiffness value at line ";
	        cerr << scanner->getCurLine() << "\n";

	        // Close triangular mesh file
	        scanner->closeFile();
	        delete scanner;
	        scanner = NULL;

	        // Generate error message
	        throw Error (ERR_READERR);
            stiffness_array[i] = 1.0;
        }
        else stiffness_array[i] = in;
    }
    */

    // Close triangular mesh file
    scanner->closeFile();

    // Destroy scanner
    delete scanner;
    scanner = NULL;
}


// Method to write multi-level mesh file
void TriangularTissue::writeMesh (string outputmesh)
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

// Method to write geometry to file
void TriangularTissue::writeGeometry (string geometryfilename)
{
    // Variable declarations
    ofstream *geofile;                  // File pointer to geometry file
    Point    *point1, *point2, *point3; // Points of triangle
    int       id1, id2, id3;            // Point ids of triangle
    double    xpos, ypos, zpos;         // x, y and z-position of point
    double    triangle_area;            // Area of triangle
    double    total_area;               // Total area of triangles
    double    total_square_area;        // Total squared area of triangles
    double    min_area, max_area;       // Minimum and maximum area of triangle
    double    aver_area;                // Average area of triangles
    double    var_area;                 // Variance of areas of triangles
    double    dist1, dist2, dist3;      // Distances between points of triangle
    int       nr_distances;             // Number of distances between points
    double    total_dist;               // Sum of all distances between points
    double    total_square_dist;        // Sum of all squares of distances
    double    min_dist, max_dist;       // Minimum and maximum distance
    double    aver_dist;                // Average distance between points
    double    var_dist;                 // Variance of distances between points
    time_t    timestamp;                // Date and time
    char      datetime[MAXNAMLEN];      // String to store date and time

    // Consistency check
    if (points == NULL || nr_points == 0)
    {
         // ERROR: No points defined in mesh
         cerr << "ERROR: No points defined in mesh\n";

         // Generate error message
         throw Error (ERR_WRITEERR);
    }

    // Consistency check
    if (triangles == NULL || nr_triangles == 0)
    {
         // ERROR: No triangles defined in mesh
         cerr << "ERROR: No triangles defined in mesh\n";

         // Generate error message
         throw Error (ERR_WRITEERR);
    }

    // Initialize statistics on triangle areas
    total_area        = 0.0;
    total_square_area = 0.0;
    min_area          = 100000.0;   // Infinity
    max_area          = -100000.0;  // -Infinity

    // Initialize statistics on distances between points
    nr_distances      = 0;
    total_dist        = 0.0;
    total_square_dist = 0.0;
    min_dist          = 100000.0;   // Infinity
    max_dist          = -100000.0;  // -Infinity

    // Compute statistics
    list<Triangle*>::iterator t = triangles->begin();
    while (t != triangles->end())
    {
        // Define point ids of triangle
        id1 = (*t)->id1;
        id2 = (*t)->id2;
        id3 = (*t)->id3;

        // Recover the three points for this triangle
        point1 = (*points)[id1];
        point2 = (*points)[id2];
        point3 = (*points)[id3];

        // Compute area spanned by the three points of the triangle
        triangle_area = area(point1,point2,point3);

        // Update statistics for area
        total_area        += triangle_area;
        total_square_area += triangle_area * triangle_area;
        min_area           = min(min_area,triangle_area);
        max_area           = max(max_area,triangle_area);

        // Compute the distance between two points for each side
        dist1 = distance(point1,point2);
        dist2 = distance(point2,point3);
        dist3 = distance(point3,point1);

        // Update minimum distance
        min_dist = min(min_dist,dist1);
        min_dist = min(min_dist,dist2);
        min_dist = min(min_dist,dist3);

        // Update maximum distance
        max_dist = max(max_dist,dist1);
        max_dist = max(max_dist,dist2);
        max_dist = max(max_dist,dist3);

        // Update sum of distances and sum of squares of distances
        // Note that many distances contribute twice to these sums!!
        total_dist        += dist1 + dist2 + dist3;
        total_square_dist += dist1*dist1 + dist2*dist2 + dist3*dist3;

        // Update number of distances
        nr_distances += 3;

        // Next triangle
        t++;
    }

    // Compute average area and variance area of triangles
    aver_area = total_area / nr_triangles;
    var_area  = sqrt(total_square_area/nr_triangles - aver_area*aver_area);

    // Compute average distance and variance of distances
    aver_dist = total_dist / nr_distances;
    var_dist  = sqrt(total_square_dist/nr_distances - aver_dist*aver_dist);

    // Open geometry file to write
    geofile = NULL;
    geofile = new ofstream(geometryfilename.c_str());
    if (geofile == NULL)
    {
        // ERROR: cannot open file
        cerr << "ERROR: Cannot open file " << geometryfilename << "\n";

        // Generate error message
        throw Error (ERR_OPENERR);
    }

    // Set precision for geometry file
    geofile->precision(PRECISION);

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
    *geofile << "% Geometry file: " << geometryfilename << "\n";
    *geofile << "% Created by CardioSimulator\n";
    *geofile << "% " << datetime << "\n";

    // Write statistics to file
    *geofile << "% Statistics:\n";
    *geofile << "% Number of points       : " << nr_points << "\n";
    *geofile << "% Number of triangles    : " << nr_triangles << "\n";
    *geofile << "% Total triangle area    : " << total_area << "\n";
    *geofile << "% Minimum triangle area  : " << min_area << "\n";
    *geofile << "% Maximum triangle area  : " << max_area << "\n";
    *geofile << "% Average triangle area  : " << aver_area << "\n";
    *geofile << "% Variance triangle area : " << var_area << "\n";
    *geofile << "% Minimum distance       : " << min_dist << "\n";
    *geofile << "% Maximum distance       : " << max_dist << "\n";
    *geofile << "% Average distance       : " << aver_dist << "\n";
    *geofile << "% Variance distance      : " << var_dist << "\n";
    *geofile << "%\n";

    // Write header of mesh section to geometry file
    *geofile << "mesh [\n";

    // Write header of points section to geometry file
    *geofile << "\tpoints [\n";

    // Write x, y and z-position of each point to geometry file
    for (int i = 0; i < nr_points; i++)
    {
        // Define x, y and z-position of point
        xpos = ((*points)[i])->xpos;
        ypos = ((*points)[i])->ypos;
        zpos = ((*points)[i])->zpos;

        // Write x, y and z-position to geometry file
        if (i != nr_points-1)
        {
            // Comma after the coordinates of all but last point
            *geofile << "\t\t" << xpos << " " << ypos << " ";
            *geofile << zpos << ",\n";
        }
        else
        {
            // No comma after the coordinates of the last point
            *geofile << "\t\t" << xpos << " " << ypos << " ";
            *geofile << zpos << "\n";

            // Close points section
            *geofile << "\t]\n";
        }
    }

    // Write header of polygons section to geometry file
    *geofile << "\tpolygons [\n";

    // Write node ids of each triangle to geometry file
    int count = 0;
    list<Triangle*>::iterator trit = triangles->begin();
    while (trit != triangles->end())
    {
        // Define point ids of triangle
        id1 = (*trit)->id1;
        id2 = (*trit)->id2;
        id3 = (*trit)->id3;
        
        // Write triangle as a polygon to geometry file
        if (count != nr_triangles-1)
        {
            // Comma after the points of all but last triangle
            *geofile << "\t\t" << id1 << " " << id2 << " ";
            *geofile << id3 << ",\n";
        }
        else
        {
            // No comma after the points of the last triangle
            *geofile << "\t\t" << id1 << " " << id2 << " ";
            *geofile << id3 << "\n";

            // Close polygons section
            *geofile << "\t]\n";

            // Close mesh section
            *geofile << "]\n";
        }

        // Next triangle in list
        count++;
        trit++;
    }

    // Close geometry file
    if (geofile != NULL)
    {
        geofile->close();
        geofile = NULL;
    }
}


// Method to refine triangular mesh
void TriangularTissue::refineMesh (int freq)
{
    // Variable declarations
    Point    *p, *q, *r;          // Corner points of triangle
    int       idp, idq, idr;      // Corner point ids for p, q and r
    double    cp, cq, cr;         // Weights of points p, q and r
    Point    *point;              // New point
    double    xpos, ypos, zpos;   // Coordinates for new point
    Triangle *triangle;           // New triangle
    int       nr_ref_triangles;   // Number of triangles in refined mesh
    int       old_nr_points;      // Number of points in original mesh
    bool      from_p_to_q;        // Border points from p to q already exist
    bool      from_p_to_r;        // Border points from p to r already exist
    bool      from_q_to_r;        // Border points from q to r already exist
    double    triangle_area;      // Area of triangle (consistency check)

    // Consistency check
    if (points == NULL || nr_points == 0)
    {
         // ERROR: No points defined in mesh
         cerr << "ERROR: No points defined in mesh\n";

         // Generate error message
         throw Error (ERR_WRITEERR);
    }

    // Consistency check
    if (triangles == NULL || nr_triangles == 0)
    {
         // ERROR: No triangles defined in mesh
         cerr << "ERROR: No triangles defined in mesh\n";

         // Generate error message
         throw Error (ERR_WRITEERR);
    }

    // Store number of points in original mesh
    old_nr_points = nr_points;

    // Create datastructure for border point ids
    vector< list< list<int>* >* > *borderpoint_ids;
    borderpoint_ids = new vector< list< list<int>* >* >(nr_points);

    // Initialize datastructure for border point ids
    for (int i = 0; i < nr_points; i++)
    {
        // Initially no lists of border points in datastructure
        (*borderpoint_ids)[i] = NULL;
    }

    // Create list of triangles for refined mesh
    list<Triangle*> *ref_triangles;
    ref_triangles = new list<Triangle*>();
    nr_ref_triangles = 0;

    // Create 2D vector of points for refined triangles
    vector< vector<Point*> > *ref_points;
    ref_points = new vector< vector<Point*> > (freq + 1,
                             vector<Point*>(freq + 1));

    // Create 2D vector of point ids for refined triangles
    vector< vector<int> > *ref_point_ids;
    ref_point_ids = new vector< vector<int> > (freq + 1,
                                vector<int>(freq + 1));

    // Refine all triangles
    list<Triangle*>::iterator trit = triangles->begin();
    while (trit != triangles->end())
    {
        // Initialize 2D vectors of refined points and point ids
        for (int i = 0; i < freq + 1; i++)
        {
            for (int j = 0; j < freq + 1; j++)
            {
                (*ref_points)[i][j] = NULL;
                (*ref_point_ids)[i][j] = NOTDEFINED;
            }
        }

        // Define corner point ids for p, q and r
        idp = (*trit)->id1;
        idq = (*trit)->id2;
        idr = (*trit)->id3;

        // Define corner points p, q and r
        p = (*points)[idp];
        q = (*points)[idq];
        r = (*points)[idr];

        // Set corner points for triangle
        (*ref_points)[0][0]    = p;
        (*ref_points)[0][freq] = q;
        (*ref_points)[freq][0] = r;

        // Set corner point ids for triangle
        (*ref_point_ids)[0][0]    = idp;
        (*ref_point_ids)[0][freq] = idq;
        (*ref_point_ids)[freq][0] = idr;

        // Flags to indicate whether lists border points already exist
        from_p_to_q = false;
        from_p_to_r = false;
        from_q_to_r = false;

        // Check whether border points from p to q already exist
        if ((*borderpoint_ids)[idp] != NULL)
        {
            list< list<int>* >::iterator from_p = 
                ((*borderpoint_ids)[idp])->begin();
            while (from_p != ((*borderpoint_ids)[idp])->end())
            {
                // Check all lists of border point ids from p
                list<int>::iterator idlist = (*from_p)->begin();
                if (idlist != (*from_p)->end())
                {
                    // Check whether current id list is the list from p to q
                    if (*idlist == idq)
                    {
                        // List from p to q already exists
                        from_p_to_q = true;

                        // Set border points from p to q in 2D vectors
                        idlist++;
                        int bpq_index = 1;
                        while (idlist != (*from_p)->end() && bpq_index < freq)
                        {
                            // Set border points in 2D vectors
                            (*ref_point_ids)[0][bpq_index] = *idlist;
                            (*ref_points)[0][bpq_index] = (*points)[*idlist];
                            bpq_index++;
                            idlist++;
                        }
                    }
                }
                from_p++;
            }
        }

        // Check whether border points from p to r already exist
        if ((*borderpoint_ids)[idp] != NULL)
        {
            list< list<int>* >::iterator from_p = 
                ((*borderpoint_ids)[idp])->begin();
            while (from_p != ((*borderpoint_ids)[idp])->end())
            {
                // Check all lists of border point ids from p
                list<int>::iterator idlist = (*from_p)->begin();
                if (idlist != (*from_p)->end())
                {
                    // Check whether current id list is the list from p to r
                    if (*idlist == idr)
                    {
                        // List from p to r already exists
                        from_p_to_r = true;

                        // Set border points from p to r in 2D vectors
                        idlist++;
                        int bpr_index = 1;
                        while (idlist != (*from_p)->end() && bpr_index < freq)
                        {
                            // Set border points in 2D vectors
                            (*ref_point_ids)[bpr_index][0] = *idlist;
                            (*ref_points)[bpr_index][0] = (*points)[*idlist];
                            bpr_index++;
                            idlist++;
                        }
                    }
                }
                from_p++;
            }
        }

        // Check whether border points from q to r already exist
        if ((*borderpoint_ids)[idq] != NULL)
        {
            list< list<int>* >::iterator from_q = 
                ((*borderpoint_ids)[idq])->begin();
            while (from_q != ((*borderpoint_ids)[idq])->end())
            {
                // Check all lists of border point ids from q
                list<int>::iterator idlist = (*from_q)->begin();
                if (idlist != (*from_q)->end())
                {
                    // Check whether current id list is the list from q to r
                    if (*idlist == idr)
                    {
                        // List from q to r already exists
                        from_q_to_r = true;

                        // Set border points from q to r in 2D vectors
                        idlist++;
                        int bqr_index = 1;
                        while (idlist != (*from_q)->end() && bqr_index < freq)
                        {
                            // Set border points in 2D vectors
                            (*ref_point_ids)[bqr_index][freq-bqr_index] =
                                *idlist;
                            (*ref_points)[bqr_index][freq-bqr_index] = 
                                (*points)[*idlist];
                            bqr_index++;
                            idlist++;
                        }
                    }
                }
                from_q++;
            }
        }

        // Create new points for refined triangle
        for (int i = 0; i < freq + 1; i++)
        {
            for (int j = 0; j < freq + 1 - i; j++)
            {
                // Check whether point is already defined
                if ((*ref_point_ids)[i][j] == NOTDEFINED)
                {
                    // Determine weights
                    cp = (freq - static_cast<double>(i) -
                          static_cast<double>(j)) / static_cast<double>(freq);
                    cq = static_cast<double>(j) / static_cast<double>(freq);
                    cr = static_cast<double>(i) / static_cast<double>(freq);

                    // Compute coordinates for new point
                    xpos = (cp * p->xpos) + (cq * q->xpos) + (cr * r->xpos);
                    ypos = (cp * p->ypos) + (cq * q->ypos) + (cr * r->ypos);
                    zpos = (cp * p->zpos) + (cq * q->zpos) + (cr * r->zpos);

                    // Create new point
                    point = new Point();
                    point->xpos = xpos;
                    point->ypos = ypos;
                    point->zpos = zpos;

                    // Range check
                    if (nr_points < (int) points->size())
                    {
                        // Add point to vector of points
                        (*points)[nr_points] = point;

                        // Set point in 2D vectors of refined points and ids
                        (*ref_points)[i][j] = point;
                        (*ref_point_ids)[i][j] = nr_points;

                        // Update number of points
                        nr_points++;
                    }
                    else
                    {
                        // ERROR: Maximum number of points reached
                        cerr << "Maximum number of points reached\n";

                        // Generate error message
                        throw Error (ERR_MAXNRNODES);
                    }
                }
            }
        }

        // Update border points from p to q
        if (!from_p_to_q)
        {
            // Create list of point ids from p to q
            list<int> *newlist_pq;
            newlist_pq = new list<int>();
            newlist_pq->insert(newlist_pq->end(),idq);
            for (int i = 1; i < freq; i++)
            {
                newlist_pq->insert(newlist_pq->end(),(*ref_point_ids)[0][i]);
            }

            // Check whether list of lists of border points exists for p
            if ((*borderpoint_ids)[idp] == NULL)
            {
                // Create list of lists of border points for p
                (*borderpoint_ids)[idp] = new list< list<int>* >();
            }

            // Store list of point ids from p to q
            ((*borderpoint_ids)[idp])->insert(((*borderpoint_ids)[idp])->end(),
                                              newlist_pq);

            // Create list of point ids from q to p
            list<int> *newlist_qp;
            newlist_qp = new list<int>();
            newlist_qp->insert(newlist_qp->end(),idp);
            for (int i = 1; i < freq; i++)
            {
                newlist_qp->insert(newlist_qp->end(),
                                   (*ref_point_ids)[0][freq-i]);
            }

            // Check whether list of lists of border points exists for q
            if ((*borderpoint_ids)[idq] == NULL)
            {
                // Create list of lists of border points for q
                (*borderpoint_ids)[idq] = new list< list<int>* >();
            }

            // Store list of point ids from q to p
            ((*borderpoint_ids)[idq])->insert(((*borderpoint_ids)[idq])->end(),
                                              newlist_qp);
        }

        // Update border points from p to r
        if (!from_p_to_r)
        {
            // Create list of point ids from p to r
            list<int> *newlist_pr;
            newlist_pr = new list<int>();
            newlist_pr->insert(newlist_pr->end(),idr);
            for (int i = 1; i < freq; i++)
            {
                newlist_pr->insert(newlist_pr->end(),(*ref_point_ids)[i][0]);
            }

            // Check whether list of lists of border points exists for p
            if ((*borderpoint_ids)[idp] == NULL)
            {
                // Create list of lists of border points for p
                (*borderpoint_ids)[idp] = new list< list<int>* >();
            }

            // Store list of point ids from p to r
            ((*borderpoint_ids)[idp])->insert(((*borderpoint_ids)[idp])->end(),
                                              newlist_pr);

            // Create list of point ids from r to p
            list<int> *newlist_rp;
            newlist_rp = new list<int>();
            newlist_rp->insert(newlist_rp->end(),idp);
            for (int i = 1; i < freq; i++)
            {
                newlist_rp->insert(newlist_rp->end(),
                                   (*ref_point_ids)[freq-i][0]);
            }

            // Check whether list of lists of border points exists for r
            if ((*borderpoint_ids)[idr] == NULL)
            {
                // Create list of lists of border points for r
                (*borderpoint_ids)[idr] = new list< list<int>* >();
            }

            // Store list of point ids from r to p
            ((*borderpoint_ids)[idr])->insert(((*borderpoint_ids)[idr])->end(),
                                              newlist_rp);
        }

        // Update border points from q to r
        if (!from_q_to_r)
        {
            // Create list of point ids from q to r
            list<int> *newlist_qr;
            newlist_qr = new list<int>();
            newlist_qr->insert(newlist_qr->end(),idr);
            for (int i = 1; i < freq; i++)
            {
                newlist_qr->insert(newlist_qr->end(),
                                   (*ref_point_ids)[i][freq-i]);
            }

            // Check whether list of lists of border points exists for q
            if ((*borderpoint_ids)[idq] == NULL)
            {
                // Create list of lists of border points for q
                (*borderpoint_ids)[idq] = new list< list<int>* >();
            }

            // Store list of point ids from q to r
            ((*borderpoint_ids)[idq])->insert(((*borderpoint_ids)[idq])->end(),
                                              newlist_qr);

            // Create list of point ids from r to q
            list<int> *newlist_rq;
            newlist_rq = new list<int>();
            newlist_rq->insert(newlist_rq->end(),idq);
            for (int i = 1; i < freq; i++)
            {
                newlist_rq->insert(newlist_rq->end(),
                                   (*ref_point_ids)[freq-i][i]);
            }

            // Check whether list of lists of border points exists for r
            if ((*borderpoint_ids)[idr] == NULL)
            {
                // Create list of lists of border points for r
                (*borderpoint_ids)[idr] = new list< list<int>* >();
            }

            // Store list of point ids from r to q
            ((*borderpoint_ids)[idr])->insert(((*borderpoint_ids)[idr])->end(),
                                              newlist_rq);
        }

        // Create new triangles
        for (int i = 0; i < freq; i++)
        {
            for (int j = 0; j < freq - i; j++)
            {
                // Create new triangle
                triangle = new Triangle();
                triangle->id1 = (*ref_point_ids)[i][j];
                triangle->id2 = (*ref_point_ids)[i][j+1];
                triangle->id3 = (*ref_point_ids)[i+1][j];

                // Add triangle to list of refined triangles
                ref_triangles->insert(ref_triangles->end(),triangle);

                // Update number of refined triangles
                nr_ref_triangles++;

                // Create another new triangle
                if (((i + 1) < freq) && ((j + 1) < (freq - i)))
                {
                    // Create new triangle
                    triangle = new Triangle();
                    triangle->id1 = (*ref_point_ids)[i][j+1];
                    triangle->id2 = (*ref_point_ids)[i+1][j+1];
                    triangle->id3 = (*ref_point_ids)[i+1][j];

                    // Add triangle to list of refined triangles
                    ref_triangles->insert(ref_triangles->end(),triangle);

                    // Update number of refined triangles
                    nr_ref_triangles++;
                }
            }
        }

        // Next triangle in mesh
        trit++;
    }

    // Destroy all lists of lists of border point ids in datastructure
    for (int i = 0; i < old_nr_points; i++)
    {
        // Destroy list of lists of border point ids if it exists
        if ((*borderpoint_ids)[i] != NULL)
        {
            // Destroy list of lists of border point ids
            list< list<int>* >::iterator it = ((*borderpoint_ids)[i])->begin();
            while (it != ((*borderpoint_ids)[i])->end())
            {
                // Destroy list of border point ids
                delete *it;
                it++;
            }
            delete (*borderpoint_ids)[i];
        }
    }

    // Destroy datastructure for border point ids
    delete borderpoint_ids;

    // Destroy 2D vector of points for refined triangles
    delete ref_points;

    // Destroy 2D vector of point ids for refined triangles
    delete ref_point_ids;

    // Destroy old list of triangles
    destroyTriangles();

    // Create new list of triangles from list of refined triangles
    triangles = new list<Triangle*>();
    nr_triangles = 0;
    list<Triangle*>::iterator reft = ref_triangles->begin();
    while (reft != ref_triangles->end())
    {
        // Define corner point ids for p, q and r
        idp = (*reft)->id1;
        idq = (*reft)->id2;
        idr = (*reft)->id3;

        // Define corner points p, q and r
        p = (*points)[idp];
        q = (*points)[idq];
        r = (*points)[idr];

        // Compute area of refined triangle
        triangle_area = area(p,q,r);

        // Retain triangle only when area is positive
        if (triangle_area > MINTRIANGLEAREA)
        {
            // Add triangle to list of triangles
            triangles->insert(triangles->end(),(*reft));

            // Update number of triangles
            nr_triangles++;
        }
        else
        {
            // Print warning message
            cerr << "WARNING: triangle with area " << triangle_area;
            cerr << " and points " << idp << " " << idq << " " << idr;
            cerr << " removed from triangular mesh\n";
            cerr << "Coordinates of corner points of removed triangle:\n";
            cerr << "(" << p->xpos << "," << p->ypos << "," << p->zpos << ")\n";
            cerr << "(" << q->xpos << "," << q->ypos << "," << q->zpos << ")\n";
            cerr << "(" << r->xpos << "," << r->ypos << "," << r->zpos << ")\n";
        }

        // Next triangle in list of refined triangles
        reft++;
    }
}

        



