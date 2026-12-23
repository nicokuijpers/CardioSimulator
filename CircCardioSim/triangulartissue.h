#ifndef _TRIANGULAR_TISSUE_CLASS_
#define _TRIANGULAR_TISSUE_CLASS_

#include <string>
#include <vector>
#include <list>
#include "settings.h"
#include "specification.h"
#include "configuration.h"
#include "display.h"
#include "communicator.h"
#include "tissue.h"

/*---------------------------------------------------------------+
| Class: TriangularTissue                                        |
| Class to store tissue pameters for triangular tissue.          |
| Simulation results can be viewed with Meshvisualizer.          |
| Inherits from Tissue.                                          |
|                                                                |
| Nico Kuijpers, December 16, 2003                               |
| Eindhoven University of Technology                             |
|														         |
| Thickness, stiffness 				                             |
| Roel, 1 February 2007                                          | 
+---------------------------------------------------------------*/

/**
Class to store tissue pameters for triangular tissue.
Simulation results can be viewed with Meshvisualizer.
*/
class TriangularTissue: public Tissue {

public:
    /// Constructor
    TriangularTissue();

    /// Destructor
    ~TriangularTissue();

    /// Override method to create triangular tissue
    void create (Specification *spec, Control *control, Communicator *comm);

    /// Read triangular mesh from file
    void readMesh (string inputmesh);

    /// Write multi-level mesh file
    void writeMesh (string outputmesh);

    /// Write geometry to file
    void writeGeometry (string geometryfilename);

    /// Refine triangular mesh
    void refineMesh (int freq);

private:
    // Destroy list of points
    void destroyPoints();

    // Destroy list of triangles
    void destroyTriangles();

    // Compute Euclidean distance between two points
    double distance (Point *p, Point *q) const;

    // Compute area of triangle defined by three points
    double area (Point *p, Point *q, Point *r) const;

    // Number of points
    int nr_points;

    // Number of triangles
    int nr_triangles;

    // Vector of pointers to points
    vector<Point*> *points;

    // List of pointers to triangles of node ids
    list<Triangle*> *triangles;

    // Roel
    // Array of thickness parameters for each point
    double* thickness_array;

    // Array of stiffness parameters for each point
    double* stiffness_array;
};

#endif
