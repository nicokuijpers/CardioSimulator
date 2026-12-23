#ifndef _VISUAL_TISSUE_CLASS_
#define _VISUAL_TISSUE_CLASS_

#include <string>
#include "settings.h"
#include "specification.h"
#include "configuration.h"
#include "display.h"
#include "communicator.h"
#include "tissue.h"

/*---------------------------------------------------------------+
| Class: VisualTissue                                            |
| Class to store tissue pameters for visual tissue to be used    |
| together with 3D Visual.                                       |
| Inherits from Tissue.                                          |
|                                                                |
| Nico Kuijpers, July 9, 2001                                    |
| Eindhoven University of Technology                             |
+---------------------------------------------------------------*/

/**
Class to store tissue pameters for visual tissue to be used
together with 3D Visual.
*/
class VisualTissue: public Tissue {

public:
    /// Constructor
    VisualTissue();

    /// Destructor
    ~VisualTissue();

    /// Override method to create visual tissue
    void create (Specification *spec, Control *control, Communicator *comm);

    /// Create nodes for certain layer and level
    void createNodes (Specification *spec, int layer, int level,
                      bool local, string filename);

    /// Create edges for certain layer and level
    void createEdges (Specification *spec, int layer, int level,
                      string filename);

    /// Create transmural edges for certain level
    void createTransmuralEdges (Specification *spec, int level,
                                string filename);

    /// Write multi-layer and multi-level mesh file
    void writeMesh (string outputmesh);

private:

};

#endif
