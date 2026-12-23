#ifndef _STRETCH_EDGE_CLASS_
#define _STRETCH_EDGE_CLASS_

#include <iostream>
#include "settings.h"
#include "scanner.h"
#include "edge.h"

/*---------------------------------------------------------------+
| Class: StretchEdge                                             |
| Conductivities may be adjusted for changing stretch ratio.     |
| Inherits from Edge.                                            |
|                                                                |
| Nico Kuijpers, October 17, 2006                                |
| Eindhoven University of Technology                             |
+---------------------------------------------------------------*/

/**
Class for edges. Conductivities may be adjusted for changing stretch ratio
*/
class StretchEdge : public Edge {

public:
    /// Constructor: default initialization
    StretchEdge();

    /// Constructor: parameter initialization
    StretchEdge (double intcond, double extcond, int dir);

    /// Destructor
    ~StretchEdge();

    /// Override method to set internal conductivity
    void setIntConduct (double conduct);

    /// Override method to set external conductivity
    void setExtConduct (double conduct);

    /// Override method to scale internal conductivity
    void scaleIntConduct (double factor);

    /// Override method to scale external conductivity
    void scaleExtConduct (double factor);

    /// Override method to set stretch ratio
    void setStretch (double value);

    /// Override method to print conductivities and direction on screen
    void print();

    /// Override method to write state to file
    void writeState (ostream *file);

    /// Override method to read state from file
    void readState (Scanner *scanner);

    /// Static method to set ratio gap junctional / internal resistance
    static void setGapJunctionRatio (double value);

private:
    // Compute internal and external conductivity
    void computeConductivities();

    // Internal and external conductivity for stretch ratio 1.0
    double intconduct_nostretch, extconduct_nostretch;

    // Stretch ratio
    double stretch;

    // Ratio gap junctional resistance / internal resistance
    static double gapjunc_ratio;
};

#endif
