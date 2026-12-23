#include <iostream>
#include "settings.h"
#include "error.h"
#include "scanner.h"
#include "edge.h"
#include "stretchedge.h"

/*---------------------------------------------------------------+
| Class: StretchEdge                                             |
| Conductivities may be adjusted for changing stretch ratio.     |
| Inherits from Edge.                                            |
|                                                                |
| Nico Kuijpers, October 17, 2006                                |
| Eindhoven University of Technology                             |
+---------------------------------------------------------------*/


// Definition of ratio gap junctional resistance / internal resistance
double StretchEdge::gapjunc_ratio = GAPJUNCRATIO;


// Constructor: default initialization
StretchEdge::StretchEdge() : Edge()
{
    // Initialize internal and external conductivity for stretch ratio 1.0
    intconduct_nostretch = DEFINTCONDUCT;
    extconduct_nostretch = DEFEXTCONDUCT;

    // Initialize stretch ratio
    stretch = 1.0;
}


// Constructor: parameter initialization
StretchEdge::StretchEdge (double intcond, double extcond, int dir) :
             Edge(intcond, extcond, dir)
{
    // Initialize internal and external conductivity for stretch 1.0
    intconduct_nostretch = intcond;
    extconduct_nostretch = extcond;

    // Initialize stretch ratio
    stretch = 1.0;

    // Compute internal and external conductivity
    computeConductivities();
}


// Destructor
StretchEdge::~StretchEdge() 
{
    // Nothing
}


// Override method to set internal conductivity
void StretchEdge::setIntConduct (double conduct) 
{
    // Set internal conductivity for stretch 1.0
    intconduct_nostretch = conduct;

    // Compute internal and external conductivity
    computeConductivities();
}


// Override method to set external conductivity
void StretchEdge::setExtConduct (double conduct) 
{
    // Set external conductivity for stretch 1.0
    extconduct_nostretch = conduct;

    // Compute internal and external conductivity
    computeConductivities();
}


// Override method to scale internal conductivity
void StretchEdge::scaleIntConduct (double factor) 
{
    // Scale internal conductivity for stretch 1.0
    intconduct_nostretch = factor * intconduct_nostretch;

    // Compute internal and external conductivity
    computeConductivities();
}


// Override method to scale external conductivity
void StretchEdge::scaleExtConduct (double factor) 
{
    // Scale external conductivity for stretch 1.0
    extconduct_nostretch = factor * extconduct_nostretch;

    // Compute internal and external conductivity
    computeConductivities();
}


// Override method to set stretch
void StretchEdge::setStretch (double value)
{
    // Set stretch
    stretch = value;

    // Compute internal and external conductivity
    computeConductivities();
}


// Static method to set ratio gap junctional / internal resistance
void StretchEdge::setGapJunctionRatio (double value)
{
    // Consistency check: ratio must be between zero and one
    if (value < 0.0 || value > 1.0)
    {
        // Error message
        cerr << "ERROR: Relative gapjunctional resistance must be ";
        cerr << "between zero and one\n";

        // Error: invalid parameter
        throw Error (ERR_PARAMETER);
    }

    // Set ratio gap junctional resistance / internal resistance
    gapjunc_ratio = value;
}


// Private method to compute internal and external conductivity
void StretchEdge::computeConductivities()
{
    // Declarations
    double R_junc;       // Gap junctional resistance (no stretch)
    double R_myo;        // Myoplasmic resistance (no stretch)
    double conduct_int;  // Internal conductivity
    double conduct_ext;  // External conductivity

    // Compute internal conductivity
    R_junc      = gapjunc_ratio * (1 / intconduct_nostretch);
    R_myo       = (1 - gapjunc_ratio) * (1 / intconduct_nostretch);
    conduct_int = 1 / ((R_myo * stretch * stretch) + (R_junc / stretch));

    // Correct internal conductivity for segment length
    conduct_int = conduct_int / (stretch * stretch);

    // Compute external conductivity
    conduct_ext = extconduct_nostretch / (stretch * stretch);

    // Correct external conductivity for segment length
    conduct_ext = conduct_ext / (stretch * stretch);

    // Set internal conductivity
    Edge::setIntConduct(conduct_int);

    // Set external conductivity
    Edge::setExtConduct(conduct_ext);
}


// Override method to print conductivities and direction on screen
void StretchEdge::print() 
{
    // Print conductivities and direction
    Edge::print();

    // Print internal and external conductivity for stretch 1.0
    cout << "internal conductivity (no stretch) : ";
    cout << intconduct_nostretch << "\n";
    cout << "external conductivity (no stretch) : ";
    cout << extconduct_nostretch << "\n";

    // Print stretch ratio
    cout << "stretch ratio : " << stretch << "\n";
}


// Override method to write state to file
void StretchEdge::writeState (ostream *file)
{
    // Write internal and external conductivity for stretch 1.0 to file
    *file << intconduct_nostretch << "\t";
    *file << extconduct_nostretch << "\t";

    // Write stretch ratio to file
    *file << stretch << "\t";

    // Write conductivities and direction to file
    Edge::writeState(file);
}


// Override method to read state from file
void StretchEdge::readState (Scanner *scanner)
{
    // Read internal and external conductivity for stretch 1.0 from file
    intconduct_nostretch = scanner->expectDouble();
    extconduct_nostretch = scanner->expectDouble();

    // Read stretch ratio from file
    stretch = scanner->expectDouble();

    // Read conductivities and direction from file
    Edge::readState(scanner);
}
