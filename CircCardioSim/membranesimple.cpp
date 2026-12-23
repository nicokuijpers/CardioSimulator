#include <iostream>
#include "settings.h"
#include "error.h"
#include "scanner.h"
#include "membranesimple.h"

/*---------------------------------------------------------------+
| Class: MembraneSimple                                          |
| Class for simulation of simple membrane behavior.              |
| Inherits from Membrane class.                                  |
|                                                                |
| Nico Kuijpers, January 26, 2001                                |
| Eindhoven University of Technology                             |
|                                                                |
| Updated for new inheritance tree                               |
| Nico Kuijpers, December 24, 2001                               |
+---------------------------------------------------------------*/

// Constructor
MembraneSimple::MembraneSimple() 
{
    // Default initialization
    initialize();

    // Set membrane type to simple membrane behaviour
    setMembraneType(MEM_SIMPLE);

    // Initialize membrane state
    memstate = EXCITABLE;
    activetime = NOTDEFINED;
}


// Destructor
MembraneSimple::~MembraneSimple() 
{
    // Nothing
}


// Override method to update membrane state and ion currents
// Updated membrane current will be returned
// Input : membrane potential in mV
// Input : stimulus current in pA/pF or microA/cm2
// Input : simulation time step in microseconds
// Output: membrane current in pA/pF or microA/cm2
double MembraneSimple::updateIonCurrents 
               (double Vmem, double Istim, Time timestep)
{
    // Ion current
    double ioncurrent;

    // Update membrane state
    // State diagram:
    // EXCITABLE --> ACTIVE --> REFRACTORY --> EXCITABLE

    // Update active time, if defined
    if (activetime != NOTDEFINED)
    {
        activetime += timestep;
    }

    switch (memstate) 
    {
        case EXCITABLE:
            if (Vmem >= THRESHOLDVAL) 
            {
                // Update refractory period depending on history
                if (activetime != NOTDEFINED)
                {
                    Time r;
                    r = activetime - 5000;
                    if (r < 50000) r = 50000;
                    if (r > 100000) r = 100000;
                    setRefracPeriod(r);
                }
                
                // Become active
                memstate = ACTIVE;
                activetime = (Time) 0;
            } 
            break;
        case ACTIVE:
            if (Vmem >= ACTIVEVAL) 
            {
                // Become refractory
                memstate = REFRACTORY;
            }
            break;
        case REFRACTORY:
            if (activetime >= getRefracPeriod())
            {
                // Become excitable
                memstate = EXCITABLE;
            }
            break;
    } // switch
            

    // Update membrane current depending on membrane state
    switch (memstate) 
    {
        case ACTIVE:
            ioncurrent = -200.0;
            break;
        case REFRACTORY:
            if (Vmem > INITMEMPOT)
            {
                // ioncurrent = 1.0;
                ioncurrent = 1.0 + 0.00001 * (100000 - getRefracPeriod());
            }
            else
            {
                ioncurrent = 0.0;
            }
            break;
        case EXCITABLE:
            if (Vmem > INITMEMPOT)
            {
                // Ion current depends on difference between
                // Vmem and Vrest
                // ioncurrent = 5.0*(Vmem - INITMEMPOT);
                ioncurrent = 0.0;
            }
            else
            {
                ioncurrent = 0.0;
            }
            break;
        default:
            ioncurrent = 0.0;
            break;
    } // switch

    // Return ion current (in pA/pF or microA/cm2)
	// Add stimulus current
    return (ioncurrent + Istim);
}


// Override method to copy state from other membrane
void MembraneSimple::copyState (Membrane *membrane)
{
    // Check membrane type
    if (membrane->getMembraneType() == getMembraneType())
    {
        // Copy specific membrane state
        copyState((MembraneSimple*) membrane);
    }
    else
    {
        // Copy generic membrane state
        Membrane::copyState (membrane);
    }
}


// Method to copy state from other simple membrane
void MembraneSimple::copyState (MembraneSimple *membrane)
{
    // Copy generic state from other membrane
    Membrane::copyState (membrane);

    // Copy specific state from other membrane
    memstate   = membrane->memstate;
    activetime = membrane->activetime;
}


// Method to print membrane state
void MembraneSimple::print()
{
    // Print membrane state
    Membrane::print();

    // Print membrane state variables
    cout << "Simple membrane behaviour:\n";
    cout << "Membrane state : " << memstate << "\n";
    cout << "Active time    : " << activetime << "\n";
}


// Override method to write membrane information to file
void MembraneSimple::writeInfo (ostream *file)
{
    // Write membrane information to file
    *file << "% Simple membrane behaviour\n";
    *file << "% Membrane state information:\n";
    *file << "%     1. Membrane state ";
    *file << "(0: excitable, 1: refractory, 2: active)\n";
    *file << "%     2. Active time (-1 means not defined)\n";
}


// Override method to write membrane state to file
void MembraneSimple::writeState (ostream *file)
{
    // Write membrane state variables to file
    *file << memstate << "\t" << activetime << "\t";
}


// Override method to write entire membrane state to log file
void MembraneSimple::writeLogFile (ostream *file)
{
    // Write membrane state to file
    Membrane::writeLogFile(file);

    // Write membrane state variables to file
    *file << memstate << "\t" << activetime << "\t";
}


// Override method to read entire membrane state from log file
void MembraneSimple::readLogFile (Scanner *scanner)
{
    // Read membrane state from file
    Membrane::readLogFile (scanner);

    // Read membrane state variables from file
    memstate   = scanner->expectInt();
    activetime = (Time) scanner->expectInt();
}

