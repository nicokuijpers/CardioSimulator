#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <ctime>
#include <cmath>
#include "settings.h"
#include "error.h"
#include "tokens.h"
#include "scanner.h"
#include "membranesinus.h"
#include "membranesinuslut.h"

/*---------------------------------------------------------------+
| Class: MembraneSinusLut                                        |
| Membrane behaviour for sinoatrial node using look-up tables.   |
| Depends on MembraneSinus class for creation of tables.         |
| Inherits from Membrane class.                                  |
|                                                                |
| Literature:                                                    |
| Mathematical Physiology by Keener and Sneyd, pp 148 - 149.     |
|                                                                |
| Nico Kuijpers, August 23, 2001                                 |
| Eindhoven University of Technology                             |
|                                                                |
| Bug fix: destroy scanner in method readLookupTable()           |
| Nico Kuijpers, 14 December 2001                                |
|                                                                |
| Updated for new inheritance tree                               |
| Nico Kuijpers, January 2, 2002                                 |
+---------------------------------------------------------------*/

// Definition of static members (look-up tables)
int MembraneSinusLut::nr_instances = 0;
string MembraneSinusLut::lut_filename = string("sinoatrial.lut");
vector<double> *MembraneSinusLut::sinus_mempot = NULL;
vector<double> *MembraneSinusLut::sinus_memcur = NULL;

// Constructor
MembraneSinusLut::MembraneSinusLut() 
{
    // Default initialization
    initialize();

    // Set membrane type to sino-atrial node membrane using LUT
    setMembraneType(MEM_SINUS_LUT);
 
    // Initialize action potential time
    aptime = 0;

    // First instance initializes look-up table
    if (nr_instances == 0)
    {
        initLookupTable();
    }

    // Increase number of instances
    nr_instances++;
}


// Destructor
MembraneSinusLut::~MembraneSinusLut() 
{
    // Decrease number of instances
    nr_instances--;

    // Last instance deletes look-up table
    if (nr_instances == 0)
    {
        deleteLookupTable();
    }
}


// Override method to update simulation accuracy
void MembraneSinusLut::updateAccuracy (double mempot, Time time)
{
    // Sino-atrial LUT model requires at least medium accuracy
    setAccuracy(MEDIUMACCURACY);

    // Update accuracy for stimulation nodes
    Membrane::updateAccuracy(mempot,time);
}


// Override method to update membrane state and ion currents
// Updated membrane current will be returned
// Input : membrane potential in mV
// Input : stimulus current in pA/pF or microA/cm2
// Input : simulation time step in microseconds
// Output: membrane current in pA/pF or microA/cm2 (microseconds)
double MembraneSinusLut::updateIonCurrents 
               (double Vmem, double Istim, Time timestep)
{
    // Variable declarations
    double memcur;     // Membrane current return value
    int    index;      // Index in look-up tables

    // Initialize membrane current return value
    memcur = 0.0;

    // Determine membrane current
    if (aptime != NOTDEFINED)
    {
        // Membrane is in active state: determine index in ap LUT
        // Active part of sino-atrial membrane behaviour starts
        // 220 ms (= 220000 microsecs) after "rest" state.
        // Cycle time is 376.3 ms (= 376300 microsecs)
        index = ((aptime + 220000) % 376300) / AP_LUT_TIMESTEP;

        // Update action potential time
        aptime += timestep;

        // Check bounds
        if (index >= 0 && index < AP_LUT_SIZE)
        {
            // Determine membrane current
            memcur = (Vmem - (*sinus_mempot)[index]) / timestep;

            // Keep membrane current within limits
            // DEBUG: check limits
            if (memcur < LUT_MEMCUR_MIN) memcur = LUT_MEMCUR_MIN;
            if (memcur > LUT_MEMCUR_MAX) memcur = LUT_MEMCUR_MAX;
        }
        else
        {
            // Index out of range
            cerr << "Index out of range for sino-atrial node look-up table\n";
            memcur = 0.0;
        }
    }

    // Return membrane current (in pA/pF or microA/cm2, convert to millisecs)
	// Add stimulus current
    return (1000 * memcur) + Istim;
}


// Override method to copy state from other membrane
void MembraneSinusLut::copyState (Membrane *membrane)
{
    // Check membrane type
    if (membrane->getMembraneType() == getMembraneType())
    {
        // Copy specific membrane state
        copyState((MembraneSinusLut*) membrane);
    }
    else
    {
        // Copy generic membrane state
        Membrane::copyState (membrane);
    }
}


// Method to copy state from other sinus lut membrane
void MembraneSinusLut::copyState (MembraneSinusLut *membrane)
{
    // Copy generic state from other membrane
    Membrane::copyState (membrane);

    // Copy action potential time from other membrane
    aptime = membrane->aptime;
}


// Override method to print membrane state
void MembraneSinusLut::print()
{
    // Print membrane state
    Membrane::print();

    // Print action potential time
    cout << "AP time : " << aptime << "\n";
}


// Override method to write membrane information to file
void MembraneSinusLut::writeInfo (ostream *file)
{
    // Write membrane information to file
    *file << "% Sino-atrial node membrane behaviour (YNI model) using LUT\n";
    *file << "% Membrane state information:\n";
    *file << "%     1. Action potential time\n";
}


// Override method to write membrane state to file
void MembraneSinusLut::writeState (ostream *file)
{
    // Write action potential time to file
    *file << aptime << "\t";
}


// Override method to write entire membrane state to log file
void MembraneSinusLut::writeLogFile (ostream *file)
{
    // Write membrane state to file
    Membrane::writeLogFile(file);
 
    // Write action potential time to file
    *file << aptime << "\t";
}
 
 
// Override method to read entire membrane state from log file
void MembraneSinusLut::readLogFile (Scanner *scanner)
{
    // Read membrane state from file
    Membrane::readLogFile (scanner);
 
    // Read action potential time from file
    aptime = (Time) scanner->expectInt();
}


// Private method to initialize look-up table
void MembraneSinusLut::initLookupTable ()
{
    // Print message on screen
    cout << "Initializing look-up table for ";
    cout << "sino-atrial node membrane behaviour\n";

    // Allocate memory for look-up tables
    sinus_mempot = new vector<double>(AP_LUT_SIZE);
    sinus_memcur = new vector<double>(AP_LUT_SIZE);

    // Try to read look-up table from file
    try
    {
        readLookupTable(lut_filename);
    }
    catch (Error error)
    {
        if (error.getCode() == ERR_OPENERR)
        {
            // File does not exist: ceate look-up table
            createLookupTable();

            // Save look-up table to file
            writeLookupTable(lut_filename);
        }
        else
        {
            if (error.getCode() == ERR_READERR)
            {
                // Print error message
                cerr << "Read error while reading file ";
                cerr << lut_filename << "\n";
            }

            // Create look-up table
            createLookupTable();
        }
    }
}


// Private method to delete look-up table
void MembraneSinusLut::deleteLookupTable ()
{
    // Delete look-up tables
    delete sinus_mempot;
    delete sinus_memcur;
}


// Private method to create look-up table
void MembraneSinusLut::createLookupTable ()
{
    Time      sim_time;     // Simulation time (microseconds)
    Time      startlogtime; // Time when filling look-up table starts
    double    Vmem;         // Membrane potential
    double    Imem;         // Membrane current in pA/pF (microseconds)
    Membrane *membrane;     // Membrane behaviour
    int       index;        // Index into look-up tables

    // Print message on screen
    cout << "Creating look-up table for sino-atrial node membrane behaviour\n";

    // Create membrane behaviour
    membrane = new MembraneSinus();

    // Initialize simulation time and membrane potential
    sim_time = 0;
    Vmem     = -61.1346;   // Initial membrane potential "rest" state

    // Define time when filling look-up table starts
    startlogtime = 566900;

    // Store membrane potential and membrane current during
    // action potential in AP look-up table
    index = 0;
    while (index < AP_LUT_SIZE)
    {
        // Increase simulation time (5 microseconds)
        sim_time += SIM_LUT_TIMESTEP;

        // Compute membrane current
        Imem = membrane->getMemCurrent(Vmem,sim_time);

        // Update membrane potential
        Vmem -= SIM_LUT_TIMESTEP * Imem;

        // Store membrane potential and membrane current in AP lut
        if (sim_time >= startlogtime && sim_time % AP_LUT_TIMESTEP == 0)
        {
            (*sinus_mempot)[index] = Vmem;
            (*sinus_memcur)[index] = Imem;
            index++;
        }
    }

    // Delete membrane behaviour
    delete membrane;
}


// Private method to write look-up table to file
void MembraneSinusLut::writeLookupTable (string filename)
{
    // Declarations
    time_t  timestamp;             // Date and time for file header
    char    datetime[MAXNAMLEN];   // String to store date and time
    int     i;                     // Index

    // Write message to screen
    cout << "Write look-up table to file " << filename << "\n";

    // Open look-up table file to write
    std::ofstream file (filename.c_str());
    if (!file) 
    {
       cerr << "Cannot open file " << filename << "\n";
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
    file << "% Look-up table file : " << filename << "\n";
    file << "% Created by CardioSimulator\n";
    file << "% " << datetime << "\n";

    // Write look-up tables for action potential to file
    file << "% Membrane potential and membrane current versus time\n";
    file << "% during action potential\n";
    for (i = 0; i < AP_LUT_SIZE; i++)
    {
        // Write time, membrane potential and membrane current to file
        file << i * AP_LUT_TIMESTEP << "\t";
        file << (*sinus_mempot)[i] << "\t";
        file << (*sinus_memcur)[i] << "\n";
    }

    // End of file
    file << "% End of look-up table file: ";
    file << filename << "\n";

    // Close look-up table file
    file.close();
}


// Private method to read look-up table from file
void MembraneSinusLut::readLookupTable (string filename)
{
    // Declarations
    Scanner *scanner;
    Time     time;      // Simulation time read from file
    double   Vmem;      // Membrane potential read from file
    double   Imem;      // Membrane current read from file
    int      i;         // Index

    // Print message on screen
    cout << "Read look-up table from file ";
    cout << filename << "\n";

    // Open simulation look-up table file and initialize scanner
    scanner = new Scanner();
    CALL(scanner->openFile(filename),ERR_OPENERR);

    // Read look-up tables for action potential from file
    for (i = 0; i < AP_LUT_SIZE; i++)
    {
        // Read time from file
        time = (Time) scanner->expectInt();

        // Read membrane potential from file
        Vmem = scanner->expectDouble();

        // Read membrane current from file
        Imem = scanner->expectDouble();

        // Check time read from file
        if (time != (i * AP_LUT_TIMESTEP))
        {
            cerr << "Wrong time " << time;
            cerr << " at line " << scanner->getCurLine();
            throw Error(ERR_READERR);
        }

        // Store membrane potential and membrane current in look-up table
        (*sinus_mempot)[i] = Vmem; 
        (*sinus_memcur)[i] = Imem;
    }

    // Close look-up table file
    CALL (scanner->closeFile(),ERR_FUNCERROR);

    // Destroy scanner
    delete scanner;
}
