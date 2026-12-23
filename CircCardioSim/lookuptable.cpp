#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <ctime>
#include "settings.h"
#include "error.h"
#include "tokens.h"
#include "scanner.h"
#include "membrane.h"
#include "specification.h"
#include "lookuptable.h"

/*---------------------------------------------------------------+
| Class: LookupTable                                             |
| Class to store a look-up table for membrane behaviour.         |
| Inherits from SimElt.                                          |
|                                                                |
| Nico Kuijpers, August 16, 2002                                 |
| Eindhoven University of Technology                             |
+---------------------------------------------------------------*/


// Constructor: initialization only
LookupTable::LookupTable() 
{
    // Default initialization
    CALL (initialize(),ERR_FUNCERROR);
}


// Constructor: initialize nr of stimulations and stimulation interval
LookupTable::LookupTable (int nr_stimulations, Time stimulation_interval)
{
    // Default initialization
    CALL (initialize(),ERR_FUNCERROR);

    // Set number of stimulations
    setNrStimulations(nr_stimulations);

    // Set stimulation interval
    setStimulationInterval(stimulation_interval);
}


// Constructor: read look-up table from file
LookupTable::LookupTable (string filename) 
{
    // Default initialization
    CALL (initialize(),ERR_FUNCERROR);

    // Read look-up table from file
    CALL (read(filename),ERR_READERR);
}


// Constructor: create look-up table for membrane behaviour
LookupTable::LookupTable (Specification *spec, MemType memtype)
{
    // Default initialization
    CALL (initialize(),ERR_FUNCERROR);

    // Create look-up table for membrane behaviour
    CALL (create(spec,memtype),ERR_FUNCERROR);
}


// Constructor: create look-up table for membrane behaviour or read from file
LookupTable::LookupTable(Specification *spec, MemType memtype, string filename)
{
    // Default initialization
    CALL (initialize(),ERR_FUNCERROR);

    // Try to read look-up table from file
    try
    {
        read(filename);
    }
    catch (Error error)
    {
        if (error.getCode() == ERR_OPENERR)
        {
            // File does not exist: create look-up table
            CALL (create(spec,memtype),ERR_FUNCERROR);

            // Save look-up table to file
            CALL (write(filename),ERR_WRITEERR);
        }
        else
        {
            if (error.getCode() == ERR_READERR)
            {
                // Print error message
                cerr << "ERROR: Reading look-up table from file ";
                cerr << filename << " failed\n";
            }

            // Create look-up table
            CALL (create(spec,memtype),ERR_FUNCERROR);
        }
    }
}
    

// Private method to initialize look-up table
// This method should be called by constructors only
void LookupTable::initialize()
{
    // Consistency check on simulation settings
    if (AP_LUT_TIMESTEP * AP_LUT_SIZE != AP_LUT_MAXTIME)
    {
        // Settings for look-up tables not consistent
        cerr << "ERROR: Inconsistent settings for look-up tables\n";
        throw Error (ERR_SETTINGS);
    }

    // Allocate memory for input membrane potentials
    ap_lut_in = new vector<double>(AP_LUT_SIZE);

    // Allocate memory for output membrane potentials
    ap_lut_out = new vector<double>(AP_LUT_SIZE);

    // Allocate memory for table of action potential numbers
    ap_number = new vector<int>(AP_LUT_SIZE);

    // Initialize number of stimulations
    nr_stim = NOTDEFINED;

    // Initialize stimulation interval
    stim_interval = NOTDEFINED;

    // Initialize maximum action potential number in look-up table
    max_apnumber = 0;

    // Set initial values in look-up table
    setInitValues();
}


// Destructor
LookupTable::~LookupTable() 
{
    // Delete look-up table for input membrane potential
    delete ap_lut_in;

    // Delete look-up table for output membrane potential
    delete ap_lut_out;

    // Delete look-up table for action potential numbers
    delete ap_number;
}


// Method to set initial values in look-up table
void LookupTable::setInitValues()
{
    // Set initial values
    for (int i = 0; i < AP_LUT_SIZE; i++)
    {
        // Initial input membrane potential
        (*ap_lut_in)[i] = INITLUTVAL;

        // Initial output membrane potential
        (*ap_lut_out)[i] = INITLUTVAL;

        // Initial action potential number
        (*ap_number)[i] = 0;
    }
}


// Method to set number of stimulations
void LookupTable::setNrStimulations (int nr_stimulations)
{
    // Set number of stimulations
    nr_stim = nr_stimulations;
}


// Method to set stimulation interval
void LookupTable::setStimulationInterval (Time stimulation_interval)
{
    // Set stimulation interval
    stim_interval = stimulation_interval;
}


// Method to generate new action potential number
int LookupTable::newApNumber()
{
    // Increase maximum action potential number
    max_apnumber++;

    // Return maximum action potential number
    return (max_apnumber);
}


// Method to set input and output membrane potential and AP number
// for certain AP time
void LookupTable::setMemPot 
    (Time aptime, double mempotin, double mempotout, int apnumber)
{
    // Range check
    if (aptime < AP_LUT_MAXTIME)
    {
        // Store input membrane potential in look-up table
        (*ap_lut_in)[aptime / AP_LUT_TIMESTEP] = mempotin;

        // Store output membrane potential in look-up table
        (*ap_lut_out)[aptime / AP_LUT_TIMESTEP] = mempotout;

        // Store action potential number in look-up table
        (*ap_number)[aptime / AP_LUT_TIMESTEP] = apnumber;
    }
}


// Method to print state of look-up table
void LookupTable::print()
{
    // DEBUG: TO DO
    cout << "WARNING: Method LookupTable::print() not implemented!\n";
}


// Method to create look-up table for certain membrane behaviour
void LookupTable::create (Specification *spec, MemType memtype)
{
    // Declarations
    Time      sim_time;     // Simulation time (microseconds)
    Time      stim_start;   // Time when stimulation starts
    Time      ap_start;     // Time when action potential starts
    double    Vmem;         // Membrane potential
    double    Vmemin;       // Input membrane potential
    double    Imem;         // Membrane current in pA/pF (microseconds)
    Membrane *membrane;     // Membrane behaviour
    int       index;        // Index into look-up tables
    int       apnr;         // Action potential number
    MemType   tempmemtype;  // Restore setting of specification

    // Consistency check
    if (spec == NULL)
    {
        throw Error (ERR_NOTINITIALIZED);
    }

    // Consistency check on simulation settings
    if (SIM_LUT_TIMESTEP > AP_LUT_TIMESTEP)
    {
        // Settings for look-up tables not consistent
        cerr << "ERROR: Inconsistent settings for creation of look-up table\n";
        throw Error (ERR_SETTINGS);
    }

    // Create membrane behaviour and restore setting of specification
    membrane = NULL;
    tempmemtype = spec->getMembraneType();
    CALL (spec->setMembraneType(memtype),ERR_FUNCERROR);
    membrane = spec->createMembraneBehaviour();
    CALL (spec->setMembraneType(tempmemtype),ERR_FUNCERROR);

    // Check membrane behaviour
    if (membrane == NULL)
    {
        // Print error message
        cerr << "ERROR: Cannot create membrane behaviour for look-up table\n";
        throw Error (ERR_CANNOTALLOCATE);
    }

    // Set number of stimulations
    setNrStimulations(0);

    // Set stimulation interval (last AP was 1 sec before start)
    setStimulationInterval(INITAPTIME);

    // Generate new action potential number
    apnr = newApNumber();
    
    // Initialize simulation time and membrane potential
    sim_time = 0;
    Vmem     = INITMEMPOT;   // Rest membrane potential

    // Bring membrane to resting state in 100 ms
    while (sim_time < 100000) 
    {
        sim_time += SIM_LUT_TIMESTEP;
        Imem = membrane->getMemCurrent(Vmem,sim_time);
        Vmem -= SIM_LUT_TIMESTEP * Imem;
    }

    // Initialize time when stimulation starts
    stim_start = sim_time;

    // Initialize time when action potential starts
    ap_start = NOTDEFINED;

    // Store membrane potential during action potential in look-up table
    index = 0;
    while (index < AP_LUT_SIZE)
    {
        // Increase simulation time (5 microseconds)
        sim_time += SIM_LUT_TIMESTEP;

        // Compute membrane current
        Imem = membrane->getMemCurrent(Vmem,sim_time);

        // Store input membrane potential
        Vmemin = Vmem;

        // Update membrane potential (convert time step to milliseconds)
        Vmem -= 0.001 * SIM_LUT_TIMESTEP * Imem;

        // Stimulation of 2 nA/pF during 2 ms
        if (sim_time - stim_start < 2000)
        {
            Vmem += SIM_LUT_TIMESTEP * 0.02;
        }

        // Define time when action potential starts
        if (ap_start == NOTDEFINED)
        {
            if (Vmem >= THRESHOLDVAL && Imem < 0.0)
            {
                ap_start = sim_time;
            }
        }
        else 
        {
            // Store membrane potential in AP lut
            if ((sim_time - ap_start) % AP_LUT_TIMESTEP == 0)
            {
                // Store input membrane potential in AP lut
                (*ap_lut_in)[index] = Vmemin;

                // Store output membrane potential in AP lut
                (*ap_lut_out)[index] = Vmem;

                // Store action potential number when membrane is refractory
                if (sim_time - ap_start <= MINREFRACPERIOD || 
                    Vmem >= THRESHOLDVAL)
                {
                    (*ap_number)[index] = apnr;
                }

                // Increase index
                index++;
            }
        }
    }

    // Delete membrane behaviour
    delete membrane;
}


// Method to write look-up table to file
void LookupTable::write (string filename)
{
    // Declarations
    time_t  timestamp;           // Date and time for file header
    char    datetime[MAXNAMLEN]; // String to store date and time
    int     i;                   // Index

    // Open look-up table file to write
    std::ofstream file (filename.c_str());
    if (!file) 
    {
       cerr << "Cannot open file " << filename << "\n";
       throw Error (ERR_OPENERR);
    }

    // Set precision for look-up table file
    file.precision(PRECISION);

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

    // Write look-up table for action potential to file
    file << "% Action potential look-up table:\n";
    file << "%     1. Action potential time\n";
    file << "%     2. Input membrane potential\n";
    file << "%     3. Output membrane potential\n";
    file << "%     4. Action potential number\n";
    file << "%\n";
    file << "% Number of stimulations : " << nr_stim << "\n";
    file << "% Stimulation interval   : " << stim_interval << "\n";
    file << "%\n";
    for (i = 0; i < AP_LUT_SIZE; i++)
    {
        // Write time, input mempot, output mempot and ap number to file
        file << i * AP_LUT_TIMESTEP << "\t";
        file << (*ap_lut_in)[i] << "\t";
        file << (*ap_lut_out)[i] << "\t";
        file << (*ap_number)[i] << "\n";
    }

    // End of file
    file << "% End of look-up table file: ";
    file << filename << "\n";

    // Close look-up table file
    file.close();
}


// Method to read look-up table from file
void LookupTable::read (string filename)
{
    // Declarations
    Scanner *scanner;
    Time     time;    // Simulation time read from file
    double   Vmemin;  // Input membrane potential read from file
    double   Vmemout; // Output membrane potential read from file
    int      apnr;    // Action potential number read from file
    int      i;       // Index

    // Open look-up table file and initialize scanner
    scanner = new Scanner();
    CALL(scanner->openFile(filename),ERR_OPENERR);

    // Reset maximum action potential number
    max_apnumber = 0;

    // Read look-up table for action potential from file
    for (i = 0; i < AP_LUT_SIZE; i++)
    {
        // Read time from file
        time = (Time) scanner->expectInt();

        // Read input membrane potential from file
        Vmemin = scanner->expectDouble();

        // Read output membrane potential from file
        Vmemout = scanner->expectDouble();

        // Read action potential number from file
        apnr = scanner->expectInt();

        // Check time read from file
        if (time != (i * AP_LUT_TIMESTEP))
        {
            // Print error message
            cerr << "Wrong time " << time;
            cerr << " at line " << scanner->getCurLine() << "\n";

            // Destroy scanner
            delete scanner;

            // Generate error message
            throw Error (ERR_READERR);
        }

        // Store input membrane potential in look-up table
        (*ap_lut_in)[i] = Vmemin;

        // Store output membrane potential in look-up table
        (*ap_lut_out)[i] = Vmemout;

        // Store action potential number in look-up table
        (*ap_number)[i] = apnr;

        // Keep track of maximum action potential number
        if (apnr > max_apnumber)
        {
            // Update maximum action potential number
            max_apnumber = apnr;
        }
    }

    // Close look-up table file
    CALL (scanner->closeFile(),ERR_FUNCERROR);

    // Destroy scanner
    delete scanner;
}
