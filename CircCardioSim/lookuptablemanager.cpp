#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <list>
#include <ctime>
#include "settings.h"
#include "error.h"
#include "tokens.h"
#include "scanner.h"
#include "specification.h"
#include "lookuptable.h"
#include "lookuptablemanager.h"

/*---------------------------------------------------------------+
| Class: LookupTableManager                                      |
| Class to manage look-up tables for membrane behaviour.         |
| Inherits from SimElt.                                          |
|                                                                |
| Nico Kuijpers, August 21, 2002                                 |
| Eindhoven University of Technology                             |
+---------------------------------------------------------------*/


// Constructor: initialization only
LookupTableManager::LookupTableManager() 
{
    // Default initialization
    CALL (initialize(),ERR_FUNCERROR);
}


// Constructor: read look-up tables from file
LookupTableManager::LookupTableManager (string filename) 
{
    // Default initialization
    CALL (initialize(),ERR_FUNCERROR);

    // Read look-up table from file
    CALL (read(filename),ERR_READERR);
}


// Constructor: create look-up tables for membrane behaviour
LookupTableManager::LookupTableManager (Specification *spec, MemType memtype)
{
    // Default initialization
    CALL (initialize(),ERR_FUNCERROR);

    // Create look-up table for membrane behaviour
    CALL (create(spec,memtype),ERR_FUNCERROR);
}


// Constructor: create look-up tables for membrane behaviour or read from file
LookupTableManager::LookupTableManager (Specification *spec, MemType memtype,
                                        string filename)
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
            // File does not exist: create look-up tables
            CALL (create(spec,memtype),ERR_FUNCERROR);

            // Save look-up tables to file
            CALL (write(filename),ERR_WRITEERR);
        }
        else
        {
            if (error.getCode() == ERR_READERR)
            {
                // Print error message
                cerr << "ERROR: Reading look-up tables from file ";
                cerr << filename << " failed\n";
            }

            // Create look-up tables
            CALL (create(spec,memtype),ERR_FUNCERROR);
        }
    }
}
    

// Private method to initialize look-up table manager
// This method should be called by constructors only
void LookupTableManager::initialize()
{
    // Initialize minimum and maximum number of stimulations
    nr_stim_min = 0;
    nr_stim_max = -1;

    // Initialize number of stimulations to warn for
    nr_stim_warn = 0;

    // Allocate memory for vector of lists of pointers to look-up tables
    lookuptables = new vector< list<LookupTable*>* >(MAXNRLOOKUPTABLES);

    // Create initial (empty) lists of pointers to look-up tables
    for (int i = 0; i < MAXNRLOOKUPTABLES; i++)
    {
        (*lookuptables)[i] = new list<LookupTable*>();
    }
}


// Destructor
LookupTableManager::~LookupTableManager() 
{
    // Declarations
    list<LookupTable*>::iterator lut_iterator; // List iterator

    // Destroy lists of look-up tables
    if (lookuptables != NULL)
    {
        // Destroy lists of look-up tables
        for (int i = 0; i < MAXNRLOOKUPTABLES; i++)
        {
            // Destroy all look-up tables in list
            if ((*lookuptables)[i] != NULL)
            {
                lut_iterator = ((*lookuptables)[i])->begin();
                while (lut_iterator != ((*lookuptables)[i])->end())
                {
                    delete *lut_iterator;
                    lut_iterator++;
                }

                // Destroy list of look-up tables
                delete (*lookuptables)[i];
                (*lookuptables)[i] = NULL;
            }
                
        }

        // Destroy vector of lists of look-up tables
        delete lookuptables;
        lookuptables = NULL;
    }
}


// Method to get pointer to look-up table to write
LookupTable *LookupTableManager::getLookupTableWrite 
                                 (int nr_stim, Time stim_interval)
{
    // Declarations
    LookupTable                  *lut;          // Look-up table
    list<LookupTable*>           *lut_list;     // List of look-up tables
    list<LookupTable*>::iterator  lut_iterator; // List iterator

    // Recover list of look-up tables for corresponding nr of stimulations
    if (nr_stim <= nr_stim_max)
    {
        if (nr_stim >= nr_stim_min)
        {
            // Use list of look-up tables for same number of stimulations
            lut_list = (*lookuptables)[nr_stim % MAXNRLOOKUPTABLES];
        }
        else
        {
            // Print warning message
            cerr << "WARNING: No look-up table to write for ";
            cerr << "number of stimulations " << nr_stim << "!\n";

            // Use list of look-up tables for minimum nr of stimulations
            lut_list = (*lookuptables)[nr_stim_min % MAXNRLOOKUPTABLES];
        }

    }
    else 
    {
        // Use new list of look-up tables
        if (nr_stim == nr_stim_max+1)
        {
            // Introduce new list of look-up tables
            nr_stim_max++;
            lut_list = (*lookuptables)[nr_stim % MAXNRLOOKUPTABLES];

            // Clear list of look-up tables if necessary 
            if (nr_stim % MAXNRLOOKUPTABLES == nr_stim_min % MAXNRLOOKUPTABLES)
            {
                // Clear list of look-up tables for minimum nr of stimulations
                nr_stim_min++;

                // Destroy look-up tables in list
                lut_iterator = lut_list->begin();
                while (lut_iterator != lut_list->end())
                {
                    delete *lut_iterator;
                    lut_iterator++;
                }

                // Clear list of look-up tables
                lut_list->clear();
            }
        }
        else // nr_stim > nr_stim_max+1
        {
            // Print warning message
            cerr << "WARNING: No look-up table to write for ";
            cerr << "number of stimulations " << nr_stim << "!\n";
            cerr << "         This should not happen!\n";

            // Use list of look-up tables for maximum nr of stimulations
            lut_list = (*lookuptables)[nr_stim_max % MAXNRLOOKUPTABLES];
        }
    }

    // Find look-up table in list for corresponding nr of stimulations
    lut_iterator = lut_list->begin();
    while (lut_iterator != lut_list->end() &&
           (*lut_iterator)->getStimulationInterval() < stim_interval)
    {
        lut_iterator++;
    }

    // Check if look-up table already exists
    if (lut_iterator != lut_list->end() &&
        (*lut_iterator)->getStimulationInterval() == stim_interval)
    {
        // Look-up table exists
        lut = *lut_iterator;
    }
    else
    {
        // Create new look-up table
        lut = new LookupTable(nr_stim,stim_interval);

        // Add new look-up table to list
        lut_list->insert(lut_iterator,lut);
    }

    // Return pointer to look-up table
    return (lut);
}
        

// Method to get pointer to look-up table to read
LookupTable *LookupTableManager::getLookupTableRead 
                                 (int nr_stim, Time stim_interval)
{
    // Declarations
    LookupTable                  *lut;          // Look-up table
    list<LookupTable*>           *lut_list;     // List of look-up tables
    list<LookupTable*>::iterator  lut_iterator; // List iterator

    // Check whether corresponding list of look-up tables exists
    if (nr_stim >= nr_stim_min && nr_stim <= nr_stim_max)
    {
        // Use list of look-up tables with same number of stimulations
        lut_list = (*lookuptables)[nr_stim % MAXNRLOOKUPTABLES];
    }
    else  // nr_stim < nr_stim_min OR nr_stim > nr_stim_max
    {
        // Print warning message once for each number of stimulations
        if (nr_stim_warn < nr_stim)
        {
            // Print warning message
            cerr << "WARNING: No look-up table to read for ";
            cerr << "number of stimulations " << nr_stim << "!\n";

            // Increase number of stimulations to warn for
            nr_stim_warn++;
        }

        if (nr_stim < nr_stim_min)
        {
            // Use list of look-up tables for minimum nr of stimulations
            lut_list = (*lookuptables)[nr_stim_min % MAXNRLOOKUPTABLES];
        }
        else // nr_stim > nr_stim_max
        {
            // Use list of look-up tables for maximum nr of stimulations
            lut_list = (*lookuptables)[nr_stim_max % MAXNRLOOKUPTABLES];
        }
    }

    // Recover look-up table from list for corresponding nr of stimulations
    if (!lut_list->empty())
    {
        // Return look-up table for stimulation interval at least the
        // required stimulation interval
        lut_iterator = lut_list->begin();
        while (lut_iterator != lut_list->end() &&
               (*lut_iterator)->getStimulationInterval() < stim_interval)
        {
            lut_iterator++;
        }

        // Check for end of list
        if (lut_iterator == lut_list->end())
        {
            lut_iterator--;
        }

        // Assign pointer to corresponding look-up table
        lut = *lut_iterator;
    }
    else
    {
        // Empty list of look-up tables
        cerr << "ERROR: empty list of look-up tables for ";
        cerr << "number of stimulations " << nr_stim << "\n";
        throw Error (ERR_NOTINITIALIZED);
        lut = NULL;
    }
    
    // Return pointer to look-up table
    return (lut);
}


// Method to print state of look-up table manager
void LookupTableManager::print()
{
    // Declarations
    list<LookupTable*>           *lut_list;     // List of look-up tables
    list<LookupTable*>::iterator  lut_iterator; // List iterator

    // Print minimum and maximum number of stimulations
    cout << "Look-up tables available for number of stimulations ranging ";
    cout << "from " << nr_stim_min << " through " << nr_stim_max << "\n";

    // Print stimulation intervals for each number of stimulations
    for (int i = nr_stim_min; i <= nr_stim_max; i++)
    {
        // Print number of stimulations for list of look-up tables
        cout << "Nr stimulations " << i << ": ";

        // Print stimulation intervals of all look-up tables in list
        lut_list = (*lookuptables)[i % MAXNRLOOKUPTABLES];
        lut_iterator = lut_list->begin();
        while (lut_iterator != lut_list->end())
        {
            cout << (*lut_iterator)->getStimulationInterval() << "  ";
            lut_iterator++;
        }

        // New line
        cout << "\n";
    }
}


// Method to create look-up tables for certain membrane behaviour
void LookupTableManager::create (Specification *spec, MemType memtype)
{
    // Declarations
    LookupTable        *lut;      // Look-up table
    list<LookupTable*> *lut_list; // List of look-up tables

    // Consistincy check
    if (spec == NULL)
    {
        throw Error (ERR_NOTINITIALIZED);
    }

    // Create one look-up table for membrane behaviour
    lut = new LookupTable(spec,memtype);

    // Insert look-up table at end of first list of look-up tables
    lut_list = (*lookuptables)[0];
    if (lut_list != NULL)
    {
        lut_list->insert(lut_list->end(),lut);
    }
    else
    {
        throw Error (ERR_NOTINITIALIZED);
    }

    // Set minimum and maximum number of stimulations
    nr_stim_min = 0;
    nr_stim_max = 0;
}


// Method to write look-up tables to file
void LookupTableManager::write (string filename)
{
    // Declarations
    string   lutfilename;                      // Look-up table file name (C++)
    char     c_lutfilename[MAXNAMLEN];         // LUT filename (C)
    time_t   timestamp;                        // Date and time for file header
	char     datetime[MAXNAMLEN];              // String to store date and time
    int      nr_lookuptables;                  // Number of look-up tables
    int      nr_lut_files;                     // Number of look-up table files
    list<LookupTable*> *lut_list;              // List of look-up tables
    list<LookupTable*>::iterator lut_iterator; // List iterator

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
    file << "% Look-up table manager file : " << filename << "\n";
    file << "% Created by CardioSimulator\n";
    file << "% " << datetime << "\n";

    // Write minimum number of stimulations to file
    file << "% Minimum number of stimulations\n";
    file << nr_stim_min << "\n\n";

    // Write maximum number of stimulations to file
    file << "% Maximum number of stimulations\n";
    file << nr_stim_max << "\n\n";

    // Count number of look-up table files
    nr_lut_files = 0;

    // Write stimulation intervals for each number of stimulations
    for (int i = nr_stim_min; i <= nr_stim_max; i++)
    {
        // Write number of stimulations for list of look-up tables
        file << "% Number of stimulations " << i << ":\n";

        // Count number of look-up tables in list
        lut_list = (*lookuptables)[i % MAXNRLOOKUPTABLES];
        nr_lookuptables = 0;
        lut_iterator = lut_list->begin();
        while (lut_iterator != lut_list->end())
        {
            nr_lookuptables++;
            lut_iterator++;
        }

        // Count total number of look-up tables
        nr_lut_files += nr_lookuptables;

        // Write number of look-up tables to file
        file << "% Number of look-up tables :\n";
        file << nr_lookuptables << "\n";

        // Write stimulation intervals of all look-up tables in list
        file << "% Stimulation intervals :\n";
        lut_iterator = lut_list->begin();
        while (lut_iterator != lut_list->end())
        {
            file << (*lut_iterator)->getStimulationInterval() << "\t";
            lut_iterator++;
        }

        // New line
        file << "\n\n";
    }

    // Write total number of look-up tables to file
    file << "% Total number of look-up tables:\n";
    file << nr_lut_files << "\n\n";

    // End of file
    file << "% End of look-up table manager file: ";
    file << filename << "\n";

    // Close look-up table manager file
    file.close();

    // Write look-up tables to file
    nr_lut_files = 0;
    for (int i = nr_stim_min; i <= nr_stim_max; i++)
    {
        // Write look-up tables in list to file
        lut_list = (*lookuptables)[i % MAXNRLOOKUPTABLES];
        lut_iterator = lut_list->begin();
        while (lut_iterator != lut_list->end())
        {
            // Construct file name for look-up table
            snprintf(c_lutfilename, sizeof(c_lutfilename), "%s%d", filename.c_str(), nr_lut_files); // C
            lutfilename = string(c_lutfilename);                           // C++
            nr_lut_files++;

            // Save look-up table to file
            CALL((*lut_iterator)->write(lutfilename),ERR_WRITEERR);

            // Next look-up table
            lut_iterator++;
        }
    }
}


// Method to read look-up tables from file
void LookupTableManager::read (string filename)
{
    // Declarations
    Scanner            *scanner;            // Scanner
    string              lutfilename;        // Look-up table file name (C++)
    char                c_lutfilename[MAXNAMLEN]; // LUT file name (C)
    int                 nr_lookuptables;    // Number of look-up tables
    int                 nr_lut_files;       // Number of look-up table files
    int                 total_nr_lut_files; // Total nr of look-up table files
    Time                stim_interval;      // Stimulation interval
    LookupTable        *lut;                // Look-up table
    list<LookupTable*> *lut_list;           // List of look-up tables
    list<LookupTable*>::iterator lut_iterator; // List iterator

    // Open look-up table manager file and initialize scanner
    scanner = new Scanner();
    CALL(scanner->openFile(filename),ERR_OPENERR);

    // Read minimum number of stimulations from file
    nr_stim_min = scanner->expectInt();

    // Read maximum number of stimulations from file
    nr_stim_max = scanner->expectInt();

    // Read stimulation intervals and create look-up tables
    nr_lut_files = 0;
    for (int i = nr_stim_min; i <= nr_stim_max; i++)
    {
        // Set pointer to list of look-up tables
        lut_list = (*lookuptables)[i % MAXNRLOOKUPTABLES];

        // Consistency check
        if (lut_list == NULL) 
        {
            throw Error (ERR_NOTINITIALIZED);
        }

        // Read number of look-up tables for number of stimulations
        nr_lookuptables = scanner->expectInt();

        // Count number of look-up table files to read
        nr_lut_files += nr_lookuptables;

        // Read stimulation intervals and create look-up tables
        for (int j = 0; j < nr_lookuptables; j++)
        {
            // Read stimulation interval
            stim_interval = (Time) scanner->expectInt();

            // Create look-up table
            lut = new LookupTable(i,stim_interval);

            // Add look-up table at end of list of look-up tables
            lut_list->insert(lut_list->end(),lut);
        }
    }

    // Check total number of look-up table files to read
    total_nr_lut_files = scanner->expectInt();
    if (nr_lut_files != total_nr_lut_files)
    {
        // Print warning message
        cerr << "WARNING: Wrong number of look-up table files\n";
    }

    // Close look-up table manager file
    CALL (scanner->closeFile(),ERR_FUNCERROR);

    // Destroy scanner
    delete scanner;

    // Read look-up tables from file
    nr_lut_files = 0;
    for (int i = nr_stim_min; i <= nr_stim_max; i++)
    {
        // Read look-up tables in list from file
        lut_list = (*lookuptables)[i % MAXNRLOOKUPTABLES];
        lut_iterator = lut_list->begin();
        while (lut_iterator != lut_list->end())
        {
            // Construct file name for look-up table
            snprintf(c_lutfilename, sizeof(c_lutfilename), "%s%d", filename.c_str(), nr_lut_files); // C
            lutfilename = string(c_lutfilename);                           // C++
            nr_lut_files++;

            // Read look-up table from file
            CALL((*lut_iterator)->read(lutfilename),ERR_OPENERR);

            // Next look-up table
            lut_iterator++;
        }
    }
}
