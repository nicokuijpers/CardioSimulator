#include <iostream>
#include <fstream>
#include <string>
#include <ctime>
#include "settings.h"
#include "circsettings.h"
#include "control.h"
#include "error.h"
#include "tokens.h"
#include "scanner.h"

/*---------------------------------------------------------------+
| Class: Control                                                 |
| Class to store simulation control parameters.                  |
|                                                                |
| Nico Kuijpers, November 10, 2000                               |
| Eindhoven University of Technology                             |
|                                                                |
| Bug fix: destroy scanner in method read()                      |
| Nico Kuijpers, December 14, 2001                               |
|                                                                |
| Extra functionality added                                      |
| Nico Kuijpers, January 10, 2002                                |
|                                                                |
| Initial settings changed                                       |
| Nico Kuijpers, July 29, 2002                                   |
|                                                                |
| Adapted for triangular mesh and hierarchical simulation graph  |
| Nico Kuijpers, January 30, 2004                                |
|                                                                |
| User control of showdisplay flag                               |
| Nico Kuijpers, January 31, 2007                                |
|                                                                |
| Parameter maxdiffvmem added                                    |
| Nico Kuijpers, May 10, 2007                                    |
|                                                                |
| Parameter startmonitortime added                               |
| Parameter saveacttimestep added                                |
| Nico Kuijpers, August 15, 2008                                 |
|                                                                |
| Adapted for multiple tissues in one simulation                 |
| Nico Kuijpers, December 29, 2009                               |
|                                                                |
| Adapted for simulation of circulation (CircAdapt)              |
| Nico Kuijpers, December 31, 2009                               |
|                                                                |
| File name for Rice Model parameters                            |
| Nico Kuijpers, June 19, 2010                                   |
+---------------------------------------------------------------*/

// Constructor
Control::Control() 
{
    // Default initialization
    initialize();
}


// Constructor
Control::Control (string filename)
{
    // Default initialization
    initialize();

    // Read simulation control parameters from file
    CALL (read(filename),ERR_READERR);
}


// Private method for default initialization
// This method should be called by constructors only
void Control::initialize()
{
    // Initialize simulation control parameters
    start_time          = DEFSTARTTIME;
    total_time          = DEFTOTALTIME;
    small_timestep      = SMALLTIMESTEP;
    medium_timestep     = MEDIUMTIMESTEP;
    large_timestep      = LARGETIMESTEP;
    small_mem_timestep  = SMALLMEMTIMESTEP;
    medium_mem_timestep = MEDIUMMEMTIMESTEP;
    large_mem_timestep  = LARGEMEMTIMESTEP;
    mechanics_timestep  = MECHANICSTIMESTEP;
    display_timestep    = DEFDISPLAYTIMESTEP;
    save_timestep       = DEFSAVETIMESTEP;
    act_timestep        = DEFACTTIMESTEP;
    log_timestep        = DEFLOGTIMESTEP;
	start_monitor_time  = DEFSTARTMONITORTIME;
    maxnriter           = MAXNRITER;
    mednriter           = MEDNRITER;
    minnriter           = MINNRITER;
    iterfactor          = ITERFACTOR;
    memcurfactor        = MEMCURFACTOR;
    maxtolerance        = MAXTOLERANCE;
    avertolerance       = AVERTOLERANCE;
    maxdiffvmem         = MAXDIFFVMEM;
    isometriccorrect    = ISOMETRICCORRECT;
    isotoniccorrect     = ISOTONICCORRECT;
    isotoniccorrectnode = ISOTONICCORRECTNODE;
	nrtissues           = NRTISSUES;
    nrlayers            = NRLAYERS;
    nrlevels            = NRLEVELS;
    frequency           = FREQUENCY;
    usebidomain         = true;
    useconjgrad         = false;
    useimplicitscheme   = false;
    usesolver           = false;
	loadcirculationfile = false;
    loadspecfile        = false;
    loadconfigfile      = false;
    loadsimulationgraph = false;
    loadtriangularmesh  = false;
    loadremodelingstate = false;
    loadlogfile         = false;
    loadlutfile         = false;
	loadricemodelfile   = false;
    loadstatefiles      = false;
    showdisplay         = true;
    savestatefiles      = true;
    savelogfiles        = true;

    // Initialize input/output file names
	circulationfilename = CIRCFILENAME;
    specfilename        = DEFSPECNAME;
    configfilename      = DEFCONFIGNAME;
    simgraphfilename    = DEFSIMGRAPHNAME;
    meshfilename        = DEFMESHFILENAME;
    remodelingfilename  = DEFSTATEFILENAME;
    statefilename       = DEFSTATEFILENAME;
    logfilename         = DEFLOGFILENAME;
    lutfilename         = DEFLUTFILENAME;
	ricemodelfilename   = DEFRICEMODELFILENAME;
    outputfilename      = DEFOUTPUTNAME;

    // Initialize display settings
    displaychoice       = DISPLAYSTATE;
    displayzoom         = DISPLAYZOOM;
    displaycenterx      = DISPLAYCENTERX;
    displaycentery      = DISPLAYCENTERY;
    updatenodeposition  = UPDATENODEPOSITION;
}


// Destructor
Control::~Control() 
{
    // Nothing
}


// Method to print simulation control parameters on screen
void Control::print() 
{
    // Print simulation control parameters on screen
    cout << "Time when simulation starts : " << start_time << "\n";
    cout << "Total simulation time       : " << total_time << "\n";
    cout << "Small simulation time step  : " << small_timestep << "\n";
    cout << "Medium simulation time step : " << medium_timestep << "\n";
    cout << "Large simulation time step  : " << large_timestep << "\n";
    cout << "Small membrane time step    : " << small_mem_timestep << "\n";
    cout << "Medium membrane time step   : " << medium_mem_timestep << "\n";
    cout << "Large membrane time step    : " << large_mem_timestep << "\n";
    cout << "Mechanics time step         : " << mechanics_timestep << "\n";

    if (showdisplay)
    {
        cout << "Display update time         : " << display_timestep << "\n";
    }
    if (savestatefiles)
    {
        cout << "Time between two sim files  : " << save_timestep << "\n";
    }
    if (savelogfiles)
    {
        cout << "Time between two act files  : " << act_timestep << "\n";
        cout << "Time between two log files  : " << log_timestep << "\n";
    }

	// Print start time for monitor files
    cout << "Start time for monitor files: " << start_monitor_time << "\n";

    // Print number of extra iterations to update potentials
    cout << "Maximum number of iterations: " << maxnriter << "\n";
    cout << "Medium number of iterations : " << mednriter << "\n";
    cout << "Minimum number of iterations: " << minnriter << "\n";

    // Print Jacobi iteration factor and membrane current factor
    cout << "Jacobi iteration factor     : " << iterfactor << "\n";
    cout << "Membrane current factor     : " << memcurfactor << "\n";

    // Print tolerance for maximum and average error (iterative methods)
    cout << "Tolerance for maximum error : " << maxtolerance << "\n";
    cout << "Tolerance for average error : " << avertolerance << "\n";

    // Print maximum difference in membrane potential (implicit methods)
    cout << "Maximum difference in Vmem  : " << maxdiffvmem << "\n";

    // Print correction parameters for cardiomechanics simulation
    cout << "Isometric correction        : " << isometriccorrect << "\n";
    cout << "Isotonic correction         : " << isotoniccorrect << "\n";
    cout << "Isotonic correction node    : " << isotoniccorrectnode << "\n";

	// Print number of tissues in simulation
	cout << "Number of tissues           : " << nrtissues << "\n";

    // Print input/output file names on screen
	if (loadcirculationfile)
	{
		cout << "Circulation file            : " << circulationfilename << "\n";
	}
    if (loadspecfile)
    {
        cout << "Specification file          : " << specfilename << "\n";
    }
    if (loadconfigfile)
    {
        cout << "Configuration file          : " << configfilename << "\n";
    }
    if (loadsimulationgraph)
    {
        cout << "Simulation graph base name  : " << simgraphfilename << "\n";
        cout << "Number of layers            : " << nrlayers << "\n";
        cout << "Number of levels            : " << nrlevels << "\n";
    }
    if (loadtriangularmesh)
    {
        cout << "Triangular mesh file        : " << meshfilename << "\n";
        cout << "Number of levels            : " << nrlevels << "\n";
        cout << "Frequency                   : " << frequency << "\n";
    }
    if (loadremodelingstate)
    {
        cout << "Remodeling state file       : " << remodelingfilename << "\n";
    }
    if (loadlogfile) 
    {
        cout << "Simulation log file         : " << logfilename << "\n";
    }
    if (loadlutfile)
    {
        cout << "Look-up table file          : " << lutfilename << "\n";
    }
	if (loadricemodelfile)
    {
        cout << "Rice Model parameters file  : " << ricemodelfilename << "\n";
    }
    if (loadstatefiles) 
    {
        cout << "Simulation state files      : " << statefilename << "\n";
    }
    cout << "Base name for output files  : " << outputfilename << "\n";
    if (usebidomain)
    {
        cout << "Bidomain simulation\n";
    }
    else
    {
        cout << "Monodomain simulation\n";
    }
    if (useconjgrad)
    {
        cout << "Conjugate Gradient method\n";
    }
    else
    {
        cout << "Jacobi iteration method\n";
    }
    if (useimplicitscheme)
    {
        cout << "Implicit numerical scheme\n";
    }
    else
    {
        cout << "Explicit numerical scheme\n";
    }
    if (usesolver)
    {
        cout << "Use solver to solve bidomain equations\n";
    }

    // Print display settings
    if (showdisplay)
    {
        // Show display during simulation
        cout << "Show display                : yes\n";
        cout << "Display choice              : " << displaychoice << "\n";
        cout << "Display zoom factor         : " << displayzoom << "\n";
        cout << "Display center (x-position) : " << displaycenterx << "\n";
        cout << "Display center (y-position) : " << displaycentery << "\n";
        if (updatenodeposition)
        {
            // Position of node on display will be updated during simulation
            cout << "Update node position        : yes\n";
        }
        else
        {
            // Position of node on display will not be updated
            cout << "Update node position        : no\n";
        }
    }
    else
    {
        // No display during simulation
        cout << "Show display                : no\n";
    }
}


// Method to write simulation control parameters to file
void Control::write(string filename) 
{
    // Declarations
    time_t  timestamp;             // Date and time
    char    datetime[MAXNAMLEN];   // String to store date and time

    // Write message to screen
    cout << "Write simulation control parameters to file " << filename << "\n";

    // Open simulation parameters file to write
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
    file << "% Simulation control parameters file: " << filename << "\n";
    file << "% Created by CardioSimulator\n";
	file << "% " << datetime << "\n";

    // Write simulation control parameters to file
    file << "% Simulation control:\n";
    file << "starttime         : " << (int) start_time << "\n";
    file << "totaltime         : " << (int) total_time << "\n";
    file << "smalltimestep     : " << (int) small_timestep << "\n";
    file << "mediumtimestep    : " << (int) medium_timestep << "\n";
    file << "largetimestep     : " << (int) large_timestep << "\n";
    file << "smallmemtimestep  : " << (int) small_mem_timestep << "\n";
    file << "mediummemtimestep : " << (int) medium_mem_timestep << "\n";
    file << "largememtimestep  : " << (int) large_mem_timestep << "\n";
    file << "mechanicstimestep : " << (int) mechanics_timestep << "\n";

    // Write display update time to file
    file << "displaytimestep   : " << (int) display_timestep << "\n";

    // Write time between two simulation files
    if (savestatefiles)
    {
        file << "savetimestep      : " << (int) save_timestep << "\n";
    }
    else
    {
        file << "% savetimestep      :\n";
    }

    // Write time between two activation files and log files
    if (savelogfiles)
    {
        file << "acttimestep       : " << (int) act_timestep << "\n";
        file << "logtimestep       : " << (int) log_timestep << "\n";
    }
    else
    {
        file << "% acttimestep       :\n";
        file << "% logtimestep       :\n";
    }

	// Write start time for monitor files to file
    file << "startmonitortime  : " << start_monitor_time << "\n";

    // Write number of extra iterations to file
    file << "maximumnriter     : " << maxnriter << "\n";
    file << "mediumnriter      : " << mednriter << "\n";
    file << "minimumnriter     : " << minnriter << "\n";
    file << "\n";

    // Write Jacobi iteration factor and membrane current factor to file
    file << "% Iterion factor for explicit Jacobi iteration method\n";
    file << "% Default value for iterfactor is " << ITERFACTOR << "\n";
    file << "iterfactor        : " << iterfactor << "\n";
    file << "\n";

    // Write membrane current factor to control influence of adjacent nodes
    file << "% Membrane current factor to control influence of adjacent\n";
    file << "% nodes on membrane current\n";
    file << "% Use value 0.0 for fine grid and 0.3 for coarse grid\n";
    file << "memcurfactor      : " << memcurfactor << "\n";
    file << "\n";

    // Write tolerance for maximum and average error to file
    file << "% Tolerance for maximum and average error (iterative methods)\n";
    file << "% Default maximum tolerance is " << MAXTOLERANCE << "\n";
    file << "% Default average tolerance is " << AVERTOLERANCE << "\n";
    file << "maxtolerance      : " << maxtolerance << "\n";
    file << "avertolerance     : " << avertolerance << "\n";
    file << "\n";

    // Write maximum difference in membrane potential to file
    file << "% Maximum difference in membrane potential between two\n";
    file << "% successive iterations (stop criterion for implicit methods)\n";
    file << "% Default maximum difference in Vmem is " << MAXDIFFVMEM << "\n";
    file << "maxdiffvmem       : " << maxdiffvmem << "\n";
    file << "\n";

    // Write correction parameters for cardiomechanics simulation
    file << "% Correction parameters to correct for deviations from applied\n";
    file << "% isometric stretch or isotonic force (cardiomechanics)\n";
    file << "% Correction parameters must have values ";
    file << "between " << MINCORRECTION << " and " << MAXCORRECTION << "\n";
    file << "% Default isometric correction is      : ";
    file << ISOMETRICCORRECT << "\n";
    file << "% Default isotonic correction is       : ";
    file << ISOTONICCORRECT << "\n";
    file << "% Default isotonic correction for node : ";
    file << ISOTONICCORRECTNODE << "\n";
    file << "isometriccorrect    : " << isometriccorrect << "\n";
    file << "isotoniccorrect     : " << isotoniccorrect << "\n";
    file << "isotoniccorrectnode : " << isotoniccorrectnode << "\n";
    file << "\n";

	// Write number of tissues in simulation to file
	file << "% Number of tissues in simulation:\n";
	file << "nrtissues           : " << nrtissues << "\n";
	file << "\n";

	// Write circulation file name to file (CircAdapt)
    file << "% Circulation parameters (CircAdapt):\n";
    if (loadcirculationfile)
    {
        file << "circulationfilename : " << circulationfilename << "\n";
    }
    else
    {
        file << "% circulationfilename :\n";
    }
    file << "\n";

    // Write specification file name to file
    file << "% Specification parameters:\n";
	file << "% For single tissue    : specfilename.spc\n";
	file << "% For multiple tissues : specfilename_X.spc\n"; 
	file << "% Circulation specification for multiple tissues:\n";
	file << "%    X = 0: Left ventricle\n";
	file << "%    X = 1: Left atrium\n";
	file << "%    X = 2: Right ventricle\n";
	file << "%    X = 3: Right atrium\n";
	file << "%    X = 4: Septum of ventricles\n";
    if (loadspecfile)
    {
        file << "specfilename      : " << specfilename << "\n";
    }
    else
    {
        file << "% specfilename      :\n";
    }
    file << "\n";

    // Write configuration file name to file
    file << "% Configuration parameters:\n";
	file << "% For single tissue    : configfilename.cfg\n";
	file << "% For multiple tissues : configfilename_X.cfg\n"; 
	file << "% Circulation configuration for multiple tissues:\n";
	file << "%    X = 0: Left ventricle\n";
	file << "%    X = 1: Left atrium\n";
	file << "%    X = 2: Right ventricle\n";
	file << "%    X = 3: Right atrium\n";
	file << "%    X = 4: Septum of ventricles\n";
    if (loadconfigfile)
    {
        file << "configfilename    : " << configfilename << "\n";
    }
    else
    {
        file << "% configfilename    :\n";
    }
    file << "\n";

    // Write simulation graph file names to file
    file << "% Simulation graph (base file name):\n";
    if (loadsimulationgraph)
    {
        file << "simgraphfilename  : " << simgraphfilename << "\n";
        file << "nrlayers          : " << nrlayers << "\n";
        file << "nrlevels          : " << nrlevels << "\n";
    }
    else
    {
        file << "% simgraphfilename  :\n";
        file << "% nrlayers          :\n";
        file << "% nrlevels          :\n";
    }
    file << "\n";

    // Write triangular mesh file name and parameters to file
    file << "% Triangular mesh:\n";
    if (loadtriangularmesh)
    {
        file << "meshfilename      : " << meshfilename << "\n";
        file << "nrlevels          : " << nrlevels << "\n";
        file << "frequency         : " << frequency << "\n";
    }
    else
    {
        file << "% meshfilename      :\n";
        file << "% nrlevels          :\n";
        file << "% frequency         :\n";
    }
    file << "\n";

    // Write remodeling state file name to file
    file << "% Load simulation state file to initialize electrophysiological\n";
    file << "% remodeling parameters\n";
    if (loadremodelingstate) 
    {
        file << "remodelingfilename : " << remodelingfilename << "\n";
    }
    else
    {
        file << "% remodelingfilename :\n";
    }
    file << "\n";

    // Write simulation state file name to file
    file << "% Load simulation state files to display simulation states\n";
    file << "% and save images. Use statefilename \"example\" to load\n";
    file << "% state files example_000.sim, example_001.sim, etc.\n";
    if (loadstatefiles) 
    {
        file << "statefilename     : " << statefilename << "\n";
    }
    else
    {
        file << "% statefilename     :\n";
    }
    file << "\n";

    // Write simulation log file name to file
    file << "% Initial simulation status:\n";
    if (loadlogfile) 
    {
        file << "logfilename       : " << logfilename << "\n";
    }
    else
    {
        file << "% logfilename       :\n";
    }
    file << "\n";

    // Write look-up table file name to file
    file << "% Look-up tables:\n";
    if (loadlutfile) 
    {
        file << "lutfilename       : " << lutfilename << "\n";
    }
    else
    {
        file << "% lutfilename       :\n";
    }
    file << "\n";

	// Write Rice Model file name to file
    file << "% Rice Model parameters (tissue type file):\n";
    if (loadricemodelfile) 
    {
        file << "ricemodelfilename : " << ricemodelfilename << "\n";
    }
    else
    {
        file << "% ricemodelfilename :\n";
    }
    file << "\n";

    // Write base name for output files to file
    file << "% Base name for output file:\n";
    file << "outputfilename    : " << outputfilename << "\n";
    file << "\n";

    // Write to file whether monodomain or bidomain equations should be used
    file << "% Use bidomain equations (yes/no)\n";
    if (usebidomain)
    {
        file << "usebidomain       : yes\n";
    }
    else
    {
        file << "usebidomain       : no\n";
    }
    file << "\n";

    // Write to file whether Jacobi iteration or Conjugate Gradient method
    // should be used
    file << "% Use Conjugate Gradient method or Jacobi iteration (yes/no)\n";
    if (useconjgrad)
    {
        file << "useconjgrad       : yes\n";
    }
    else
    {
        file << "useconjgrad       : no\n";
    }
    file << "\n";

    // Write to file whether implicit or explicit scheme should be used
    file << "% Use implicit numerical scheme each large time step (yes/no)\n";
    if (useimplicitscheme)
    {
        file << "useimplicitscheme : yes\n";
    }
    else
    {
        file << "useimplicitscheme : no\n";
    }
    file << "\n";

    // Write to file whether solver should be used
    file << "% Use solver to solve bidomain equations (yes/no)\n";
    if (usesolver)
    {
        file << "usesolver         : yes\n";
    }
    else
    {
        file << "usesolver         : no\n";
    }
    file << "\n";

    // Write to file whether display should be shown during simulation
    file << "% Show display during simulation (yes/no)\n";
    if (showdisplay)
    {
        file << "showdisplay       : yes\n";
    }
    else
    {
        file << "showdisplay       : no\n";
    }
    file << "\n";

    // Write choice for displaying state to file
    file << "% Choice for displaying state:\n";
    file << "%  1. Membrane potential     2. Internal potential  ";
    file << "3. External potential\n"; 
    file << "%  4. Membrane current       5. Internal current    ";
    file << "6. External current  \n";
    file << "%  7. Force                  8. Stretch             ";
    file << "9. Sarcomere length\n";
    file << "% 10. Calcium concentration 11. Simulation accuracy\n";
    file << "displaychoice     : " << displaychoice << "\n";
    file << "\n";

    // Write zoom factor and display center to file
    file << "% Display zoom factor and tissue position displayed in center\n";
    file << "% displayzoom >= 1.0 and ";
    file << "0 < displaycenterx < 1 and 0 < displaycentery < 1\n";
    file << "displayzoom       : " << displayzoom << "\n";
    file << "displaycenterx    : " << displaycenterx << "\n";
    file << "displaycentery    : " << displaycentery << "\n";
    file << "\n";

    // Write whether positions of node should be updated
    file << "% Update node position for cardiomechanics simulation (yes/no)\n";
    if (updatenodeposition)
    {
        file << "updatenodeposition : yes\n";
    }
    else
    {
        file << "updatenodeposition : no\n";
    }
    file << "\n";

    // End of file
    file << "% End of simulation control parameters file: ";
    file << filename << "\n";

    // Close simulation control parameters file
    file.close();
}


// Method to read simulation control parameters from file
void Control::read(string filename) 
{
    // Declarations
    Scanner *scanner;
    int      CurSym;   // Internal reference to Current Symbol

    // Open simulation control parameters and initialize scanner
    scanner = new Scanner();
    try
    {
        scanner->openFile(filename);
    }
    catch (Error error)
    {
        // Destroy scanner
        delete scanner;
        scanner = NULL;

        // Generate error message
        throw Error(ERR_OPENERR);
    }

    // Parse simulation control parameters file
    CurSym = scanner->getNextSym();
    while (CurSym != T_EOF) 
    {
        if (scanner->getCurToken() == "starttime")
        {
            scanner->expectSym (T_COLON);
            start_time = (Time) scanner->expectInt();
        }
        else if (scanner->getCurToken() == "totaltime")
        {
            scanner->expectSym (T_COLON);
            total_time = (Time) scanner->expectInt();
        }
        else if (scanner->getCurToken() == "smalltimestep")
        {
            scanner->expectSym (T_COLON);
            small_timestep = (Time) scanner->expectInt();
        }
        else if (scanner->getCurToken() == "mediumtimestep")
        {
            scanner->expectSym (T_COLON);
            medium_timestep = (Time) scanner->expectInt();
        }
        else if (scanner->getCurToken() == "largetimestep")
        {
            scanner->expectSym (T_COLON);
            large_timestep = (Time) scanner->expectInt();
        }
        else if (scanner->getCurToken() == "smallmemtimestep")
        {
            scanner->expectSym (T_COLON);
            small_mem_timestep = (Time) scanner->expectInt();
        }
        else if (scanner->getCurToken() == "mediummemtimestep")
        {
            scanner->expectSym (T_COLON);
            medium_mem_timestep = (Time) scanner->expectInt();
        }
        else if (scanner->getCurToken() == "largememtimestep")
        {
            scanner->expectSym (T_COLON);
            large_mem_timestep = (Time) scanner->expectInt();
        }
        else if (scanner->getCurToken() == "mechanicstimestep")
        {
            scanner->expectSym (T_COLON);
            mechanics_timestep = (Time) scanner->expectInt();
        }
        else if (scanner->getCurToken() == "displaytimestep")
        {
            scanner->expectSym (T_COLON);
            display_timestep = (Time) scanner->expectInt();
            showdisplay = true;
        }
        else if (scanner->getCurToken() == "savetimestep")
        {
            scanner->expectSym (T_COLON);
            save_timestep = (Time) scanner->expectInt();
            savestatefiles = true;
        }
        else if (scanner->getCurToken() == "acttimestep")
        {
            scanner->expectSym (T_COLON);
            act_timestep = (Time) scanner->expectInt();
            savelogfiles = true;
        }
        else if (scanner->getCurToken() == "logtimestep")
        {
            scanner->expectSym (T_COLON);
            log_timestep = (Time) scanner->expectInt();
            savelogfiles = true;
        }
        else if (scanner->getCurToken() == "startmonitortime")
        {
            scanner->expectSym (T_COLON);
            start_monitor_time = (Time) scanner->expectInt();
        }
        else if (scanner->getCurToken() == "maximumnriter")
        {
            scanner->expectSym (T_COLON);
            maxnriter = scanner->expectInt();
        }
        else if (scanner->getCurToken() == "mediumnriter")
        {
            scanner->expectSym (T_COLON);
            mednriter = scanner->expectInt();
        }
        else if (scanner->getCurToken() == "minimumnriter")
        {
            scanner->expectSym (T_COLON);
            minnriter = scanner->expectInt();
        }
        else if (scanner->getCurToken() == "iterfactor")
        {
            scanner->expectSym (T_COLON);
            iterfactor = scanner->expectDouble();
        }
        else if (scanner->getCurToken() == "memcurfactor")
        {
            scanner->expectSym (T_COLON);
            memcurfactor = scanner->expectDouble();
        }
        else if (scanner->getCurToken() == "maxtolerance")
        {
            scanner->expectSym (T_COLON);
            maxtolerance = scanner->expectDouble();
        }
        else if (scanner->getCurToken() == "avertolerance")
        {
            scanner->expectSym (T_COLON);
            avertolerance = scanner->expectDouble();
        }
        else if (scanner->getCurToken() == "maxdiffvmem")
        {
            scanner->expectSym (T_COLON);
            maxdiffvmem = scanner->expectDouble();
        }
        else if (scanner->getCurToken() == "isometriccorrect")
        {
            scanner->expectSym (T_COLON);
            isometriccorrect = scanner->expectDouble();
        }
        else if (scanner->getCurToken() == "isotoniccorrect")
        {
            scanner->expectSym (T_COLON);
            isotoniccorrect = scanner->expectDouble();
        }
        else if (scanner->getCurToken() == "isotoniccorrectnode")
        {
            scanner->expectSym (T_COLON);
            isotoniccorrectnode = scanner->expectDouble();
        }
		else if (scanner->getCurToken() == "nrtissues")
        {
            scanner->expectSym (T_COLON);
            nrtissues = scanner->expectInt();
        }
		else if (scanner->getCurToken() == "circulationfilename")
        {
            scanner->expectSym (T_COLON);
            circulationfilename = scanner->expectString();
            loadcirculationfile = true;
        }
        else if (scanner->getCurToken() == "specfilename")
        {
            scanner->expectSym (T_COLON);
            specfilename = scanner->expectString();
            loadspecfile = true;
        }
        else if (scanner->getCurToken() == "configfilename")
        {
            scanner->expectSym (T_COLON);
            configfilename = scanner->expectString();
            loadconfigfile = true;
        }
        else if (scanner->getCurToken() == "simgraphfilename")
        {
            scanner->expectSym (T_COLON);
            simgraphfilename = scanner->expectString();
            loadsimulationgraph = true;
        }
        else if (scanner->getCurToken() == "meshfilename")
        {
            scanner->expectSym (T_COLON);
            meshfilename = scanner->expectString();
            loadtriangularmesh = true;
        }
        else if (scanner->getCurToken() == "nrlayers")
        {
            scanner->expectSym (T_COLON);
            nrlayers = scanner->expectInt();
        }
        else if (scanner->getCurToken() == "nrlevels")
        {
            scanner->expectSym (T_COLON);
            nrlevels = scanner->expectInt();
        }
        else if (scanner->getCurToken() == "frequency")
        {
            scanner->expectSym (T_COLON);
            frequency = scanner->expectInt();
        }
        else if (scanner->getCurToken() == "remodelingfilename")
        {
            scanner->expectSym (T_COLON);
            remodelingfilename = scanner->expectString();
            loadremodelingstate = true;
        }
        else if (scanner->getCurToken() == "statefilename")
        {
            scanner->expectSym (T_COLON);
            statefilename = scanner->expectString();
            loadstatefiles = true;
        }
        else if (scanner->getCurToken() == "logfilename")
        {
            scanner->expectSym (T_COLON);
            logfilename = scanner->expectString();
            loadlogfile = true;
        }
        else if (scanner->getCurToken() == "lutfilename")
        {
            scanner->expectSym (T_COLON);
            lutfilename = scanner->expectString();
            loadlutfile = true;
        }
		else if (scanner->getCurToken() == "ricemodelfilename")
        {
            scanner->expectSym (T_COLON);
            ricemodelfilename = scanner->expectString();
            loadricemodelfile = true;
        }
        else if (scanner->getCurToken() == "outputfilename")
        {
            scanner->expectSym (T_COLON);
            outputfilename = scanner->expectString();
        }
        else if (scanner->getCurToken() == "usebidomain")
        {
            scanner->expectSym (T_COLON);
            string answer = scanner->expectString();
            usebidomain = (answer == "yes");
        }
        else if (scanner->getCurToken() == "useconjgrad")
        {
            scanner->expectSym (T_COLON);
            string answer = scanner->expectString();
            useconjgrad = (answer == "yes");
        }
        else if (scanner->getCurToken() == "useimplicitscheme")
        {
            scanner->expectSym (T_COLON);
            string answer = scanner->expectString();
            useimplicitscheme = (answer == "yes");
        }
        else if (scanner->getCurToken() == "usesolver")
        {
            scanner->expectSym (T_COLON);
            string answer = scanner->expectString();
            usesolver = (answer == "yes");
        }
        else if (scanner->getCurToken() == "showdisplay")
        {
            scanner->expectSym (T_COLON);
            string answer = scanner->expectString();
            showdisplay = (answer == "yes");
        }
        else if (scanner->getCurToken() == "displaychoice")
        {
            scanner->expectSym (T_COLON);
            displaychoice = scanner->expectInt();
        }
        else if (scanner->getCurToken() == "displayzoom")
        {
            scanner->expectSym (T_COLON);
            displayzoom = scanner->expectDouble();
        }
        else if (scanner->getCurToken() == "displaycenterx")
        {
            scanner->expectSym (T_COLON);
            displaycenterx = scanner->expectDouble();
        }
        else if (scanner->getCurToken() == "displaycentery")
        {
            scanner->expectSym (T_COLON);
            displaycentery = scanner->expectDouble();
        }
        else if (scanner->getCurToken() == "updatenodeposition")
        {
            scanner->expectSym (T_COLON);
            string answer = scanner->expectString();
            updatenodeposition = (answer == "yes");
        }
        else 
        {
            // Parse error
            cout << "\nstarttime, totaltime, smalltimestep, mediumtimestep, ";
            cout << "largetimestep,\n";
            cout << "smallmemtimestep, mediummemtimestep, largememtimestep, ";
            cout << "displaytimestep,\n";
            cout << "savetimestep, acttimestep, logtimestep, startmonitortime,\n";
			cout << "maximumnriter, mediumnriter, minimumnriter,\n";
            cout << "iterfactor, memcurfactor, maxtolerance, avertolerance,\n";
            cout << "maxdiffvmem, isometriccorrect, isotoniccorrect, ";
            cout << "isotoniccorrectnode, nrtissues\n";
            cout << "specfilename, configfilename, ";
            cout << "simgraphfilename, meshfilename,\n";
            cout << "nrlayers, nrlevels, frequency, statefilename, ";
            cout << "logfilename, lutfilename,\n";
			cout << "ricemodelfilename, outputfilename,\n";
            cout << "usebidomain, useimplicitscheme, usesolver,";
            cout << "showdisplay, displaychoice,\n";
            cout << "displayzoom, displaycenterx, displaycentery";
            cout << "or updatenodeposition\n ";
            cout << "expected at line " << scanner->getCurLine() << "\n";
        }
        CurSym = scanner->getNextSym();
    } // while

    // Close simulation control parameters file
    CALL (scanner->closeFile(),ERR_FUNCERROR);

    // Destroy scanner
    delete scanner;
    scanner = NULL;

    // Do not show display when simulation graph or mesh is loaded from file
    if (loadsimulationgraph || loadtriangularmesh)
    {
        showdisplay = false;
    }

    // Consistency check on times
    if (medium_timestep % small_timestep != 0)
    {
        cout << "Medium time step should be multiple of small time step!\n";
        medium_timestep = small_timestep;
    }

    if (large_timestep % medium_timestep != 0)
    {
        cout << "Large time step should be multiple of medium time step!\n";
        large_timestep = 10 * medium_timestep;
    }

    if (display_timestep % large_timestep != 0)
    {
        if (showdisplay)
        {
            cout << "Display update time should be multiple of ";
            cout << "large time step!\n";
        }
        display_timestep = large_timestep;
    }

    if (save_timestep % display_timestep != 0)
    {
        if (savestatefiles)
        {
            cout << "Time between two savings should be multiple of ";
            cout << "display update time step!\n";
        }
        save_timestep = 10 * display_timestep;
    }

    if (act_timestep % display_timestep != 0)
    {
        if (savelogfiles)
        {
            cout << "Time between two activation files should be ";
            cout << "multiple of display update time step!\n";
        }
        act_timestep = 100 * display_timestep;
    }

    if (log_timestep % display_timestep != 0)
    {
        if (savelogfiles)
        {
            cout << "Time between two loggings should be multiple of ";
            cout << "display update time step!\n";
        }
        log_timestep = 100 * display_timestep;
    }

    // Consistency check on small membrane time step
    if (small_mem_timestep % small_timestep != 0)
    {
        cout << "Small membrane time step should be multiple of ";
        cout << "small simulation time step!\n";
        small_mem_timestep = small_timestep;
    }

    // Consistency check on medium membrane time step
    if (medium_mem_timestep % medium_timestep != 0)
    {
        cout << "Medium membrane time step should be multiple of ";
        cout << "medium simulation time step!\n";
        small_mem_timestep = small_timestep;
        medium_mem_timestep = medium_timestep;
    }

    // Consistency check on large membrane time step
    if (large_mem_timestep % large_timestep != 0)
    {
        cout << "Large membrane time step should be multiple of ";
        cout << "large simulation time step!\n";
        small_mem_timestep = small_timestep;
        medium_mem_timestep = medium_timestep;
        large_mem_timestep = large_timestep;
    }

    // Consistency check on time step for mechanical behaviour
    if (mechanics_timestep % small_mem_timestep != 0)
    {
        cout << "Time step for mechanical behaviour should be ";
        cout << "multiple of small membrane time step!\n";
        mechanics_timestep = small_mem_timestep;
    }
    
    // Consistency check on number of extra iterations (maximum and medium)
    if (maxnriter % mednriter != 0)
    {
        cout << "Maximum number of iterations should be multiple of ";
        cout << "medium number of iterations!\n";
        maxnriter = 2*mednriter;
    }

    // Consistency check on number of extra iterations (medium and minimum)
    if (mednriter % minnriter != 0)
    {
        cout << "Medium number of iterations should be multiple of ";
        cout << "minimum number of iterations!\n";
        minnriter = 1;
    }

	// Consistency check on number of tissues in simulation
	if (nrtissues < 0)
    {
        cout << "Number of tissues must be at least 0\n";
        nrtissues = NRTISSUES;
    }
    else if (nrtissues > MAXNRTISSUES)
    {
        cout << "Maximum number of tissues is " << MAXNRTISSUES << "\n";
        nrtissues = MAXNRTISSUES;
    }
    
    // Consistency check on number of layers
    if (nrlayers < 1)
    {
        cout << "Minimum number of layers is 1\n";
        nrlayers = NRLAYERS;
    }
    else if (nrlayers > MAXNRLAYERS)
    {
        cout << "Maximum number of layers is " << MAXNRLAYERS << "\n";
        nrlayers = MAXNRLAYERS;
    }

    // Consistency check on number of levels
    if (nrlevels < 1)
    {
        cout << "Minimum number of levels is 1\n";
        nrlevels = NRLEVELS;
    }
    else if (nrlevels > MAXNRLEVELS)
    {
        cout << "Maximum number of levels is " << MAXNRLEVELS << "\n";
        nrlevels = MAXNRLEVELS;
    }

    // Consistency check on frequency
    if (frequency < 1)
    {
        cout << "Minumum frequency is 1\n";
        frequency = FREQUENCY;
    }

    // Consistency check on correction parameter for isometric simulation
    if (isometriccorrect < MINCORRECTION || isometriccorrect > MAXCORRECTION)
    {
        cout << "Correction parameter for isometric simulation between ";
        cout << MINCORRECTION << " and " << MAXCORRECTION << "\n";
        isometriccorrect = 
            min(max(MINCORRECTION,isometriccorrect),MAXCORRECTION);
    }

    // Consistency check on correction parameter for isotonic simulation
    if (isotoniccorrect < MINCORRECTION || isotoniccorrect > MAXCORRECTION)
    {
        cout << "Correction parameter for isotonic simulation between ";
        cout << MINCORRECTION << " and " << MAXCORRECTION << "\n";
        isotoniccorrect = 
            min(max(MINCORRECTION,isotoniccorrect),MAXCORRECTION);
    }

    // Consistency check on correction parameter for isotonic force
    // applied to node
    if (isotoniccorrectnode < MINCORRECTION || 
        isotoniccorrectnode > MAXCORRECTION)
    {
        cout << "Correction parameter for isotonic force applied to node";
        cout << " between " << MINCORRECTION;
        cout << " and " << MAXCORRECTION << "\n";
        isotoniccorrectnode = 
            min(max(MINCORRECTION,isotoniccorrectnode),MAXCORRECTION);
    }
}
