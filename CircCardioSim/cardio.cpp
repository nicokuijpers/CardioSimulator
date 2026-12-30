#include <iostream>
#include <fstream>
#include <string>
#include <cstdio>
#include <cmath>
#include <list>
#include "settings.h"           // Definitions and settings
#include "error.h"              // Error handling
#include "control.h"            // Simulation control parameters
#include "specification.h"      // Specification parameters
#include "configuration.h"      // Configuration parameters
#include "tissue.h"             // Base class tissue
#include "visualtissue.h"       // Visual tissue
#include "triangulartissue.h"   // Triangular tissue
#include "bricktissue.h"        // Brick wall tissue
#include "blocktissue.h"        // Block tissue
#include "linetissue.h"         // Line tissue
#include "display.h"            // Graphical display
#include "display_sfml.h"       // Graphical display using SFML
#include "monitor.h"            // Monitor files
#include "scheduler.h"          // Scheduler
#include "lookuptablemanager.h" // Lookup table manager
#include "computation.h"        // Computation data file
#include "communicator.h"       // Base class communicator
#include "node.h"               // Node
#include "fiber.h"              // Fiber
#include "circulation.h"        // CircAdapt Circulation
#include "tissuetype.h"         // Tissue type for Rice Model parameters
#include "circsettings.h"		// Definitions of circadapt circulation

#ifdef PARALLEL
#include "mpicommunicator.h"    // MPI implementation of communicator
#endif

// Cardio simulator main program
int main (int argc, char* argv[]) 
{
    // Declaration
    Specification      *spec;         // Specification for tissue creation
    Configuration      *config;       // Configuration for tissue
    Tissue             *tissue;       // Tissue to be simulated
    Control            *control;      // Simulation control parameters
    Monitor            *monitor;      // Create monitor file
    Display            *display;      // Display simulation status
    Scheduler          *scheduler;    // Scheduler
    LookupTableManager *lutman;       // Look-up table manager
    Computation        *computation;  // Create computation data file
    Communicator       *communicator; // Inter process communication
	Circulation        *circulation;  // Circulation (CircAdapt)
	TissueType         *tt_ricemodel; // Tissue type for Rice Model parameters

	// Declaration of lists of pointers
	list<Specification*> *specList;        // List of pointers to specifications
	list<Configuration*> *configList;      // List of pointers to configurations
	list<Monitor*>       *monitorList;     // List of pointers to monitors
	list<Scheduler*>     *schedulerList;   // List of pointers to schedulers
	list<Computation*>   *computationList; // List of pointers to computations
	list<Tissue*>        *tissueList;      // List of pointers to tissues

	// Declaration of iterators over lists of pointers
	list<Specification*>::iterator spec_it;  // Iterator for list of specifications
	list<Configuration*>::iterator conf_it;  // Iterator for list of configurations
	list<Monitor*>::iterator       mon_it;   // Iterator for list of monitors
	list<Scheduler*>::iterator     sched_it; // Iterator for list of schedulers
	list<Computation*>::iterator   comp_it;  // Iterator for list of computations
	list<Tissue*>::iterator        tis_it;   // Iterator for list of tissues

    // Declaration of simulation variables
    Time    simtime;           // Simulation time
    Time    starttime;         // Start simulation time
    Time    endtime;           // End simulation time
    Time    smalltimestep;     // Small simulation time step
    Time    mediumtimestep;    // Medium simulation time step
    Time    largetimestep;     // Large simulation time step
    Time    smallmemtimestep;  // Small membrane simulation time step
    Time    mediummemtimestep; // Medium membrane simulation time step
    Time    largememtimestep;  // Large membrane simulation time step
    Time    displaytimestep;   // Display update time
    Time    savetimestep;      // Time between two simulation files
    Time    acttimestep;       // Time between two activation files
    Time    logtimestep;       // Time between two log files
	Time    startmonitortime;  // Start time for monitor files
    Time    mechanicstimestep; // Time step for mechanical behaviour
	Time    heartbeattime;     // Duration of one heart beat (CircAdapt)
	int     heartbeat;         // Current heart beat (CircAdapt)
    int     maxnriter;         // Maximum number of iterations
    int     mednriter;         // Medium number of iterations
    int     minnriter;         // Minimum number of iterations
	int     nr_tissues;        // Number of tissues

    // Declaration of variables for display settings
    double displaystretch, displayscale, displayzoom, centerx, centery;
    int    offsetx, offsety;

    // Tissue length and tissue width in pixels
    int tissuelength = 0;
    int tissuewidth = 0;

    // Display width and display height in pixels
    int displaywidth = 0;
    int displayheight = 0;

    // Declaration of strings to construct file names
    string  controlfilename;                 // Input sim ctrl file name (C++)
    string  inputstatefilename;              // Input state file name (C++)
    char    c_inputstatefilename[MAXNAMLEN]; // Input state file name (C)
    string  basefilename;                    // Output file base name (C++)
    char    c_basefilename[MAXNAMLEN];       // Output file base name (C)
	string  basemonfilename;                 // Output mon file base name (C++)
	char    c_basemonfilename[MAXNAMLEN];    // Output mon file base name (C)
    string  outctrlfilename;                 // Output sim ctrl file name (C++)
	string  inspecfilename;                  // Input spec file name (C++)
	char    c_inspecfilename[MAXNAMLEN];     // Input spec file name (C)
    string  outspecfilename;                 // Output spec file name (C++)
	char    c_outspecfilename[MAXNAMLEN];    // Output spec file name (C)
	string  inconfigfilename;                // Input config file name (C++)
	char    c_inconfigfilename[MAXNAMLEN];   // Input config file name (C)
    string  outconfigfilename;               // Output config file name (C++)
	char    c_outconfigfilename[MAXNAMLEN];  // Output config file name (C)
    string  positionfilename;                // Output position file name (C++)
    char    c_positionfilename[MAXNAMLEN];   // Output position file name (C)
    string  statefilename;                   // Output state file name (C++)
    char    c_statefilename[MAXNAMLEN];      // Output state file name (C)
    string  imagefilename;                   // Output image file name (C++)
    char    c_imagefilename[MAXNAMLEN];      // Output image file name (C)
    string  compfilename;                    // Computation data file name (C++)
    char    c_compfilename[MAXNAMLEN];       // Computation data file name (C)
    string  activefilename;                  // Activation times file name (C++)
    char    c_activefilename[MAXNAMLEN];     // Activation times file name (C)
	string  logfilename;                     // State log file name (C++)
    char    c_logfilename[MAXNAMLEN];        // State log file name (C)
    string  lutfilename;                     // Look-up table file name (C++)
    char    c_lutfilename[MAXNAMLEN];        // Look-up table file name (C)
	string  outricefilename;                 // Output Rice Model file name (C++)
    int     statefilecounter;                // State/image file counter

	// Declaration of strings to construct file names for CircAdapt
	string  inputfilenameCA;                 // Input circulation file name (C++)
	string  basefilenameCA;                  // Output file base name (C++)
	char    c_basefilenameCA[MAXNAMLEN];     // Output file base name (C)
	string  outputfilenameCA;                // Output circulation file name (C++)	
	string  specfilenameCA;                  // Output specification file name (C++)
	string  configfilenameCA;                // Output configuration file name (C++)
	string  statefilenameCA;                 // Output state file name (C++)
	char    c_statefilenameCA[MAXNAMLEN];    // Output state file name (C)

    // Initialization
    spec         = NULL;   // Specification for tissue creation
    config       = NULL;   // Configuration for tissue
    tissue       = NULL;   // Tissue to be simulated
    control      = NULL;   // Simulation control parameters
    monitor      = NULL;   // Create monitor files
    display      = NULL;   // Display simulation status
    scheduler    = NULL;   // Scheduler
    lutman       = NULL;   // Look-up table manager
    computation  = NULL;   // Create computation data file
    communicator = NULL;   // Inter process communication
	circulation  = NULL;   // Circulation (CircAdapt)
	tt_ricemodel = NULL;   // Tissue type for Rice Model parameters

	// Initialization of lists of pointers
	specList        = new list<Specification*>(); // Specifications
	configList      = new list<Configuration*>(); // Configurations
	monitorList     = new list<Monitor*>();       // Monitors
	schedulerList   = new list<Scheduler*>();     // Schedulers
	computationList = new list<Computation*>();   // Computations
	tissueList      = new list<Tissue*>();        // Tissues

	// Initialization of CircAdapt simulation parameters
	heartbeat     = 0;
	heartbeattime = (Time) 1;

#ifdef PARALLEL
    // Create communicator for inter process communication using MPI
    communicator = new MPICommunicator();
#endif

    // Determine file name for simulation control file
    if (argc > 1)
    {
        // Use first input argument to define filename
        controlfilename = argv[1];

        // Print message on screen (root processor)
        if (communicator == NULL || communicator->isRoot())
        {
            // Print name of simulation control file
            cout << "Simulation control file: " << controlfilename << "\n";
        }
    }
    else
    {
        if (communicator != NULL)
        {
            // User interaction not possible for parallel program
            cout << "ERROR: No simulation control file defined\n";
            cerr << "ERROR: No simulation control file defined\n";
            exit(10);
        }
        else
        {
            // Obtain file name through user interaction
            cout << "Simulation control file: ";
            cin >> controlfilename;
        }
    }

    // Read simulation control parameters from file
    try
    {
        control = new Control(controlfilename);
    }
    catch (Error error)
    {
        if (error.getCode() == ERR_READERR || error.getCode() == ERR_OPENERR)
        {
            // File does not exist
            // Obtain file name through user interaction
            cout << "File " << controlfilename << " does not exist\n";
            cout << "Simulation control file: ";
            cin >> controlfilename;

            // Read simulation control file
            control = new Control();
            CALLM (control->read(controlfilename),
                   "Cannot read simulation control file");
        }
        else
        {
            cerr << "ERROR: Cannot read simulation control file\n";
            exit(10);
        }
    }

	// Number of tissues to be created
	nr_tissues = control->getNrTissues();

    // Define base name for output files
    basefilename = string(control->getOutputfilename()); // C++ style
	snprintf(c_basefilename, sizeof(c_basefilename), "%s", basefilename.c_str());  // C style

    // Initialize state/image file counter
    statefilecounter = 0;

    // Write simulation control file (root processor)
    outctrlfilename = string(basefilename);
    outctrlfilename.append(PAREXT);
    CALLROOT (control->write(outctrlfilename),
           "Cannot write simulation control file");

	// Set parameters for Rice Model
	if (control->loadRiceModelfile())
	{
		// Create tissue type to store Rice Model parameters
		tt_ricemodel = new TissueType();

		// Read Rice Model parameters from tissue type file
		CALLM(tt_ricemodel->read(control->getRiceModelfilename()),
            "Cannot read Rice Model parameters from file");

		// Set parameters for Rice Model
		tt_ricemodel->setRiceModelParameters();

		// Write Rice Model parameters to file
		outricefilename = string(basefilename);
		outricefilename.append("_");
		outricefilename.append(control->getRiceModelfilename());
		CALLROOT (tt_ricemodel->write(outricefilename),
			"Cannot write Rice Model parameters to file");
	}

    // Read specification parameters from file
	if (control->loadSpecfile())
	{
		for (int i = 0; i < nr_tissues; i++)
		{
			// Create new specification
			spec = new Specification();
		
			// Construct specification filename
			inspecfilename = string(control->getSpecfilename());
			if (nr_tissues > 1)
			{
				// Insert underscore and tissue number in file name
				inspecfilename.erase(inspecfilename.end()-4,inspecfilename.end());
				snprintf(c_inspecfilename, sizeof(c_inspecfilename), "%s_%d", inspecfilename.c_str(), i);
				inspecfilename = string(c_inspecfilename);
				inspecfilename.append(SPCEXT);
			}

			// Print message on screen (root processor)
			if (communicator == NULL || communicator->isRoot())
			{
				cout << "Read specification parameters from file ";
				cout << inspecfilename << "\n";
			}

			// Read specification parameters from file
			CALLM (spec->read(inspecfilename),
               "Cannot read specification file");

			// Add new specification to list of specifications
			specList->insert(specList->end(),spec);
		}
	}

    // Read configuration parameters from file
    if (control->loadConfigfile())
    {
		for (int i = 0; i < nr_tissues; i++)
		{
			// Create new configuration
			config = new Configuration();

			// Construct configuration filename
			inconfigfilename = string(control->getConfigfilename());
			if (nr_tissues > 1)
			{
				// Insert underscore and tissue number in file name
				inconfigfilename.erase(inconfigfilename.end()-4,inconfigfilename.end());
				snprintf(c_inconfigfilename, sizeof(c_inconfigfilename), "%s_%d", inconfigfilename.c_str(),i);
				inconfigfilename = string(c_inconfigfilename);
				inconfigfilename.append(CFGEXT);
			}

			// Print message on screen (root processor)
			if (communicator == NULL || communicator->isRoot())
			{
				cout << "Read configuration parameters from file ";
				cout << inconfigfilename << "\n";
			}

			// Read configuration parameters from file
			CALLM (config->read(inconfigfilename),
				   "Cannot read configuration file");

			// Add new configuration to list of configurations
			configList->insert(configList->end(),config);
		}
	}

    // Create look-up table manager
    if (control->loadLutfile())
    {
        // Create look-up table manager 
        lutman = new LookupTableManager();

        // Print message on screen (root processor)
        if (communicator == NULL || communicator->isRoot())
        {
            cout << "Reading look-up tables from file ";
            cout << control->getLutfilename() << "\n";
        }

        // Read look-up tables from file
        CALLM(lutman->read(control->getLutfilename()),
              "Cannot read look-up tables from file");
    }
    else
    {
        // Create look-up tables when required from specification
		spec_it = specList->begin();
		while (spec_it != specList->end())
		{
			// Create look-up tables when required from specification
			if (lutman == NULL && (*spec_it)->useLookupTables())
			{
				// Print message on screen (root processor)
				if (communicator == NULL || communicator->isRoot())
				{
					cout << "Creating look-up tables for Human Atrial AP Model\n";
				}

				// Create look-up table manager for human atrial AP model
				lutman = new LookupTableManager(spec,MEM_HUMAN_ATRIUM);
			}

			// Next specification in list
			spec_it++;
        }
    }

    // Set reference to look-up table manager
    if (lutman != NULL)
    {
        // Set reference to look-up table manager
        CALLM (Tissue::setLookupTableManager(lutman),
           "Cannot set look-up table manager");
    }

    // Create simulation tissue
    if (nr_tissues == 1 && control->loadSimulationgraph())
    {
        // Create visual tissue
        tissue = new VisualTissue();
        CALLM (tissue->create(spec,control,communicator),
               "Cannot create visual tissue");

		// Add visual tissue to list of tissues
		tissueList->insert(tissueList->end(),tissue);
    }
    else
    {
        if (nr_tissues == 1 && control->loadTriangularmesh())
        {
            // Create triangular tissue
            tissue = new TriangularTissue();
            CALLM (tissue->create(spec,control,communicator),
                   "Cannot create triangular tissue");

			// Add tissue to list of tissues
			tissueList->insert(tissueList->end(),tissue);
        }
        else
        {
			// Create brick tissues
			spec_it = specList->begin();
			for (int i = 0; i < nr_tissues; i++)
			{
				// Create block tissue
				// tissue = new BlockTissue();
				// Create brick wall tissue
				tissue = new BrickTissue();
				// Create line tissue
				// tissue = new LineTissue();

				// Create tissue
				CALLM (tissue->create((*spec_it),control,communicator),
					   "Cannot create brick wall tissue");

				// Add tissue to list of tissues
				tissueList->insert(tissueList->end(),tissue);

				// Next pointer to specification
				spec_it++;
			}
        }
    }

	// Create schedulers for each tissue
	tis_it = tissueList->begin();
	while (tis_it != tissueList->end())
	{
		// Create scheduler
		scheduler = new Scheduler();

		// Add pointer to scheduler to list
		schedulerList->insert(schedulerList->end(),scheduler);

		// Set pointer to scheduler
		CALLM ((*tis_it)->setScheduler(scheduler),
           "Cannot set reference to scheduler");

		// Next tissue in list
		tis_it++;
	}

    // Initialize mechanical state of all tissues
	tis_it = tissueList->begin();
	spec_it = specList->begin();
	while (tis_it != tissueList->end())
	{
		// Initialize mechanical state of tissue
		if ((*spec_it)->simulateMechanics())
		{
			CALLM ((*tis_it)->initializeMechanics(*spec_it,communicator),
				   "Cannot initialize mechanical state");
		}

		// Next tissue and specification in list
		tis_it++;
		spec_it++;
	}

	// Create circulation
	if (control->loadCirculationfile())
	{	
		// Consistency check on specifications
		spec_it = specList->begin();
		for (int i = 0; i < nr_tissues; i++)
		{
			// Check for CircAdapt simulation
			if (!(*spec_it)->circAdaptSimulation())
			{
				// ERROR: No CircAdapt simulation
				cerr << "ERROR: No CircAdapt simulation specified ";
				cerr << "for tissue nr " << i << "\n";
				exit(10);
			}

			// Next specification in list
			spec_it++;
		}

		// Define circulation filename
		inputfilenameCA = control->getCirculationfilename();

		// Create circulation and read circulation parameters from file
		try
		{
			// Create circulation and read circulation parameters
			cout << "Input circulation file: " << inputfilenameCA << "\n";	
			circulation = new Circulation(inputfilenameCA,tissueList);
		}
		catch (Error error)
		{
			if (error.getCode() == ERR_READERR || error.getCode() == ERR_OPENERR)
			{
				// File does not exist
				// Obtain file name through user interaction
				cout << "File " << inputfilenameCA << " does not exist\n";
				cout << "Input circulation file: ";
				cin >> inputfilenameCA;

				// Read circulation file
				circulation = new Circulation();
				CALLM (circulation->read(inputfilenameCA),
				"Cannot read circulation parameters file");
			}
			else
			{
				cerr << "ERROR: Cannot read circulation parameters from file\n";
				exit(10);
			}
		}

		// Print circulaton parameters on screen
		CALLM(circulation->print(),"Cannot print circulation parameters\n");

		// Define base name for output files
		basefilenameCA = string(circulation->getOutputfilename()); // C++ style
		//sprintf_s (c_basefilenameCA,"%s",basefilenameCA.c_str());  // C style
		snprintf(c_basefilenameCA, sizeof(c_basefilenameCA), "%s", basefilenameCA.c_str());  // C style
		cout << "Input basefilename: " << inputfilenameCA << "\n";
		cerr << "This file is used for circulation: " << basefilenameCA << "\n";

		// Save circulation parameters
		outputfilenameCA = string(basefilenameCA);
		outputfilenameCA.append(PAREXT);
		CALLM (circulation->write(outputfilenameCA),
			"Cannot write circulation parameters file");

		// Save initial specification of circulation
		specfilenameCA = string(basefilenameCA);
		specfilenameCA.append(SPCEXT);
		CALLM (circulation->writeSpecification(specfilenameCA),
			"Cannot write specification file for circulation");
		
		// Save configuration of circulation
		configfilenameCA = string(basefilenameCA);
		configfilenameCA.append(CFGEXT);
		CALLM (circulation->writeConfiguration(configfilenameCA),
			"Cannot write configuration file for circulation");

		// Save initial state of circulation
		snprintf(c_statefilenameCA, sizeof(c_statefilenameCA), "%s_%.3d", basefilenameCA.c_str(), heartbeat);
		statefilenameCA = string(c_statefilenameCA);
		statefilenameCA.append(SIMEXT);
		CALLM (circulation->writeState(statefilenameCA),
			"Cannot write initial circulation state to file");

		// Open monitor files for circulation
		CALLM (circulation->openMonitorFiles(basefilenameCA),
			"Cannot open monitor files for circulation");

		// Open adaptation files for circulation
		if (circulation->performAdaptation())
		{
			// Open adaptation files for circulation
			CALLM (circulation->openAdaptationFiles(basefilenameCA),
				"Cannot open adaptation files for circulation");
		}
    }
	else // No circulation
	{
		// Consistency check on specifications
		spec_it = specList->begin();
		for (int i = 0; i < nr_tissues; i++)
		{
			// Check for CircAdapt simulation
			if ((*spec_it)->circAdaptSimulation())
			{
				// ERROR: CircAdapt simulation expected
				cerr << "ERROR: No circulation (CircAdapt)\n";
				cerr << "ERROR: CircAdapt simulation specified ";
				cerr << "for tissue nr " << i << "\n";
				exit(10);
			}

			// Next specification in list
			spec_it++;
		}
	}

    // Define simulation time parameters
    starttime          = control->getStarttime();
    endtime            = starttime + control->getTotaltime();
    smalltimestep      = control->getSmalltimestep();
    mediumtimestep     = control->getMediumtimestep();
    largetimestep      = control->getLargetimestep();
    smallmemtimestep   = control->getSmallMembranetimestep();
    mediummemtimestep  = control->getMediumMembranetimestep();
    largememtimestep   = control->getLargeMembranetimestep();
    mechanicstimestep  = control->getMechanicstimestep();
    displaytimestep    = control->getDisplaytimestep();
    savetimestep       = control->getSavetimestep();
    acttimestep        = control->getActtimestep();
    logtimestep        = control->getLogtimestep();
	startmonitortime   = control->getStartMonitortime();

    // Define number of extra iterations to update potentials
    maxnriter = control->getMaxNrIter();  // Maximum (high accuracy nodes)
    mednriter = control->getMedNrIter();  // Medium (medium accuracy nodes)
    minnriter = control->getMinNrIter();  // Minimum (remaining nodes)

	// Set simulation parameters for circulation
	if (circulation != NULL)
	{
		// Set simulation time
		CALLM(circulation->setSimulationTime(starttime),
			  "Cannot set simulation time (circulation)");

		// Set monitor time step
		CALLM(circulation->setMonitorTimestep(MEDIUMTIMESTEP),
			  "Cannot set monitor time step (circulation)");

		// Set start time for monitor files
		CALLM (circulation->setStartMonitorTime(startmonitortime),
			   "Cannot set start time for monitor files (circulation)");
	}

	// Set simulation parameters for each tissue
	tis_it = tissueList->begin();
	while (tis_it != tissueList->end())
	{
		// Set simulation time
		CALLM ((*tis_it)->setSimulationTime(starttime),"Cannot set simulation time");

		// Set start time for monitor files
		CALLM ((*tis_it)->setStartMonitorTime(startmonitortime),
			   "Cannot set start time for monitor files");

		// Set simulation time steps
		CALLM ((*tis_it)->setTimesteps(smalltimestep,mediumtimestep,largetimestep),
			   "Cannot set simulation time steps");

		// Set simulation time steps for membrane behaviour
		CALLM ((*tis_it)->setMembraneTimesteps
			   (smallmemtimestep,mediummemtimestep,largememtimestep),
				"Cannot set simulation time steps for membrane behaviour");

		// Set time step for mechanical behaviour
		CALLM ((*tis_it)->setMechanicsTimestep(mechanicstimestep),
			   "Cannot set simulation time step for mechanical behaviour");

		// Set number of extra iterations to update potentials
		CALLM ((*tis_it)->setIterations(maxnriter,mednriter,minnriter),
			   "Cannot set iterations");

		// Next tissue
		tis_it++;
	}

    // Open display and configure tissue (not possible for parallel program)
    displaystretch = 1.0;
    if (nr_tissues == 1 && control->showDisplay() && communicator == NULL)
    {
        // Initialize display scale
        displayscale = DISPLAYSCALE;

        // Initialize tissue length and tissue width in pixels
        tissuelength = (int) ceil(displayscale * tissue->getLength());
        tissuewidth  = (int) ceil(displayscale * tissue->getWidth());

        // Reserve more pixels in case the position of nodes will be updated
        if (control->updateNodePosition())
        {
            // Reserve extra display space for stretch
            displaystretch = 2.0;
        }
        else
        {
            // Do not reserve extra display space for stretch
            displaystretch = 1.0;
        }

        // Adapt display scale depending on tissue dimensions
        while (tissuelength > 900/displaystretch || tissuewidth > 900)
        {
            // Decrease display scale with 20 %
            displayscale *= 0.8;

            // Update tissue length and tissue width in pixels
            tissuelength = (int) ceil(displayscale * tissue->getLength());
            tissuewidth  = (int) ceil(displayscale * tissue->getWidth());
        }

        // Set display offset and scale for nodes
        displayzoom = control->getDisplayZoom();
        centerx = control->getDisplayCenterX();
        centery = control->getDisplayCenterY();
        offsetx = (int) ((0.5 - centerx * displayzoom) * tissuelength);
        offsety = (int) ((0.5 - centery * displayzoom) * tissuewidth);
        displayscale *= displayzoom;
        CALLM (Node::setDisplayScale(offsetx, offsety, displayscale),
              "Cannot set display offset and scale for nodes");

        // Determine width and height of display in pixels
        displaywidth  = (int) (displaystretch*tissuelength) + COLORTABLEWIDTH;
        displayheight = max(tissuewidth,COLORTABLEHEIGHT);

        // Set display dimensions for nodes
        CALLM(Node::setDisplayDimensions(displaywidth - COLORTABLEWIDTH,
              displayheight),"Cannot set display dimensions for nodes");

        // Open graphical display using SFML
        display = new DisplaySFML(displaywidth,displayheight,"fonts/DejaVuSans.ttf");

        // Show color map on right side of display
        CALLM (display->showColorMap (displaywidth-50,30,50,251),
               "Cannot show color map");

		// Update graphical display
		CALLM (display->update(),"Cannot update graphical display");

        // Tissue configuration
        if (control->loadStatefiles())
        {
            // Configure tissue
            CALLM (tissue->configure(config),"Cannot configure tissue");

            // Configuration of stimulation times
            CALLM (tissue->configureStimTimes(config,spec),
                   "Cannot configure stimulation times");

            // Show configuration on screen
            CALLM (tissue->drawConfig(display),
                   "Cannot draw tissue configuration");
        }
        else
        {
            // Interactive tissue configuration using display
            CALLM (tissue->configure(config,display),"Cannot configure tissue"); 
            // Configuration of stimulation times
            char answer;
            cout << "\nEnter stimulation times (y/n)? ";
            cin >> answer;
            if (answer == 'y' || answer == 'Y')
            {
                // Interactive configuration of stimulation times
                CALLM (tissue->configureStimTimes(config,display),
                      "Cannot configure stimulation times");
            }
            else
            {
                // Use specification parameters to configure stimulation times
                CALLM (tissue->configureStimTimes(config,spec),
                       "Cannot configure stimulation times");
            }
        }

		// Update graphical display
		CALLM (display->update(),"Cannot update graphical display");

        // Save configuration as PNG image
        imagefilename = string(basefilename);
		imagefilename.append("-config");
		imagefilename.append(PNGEXT);
        CALLM (display->saveBox(0,0,tissuelength,tissuewidth,imagefilename),
               "Cannot save image");
    }
    else
    {
		// Configure all tissues
		tis_it  = tissueList->begin();
		spec_it = specList->begin();
		conf_it = configList->begin();
		while (tis_it != tissueList->end())
		{
			// Tissue configuration without display
			CALLM ((*tis_it)->configure(*conf_it),"Cannot configure tissue");

			// Configuration of stimulation times
			CALLM ((*tis_it)->configureStimTimes(*conf_it,*spec_it),
				   "Cannot configure stimulation times");

			// Next tissue, specification, configuration in list
			tis_it++;
			spec_it++;
			conf_it++;
		}
    }

	// Write specification and configuration parameters to file
	spec_it = specList->begin();
	conf_it = configList->begin();
	for (int i = 0; i < nr_tissues; i++)
	{
		// Write specification parameters to file (root processor)
		if (nr_tissues > 1)
		{
			// Add underscore and tissue number to file name
			snprintf(c_outspecfilename, sizeof(c_outspecfilename), "%s_%d", basefilename.c_str(), i);
		}
		else
		{
			// Do not add underscore and tissue number to file name
			snprintf(c_outspecfilename, sizeof(c_outspecfilename), "%s", basefilename.c_str());
		}
		outspecfilename = string(c_outspecfilename);
		outspecfilename.append(SPCEXT);
		CALLROOT ((*spec_it)->write(outspecfilename),
				"Cannot write specification file");

		// Write configuration parameters to file (root processor)
		if (nr_tissues > 1)
		{
			// Add underscore and tissue number to file name
			snprintf(c_outconfigfilename, sizeof(c_outconfigfilename), "%s_%d", basefilename.c_str(), i);
		}
		else
		{
			// Do not add underscore and tissue number to file name
			snprintf(c_outconfigfilename, sizeof(c_outconfigfilename), "%s", basefilename.c_str());
		}
		outconfigfilename = string(c_outconfigfilename);
		outconfigfilename.append(CFGEXT);
		CALLROOT ((*conf_it)->write(outconfigfilename,tissue->getNrLayers()),
			      "Cannot write configuration file");

		// Next specification and configuration in list
		spec_it++;
		conf_it++;
	}

    // Open monitor files
    if (!control->loadStatefiles())
    {
		tis_it = tissueList->begin();
		conf_it = configList->begin();
		for (int i = 0; i < nr_tissues; i++)
		{
			// Construct base file name for monitor files
			if (nr_tissues > 1)
			{
				// Add underscore and tissue number to file name
				snprintf(c_basemonfilename, sizeof(c_basemonfilename), "%s_%d", basefilename.c_str(), i);
				basemonfilename = string(c_basemonfilename);
			}
			else
			{
				// Do not add underscore and tissue number to file name
				basemonfilename = string(basefilename);
			}

			// Open monitor files
			monitor = new Monitor(*tis_it,*conf_it);
			CALLM (monitor->openFiles(basemonfilename),
				"Cannot open monitor files");

			// Add pointer to monitor to list
			monitorList->insert(monitorList->end(),monitor);

			// Next tissue and configuration in list
			tis_it++;
			conf_it++;
		}
    }

    // Check if simulation state should be read from log file
    if (control->loadLogfile())
    {
		tis_it  = tissueList->begin();
		spec_it = specList->begin();
		conf_it = configList->begin();
		for (int i = 0; i < nr_tissues; i++)
		{
			// Construct log file name 
			logfilename = string(control->getLogfilename());
			if (nr_tissues > 1)
			{
				// Insert underscore and tissue number in file name
				logfilename.erase(logfilename.end()-4,logfilename.end());
				snprintf(c_logfilename, sizeof(c_logfilename), "%s_%d", logfilename.c_str(), i);
				logfilename = string(c_logfilename);
				logfilename.append(LOGEXT);
			}
			
			// Print message on screen (root processor)
			if (communicator == NULL || communicator->isRoot())
			{
				cout << "Read simulation state from log file ";
				cout << logfilename << "\n";
			}

			// Read simulation state from log file
			CALLM ((*tis_it)->readLogFile(logfilename),
				   "Cannot read simulation state from log file");

			// Tissue configuration without display
			// DEBUG: NOTE THAT CONFIGURATION IS ALSO READ FROM LOG FILE
			CALLM ((*tis_it)->configure(*conf_it),"Cannot configure tissue");

			// Configuration of stimulation times
			// DEBUG: NOTE THAT STIMULATION TIMES ARE ALSO READ FROM LOG FILE
			CALLM ((*tis_it)->configureStimTimes(*conf_it,*spec_it),
				   "Cannot configure stimulation times");

			// Print message on screen (root processor)
			if (communicator == NULL || communicator->isRoot())
			{
				cout << "Remodel edges till simulation time ";
				cout << (*tis_it)->getSimulationTime() << "\n";
			}

			// Remodel edges till current simulation time
			simtime = 0;
			while (simtime < (*tis_it)->getSimulationTime())
			{
				// Increase simulation time with large time step (1 ms)
				simtime += LARGETIMESTEP;

				// Remodel edges
				CALLM((*tis_it)->remodelEdges(simtime,*spec_it),
						"Cannot remodel edges");
			}

			// Next tissue, specification, configuration in list
			tis_it++;
			spec_it++;
			conf_it++;
        }
    }

    // Check if electrophysiological remodeling parameters should be 
    // read from simulation state file
    if (control->loadRemodelingState())
    {
		tis_it  = tissueList->begin();
		for (int i = 0; i < nr_tissues; i++)
		{
			// Construct simulation state file name
			statefilename = string(control->getRemodelingfilename());
			if (nr_tissues > 1)
			{
				// Insert underscore and tissue number in file name
				statefilename.erase(statefilename.end()-4,statefilename.end());
				snprintf(c_statefilename, sizeof(c_statefilename), "%s_%d", statefilename.c_str(), i);
				statefilename = string(c_statefilename);
				statefilename.append(SIMEXT);
			}

			// Print message on screen (root processor)
			if (communicator == NULL || communicator->isRoot())
			{
				cout << "Read remodeling parameters from simulation state file ";
				cout << statefilename << "\n";
			}

			// Distinguish between single and multiple layers/levels
			if ((*tis_it)->getNrLayers() == 1 && (*tis_it)->getNrLevels() == 1)
			{
				// Load simulation state from file (layer 0 and level 0)
				CALLM((*tis_it)->readRemodeling(statefilename,0,0),
				  "Cannot read remodeling parameters from simulation state file");
			}
			else
			{
				// Multiple layers and/or levels not supported
				cerr << "ERROR: Cannot load simulation state for ";
				cerr << "multiple layers and/or levels\n";
				exit(10);
			}

			// Next tissue in list
			tis_it++;
		}
    }

    // Check initial simulation time
	tis_it  = tissueList->begin();
	for (int i = 0; i < nr_tissues; i++)
	{
		// Check initial simulation time
		if ((*tis_it)->getSimulationTime() != control->getStarttime())
		{
			// Print warning message (root processor)
			if (communicator == NULL || communicator->isRoot())
			{
				cout << "WARNING: initial simulation time differs ";
				cout << "from start time for tissue nr " << i << "!\n";
			}
		}

		// Next tissue in list
		tis_it++;
    }

    // Define initial simulation time
    simtime = starttime;

    // Display initial simulation state (not possible for parallel program)
    if (nr_tissues == 1 && control->showDisplay() && communicator == NULL)
    {
        // Display initial simulation state
        CALLM (tissue->drawState(display,control->getDisplayChoice()),
               "Cannot display initial simulation state");

        // Display initial simulation time
        CALLM (display->showValue((int)simtime,display->getWidth()-50,10),
               "Cannot display initial simulation time");

        // Show color map on right side of display
        CALLM (display->showColorMap (displaywidth-50,30,50,251),
               "Cannot show color map");

		// Update graphical display
		CALLM (display->update(),"Cannot update graphical display");

        // Save initial simulation state as image
        if (control->saveStatefiles())
        {
            // Save initial simulation state as PNG image
			snprintf(c_imagefilename, sizeof(c_imagefilename), "%s_%.4d%s", c_basefilename, statefilecounter, PNGEXT);
            imagefilename = string(c_imagefilename);   // C++ style
            CALLM(display->saveBox(0,0,tissuelength,tissuewidth,imagefilename),
                  "Cannot save image");
        }
    }

    // Save initial simulation state as data file when not loaded from file
    if (control->saveStatefiles() && !control->loadStatefiles())
    {
		tis_it = tissueList->begin();
		for (int i = 0; i < nr_tissues; i++)
		{
            // Distinguish between single and multiple layers/levels
            if ((*tis_it)->getNrLayers() == 1 && (*tis_it)->getNrLevels() == 1)
            {
				// Construct file name for single layer/level simulation graph
				if (nr_tissues > 1)
				{
					// Insert underscore and tissue number in file name
					snprintf(c_statefilename, sizeof(c_statefilename), "%s_%.4d_%d%s", c_basefilename,
						                   statefilecounter,i,SIMEXT); // C style
				}
				else
				{
					// Do not insert underscore and tissue number in file name
					snprintf(c_statefilename, sizeof(c_statefilename), "%s_%.4d%s", c_basefilename,
						                   statefilecounter,SIMEXT); // C style
				}
				statefilename = string(c_statefilename);  // C++ style

				// Write initial simulation of layer 0, level 0 to file
				CALLM ((*tis_it)->writeState(communicator,statefilename,0,0),
					   "Cannot save simulation state");

				// Construct file name for position file
				if (nr_tissues > 1)
				{
					// Add underscore and tissue number to file name
					snprintf(c_positionfilename, sizeof(c_positionfilename), "%s_%d", basefilename.c_str(), i);
				}
				else
				{
					// Do not add underscore and tissue number to file name
					snprintf(c_positionfilename, sizeof(c_positionfilename), "%s", basefilename.c_str());
				}
				positionfilename = string(c_positionfilename);
				positionfilename.append(POSEXT);

				// Write position of all nodes to file
				CALLM ((*tis_it)->writePosition(communicator,
					   positionfilename,0,0),"Cannot save position of nodes");
			}
			else
			{
				// Save initial simulation state for all layers and levels
				for (int layer = 0; layer < (*tis_it)->getNrLayers(); layer++)
				{
					for (int level = 0; level < (*tis_it)->getNrLevels(); level++)
					{
						// Construct file name for current layer/level
						if (nr_tissues > 1)
						{
							// Insert underscore and tissue number in file name
							snprintf(c_statefilename, sizeof(c_statefilename), "%s-layer%d-level%d_%.4d_%d%s",
							basefilename.c_str(),layer,level,statefilecounter,i,SIMEXT); // C
						}
						else
						{
							// Do not insert underscore and tissue number in file name
							snprintf(c_statefilename, sizeof(c_statefilename), "%s-layer%d-level%d_%.4d%s",
									basefilename.c_str(),layer,level,statefilecounter,SIMEXT); // C
						}
						//strcat_s (c_statefilename,SIMEXT); // Add extension .sim
						statefilename = string(c_statefilename);  // C++ style

						// Write initial simulation of current layer/level
						CALLM ((*tis_it)->writeState(communicator,statefilename,
							   layer,level),"Cannot save simulation state");

						// Construct position file name for current layer/level
						if (nr_tissues > 1)
						{
							// Insert underscore and tissue number in file name
							snprintf(c_positionfilename, sizeof(c_positionfilename), "%s-layer%d-level%d_%d",
								basefilename.c_str(),layer,level,i);  // C-style
						}
						else
						{
							// Do not insert underscore and tissue number in file name
							snprintf(c_positionfilename, sizeof(c_positionfilename), "%s-layer%d-level%d%s",
								basefilename.c_str(),layer,level,POSEXT);    // C-style
						}
						positionfilename = string(c_positionfilename);
						positionfilename.append(POSEXT);

						// Write position file of current layer/level
						CALLM ((*tis_it)->writePosition(communicator,
								positionfilename,layer,level),
								"Cannot save positions of nodes");
					}
                }
            }
				
			// Next tissue in list
			tis_it++;
        }

        // Increase state/image file counter
        statefilecounter++;
    }

	// Open computation data file for each tissue
	if (!control->loadStatefiles())
	{
		tis_it = tissueList->begin();
		sched_it = schedulerList->begin();
		for (int i = 0; i < nr_tissues; i++)
		{
			// Construct file name for computation data file
			if (communicator == NULL)
			{
				// Single processor computation
				if (nr_tissues > 1)
				{
					// C-style file name for single processor computation
					// Insert underscore and tissue number in file name 
					snprintf(c_compfilename, sizeof(c_compfilename), "%s_%d%s", c_basefilename, i, DATEXT);
				}
				else
				{
					// C-style file name for single processor computation
					// Do not insert underscore and tissue number in file name 
					snprintf(c_compfilename, sizeof(c_compfilename), "%s%s", c_basefilename, DATEXT);
				}
			}
			else
			{
				// Multiple processor computation
				if (nr_tissues > 1)
				{
					// C-style file name for multiple processor computation
					// Insert underscore and tissue number in file name 
					snprintf(c_compfilename, sizeof(c_compfilename), "%s_%d_proc%d%s", c_basefilename, i,
						     communicator->getProcId(), DATEXT);
				}
				else
				{
					// C-style file name for multiple processor computation
					// Do not insert underscore and tissue number in file name 
					snprintf(c_compfilename, sizeof(c_compfilename), "%s_proc%d%s", c_basefilename,
						     communicator->getProcId(), DATEXT);
				}
			}
			compfilename = string(c_compfilename); // C++ style

			// Create new computation and open computation file
			computation = new Computation(*tis_it,*sched_it);
			CALLM (computation->openFile(compfilename),
				   "Cannot open computation data file");

			// Add new computation to list of computations
			computationList->insert(computationList->end(),computation);

			// Next tissue and scheduler in list
			tis_it++;
			sched_it++;
		}
	}

    // Start simulation
    while (simtime < endtime)
    {
        if (control->loadStatefiles())
        {
			tis_it = tissueList->begin();
			for (int i = 0; i < nr_tissues; i++)
			{
				// Distinguish between single and multiple layers/levels
				if ((*tis_it)->getNrLayers() == 1 && (*tis_it)->getNrLevels() == 1)
				{
					// Construct input state file name
					if (nr_tissues > 1)
					{
						// Insert underscore and tissue number in file name
						snprintf (c_inputstatefilename, sizeof(c_inputstatefilename), "%s_%.4d_%d%s",
						       (control->getStatefilename()).c_str(),
							   statefilecounter,i, SIMEXT);           // C style
					}
					else
					{
						// Do not insert underscore and tissue number in file name
						snprintf (c_inputstatefilename, sizeof(c_inputstatefilename), "%s_%.4d%s",
						       (control->getStatefilename()).c_str(),
							   statefilecounter, SIMEXT);           // C style
					}
					inputstatefilename = string(c_inputstatefilename); // C++

					// Load simulation state from file (layer 0 and level 0)
					CALLM ((*tis_it)->readState(inputstatefilename,0,0),
						   "Cannot load simulation state from file");
				}
				else
				{
					// Multiple layers and/or levels not supported
					cerr << "ERROR: Cannot load simulation state for ";
					cerr << "multiple layers and/or levels\n";
					exit(10);
				}

				// Next tissue in list
				tis_it++;
			}
	
			// Update simulation time
            simtime += savetimestep;
        }
        else
        {
			// CircAdapt simulation
			if (circulation != NULL)
			{
				// Check for new heart beat
				if (simtime % control->getActtimestep() == 0)
				{
					// Start new heart beat in CircAdapt
					CALLM (circulation->startHeartbeat(),
						"Cannot start heartbeat in CircAdapt");
						
					// Obtain current heart beat number
					heartbeat = circulation->getCurrentHeartbeat();

					// Save current state of CircAdapt
					snprintf (c_statefilenameCA, sizeof(c_statefilenameCA), "%s_%.3d%s",
						basefilenameCA.c_str(),heartbeat, SIMEXT);
					statefilenameCA = string(c_statefilenameCA);
					CALLM (circulation->writeState(statefilenameCA),
							"Cannot write current CircAdapt state to file");

					// Print message on screen
					cout << "Simulating heart beat " << heartbeat << "\n";
				}
			
				// CircAdapt simulation during one mechanics time step
				CALLM (circulation->simulate(mechanicstimestep),
					"Cannot perform CircAdapt simulation");
			}

			// Simulate tissues during one mechanics time step
			spec_it = specList->begin();
			mon_it  = monitorList->begin();
			comp_it = computationList->begin();
			tis_it  = tissueList->begin();
			for (int i = 0; i < nr_tissues; i++)
			{
				// Start measuring computation time
                CALLM ((*comp_it)->startMeasuring(),
                       "Cannot start measuring computation time");

				// Simulate during one mechanics time step and update monitor files
				if (control->useConjugateGradient())
				{
					// Use Conjugate Gradient method to solve bidomain model
					CALLM ((*tis_it)->simulateConjGrad(simtime+mechanicstimestep,
						control->useBidomain(),control->useImplicitScheme(),
						*mon_it,*spec_it,communicator,circulation),
						"Cannot perform simulation (Conjugate Gradient)");
				}
				else
				{
					// Use Jacobi iteration to solve bidomain model
					CALLM ((*tis_it)->simulateJacobi(simtime+mechanicstimestep,
						control->useBidomain(),control->useImplicitScheme(),
						*mon_it,*spec_it,communicator,circulation),
						"Cannot perform simulation (Jacobi Iteration)");
				}

				// Stop measuring computation time
				CALLM ((*comp_it)->stopMeasuring(),
						"Cannot stop measuring computation time");
			
				// Next specification, monitor, computation, and tissue in list
				spec_it++;
				mon_it++;
				comp_it++;
				tis_it++;
            }

            // Update computation data files
            if (simtime >= startmonitortime && simtime % COMPTIMESTEP == 0)
			{
				comp_it = computationList->begin();
				while (comp_it != computationList->end())
				{
					// Update computation data file
					CALLM ((*comp_it)->updateFile(simtime),
                       "Cannot update computation data file");

					// Next computation in list
					comp_it++;
				}
            }

			// Update current simulation time
            simtime += mechanicstimestep;
        }

        // Display simulation state (not possible for parallel program)
        if (control->showDisplay() && communicator == NULL && 
			nr_tissues == 1 && simtime % displaytimestep == 0)
        {
            // Clear display when node positions are updated
            if (control->updateNodePosition())
            {
                // Draw white rectangle to clear display
                CALLM (display->drawBox(0,0,(int)(displaystretch*tissuelength),
                       tissuewidth+1,WHITE,true),"Cannot clear display");
            }

            // Display simulation state
            CALLM (tissue->drawState(display,control->getDisplayChoice()),
               "Cannot display simulation state");

            // DEBUG: Display action potential fronts
            // CALLM (tissue->updateApFronts(),"Cannot update AP fronts");
            // CALLM (tissue->drawApFronts(display),"Cannot display AP fronts");
            // cout << "Time: " << simtime;
            // cout << " AP fronts: " << tissue->getNrApFronts() << "\n";

            // DEBUG: Display schedule sets
            // CALLM (tissue->drawScheduleSets(display),
            //     "Cannot display schedule sets");

            // DEBUG: Display maximum difference in membrane potential
            // CALLM (tissue->drawMaxDiffMempot(display),
            //    "Cannot display maximum difference in membrane potential");

            // Display current simulation time
            CALLM (display->showValue((int)simtime,display->getWidth()-50,10),
                   "Cannot display current simulation time");

            // Show color map on right side of display
            CALLM (display->showColorMap (displaywidth-50,30,50,251),
                   "Cannot show color map");

			// Update graphical display
			CALLM (display->update(),"Cannot update graphical display");

            // Save simulaton state as image
            if (control->saveStatefiles() && simtime >= startmonitortime && simtime % savetimestep == 0 )
            {
                // Save simulation state as PNG image
                snprintf (c_imagefilename, sizeof(c_imagefilename), "%s_%.4d%s", c_basefilename, statefilecounter, PNGEXT); // C style
                imagefilename = string(c_imagefilename); // C++ style
                CALLM (display->saveBox(0,0,tissuelength,tissuewidth,
                       imagefilename),"Cannot save image");

                // Save simulation state as data file when not loaded from file
                if (!control->loadStatefiles())
                {
                    // Distinguish between single and multiple layers/levels
                    if (tissue->getNrLayers() == 1 && 
                        tissue->getNrLevels() == 1)
                    {
                        // Construct file name for single layer/level
                        snprintf (c_statefilename, sizeof(c_statefilename), "%s_%.4d%s", c_basefilename, statefilecounter, SIMEXT); // C style
                        statefilename = string(c_statefilename);  // C++ style

                        // Write initial simulation of layer 0, level 0 to file
                        CALLM (tissue->writeState(communicator,statefilename,
                                       0,0),"Cannot save simulation state");
                    }
                    else
                    {
                        // Save simulation state for all layers/levels
                        for (int layer=0; layer<tissue->getNrLayers(); layer++)
                        {
                            for (int lev=0; lev<tissue->getNrLevels(); lev++)
                            {
                                // Construct file name for current layer/level
                                snprintf (c_statefilename, sizeof(c_statefilename),
                                    "%s-layer%d-level%d_%.4d%s",c_basefilename,
                                    layer,lev,statefilecounter, SIMEXT); // C style
                                statefilename = string(c_statefilename);// C++

                                // Write state of current layer/level to file
                                CALLM (tissue->writeState(communicator,
                                       statefilename, layer, lev),
                                       "Cannot save simulation state");
                            }
                        }
                    }
                }

                // Increase state/image file counter
                statefilecounter++;
            }
        }
        else // No display
        {
            // Print simulation time on screen (root processor)
            if (simtime % displaytimestep == 0 &&
				(communicator == NULL || communicator->isRoot()))
            {
                cout << "Simulation time: " << simtime << "\n";
            }

            // Save simulation state as data file
		    if (control->saveStatefiles() && simtime >= startmonitortime && simtime % savetimestep == 0 )
            {
				tis_it = tissueList->begin();
				for (int i = 0; i < nr_tissues; i++)
				{
					// Distinguish between single and multiple layers/levels
					if ((*tis_it)->getNrLayers() == 1 && (*tis_it)->getNrLevels() == 1)
					{
						// Construct file name for single layer/level simulation graph
						if (nr_tissues > 1)
						{
							// Insert underscore and tissue number in file name
							snprintf (c_statefilename, sizeof(c_statefilename), "%s_%.4d_%d%s", c_basefilename, statefilecounter, i, SIMEXT); // C style
						}
						else
						{
							// Do not insert underscore and tissue number in file name
							snprintf (c_statefilename, sizeof(c_statefilename), "%s_%.4d%s", c_basefilename, statefilecounter, SIMEXT); // C style
						}
						statefilename = string(c_statefilename);  // C++ style

						// Write initial simulation of layer 0, level 0 to file
						CALLM ((*tis_it)->writeState(communicator,statefilename,0,0),
							"Cannot save simulation state");
					}
					else
					{
						// Save initial simulation state for all layers and levels
						for (int layer = 0; layer < (*tis_it)->getNrLayers(); layer++)
						{
							for (int level = 0; level < (*tis_it)->getNrLevels(); level++)
							{
								// Construct file name for current layer/level
								if (nr_tissues > 1)
								{
									// Insert underscore and tissue number in file name
									snprintf (c_statefilename, sizeof(c_statefilename), "%s-layer%d-level%d_%.4d_%d%s",
										basefilename.c_str(),layer,level,statefilecounter,i, SIMEXT); // C
								}
								else
								{
									// Do not insert underscore and tissue number in file name
									snprintf (c_statefilename, sizeof(c_statefilename), "%s-layer%d-level%d_%.4d%s",
										basefilename.c_str(),layer,level,statefilecounter, SIMEXT); // C
								}
								statefilename = string(c_statefilename);  // C++ style

								// Write simulation state of current layer/level
								CALLM ((*tis_it)->writeState(communicator,statefilename,
									layer,level),"Cannot save simulation state");
							}
						}
					}
				
					// Next tissue in list
					tis_it++;
				}
				
                // Increase state/image file counter
                statefilecounter++;
            }
        }

        // Save activation times as data file and remodel electrophysiology
        if (!control->loadStatefiles() && simtime % acttimestep == 0)
        {
			tis_it = tissueList->begin();
			spec_it = specList->begin();
			for (int i = 0; i < nr_tissues; i++)
			{
				// Construct file name for activation times file
				if (nr_tissues > 1)
				{
					// Insert underscore and tissue number in file name (C)
					snprintf (c_activefilename, sizeof(c_activefilename), "%s_%d_%.6d%s", c_basefilename, i, simtime, ACTEXT); // C style
				}
				else
				{
					// Do not insert underscore and tissue number in file name (C)
					snprintf (c_activefilename, sizeof(c_activefilename), "%s_%.6d%s", c_basefilename, simtime, ACTEXT); // C style	
				}
				activefilename = string(c_activefilename); // C++ style

				// Save activation times as data file
				CALLM ((*tis_it)->writeActive(communicator,activefilename),
					   "Cannot save activation times");

				// Reset activation times
				CALLM ((*tis_it)->resetActivationTimes(),
					   "Cannot reset activation times");

				// Electrophysiological remodeling
				if ((*spec_it)->remodelElectrophysiology() && heartbeat >= 50)
				{
					CALLM ((*tis_it)->remodelElectrophysiology(*spec_it),
						"Cannot perform electrophysiological remodeling");
				}

				// Next tissue and specification in list
				tis_it++;
				spec_it++;
			}
        }

        // Save entire simulation state as log file
        if (control->saveLogfiles() && !control->loadStatefiles() &&
            simtime % logtimestep == 0)
        {
			tis_it = tissueList->begin();
			for (int i = 0; i < nr_tissues; i++)
			{
				// Construct file name for log file
				if (nr_tissues > 1)
				{
					// Insert underscore and tissue number in file name (C)
					snprintf (c_logfilename, sizeof(c_logfilename), "%s_%.6d_%d%s", c_basefilename, simtime, i, LOGEXT); // C style
				}
				else
				{
					// Do not insert underscore and tissue number in file name (C)
					snprintf (c_logfilename, sizeof(c_logfilename), "%s_%.6d%s", c_basefilename, simtime, LOGEXT); // C style
				}            
				logfilename = string(c_logfilename);    // C++ style

				// Save entire simulation state as log file
				CALLM ((*tis_it)->writeLogFile(communicator,logfilename),
					   "Cannot save log file");

				// Next tissue in list
				tis_it++;
			}

            // Save look-up tables when not read from file
            if (!control->loadLutfile())
            {
                // Construct name for look-up table file
                snprintf(c_lutfilename, sizeof(c_lutfilename), "%s_%.6d%s", c_basefilename, simtime, LUTEXT); // C style
                lutfilename = string(c_lutfilename);    // C++ style

                // Write look-up tables to file
                if (lutman != NULL)
                {
                    // Print message on screen (root processor)
                    if (communicator == NULL || communicator->isRoot())
                    {
                        cout << "Writing look-up tables to file ";
                        cout << lutfilename << "\n";
                    }

                    // Write look-up tables to file (root processor)
                    CALLROOT (lutman->write(lutfilename),
                              "Cannot save look-up table files");
                }
            }
        }
    }

    // Save final simulation state as image (not possible for parallel program)
    if (control->showDisplay() && communicator == NULL && nr_tissues == 1)
    {
        // Save final simulation state as PNG image
        snprintf (c_imagefilename, sizeof(c_imagefilename), "%s-final%s", c_basefilename, PNGEXT);  // C style
        imagefilename = string(c_imagefilename);      // C++ style
        CALLM (display->saveBox(0,0,tissuelength,tissuewidth,imagefilename),
               "Cannot save image");
    }

	// Display activation times (not possible for parallel program)
    if (control->showDisplay() && communicator == NULL && nr_tissues == 1)
    {
        // Display activation times
        CALLM (tissue->drawActive(display),
               "Cannot display activation times");

		// Update graphical display
		CALLM (display->update(),"Cannot update graphical display");

        // Save activation times as PNG image
        snprintf (c_imagefilename, sizeof(c_imagefilename), "%s-act%s", c_basefilename, PNGEXT); // C style
        imagefilename = string(c_imagefilename);     // C++ style
        CALLM (display->saveBox(0,0,tissuelength,tissuewidth,imagefilename),
               "Cannot save activation times as image");
    }

    // Save final activation times when simulation states not loaded from file
    if (!control->loadStatefiles())
    {
		tis_it = tissueList->begin();
		for (int i = 0; i < nr_tissues; i++)
		{
			// Construct file name for activation times file
			if (nr_tissues > 1)
			{
				// Insert underscore and tissue number in file name (C)
				snprintf (c_activefilename, sizeof(c_activefilename), "%s_%d-final%s", c_basefilename, i, ACTEXT);
			}
			else
			{
				// Do not insert underscore and tissue number in file name (C)
				snprintf (c_activefilename, sizeof(c_activefilename), "%s-final%s", c_basefilename, ACTEXT);
			}
			activefilename = string(c_activefilename); // C++ style

			// Save activation times as data file
			CALLM ((*tis_it)->writeActive(communicator,activefilename),
					 "Cannot save activation times");

			// Next tissue in list
			tis_it++;
		}
    }

    // Close computation data files
	comp_it = computationList->begin();
	while (comp_it != computationList->end())
	{
		// Close computation data file
        CALLM ((*comp_it)->closeFile(),"Cannot close computation data file");

		// Destroy computation
        delete *comp_it;

		// Next computation in list
		comp_it++;
    }

	// Destroy list of computations
	delete computationList;
	computationList = NULL;
	computation = NULL;

    // Close monitor files
    mon_it = monitorList->begin();
	while (mon_it != monitorList->end())
    {
		// Close monitor files
        CALLM ((*mon_it)->closeFiles(),"Cannot close monitor files");

		// Destroy monitor
        delete *mon_it;

		// Next monitor in list
		mon_it++;
    }

	// Destroy list of monitors
	delete monitorList;
	monitorList = NULL;
	monitor = NULL;

	// Finish CircAdapt simulation
	if (circulation != NULL)
	{
		// Save final specification of circulation
        specfilenameCA = string(basefilenameCA);
		specfilenameCA.append("_final");
        specfilenameCA.append(SPCEXT);
        CALLM (circulation->writeSpecification(specfilenameCA),
               "Cannot write specification file");
	
		// Close monitor files of circadapt
		CALLM (circulation->closeMonitorFiles(),
	       "Cannot close monitor files");

		// Close adaptation files
		if (circulation->performAdaptation())
		{
			// Close adaptation files
			CALLM (circulation->closeAdaptationFiles(),
				"Cannot close adaptation files");
		}

		// Destroy circulation if CircAdapt is used for mechanics.
		delete circulation;
		circulation = NULL;
	}

	// DEBUG: Replace look-up tables (Use only to create lut files)
    // CALLM (lutman->write(control->getLutfilename()),
    //        "Cannot save look-up table files");

	// Destroy look-up table manager
    if (lutman != NULL)
    {
        delete lutman;
        lutman = NULL;
    }

    // Close display
    delete display;
    display = NULL;

    // Destroy tissues in list
	tis_it = tissueList->begin();
	while (tis_it != tissueList->end())
	{
		delete *tis_it;
		tis_it++;
	}

	// Destroy list of tissues
    delete tissueList;
	tissueList = NULL;
    tissue = NULL;

    // Destroy schedulers in list
	sched_it = schedulerList->begin();
	while (sched_it != schedulerList->end())
	{
		delete *sched_it;
		sched_it++;
	}

	// Destroy list of schedulers
	delete schedulerList;
	schedulerList = NULL;
    scheduler = NULL;

	// Destroy specifications in list
	spec_it = specList->begin();
	while (spec_it != specList->end())
	{
		delete *spec_it;
		spec_it++;
	}

	// Destroy list of specifications
    delete specList;
	specList = NULL;
    spec = NULL;

	// Destroy configurations in list
	conf_it = configList->begin();
	while (conf_it != configList->end())
	{
		delete *conf_it;
		conf_it++;
	}

	// Destroy list of configurations
	delete configList;
	configList = NULL;
    config = NULL;

	// Destroy simulation control parameters
    delete control;
    control = NULL;

    // Finish inter process communication
    if (communicator != NULL)
    {
        // Terminate connections
        delete communicator;
        communicator = NULL;
    }

    // End of program
    exit(0);
}

