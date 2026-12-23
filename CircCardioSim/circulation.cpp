#include <iostream>
#include <fstream>
#include <string>
#include <cmath>
#include <ctime>
#include <cstring>
#include <list>
#include "defs.h"
#include "circsettings.h"
#include "error.h"
#include "tokens.h"
#include "scanner.h"
#include "circulation.h"

/*---------------------------------------------------------------+
| Class: Circulation                                             |
| Representation of heart and circulation to simulate beat to    |
| beat hemodynamics and mechanics.                               |
|                                                                |
| Nico Kuijpers and Theo Arts                                    |
| August 29, 2008                                                |
| Maastricht University                                          |
|                                                                |
| Evelien Hermeling	                                             |
| Include reference to fiber (CardioSimulator)                   |
| October 12, 2009			                                     |
| Maastricht University                                          |
|                                                                |
| Nico Kuijpers and Evelien Hermeling                            |
| Set reference to fiber for each cavity                         |
| December 28, 2009                                              |
| Maastricht University                                          |
|                                                                |
| Parameters adapt_wallvolume, adapt_wallarea, adapt_sarclength  |
| added to control adaptation during exercise                    |
| Nico Kuijpers, November 1, 2010                                |
|                                                                |
| Write ErrFlow in adaptation files.                             |
| Nico Kuijpers, November 9, 2010                                |
|                                                                |
| Set control parameters in method readSpecification()           |
| Nico Kuijpers, November 16, 2010                               |
|                                                                |
| Update work of all nodes in fibers each 0.1 ms                 |
| Nico Kuijpers, November 24, 2010                               |
+---------------------------------------------------------------*/

// Constructor: initialization only
Circulation::Circulation() 
{
    // Default initialization
    initialize();
}


// Constructor: read circulation parameters from file
Circulation::Circulation (string filename, list<Tissue*> *tissueList)
{
    // Default initialization
    initialize();

	// Read circulation parameters from file
    CALL (read(filename),ERR_READERR);

	// Set pointers to lists of tissues from CardioSimulator
	// The order of the tissues in tissueList determines
	// which fibers are assigned to each of the chambers
	if (tissueList != NULL)
	{
		list<Tissue*>::iterator t = tissueList->begin();
		if (t != tissueList->end())
		{
			// Set pointer to list of fibers for Left Ventricle
			fibers_LV = (*t)->getFiberList();
			t++;
		}
		if (t != tissueList->end())
		{
			// Set pointer to list of fibers for Left Atrium
			fibers_LA = (*t)->getFiberList();
			t++;
		}
		if (t != tissueList->end())
		{
			// Set pointer to list of fibers for Right Ventricle
			fibers_RV = (*t)->getFiberList();
			t++;
		}
		if (t != tissueList->end())
		{
			// Set pointer to list of fibers for Right Atrium
			fibers_RA = (*t)->getFiberList();
			t++;
		}
		if (t != tissueList->end())
		{
			// Set pointer to list of fibers for Septum of Ventricle
			fibers_SV = (*t)->getFiberList();
			t++;
		}
	}

	// Read specification parameters from file
	if (loadspecfile)
	{
		// Read specification parameters
		cout << "Read specification of circulation from " << specfilename << "\n";
		CALL (readSpecification(specfilename),ERR_READERR);
	}

	// Read configuration from file
	if (loadconfigfile)
	{
		// Read configuration
		cout << "Read configuration of circulation from " << configfilename << "\n";
		CALL (readConfiguration(configfilename),ERR_READERR);
	}

	// Read initial simulation state from file
	if (loadstatefile)
	{
		// Read initial simulation state
		cout << "Read initial state of circulation from " << statefilename << "\n";
		CALL (readState(statefilename),ERR_READERR);
	}
}


// Private method for default initialization
// This method should be called by constructors only
void Circulation::initialize()
{
	// Initialize simulation parameters
	sim_time           = 0;
	current_heartbeat  = 0;

	// Initialize adaptation and monitor time steps
	adapt_timestep     = CIRCADAPTTIMESTEP;
    mon_timestep       = CIRCMONTIMESTEP;
	startmonitortime   = CIRCSTARTMONTIME;

	// Initialize flags
    loadspecfile       = true;
    loadconfigfile     = true;
	loadstatefile      = true;
	pressurecontrol    = true;
	adaptrest          = false;
	adaptexercise      = false;
	adaptWV            = ADAPT_WV;
	adaptWA            = ADAPT_WA;
	adaptSL            = ADAPT_SL;

	// Initialize input/output file names
    specfilename       = CIRCSPECFILENAME;
    configfilename     = CIRCCONFIGFILENAME;
    statefilename      = CIRCSTATEFILENAME;
	outputfilename     = CIRCOUTPUTFILENAME;

    // Initialize list of pointers to monitor files;
    monfiles = new list<ofstream*>();

	// Initialize list of pointers to adaptation files;
    adaptfiles = new list<ofstream*>();

    // Initialize list of pointers to all circulation elements
    circ_elements = new list<CircElement*>();

	// Initialize list of pointers to all compliances
	compliances = new list<Compliance*>();

	// Initialize list of pointers to all flow ducts
	flowducts = new list<FlowDuct*>();

	// Initialize list of pointers to all chambers
	chambers = new list<Chamber*>();

	// Initialize list of pointers to all tubes
	tubes = new list<Tube*>();

	// Initialize list of pointers to all valves
	valves = new list<Valve*>();

	// Initialize list of pointers to all resistances
	resistances = new list<Resistance*>();

	// Initialize pointers to lists of fibers in CardioSimulator
	fibers_LA        = NULL;   // Left atrium
	fibers_RA        = NULL;   // Right atrium
	fibers_LV        = NULL;   // Left ventricle
	fibers_SV        = NULL;   // Septum of ventricle
	fibers_RV        = NULL;   // Right ventricle

	// Initialize pointers to specific chambers
	LeftAtrium       = NULL;   // Left atrium
	RightAtrium      = NULL;   // Right atrium
	LeftVentricle    = NULL;   // Left ventricle
	SeptumVentricle  = NULL;   // Septum of ventricle
	RightVentricle   = NULL;   // Right ventricle

	// Initialize pointer to pericardial sack
	Pericardium      = NULL;   // Pericardium

	// Initialize pointers to specific tubes
	LArt             = NULL;   // Aorta
	LVen             = NULL;   // Pulmonary venes
	RArt             = NULL;   // Pulmonary artery
	RVen             = NULL;   // Systemic venes

	// Initialize pointers to specific valves
	ValveLVen        = NULL;   // Inlet left atrium
	ValveLAv         = NULL;   // Mitral valve
	ValveLArt        = NULL;   // Aortic valve
	ValveRVen        = NULL;   // Inlet right atrium
	ValveRAv         = NULL;   // Tricuspid valve
	ValveRArt        = NULL;   // Pulmonary valve
	ValveASD         = NULL;   // Valve for ASD
	ValveVSD         = NULL;   // Valve for VSD
	ValveDUCT        = NULL;   // Valve for DUCT

	// Initialize pointers to specific resistances
	LRp              = NULL;   // Systemic peripheral resistance
	RRp              = NULL;   // Pulmonary peripheral resistance

	// Initialize circulation control parameters
	q0               = 0.0;    // Actual systemic flow
	p0               = 0.0;    // Actual systemic pressure
	tCycle           = 0.0;    // Actual cycle time

	// Initialize specification parameters
	qSpec            = 0.0;    // Specific systemic flow
	pSpec            = 0.0;    // Specific systemic pressure
	tCycleSpec       = 0.0;    // Specific cycle time
	pDropPulm        = 0.0;    // Pulmonary pressure drop
	pResp            = 0.0;    // Pressure from respiration

	// Initialize specification parameters for adaptation at rest
	qRest            = 0.0;    // Systemic flow for adaptation
	pRest            = 0.0;    // Systemic pressure for adaptation
	tCycleRest       = 0.0;    // Cycle time for adaptation

	// Initialize specification parameters for adaptation to exercise
	qExc             = 0.0;    // Systemic flow for adaptation
	pExc             = 0.0;    // Systemic pressure for adaptation
	tCycleExc        = 0.0;    // Cycle time for adaptation

	// Initialize variables for adaptation
	nrAdaptUpdates   = 0;      // Number of adaptation updates
	RVenFlowPrev     = 0.0;    // Flow through inlet right atrium
	RArtFlowPrev     = 0.0;    // Flow through pulmonary valve
	LVenFlowPrev     = 0.0;    // Flow through inlet left atrium
	LArtFlowPrev     = 0.0;    // Flow through aortic valve
	MeanFlowPrev     = 0.0;    // Mean flow through valves

	//Initialize variable for determining end-diastolic and end-systolic time points
	normp_minus_v_old			= 0.0;  
	normp_minus_v_increasing	= true;
	work_time                   = 0;
	endDiastole					= false; // If currently in end diastole
	endSystole					= false; // If currently in end systole
}


// Destructor
Circulation::~Circulation() 
{
    // Close monitor files when open
	if (monfiles != NULL)
	{
		// Close monitor files
		closeMonitorFiles();

		// Destroy list of pointers to monitor files
		delete monfiles;
		monfiles = NULL;
	}

	// Close adaptation files when open
	if (adaptfiles != NULL)
	{
		// Close adaptation files
		closeAdaptationFiles();

		// Destroy list of pointers to adaptation files
		delete adaptfiles;
		adaptfiles = NULL;
	}

    // Destroy all circulation elements
    if (circ_elements != NULL)
    {
        // Destroy all circulation elements in list
        list<CircElement*>::iterator ce = circ_elements->begin();
        while (ce != circ_elements->end())
        {
            delete *ce;
            ce++;
        }

        // Destroy list of pointers to circulation elements
        delete circ_elements;
        circ_elements = NULL;
    }

	// Destroy list of pointers to all compliances
	if (compliances != NULL)
	{
		delete compliances;
		compliances = NULL;
	}

	// Destroy list of pointers to all flow ducts
	if (flowducts != NULL)
	{
		delete flowducts;
		flowducts = NULL;
	}

	// Destroy list of pointers to all chambers
	if (chambers != NULL)
	{
		delete chambers;
		chambers = NULL;
	}

	// Destroy list of pointers to all tubes
	if (tubes != NULL)
	{
		delete tubes;
		tubes = NULL;
	}

	// Destroy list of pointers to all valves
	if (valves != NULL)
	{
		delete valves;
		valves = NULL;
	}

	// Destroy list of pointers to all resistances
	if (resistances != NULL)
	{
		delete resistances;
		resistances = NULL;
	}

	// Set pointers to lists of fibers to NULL
	fibers_LA        = NULL;   // Left atrium
	fibers_RA        = NULL;   // Right atrium
	fibers_LV        = NULL;   // Left ventricle
	fibers_SV        = NULL;   // Septum of ventricles
	fibers_RV        = NULL;   // Right ventricle

	// Set pointers to specific chambers to NULL
	LeftAtrium       = NULL;   // Left atrium
	RightAtrium      = NULL;   // Right atrium
	LeftVentricle    = NULL;   // Left ventricle
	SeptumVentricle  = NULL;   // Septum of ventricles
	RightVentricle   = NULL;   // Right ventricle

	// Set pointer to pericardial sack to NULL
	Pericardium      = NULL;   // Pericardium

	// Set pointers to specific tubes to NULL
	LArt             = NULL;   // Aorta
	LVen             = NULL;   // Pulmonary venes
	RArt             = NULL;   // Pulmonary artery
	RVen             = NULL;   // Systemic venes

	// Set pointers to specific valves to NULL
	ValveLVen        = NULL;   // Inlet left atrium
	ValveLAv         = NULL;   // Mitral valve
	ValveLArt        = NULL;   // Aortic valve
	ValveRVen        = NULL;   // Inlet right atrium
	ValveRAv         = NULL;   // Tricuspid valve
	ValveRArt        = NULL;   // Pulmonary valve
	ValveASD         = NULL;   // Valve for ASD
	ValveVSD         = NULL;   // Valve for VSD
	ValveDUCT        = NULL;   // Valve for DUCT

	// Set pointers to specific resistances to NULL
	LRp              = NULL;   // Systemic peripheral resistance
	RRp              = NULL;   // Pulmonary peripheral resistance
}


// Method to set simulation time
void Circulation::setSimulationTime (Time time)
{
    // Set simulation time
    sim_time = time;
	work_time = time;
}


// Method to set adaptation time step
void Circulation::setAdaptTimestep (Time time)
{
    // Set adaptation time step
    adapt_timestep = time;
}


// Method to set monitor time step
void Circulation::setMonitorTimestep (Time time)
{
    // Set monitor time step
    mon_timestep = time;
}


// Method to set start time for monitor files
void Circulation::setStartMonitorTime (Time time)
{
    // Set start time for monitor files
    startmonitortime = time;
}


// Private method to add chamber to circulation
void Circulation::addChamber (Chamber *chamber)
{
	// Add chamber to list of circulation elements
	circ_elements->insert(circ_elements->end(),chamber);

	// Add chamber to list of compliances
	compliances->insert(compliances->end(),chamber);

	// Add chamber to list of chambers
	chambers->insert(chambers->end(),chamber);
}


// Private method to add pericardial sack to circulation
void Circulation::addSack (Sack *sack)
{
	// Add sack to list of circulation elements
	circ_elements->insert(circ_elements->end(),sack);

	// Add sack to list of compliances
	compliances->insert(compliances->end(),sack);
}


// Private method to add tube to circulation
void Circulation::addTube (Tube *tube)
{
	// Add tube to list of circulation elements
	circ_elements->insert(circ_elements->end(),tube);

	// Add tube to list of compliances
	compliances->insert(compliances->end(),tube);

	// Add tube to list of tubes
	tubes->insert(tubes->end(),tube);
}


// Private method to add valve to circulation
void Circulation::addValve (Valve *valve)
{
	// Add valve to list of circulation elements
	circ_elements->insert(circ_elements->end(),valve);

	// Add valve to list of flow ducts
	flowducts->insert(flowducts->end(),valve);

	// Add valve to list of valves
	valves->insert(valves->end(),valve);
}


// Private method to add resistance to circulation
void Circulation::addResistance (Resistance *resistance)
{
	// Add resistance to list of circulation elements
	circ_elements->insert(circ_elements->end(),resistance);

	// Add resistance to list of flow ducts
	flowducts->insert(flowducts->end(),resistance);

	// Add resistance to list of resistances
	resistances->insert(resistances->end(),resistance);
}

// Method to start simulation of new heart beat
void Circulation::startHeartbeat()
{
	// Declaration of iterators
	list<Compliance*>::iterator co;
	list<Chamber*>::iterator ch;
	list<Tube*>::iterator tu;
	list<FlowDuct*>::iterator fl;
	list<Valve*>::iterator va;

	// Increase current heart beat number
	current_heartbeat++;

	// Perform adaptation step
	// DEBUG: START ADAPTATION AFTER 50 HEART BEATS
	if (performAdaptation() && current_heartbeat > 50)
	{
		// Perform adaptation step
		adapt();
	}

	// Set circulation control parameters
	if (adaptrest)
	{
		// Set actual systemic flow
		q0 = qRest;

		// Set actual systemic pressure
		p0 = pRest;

		// Set actual cycle time
		tCycle = tCycleRest;
	}
	else if (adaptexercise)
	{
		// Set actual systemic flow
		q0 = qExc;

		// Set actual systemic pressure
		p0 = pExc;

		// Set actual cycle time
		tCycle = tCycleExc;
	}
	else
	{
		// Set actual systemic flow
		q0 = qSpec;

		// Set actual systemic pressure
		p0 = pSpec;

		// Set actual cycle time
		tCycle = tCycleSpec;
	}

	// Initialize cavity pressures and cross-sections
	ch = chambers->begin();
	while (ch != chambers->end())
	{
		// Initialize cavity pressure and cross-section
		// Set actual cycle time
		(*ch)->initCavityMechanics(tCycle);

		// Next chamber
		ch++;
	}

	// Initialize adaptation variables for all flow ducts
	fl = flowducts->begin();
	while (fl != flowducts->end())
	{
		// Initialize adaption variables
		(*fl)->initAdaptation();

		// Next flow duct
		fl++;
	}

	// Initialize adaptation variables for all compliances
	co = compliances->begin();
	while (co != compliances->end())
	{
		// Initialize adaption variables
		(*co)->initAdaptation();

		// Next compliance
		co++;
	}

	// Initialize adaptation variables for TriSeg computation
	if (SeptumVentricle != NULL)
	{
		// Initialize adaptation variables for sheets at junctions
		Chamber::initAdaptJunction(LeftVentricle,SeptumVentricle,
				                   RightVentricle);
	}

	// Initialize number of adaptation updates
	nrAdaptUpdates = 0;
}


// Method to simulate one time step
void Circulation::simulate(Time timestep)
{
	// Declarations
	double deltaT;          // Time step (seconds)
	double pNorm;           // Normalized pressure drop for pulmonary circ
	double pulm_flow;       // Pulmonary flow
	double dL;              // Mitral leak signal
	double dR;              // Tricuspid leak signal
	double passiveLv;       // Passive leak of mitral valve
	double passiveRv;       // Passive leak of tricuspid valve
	double mitral_leak;     // Leak of mitral valve
	double tricuspid_leak;  // Leak of tricuspid valve
	Time   cycle_time;      // Cycle time in microseconds

	// Declaration of iterators
	list<Compliance*>::iterator co;
	list<Chamber*>::iterator ch;
	list<Tube*>::iterator tu;
	list<FlowDuct*>::iterator fl;
	list<Valve*>::iterator va;
	
	// Update simulation time (microseconds)
	sim_time += timestep;

	// Simulation time step (seconds)
	deltaT = 0.000001 * timestep;
		
	// Update cavity pressures and cross-sections for atria
	if (LeftAtrium != NULL)
	{
		// Update cavity pressure and cross-section for LA
		LeftAtrium->updateCavityMechanics(deltaT);
	}
	if (RightAtrium != NULL)
	{
		// Update cavity pressure and cross-section for RA
		RightAtrium->updateCavityMechanics(deltaT);
	}

	// Update cavity pressures and cross-sections for ventricles
	if (SeptumVentricle != NULL)
	{
		// Update ventricular mechanics based on TriSeg computation
        Chamber::updateVentricleMechanics(LeftVentricle,SeptumVentricle,
			                                  RightVentricle,deltaT);
	}
	else
	{
		// Update cavity pressures and cross-sections for ventricles
		if (LeftVentricle != NULL)
		{
			// Update cavity pressure and cross-section for LV
			LeftVentricle->updateCavityMechanics(deltaT);
		}
		if (RightVentricle != NULL)
		{
			// Update cavity pressure and cross-section for RV
			RightVentricle->updateCavityMechanics(deltaT);
		}
	}

	// Update work for all nodes in fibers each 0.1 ms
	if (sim_time % MECHANICSTIMESTEP == 0)
	{
		ch = chambers->begin();
		while (ch != chambers->end())
		{
			// Update work for all nodes in fibers
			(*ch)->updateWork();

			// Next chamber
			ch++;
		}
	}

	// Get end-diastolic and end-systolic time point
	// DEBUG TO DO: 
	// USE CYCLE TIME TO DETERMINE END OF DIASTOLE AND SYSTOLE
	// REPLACE CONSTANT "850000" WITH "1000000 * tCycle"
	// INTRODUCE CONSTANTS IN CIRCSETTINGS FOR "200000" AND "4500000"
	endDiastole = false;
	endSystole  = false;
	cycle_time = (Time) (1000000 * tCycle);
	if (LeftVentricle != NULL)
	{
		// if ((sim_time - 200000) % cycle_time == 0)
		if ((sim_time - 150000) % cycle_time == 0)
		{
			endDiastole = true;
			cout << "End diastole at " << sim_time << "\n";
		}
		// if ((sim_time - 450000) % cycle_time == 0)
		if ((sim_time - 400000) % cycle_time == 0)
		{
			endSystole = true;
			cout << "End systole at " << sim_time << "\n";
		}

		/*--------------------
		// normalized p minus normalized v is maximal at end systole
		// normalized p minus normalized v is minimal at end diastole
		double normp_minus_v;
		normp_minus_v = (LeftVentricle->getPressure())/p0 - 
			            (LeftVentricle->getVolume())/(q0*tCycle);
		if (normp_minus_v_increasing)
		{
			if (normp_minus_v_old > normp_minus_v &&
				sim_time >= work_time + 200000)
			{
				// maximum p-v reached
				// time point is end systole
				work_time = sim_time;
				endSystole = true;
				normp_minus_v_increasing = false;
			}
		}
		else
		{
			// endSystole = false;
			if (normp_minus_v_old < normp_minus_v && 
				sim_time >= work_time + 200000)
			{
				// minimum p-v reached
				// time point is end diastole
				work_time = sim_time;
				endDiastole = true;
				normp_minus_v_increasing = true;
			}
		}
		normp_minus_v_old  = normp_minus_v;
		----------------------*/
	}

	// Update mechanics for pericardial sack
	if  (Pericardium != NULL)
	{
		// Update mechanics for pericardial sack
		Pericardium->updateSackMechanics(LeftAtrium,RightAtrium,
		    LeftVentricle,SeptumVentricle,RightVentricle);
	}
		
	// Update tube pressures, wave impedances and cross-sections
    tu = tubes->begin();
    while (tu != tubes->end())
    {
		// Update tube pressure, wave impedance and cross-section
        (*tu)->updateTubeDynamics(deltaT);

		// Next tube
		tu++;
	}

	// Update systemic flow
	if (pressurecontrol)
	{
		// Open circulation:
		// Adjust systematic peripheral resistance to control blood pressure
		// Blood pressure is controlled by opening the circulation at
		// the systemic venes (RVen)
		// p0 is actual systemic pressure
		// q0 is actual systemic flow
		LRp->controlBloodPressure(p0,q0);
	}
	else
	{
		// Closed circulation:
		// Update systemic flow and
		// volume derivatives in neighboring compliances
		LRp->updateFlow();
	}

	// Non-linear pressure-flow relation of pulmonary circulation
	// Pulmonary flow increases with power of two with pressure drop
	// pNorm is normalized pressure drop for pulmonary circulation
	// pDropPulm is pulmonary pressure drop
	if (RightVentricle != NULL && RArt != NULL && LVen != NULL && RRp != NULL)
	{
		// Compute normalized pressure drop for pulmonary circulation
		pNorm = (RArt->getPressure() - LVen->getPressure()) / pDropPulm;

		// Compute pulmonary flow
		pulm_flow = pNorm * absval(pNorm) * q0;
		
		// Set flow for pulmonary peripheral resistance and
		// update volume derivatives in neighboring compliances
		RRp->setFlow(pulm_flow);
	}

	// Update flows around valves
	// Flow continuity
	// Time derivatives of volumes and boundary pressures pIn and pOut
	// Time derivatives of flows

	// Enlarged leak of atrioventricular valves during diastole
	// Mitral valve leak
	if (ValveLAv != NULL && LeftVentricle != NULL)
	{
		// Estimate mitral leak signal
		dL = LeftVentricle->estimateLeakSignal(MITRALLEAKPAR);

		// Passive leak of mitral valve
		passiveLv = 1 - tanh(dL*dL);

		// Determine leak of mitral valve (mitral regurgitation)
		mitral_leak = max(MITRALLEAKFACTOR*passiveLv,MITRALLEAKMIN);

		// Set leak of mitral valve
		ValveLAv->setLeak(mitral_leak);
	}

	// Tricuspid valve leak
	if (ValveRAv != NULL && RightVentricle != NULL)
	{
		// Estimate tricuspid leak signal
		dR = RightVentricle->estimateLeakSignal(TRICUSPIDLEAKPAR);

		// Passive leak of tricuspid valve
		passiveRv = 1 - tanh(dR*dR);

		// Determine leak of tricuspid valve
		tricuspid_leak = max(TRICUSPIDLEAKFACTOR*passiveRv,TRICUSPIDLEAKMIN);

		// Set leak of tricuspid valve
		ValveRAv->setLeak(tricuspid_leak);
	}

	// Venous outflow areas in the atria vary with venous diameter
	// Set cross-sections of open valves for atria inlets
	if (ValveLVen != NULL)
	{
		// Set cross-section of open valve for inlet left atrium
		ValveLVen->setOpenArea(LVen->getArea());
	}
	if (ValveRVen != NULL)
	{
		// Set cross-section of open valve for inlet right atrium
		ValveRVen->setOpenArea(RVen->getArea());
	}

	// Compute volume derivatives for all valves
    va = valves->begin();
    while (va != valves->end())
    {
		// Compute volume derivatives in neighboring compliances
        (*va)->computeVolumeDerivatives(deltaT);

		// Next valve
        va++;
    }

	// Compute flow derivatives for all valves
    va = valves->begin();
    while (va != valves->end())
    {
		// Compute flow derivative from pressure drop
        (*va)->computeFlowDerivative();

		// Next valve
        va++;
    }

	// Update adaptation variables
	if (sim_time % adapt_timestep == 0)
	{
		// Count number of adaptation updates
		nrAdaptUpdates++;

		// Update adaptation variables for all flow ducts
		fl = flowducts->begin();
		while (fl != flowducts->end())
		{
			// Update adaptation variables
			(*fl)->updateAdaptation();

			// Next flow duct
			fl++;
		}

		// Update adaptation variables for all compliances
		co = compliances->begin();
		while (co != compliances->end())
		{
			// Update adaptation variables
			(*co)->updateAdaptation();

			// Next compliance
			co++;
		}

		// Update adaptation variables for TriSeg computation
		if (SeptumVentricle != NULL)
		{
			// Update adaptation variables for sheets at junctions
			Chamber::updateAdaptJunction(LeftVentricle,SeptumVentricle,
					                         RightVentricle);
		}
	} // update adaptation variables

	// Update monitor files
	if (sim_time >= startmonitortime && sim_time % mon_timestep == 0)
	{
		// Update monitor files
		updateMonitorFiles();
	}
}


// Method to perform one adaptation step
void Circulation::adapt()
{
	// Declarations
	double RVenFlowCur;  // Current flow through inlet right atrium
	double RArtFlowCur;  // Current flow through pulmonary valve
	double LVenFlowCur;  // Current flow through inlet left atrium
	double LArtFlowCur;  // Current flow through aortic valve
	double MeanFlowCur;  // Mean flow for current heart beat
	double SumSquares;   // Sum of squares to compute standard deviation
	double StdFlow;      // Standard deviation of FlowCur - FlowPrev

	// Declaration of iterators
	list<FlowDuct*>::iterator fl;
	list<Tube*>::iterator tu;
	list<Chamber*>::iterator ch;

	// Consistency check: nrAdaptUpdates should be positive
	if (nrAdaptUpdates <= 0)
	{
		// Error: nrAdaptUpdates <= 0
		cerr << "ERROR: Circulation::adapt()\n";
		cerr << "ERROR: nrAdaptUpdates = " << nrAdaptUpdates << "\n";
		throw Error (ERR_INVALIDCALL);
	}

	// Compute mean flow through inlet right atrium
	if  (ValveRVen != NULL)
	{
		// Inlet right atrium
		RVenFlowCur = ValveRVen->getFlowSum() / nrAdaptUpdates;  
	}
	else
	{
		// Inlet right atrium
		RVenFlowCur = RVenFlowPrev;
	}
	
	// Compute mean flow through pulmonary valve
	if  (ValveRArt != NULL)
	{
		// Pulmonary valve
		RArtFlowCur = ValveRArt->getFlowSum() / nrAdaptUpdates; 
	}
	else
	{
		// Pulmonary valve
		RArtFlowCur = RArtFlowPrev;
	}

	// Compute mean flow through inlet left atrium
	if  (ValveLVen != NULL)
	{
		// Inlet left atrium
		LVenFlowCur = ValveLVen->getFlowSum() / nrAdaptUpdates;  
	}
	else
	{
		// Inlet left atrium
		LVenFlowCur = LVenFlowPrev;
	}

	// Compute mean flow through aortic valve
	if  (ValveLArt != NULL)
	{
		// Aortic valve
		LArtFlowCur = ValveLArt->getFlowSum() / nrAdaptUpdates;  
	}
	else
	{
		// Aortic valve
		LArtFlowCur = LArtFlowPrev;
	}

	// DEBUG TO DO:
	// Computation of StdFlow and MeanFlowCur is not valid in case one
	// or more of the valves ValveRVen, ValveRArt, ValveLVen, ValveLArt
	// is not present

	// Compute mean flow for current heart beat
	MeanFlowCur = (RVenFlowCur + RArtFlowCur + LVenFlowCur + LArtFlowCur) / 4.0;

	// Compute standard deviation of difference between FlowCur and FlowPrev
	// Standard deviation for vector x of length n is defined by
	// mean(x) = (SUM_i^n x_i) / n
	// std(x)  = sqrt((SUM_i^n (x_i - mean(x))^2) / (n-1))
	// Note the division by (n-1), which is equal to 3 in this case
	SumSquares =
	pow((RVenFlowCur - MeanFlowCur) - (RVenFlowPrev - MeanFlowPrev),2.0) +
	pow((RArtFlowCur - MeanFlowCur) - (RArtFlowPrev - MeanFlowPrev),2.0) +
	pow((LVenFlowCur - MeanFlowCur) - (LVenFlowPrev - MeanFlowPrev),2.0) +
	pow((LArtFlowCur - MeanFlowCur) - (LArtFlowPrev - MeanFlowPrev),2.0);
	StdFlow = sqrt(SumSquares/3.0);

	// Determine criterium for flow stationarity
	ErrFlow = StdFlow / MeanFlowCur;

	// Store current flows for adaptation after next heart beat
	RVenFlowPrev = RVenFlowCur;  // Inlet right atrium
	RArtFlowPrev = RArtFlowCur;  // Pulmonary valve
	LVenFlowPrev = LVenFlowCur;  // Inlet left atrium
	LArtFlowPrev = LArtFlowCur;  // Aortic valve
	MeanFlowPrev = MeanFlowCur;  // Mean flow through valves

	// Print flows on screen
	cout << "Mean flow RVen = " << 1.0e6 * RVenFlowCur << "\n";
	cout << "Mean flow RArt = " << 1.0e6 * RArtFlowCur << "\n";
	cout << "Mean flow LVen = " << 1.0e6 * LVenFlowCur << "\n";
	cout << "Mean flow LArt = " << 1.0e6 * LArtFlowCur << "\n";
	cout << "Mean flow RVen RArt LVen LArt   = " << 1.0e6 * MeanFlowCur;
	cout << " ml/s\n";
	cout << "Std flow  RVen Rart LVen Lart   = " << 1.0e6 * StdFlow;
	cout << " ml/s\n";
	cout << "Criterium for flow stationarity = " << ErrFlow << "\n";

	// Adaptation only when flow is stationary
	if (ErrFlow < ERRFLOWCRITERIUM)
	{
		// Adaptation for rest
		if (adaptrest)
		{
			// Print message on screen
			cout << "Adaptation for rest\n";

			// Adapt tube diameters
			tu = tubes->begin();
			while (tu != tubes->end())
			{
				// Adapt diameter of tube
				(*tu)->adaptDiameter(nrAdaptUpdates);

				// Next tube
				tu++;
			}
		} // End adaptation for rest
	
		// Adaptation for exercise
		if (adaptexercise)
		{
			// Print message on screen
			cout << "Adaptation for exercise\n";

			// Adapt tube wall thickness
			tu = tubes->begin();
			while (tu != tubes->end())
			{
				// Adapt wall volume of tube
				(*tu)->adaptWallVolume(nrAdaptUpdates);

				// Next tube
				tu++;
			}

			// Adapt sheets at junction for TriSeg computation
			if (SeptumVentricle != NULL)
			{
				// Adapt sheets at junction
				Chamber::adaptJunction(LeftVentricle,SeptumVentricle,
					                   RightVentricle,nrAdaptUpdates);
			}

			// Adapt sheet properties of chambers
			/*-----------------------------------
			ch = chambers->begin();
			while (ch != chambers->end())
			{
				// Adapt sheet properties
				(*ch)->adapt(adaptWV,adaptSL,adaptWA,nrAdaptUpdates);

				// Next chamber
				ch++;
			}
			---------------------------------------*/
			// DEBUG: DO NOT ADAPT ATRIA
			cerr << "WARNING: Atria not adapted!\n";
			LeftVentricle->adapt(adaptWV,adaptSL,adaptWA,nrAdaptUpdates);
			SeptumVentricle->adapt(adaptWV,adaptSL,adaptWA,nrAdaptUpdates);
			RightVentricle->adapt(adaptWV,adaptSL,adaptWA,nrAdaptUpdates);

			// Adapt pericardial sack
			if (Pericardium != NULL)
			{
				Pericardium->adapt();
			}

		} // End adaptation for exercise

	} // End adaptation

	// Update adaptation files
	updateAdaptationFiles();
}


// Method to print circulation parameters on screen
void Circulation::print() 
{
	// Declarations
	double qPrint;      // Print systemic flow
	double pPrint;      // Print systemic pressure
	double tCyclePrint; // Print cycle time

	// Print mode of adaptation
	if (adaptrest)
	{
		cout << "Adaptation at rest:\n";
		qPrint      = qRest;
		pPrint      = pRest;
		tCyclePrint = tCycleRest;
	}
	else if (adaptexercise)
	{
		cout << "Adaptation for exercise:\n";
		qPrint      = qExc;
		pPrint      = pExc;
		tCyclePrint = tCycleExc;
	}
	else
	{
		cout << "No adaptation:\n";
		qPrint      = qSpec;
		pPrint      = pSpec;
		tCyclePrint = tCycleSpec;
	}

	// Print simulation control paramters on screen
	cout << "Systemic flow         : " << 1000000 * qPrint << " ml/s\n";
	cout << "Systemic pressure     : " << 0.001 * pPrint << " kPa\n";
	cout << "Cycle time            : " << tCyclePrint << " s\n";

	// Print input/output file names on screen
    if (loadspecfile)
    {
        cout << "Specification file    : " << specfilename << "\n";
    }
    if (loadconfigfile)
    {
        cout << "Configuration file    : " << configfilename << "\n";
    }
    if (loadstatefile)
    {
        cout << "Initial state file    : " << statefilename << "\n";
    }
    cout << "Output file name      : " << outputfilename << "\n";
}


// Method to write circulation parameters to file
void Circulation::write(string filename) 
{
    // Declarations
    time_t  timestamp;             // Date and time
    char    datetime[MAXNAMLEN];   // String to store date and time

    // Write message to screen
    cout << "Write circulation parameters to file " << filename << "\n";

    // Open circulation parameters file to write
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
    file << "% Circulation parameters file: " << filename << "\n";
    file << "% Created by CircAdapt\n";
	file << "% " << datetime << "\n";

    // Write specification file name to file
    file << "% Specification parameters:\n";
    if (loadspecfile)
    {
        file << "specfilename       : " << specfilename << "\n";
    }
    else
    {
        file << "% specfilename       :\n";
    }
    file << "\n";

    // Write configuration file name to file
    file << "% Configuration parameters:\n";
    if (loadconfigfile)
    {
        file << "configfilename     : " << configfilename << "\n";
    }
    else
    {
        file << "% configfilename     :\n";
    }
    file << "\n";
    
    // Write initial state file name to file
	file << "% Initial state of circulation:\n";
    if (loadstatefile)
    {
        file << "statefilename      : " << statefilename << "\n";
    }
    else
    {
        file << "% statefilename      :\n";
    }
	file << "\n";

    // Write base name for output files to file
	file << "% Base name for output file: \n";
    file << "outputfilename     : " << outputfilename << "\n";
    file << "\n";

	// Write blood pressure control to file
	file << "% Blood pressure control (yes/no)\n";
	if (pressurecontrol)
	{
		file << "pressurecontrol    : yes\n";
	}
	else
	{
		file << "pressurecontrol    : no\n";
	}
	file << "\n";

	// Write mode of adaptation to file
	file << "% Mode of adaptation (rest/exercise/none)\n";
	if (adaptrest)
	{
		file << "adaptation         : rest\n";
	}
	else if (adaptexercise)
	{
		file << "adaptation         : exercise\n";
	}
	else
	{
		file << "adaptation         : none\n";
	}
	file << "\n";

	// Write flags for adaptation during exercise to file
	file << "% Control parameters for adaptation during exercise\n";
	if (adaptWV)
	{
		file << "adapt_wallvolume   : yes\n";
	}
	else
	{
		file << "adapt_wallvolume   : no\n";
	}
	if (adaptWA)
	{
		file << "adapt_wallarea     : yes\n";
	}
	else
	{
		file << "adapt_wallarea     : no\n";
	}
	if (adaptSL)
	{
		file << "adapt_sarclength   : yes\n";
	}
	else
	{
		file << "adapt_sarclength   : no\n";
	}
	file << "\n";

    // End of file
    file << "% End of circulation parameters file: ";
    file << filename << "\n";

    // Close circulation parameters file
    file.close();
}


// Method to read circulation parameters from file
void Circulation::read(string filename) 
{
    // Declarations
    Scanner *scanner;
    int      CurSym;   // Internal reference to Current Symbol

	// Initialize flags
    loadspecfile    = false;
    loadconfigfile  = false;
	loadstatefile   = false;
	pressurecontrol = false;
	adaptrest       = false;
	adaptexercise   = false;
	adaptWV         = false;
	adaptWA         = false;
	adaptSL         = false;

    // Open circulation parameters file and initialize scanner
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

    // Parse circulation parameters file
    CurSym = scanner->getNextSym();
    while (CurSym != T_EOF) 
    {
        if (scanner->getCurToken() == "specfilename")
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
        else if (scanner->getCurToken() == "statefilename")
        {
            scanner->expectSym (T_COLON);
            statefilename = scanner->expectString();
            loadstatefile = true;
        }
        else if (scanner->getCurToken() == "outputfilename")
        {
            scanner->expectSym (T_COLON);
            outputfilename = scanner->expectString();
        }
        else if (scanner->getCurToken() == "pressurecontrol")
        {
            scanner->expectSym (T_COLON);
            string answer = scanner->expectString();
			pressurecontrol = (answer == "yes");
        }
        else if (scanner->getCurToken() == "adaptation")
        {
            scanner->expectSym (T_COLON);
            string answer = scanner->expectString();
			adaptrest     = (answer == "rest");
			adaptexercise = (answer == "exercise");
        }
		else if (scanner->getCurToken() == "adapt_wallvolume")
        {
            scanner->expectSym (T_COLON);
            string answer = scanner->expectString();
			adaptWV = (answer == "yes");
        }
		else if (scanner->getCurToken() == "adapt_wallarea")
        {
            scanner->expectSym (T_COLON);
            string answer = scanner->expectString();
			adaptWA = (answer == "yes");
        }
		else if (scanner->getCurToken() == "adapt_sarclength")
        {
            scanner->expectSym (T_COLON);
            string answer = scanner->expectString();
			adaptSL = (answer == "yes");
        }
        else 
        {
            // Parse error
			cout << "\n";
            cout << "specfilename, configfilename, statefilename,\n";
			cout << "outputfilename, pressurecontrol, adaptation,\n";
			cout << "adapt_wallvolume, adapt_wallarea, adapt_sarclength\n";
            cout << "expected at line " << scanner->getCurLine() << "\n";
        }
        CurSym = scanner->getNextSym();
    } // while

    // Close circulation parameters file
    CALL (scanner->closeFile(),ERR_FUNCERROR);

    // Destroy scanner
    delete scanner;
    scanner = NULL;
}


// Method to write specification to file
void Circulation::writeSpecification (string filename)
{
	// Declarations
    time_t    timestamp;            // Date and time
    char      datetime[MAXNAMLEN];  // String to store date and time
	ofstream *file;                 // File pointer

    // Write message to screen
    cout << "Write specification parameters to file " << filename << "\n";

    // Open specification file to write
    file = new ofstream(filename.c_str());
    if (!*file) 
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
    *file << "% Circulation specification file: " << filename << "\n";
    *file << "% Created by CircAdapt\n";
	*file << "% " << datetime << "\n";

	// Write specification parameters to file
	*file << "\n";
	*file << "% Specification parameters for circulation:\n";
	*file << "qSpec      : " << qSpec      << "\t% Specific systemic flow [m3/s]\n";
	*file << "pSpec      : " << pSpec      << "\t% Specific systemic pressure [Pa]\n";
	*file << "tCycleSpec : " << tCycleSpec << "\t% Specific cycle time [s]\n";
	*file << "pDropPulm  : " << pDropPulm  << "\t% Pulmonary pressure drop [Pa]\n";
	*file << "pResp      : " << pResp      << "\t% Pressure from respiration [Pa]\n";
	*file << "\n";

	// Write specification parameters for adaptation at rest to file
	*file << "% Specification parameters for adaptation at rest:\n";
	*file << "qRest      : " << qRest      << "\t% Systemic flow for adaptation [m3/s]\n";
	*file << "pRest      : " << pRest      << "\t% Systemic pressure for adaptation [Pa]\n";
	*file << "tCycleRest : " << tCycleRest << "\t% Cycle time for adaptation [s]\n";
	*file << "\n";

	// Write specification parameters for adaptation to exercise to file
	*file << "% Specification parameters for adaptation to exercise:\n";
	*file << "qExc       : " << qExc       << "\t% Systemic flow for adaptation [m3/s]\n";
	*file << "pExc       : " << pExc       << "\t% Systemic pressure for adaptation [Pa]\n";
	*file << "tCycleExc  : " << tCycleExc  << "\t% Cycle time for adaptation [s]\n";
	*file << "\n";

	// Write specification parameters of all circulation elements to file
	*file << "% Specification parameters for circulation elements:\n";
    list<CircElement*>::iterator ce = circ_elements->begin();
    while (ce != circ_elements->end())
    {
		// Write circulation element name to file
		*file << (*ce)->getElementName() << " :\n";

		// Write specification parameters to file
		(*ce)->writeSpecification(file);

		// Next circulation element
        ce++;
    }

    // End of file
    *file << "% End of circulation specification file: ";
    *file << filename << "\n";

    // Close circulation specification file
    file->close();
}


// Method to read specification from file
void Circulation::readSpecification (string filename)
{
	// Declarations
    Scanner *scanner;         // Scanner
    int      CurSym;          // Internal reference to Current Symbol
	int      nrCircElements;  // Number of circulation elements

    // Open circulation specification file and initialize scanner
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

    // Parse circulation specification file
    CurSym = scanner->getNextSym();
    while (CurSym != T_EOF) 
    {
		// DEBUG START: Print current token on screen
		cout << "Current token = " << scanner->getCurToken() << "\n";
		// DEBUG END

        if (scanner->getCurToken() == "LeftAtrium")
        {
			// Left atrium
            scanner->expectSym(T_COLON);
			LeftAtrium = new Chamber("LeftAtrium",fibers_LA);
			LeftAtrium->readSpecification(scanner);
			addChamber(LeftAtrium);
        }
		else if (scanner->getCurToken() == "RightAtrium")
        {
			// Right atrium
            scanner->expectSym(T_COLON);
			RightAtrium = new Chamber("RightAtrium",fibers_RA);
			RightAtrium->readSpecification(scanner);
			addChamber(RightAtrium);
        }
		else if (scanner->getCurToken() == "LeftVentricle")
        {
			// Left ventricle
            scanner->expectSym(T_COLON);
			LeftVentricle = new Chamber("LeftVentricle",fibers_LV);
			LeftVentricle->readSpecification(scanner);
			addChamber(LeftVentricle);
        }
		else if (scanner->getCurToken() == "SeptumVentricle")
        {
			// Septum of ventricle
            scanner->expectSym(T_COLON);
			SeptumVentricle = new Chamber("SeptumVentricle",fibers_SV);
			SeptumVentricle->readSpecification(scanner);
			addChamber(SeptumVentricle);
        }
		else if (scanner->getCurToken() == "RightVentricle")
        {
			// Right ventricle
            scanner->expectSym(T_COLON);
			RightVentricle = new Chamber("RightVentricle",fibers_RV);
			RightVentricle->readSpecification(scanner);
			addChamber(RightVentricle);
        }
		else if (scanner->getCurToken() == "Pericardium")
        {
			// Pericardial sack
            scanner->expectSym(T_COLON);
            Pericardium = new Sack("Pericardium");
			Pericardium->readSpecification(scanner);
			addSack(Pericardium);
        }
		else if (scanner->getCurToken() == "LArt")
        {
			// Aorta (LArt)
            scanner->expectSym(T_COLON);
            LArt = new Tube("LArt");
			LArt->readSpecification(scanner);
			addTube(LArt);
        }
		else if (scanner->getCurToken() == "LVen")
        {
			// Pulmonary venes (LVen)
            scanner->expectSym(T_COLON);
            LVen = new Tube("LVen");
			LVen->readSpecification(scanner);
			addTube(LVen);
        }
		else if (scanner->getCurToken() == "RArt")
        {
			// Pulmonary artery (RArt)
            scanner->expectSym(T_COLON);
            RArt = new Tube("RArt");
			RArt->readSpecification(scanner);
			addTube(RArt);
        }
		else if (scanner->getCurToken() == "RVen")
        {
			// Systemic venes (RVen)
            scanner->expectSym(T_COLON);
            RVen = new Tube("RVen");
			RVen->readSpecification(scanner);
			addTube(RVen);
        }
		else if (scanner->getCurToken() == "ValveLVen")
        {
			// Inlet left atrium
            scanner->expectSym(T_COLON);
            ValveLVen = new Valve("ValveLVen");
			ValveLVen->readSpecification(scanner);
			addValve(ValveLVen);
        }
		else if (scanner->getCurToken() == "ValveLAv")
        {
			// Mitral valve
            scanner->expectSym(T_COLON);
            ValveLAv = new Valve("ValveLAv");
			ValveLAv->readSpecification(scanner);
			addValve(ValveLAv);
        }
		else if (scanner->getCurToken() == "ValveLArt")
        {
			// Aortic valve
            scanner->expectSym(T_COLON);
            ValveLArt = new Valve("ValveLArt");
			ValveLArt->readSpecification(scanner);
			addValve(ValveLArt);
        }
		else if (scanner->getCurToken() == "ValveRVen")
        {
			// Inlet right atrium
            scanner->expectSym(T_COLON);
            ValveRVen = new Valve("ValveRVen");
			ValveRVen->readSpecification(scanner);
			addValve(ValveRVen);
        }
		else if (scanner->getCurToken() == "ValveRAv")
        {
			// Tricuspid valve
            scanner->expectSym(T_COLON);
            ValveRAv = new Valve("ValveRAv");
			ValveRAv->readSpecification(scanner);
			addValve(ValveRAv);
        }
		else if (scanner->getCurToken() == "ValveRArt")
        {
			// Pulmonary valve
            scanner->expectSym(T_COLON);
            ValveRArt = new Valve("ValveRArt");
			ValveRArt->readSpecification(scanner);
			addValve(ValveRArt);
        }
		else if (scanner->getCurToken() == "ValveASD")
        {
			// Valve for ASD
            scanner->expectSym(T_COLON);
            ValveASD = new Valve("ValveASD");
			ValveASD->readSpecification(scanner);
			addValve(ValveASD);
        }
		else if (scanner->getCurToken() == "ValveVSD")
        {
			// Valve for VSD
            scanner->expectSym(T_COLON);
            ValveVSD = new Valve("ValveVSD");
			ValveVSD->readSpecification(scanner);
			addValve(ValveVSD);
        }
		else if (scanner->getCurToken() == "ValveDUCT")
        {
			// Valve for DUCT
            scanner->expectSym(T_COLON);
            ValveDUCT = new Valve("ValveDUCT");
			ValveDUCT->readSpecification(scanner);
			addValve(ValveDUCT);
        }
		else if (scanner->getCurToken() == "LRp")
        {
			// Systemic peripheral resistance (LRp)
            scanner->expectSym(T_COLON);
            LRp = new Resistance("LRp");
			LRp->readSpecification(scanner);
			addResistance(LRp);
        }
		else if (scanner->getCurToken() == "RRp")
        {
			// Pulmonary peripheral resistance (RRp)
            scanner->expectSym(T_COLON);
            RRp = new Resistance("RRp");
			RRp->readSpecification(scanner);
			addResistance(RRp);
        }
		else if (scanner->getCurToken() == "qSpec")
		{
			// Specific systemic flow
			scanner->expectSym(T_COLON);
			qSpec = scanner->expectDouble();
		}
		else if (scanner->getCurToken() == "pSpec")
		{
			// Specific systemic pressure
			scanner->expectSym(T_COLON);
			pSpec = scanner->expectDouble();
		}
		else if (scanner->getCurToken() == "tCycleSpec")
		{
			// Specific cycle time
			scanner->expectSym(T_COLON);
			tCycleSpec = scanner->expectDouble();
		}
		else if (scanner->getCurToken() == "pDropPulm")
		{
			// Pulmonary pressure drop
			scanner->expectSym(T_COLON);
			pDropPulm = scanner->expectDouble();
		}
		else if (scanner->getCurToken() == "pResp")
		{
			// Pressure from respiration
			scanner->expectSym(T_COLON);
			pResp = scanner->expectDouble();
		}
		else if (scanner->getCurToken() == "qRest")
		{
			// Systemic flow for adaptation at rest
			scanner->expectSym(T_COLON);
			qRest = scanner->expectDouble();
		}
		else if (scanner->getCurToken() == "pRest")
		{
			// Systemic pressure for adaptation at rest
			scanner->expectSym(T_COLON);
			pRest = scanner->expectDouble();
		}
		else if (scanner->getCurToken() == "tCycleRest")
		{
			// Cycle time for adaptation at rest
			scanner->expectSym(T_COLON);
			tCycleRest = scanner->expectDouble();
		}
		else if (scanner->getCurToken() == "qExc")
		{
			// Systemic flow for adaptation to exercise
			scanner->expectSym(T_COLON);
			qExc = scanner->expectDouble();
		}
		else if (scanner->getCurToken() == "pExc")
		{
			// Systemic pressure for adaptation to exercise
			scanner->expectSym(T_COLON);
			pExc = scanner->expectDouble();
		}
		else if (scanner->getCurToken() == "tCycleExc")
		{
			// Cycle time for adaptation to exercise
			scanner->expectSym(T_COLON);
			tCycleExc = scanner->expectDouble();
		}
        else 
        {
            // Parse error
			cout << "\n";
            cout << "LeftAtrium, RightAtrium, LeftVentricle, ";
			cout << "SeptumVentricle, RightVentricle,\n";
			cout << "Pericardium, LArt, LVen, RArt, RVen, ";
            cout << "ValveLVen, ValveLAv, ValveLArt,\n";
			cout << "ValveRVen, ValveRAv, ValveRArt, ";
			cout << "ValveASD, ValveVSD, ValveDUCT,\n";
			cout << "LRp, RRp, qSpec, pSpec, tCycleSpec, ";
			cout << "pDropPulm, pResp, qRest, pRest, tCycleRest,\n";
			cout << "qExc, pExc or tCycleExc ";
            cout << "expected at line " << scanner->getCurLine() << "\n";
        }
        CurSym = scanner->getNextSym();

    } // while not end of file

    // Close circulation specification file
    CALL (scanner->closeFile(),ERR_FUNCERROR);

    // Destroy scanner
    delete scanner;
    scanner = NULL;

	// Set circulation control parameters
	if (adaptrest)
	{
		// Set actual systemic flow
		q0 = qRest;

		// Set actual systemic pressure
		p0 = pRest;

		// Set actual cycle time
		tCycle = tCycleRest;
	}
	else if (adaptexercise)
	{
		// Set actual systemic flow
		q0 = qExc;

		// Set actual systemic pressure
		p0 = pExc;

		// Set actual cycle time
		tCycle = tCycleExc;
	}
	else
	{
		// Set actual systemic flow
		q0 = qSpec;

		// Set actual systemic pressure
		p0 = pSpec;

		// Set actual cycle time
		tCycle = tCycleSpec;
	}

	// Consistency check on number of circulation elements
	nrCircElements = (int) circ_elements->size();
#ifdef TWINBUBBLE
	// Ventricular septum
	if (nrCircElements != NRCIRCELEMENTS)
	{
		// Error: wrong number of circulation elements
		// cerr << "ERROR: Number of circulation elements is ";
		// cerr << nrCircElements;
		// cerr << " (expected: " << NRCIRCELEMENTS << ")\n";
		// throw Error (ERR_SETTINGS);
		cerr << "WARNING: only part of circulation modeled!\n";
	}
#else
	// No ventricular septum
	if (nrCircElements != NRCIRCELEMENTS - 1)
	{
		// Error: wrong number of circulation elements
		// cerr << "ERROR: Number of circulation elements is ";
		// cerr << nrCircElements;
		// cerr << " (expected: " << NRCIRCELEMENTS - 1 << ")\n";
		// throw Error (ERR_SETTINGS);
		cerr << "WARNING: only part of circulation modeled!\n";
	}
#endif
}


// Method to write configuration to file
void Circulation::writeConfiguration (string filename)
{
	// Declarations
    time_t    timestamp;            // Date and time
    char      datetime[MAXNAMLEN];  // String to store date and time
	ofstream *file;                 // File pointer

    // Write message to screen
    cout << "Write configuration of circulation to file " << filename << "\n";

    // Open specification file to write
    file = new ofstream(filename.c_str());
    if (!*file) 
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
    *file << "% Circulation configuration file: " << filename << "\n";
    *file << "% Created by CircAdapt\n";
	*file << "% " << datetime << "\n";

	// Write configuration of all circulation elements to file
	*file << "% Configuration of circulation elements:\n";
    list<CircElement*>::iterator ce = circ_elements->begin();
    while (ce != circ_elements->end())
    {
		// Write circulation element name to file
		*file << (*ce)->getElementName() << " :\n";

		// Write configuration to file
		(*ce)->writeConfiguration(file);

		// Next circulation element
        ce++;
    }

    // End of file
    *file << "% End of circulation configuration file: ";
    *file << filename << "\n";

    // Close circulation configuration file
    file->close();
}


// Method to read configuration from file
void Circulation::readConfiguration (string filename)
{
	// Declarations
    Scanner     *scanner;       // Scanner
	CircElement *element;       // Pointer to circulation element
    int          CurSym;        // Internal reference to Current Symbol
	string       element_name;  // Name of circulation element

	// Declaration of iterator
	list<CircElement*>::iterator ce;

    // Open circulation configuration file and initialize scanner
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

    // Parse circulation configuration file
    CurSym = scanner->getNextSym();
    while (CurSym != T_EOF) 
    {
		// Name of circulation element
		element_name = scanner->getCurToken();
		scanner->expectSym(T_COLON);

		// Obtain circulation element from list
		element = NULL;
		ce = circ_elements->begin();
		while (ce != circ_elements->end() && element == NULL)
		{
			// Check name of circulation element
			if ((*ce)->getElementName() == element_name)
			{
				// Element found
				element = (*ce);
			}

			// Next circulation element
			ce++;
		}

		// Consistency check
		if (element == NULL)
		{
			// ERROR: Element not found
			cerr << "ERROR: Circulation element ";
			cerr << element_name << " does not exist\n";

			// Close circulation configuration file
			CALL (scanner->closeFile(),ERR_FUNCERROR);

			// Generate error message
			throw Error (ERR_READERR);
		}

		// Configure circulation element
		element->readConfiguration(scanner,compliances);

		// Read next symbol
		CurSym = scanner->getNextSym();

    } // while not end of file

    // Close circulation configuration file
    CALL (scanner->closeFile(),ERR_FUNCERROR);

    // Destroy scanner
    delete scanner;
    scanner = NULL;
}


// Method to write circulation state to file
void Circulation::writeState (string filename)
{
	// Declarations
    time_t    timestamp;            // Date and time
    char      datetime[MAXNAMLEN];  // String to store date and time
	ofstream *file;                 // File pointer

    // Write message to screen
    cout << "Write state of circulation to file " << filename << "\n";

    // Open circulation state file to write
    file = new ofstream(filename.c_str());
    if (!*file) 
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
    *file << "% Circulation state file: " << filename << "\n";
    *file << "% Created by CircAdapt\n";
	*file << "% " << datetime << "\n";

	// Write state of all circulation elements to file
	*file << "% Simulation state variables of circulation elements:\n";
    list<CircElement*>::iterator ce = circ_elements->begin();
    while (ce != circ_elements->end())
    {
		// Write circulation element name to file
		*file << (*ce)->getElementName() << " :\n";

		// Write state to file
		(*ce)->writeState(file);

		// Next circulation element
        ce++;
    }

    // End of file
    *file << "% End of circulation state file: ";
    *file << filename << "\n";

    // Close circulation state file
    file->close();
}


// Method to read circulation state from file
void Circulation::readState (string filename)
{
	// Declarations
    Scanner     *scanner;       // Scanner
	CircElement *element;       // Pointer to circulation element
    int          CurSym;        // Internal reference to Current Symbol
	string       dummy;         // Dummy string
	string       element_name;  // Name of circulation element
	
	// Declaration of iterator
	list<CircElement*>::iterator ce;

    // Open circulation state file and initialize scanner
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

    // Parse circulation state file
    CurSym = scanner->getNextSym();

    while (CurSym != T_EOF) 
    {
		// Name of circulation element
		element_name = scanner->getCurToken();
		scanner->expectSym(T_COLON);

		// Obtain circulation element from list
		element = NULL;
		ce = circ_elements->begin();
		while (ce != circ_elements->end() && element == NULL)
		{
			// Check name of circulation element
			if ((*ce)->getElementName() == element_name)
			{
				// Element found
				element = (*ce);
			}

			// Next circulation element
			ce++;
		}

		// Consistency check
		if (element == NULL)
		{
			// ERROR: Element not found
			cerr << "ERROR: Circulation element ";
			cerr << element_name << " does not exist\n";

			// Close circulation state file
			CALL (scanner->closeFile(),ERR_FUNCERROR);

			// Generate error message
			throw Error (ERR_READERR);
		}
		else
		{
			// Read element state from file
			element->readState(scanner);
		}

		// Read next symbol
		CurSym = scanner->getNextSym();

    } // while not end of file

    // Close circulation state file
    CALL (scanner->closeFile(),ERR_FUNCERROR);

    // Destroy scanner
    delete scanner;
    scanner = NULL;
}


// Method to open monitor file to write
void Circulation::openMonitorFiles (string filename)
{
    // Declarations
    string     monfilename;             // Monitor file name
    time_t     timestamp;               // Date and time
    char       datetime[MAXNAMLEN];     // String to store date and time
	int        colnr;                   // Column number in monitor file
    ofstream  *monfile;                 // Monitor file pointer

	// Declaration of iterator
	list<CircElement*>::iterator ce;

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

    // Open one monitor file for each circulation element
    ce = circ_elements->begin();
    while (ce != circ_elements->end())
    {
        // Construct monitor file name using filename and element name
		monfilename = string(filename);
		monfilename.append("_");
		monfilename.append((*ce)->getElementName());
		monfilename.append(MONEXT);

        // Write message to screen
        cout << "Open monitor file " << monfilename << "\n";

        // Open monitor file to write
        monfile = new ofstream (monfilename.c_str());
        if (!*monfile) 
        {
           cerr << "Cannot open file " << monfilename << "\n";
           throw Error (ERR_OPENERR);
        }

        // Set precision for monitor file
        monfile->precision(PRECISION);

        // Write monitor file header
        *monfile << "% Circulation monitor file: " << monfilename << "\n";
        *monfile << "% Created by CircAdapt\n";
        *monfile << "% " << datetime << "\n";

        // Write some explanation in the monitor file
        *monfile << "% Monitor information for ";
		*monfile << (*ce)->getElementName() << "\n";
        *monfile << "%\n";

		// Write information to monitor file
		// Column number will be updated by circ element
		colnr = 1;
		(*ce)->writeMonitorInfo(monfile,&colnr);

        // Apend new pointer to monitor file to list of monitor files
        monfiles->insert(monfiles->end(),monfile);

        // Next circulaton element
        ce++;
    }

    // Leave monitor files open
}


// Method to update monitor file
void Circulation::updateMonitorFiles()
{
	// Declaration of iterators
	list<CircElement*>::iterator ce;
	list<ofstream*>::iterator monfile;

	// Update monitor file for each circulation element
    ce = circ_elements->begin();
    monfile = monfiles->begin();
    while (monfile != monfiles->end())
    {
        // Consistency check
        if (!**monfile)
        {
            throw Error (ERR_OPENERR);
        }

        {
            // Write state of circulation element to file
            (*ce)->writeMonitorState(*monfile);

            // New line
            **monfile << "\n";
        }

        // Next monitor file

        monfile++;

        // Next circulation element
        ce++;
    }
}


// Method to close monitor file
void Circulation::closeMonitorFiles()
{
	// Declaration of iterator
	list<ofstream *>::iterator monfile;
    
	// Close all monitor files
    monfile = monfiles->begin();
    while (monfile != monfiles->end())
    {
        // Close monitor file when open
        if (**monfile)
        {
            // Close monitor file
            (*monfile)->close();
        }

        // Next monitor file
        monfile++;
    }
}


// Method to open adaptation files to write
void Circulation::openAdaptationFiles (string filename)
{
    // Declarations
    string     adaptfilename;           // Adaptation file name
    time_t     timestamp;               // Date and time
    char       datetime[MAXNAMLEN];     // String to store date and time
	int        colnr;                   // Column number in monitor file
    ofstream  *adaptfile;               // Adaptation file pointer

	// Declaration of iterator
	list<Compliance*>::iterator co;
	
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

    // Open one adaptation file for each compliance
    co = compliances->begin();
    while (co != compliances->end())
    {
        // Construct adaptation file name using filename and element name
		adaptfilename = string(filename);
		adaptfilename.append("_");
		adaptfilename.append((*co)->getElementName());
		adaptfilename.append(ADPEXT);

        // Write message to screen
        cout << "Open adaptation file " << adaptfilename << "\n";

        // Open adaptation file to write
        adaptfile = new ofstream (adaptfilename.c_str());
        if (!*adaptfile) 
        {
           cerr << "Cannot open file " << adaptfilename << "\n";
           throw Error (ERR_OPENERR);
        }

        // Set precision for adaptation file
        adaptfile->precision(PRECISION);

        // Write adaptation file header
        *adaptfile << "% Circulation adaptation file: " << adaptfilename << "\n";
        *adaptfile << "% Created by CircAdapt\n";
        *adaptfile << "% " << datetime << "\n";

        // Write some explanation in the adaptation file
        *adaptfile << "% Adaptation information for ";
		*adaptfile << (*co)->getElementName() << "\n";
        *adaptfile << "%\n";

		// Write general information to adaptation file
		*adaptfile << "% 1. Criterium for flow stationarity (ErrFlow) [-]\n";

		// Write specific information to adaptation file
		// Column number will be updated by compliance
		colnr = 2;
		(*co)->writeAdaptationInfo(adaptfile,&colnr);

        // Apend new pointer to adaptation file to list of adaptation files
        adaptfiles->insert(adaptfiles->end(),adaptfile);

        // Next compliance
        co++;
    }

    // Leave adaptation files open
}


// Method to update adaptation files
void Circulation::updateAdaptationFiles()
{
	// Declaration of iterators
	list<Compliance*>::iterator co;
	list<ofstream*>::iterator adaptfile;

	// Update adaptation file for each compliance
    co = compliances->begin();
    adaptfile = adaptfiles->begin();
    while (adaptfile != adaptfiles->end())
    {
        // Consistency check
        if (!**adaptfile)
        {
            throw Error (ERR_OPENERR);
        }
        else
        {
			// Write general adaptation state to file
			**adaptfile << ErrFlow << "\t";

            // Write adaptation state of compliance to file
            (*co)->writeAdaptationState(*adaptfile);

            // New line
            **adaptfile << "\n";
        }

        // Next adaptation file
        adaptfile++;

        // Next compliance
        co++;
    }
}


// Method to close adaptation files
void Circulation::closeAdaptationFiles()
{
	// Declaration of iterator
	list<ofstream *>::iterator adaptfile;
    
	// Close all adaptation files
    adaptfile = adaptfiles->begin();
    while (adaptfile != adaptfiles->end())
    {
        // Close adaptation file when open
        if (**adaptfile)
        {
            // Close adaptation file
            (*adaptfile)->close();
        }

        // Next adaptation file
        adaptfile++;
    }
}


// Method to create default circulation
void Circulation::create()
{
	// Create default circulation

	// Set specification parameters for circulation
	qSpec      =     8.5000e-005; // Specific systemic flow
	pSpec      = 12200.0;         // Specific systemic pressure
	tCycleSpec =     0.85;        // Specific cycle time
	pDropPulm  =  2500.0;         // Pulmonary pressure drop
    // pDropPulm  =  1500.0;         // Pulmonary pressure drop (Joost)
	pResp      =     0.0;         // Pressure from respiration

	// Set specification parameters for adaptation at rest
	qRest      =     8.5000e-005;  // Systemic flow for adaptation
	pRest      = 12200.0;          // Systemic pressure for adaptation
	tCycleRest =     0.85;         // Cycle time for adaptation

	// Set specification parameters for adaptation to exercise
	qExc       =     2.5500e-004;  // Systemic flow for adaptation
	pExc       = 12200.0;          // Systemic pressure for adaptation
	tCycleExc  =     0.426;        // Cycle time for adaptation
	// DEBUG
	// qExc       =     8.5000e-005;  // Systemic flow for adaptation
	// pExc       = 12200.0;          // Systemic pressure for adaptation
	// tCycleExc  =     0.85;         // Cycle time for adaptation

	// Left atrium
	LeftAtrium = new Chamber("LeftAtrium",fibers_LA);
	LeftAtrium->setParLeftAtrium();
	addChamber(LeftAtrium);
       
	// Right atrium
	RightAtrium = new Chamber("RightAtrium",fibers_RA);
	RightAtrium->setParRightAtrium();
	addChamber(RightAtrium);
       
	// Left ventricle
	LeftVentricle = new Chamber("LeftVentricle",fibers_LV);
	LeftVentricle->setParLeftVentricle(adaptexercise);
	addChamber(LeftVentricle);

#ifdef TWINBUBBLE
	// Septum of ventricle
	SeptumVentricle = new Chamber("SeptumVentricle",fibers_SV);
	SeptumVentricle->setParSeptumVentricle(adaptexercise);
	addChamber(SeptumVentricle);
#endif

	// Right ventricle
	RightVentricle = new Chamber("RightVentricle",fibers_RV);
	RightVentricle->setParRightVentricle(adaptexercise);
	addChamber(RightVentricle);
        
	// Pericardial sack
    Pericardium = new Sack("Pericardium");
	Pericardium->setParPericardium();
	addSack(Pericardium);
       
	// Aorta (LArt)
    LArt = new Tube("LArt");
	LArt->setParLArt();
	addTube(LArt);

	// Pulmonary venes (LVen)
    LVen = new Tube("LVen");
	LVen->setParLVen();
	addTube(LVen);
       
	// Pulmonary artery (RArt)
    RArt = new Tube("RArt");
	RArt->setParRArt();
	addTube(RArt);

	// Systemic venes (RVen)
    RVen = new Tube("RVen");
	RVen->setParRVen();
	addTube(RVen);

	// Inlet left atrium (ValveLVen) 
    ValveLVen = new Valve("ValveLVen");
	ValveLVen->setParValveLVen(LVen,LeftAtrium);
	addValve(ValveLVen);

	// Mitral valve (ValveLAv)
    ValveLAv = new Valve("ValveLAv");
	ValveLAv->setParValveLAv(LeftAtrium,LeftVentricle);
	addValve(ValveLAv);

	// Aortic valve (ValveLArt)
    ValveLArt = new Valve("ValveLArt");
	ValveLArt->setParValveLArt(LeftVentricle,LArt);
	addValve(ValveLArt);

	// Inlet right atrium (ValveRVen) 
    ValveRVen = new Valve("ValveRVen");
	ValveRVen->setParValveRVen(RVen,RightAtrium);
	addValve(ValveRVen);

	// Tricuspid valve (ValveRAv)
    ValveRAv = new Valve("ValveRAv");
	ValveRAv->setParValveRAv(RightAtrium,RightVentricle);
	addValve(ValveRAv);

	// Pulmonary valve (ValveRArt)
    ValveRArt = new Valve("ValveRArt");
	ValveRArt->setParValveRArt(RightVentricle,RArt);
	addValve(ValveRArt);

	// Valve for ASD (ValveASD)
    ValveASD = new Valve("ValveASD");
	ValveASD->setParValveASD(LeftAtrium,RightAtrium);
	addValve(ValveASD);

	// Valve for VSD (ValveVSD)
    ValveVSD = new Valve("ValveVSD");
	ValveVSD->setParValveVSD(LeftVentricle,RightVentricle);
	addValve(ValveVSD);

	// Valve for DUCT (ValveDUCT)
    ValveDUCT = new Valve("ValveDUCT");
	ValveDUCT->setParValveDUCT(LArt,RArt);
	addValve(ValveDUCT);

	// Systemic peripheral resistance (LRp)
    LRp = new Resistance("LRp");
	LRp->setParLRp(LArt,RVen);
	addResistance(LRp);

	// Pulmonary peripheral resistance (RRp)
    RRp = new Resistance("RRp");
	RRp->setParRRp(RArt,LVen);
	addResistance(RRp);
}
