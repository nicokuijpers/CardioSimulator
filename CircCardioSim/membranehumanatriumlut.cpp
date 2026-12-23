#include <iostream>
#include <string>
#include <vector>
#include <ctime>
#include <cmath>
#include "settings.h"
#include "error.h"
#include "tokens.h"
#include "scanner.h"
#include "membranehumanatriumlut.h"

/*---------------------------------------------------------------+
| Class: MembraneHumanAtriumLut                                  |
| Membrane behaviour for the human atrial action potential       |
| using look-up tables.                                          |
| Inherits from Membrane class.                                  |
|                                                                |
| Membrane capacitance    : 100 pF                               |
| Length of atrium cell   : 100 micrometer                       |
| Diameter of atrium cell :  16 micrometer                       |
|                                                                |
| Literature:                                                    |
| Ionic mechanisms underlying human atrial action potential      |
| properties: insights from a mathematical model                 |
| Marc Courtemanche, Rafael J. Ramirez, and Stanley Nattel       |
| Am. J. Physiol. 275 (Heart Circ. Physiol. 44): H301-H321, 1998 |
|                                                                |
| Nico Kuijpers, August 6, 2001                                  |
| Eindhoven University of Technology                             |
|                                                                |
| Updated for new inheritance tree                               |
| Nico Kuijpers, December 24, 2001                               |
|                                                                |
| Method updateAccuracy() implemented.                           |
| Nico Kuijpers, August 2, 2002                                  |
+---------------------------------------------------------------*/


// Inline function to estimate action potential for given 
// membrane potential and elapsed time since the given membrane potential
inline double estimateAP (Time elapsedtime, double mempot)
{
    // Estimate action potential based on membrane potential and elapsed time
    return ((mempot - INITMEMPOT) * exp(APFACTOR * elapsedtime) + INITMEMPOT);
}


// DEBUG: Simulate extra current for spontaneous reexcitement
/*---------------------------------------------------------
inline double estimateAP (Time elapsedtime, double mempot)
{
    // Estimate action potential based on membrane potential and elapsed time
    double val;
    val = ((mempot - INITMEMPOT) * exp(APFACTOR * elapsedtime) + INITMEMPOT);

    // Simulate spontaneous re-excitement 100 ms after refractory period
    if (elapsedtime > 100000 && elapsedtime < 220000)
    {
        val += (THRESHOLDVAL - INITMEMPOT)*(elapsedtime-100000)*0.00001;
    }

    // Return estimated action potential
    return (val);
}
----------------------------------------------------------*/


// Constructor
MembraneHumanAtriumLut::MembraneHumanAtriumLut() 
{
    // Default initialization
    initialize();

    // Set membrane type to Human Atrial AP Model using LUT
    setMembraneType(MEM_HUMAN_ATRIUM_LUT);

    // Initialize intracellular calcium concentration
    setCalciumConcentration(INITCALCIUMCONC);

    // Initialize action potential time (last AP was one second before)
    aptime = INITAPTIME;

    // Initialize action potential number
    apnumber = 0;

    // Initialize number of stimulations
    nr_stim = 0;

    // Initialize interval time between last two stimulations
    interval_time = aptime;

    // Initialize membrane potential at end of refractory period
    mempot_refrac = THRESHOLDVAL;

    // Initialize pointer to look-up table for action potential
    aplut = NULL;
}


// Destructor
MembraneHumanAtriumLut::~MembraneHumanAtriumLut() 
{
    // Nothing
}


// Override method to update simulation accuracy
void MembraneHumanAtriumLut::updateAccuracy (double mempot, Time time)
{
    /*-----------------------------------------------------------+
    | Human Atrium LUT membrane behaviour requires:              |
    | Maximum accuracy during depolarization (0 - 2 ms).         |
    | High accuracy after depolarization till dip (2 - 27.7 ms). |
    | Medium accuracy after dip till plateau (27.7 - 91.23 ms).  |
    | Low accuracy after plateau during repolarization and rest. |
    |                                                            |
    | The membrane is refractory for restimulation during the    |
    | action potential until the end of the refractory period.   |
    +-----------------------------------------------------------*/

    // Update simulation accuracy
    if (getAccuracy() < MAXACCURACY && aptime < 2000)
    {
        // Maximum accuracy during depolarization
        setAccuracy(MAXACCURACY);
    }
    else  // getAccuracy() == MAXACCURACY || aptime >= 2000
    {
        switch (getAccuracy())
        {
            case MAXACCURACY: 
                 // High accuracy after depolarization till dip
                 if (aptime >= HIGHACCURACYAPTIME) 
                 {
                     setAccuracy(HIGHACCURACY);
                 }
                 break;
            case HIGHACCURACY:
                 // Medium accuracy after dip till plateau
                 if (aptime >= MEDIUMACCURACYAPTIME)
                 {
                     setAccuracy(MEDIUMACCURACY);
                 }
                 break;
            case MEDIUMACCURACY:
                 // Low accuracy after plateau during repolarization and rest
                 if (aptime >= LOWACCURACYAPTIME)
                 {
                     setAccuracy(LOWACCURACY);
                 }
                 break;
            default:
                 // Low accuracy remains until depolarization
                 break;
        }
    }

    // Update accuracy for stimulation nodes
    Membrane::updateAccuracy(mempot,time);
}


// Override method to update membrane state and ion currents
// Updated membrane current will be returned
// Input : membrane potential in mV
// Input : stimulus current in pA/pF or microA/cm2
// Input : simulation time step in microseconds
// Output: membrane current in pA/pF or microA/cm2
double MembraneHumanAtriumLut::updateIonCurrents 
                               (double Vmem, double Istim, Time timestep)
{
    // Variable declarations
    double memcur;     // Membrane current return value
    double Vap;        // Action potential
    double Vinp;       // Input membrane potential

    // Initialize action potential
    Vap = Vmem;

    // Initialize input membrane potential
    Vinp = Vmem;

    // Initialize membrane current return value
    memcur = 0.0;

    // Update action potential time
    aptime += timestep;

    // Estimate action potential when membrane is excitable
    if (isExcitable())
    {
        // Estimate action potential
        Vap = estimateAP(aptime - getRefracPeriod(),mempot_refrac);

        // Estimate input membrane potential
        Vinp = estimateAP(aptime - AP_LUT_TIMESTEP - getRefracPeriod(),
                          mempot_refrac);

        // Membrane may become active after (relative) refractory period
        if (Vmem > mempot_refrac && (Vmem - Vap) > RELTHRESHOLD)
        {
            // Change membrane state to refractory
            setRefractory();

            // Update interval time between last two stimulations
            interval_time = aptime;

            // Set pointer to look-up table to read
            aplut = lutman->getLookupTableRead (nr_stim,interval_time);

            // Increase number of stimulations
            nr_stim++;

            // Determine action potential time and action potential number
            aptime = 0;
            apnumber = aplut->getApNumber(aptime);
            while (aplut->getMemPotOut(aptime) < Vmem && 
                   aplut->getApNumber(aptime + AP_LUT_TIMESTEP) == apnumber)
            {
                // Increase action potential time
                aptime += AP_LUT_TIMESTEP;
            }
        }
    }

    // Determine action potential when membrane is refractory
    if (isRefractory())
    {
        // Determine action potential using look-up table
        if (aptime < AP_LUT_MAXTIME)
        {
            // Determine whether end of refractory period is reached
            if (aplut->getApNumber(aptime) != apnumber)
            {
                /*------------------------------------------+
                | No membrane potential defined for current |
                | action potential time. This indicates end |
                | of refractory period.                     |
                +------------------------------------------*/
                // Change membrane state to excitable
                setExcitable();

                /*------------------------------------------+
                | Determine the actual length of the        |
                | refractory period by searching for the    |
                | largest ap time for which the action      |
                | potential is defined in the look-up table.|
                +------------------------------------------*/
                // Use linear search to find largest ap time
                Time refrac_length = aptime - timestep;
                while (refrac_length < AP_LUT_MAXTIME &&
                       aplut->getApNumber(refrac_length) >= apnumber)
                {
                    // Increase length of refractory period
                    refrac_length += AP_LUT_TIMESTEP;
                }
                setRefracPeriod(refrac_length);

                // DEBUG: Consistency check
                // TO DO: Replace by assertions ASSERT
                if (aplut->getApNumber(refrac_length-AP_LUT_TIMESTEP) !=
                    apnumber)
                {
                    // Print warning message
                    cerr << "WARNING: Wrong action potential number ";
                    cerr << aplut->getApNumber(refrac_length-AP_LUT_TIMESTEP);
                    cerr << ", expected " << apnumber << "!\n";
                }

                // Update membrane potential at end of refractory period
                mempot_refrac = 
                    aplut->getMemPotOut(refrac_length - AP_LUT_TIMESTEP);

                // Estimate action potential
                Vap = estimateAP(aptime - getRefracPeriod(),mempot_refrac);

                // Estimate input membrane potential
                Vinp = estimateAP(aptime - AP_LUT_TIMESTEP - getRefracPeriod(),
                                  mempot_refrac);
            }
            else
            {
                // Determine action potential using look-up table
                Vap = aplut->getMemPotOut(aptime);

                // Determine input membrane potential using look-up table
                Vinp = aplut->getMemPotIn(aptime);
            }
        }
        else
        {
            // DEBUG: Warning: aptime is too large (should not happen)
            // DEBUG: Exception: refractory nodes
            // TO DO: Replace by assertions ASSERT
            if (!isType(REFRACNODE))
            {
                // Warning message when node is not a refractory node
                cerr << "WARNING: ap time " << aptime << " too large\n";
            }

            // Estimate action potential
            Vap = estimateAP(aptime - getRefracPeriod(),THRESHOLDVAL);

            // Estimate input membrane potential
            Vinp = estimateAP(aptime - AP_LUT_TIMESTEP - getRefracPeriod(),
                              THRESHOLDVAL);
        }
    }

    /*-----------------------------------------------------------------+
    | Compute membrane current taking influence factor into account.   |
    | Note that 0 <= factor <= 1.                                      |
    | factor == 1 means that it is assumed that the membrane behaviour |
    | fully compensates for influences due to internal and external    |
    | node currents.                                                   |
    | factor == 0 means that it is assumed that the membrane behaviour |
    | does not compensate at all for influences through internal and   |
    | external node currents.                                          |
    +-----------------------------------------------------------------*/

    // Different factors for different membrane states
    if (isExcitable())
    {
        // Compute membrane current influenced by excitable factor
        memcur = EXCITABLEFACTOR  * ((Vmem - Vap) / timestep) +
          (1.0 - EXCITABLEFACTOR) * ((Vinp - Vap) / AP_LUT_TIMESTEP);

        // Limit membrane current when membrane state is excitable
        if (memcur < -0.0004) memcur = -0.0004;
        if (memcur > 0.0004) memcur = 0.0004;
    }
    else // Membrane is refractory
    {
        // Compute membrane current influenced by refractory factor
        memcur = REFRACTORYFACTOR  * ((Vmem - Vap) / timestep) +
          (1.0 - REFRACTORYFACTOR) * ((Vinp - Vap) / AP_LUT_TIMESTEP);
    }

    // DEBUG: TO DO
    // Obtain intracellular calcium concentration from LUT
    // and set intracellular calcium concentration
    setCalciumConcentration(INITCALCIUMCONC);

    // Return membrane current (in pA/pF or microA/cm2, convert to millisecs)
	// Add stimulus current
    return (1000 * memcur) + Istim;
}


// Override method to copy state from other membrane
void MembraneHumanAtriumLut::copyState (Membrane *membrane)
{
    // Check membrane type
    if (membrane->getMembraneType() == getMembraneType())
    {
        // Copy specific membrane state
        copyState((MembraneHumanAtriumLut*) membrane);
    }
    else
    {
        // Copy generic membrane state
        Membrane::copyState (membrane);
    }
}


// Method to copy state from other human atrium LUT membrane
void MembraneHumanAtriumLut::copyState (MembraneHumanAtriumLut *membrane)
{
    // Copy generic state from other membrane
    Membrane::copyState (membrane);

    // Copy action potential time from other membrane
    aptime = membrane->aptime;

    // Copy action potential number from other membrane
    apnumber = membrane->apnumber;

    // Copy number of stimulations from other membrane
    nr_stim = membrane->nr_stim;

    // Copy stimulaton interval from other membrane
    interval_time = membrane->interval_time;

    // Copy membrane potential at end of refractory period
    mempot_refrac = membrane->mempot_refrac;

    // Copy pointer to look-up table for action potential from other membrane
    aplut = membrane->aplut;
}


// Override method to print membrane state
void MembraneHumanAtriumLut::print()
{
    // Print membrane state
    Membrane::print();
 
    // Print action potential time
    cout << "Action potential time  : " << aptime << "\n";

    // Print number of stimulations
    cout << "Number of stimulations : " << nr_stim << "\n";

    // Print interval time between last two stimulations
    cout << "Last interval time     : " << interval_time << "\n";
}


// Override method to write membrane information to file
void MembraneHumanAtriumLut::writeInfo (ostream *file)
{
    // Write membrane information to file
    *file << "% Human Atrial AP membrane behaviour using LUT\n";
    *file << "% Membrane state information:\n";
    *file << "%     1. Action potential time\n";
    *file << "%     2. Required accuracy for membrane behaviour\n";
    *file << "%     3. Number of stimulations\n";
    *file << "%     4. Stimulation interval\n";
}


// Override method to write membrane state to file
void MembraneHumanAtriumLut::writeState (ostream *file)
{
    // Write action potential time to file
    *file << aptime << "\t";

    // Write required accuracy for membrane behaviour to file
    *file << getAccuracy() << "\t";

    // Write number of stimulations to file
    *file << nr_stim << "\t";

    // Write interval time between last two stimulations to file
    *file << interval_time << "\t";
}


// Override method to write entire membrane state to log file
void MembraneHumanAtriumLut::writeLogFile (ostream *file)
{
    // Write membrane state to file
    Membrane::writeLogFile(file);
 
    // Write action potential time to file
    *file << aptime << "\t";

    // Write action potential number to file
    *file << apnumber << "\t";

    // Write number of stimulations to file
    *file << nr_stim << "\t";

    // Write interval time between last two stimulations to file
    *file << interval_time << "\t";

    // Write membrane potential at end of refractory period to file
    *file << mempot_refrac << "\t";
}
 
 
// Override method to read entire membrane state from log file
void MembraneHumanAtriumLut::readLogFile (Scanner *scanner)
{
    // Read membrane state from file
    Membrane::readLogFile (scanner);
 
    // Read action potential time from file
    aptime = (Time) scanner->expectInt();

    // Read action potential number from file
    apnumber = scanner->expectInt();

    // Read number of stimulations from file
    nr_stim = scanner->expectInt();

    // Read interval time between last two stimulations from file
    interval_time = (Time) scanner->expectInt();

    // Read membrane potential at end of refractory period from file
    mempot_refrac = scanner->expectDouble();

    // Set pointer to look-up table to read
    if (lutman != NULL)
    {
        aplut = lutman->getLookupTableRead (nr_stim,interval_time);
    }
}

