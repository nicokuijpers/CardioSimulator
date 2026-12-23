#include <iostream>
#include <cmath>
#include "settings.h"
#include "error.h"
#include "scanner.h"
#include "membranebeelerfast.h"

/*---------------------------------------------------------------+
| Class: MembraneBeelerFast                                      |
| Class for simulation of ventricle membrane behavior based on   |
| the Beeler-Reuter model.                                       |
| Distinguishes between accurate and non-accurate simulation     |
| dependent on membrane state.                                   |
| Inherits from MembraneBeelerReuter class.                      |
|                                                                |
| Nico Kuijpers, April 23, 2001                                  |
| Eindhoven University of Technology                             |
|                                                                |
| Updated for new inheritance tree                               |
| Nico Kuijpers, January 2, 2002                                 |
+---------------------------------------------------------------*/
    

// Definition of Beeler-Reuter constants
const double MembraneBeelerFast::gNa  = 4;
const double MembraneBeelerFast::gNaC = 0.003;
const double MembraneBeelerFast::gS   = 0.09;
const double MembraneBeelerFast::ENa  = 50;

// Definition of Beeler-Reuter constant for fast simulation
const double MembraneBeelerFast::Ina_steady_state = -0.4045;


// Constructor
MembraneBeelerFast::MembraneBeelerFast() 
{
    // Default initialization
    initialize();

    // Set membrane type to fast Beeler-Reuter membrane behaviour
    setMembraneType(MEM_BEELER_FAST);

    // Initialize Beeler-Reuter state variables
    m = 0.0107225;
    h = 0.988517;
    j = 0.988783;
    x = 0.000184056;
    d = 0.00206922;
    f = 0.999997;
    c = 6.99586e-08;

    // Initialize Beeler-Reuter currents
    Ina = -0.404921;    // Fast inward sodium current
    Ik  =  0.437334;    // Transient outward potassium current
    Ix  = -0.00028743;  // Time-activated outward potassium current
    Is  = -0.0404321;   // Slow inward calcium current
    Ibr =  0.00830662;  // Beeler-Reuter current

    // Initialize intracellular calcium concentration (convert to mM)
    setCalciumConcentration(1000 * c);
}


// Destructor
MembraneBeelerFast::~MembraneBeelerFast() 
{
    // Nothing
}


// Override method to update membrane state and ion currents
// Updated membrane current will be returned
// Input : membrane potential in mV
// Input : stimulus current in pA/pF or microA/cm2
// Input : simulation time step in microseconds
// Output: membrane current in pA/pF or microA/cm2
double MembraneBeelerFast::updateIonCurrents 
                           (double Vmem, double Istim, Time timestep)
{
    // Declaration Beeler-Reuter help variables
    double am, bm, mInf, tauM, deltaM;
    double ah, bh, deltaH;
    double aj, bj, deltaJ;
    double ax, bx, deltaX;
    double ad, bd, deltaD;
    double af, bf, deltaF;
    double deltaC, Es;
    double deltaT;

    // Time step for Ina state variables m, h and j
    double deltaT_Ina; 

    // Update time step in milliseconds
    deltaT = 0.001 * timestep;

    // Update fast inward sodium current only when accuracy is medium or high
    if (getAccuracy() >= MEDIUMACCURACY)
    {
        // Accurate simulation: update fast inward sodium current Ina

        // To prevent m, h and j from oscilating
        // maximum time step for m, h and j is 25 microseconds
        if (deltaT > 0.025) 
        {
            deltaT_Ina = 0.025;
        }
        else
        {
            deltaT_Ina = deltaT;
        }

        // Update Beeler-Reuter state variable m
        am      = (Vmem+47) / (1-exp(-0.1*(Vmem+47)));
        bm      = 40 * exp(-0.056 * (Vmem+72));
        mInf    = am / (am+bm);
        tauM    = 1 / (am+bm);
        deltaM  = ((mInf/tauM) - m/tauM) * deltaT_Ina;
        m      += deltaM;

        // Update Beeler-Reuter state variable h
        ah      = 0.126 * exp(-0.25 * (Vmem+77));
        bh      = 1.7 / (1 + exp(-0.082 * (Vmem+22.5)));
        deltaH  = (ah - h*(ah+bh)) * deltaT_Ina;
        h      += deltaH;

        // Update Beeler-Reuter state variable j
        aj      = 0.055 * exp(-0.25 * (Vmem+78)) / (1 + exp(-0.2 * (Vmem+78)));
        bj      = 0.3 / (1 + exp(-0.1 * (Vmem+32)));
        deltaJ  = (aj - j*(aj+bj)) * deltaT_Ina;
        j      += deltaJ;

        // Compute fast inward sodium current Ina
        Ina = (gNa * (m*m*m) * h * j + gNaC) * (Vmem - ENa);
    }
    else
    {
        // Non-accurate simulation: 
        // Choose steady state value for fast inward sodium current Ina
        Ina = Ina_steady_state;
    }

    // Compute transient outward potassium current Ik
    Ik = ( 4 * 0.35 * (exp(0.04 * (Vmem+85)) - 1) / 
             (exp(0.08 * (Vmem+53)) + exp(0.04 * (Vmem+53)))
         ) + 
         0.2 * 0.35 * (Vmem+23) / (1 - exp(-0.04 * (Vmem+23)));
   
    // Update Beeler-Reuter state variable x
    ax      = (0.0005 * exp(0.083 * (Vmem+50))) / (1 + exp(0.057 * (Vmem+50)));
    bx      = (0.0013 * exp(-0.06 * (Vmem+20))) / (1 + exp(0.04  * (Vmem+20)));
    deltaX  = (ax - x * (ax+bx)) * deltaT;
    x      += deltaX;

    // Compute time-activated outward potassium current Ix
    Ix = 0.8 * x * (exp(0.04 * (Vmem+77)) - 1) / exp(0.04 * (Vmem+35));
   
    // Update Beeler-Reuter state variables d, f and c
    ad      = (0.095  * exp(-0.01  * (Vmem-5)))  / (1+exp(-0.072 * (Vmem-5)));
    bd      = (0.07   * exp(-0.017 * (Vmem+44))) / (1+exp(0.05   * (Vmem+44)));
    af      = (0.012  * exp(-0.008 * (Vmem+28))) / (1+exp(0.15   * (Vmem+28)));
    bf      = (0.0065 * exp(-0.02  * (Vmem+30))) / (1+exp(-0.2   * (Vmem+30)));
    deltaD  = (ad - d*(ad+bd)) * deltaT;
    d      += deltaD;
    deltaF  = (af - f*(af+bf)) * deltaT;
    f      += deltaF;
    deltaC  = ((-1e-7) * Is + 0.07 * (1e-7 - c)) * deltaT;
    c      += deltaC;

    // Set calcium concentration (convert to mM)
    setCalciumConcentration(1000 * c);

    // Compute Es
    Es = -82.3 - 13.0287 * log(c);

    // Compute slow inward calcium current Is
    Is = gS * d * f * (Vmem-Es);

    // Compute Beeler-Reuter current Ibr
    Ibr = Ina + Ik + Ix + Is;

    // Return Beeler-Reuter membrane current (in pA/pF or microA/cm2)
	// Add stimulus current
    return (Ibr + Istim);
}


// Override method to copy state from other membrane
void MembraneBeelerFast::copyState (Membrane *membrane)
{
    // Check membrane type
    if (membrane->getMembraneType() == getMembraneType())
    {
        // Copy specific membrane state
        copyState((MembraneBeelerFast*) membrane);
    }
    else
    {
        // Copy generic membrane state
        Membrane::copyState (membrane);
    }
}


// Method to copy state from other Beeler-Reuter fast membrane
void MembraneBeelerFast::copyState (MembraneBeelerFast *membrane)
{
    // Copy generic state from other membrane
    Membrane::copyState (membrane);

    // Copy Beeler-Reuter currents from other membrane
    Ina = membrane->Ina;   // Fast inward sodium current
    Ik  = membrane->Ik;    // Transient outward potassium current
    Ix  = membrane->Ix;    // Time-activated outward potassium current
    Is  = membrane->Is;    // Slow inward calcium current
    Ibr = membrane->Ibr;   // Beeler-Reuter current

    // Copy Beeler-Reuter state variables m, h, j, x, d, f and c
    m = membrane->m;
    h = membrane->h;
    j = membrane->j;
    x = membrane->x;
    d = membrane->d;
    f = membrane->f;
    c = membrane->c;
}


// Override method to print state
void MembraneBeelerFast::print()
{
    // Print Beeler-Reuter state variables
    cout << "m = " << m << " h = " << h << " j = " << j;
    cout << " x = " << x << " d = " << d << " f = " << f;
    cout << " c = " << c << "\n";
 
    // Print Beeler-Reuter ion currents
    cout << "Ina = " << Ina << " Ik = " << Ik;
    cout << " Ix = " << Ix << " Is = " << Is;
    cout << " Ibr = " << Ibr << "\n";
}


// Override method to write membrane information to file
void MembraneBeelerFast::writeInfo (ostream *file)
{
    // Write membrane information to file
    *file << "% Beeler-Reuter (fast) membrane behaviour\n";
    *file << "% Membrane state information:\n";
    *file << "%     1. Fast inward sodium current (Ina)\n";
    *file << "%     2. Transient outward potassium current (Ik)\n";
    *file << "%     3. Time-activated outward potassium current (Ix)\n";
    *file << "%     4. Slow inward calcium current (Is)\n";
    *file << "%     5. Beeler-Reuter current (Ibr)\n";
    *file << "%     6. Beeler-Reuter state variable m\n";
    *file << "%     7. Beeler-Reuter state variable h\n";
    *file << "%     8. Beeler-Reuter state variable j\n";
}

 
// Override method to write membrane state to file
void MembraneBeelerFast::writeState (ostream *file)
{
    // Write Beeler-Reuter currents to file
    *file << Ina << "\t" << Ik << "\t" << Ix << "\t";
    *file << Is  << "\t" << Ibr << "\t" << m << "\t";
    *file << h << "\t" << j << "\t";
}


// Override method to write entire membrane state to log file
void MembraneBeelerFast::writeLogFile (ostream *file)
{
    // Write membrane state to file
    Membrane::writeLogFile(file);
 
    // Write Beeler-Reuter currents to file
    *file << Ina << "\t" << Ik << "\t" << Ix << "\t";
    *file << Is  << "\t" << Ibr << "\t";
 
    // Write Beeler-Reuter state variables to file
    *file << m << "\t" << h << "\t" << j << "\t";
    *file << x << "\t" << d << "\t" << f << "\t";
    *file << c << "\t";
}


// Override method to read entire membrane state from log file
void MembraneBeelerFast::readLogFile (Scanner *scanner)
{
    // Read membrane state from file
    Membrane::readLogFile (scanner);
 
    // Read Beeler-Reuter currents from file
    Ina = scanner->expectDouble();
    Ik  = scanner->expectDouble();
    Ix  = scanner->expectDouble();
    Is  = scanner->expectDouble();
    Ibr = scanner->expectDouble();
 
    // Read Beeler-Reuter state variables from file
    m = scanner->expectDouble();
    h = scanner->expectDouble();
    j = scanner->expectDouble();
    x = scanner->expectDouble();
    d = scanner->expectDouble();
    f = scanner->expectDouble();
    c = scanner->expectDouble();
}
