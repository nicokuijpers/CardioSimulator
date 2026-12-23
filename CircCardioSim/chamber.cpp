#include <iostream>
#include <string>
#include <cmath>
#include <list>
#include "defs.h"
#include "circsettings.h"
#include "error.h"
#include "tokens.h"
#include "scanner.h"
#include "patch.h"
#include "circelement.h"
#include "compliance.h"
#include "chamber.h"
#include "fiber.h"

/*---------------------------------------------------------------+
| Class: Chamber                                                 |
| Representation of muscular chamber.                            |
| Inherits from Compliance.                                      |
|                                                                |
| Nico Kuijpers and Theo Arts                                    |
| September 7, 2008                                              |
| Maastricht University                                          |
|                                                                |
| Evelien Hermeling	                                             |
| Include reference to fiber (CardioSimulator)                   |
| October 12, 2009			                                     |
| Maastricht University                                          |
|                                                                |
| Method updateWork()                                            |
| Nico Kuijpers, November 24, 2010                               |
+---------------------------------------------------------------*/

// Definition of static variables for adaptation of sheets at junction
double Chamber::kL1         = 0.0; // Tension direction vector left ventricle
double Chamber::kL2         = 0.0; // Tension direction vector left ventricle
double Chamber::kS1         = 0.0; // Tension direction vector septum
double Chamber::kS2         = 0.0; // Tension direction vector septum
double Chamber::kR1         = 0.0; // Tension direction vector right ventricle
double Chamber::kR2         = 0.0; // Tension direction vector right ventricle
double Chamber::TensionSum  = 0.0; // Sum of tensions at junction


// Constructor
Chamber::Chamber(string name, list<Fiber*> *fiberlist)
    : Compliance(name)
{
    // Default initialization

	// Set name of circulation element
	setElementName(name);

	// Initialize specification parameters
	AmRef     = 0.0;   // Reference area of wall laid as sheet
	AmDead    = 0.0;   // Non-contractile area (Valve openings)
	VWall     = 0.0;   // Wall volume
	nrPatches = 0;     // Number of patches

    // Initialize simulation state variables
	Vm        = 0.0;   // Volume enclosed by midwall
	Xm        = 0.0;   // Central bulge distance of midwall surface
	Ym        = 0.0;   // Radius of midwall at the junctional edge
	Am        = 0.0;   // Area of wall laid as sheet
	Cm        = 0.0;   // Curvature = 1/radius of midwall
	T         = 0.0;   // Wall tension [N/m]
	pTrans    = 0.0;   // Transmural pressure
	DTDAm     = 0.0;   // dTension/dArea compliance (wall stiffness)
	Y         = 0.0;   // State variable Y for TriSeg computation
	YDot      = 0.0;   // d/dt Y for TriSeg computation
	LRef      = 0.0;   // Mean value of Y during former beat

	// Initialize variables for TriSeg computation
	nrUpdates = 0;     // Number of state updates during current beat
	YSum      = 0.0;   // Sum over Y during current beat

	// Initialize variables for adaptation
	EAmRef    = 0.0;   // Enlarge septum to anatomical size

	// Create list of pointers to patches
	patches = new list<Patch*>();

	// Set pointer to list of fibers
	fibers = fiberlist;
}


// Destructor
Chamber::~Chamber()
{
    // Destroy all patches
    if (patches != NULL)
    {
        // Destroy all patches in list
        list<Patch*>::iterator pt = patches->begin();
        while (pt != patches->end())
        {
            delete *pt;
            pt++;
        }

        // Destroy list of pointers to patches
        delete patches;
        patches = NULL;
    }
}


// Method to initialize cavity pressure and cross-section
void Chamber::initCavityMechanics (double tCycleAct)
{
	// Initialize variables for TriSeg computation
	if (nrUpdates > 0)
	{
		// Mean over Y during former beat
		LRef = YSum/nrUpdates;
	}
	else
	{
		// Default value
		LRef = LREFDEFAULT;
	}
	nrUpdates = 0;     // Number of state updates during current beat
	YSum      = 0.0;   // Sum over Y during current beat

	// Initialize sheet mechanics of all patches
	list<Patch*>::iterator pt = patches->begin();
	while (pt != patches->end())
	{
		// Initialize sheet mechanics of patch
		// Set actual cycle time
		(*pt)->initSheetMechanics(tCycleAct);

		// Next patch in list
		pt++;
	}
}


// Private method to update sheet mechanics
void Chamber::updateSheetMechanics (double deltaT)
{
	// Declarations
	Patch  *sheet;     // Pointer to sheet (single patch)

	// Distinguish between single patch and multiple patches
	if (nrPatches == 1)
	{
		// Sheet is composed of one single patch
		list<Patch*>::iterator pt = patches->begin();
		sheet = *pt;

		// Update sheet mechanics
		// Area and curvature of sheet are equal to
		// area (Am) and curvature (Cm) of cavity
		sheet->updateSheetMechanics(Am,Cm,deltaT);

		// Obtain wall tension from sheet
		T = sheet->getWallTension();

		// Obtain transmural pressure from sheet
		pTrans = sheet->getTransmuralPressure();

		// Obtain wall stiffness from sheet
		DTDAm = sheet->getWallStiffness();
	}
	else
	{
		// Sheet is composed of multiple patches
		// Update sheet mechanics of all patches
		// DEBUG TO DO: Sheet = MultiPatch(Sheet) (multiple patches)
		cerr << "ERROR: Multiple patches not supported!\n";
		throw Error(ERR_FUNCERROR);

		// Update sheet mechanics of all patches
		list<Patch*>::iterator pt = patches->begin();
		while (pt != patches->end())
		{
			// Update sheet mechanics of patch
			(*pt)->updateSheetMechanics(Am,Cm,deltaT);

			// Next patch in list
			pt++;
		}
	}
}


// Method to update cavity pressure and cross-section
void Chamber::updateCavityMechanics (double deltaT)
{
	// Declarations
	double  AmTot;     // Mid-wall surface area
	double  Len;       // Estimate of long-axis length

	// Update cavity volume
	V += deltaT * VDot;

	// Check cavity volume (should not be negative)
	V = max(V,0.0);

	// Update volume enclosed by midwall
	// VWall is wall volume
	Vm = V + 0.5 * VWall;

	// Update curvature = 1/radius of midwall
	Cm = pow((4*PI)/(3*Vm),(1.0/3.0));

	// Compute mid-wall surface area
	AmTot = (4*PI)/(Cm*Cm);

	// Update area of wall laid as sheet
	// AmDead is non-contractile area (valve openings)
	Am = AmTot - AmDead;

	// Update sheet mechanics
	updateSheetMechanics(deltaT);

	// Estimate long-axis length of cavity
	Len = 2.0 * pow(Vm,(1.0/3.0));

	// Crude estimation of cavity cross-section
	A = (V + 0.1*VWall)/Len;

	// Initialize pressure at central cavity
	p = pTrans;

	// Initialize pressure at inlet and outlet
	pIn = p;

	// Initialize d/dt Cavity volume
	VDot = 0.0;

	// Initialize flow used for diameter adaptation
	qRemod = 0.0;
}


// Method to update cavity hemodynamics for TriSeg computation
void Chamber::updateCavityHemodynamics()
{
	// Declarations
	double  Len;  // Estimate of long-axis length
	
	// Estimate long-axis length of cavity
	Len = 2.0 * pow((V + VWall),(1.0/3.0));

	// Crude estimation of cavity cross-section
	A = (V + 0.1*VWall)/Len;

	// Impedance of compliance
	Z = 0.0;

	// Initialize pressure at inlet and outlet
	pIn = p;

	// Initialize d/dt Cavity volume
	VDot = 0.0;

	// Initialize flow used for diameter adaptation
	qRemod = 0.0;
}


// Method to update work for all nodes in fiber
void Chamber::updateWork()
{
	// Update work for all patches
	list<Patch*>::iterator pt = patches->begin();
	while (pt != patches->end())
	{
		// Update work
		(*pt)->updateWork();

		// Next patch in list
		pt++;
	}
}



// Implement method to initialize adaptation variables
void Chamber::initAdaptation()
{
	// Initialize adaptation variables for all patches
	list<Patch*>::iterator pt = patches->begin();
	while (pt != patches->end())
	{
		// Initialize adaptation variables
		(*pt)->initAdaptation();

		// Next patch in list
		pt++;
	}
}


// Implement method to update adaptation variables
void Chamber::updateAdaptation()
{
	// Update adaptation variables for all patches
	list<Patch*>::iterator pt = patches->begin();
	while (pt != patches->end())
	{
		// Update adaptation variables
		(*pt)->updateAdaptation();

		// Next patch in list
		pt++;
	}
}


// Method to perform adaptation
void Chamber::adapt (bool adaptWV, bool adaptSL, bool adaptWA, 
					 int nrAdaptUpdates)
{
	// Consistency check: check validity of adaptation variables
	if (nrAdaptUpdates == 0)
	{
		// Error: adaptation variables not valid
		cerr << "ERROR: Adaptation variables not valid ";
		cerr << "in method call Chamber::adapt()\n";
		throw Error(ERR_INVALIDCALL);
	}

	// Perform adaptation for all patches and
	// compute new reference area and wall volume
	AmRef = 0.0;
	VWall = 0.0;
	list<Patch*>::iterator pt = patches->begin();
	while (pt != patches->end())
	{
		// Perform adaptation for patch
		(*pt)->adapt(adaptWV,adaptSL,adaptWA,EAmRef,nrAdaptUpdates);

		// Update reference area for patch
 		AmRef += (*pt)->getRefArea();

		// Update wall volume for patch
		VWall += (*pt)->getWallVolume();

		// Next patch in list
		pt++;
	}

	// Compute non-contractile area (Valve openings)
	// DEBUG QUESTION: HOW TO UPDATE AmDead ???
}


// Private method to compute Am, Cm and Xm from Vm and Ym
void Chamber::computeAmCmXm()
{
	// Declarations
	double SignVm;     // Sign of Vm
	double Qaux, Vaux; // Aux variables
	double x2;         // Xm^2
	double y2;         // Ym^2
	double x2py2;      // Xm^2 + Ym^2

	/*-----------------------------------------------+
	|  Solving 3rd order polynomial                  |
	|  Mathematica: Solve[x^3 + 3y^2x  - 2V == 0, x] |
	|  Q = (V + Sqrt(V^2 + y^6))^(1/3)               |
	|  x = Q - y^2/Q                                 |
	+-----------------------------------------------*/

	// Compute Xm from Vm
	SignVm = sign(Vm);
	Vaux   = (3.0/PI) * absval(Vm);
	Qaux   = pow(Vaux + sqrt(Vaux*Vaux + pow(Ym,6.0)),(1.0/3.0));
	Xm     = SignVm * (Qaux - Ym*Ym/Qaux);

    // Compute midwall area Am and curvature Cm=1/rm
	x2     = Xm*Xm; 
	y2     = Ym*Ym;
	x2py2  = x2 + y2;
	Am     = PI * x2py2 - AmDead;
	Cm     = 2 * Xm/x2py2;
}


// Static private method to estimate Tx and Ty using linear approximation
void Chamber::estimateTxTy (double Vm, double Ym, double AmOld, double AmDead,
							double TOld, double DTDAm, double *Tx, double *Ty)
{
	/*---------------------------------------------------+
	| INPUT:                                             |
	| Vm      Volume enclosed by midwall                 |
	| Ym      Radius of midwall at the junctional edge   |
	| AmOld   "Old" area of wall laid as sheet           |
	| AmDead  Non-contractile area (Valve openings)      |
	| TOld    "Old" wall tension                         |
	| DTDAm   dTension/dArea compliance (wall stiffness) |
    |                                                    |
	| OUTPUT:                                            |
	| Tx      x-component of wall tension T              |
	| Ty      y-component of wall tension T              |
	+---------------------------------------------------*/

	// Declarations
	double SignVm;      // Sign of Vm
	double V;           // Volume of cavity
	double Xm;          // Central bulge distance of midwall surface
	double Am;          // "New" area of wall laid as sheet
	double Cm;          // Curvature = 1/radius of midwall
	double T;           // "New" wall tension
	double Qaux;        // Aux variable
	double x2;          // Xm^2
	double y2;          // Ym^2
	double x2py2;       // Xm^2 + Ym^2
	double SinA;        // (2*Xm*Ym) / (Xm^2 + Ym^2)
	double CosA;        // (-Xm^2 + Ym^2) / (Xm^2 + Ym^2)

	/*-----------------------------------------------+
	|  Solving 3rd order polynomial                  |
	|  Mathematica: Solve[x^3 + 3y^2x  - 2V == 0, x] |
	|  Q = (V + Sqrt(V^2 + y^6))^(1/3)               |
	|  x = Q - y^2/Q                                 |
	+-----------------------------------------------*/

	// Compute Xm from Vm and Ym
	SignVm = sign(Vm);  
	V      = (3.0/PI) * absval(Vm);
	Qaux   = pow(V + sqrt(V*V + pow(Ym,6.0)),(1.0/3.0));
	Xm     = SignVm * (Qaux - Ym*Ym/Qaux);

    // Compute midwall area Am and curvature Cm=1/rm
	x2    = Xm*Xm; 
	y2    = Ym*Ym;
	x2py2 = x2 + y2;
	Am    = PI * x2py2 - AmDead;
	Cm    = 2 * Xm/x2py2;

	// Estimate tension T using linear approximation
	T = TOld + (Am - AmOld) * DTDAm;

	// Compute Tx and Ty from tension T
	SinA  = Ym * Cm;
	CosA  = (y2 - x2)/x2py2;
	*Tx   = T * SinA;
	*Ty   = T * CosA;
}


// Static method to update cavity pressures and cross-sections for ventricles
void Chamber::updateVentricleMechanics (Chamber *LV, Chamber *SV,
			                            Chamber *RV, double deltaT)
{
	// Declarations
	double Tau;       // Tau for TriSeg computation
	double Y;         // Septum Y
	double V;         // Septum volume
	double LRef;      // Mean value of Y during former heart beat
	double DV;        // Differential for V
	double DY;        // Differential for Y
	double FacV;      // Factor for DV
	double FacY;      // Factor for DY
	double SV_Vm_old; // Store Vm of SV
	double SV_Ym_old; // Store Ym of SV
	int    nr_iter;   // Number of iterations

	// Declaration of x- and y-components of tension T
	double LVTx0,  LVTx1,  LVTx2,  LVTy0,  LVTy1,  LVTy2;
	double SVTx0,  SVTx1,  SVTx2,  SVTy0,  SVTy1,  SVTy2;
	double RVTx0,  RVTx1,  RVTx2,  RVTy0,  RVTy1,  RVTy2;
	double SumTx0, SumTx1, SumTx2, SumTy0, SumTy1, SumTy2;

	// Declaration of Jacobian matrix
	double D11, D12, D21, D22, Det;

	// Consistency check: check whether three segments exist
	if (LV == NULL || SV == NULL || RV == NULL)
	{
		// Error: wall segments not initialized
		cerr << "ERROR: Wall segments not initialized ";
		cerr << "in method call Chamber::updateVentricleMechanics()\n";
		throw Error(ERR_NOTINITIALIZED);
	}

	// Define Tau for TriSeg computation
	Tau = SEPTUMVENTRICLETAU;

	// Update cavity volumes
	LV->V += deltaT * LV->VDot;
	SV->V += deltaT * SV->VDot;
	RV->V += deltaT * RV->VDot;

	// Check cavity volumes (should not be negative)
	LV->V = max(LV->V,0.0);
	SV->V = max(SV->V,0.0);
	RV->V = max(RV->V,0.0);

	// Mean value of Y during former beat
	LRef = SV->LRef;
	
	// Update state variable Y for septum
	SV->Y += deltaT * SV->YDot;

	// Update sum over Y for septum
	SV->YSum += SV->Y;

	// Update number of state updates for septum
	SV->nrUpdates++;

	// Define radius of midwall at the junctional edge
	Y      = SV->Y;
	LV->Ym = Y;
	SV->Ym = Y;
	RV->Ym = Y;

	// Compute volume enclosed by midwall
	V      = SV->V;
	SV->Vm = V;
	LV->Vm = SV->Vm - LV->V - 0.5*(LV->VWall + SV->VWall);
	RV->Vm = SV->Vm + RV->V + 0.5*(SV->VWall + RV->VWall);
	
	// Compute Am, Cm and Xm from Vm and Ym
	LV->computeAmCmXm();
	SV->computeAmCmXm();
	RV->computeAmCmXm();

	// Update sheet mechanics (deltaT)
	LV->updateSheetMechanics(deltaT);
	SV->updateSheetMechanics(deltaT);
	RV->updateSheetMechanics(deltaT);

	// Compute differentials for V and Y
	DV = 0.04 * pow(LRef,3.0);
	DY = 0.02 * LRef;

	// Store Vm and Ym of SV
	SV_Vm_old = SV->Vm;
	SV_Ym_old = SV->Ym;

	// Start iterating until sum of Tx and sum of Ty <= 1.0
	// Maximum number of iterations is 10
	nr_iter = 0;
	do {
		// Estimate x- and y-components Tx and Ty of tension T 
		// for (Vm,Ym) (Vm+DV,Ym) and (Vm,Ym+DY)
		// for LV, SV, and RV wall segment using linear approximation
		estimateTxTy(LV->Vm,   LV->Ym,   LV->Am,LV->AmDead,LV->T,LV->DTDAm,&LVTx0,&LVTy0);
		estimateTxTy(SV->Vm,   SV->Ym,   SV->Am,SV->AmDead,SV->T,SV->DTDAm,&SVTx0,&SVTy0);
		estimateTxTy(RV->Vm,   RV->Ym,   RV->Am,RV->AmDead,RV->T,RV->DTDAm,&RVTx0,&RVTy0);
		estimateTxTy(LV->Vm+DV,LV->Ym,   LV->Am,LV->AmDead,LV->T,LV->DTDAm,&LVTx1,&LVTy1);
		estimateTxTy(SV->Vm+DV,SV->Ym,   SV->Am,SV->AmDead,SV->T,SV->DTDAm,&SVTx1,&SVTy1);
		estimateTxTy(RV->Vm+DV,RV->Ym,   RV->Am,RV->AmDead,RV->T,RV->DTDAm,&RVTx1,&RVTy1);
		estimateTxTy(LV->Vm,   LV->Ym+DY,LV->Am,LV->AmDead,LV->T,LV->DTDAm,&LVTx2,&LVTy2);
		estimateTxTy(SV->Vm,   SV->Ym+DY,SV->Am,SV->AmDead,SV->T,SV->DTDAm,&SVTx2,&SVTy2);
		estimateTxTy(RV->Vm,   RV->Ym+DY,RV->Am,RV->AmDead,RV->T,RV->DTDAm,&RVTx2,&RVTy2);

		// Compute sum of Tx and Ty over LV, SV, and RV wall segment
		// for (Vm,Ym) (Vm+DV,Ym) and (Vm,Ym+DY)
		SumTx0 = LVTx0 + SVTx0 + RVTx0;
		SumTy0 = LVTy0 + SVTy0 + RVTy0;
		SumTx1 = LVTx1 + SVTx1 + RVTx1;
		SumTy1 = LVTy1 + SVTy1 + RVTy1;
		SumTx2 = LVTx2 + SVTx2 + RVTx2;
		SumTy2 = LVTy2 + SVTy2 + RVTy2;

		// Construct Jacobian matrix
		D11 = SumTx1 - SumTx0; D21 = SumTy1 - SumTy0;
		D12 = SumTx2 - SumTx0; D22 = SumTy2 - SumTy0;

		// Compute determinant of Jacobian matrix
		Det = max(D11*D22 - D12*D21,0.1*(absval(D11*D22) + absval(D12*D21)));

		// Estimate FacV and FacY to obtain zero sum of Tx and Ty
		FacV = (-D22*SumTx0 + D12*SumTy0)/Det;
		FacY = (+D21*SumTx0 - D11*SumTy0)/Det;

		// Update Vm for all wall segments
		LV->Vm += FacV * DV;
		SV->Vm += FacV * DV;
		RV->Vm += FacV * DV;

		// Update Ym for all wall segments
		LV->Ym += FacY * DY;
		SV->Ym += FacY * DY;
		RV->Ym += FacY * DY;

		// Compute Am, Cm and Xm from Vm and Ym
		LV->computeAmCmXm();
		SV->computeAmCmXm();
		RV->computeAmCmXm();

		// Update sheet mechanics with deltaT = 0.0
		LV->updateSheetMechanics(0.0);
		SV->updateSheetMechanics(0.0);
		RV->updateSheetMechanics(0.0);

		// Count number of iterations
		nr_iter++;
	}
	// while ((absval(SumTx0) >= 1.0 || absval(SumTy0) >= 1.0) && nr_iter < 10);
	while ((absval(SumTx0) >= 0.1 || absval(SumTy0) >= 0.1) && nr_iter < 20);

	// Obtain cavity pressure from transmural pressure
	LV->p = -(LV->pTrans);
	RV->p = +(RV->pTrans);

	// Set VDot and YDot for septum
	SV->VDot = (SV->Vm - SV_Vm_old) / Tau;
	SV->YDot = (SV->Ym - SV_Ym_old) / Tau;

	// Compute hemodynamics of the cavities
	LV->updateCavityHemodynamics();
	RV->updateCavityHemodynamics();
}


// Static method to initialize adaptation variables for sheets at junctions
void Chamber::initAdaptJunction (Chamber *LV, Chamber *SV, Chamber *RV)
{
	// Consistency check: check whether three segments exist
	if (LV == NULL || SV == NULL || RV == NULL)
	{
		// Error: wall segments not initialized
		cerr << "ERROR: Wall segments not initialized ";
		cerr << "in method call Chamber::updateAdaptJunction()\n";
		throw Error(ERR_NOTINITIALIZED);
	}

	// Initizalize tension direction vector of left ventricle
	kL1 = 0.0;
	kL2 = 0.0;

	// Initialize tension direction vector of septum
	kS1 = 0.0;
	kS2 = 0.0;

	// Initialize tension direction vector of right ventricle
	kR1 = 0.0;
	kR2 = 0.0;

	// Initialize sum of tensions at junction
	TensionSum = 0.0;
}


// Static method to update adaptation variables for sheets at junctions
void Chamber::updateAdaptJunction (Chamber *LV, Chamber *SV, Chamber *RV)
{
	// Declarations
	double x, y ,c, T3;

	// Consistency check: check whether three segments exist
	if (LV == NULL || SV == NULL || RV == NULL)
	{
		// Error: wall segments not initialized
		cerr << "ERROR: Wall segments not initialized ";
		cerr << "in method call Chamber::updateAdaptJunction()\n";
		throw Error(ERR_NOTINITIALIZED);
	}

	// Compute T3
	T3 = pow((LV->T)*(SV->T)*(RV->T),(1.0/3.0));

	// Compute tension direction vector of left ventricle
	x = LV->Xm;
	y = LV->Ym;
	c = LV->Cm;
	kL1 += T3 * y*c;
	kL2 += T3 * -(y*y - x*x)/(y*y + x*x);

	// Compute tension direction vector of septum
	x = SV->Xm;
	y = SV->Ym;
	c = SV->Cm;
	kS1 += T3 * y*c;
	kS2 += T3 * -(y*y - x*x)/(y*y + x*x);

	// Compute tension direction vector of right ventricle
	x = RV->Xm;
	y = RV->Ym;
	c = RV->Cm;
	kR1 += T3 * y*c;
	kR2 += T3 * -(y*y - x*x)/(y*y + x*x);

    // Update sum of tensions at junction
	TensionSum += T3;
}


// Static method to adapt sheets at junctions
void Chamber::adaptJunction (Chamber *LV, Chamber *SV, Chamber *RV, 
							 int nrAdaptUpdates)
{
	// Declarations
	double TensionMean;
	double MeankL1, MeankL2;
	double MeankS1, MeankS2;
	double MeankR1, MeankR2;
	double mL1, mL2;
	double mS1, mS2;
	double mR1, mR2;
	double cL, cS, cR;
	double kTot1, kTot2;
	double dL, dS, dR;
	double hL, hS, hR, h0;

	// Consistency check: check whether three segments exist
	if (LV == NULL || SV == NULL || RV == NULL)
	{
		// Error: wall segments not initialized
		cerr << "ERROR: Wall segments not initialized ";
		cerr << "in method call Chamber::adaptJunction()\n";
		throw Error(ERR_NOTINITIALIZED);
	}

	// Consistency check: check validity of adaptation variables
	if (nrAdaptUpdates == 0)
	{
		// Error: adaptation variables not valid
		cerr << "ERROR: Adaptation variables not valid ";
		cerr << "in method call Chamber::adaptJunction()\n";
		throw Error(ERR_INVALIDCALL);
	}

	// Compute mean of tensions at junction
	TensionMean = TensionSum / nrAdaptUpdates;

    // Compute mean tension vecors kL, kS, kR
	MeankL1 = kL1 / nrAdaptUpdates;
	MeankL2 = kL2 / nrAdaptUpdates;
	MeankS1 = kS1 / nrAdaptUpdates;
	MeankS2 = kS2 / nrAdaptUpdates;
	MeankR1 = kR1 / nrAdaptUpdates;
	MeankR2 = kR2 / nrAdaptUpdates;

	// Normalize mean vectors kL, kS, kR
	mL1 = MeankL1 / TensionMean;
	mL2 = MeankL2 / TensionMean;
	mS1 = MeankS1 / TensionMean;
	mS2 = MeankS2 / TensionMean;
	mR1 = MeankR1 / TensionMean;
	mR2 = MeankR2 / TensionMean;

	// Compute outer products of unit vectors (cosine)
	cL    = mS1*mR1 + mS2*mR2; 
    cS    = mR1*mL1 + mR2*mL2; 
    cR    = mL1*mS1 + mL2*mS2;
	kTot1 = mL1*cL + mS1*cS + mR1*cR;
	kTot2 = mL2*cL + mS2*cS + mR2*cR;

	// Movement of junction along wall surfaces
	dL = kTot1*mL1 + kTot2*mL2;
	dS = kTot1*mS1 + kTot2*mS2;
	dR = kTot1*mR1 + kTot2*mR2;

	// AmRef extension ~ 1/AmRef
	hL = 1.0 / LV->AmRef;
	hS = 1.0 / SV->AmRef;
	hR = 1.0 / RV->AmRef;
	h0 = hL + hS + hR;

	// Enlarge septum to anatomical size
	LV->EAmRef = dL * (hL/h0);
	SV->EAmRef = dS * (hS/h0);
	RV->EAmRef = dR * (hR/h0);
}


// Implement method to print state
void Chamber::print()
{
	// Print state of compliance
	Compliance::print();

	// Print specification parameters
	cout << "AmRef     = " << AmRef  << "\n";
	cout << "AmDead    = " << AmDead << "\n";
	cout << "VWall     = " << VWall  << "\n";
	cout << "nrPatches = " << nrPatches << "\n";

    // Print simulation state variables
	cout << "Vm        = " << Vm     << "\n";
	cout << "Xm        = " << Xm     << "\n";
	cout << "Ym        = " << Ym     << "\n";
	cout << "Am        = " << Am     << "\n";
	cout << "Cm        = " << Cm     << "\n";
	cout << "T         = " << T      << "\n";
	cout << "pTrans    = " << pTrans << "\n";
	cout << "DTDAm     = " << DTDAm  << "\n";
	cout << "Y         = " << Y      << "\n";
	cout << "YDot      = " << YDot   << "\n";
	cout << "LRef      = " << LRef   << "\n";

	// Print state of all patches
	list<Patch*>::iterator pt = patches->begin();
	while (pt != patches->end())
	{
		// Print state of patch
		(*pt)->print();

		// Next patch in list
		pt++;
	}
}


// Implement method to write specificatioin to file
void Chamber::writeSpecification (ostream *file)
{
	// Write specification of compliance
	Compliance::writeSpecification(file);

	// Write specification parameters to file
	*file << "AmRef     : " << AmRef;
	*file << "\t% Reference area of wall laid as sheet [m2]\n";
	*file << "AmDead    : " << AmDead;
	*file << "\t% Non-contractile area (Valve openings) [m2]\n";
	*file << "VWall     : " << VWall;
	*file << "\t% Wall volume [m3]\n";
	*file << "nrPatches : " << nrPatches;
	*file << "\t\t% Number of patches [-]\n";

	// Write specification of all patches
	list<Patch*>::iterator pt = patches->begin();
	while (pt != patches->end())
	{
		// Write specification of patch
		*file << (*pt)->getElementName() << " :\n";
		(*pt)->writeSpecification(file);

		// Next patch in list
		pt++;
	}
}


// Implement method to read specification from file
void Chamber::readSpecification (Scanner *scanner)
{
	// Declarations
	string  dummy;  // Dummy string
	string  name;   // Name of patch
	Patch  *patch;  // Pointer to patch
	Fiber *patch_fiber; // Pointer to fiber
	list<Fiber*>::iterator f;

	// Read specification of compliance
	Compliance::readSpecification(scanner);

	// Read specification parameter AmRef
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	AmRef = scanner->expectDouble();

	// Read specification parameter AmDead
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	AmDead = scanner->expectDouble();

	// Read specification parameter VWall
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	VWall = scanner->expectDouble();

	// Read specification parameter nrPatches
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	nrPatches = scanner->expectInt();

	// Assign fibers to patches
	if (fibers != NULL)
	{
		// Consistency check: number of patches must be 
		// equal to number of fibers
		if ((int) fibers->size() != nrPatches)
		{
			// Error: number of patches does not match number of fibers
			cerr << "ERROR: Number of patches does not match number of fibers\n";
			cerr << "       Number of patches = " << nrPatches;
			cerr << " and number of fibers = " << (int) fibers->size() << "\n";
			scanner->closeFile();
			throw Error(ERR_OUT_OF_RANGE);	
		}
		else
		{
			f = fibers->begin();
			// Create patches and read specification
			while ( f != fibers->end() )
			{
				// Pointer to fiber
				patch_fiber = *f;

				// Construct name of patch
				name = getElementName();
				name.append("_patch");

				// Create new patch
				patch = new Patch(name,patch_fiber);
				
				// Add patch to list of patches
				patches->insert(patches->end(),patch);

				// Read specification of patch
				patch->readSpecification(scanner);
				
				// next fiber				
				++f;
			}
		}
	}
	else
	{
		// Create patches and read specification
		for (int i = 0; i < nrPatches; i++)
		{
			// Construct name of patch
			name = getElementName();
			name.append("_patch");

			// Create new patch
			patch = new Patch(name);

			// Add patch to list of patches
			patches->insert(patches->end(),patch);

			// Read specification of patch
			patch->readSpecification(scanner);
		}
	}
}


// Implement method to write state to file
void Chamber::writeState (ostream *file)
{
	// Write state of compliance
	Compliance::writeState(file);

	// Write state variables to file
	*file << "Vm     : " << Vm;
	*file << "\t% Volume enclosed by midwall [m3]\n";
	*file << "Xm     : " << Xm;
	*file << "\t% Central bulge distance of midwall surface [m]\n";
	*file << "Ym     : " << Ym;
	*file << "\t% Radius of midwall at the junctional edge [m]\n";
	*file << "Am     : " << Am;
	*file << "\t% Area of wall laid as sheet [m2]\n";
	*file << "Cm     : " << Cm;
	*file << "\t% Curvature = 1/radius of midwall [m-1]\n";
	*file << "T      : " << T;
	*file << "\t% Wall tension [N/m]\n";
	*file << "pTrans : " << pTrans;
	*file << "\t% Transmural pressure [pA]\n";
	*file << "DTDAm  : " << DTDAm;
	*file << "\t% dTension/dArea compliance (wall stiffness) [N]\n";
	*file << "Y      : " << Y;
	*file << "\t% Variable for TriSeg computation [m]\n";
	*file << "YDot   : " << YDot;
	*file << "\t% d/dt Y [m/s]\n";
	*file << "LRef   : " << LRef;
	*file << "\t% Mean over Y during former beat [m]\n";

	// Write state of all patches
	list<Patch*>::iterator pt = patches->begin();
	while (pt != patches->end())
	{
		// Write state of patch
		(*pt)->writeState(file);

		// Next patch in list
		pt++;
	}
}


// Implement method to read state from file
void Chamber::readState (Scanner *scanner)
{
	// Declarations
	string dummy;  // Dummy string

	// Read state of compliance
	Compliance::readState(scanner);

	// Read state variable Vm
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	Vm = scanner->expectDouble();

	// Read state variable Xm
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	Xm = scanner->expectDouble();

	// Read state variable Ym
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	Ym = scanner->expectDouble();

	// Read state variable Am
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	Am = scanner->expectDouble();

	// Read state variable Cm
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	Cm = scanner->expectDouble();

	// Read state variable T
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	T = scanner->expectDouble();

	// Read state variable pTrans
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	pTrans = scanner->expectDouble();

	// Read state variable DTDAm
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	DTDAm = scanner->expectDouble();

	// Read state variable Y
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	Y = scanner->expectDouble();

	// Read state variable YDot
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	YDot = scanner->expectDouble();

	// Read state variable LRef
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	LRef = scanner->expectDouble();

	// Read state of all patches
	list<Patch*>::iterator pt = patches->begin();
	while (pt != patches->end())
	{
		// Read state of patch
		(*pt)->readState(scanner);

		// Next patch in list
		pt++;
	}
}


// Implement method to write information to monitor file
void Chamber::writeMonitorInfo (ostream *file, int *colnr)
{
	// Write information of compliance
	Compliance::writeMonitorInfo(file,colnr);

	// Write information of simulation state variables to file
	*file << "% " << *colnr;
	*file << ". Volume enclosed by midwall (Vm) [m3]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". Central bulge distance of midwall surface (Xm) [m]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". Radius of midwall at the junctional edge (Ym) [m]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". Area of wall laid as sheet (Am) [m2]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". Curvature = 1/radius of midwall (Cm) [m-1]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". Wall tension (T) [N/m]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". Transmural pressure (pTrans) [pA]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". dTension/dArea compliance (wall stiffness) (DTDAm) [N]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". Variable for TriSeg computation (Y) [m]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". d/dt Y (YDot) [m/s]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". Mean over Y during former beat (LRef) [m]\n";
	(*colnr)++;

	// Write information of all patches
	list<Patch*>::iterator pt = patches->begin();
	while (pt != patches->end())
	{
		// Write information of patch
		(*pt)->writeMonitorInfo(file,colnr);

		// Next patch in list
		pt++;
	}
}


// Implement method to write state to monitor file
void Chamber::writeMonitorState (ostream *file)
{
	// Write state of compliance state parameters
	Compliance::writeMonitorState(file);

	// Write state variables to file
	*file << Vm     << "\t" << Xm    << "\t" << Ym << "\t";
	*file << Am     << "\t" << Cm    << "\t" << T  << "\t";
	*file << pTrans << "\t" << DTDAm << "\t" << Y  << "\t";
	*file << YDot   << "\t" << LRef  << "\t";

	// Write state of all patches
	list<Patch*>::iterator pt = patches->begin();
	while (pt != patches->end())
	{
		// Write state of patch
		(*pt)->writeMonitorState(file);

		// Next patch in list
		pt++;
	}
}


// Implement method to write information to adaptation file
void Chamber::writeAdaptationInfo (ostream *file, int *colnr)
{
	// Write adaptation information of compliance to file
	Compliance::writeAdaptationInfo(file,colnr);

	// Write adaptation information of chamber to file
	*file << "% " << *colnr;
	*file << ". Reference area of wall laid as sheet (AmRef) [m2]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". Non-contractile area (Valve openings) (AmDead) [m2]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". Wall volume (VWall) [m3]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". Enlarge septum to anatomical size (EAmRef) [m2]\n";
	(*colnr)++;

	// Write adaptation information of all patches to file
	list<Patch*>::iterator pt = patches->begin();
	while (pt != patches->end())
	{
		// Write adaptation information of patch
		(*pt)->writeAdaptationInfo(file,colnr);

		// Next patch in list
		pt++;
	}
}


// Implement method to write state to adaptation file
void Chamber::writeAdaptationState (ostream *file)
{
	// Write adaptation state of compliance to file
	Compliance::writeAdaptationState(file);

	// Write adaptation state of chamber to file
	*file << AmRef  << "\t" << AmDead << "\t";
	*file << VWall  << "\t" << EAmRef << "\t";

	// Write adaptation state of all patches to file
	list<Patch*>::iterator pt = patches->begin();
	while (pt != patches->end())
	{
		// Write adaptation state of patch
		(*pt)->writeAdaptationState(file);

		// Next patch in list
		pt++;
	}
}



// Method to set default parameters for left atrium
void Chamber::setParLeftAtrium()
{
	// Declarations
	Patch  *patch;  // Pointer to patch

	// Set specification parameters
	AmRef     = 0.0094;       // Reference area of wall laid as sheet
	AmDead    = 0.0015;       // Non-contractile area (Valve openings)
	VWall     = 1.2132e-005;  // Wall volume
	nrPatches = 1;            // Number of patches

    // Set simulation state variables for compliance
	V      =   1.0606e-004;   // Volume of compliance
	VDot   =   1.6003e-004;   // d/dt Volume
	A      =   0.0011;        // Cross-section of compliance
	p      = 734.9096;        // Pressure of compliance
	Z      =   0.0;           // Impedance
	pIn    = 734.9096;        // Pressure at entrance
	qRemod =   1.6003e-004;   // Through flow used for diameter adaptation

	// Set simulation state variables for chamber
	Vm     =   0.0;           // Volume enclosed by midwall
	Xm     =   0.0;           // Central bulge distance of midwall surface
	Ym     =   0.0;           // Radius of midwall at the junctional edge
	Am     =   0.0097;        // Area of wall laid as sheet
	Cm     =  33.4295;        // Curvature = 1/radius of midwall
	T      =  10.5538;        // Wall tension [N/m]
	pTrans = 705.6142;        // Transmural pressure
	DTDAm  =   9.6099e+003;   // dTension/dArea compliance (wall stiffness)
	Y      =   0.0;           // State variable for TriSeg computation
	YDot   =   0.0;           // d/dt Y
	LRef   =   0.0;           // Mean over Y during former beat

	// Create patch and set parameters
	patch = new Patch("LeftAtrium_patch");
	patch->setParLeftAtrium();
	patches->insert(patches->end(),patch);
}


// Method to set default parameters for right atrium
void Chamber::setParRightAtrium()
{
	// Declarations
	Patch  *patch;  // Pointer to patch

	// Set specification parameters
	AmRef     = 0.0088;       // Reference area of wall laid as sheet
	AmDead    = 0.0015;       // Non-contractile area (Valve openings)
	VWall     = 4.6010e-006;  // Wall volume
	nrPatches = 1;            // Number of patches

    // Set simulation state variables for compliance
	V      =   8.8038e-005;   // Volume of compliance
	VDot   =   2.0289e-004;   // d/dt Volume
	A      =   9.8616e-004;   // Cross-section of compliance
	p      =   230.2423;        // Pressure of compliance
	Z      =   0.0;           // Impedance
	pIn    =   230.2423;        // Pressure at entrance
	qRemod =   2.0289e-004;   // Through flow used for diameter adaptation

	// Set simulation state variables for chamber
	Vm     =   0.0;           // Volume enclosed by midwall
	Xm     =   0.0;           // Central bulge distance of midwall surface
	Ym     =   0.0;           // Radius of midwall at the junctional edge
	Am     =   0.0082;        // Area of wall laid as sheet
	Cm     =  35.9257;        // Curvature = 1/radius of midwall
	T      =   2.3890;        // Wall tension [N/m]
	pTrans = 171.6516;        // Transmural pressure
	DTDAm  =   4.0053e+003;   // dTension/dArea compliance (wall stiffness)
	Y      =   0.0;           // State variable for TriSeg computation
	YDot   =   0.0;           // d/dt Y
	LRef   =   0.0;           // Mean over Y during former beat

	// Create patch and set parameters
	patch = new Patch("RightAtrium_patch");
	patch->setParRightAtrium();
	patches->insert(patches->end(),patch);
}


// Method to set default parameters for left ventricle
void Chamber::setParLeftVentricle (bool adaptexercise)
{
	// Declarations
	Patch  *patch;  // Pointer to patch

	// Set specification parameters
#ifdef TWINBUBBLE
	AmRef     = 0.0095;       // Reference area of wall laid as sheet (TwinBubble)
#else
	AmRef     = 0.0095 + 0.0041; // Reference area of wall laid as sheet (No TwinBubble)
#endif
	AmDead    = 0.0015;       // Non-contractile area (Valve openings)
#ifdef TWINBUBBLE
	VWall     = 1.0359e-004;  // Wall volume (TwinBubble)
#else
	VWall     = 1.0359e-004 + 3.6798e-005;  // Wall volume (No TwinBubble)
#endif
	nrPatches = 1;            // Number of patches

    // Set simulation state variables for compliance
	V      =   1.1031e-004;   // Volume of compliance
	VDot   =  -3.9084e-005;   // d/dt Volume
	A      =   0.0010;        // Cross-section of compliance
	p      = 844.2604;        // Pressure of compliance
	Z      =   0.0;           // Impedance
	pIn    = 844.2604;        // Pressure at entrance
	qRemod =  -3.9084e-005;   // Through flow used for diameter adaptation

	// Set simulation state variables for chamber
	Vm     =  -1.5411e-004;   // Volume enclosed by midwall
	Xm     =  -0.0493;        // Central bulge distance of midwall surface
	Ym     =   0.0343;        // Radius of midwall at the junctional edge
	Am     =   0.0098;        // Area of wall laid as sheet
	Cm     = -27.3279;        // Curvature = 1/radius of midwall
	T      =  14.3749;        // Wall tension [N/m]
	pTrans =-785.6697;        // Transmural pressure
	DTDAm  =   2.1649e+004;   // dTension/dArea compliance (wall stiffness)
	Y      =   0.0;           // State variable for TriSeg computation
	YDot   =   0.0;           // d/dt Y
	LRef   =   0.0;           // Mean over Y during former beat

	// Create patch and set parameters
	patch = new Patch("LeftVentricle_patch");
	patch->setParLeftVentricle(adaptexercise);
	patches->insert(patches->end(),patch);
}


// Method to set default parameters for septum of ventricle
void Chamber::setParSeptumVentricle (bool adaptexercise)
{
	// Declarations
	Patch  *patch;  // Pointer to patch

	// Set specification parameters
	AmRef     = 0.0041;       // Reference area of wall laid as sheet
	AmDead    = 0.0;          // Non-contractile area (Valve openings)
#ifdef TWINBUBBLE
	VWall     = 3.6798e-005;  // Wall volume (TwinBubble)
#else
	VWall     = 0.0;          // Wall volume (No TwinBubble)
#endif
	nrPatches = 1;            // Number of patches

    // Set simulation state variables for compliance
	V      =   2.6555e-005;   // Volume of compliance
	VDot   =  -1.5395e-005;   // d/dt Volume
	A      =   0.0;           // Cross-section of compliance
	p      =   0.0;           // Pressure of compliance
	Z      =   0.0;           // Impedance
	pIn    =   0.0;           // Pressure at entrance
	qRemod =   0.0;           // Through flow used for diameter adaptation

	// Set simulation state variables for chamber
	Vm     =   2.6401e-005;   // Volume enclosed by midwall
	Xm     =   0.0136;        // Central bulge distance of midwall surface
	Ym     =   0.0343;        // Radius of midwall at the junctional edge
	Am     =   0.0043;        // Area of wall laid as sheet
	Cm     =  19.9584;        // Curvature = 1/radius of midwall
	T      =  10.8100;        // Wall tension [N/m]
	pTrans = 431.4993;        // Transmural pressure
	DTDAm  =   3.8108e+004;   // dTension/dArea compliance (wall stiffness)
	Y      =   0.0343;        // State variable for TriSeg computation
	YDot   =  -3.8808e-004;   // d/dt Y
	LRef   =   0.0329;        // Mean over Y during former beat

	// Create patch and set parameters
	patch = new Patch("SeptumVentricle_patch");
	patch->setParSeptumVentricle(adaptexercise);
	patches->insert(patches->end(),patch);
}


// Method to set default parameters for right ventricle
void Chamber::setParRightVentricle (bool adaptexercise)
{
	// Declarations
	Patch  *patch;  // Pointer to patch

	// Set specification parameters
	AmRef     = 0.0116;       // Reference area of wall laid as sheet
	AmDead    = 0.0015;       // Non-contractile area (Valve openings)
	VWall     = 4.3367e-005;  // Wall volume
	nrPatches = 1;            // Number of patches

    // Set simulation state variables for compliance
	V      =   1.1535e-004;   // Volume of compliance
	VDot   =  -3.2440e-006;   // d/dt Volume
	A      =   0.0011;        // Cross-section of compliance
	p      = 414.3753;        // Pressure of compliance
	Z      =   0.0;           // Impedance
	pIn    = 414.3753;        // Pressure at entrance
	qRemod =  -3.2440e-006;   // Through flow used for diameter adaptation

	// Set simulation state variables for chamber
	Vm     =   1.8183e-004;   // Volume enclosed by midwall
	Xm     =   0.0540;        // Central bulge distance of midwall surface
	Ym     =   0.0343;        // Radius of midwall at the junctional edge
	Am     =   0.0113;        // Area of wall laid as sheet
	Cm     =  26.4037;        // Curvature = 1/radius of midwall
	T      =   6.7374;        // Wall tension [N/m]
	pTrans = 355.7847;        // Transmural pressure
	DTDAm  =   8.4051e+003;   // dTension/dArea compliance (wall stiffness)
	Y      =   0.0;           // State variable for TriSeg computation
	YDot   =   0.0;           // d/dt Y
	LRef   =   0.0;           // Mean over Y during former beat

	// Create patch and set parameters
	patch = new Patch("RightVentricle_patch");
	patch->setParRightVentricle(adaptexercise);
	patches->insert(patches->end(),patch);
}

