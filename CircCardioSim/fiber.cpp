#include <iostream>
#include <cmath>
#include <list>
#include "settings.h"
#include "circsettings.h"
#include "tokens.h"
#include "scanner.h"
#include "error.h"
#include "node.h"
#include "fiber.h"

/*---------------------------------------------------------------+
| Class: Fiber                                                   |
| Class for simulation of mechanical behaviour.                  |
| A fiber represents a number of nodes connected to one another, |
| generating the same force.                                     |
|                                                                |
| Nico Kuijpers, August 15, 2005                                 |
| Eindhoven University of Technology                             |
|                                                                |
| Method call Membrane::setStretch() replaced by                 |
| method call Node::setStretchMembrane()                         |
| Method call Membrane::setSarcomereLength() replaced by         |
| method call Node::setSarcomereLengthMembrane()                 |
| Nico Kuijpers, January 31, 2007                                |
|                                                                |
| Update: method remodelElectrophysiology()                      |
| Nico Kuijpers, March 13, 2007                                  |
|                                                                |
| Bug fix: computation of alpha_sum and beta_sum                 |
| Nico Kuijpers, Evelien Hermeling, December 28, 2009            |
|                                                                |
| Method updateMechanics() adapted for TriSeg computation        |
| (CircAdapt). Zero timestep is possible.                        |
| Nico Kuijpers, January 7, 2009                                 |
|                                                                |
| Implementation of adaptation for CircAdapt                     |
| Nico Kuijpers, July 9, 2010                                    |
|                                                                |
| Method to get estimate of fiber stiffness                      |
| Use delta stretch to update fiber mechanics                    |
| Nico Kuijpers, October 18, 2010                                |
|                                                                |
| Method updateWork()                                            |
| Nico Kuijpers, November 24, 2010                               |
|                                                                |
| New numerical scheme for segment mechanics                     |
| Nico Kuijpers, January 14, 2011                                |
+---------------------------------------------------------------*/


// Definition of correction parameter for isotonic force applied to node
double Fiber::isotoniccorrectnode = ISOTONICCORRECTNODE;

// Definition of flag to update position of nodes during simulation
bool Fiber::updatenodeposition = UPDATENODEPOSITION;

// Constructor
Fiber::Fiber()
{
    // Default initialization
    initialize();
}


// Destructor
Fiber::~Fiber()
{
    // Destroy list of pointers to nodes
    delete nodes;

	// Destroy adaptation vectors (CircAdapt)
	delete LsiVector;    // Store Lsi
	delete SfActVector;  // Store active stress
	delete SfPasTVector; // Store passive stress
	LsiVector    = NULL;
	SfActVector  = NULL;
	SfPasTVector = NULL;
}


// Private method for default initialization
// This method should be called by constructors only
void Fiber::initialize()
{
    // Create list of pointers to nodes
    nodes = new list<Node*>();

    // Initialize fiber length
    fiber_length = 0.0;

    // Initialize fiber reference length
    fiber_ref_length = 0.0;

    // Initialize fiber force
    fiber_force = 0.0;

    // Initialize sum over alpha and beta of all nodes
    alpha_sum = 0.0;
    beta_sum = 0.0;

    // Initialize sum over error of all nodes
    error_sum = 0.0;

	// Initialize variables for adaptation (CircAdapt)
	SfPas        = 0.0;  // Scaling factor for passive stress
	LsMax        = 0.0;  // Maximum sarcomere length
	LsMin        = 0.0;  // Minimum sarcomere length
	SfActSum     = 0.0;  // Sum of active stress
	LsActSum     = 0.0;  // Sum of active stress-weighted sarc length
	SfPasTMax    = 0.0;  // Maximum SfPasT
	vectorIndex  = 0;    // Index for adaptation vectors

	// Initialize adaptation error (CircAdapt)
	errorSfPas   = 0.0;  // Error for passive stress adaptation

	// Create adaptation vectors (CircAdapt)
	LsiVector    = new vector<double>(ADAPTVECTORSIZE); // Store Lsi
	SfActVector  = new vector<double>(ADAPTVECTORSIZE); // Store active stress
	SfPasTVector = new vector<double>(ADAPTVECTORSIZE); // Store passive stress
}


// Method to add node to fiber
void Fiber::addNode(Node *node)
{
    // Consistency check: check whether mechanics is initialized
    if (node->getMechanics() == NULL)
    {
        cerr << "ERROR: No mechanics for node " << node->getId() << "\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Add pointer to node to list of pointers to nodes
    nodes->insert(nodes->end(),node);

    // Update reference length of fiber
    fiber_ref_length += node->getRefLength();
}


// Method to initialize mechanical state for isotonic simulation
void Fiber::initIsotonicForce(double force)
{
    // Declarations
    double     force_sum;    // Sum of forces generated by all nodes
    Membrane  *membrane;     // Pointer to membrane behavior
    Mechanics *mechanics;    // Pointer to mechanical behavior

    // Consistency check
    if (nodes == NULL || nodes->size() == 0)
    {
        // Error: fiber does not contain any nodes
        cerr << "ERROR: Fiber not created\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Initialize sum of forces generated by all nodes
    force_sum = 0.0;

    // Reset fiber length
    fiber_length = 0.0;

    // Reset sum over alpha and beta of all nodes
    alpha_sum = 0.0;
    beta_sum  = 0.0;

    // Reset sum over error of all nodes
    error_sum = 0.0;

    // Initialize mechanical state of all nodes
    list<Node*>::iterator n = nodes->begin();
    while (n != nodes->end())
    {
        // Pointer to membrane behavior of node
        membrane = (*n)->getMembrane();

        // Pointer to mechanical behavior of node
        mechanics = (*n)->getMechanics();

        // Initialize mechanical state of node (isotonic simulation)
        mechanics->initIsotonicForce(force);

        // Update position of node
        if (updatenodeposition)
        {
            // Assume fiber direction along x-axis
            double node_xpos = fiber_length + 0.5 * (*n)->getActLength();
            double node_ypos = (*n)->getYpos();
            double node_zpos = (*n)->getZpos();
            (*n)->setPosition(node_xpos,node_ypos,node_zpos);
        }

        // Set stretch for membrane behaviour 
        // to compute stretch-activated current
        (*n)->setStretchMembrane(mechanics->getStretch());

        // Set sarcomere length for membrane behaviour 
        // to compute stretch-activated current
        (*n)->setSarcomereLengthMembrane(mechanics->getSarcomereLength());

        // Update sum of forces
        force_sum += mechanics->getForce();

        // Update fiber length
        fiber_length += (*n)->getActLength();

        // Update sum over alpha and sum over beta
		alpha_sum += mechanics->getAlpha() * ((*n)->getRefLength()/REFLENGTHPE);
		beta_sum += mechanics->getBeta() * ((*n)->getRefLength()/REFLENGTHPE);

        // Update sum over error of all nodes
        error_sum += pow(force - mechanics->getForce(),2);

        // Next node in fiber
        n++;
    }

    // Normalize sum over alpha and sum over beta
    alpha_sum /= fiber_ref_length;
    beta_sum /= fiber_ref_length;

    // Fiber force is defined as average force
    fiber_force = force_sum / nodes->size();
}


// Method to initialize mechanical state for isometric simulation
void Fiber::initIsometricStretch(double stretch)
{
    // Declarations
    double     force_sum;    // Sum of forces generated by all nodes
    Membrane  *membrane;     // Pointer to membrane behavior
    Mechanics *mechanics;    // Pointer to mechanical behavior

    // Consistency check
    if (nodes == NULL || nodes->size() == 0)
    {
        // Error: fiber does not contain any nodes
        cerr << "ERROR: Fiber not created\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Initialize sum of forces generated by all nodes
    force_sum = 0.0;

    // Reset fiber length
    fiber_length = 0.0;

    // Reset sum over alpha and beta of all nodes
    alpha_sum = 0.0;
    beta_sum  = 0.0;

    // Sum over error of all nodes is zero
    error_sum = 0.0;

    // Initialize mechanical state of all nodes
    list<Node*>::iterator n = nodes->begin();
    while (n != nodes->end())
    {
        // Pointer to membrane behavior of node
        membrane = (*n)->getMembrane();

        // Pointer to mechanical behavior of node
        mechanics = (*n)->getMechanics();

        // Initialize mechanical state of node (isometric simulation)
        mechanics->initIsometricStretch(stretch);

        // Update position of node
        if (updatenodeposition)
        {
            // Assume fiber direction along x-axis
            double node_xpos = fiber_length + 0.5 * (*n)->getActLength();
            double node_ypos = (*n)->getYpos();
            double node_zpos = (*n)->getZpos();
            (*n)->setPosition(node_xpos,node_ypos,node_zpos);
        }

		// Set sarcomere length for membrane behaviour 
        // to compute stretch-activated current
        (*n)->setSarcomereLengthMembrane(mechanics->getSarcomereLength());

        // Set stretch for membrane behaviour 
        // to compute stretch-activated current
        (*n)->setStretchMembrane(mechanics->getStretch());

        // Update sum of forces
        force_sum += mechanics->getForce();

        // Update fiber length
        fiber_length += (*n)->getActLength();

        // Update sum over alpha and sum over beta
		alpha_sum += mechanics->getAlpha() * ((*n)->getRefLength()/REFLENGTHPE);
		beta_sum += mechanics->getBeta() * ((*n)->getRefLength()/REFLENGTHPE);

        // Next node in fiber
        n++;
    }

    // Normalize sum over alpha and sum over beta
    alpha_sum /= fiber_ref_length;
    beta_sum /= fiber_ref_length;

    // Fiber force is defined as average force
    fiber_force = force_sum / nodes->size();
}


// Method to initialize mechanical state for isosarcometric simulation
void Fiber::initIsosarcometricLength(double sarclength)
{
    // Declarations
    double     force_sum;    // Sum of forces generated by all nodes
    Membrane  *membrane;     // Pointer to membrane behavior
    Mechanics *mechanics;    // Pointer to mechanical behavior

    // Consistency check
    if (nodes == NULL || nodes->size() == 0)
    {
        // Error: fiber does not contain any nodes
        cerr << "ERROR: Fiber not created\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Initialize sum of forces generated by all nodes
    force_sum = 0.0;

    // Reset fiber length
    fiber_length = 0.0;

    // Reset sum over alpha and beta of all nodes
    alpha_sum = 0.0;
    beta_sum  = 0.0;

    // Sum over error of all nodes is zero
    error_sum = 0.0;

    // Initialize mechanical state of all nodes
    list<Node*>::iterator n = nodes->begin();
    while (n != nodes->end())
    {
        // Pointer to membrane behavior of node
        membrane = (*n)->getMembrane();

        // Pointer to mechanical behavior of node
        mechanics = (*n)->getMechanics();

        // Initialize mechanical state of node (isosarcometric simulation)
        mechanics->initIsosarcometricLength(sarclength);

        // Update position of node
        if (updatenodeposition)
        {
            // Assume fiber direction along x-axis
            double node_xpos = fiber_length + 0.5 * (*n)->getActLength();
            double node_ypos = (*n)->getYpos();
            double node_zpos = (*n)->getZpos();
            (*n)->setPosition(node_xpos,node_ypos,node_zpos);
        }

        // Set stretch for membrane behaviour 
        // to compute stretch-activated current
        (*n)->setStretchMembrane(mechanics->getStretch());

        // Set sarcomere length for membrane behaviour 
        // to compute stretch-activated current
        (*n)->setSarcomereLengthMembrane(mechanics->getSarcomereLength());

        // Update sum of forces
        force_sum += mechanics->getForce();

        // Update fiber length
        fiber_length += (*n)->getActLength();

        // Update sum over alpha and sum over beta
		alpha_sum += mechanics->getAlpha() * ((*n)->getRefLength()/REFLENGTHPE);
		beta_sum += mechanics->getBeta() * ((*n)->getRefLength()/REFLENGTHPE);

        // Next node in fiber
        n++;
    }

    // Normalize sum over alpha and sum over beta
    alpha_sum /= fiber_ref_length;
    beta_sum /= fiber_ref_length;

    // Fiber force is defined as average force
    fiber_force = force_sum / nodes->size();
}


// Method to update mechanical state of fiber
void Fiber::updateMechanics(double delta_stretch, Time timestep)
{
    // Declarations
    double     deltaT;             // Time step in milliseconds
    double     fiber_delta_force;  // Change in force to be generated
    double     node_delta_force;   // Change in force for node
    double     force_sum;          // Sum of forces generated by all nodes
    double     calcium;            // Intracellular Ca2+ concentration
	double     gamma_dFnorm_sum;   // Sum over gamma times delta Fnorm
    Membrane  *membrane;           // Pointer to membrane behavior
    Mechanics *mechanics;          // Pointer to mechanical behavior
	list<Node*>::iterator n;       // Iterator over nodes in fiber 

    // Consistency check
    if (nodes == NULL || nodes->size() == 0)
    {
        // Error: fiber does not contain any nodes
        cerr << "ERROR: Fiber not created\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Consistency check: alpha_sum should be positive
    if (alpha_sum <= 0.0)
	{
        // Error: division by zero
        cerr << "ERROR: Sum over alpha is " << alpha_sum << "\n";

		// DEBUG: print mechanical state of each node in fiber
		list<Node*>::iterator n = nodes->begin();
		while (n != nodes->end())
		{
			// Print mechanical state of node
			((*n)->getMechanics())->print();

			// Next node in fiber
			n++;
		}

		// Error: division by zero
        throw Error (ERR_ZERODIVISION);
    }

	// Define time step in milliseconds
    deltaT = 0.001 * timestep;

	// Initialize sum over gamma times delta Fnorm
	gamma_dFnorm_sum = 0.0;

	// Update internal mechanical state of all nodes
	// when time step not zero
	if (timestep > 0)
	{
		// Update internal mechanical state of all nodes
		n = nodes->begin();
		while (n != nodes->end())
		{
			// Pointer to membrane behavior of node
			membrane = (*n)->getMembrane();

			// Pointer to mechanical behavior of node
			mechanics = (*n)->getMechanics();

			// Intracellular calcium concentration of node
			calcium = membrane->getCalciumConcentration();

			// DEBUG NO CONTRACTION
			// calcium = INITCALCIUMCONC;
		
			// Update internal mechanical state of node
			mechanics->updateInternalMechanics(calcium,timestep);

			// Update sum over gamma times delta Fnorm
			gamma_dFnorm_sum += mechanics->getGamma() * mechanics->getDeltaForceNorm() *
				((*n)->getRefLength()/REFLENGTHPE);

			// Next node in fiber
			n++;
		}

		// Normalize sum over gamma times delta Fnorm
		gamma_dFnorm_sum /= fiber_ref_length;
	}

	// Compute change in force to be generated by fiber
	// Note that fiber stiffness = 1/alpha_sum when deltaT = 0
	fiber_delta_force = 
		(delta_stretch - beta_sum * deltaT - gamma_dFnorm_sum)/alpha_sum;

    // Initialize sum of forces generated by all nodes
    force_sum = 0.0;

    // Reset fiber length
    fiber_length = 0.0;

    // Reset sum over alpha and beta of all nodes
    alpha_sum = 0.0;
    beta_sum  = 0.0;

    // Reset sum over error of all nodes
    error_sum = 0.0;

    // Update external mechanical state of all nodes
    n = nodes->begin();
    while (n != nodes->end())
    {
        // Pointer to membrane behavior of node
        membrane = (*n)->getMembrane();

        // Pointer to mechanical behavior of node
        mechanics = (*n)->getMechanics();

		// Define change in force to be generated by node
		node_delta_force = fiber_delta_force +
			isotoniccorrectnode * (fiber_force - mechanics->getForce());
		
        // Update external mechanical state of node
		mechanics->updateExternalMechanics(node_delta_force,timestep);

        // Update position of node
        if (updatenodeposition)
        {
            // Assume fiber direction along x-axis
            double node_xpos = fiber_length + 0.5 * (*n)->getActLength();
            double node_ypos = (*n)->getYpos();
            double node_zpos = (*n)->getZpos();
            (*n)->setPosition(node_xpos,node_ypos,node_zpos);
        }

        // Set stretch for membrane behaviour 
        // to compute stretch-activated current
        (*n)->setStretchMembrane(mechanics->getStretch());

        // Set sarcomere length for membrane behaviour 
        // to compute stretch-activated current
        (*n)->setSarcomereLengthMembrane(mechanics->getSarcomereLength());

        // Update sum of forces
        force_sum += mechanics->getForce();

        // Update fiber length
        fiber_length += (*n)->getActLength();

        // Update sum over alpha, sum over beta, and sum over gamma
		alpha_sum += mechanics->getAlpha() * ((*n)->getRefLength()/REFLENGTHPE);
		beta_sum  += mechanics->getBeta()  * ((*n)->getRefLength()/REFLENGTHPE);

        // Update sum over error of all nodes
        error_sum += pow(fiber_force - mechanics->getForce(),2);

        // Next node in fiber
        n++;
    }

    // Normalize sum over alpha and sum over beta
    alpha_sum /= fiber_ref_length;
    beta_sum  /= fiber_ref_length;

    // Fiber force is defined as average force
    fiber_force = force_sum / nodes->size();
}


// Method to update conductivities of edges for stretch
void Fiber::updateConductivities()
{
    // Update conductivities for all nodes
    list<Node*>::iterator n = nodes->begin();
    while (n != nodes->end())
    {
        // Update conductivities of edges for stretch
        (*n)->updateConductivities();

        // Next node in fiber
        n++;
    }
}


// Method to reset contraction parameters for all nodes
void Fiber::resetContraction()
{
    // Declarations
    Mechanics *mechanics;    // Pointer to mechanical behavior

    // Consistency check
    if (nodes == NULL || nodes->size() == 0)
    {
        // Error: fiber does not contain any nodes
        cerr << "ERROR: Fiber not created\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Reset contraction parameters for all nodes
    list<Node*>::iterator n = nodes->begin();
    while (n != nodes->end())
    {
        // Pointer to mechanical behavior of node
        mechanics = (*n)->getMechanics();

        // Reset contraction parameters
        mechanics->resetContraction();

        // Next node in fiber
        n++;
    }
}


// Method to compute work for all nodes
void Fiber::computeWork()
{
    // Declarations
    Mechanics *mechanics;    // Pointer to mechanical behavior

    // Consistency check
    if (nodes == NULL || nodes->size() == 0)
    {
        // Error: fiber does not contain any nodes
        cerr << "ERROR: Fiber not created\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Compute work for all nodes
    list<Node*>::iterator n = nodes->begin();
    while (n != nodes->end())
    {
        // Pointer to mechanical behavior of node
        mechanics = (*n)->getMechanics();

        // Compute work
        mechanics->computeWork();

        // Next node in fiber
        n++;
    }
}


// Method to update work for all nodes
void Fiber::updateWork()
{
    // Declarations
    Mechanics *mechanics;    // Pointer to mechanical behavior

    // Consistency check
    if (nodes == NULL || nodes->size() == 0)
    {
        // Error: fiber does not contain any nodes
        cerr << "ERROR: Fiber not created\n";
        throw Error (ERR_NOTINITIALIZED);
    }

    // Update work for all nodes
    list<Node*>::iterator n = nodes->begin();
    while (n != nodes->end())
    {
        // Pointer to mechanical behavior of node
        mechanics = (*n)->getMechanics();

        // Update work
        mechanics->updateWork();

        // Next node in fiber
        n++;
    }
}


// Method to remodel electrophysiology for all nodes
void Fiber::remodelElectrophysiology(double target_work, bool useactivework,
									 bool remodel_celltype)
{
    // Declarations
    double     margin_work;    // Margin for remodeling
    int        count;          // Count changes in remodeling parameter
	bool       increase_flag;  // Increase cell type or remodeling factor
	bool       decrease_flag;  // Decrease cell type or remodeling factor
    Membrane  *membrane;       // Pointer to membrane behavior
    Mechanics *mechanics;      // Pointer to mechanical behavior

    // Consistency check: check whether fiber contains nodes
    if (nodes == NULL || nodes->size() == 0)
    {
        // ERROR: fiber does not contain any nodes
        cerr << "ERROR: Fiber not created\n";

        // Generate error message
        throw Error (ERR_NOTINITIALIZED);
    }

    // Compute margin for electrophysiological remodeling
    margin_work = MARGINREMODELING * abs(target_work);

    // Remodel electrophysiology for all nodes
    count = 0;
    list<Node*>::iterator n = nodes->begin();
    while (n != nodes->end())
    {
		// Reset flags
		increase_flag = false;
		decrease_flag = false;

        // Pointer to membrane behavior of node
        membrane = (*n)->getMembrane();

        // Pointer to mechanical behavior of node
        mechanics = (*n)->getMechanics();

        // Distinguish between active work and total work
        if (useactivework)
        {
            // Check whether remodeling factor must be increased
            // Use active work
            if (mechanics->getTotalActiveWork() < (target_work - margin_work))
            {
				// Raise flag to increase cell type or remodeling factor
				increase_flag = true;
            }

            // Check whether remodeling factor must be decreased
            // Use active work
            if (mechanics->getTotalActiveWork() > (target_work + margin_work))
            {
				// Raise flag to decrease cell type or remodeling factor
				decrease_flag = true;
            }
        }
        else // Use total work
        {
            // Check whether remodeling factor must be increased
            // Use total work
            if (mechanics->getTotalWork() < (target_work - margin_work))
            {
				// Raise flag to increase either cell type or remodeling factor
				increase_flag = true;
            }

            // Check whether remodeling factor must be decreased
            // Use total work
            if (mechanics->getTotalWork() > (target_work + margin_work))
            {
				// Raise flag to decrease either cell type or remodeling factor
				decrease_flag = true;
            }
        }

		/*---- DEBUG LEAVE OUT ----------------------------------------
        // Bound remodeling by minimum sarcomere length during contraction
        // if (mechanics->getMinSarcomereLength() < 1.72)
		if (mechanics->getMinSarcomereLength() < 1.62)
        {
			// Raise flag to decrease either cell type or remodeling factor
			decrease_flag = true;
			
			// DEBUG: Generate error message
			// cerr << "ERROR: Node " << (*n)->getId();
			// cerr << " has minimal sarcomere length ";
			// cerr << mechanics->getMinSarcomereLength() << "\n";
			// throw Error(ERR_OUT_OF_RANGE);

			// Generate warning message
			cerr << "WARNING: Node " << (*n)->getId();
			cerr << " has minimal sarcomere length ";
			cerr << mechanics->getMinSarcomereLength() << "\n";
        }
		------------------------------------------------------*/

		// Increase cell type or remodeling factor
		if (increase_flag)
		{
			if (remodel_celltype)
			{
				// Increase cell type
				membrane->increaseCellType();
				count++;
			}
			else
			{
				// Incrase remodeling factor
				membrane->increaseRemodeling();
				count++;
			}
		}

		// Decrease cell type or remodeling factor
		if (decrease_flag)
		{
			if (remodel_celltype)
			{
				// Decrease cell type
				membrane->decreaseCellType();
				count++;
			}
			else
			{
				// Decrease remodeling factor
				membrane->decreaseRemodeling();
				count++;
			}
		}

        // Next node in fiber
        n++;
    }

    // DEBUG: Print number of changes in remodeling parameter
    cerr << "Number of nodes for which remodeling parameter changes: ";
    cerr << count << "\n";
}


// Method to print state
void Fiber::print()
{
    // Print state information on fiber
    cout << "Fiber:\n";
    cout << "Fiber length           : " << getFiberLength() << " cm\n";
    cout << "Fiber reference length : " << getReferenceLength() << " cm\n";
    cout << "Fiber force            : " << getForce() << " mN\n";
    cout << "Fiber stretch          : " << getStretch() << "\n";
    cout << "Number of nodes        : " << getNrNodes() << "\n";
}


// Static method to set correction parameter for isotonic force applied to node
void Fiber::setIsotonicCorrectionNode (double correction)
{
    // Consistency check: correction parameter between 0.0 and 1.0
    if (correction < MINCORRECTION || correction > MAXCORRECTION)
    {
        cerr << "ERROR: Correction parameter for isotonic force applied ";
        cerr << " to node between " << MINCORRECTION;
        cerr << " and " << MAXCORRECTION << "\n";
        throw Error (ERR_PARAMETER);
    }

    // Set correction parameter for isotonic force applied to node
    isotoniccorrectnode = correction;
}


// Static method to set flag to update position of nodes
void Fiber::setUpdateNodePositionFlag()
{
    // Set flag to update position of nodes during simulation
    updatenodeposition = true;
}


// Static method to reset flag to update position of nodes
void Fiber::resetUpdateNodePositionFlag()
{
    // Reset flag to update position of nodes during simulation
    updatenodeposition = false;
}


// Private method to set scaling factor for passive stress (CircAdapt)
void Fiber::setSfPas (double val)
{
	// Declarations
	Mechanics *mechanics;      // Pointer to mechanical behaviour of node
	double     scale_parallel; // Scaling factor for parallel elastic element

	// Set scaling factor for passive stress
	SfPas = val;

	// Compute scaling factor for parallel elastic element
	// Convert from Pa to kPa
	scale_parallel = 0.001 * SfPas;	

	// Set scaling factor for parallel elastic element for all nodes
	list<Node*>::iterator n = nodes->begin();
    while (n != nodes->end())
    {
		// Set pointer to mechanical behavior of node
        mechanics = (*n)->getMechanics();

		// Set scaling factor parallel elastic element (kPa)
		mechanics->setScaleParallelElasticElement(scale_parallel);

        // Next node in fiber
        n++;
    }
}


// Method to initialize adaptation variables (CircAdapt)
void Fiber::initAdaptation()
{
	// Initialize variables for adaptation
	LsMax       =  0.0;  // Maximum sarcomere length
	LsMin       = 10.0;  // Minimum sarcomere length
	SfActSum    =  0.0;  // Sum of active stress
	LsActSum    =  0.0;  // Sum of active stress-weighted sarc length
	SfPasTMax   =  0.0;  // Maximum SfPasT
	vectorIndex =  0;
}


// Method to update adaptation variables (CircAdapt)
void Fiber::updateAdaptation()
{
	// Declarations
	Mechanics *mechanics;       // Pointer to mechanical behaviour of node
	double     Lsi;             // Internal sarcomere length
	double     LsiNodeSum;      // Sum of Lsi over all nodes
	double     SfActCur;        // Current active stress
	double     SfActCurNodeSum; // Sum of SfActCur over all nodes
	double     SfPasT;          // Current passive stress
	double     SfPasTNodeSum;   // Sum of SfPasT over all nodes

	// Consistency check: check adaptation vectors
	if (LsiVector == NULL || SfActVector == NULL || SfPasTVector == NULL)
	{
		// Error: adaptation vectors not created
		cerr << "ERROR: Fiber::updateAdaptation()\n";
		cerr << "ERROR: Adaptation vectors not created\n";
		throw Error (ERR_NOTINITIALIZED);
	}

	// Consistency check: check vector index
	if (vectorIndex >= ADAPTVECTORSIZE)
	{
		// Error: vector index out of bound
		cerr << "ERROR: Fiber::updateAdaptation()\n";
		cerr << "ERROR: Adaptation vector index out of bound\n";
		throw Error (ERR_OUT_OF_RANGE);
	}

	// Compute sum of Lsi, SfActCur, SfPasT over all nodes
	LsiNodeSum      = 0.0;
	SfActCurNodeSum = 0.0;
	SfPasTNodeSum   = 0.0;
    list<Node*>::iterator n = nodes->begin();
    while (n != nodes->end())
    {
		// Set pointer to mechanical behavior of node
        mechanics = (*n)->getMechanics();

        // Update sum of Lsi over all nodes
		LsiNodeSum += mechanics->getSarcomereLength();

		// Update sum of SfActCur over all nodes
		// Convert from kPa to Pa
		SfActCurNodeSum += 1000 * mechanics->getActiveForce();

		// Update sum of SfPasT over all nodes
		// Convert from kPa to Pa
		SfPasTNodeSum += 1000 * mechanics->getPassiveForce();

        // Next node in fiber
        n++;
    }

	// Mean internal sarcomere length
	Lsi = LsiNodeSum / nodes->size();

	// Mean current active stress
	SfActCur = SfActCurNodeSum / nodes->size();

	// Mean current passive stress
	SfPasT = SfPasTNodeSum / nodes->size();

	// Update maximum internal sarcomere length over heart beat
	LsMax = max(LsMax,Lsi);

	// Update minimum internal sarcomere length over heart beat
	LsMin = min(LsMin,Lsi);

	// Compute sum of active stress over heart beat
	SfActSum += SfActCur;

	// Compute sum of active stress-weighted sarc length over heart beat
	LsActSum += SfActCur * Lsi;

	// Update maximum passive stress over heart beat
	SfPasTMax = max(SfPasTMax,SfPasT);

	// Store internal sarcomere length in adaptation vector
	(*LsiVector)[vectorIndex] = Lsi;

	// Store active stress in adaptation vector
	(*SfActVector)[vectorIndex] = SfActCur;

	// Store passive stress in adaptation vector
	(*SfPasTVector)[vectorIndex] = SfPasT;

	// Increase vector index
	vectorIndex++;
}


// Method to perform adaptation and compute adaptation factors (CircAdapt)
void Fiber::adapt(bool adaptSL, double EAmRef, int nrAdaptUpdates,
				  double *pFacStrain, double *pFacSfPasM,
				  double *pFacLsAct, double *pFacSfPasAct)
{
	// Declarations
	double SfActCur;      // Current value of SfAct (in vector)
	double LsiCur;        // Current value of Lsi (in vector)
	double SfPasTCur;     // Current value of SfPasT (in vector)
	double SfActLsiSum;   // Sum of SfActCur * (Lsi - LsAct)^2 
	double SfPasActSum;   // Sum of (1 - (SfPasT / SfPasTMax)) * SfActCur
	double SfActMean;     // Mean active stress
	double LsActMean;     // Mean active stress-weighted sarc length
	double LsAct;         // Active stress-weighted sarc length
	double SfActLsiMean;  // Mean of SfActCur * (Lsi - LsAct)^2
	double DLs;           // Active stress-weighted strain (stdev Ls)
	double SfPasActMean;  // Mean of (1 - (SfPasT / SfPasTMax)) * SfActCur
	double SfPasAct;      // Active stress-weighted ECM stress
	double FacStrain;     // Ratio target strain / actual strain
	double FacSfPasM;     // Ratio target SfPas  / actual SfPas
	double FacSfPasAct;   // Ratio target SfPas  / actual SfPas
	double FacSfPas;      // Ratio target SfPas  / actual SfPas
	double FacLsAct;      // Ratio target LsAct  / actual LsAct
	double Tmax;          // Maximum passive stress (for safety)

	// Consistency check: vectorIndex should equal nrAdaptUpdates
	if (vectorIndex != nrAdaptUpdates)
	{
		// Error: vectorIndex not equal to nrAdaptUpdates
		cerr << "ERROR: Fiber::adapt()\n";
		cerr << "ERROR: Adaptation vector index out of bound\n";
		throw Error (ERR_OUT_OF_RANGE);
	}

	// Compute mean active stress
	SfActMean = SfActSum / nrAdaptUpdates;

	// Compute mean of active stress-weighted sarc length
	LsActMean = LsActSum / nrAdaptUpdates;

	// Compute active stress-weighted sarc length
	LsAct = LsActMean / SfActMean;

	// Compute sum of SfActCur * (Lsi - LsAct)^2
	// Compute sum of (1 - (SfPasT / SfPasTMax)) * SfActCur
	SfActLsiSum =  0.0;
	SfPasActSum =  0.0;
	for (int i = 0; i < nrAdaptUpdates; i++)
	{
		// Current values of SfAct, Lsi, SfPasT
		SfActCur  = (*SfActVector)[i];
		LsiCur    = (*LsiVector)[i];
		SfPasTCur = (*SfPasTVector)[i];

		// Compute sum of SfActCur * (Lsi - LsAct)^2
		SfActLsiSum += SfActCur * (LsiCur - LsAct)*(LsiCur - LsAct);

		// Compute sum of (1 - (SfPasT / SfPasTMax)) * SfActCur
		SfPasActSum += (1.0 - (SfPasTCur/SfPasTMax)) * SfActCur;
	}

	// Compute mean of SfActCur * (Lsi - LsAct)^2
	SfActLsiMean = SfActLsiSum / nrAdaptUpdates;

	// Compute active stress-weighted strain = stdev Ls
	DLs = 3.0 * sqrt(SfActLsiMean/SfActMean);

	// Compute mean of (1 - (SfPasT / SfPasTMax)) * SfAct
	SfPasActMean = SfPasActSum / nrAdaptUpdates;

	// Compute active stress-weighted ECM stress
	SfPasAct = 1.6 * (SfPasActMean / SfActMean);

	// Compute ratios target value / actual value
	FacStrain   = (Adapt_LsBe - Adapt_LsEe) / DLs;
	Tmax        = Adapt_SfPasMax * exp(-1.0*EAmRef); // Max pass stress, for safety
	FacSfPasM   = Tmax / sqrt(SfPasTMax*SfPasTMax + 0.01*Tmax*Tmax);
	FacLsAct    = (Adapt_LsEe + 0.6*(Adapt_LsBe - Adapt_LsEe)) / LsAct;
	FacSfPasAct = pow(SfPasAct,0.0); // 0.2

	// Clipping of factors around 1 with range +/- 0.2
	FacStrain   = exp(0.2*tanh(log(FacStrain)/0.2));
	FacSfPasM   = exp(0.2*tanh(log(FacSfPasM)/0.2));
	FacLsAct    = exp(0.2*tanh(log(FacLsAct)/0.2));
	FacSfPasAct = exp(0.2*tanh(log(FacSfPasAct)/0.2));

	// Calculate adaptation factor for sarcomere
	FacSfPas = pow(FacStrain,-0.55) * pow(FacSfPasM,0.51) * 
		       pow(FacLsAct,-4.40)  * pow(FacSfPasAct,-0.6);

	// Adapt fiber
	if (adaptSL)
	{
		// Shift active sarcomere range over passive matrix
		// Passive stress increases with same sarc length is equivalent with
		// decrease of sarcomere length with same passive stress
		// Scale parallel elastic element for all nodes
		setSfPas(SfPas * FacSfPas);

		// Determine adaptation error for passive stress
		errorSfPas = abs(log(FacSfPas));
	}

	// Return adaptation factors
	*pFacStrain   = FacStrain;
	*pFacSfPasM   = FacSfPasM;
	*pFacLsAct    = FacLsAct;
	*pFacSfPasAct = FacSfPasAct;
}


// Method to write specification to file (CircAdapt)
void Fiber::writeSpecification (ostream *file)
{
	// Write specification parameters to file
	// DEBUG TO DO: Add some explanation
	*file << "SfPas            : " << SfPas << "\t% Fiber\n";
	*file << "Adapt_LsBe       : " << Adapt_LsBe << "\t% Fiber\n";
	*file << "Adapt_LsEe       : " << Adapt_LsEe << "\t% Fiber\n";
	*file << "Adapt_SfPasMax   : " << Adapt_SfPasMax << "\t% Fiber\n";
}


// Method to read specification from file (CircAdapt)
void Fiber::readSpecification (Scanner *scanner)
{
	// Declarations
	string dummy; // Dummy string

	// Read specification parameter SfPas
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	SfPas = scanner->expectDouble();

	// Read specification parameter Adapt_LsBe
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	Adapt_LsBe = scanner->expectDouble();
	
	// Read specification parameter Adapt_LsEe
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	Adapt_LsEe = scanner->expectDouble();
	
	// Read specification parameter Adapt_SfPasMax
	dummy = scanner->expectString();
	scanner->expectSym(T_COLON);
	Adapt_SfPasMax = scanner->expectDouble();

	// Scale parallel elastic element for all nodes
	setSfPas(SfPas);
}


// Method to write information to adaptation file (CircAdapt)
void Fiber::writeAdaptationInfo (ostream *file, int *colnr)
{
	// Write adaptation information of sarcomere to file
	*file << "% " << *colnr;
	*file << ". Reference passive fiber stress (SfPas) [Pa]\n";
	(*colnr)++;
	*file << "% " << *colnr;
	*file << ". Error for passive fiber stress adaptation (errorSfPas) [-]\n";
	(*colnr)++;
}


// Method to write state to adaptation file (CircAdapt)
void Fiber::writeAdaptationState (ostream *file)
{
	// Write adaptation state of sarcomere to file
	*file << SfPas << "\t" << errorSfPas << "\t";
}
