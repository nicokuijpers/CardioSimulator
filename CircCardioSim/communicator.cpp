#include <string>
#include <vector>
#include "settings.h"
#include "error.h"
#include "tissue.h"
#include "communicator.h"


/*---------------------------------------------------------------+
| Class: Communicator                                            |
| Abstract base class to perform communications between          |
| processes running on different processors.                     |
|                                                                |
| Nico Kuijpers, July 24, 2003                                   |
| Eindhoven University of Technology                             |
+---------------------------------------------------------------*/


// Constructor: initialize connections
Communicator::Communicator()
{
    // Default initialization
    initialize();
}


// Protected method for default initialization
// This method should be called by constructors only
void Communicator::initialize()
{
    // Initialize number of processors
    nr_procs = 1;

    // Initialize processor identification
    procid = 0;

    // Initialize processor identification of root processor
    rootid = ROOTID;

    // Initialize number of processors in ring configuration
    ringsize = nr_procs;

    // Initialize processor identification in ring configuration
    ringid = procid;

    // Initialize number of processors in torus configuration
    torxsize = 1;
    torysize = 1;

    // Initialize processor identification in torus configuration
    torxid = 0;
    toryid = 0;

    // Initialize processor identification in shortest path tree
    treeid = 0;
    
    // Initialize channels to send messages to other processors
    to_root  = NOTDEFINED;
    to_next  = NOTDEFINED;
    to_prev  = NOTDEFINED;
    to_north = NOTDEFINED;
    to_east  = NOTDEFINED;
    to_south = NOTDEFINED;
    to_west  = NOTDEFINED;

    // Initialize channels to receive messages from other processors
    from_root  = NOTDEFINED;
    from_next  = NOTDEFINED;
    from_prev  = NOTDEFINED;
    from_north = NOTDEFINED;
    from_east  = NOTDEFINED;
    from_south = NOTDEFINED;
    from_west  = NOTDEFINED;

    // Initialize indices in data to be sent to other processors
    to_next_index  = 0;
    to_prev_index  = 0;
    to_north_index = 0;
    to_east_index  = 0;
    to_south_index = 0;
    to_west_index  = 0;

    // Ring configuration for communication not enabled
    enable_ring = false;

    // Torus configuration for communication not enabled
    enable_torus = false;
}


// Destructor
Communicator::~Communicator()
{
    // Nothing
}


// Method to enable ring configuration for communication between procs
void Communicator::enableRing()
{
    // Enable ring configuration
    enable_ring = true;
}


// Method to enable torus configuration for communication between procs
void Communicator::enableTorus()
{
    // Enable torus configuration
    enable_torus = true;
}


// Method to send node state to processors in ring
void Communicator::sendToRing (Node *node)
{
    // Check if next processor in ring is subscribed to this node
    if (node->isSubscribed(NEXTPROC))
    {
        // Send node state to next processor in ring
        sendToNext(node);
    }

    // Check if previous processor in ring is subscribed to this node
    if (node->isSubscribed(PREVPROC))
    {
        // Send node state to previous processor in ring
        sendToPrevious(node);
    }
}


// Method to send node state to processors in torus
void Communicator::sendToTorus (Node *node)
{
    // Check if northern processor in torus is subscribed to this node
    if (node->isSubscribed(NORTHPROC))
    {
        // Send node state to northern processor in torus
        sendToNorth(node);
    }

    // Check if eastern processor in torus is subscribed to this node
    if (node->isSubscribed(EASTPROC))
    {
        // Send node state to eastern processor in torus
        sendToEast(node);
    }

    // Check if southern processor in torus is subscribed to this node
    if (node->isSubscribed(SOUTHPROC))
    {
        // Send node state to southern processor in torus
        sendToSouth(node);
    }

    // Check if western processor in torus is subscribed to this node
    if (node->isSubscribed(WESTPROC))
    {
        // Send node state to southern processor in torus
        sendToWest(node);
    }
}


// Method to send node state to next processor (ring configuration)
void Communicator::sendToNext (Node *node)
{
    // Check maximum allowed message length
    if (to_next_index < MAXMESSAGELENGTH)
    {
         // Store data to be sent to next processor in ring
         to_next_data[to_next_index].id    = node->getId();
         to_next_data[to_next_index].layer = node->getLayer();
         to_next_data[to_next_index].level = node->getLevel();
         to_next_data[to_next_index].vmem  = node->getMemPotential();
         to_next_data[to_next_index].vint  = node->getIntPotential();
         to_next_data[to_next_index].vext  = node->getExtPotential();
         to_next_data[to_next_index].acc   = node->getAccuracy();
         to_next_index++;
    }
    else
    {
         // Print warning message
         cerr << "WARNING: Maximum message length reached (to next)!\n";
    }
}


// Method to send node state to previous processor (ring configuration)
void Communicator::sendToPrevious (Node *node)
{
    // Check maximum allowed message length
    if (to_prev_index < MAXMESSAGELENGTH)
    {
        // Store data to be sent to previous processor in ring
        to_prev_data[to_prev_index].id    = node->getId();
        to_prev_data[to_prev_index].layer = node->getLayer();
        to_prev_data[to_prev_index].level = node->getLevel();
        to_prev_data[to_prev_index].vmem  = node->getMemPotential();
        to_prev_data[to_prev_index].vint  = node->getIntPotential();
        to_prev_data[to_prev_index].vext  = node->getExtPotential();
        to_prev_data[to_prev_index].acc   = node->getAccuracy();
        to_prev_index++;
    }
    else
    {
         // Print warning message
         cerr << "WARNING: Maximum message length reached (to previous)!\n";
    }
}


// Method to send node state to northern processor (torus configuration)
void Communicator::sendToNorth (Node *node)
{
    // Check maximum allowed message length
    if (to_north_index < MAXMESSAGELENGTH)
    {
        // Store data to be sent to northern processor in torus
        to_north_data[to_north_index].id    = node->getId();
        to_north_data[to_north_index].layer = node->getLayer();
        to_north_data[to_north_index].level = node->getLevel();
        to_north_data[to_north_index].vmem  = node->getMemPotential();
        to_north_data[to_north_index].vint  = node->getIntPotential();
        to_north_data[to_north_index].vext  = node->getExtPotential();
        to_north_data[to_north_index].acc   = node->getAccuracy();
        to_north_index++;
    }
    else
    {
         // Print warning message
         cerr << "WARNING: Maximum message length reached (to north)!\n";
    }
}


// Method to send node state to eastern processor (torus configuration)
void Communicator::sendToEast (Node *node)
{
    // Check maximum allowed message length
    if (to_east_index < MAXMESSAGELENGTH)
    {
        // Store data to be sent to eastern processor in torus
        to_east_data[to_east_index].id    = node->getId();
        to_east_data[to_east_index].layer = node->getLayer();
        to_east_data[to_east_index].level = node->getLevel();
        to_east_data[to_east_index].vmem  = node->getMemPotential();
        to_east_data[to_east_index].vint  = node->getIntPotential();
        to_east_data[to_east_index].vext  = node->getExtPotential();
        to_east_data[to_east_index].acc   = node->getAccuracy();
        to_east_index++;
    }
    else
    {
         // Print warning message
         cerr << "WARNING: Maximum message length reached (to east)!\n";
    }
}


// Method to send node state to southern processor (torus configuration)
void Communicator::sendToSouth (Node *node)
{
    // Check maximum allowed message length
    if (to_south_index < MAXMESSAGELENGTH)
    {
        // Store data to be sent to eastern processor in torus
        to_south_data[to_south_index].id    = node->getId();
        to_south_data[to_south_index].layer = node->getLayer();
        to_south_data[to_south_index].level = node->getLevel();
        to_south_data[to_south_index].vmem  = node->getMemPotential();
        to_south_data[to_south_index].vint  = node->getIntPotential();
        to_south_data[to_south_index].vext  = node->getExtPotential();
        to_south_data[to_south_index].acc   = node->getAccuracy();
        to_south_index++;
    }
    else
    {
         // Print warning message
         cerr << "WARNING: Maximum message length reached (to south)!\n";
    }
}


// Method to send node state to western processor (torus configuration)
void Communicator::sendToWest (Node *node)
{
    // Check maximum allowed message length
    if (to_west_index < MAXMESSAGELENGTH)
    {
        // Store data to be sent to eastern processor in torus
        to_west_data[to_west_index].id    = node->getId();
        to_west_data[to_west_index].layer = node->getLayer();
        to_west_data[to_west_index].level = node->getLevel();
        to_west_data[to_west_index].vmem  = node->getMemPotential();
        to_west_data[to_west_index].vint  = node->getIntPotential();
        to_west_data[to_west_index].vext  = node->getExtPotential();
        to_west_data[to_west_index].acc   = node->getAccuracy();
        to_west_index++;
    }
    else
    {
         // Print warning message
         cerr << "WARNING: Maximum message length reached (to west)!\n";
    }
}


// Method to perform communication with other processes
void Communicator::communicate (Tissue *tissue, Time time)
{
    // Consistency check
    if (!enable_ring && !enable_torus)
    {
        // Print warning message
        cout << "WARNING: No communication enabled!\n";
        cerr << "WARNING: No communication enabled!\n";
    }
 
    // Check whether ring configuration is enabled
    if (enable_ring)
    {
        // Perform communication using ring configuration
        communicateRing(tissue,time);
    }

    // Check whether torus configuration is enabled
    if (enable_torus)
    {
        // Perform communication using torus configuration
        communicateTorus(tissue,time);
    }
}


// Method to perform communication with other processes (ring configuration)
void Communicator::communicateRing (Tissue *tissue, Time time)
{
    // Declarations
    int   outlen_next;  // Length of outgoing message to next processor
    int   inlen_next;   // Length of incoming message from next processor
    int   outlen_prev;  // Length of outgoing message to previous  processor
    int   inlen_prev;   // Length of incoming message from previous processor
    int   nr_received;  // Number of node state updates received
    Node *node;         // Pointer to node

    // Send to next processor and receive from previous processor
    outlen_next = to_next_index * sizeof(NodeState);
    sendreceive(to_next, outlen_next, &to_next_data,
                from_prev, &inlen_prev, &from_prev_data);

    // Send to previous processor and receive from next processor
    outlen_prev = to_prev_index * sizeof(NodeState);
    sendreceive(to_prev, outlen_prev, &to_prev_data,
                from_next, &inlen_next, &from_next_data);

    // Update state of nodes received from previous processor
    nr_received = inlen_prev / sizeof(NodeState);
    for (int i = 0; i < nr_received; i++)
    {
        // Recover pointer to node
        node = tissue->getNode(from_prev_data[i].id,
               from_prev_data[i].layer,from_prev_data[i].level);
        if (node != NULL)
        {
            // Update state of node
            node->setPotentials(from_prev_data[i].vmem,
                                from_prev_data[i].vint,
                                from_prev_data[i].vext);
            node->setAccuracy(from_prev_data[i].acc,time);
        }
        else
        {
            // Generate warning message
            cerr << "WARNING: Processor " << procid << ": ";
            cerr << "Cannot recover node " << from_prev_data[i].id;
            cerr << " at level " << from_prev_data[i].level << "\n";
        }
    }

    // Update state of nodes received from next processor
    nr_received = inlen_next / sizeof(NodeState);
    for (int i = 0; i < nr_received; i++)
    {
        // Recover pointer to node
        node = tissue->getNode(from_next_data[i].id,
               from_next_data[i].layer,from_next_data[i].level);
        if (node != NULL)
        {
            // Update state of node
            node->setPotentials(from_next_data[i].vmem,
                                from_next_data[i].vint,
                                from_next_data[i].vext);
            node->setAccuracy(from_next_data[i].acc,time);
        }
        else
        {
            // Generate warning message
            cerr << "WARNING: Processor " << procid << ": ";
            cerr << "Cannot recover node " << from_next_data[i].id;
            cerr << " at level " << from_next_data[i].level << "\n";
        }
    }

    // Reset indices in data to be sent to other processors in ring
    to_next_index = 0;
    to_prev_index = 0;
}


// Method to perform communication with other processes (torus configuration)
void Communicator::communicateTorus (Tissue *tissue, Time time)
{
    // Declarations
    int   outlen_north; // Length of outgoing message to northern processor
    int   inlen_north;  // Length of incoming message from northern processor
    int   outlen_east;  // Length of outgoing message to eastern processor
    int   inlen_east;   // Length of incoming message from eastern processor
    int   outlen_south; // Length of outgoing message to southern processor
    int   inlen_south;  // Length of incoming message from southern processor
    int   outlen_west;  // Length of outgoing message to western processor
    int   inlen_west;   // Length of incoming message from western processor
    int   nr_received;  // Number of node state updates received
    Node *node;         // Pointer to node

    // Send to northern processor and receive from southern processor
    outlen_north = to_north_index * sizeof(NodeState);
    sendreceive(to_north, outlen_north, &to_north_data,
                from_south, &inlen_south, &from_south_data);

    // Synchronize communication
    // synchronize();

    // Send to southern processor and receive from northern processor
    outlen_south = to_south_index * sizeof(NodeState);
    sendreceive(to_south, outlen_south, &to_south_data,
                from_north, &inlen_north, &from_north_data);

    // Update state of nodes received from northern processor
    nr_received = inlen_north / sizeof(NodeState);
    for (int i = 0; i < nr_received; i++)
    {
        // Recover pointer to node
        node = tissue->getNode(from_north_data[i].id,
               from_north_data[i].layer,from_north_data[i].level);
        if (node != NULL)
        {
            // Update state of node
            node->setPotentials(from_north_data[i].vmem,
                                from_north_data[i].vint,
                                from_north_data[i].vext);
            node->setAccuracy(from_north_data[i].acc,time);
        }
        else
        {
            // Generate warning message
            cerr << "WARNING: Processor " << procid << ": ";
            cerr << "Cannot recover node " << from_north_data[i].id;
            cerr << " at level " << from_north_data[i].level << "\n";
        }

        // Perform communication in north-east direction
        if (node != NULL && node->isSubscribed(EASTPROC))
        {
            // Send node state to eastern processor
            sendToEast(node);
        }

        // Perform communication in north-west direction
        if (node != NULL && node->isSubscribed(WESTPROC))
        {
            // Send node state to western processor
            sendToWest(node);
        }
    }

    // Update state of nodes received from southern processor
    nr_received = inlen_south / sizeof(NodeState);
    for (int i = 0; i < nr_received; i++)
    {
        // Recover pointer to node
        node = tissue->getNode(from_south_data[i].id,
               from_south_data[i].layer,from_south_data[i].level);
        if (node != NULL)
        {
            // Update state of node
            node->setPotentials(from_south_data[i].vmem,
                                from_south_data[i].vint,
                                from_south_data[i].vext);
            node->setAccuracy(from_south_data[i].acc,time);
        }
        else
        {
            // Generate warning message
            cerr << "WARNING: Processor " << procid << ": ";
            cerr << "Cannot recover node " << from_south_data[i].id;
            cerr << " at level " << from_south_data[i].level << "\n";
        }

        // Perform communication in south-east direction
        if (node != NULL && node->isSubscribed(EASTPROC))
        {
            // Send node state to eastern processor
            sendToEast(node);
        }

        // Perform communication in south-west direction
        if (node != NULL && node->isSubscribed(WESTPROC))
        {
            // Send node state to western processor
            sendToWest(node);
        }
    }

    // Synchronize communication
    // synchronize();

    // Send to eastern processor and receive from western processor
    outlen_east = to_east_index * sizeof(NodeState);
    sendreceive(to_east, outlen_east, &to_east_data,
                from_west, &inlen_west, &from_west_data);

    // Synchronize communication
    // synchronize();

    // Send to western processor and receive from eastern processor
    outlen_west = to_west_index * sizeof(NodeState);
    sendreceive(to_west, outlen_west, &to_west_data,
                from_east, &inlen_east, &from_east_data);

    // Synchronize communication
    // synchronize();

    // Update state of nodes received from eastern processor
    nr_received = inlen_east / sizeof(NodeState);
    for (int i = 0; i < nr_received; i++)
    {
        // Recover pointer to node
        node = tissue->getNode(from_east_data[i].id,
               from_east_data[i].layer,from_east_data[i].level);
        if (node != NULL)
        {
            // Update state of node
            node->setPotentials(from_east_data[i].vmem,
                                from_east_data[i].vint,
                                from_east_data[i].vext);
            node->setAccuracy(from_east_data[i].acc,time);
        }
        else
        {
            // Generate warning message
            cerr << "WARNING: Processor " << procid << ": ";
            cerr << "Cannot recover node " << from_east_data[i].id;
            cerr << " at level " << from_east_data[i].level << "\n";
        }
    }

    // Update state of nodes received from western processor
    nr_received = inlen_west / sizeof(NodeState);
    for (int i = 0; i < nr_received; i++)
    {
        // Recover pointer to node
        node = tissue->getNode(from_west_data[i].id,
               from_west_data[i].layer,from_west_data[i].level);
        if (node != NULL)
        {
            // Update state of node
            node->setPotentials(from_west_data[i].vmem,
                                from_west_data[i].vint,
                                from_west_data[i].vext);
            node->setAccuracy(from_west_data[i].acc,time);
        }
        else
        {
            // Generate warning message
            cerr << "WARNING: Processor " << procid << ": ";
            cerr << "Cannot recover node " << from_west_data[i].id;
            cerr << " at level " << from_west_data[i].level << "\n";
        }
    }

    // Reset indices in data to be sent to other processors in torus
    to_north_index = 0;
    to_east_index  = 0;
    to_south_index = 0;
    to_west_index  = 0;
}


// Method to send integer to root processor
void Communicator::sendIntToRoot (int val)
{
    // Send integer to root processor
    send (to_root, sizeof(int), &val);
}


// Method to send integer to other processor
void Communicator::sendInt (int dest, int val)
{
    // Send integer to other processor
    send (dest, sizeof(int), &val);
}


// Method to receive integer from other processor
int Communicator::receiveInt (int source)
{
    // Declarations
    int length, val;

    // Receive integer from other processor
    receive (source, &length, &val);

    // Return received value
    return (val);
}


// Method to send string to root processor
void Communicator::sendStringToRoot (const string& message)
{
    // Send length of string to root processor
    int length = message.length();
    send (to_root, sizeof(int), &length);

    // Send contents of string to root processor
    char *ptr = (char *) message.data();
    while (length > 0)
    {
        if (length > MAX_RCV)
        {
            // Send MAX_RCV bytes to root processor
            send (to_root, MAX_RCV, ptr);
            length -= MAX_RCV;
            ptr += MAX_RCV;
        }
        else
        {
            // Send remaining bytes to root processor
            send (to_root, length, ptr);
            length = 0;
        }
    }
}


// Method to send string to other processor
void Communicator::sendString (int dest, const string& message)
{
    // Send length of string to other processor
    int length = message.length();
    send (dest, sizeof(int), &length);

    // Send contents of string to other processor
    char *ptr = (char *) message.data();
    while (length > 0)
    {
        if (length > MAX_RCV)
        {
            // Send MAX_RCV bytes to other processor
            send (dest, MAX_RCV, ptr);
            length -= MAX_RCV;
            ptr += MAX_RCV;
        }
        else
        {
            // Send remaining bytes to other processor
            send (dest, length, ptr);
            length = 0;
        }
    }
}


// Method to receive string from other processor
string Communicator::receiveString (int source)
{
    // Declarations
    int messagelength, length;

    // Receive length of string from other processor
    receive (source, &messagelength, &length);

    // Create string to store message
    string message(length,'a');

    // Receive contents of string from other processor
    char *ptr = (char *) message.data();
    while (length > 0)
    {
        // Receive at most MAX_RCV bytes from other processor
        receive (source, &messagelength, ptr);
        length -= messagelength;
        ptr += messagelength;
    }

    // Return received string
    return (message);
}
