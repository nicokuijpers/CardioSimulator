#ifndef _COMMUNICATOR_CLASS_
#define _COMMUNICATOR_CLASS_

#include <iostream>
#include <string>

/*---------------------------------------------------------------+
| Class: Communicator                                            |
| Abstract base class to perform communications between          |
| processes running on different processors.                     |
|                                                                |
| Nico Kuijpers, July 24, 2003                                   |
| Eindhoven University of Technology                             |
+---------------------------------------------------------------*/

class Tissue;

class Node;

/**
Abstract base class to perform communications between processes
running on different processors.
*/
class Communicator {

public:
    /// Constructor: initialize connections
    Communicator();

    /// Virtual destructor: terminate connections
    virtual ~Communicator();

    /// Get number of processors
    int getNrProcs() const { return nr_procs; }

    /// Get processor identification
    int getProcId() const { return procid; }

    /// Get processor identification of root processor
    int getRootId() const { return rootid; }

    /// Get number of processors in ring configuration
    int getRingSize() const { return ringsize; }

    /// Get processor identification in ring configuration
    int getRingId() const { return ringid; }

    /// Get number of processors in x-direction (torus configuration)
    int getTorusXsize() const { return torxsize; }

    /// Get number of processors in y-direction (torus configuration)
    int getTorusYsize() const { return torysize; }

    /// Get processor identification in x-direction (torus configuration)
    int getTorusXid() const { return torxid; }

    /// Get processor identification in y-direction (torus configuration)
    int getTorusYid() const { return toryid; }

    /// Get processor identification in shortest path tree
    int getTreeId() const { return treeid; }

    /// Check if processor is root processor
    bool isRoot() const { return (procid == rootid); }

    /// Enable ring configuration for communication between processors
    void enableRing();

    /// Enable torus configuration for communication between processors
    void enableTorus();

    /// Send node state to processors in ring
    void sendToRing (Node *node);

    /// Send node state to processors in torus
    void sendToTorus (Node *node);

    /// Send node state to next processor (ring configuration)
    void sendToNext (Node *node);

    /// Send node state to previous processor (ring configuration)
    void sendToPrevious (Node *node);

    /// Send node state to northern processor (torus configuration)
    void sendToNorth (Node *node);

    /// Send node state to eastern processor (torus configuration)
    void sendToEast (Node *node);

    /// Send node state to southern processor (torus configuration)
    void sendToSouth (Node *node);

    /// Send node state to western processor (torus configuration)
    void sendToWest (Node *node);

    /// Perform communication with other processes
    void communicate (Tissue *tissue, Time time);

    /// Perform communication with other processes (ring configuration)
    void communicateRing (Tissue *tissue, Time time);

    /// Perform communication with other processes (torus configuration)
    void communicateTorus (Tissue *tissue, Time time);

    /// Send integer to root processor
    void sendIntToRoot (int val);

    /// Send integer to other processor
    void sendInt (int dest, int val);

    /// Receive integer from other processor
    int receiveInt (int source);

    /// Send string to root processor
    void sendStringToRoot (const string& message);

    /// Send string to other processor
    void sendString (int dest, const string& message);

    /// Receive string from other processor
    string receiveString (int source);

    /// Abstract method to compute sum of integers
    virtual int computeSum (int val) const = 0;

    /// Abstract method to compute sum of doubles
    virtual double computeSum (double val) const = 0;

    /// Abstract method to compute maximum of integers
    virtual int computeMax (int val) const = 0;

    /// Abstract method to compute maximum of doubles
    virtual double computeMax (double val) const = 0;

protected:
    // Default initialization
    void initialize();

    // Number of processors
    int nr_procs;

    // Processor identification
    int procid;

    // Processor identification of root processor
    int rootid;

    // Number of processors in ring configuration
    int ringsize;

    // Processor identification in ring configuration
    int ringid;

    // Number of processors in torus configuration
    int torxsize;
    int torysize;

    // Processor identification in torus configuration
    int torxid;
    int toryid;

    // Processor identification in shortest path tree
    int treeid;

    // Enable ring configuration for communication with other processors
    bool enable_ring;

    // Enable torus configuration for communication with other processors
    bool enable_torus;

    // Channels to send messages to other processors
    int to_root;
    int to_next;
    int to_prev;
    int to_north;
    int to_east;
    int to_south;
    int to_west;

    // Channels to receive messages from other processors
    int from_root;
    int from_next;
    int from_prev;
    int from_north;
    int from_east;
    int from_south;
    int from_west;

    // Indices in data to be sent to other processors
    int to_next_index;
    int to_prev_index;
    int to_north_index;
    int to_east_index;
    int to_south_index;
    int to_west_index;

    // Data to be sent to other processors
    NodeState to_next_data[MAXMESSAGELENGTH];
    NodeState to_prev_data[MAXMESSAGELENGTH];
    NodeState to_north_data[MAXMESSAGELENGTH];
    NodeState to_east_data[MAXMESSAGELENGTH];
    NodeState to_south_data[MAXMESSAGELENGTH];
    NodeState to_west_data[MAXMESSAGELENGTH];

    // Data to be received from other processors
    NodeState from_next_data[MAXMESSAGELENGTH];
    NodeState from_prev_data[MAXMESSAGELENGTH];
    NodeState from_north_data[MAXMESSAGELENGTH];
    NodeState from_east_data[MAXMESSAGELENGTH];
    NodeState from_south_data[MAXMESSAGELENGTH];
    NodeState from_west_data[MAXMESSAGELENGTH];

private:
    // Abstract method to establish connections
    virtual void establishConnections() = 0;

    // Abstract method to terminate connections
    virtual void terminateConnections() = 0;

    // Abstract method to synchronize communication
    virtual void synchronize() = 0;

    // Abstract method to send message to other processor
    virtual void send (int dest, int outlen, void *outbuf) = 0;

    // Abstract method to receive message from other processor
    virtual void receive (int source, int *inlen, void *inbuf) = 0;

    // Abstract method to send and receive message from other processors
    virtual void sendreceive (int dest, int outlen, void *outbuf,
                              int source, int *inlen, void *inbuf) = 0;
};

#endif
