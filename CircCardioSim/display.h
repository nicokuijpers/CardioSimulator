#ifndef _DISPLAY_CLASS_
#define _DISPLAY_CLASS_

#include <iostream>
// #include <string>
#include <string.h>
#include "settings.h"

// WINDOWS: TO DO: MAKE THIS CLASS ABSTRACT

/*---------------------------------------------------------------+
| Class: Display                                                 |
| Independent base class to generate 2D display on screen.       |
|                                                                |
| Nico Kuijpers, June 19, 2008                                   |
| Maastricht University                                          |
+---------------------------------------------------------------*/


/**
Independent base class to generate 2D display on screen.
*/
class Display {

public:
    /// Constructor: use default display size
    Display ();

    /// Constructor: set width and height for display
    Display (int width, int height);

    /// Virtual destructor
    virtual ~Display ();

    /// Get display width
    int getWidth() { return display_width; }

    /// Get display height
    int getHeight() { return display_height; }

    /// Method to compute color within color range
    int colorMap (double val, double minval, double maxval);

    /// Virtual method to show color map
    virtual void showColorMap (int bx, int by, int bw, int bh);

    /// Virtual method to show integer value at certain position
    virtual void showValue (int val, int posx, int posy);

    /// Virtual method to draw line in display
    virtual void drawLine (int x0, int y0, int x1, int y1, int color);

    /// Virtual method to draw box in display
    virtual void drawBox (int bx, int by, int bw, int bh, int color, bool fill);

    /// Virtual method to draw circle in display
    virtual void drawCircle (int posx, int posy, int radius, int color, bool fill);

    /// Virtual method to save box within display to file
    virtual void saveBox (int bx, int by, int bw, int bh, string filename);

    /// Virtual method to obtain mouse input from display
    virtual void mouseInput (bool *leftpressed, bool *rightpressed, int *x, int *y);

    /// Virtual method to interactively draw rectangle on display
    virtual void mouseInputRectangle (int *x0, int *y0, int *x1, int *y1);

private:
    /// Virtual method to define color map
    virtual void defineColorMap ();

    // Width and height of display
    int display_width;
    int display_height;

    // Booleans to represent mouse button state
    bool mouse_left_pressed;  // TRUE if left mouse button pressed
    bool mouse_right_pressed; // TRUE if right mouse button pressed
};

#endif
