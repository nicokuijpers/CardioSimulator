#include <iostream>
#include <string>
#include <cmath>
//#include "ecl.h"
#include "settings.h"
#include "defs.h"
#include "error.h"
#include "display.h"

/*---------------------------------------------------------------+
| Class: Display                                                 |
| Independent base class to generate 2D display on screen.       |
|                                                                |
| Nico Kuijpers, June 19, 2008                                   |
| Maastricht University                                          |
+---------------------------------------------------------------*/


// Constructor
Display::Display () {
    Display (500,500);
}


// Constructor: open graphics window
Display::Display (int width, int height) {
    /*-----------------------------------------------------+
    | Open graphics window on screen and define color map. |
    +-----------------------------------------------------*/

    // Consistency checks
    if (width < 0 || height < 0) throw Error(ERR_PARAMETER);

    // Initialize display variables
    display_width  = width;
    display_height = height;

    // Initialize booleans to represent mouse button state
    mouse_left_pressed  = false;  // TRUE if left mouse button pressed
    mouse_right_pressed = false;  // TRUE if right mouse button pressed

    // Define color table
    defineColorMap();
}


// Destructor: close graphics window
Display::~Display () {
    // Nothing
}


// Method to define color table
void Display::defineColorMap() {
    /*---------------------------------------------------------+
    | Define color look-up table.                              |
    | Define colors 0 through 252 as:                          |
    |   blue --> cyan --> green --> yellow --> red.            |
    | Define colors 253, 254 and 255 as black, white, magenta. |
    *---------------------------------------------------------*/

	// WINDOWS: TO DO: TO BE IMPLEMENTED BY DERIVED CLASSES ONLY
    // DEBUG: Print warning message
    cerr << "WARNING: ";
    cerr << "Method defineColorMap() not implemented for base class Display!\n";
}


// Method to compute color within color range
int Display::colorMap (double val, double minval, double maxval) {
    /*------------------------------------------------------------------+
    | Compute color in the range BLUE (0) through RED (252) for double  |
    | val lying in the range defined by minimum value and maximum value.|
    | The minimum value is mapped to BLUE (0) and the maximum value is  |
    | mapped to RED (252). The computed color number is returned.       |
    +------------------------------------------------------------------*/
    int color;

    // Compute color
    color = (int) (((val-minval)/(maxval-minval))*(RED-BLUE));
    if (color < BLUE) color = BLUE;
    else if (color > RED) color = RED;

    // Integer color lies in the range [BLUE .. RED]
    return (color);
}


// Method to show color map
void Display::showColorMap (int bx, int by, int bw, int bh) {
    /*-------------------------------------------------------------------+
    | Draw box defined by upper left corner (bx,by), width bw and height |
    | bh. The box is filled using colors 0 through 250 of the color table|
    | as defined by private method defineColorMap.                       |
    +-------------------------------------------------------------------*/

    /*--------------
	int y, color;
	---------------*/

    // Consistency checks
    if (bw < 0 || bh < 0) throw Error(ERR_FUNCERROR);
    if (bx < 0 || bx + bw > display_width) throw Error(ERR_OUT_OF_DISPLAY);
    if (by < 0 || by + bh > display_height) throw Error(ERR_OUT_OF_DISPLAY);

	// WINDOWS: TO DO: TO BE IMPLEMENTED
    // DEBUG: Print warning message
    cerr << "WARNING: ";
    cerr << "Method showColorMap() not implemented for base class Display!\n";

	/*-------------------------------------------------------------
    // Display window if iconfied
    ECL_Display ();

    // Refresh window
    ECL_Probe ();

    // Define drawing mode
    ECL_Setmode (ECL_COPY);

    // Draw color range within box defined by (bx,by,bw,bh)
    color = 0;
    for (y = by+bh-1; y >= by; y--) {
        // Select foreground color
        ECL_Setfgcolor (color);
  
        // Draw line
        ECL_Drawline (bx,y,bx+bw,y);

        // Update color number
        if (color < 250) color++;
        else color = 0;
    }
	-------------------------------------------------*/
}


// Method to show integer value at certain position
void Display::showValue (int val, int posx, int posy) {
    /*----------------------------------------------------+
    | Print value within display on position (posx,posy). |
    +----------------------------------------------------*/

	/*----------------------
    char message[MAXNAMLEN];
	------------------------*/

    // Consistency checks
    if (posx < 0 || posy < 0) throw Error(ERR_OUT_OF_DISPLAY);
    if (posx >= display_width || posy >= display_height) {
        throw Error(ERR_OUT_OF_DISPLAY);
    }

	// WINDOWS: TO DO: TO BE IMPLEMENTED
    // DEBUG: Print warning message
    cerr << "WARNING: ";
    cerr << "Method showColorMap() not implemented for base class Display!\n";

	/*---------------------------------------------
    // Display window if iconfied
    ECL_Display ();

    // Refresh window
    ECL_Probe ();

    // Define drawing mode
    ECL_Setmode (ECL_COPY);

    // Draw white filled box
    ECL_Setfgcolor (WHITE);
    ECL_Drawrect (posx,posy,posx+20,posy+7,TRUE);

    // Display value as text
    sprintf (message,"%d",val);
    ECL_Setfgcolor (BLACK);
    ECL_Text (posx,posy,message);
	-----------------------------------------------*/
}


// Method to draw line in display
void Display::drawLine (int x0, int y0, int x1, int y1, int color) {
    /*-------------------------------------------------------------+
    | Draw line between the points defined by (x0,y0) and (x1,y1). |
    | The color of the line is defined by color.                   |
    +-------------------------------------------------------------*/

    // Consistency checks
    if (x0 < 0 || y0 < 0 || x1 < 0 || y1 < 0) throw Error(ERR_FUNCERROR);
    if (x0 > display_width || x1 > display_width) {
        throw Error(ERR_OUT_OF_DISPLAY);
    }
    if (y0 > display_height || y1 > display_height) {
        throw Error(ERR_OUT_OF_DISPLAY);
    }
    if (color < 0 || color > 255) throw Error(ERR_FUNCERROR);

	/*---------------------------------
    // Display window if iconfied
    ECL_Display ();

    // Refresh window
    ECL_Probe ();

    // Define drawing mode
    ECL_Setmode (ECL_COPY);

    // Set foreground color
    ECL_Setfgcolor (color);

    // Draw line
    ECL_Drawline (x0,y0,x1,y1);
	-----------------------------------*/
}


// Method to draw box in display
void Display::drawBox (int bx, int by, int bw, int bh, int color, bool fill) {
    /*-------------------------------------------------------------------+
    | Draw box defined by upper left corner (bx,by), width bw and height |
    | bh. The color of the box is defined by color. The box will be      |
    | filled when boolean fill is TRUE.                                  |
    |                                                                    |
    | For filled rectangles the width and height is exactly the number   |
    | of pixels as defined by input parameters bw and bh.                |
    | For non-filled rectangles both width and height are one pixel      |
    | larger than defined by input parameters bw and bh.                 |
    |                                                                    |
    | Nico Kuijpers, July 30, 2002                                       |
    +-------------------------------------------------------------------*/

    // Consistency checks
    if (bw < 0 || bh < 0) throw Error(ERR_FUNCERROR);
    if (bx < 0 || bx + bw > display_width) throw Error(ERR_OUT_OF_DISPLAY);
    if (by < 0 || by + bh > display_height) throw Error(ERR_OUT_OF_DISPLAY);
    if (color < 0 || color > 255) throw Error(ERR_FUNCERROR);

	/*-----------------------------------
    // Display window if iconfied
    ECL_Display ();

    // Refresh window
    ECL_Probe ();

    // Define drawing mode
    ECL_Setmode (ECL_COPY);

    // Set foreground color
    ECL_Setfgcolor (color);

    // Draw box
    if (fill) {
        // Draw filled rectangle: width and height as defined by bw and bh
        ECL_Drawrect (bx,by,bw-1,bh-1,true);
    }
    else {
        // Draw non-filled rectangle: width and height are one pixel larger
        // than defined by bw and bh
        ECL_Drawrect (bx,by,bw,bh,false);
    }
	------------------------------------*/
}


// Method to draw circle in display
void Display::drawCircle (int posx, int posy, int radius, int color, bool fill) {
    /*-----------------------------------------------------------------+
    | Draw circle defined by position (posx,posy) and radius.          |
    | The color of the circle is defined by color. The circle will be  |
    | filled when boolean fill is TRUE.                                |
    +-----------------------------------------------------------------*/

    // Consistency checks
    if (radius < 0) throw Error(ERR_FUNCERROR);
    if (posx-radius < 0 || posx+radius > display_width) {
        throw Error(ERR_OUT_OF_DISPLAY);
    }
    if (posy-radius < 0 || posy+radius > display_height) {
        throw Error(ERR_OUT_OF_DISPLAY);
    }
    if (color < 0 || color > 255) throw Error(ERR_FUNCERROR);

	/*-----------------------------------------
    // Display window if iconfied
    ECL_Display ();

    // Refresh window
    ECL_Probe ();

    // Define drawing mode
    ECL_Setmode (ECL_COPY);

    // Set foreground color
    ECL_Setfgcolor (color);

    // Draw box
    ECL_Drawcircle (posx,posy,radius,fill);
	------------------------------------------*/
}


// Method to save box within display to file
void Display::saveBox (int bx, int by, int bw, int bh, string filename) {
    /*----------------------------------------------------------------+
    | Save box in display defined by upper left corner (bx,by), width |
    | bw and height bh as SUN raster file and GIF file.               |
    | Saving box as SUN raster file is left out (NK, 18-12-2000).     |
    +----------------------------------------------------------------*/

	/*----------------------------------------------------------
    char rasname[MAXNAMLEN];  // Name for SUN raster file
    char gifname[MAXNAMLEN];  // Name for GIF file
	------------------------------------------------------------*/

    // Consistency checks
    if (bw < 0 || bh < 0) throw Error(ERR_FUNCERROR);
    if (bx < 0 || bx + bw > display_width) throw Error(ERR_OUT_OF_DISPLAY);
    if (by < 0 || by + bh > display_height) throw Error(ERR_OUT_OF_DISPLAY);

	/*--------------------------------------------
    // Display window if iconfied
    ECL_Display ();

    // Refresh window
    ECL_Probe ();

    // Create name strings for output files
    strcpy (rasname,filename.c_str());
    strcpy (gifname,filename.c_str());

    // Append .ras if not appended
    if (strstr(rasname,RASEXT) == NULL) strcat(rasname,RASEXT);

    // Append .gif if not appended
    if (strstr(gifname,GIFEXT) == NULL) strcat(gifname,GIFEXT);

    // Save box as Sun raster file
    // LEAVE OUT. NK 25 August 2000
    // ECL_Dump (ECL_SUNRAS,bx,by,bw,bh,rasname);

    // Save box as GIF file
    ECL_Dump (ECL_GIF,bx,by,bw,bh,gifname);
	-----------------------------------------*/
}


// Method to obtain mouse input from display
void Display::mouseInput ( 
    bool *leftpressed,  // O State of left mouse button (pressed or released)
    bool *rightpressed, // O State of right mouse button (pressed or released)
    int  *x,            // O X-coordinate from mouse input
    int  *y             // O Y-coordinate from mouse input
) {
    /*-------------------------------------------------------------------+
    | Get state and coordinates from mouse input.                        |
    | leftpressed = TRUE when left mouse button is pressed, else FALSE.  |
    | rightpressed = TRUE when right mouse button is pressed, else FALSE.|
    | Function call will not return before mouse input.                  |
    +-------------------------------------------------------------------*/

	/*-----------------------------------
    ECL_Event event;

    // Display window if iconfied
    ECL_Display ();

    // Refresh window
    ECL_Probe ();

    // Wait till user moves mouse or presses/releases mouse button
    ECL_Seteventmask (ECL_BPRESS | ECL_BRELEASE | ECL_MNOTIFY);
    ECL_Nextevent (&event);

    // Check whether left mouse button is pressed
    if (event.t == ECL_BPRESS && event.val == 1) mouse_left_pressed = true;

    // Check whether left mouse button is released
    if (event.t == ECL_BRELEASE && event.val == 1) mouse_left_pressed = false;

    // Check whether right mouse button is pressed
    if (event.t == ECL_BPRESS && event.val == 3) mouse_right_pressed = true;

    // Check whether right mouse button is released
    if (event.t == ECL_BRELEASE && event.val == 3) mouse_right_pressed = false;
      
    // Pass state of mouse buttons and mouse coordinates
    *leftpressed  = mouse_left_pressed;
    *rightpressed = mouse_right_pressed;
    *x = event.x;
    *y = event.y;
	---------------------------------------------------*/
}
      

// Method to interactively draw rectangle on display
void Display::mouseInputRectangle (
    int *x0,  
    int *y0,      // O Coordinates of upper left corner
    int *x1,
    int *y1       // O Coordinates of lower right corner
) {
    /*-------------------------------------------------------------------+
    | Get the coordinates of a rectangle from mouse input.               |
    | Function call will not return before mouse input.                  |
    +-------------------------------------------------------------------*/

	/*----------------------------------------------------------------
    ECL_Event event;
    int       x,y,nx,ny;

    // Display window if iconfied
    ECL_Display ();

    // Refresh window
    ECL_Probe ();

    // Wait till user presses mouse button
    ECL_Seteventmask (ECL_BPRESS);
    ECL_Nextevent (&event);

    // Next event when user moves mouse or presses mouse button
    ECL_Seteventmask (ECL_BPRESS | ECL_MNOTIFY);

    // Define drawing mode
    ECL_Setmode (ECL_XOR);

    // Initialize rectangle coordinates
    x = event.x;
    y = event.y;
    nx = x;
    ny = y;

    // Draw initial rectangle
    drawRectangle (x, y, nx, ny);

    do {
        ECL_Nextevent (&event);        // Wait for next event
        drawRectangle (x, y, nx, ny);  // Remove old rectangle
        nx = event.x;
        ny = event.y;                  // New coordinates
        drawRectangle (x, y, nx, ny);  // Draw new rectangle
    } while (event.t != ECL_BPRESS);

    // Next event when user presses mouse button
    ECL_Seteventmask (ECL_BPRESS);

    // Define drawing mode
    ECL_Setmode (ECL_COPY);

    // Draw final rectangle
    ECL_Setfgcolor (YELLOW);
    drawRectangle (x, y, nx, ny);

    // Return rectangle coordinates
    *x0 = x;
    *y0 = y;
    *x1 = nx;
    *y1 = ny;
	-----------------------------------------------------------*/
}

