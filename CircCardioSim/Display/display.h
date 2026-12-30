#pragma once

#include <string>
#include "colormap.h"

class Display
{
public:
    Display(int width = 500, int height = 500);
    virtual ~Display() = default;

    int getWidth() const;
    int getHeight() const;

    int colorMap(double val,
                 double minval,
                 double maxval) const;

    virtual void showColorMap(
        int bx, int by, int bw, int bh);

    virtual void showValue(
        int val, int posx, int posy) = 0;

    virtual void drawLine(
        int x0, int y0, int x1, int y1,
        int color) = 0;

    virtual void drawBox(
        int bx, int by, int bw, int bh,
        int color, bool fill) = 0;

    virtual void drawCircle(
        int posx, int posy, int radius,
        int color, bool fill) = 0;

    virtual void saveBox(
        int bx, int by, int bw, int bh,
        const std::string& filename) = 0;

    virtual void mouseInput(
        bool* leftpressed, bool* rightpressed,
        int* x, int* y) = 0;

    virtual void mouseInputRectangle(
        int* x0, int* y0, int* x1, int* y1) = 0;

    virtual void update() = 0;

protected:
    int display_width;
    int display_height;

    ColorMap colorMapTable;

    void checkColor(int color) const;
    void checkRectangle(
        int x, int y, int width, int height) const;
};