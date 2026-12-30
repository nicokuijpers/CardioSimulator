#include "display.h"
#include "error.h"
#include "settings.h"

#include <cmath>

Display::Display(int width, int height)
    : display_width(width),
      display_height(height)
{
    if (width <= 0 || height <= 0)
        throw Error(ERR_PARAMETER);
}

int Display::getWidth() const
{
    return display_width;
}

int Display::getHeight() const
{
    return display_height;
}

int Display::colorMap(double val,
                      double minval,
                      double maxval) const
{
    return colorMapTable.map(val, minval, maxval);
}

void Display::checkColor(int color) const
{
    if (color < 0 || color > 255)
        throw Error(ERR_FUNCERROR);
}

void Display::checkRectangle(
    int x, int y, int width, int height) const
{
    if (width < 0 || height < 0)
        throw Error(ERR_FUNCERROR);

    if (x < 0 || y < 0 ||
        x + width > display_width ||
        y + height > display_height)
    {
        throw Error(ERR_OUT_OF_DISPLAY);
    }
}

void Display::showColorMap(
    int bx, int by, int bw, int bh)
{
    checkRectangle(bx, by, bw, bh);

    if (bw == 0 || bh == 0)
        return;

    for (int y = 0; y < bh; ++y)
    {
        double t = (bh == 1) ? 0.0 :
                   double(y)/(bh-1);

        int color = BLUE + static_cast<int>(
            std::lround(t*(RED-BLUE)));

        drawLine(bx, by+bh-1-y,
                 bx+bw-1, by+bh-1-y,
                 color);
    }
}