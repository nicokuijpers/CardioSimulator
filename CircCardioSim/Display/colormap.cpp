#include "colormap.h"
#include "settings.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

ColorMap::ColorMap()
{
    initialize();
}

void ColorMap::initialize()
{
    struct Anchor
    {
        int index;
        RGB color;
    };

    const Anchor anchors[] =
    {
        {BLUE,    {0,   0,   255}},
        {CYAN,    {0,   255, 255}},
        {GREEN,   {0,   255, 0}},
        {YELLOW,  {255, 255, 0}},
        {ORANGE,  {255, 128, 0}},
        {RED,     {255, 0,   0}}
    };

    // Interpolate between anchor colors.
    for (std::size_t a = 0; a < std::size(anchors)-1; ++a)
    {
        const auto& p0 = anchors[a];
        const auto& p1 = anchors[a+1];

        for (int i = p0.index; i <= p1.index; ++i)
        {
            double t = double(i-p0.index) /
                       double(p1.index-p0.index);

            colors[i] =
            {
                static_cast<std::uint8_t>(
                    std::lround(p0.color.r +
                    t*(p1.color.r-p0.color.r))),

                static_cast<std::uint8_t>(
                    std::lround(p0.color.g +
                    t*(p1.color.g-p0.color.g))),

                static_cast<std::uint8_t>(
                    std::lround(p0.color.b +
                    t*(p1.color.b-p0.color.b)))
            };
        }
    }

    // Extend endpoint colors.
    for (int i = 0; i < BLUE; ++i)
        colors[i] = colors[BLUE];

    for (int i = RED+1; i <= 252; ++i)
        colors[i] = colors[RED];

    // Special colors from settings.h.
    colors[MAGENTA] = {255, 0, 255};
    colors[BLACK]   = {0, 0, 0};
    colors[WHITE]   = {255, 255, 255};
}

const RGB& ColorMap::operator[](int index) const
{
    if (index < 0 || index > 255)
        throw std::out_of_range("Invalid color index");

    return colors[index];
}

int ColorMap::map(double value,
                  double minValue,
                  double maxValue) const
{
    if (!std::isfinite(value) ||
        !std::isfinite(minValue) ||
        !std::isfinite(maxValue) ||
        maxValue < minValue)
    {
        throw std::invalid_argument("Invalid color map range");
    }

    if (maxValue == minValue)
        return BLUE;

    double t = (value-minValue)/(maxValue-minValue);
    t = std::clamp(t, 0.0, 1.0);

    return BLUE + static_cast<int>(
        std::lround(t*(RED-BLUE)));
}