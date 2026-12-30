#pragma once

#include <array>
#include <cstdint>

struct RGB
{
    std::uint8_t r, g, b;
};

class ColorMap
{
public:
    ColorMap();

    const RGB& operator[](int index) const;

    int map(double value,
            double minValue,
            double maxValue) const;

private:
    std::array<RGB, 256> colors;

    void initialize();
};