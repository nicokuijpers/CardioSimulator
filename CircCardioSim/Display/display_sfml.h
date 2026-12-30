#pragma once

#include "display.h"

#include <SFML/Graphics.hpp>
#include <optional>

class DisplaySFML : public Display
{
public:
    DisplaySFML(int width, int height,
                const std::string& fontFile);

    ~DisplaySFML() override = default;

    void showValue(int val, int posx, int posy) override;

    void drawLine(int x0, int y0, int x1, int y1,
                  int color) override;

    void drawBox(int bx, int by, int bw, int bh,
                 int color, bool fill) override;

    void drawCircle(int posx, int posy, int radius,
                    int color, bool fill) override;

    void saveBox(int bx, int by, int bw, int bh,
                 const std::string& filename) override;

    void mouseInput(bool* leftpressed, bool* rightpressed,
                    int* x, int* y) override;

    void mouseInputRectangle(int* x0, int* y0,
                             int* x1, int* y1) override;

    void update() override;

    bool isOpen() const;

private:
    sf::RenderWindow window;
    sf::RenderTexture buffer;
    sf::Font font;

    bool mouse_left_pressed = false;
    bool mouse_right_pressed = false;

    //std::deque<sf::Event> pendingEvents;

    sf::Color getColor(int index) const;

    void present();
    void processEvent(const sf::Event& event);
    std::optional<sf::Event> nextEvent();
};