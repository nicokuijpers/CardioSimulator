#include "display_sfml.h"
#include "settings.h"
#include "error.h"

#include <algorithm>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <array>
#include <cmath>

DisplaySFML::DisplaySFML(
    int width, int height,
    const std::string& fontFile)
    : Display(width, height),
      window(sf::VideoMode({
          static_cast<unsigned>(width),
          static_cast<unsigned>(height)}),
          "CardioSimulator"),
      buffer(sf::Vector2u({
          static_cast<unsigned>(width),
          static_cast<unsigned>(height)}))
{
    if (!font.openFromFile(fontFile))
        throw std::runtime_error("Cannot load font: " + fontFile);

    buffer.clear(sf::Color::White);
}

sf::Color DisplaySFML::getColor(int index) const
{
    const RGB& c = colorMapTable[index];

    return sf::Color(c.r, c.g, c.b);
}

// ------------------------------------------------------------
// Drawing
// ------------------------------------------------------------

void DisplaySFML::drawLine(
    int x0, int y0, int x1, int y1, int color)
{
    checkColor(color);

    if (x0 < 0 || y0 < 0 || x1 < 0 || y1 < 0 ||
        x0 >= display_width || x1 >= display_width ||
        y0 >= display_height || y1 >= display_height)
        throw Error(ERR_OUT_OF_DISPLAY);

    std::array<sf::Vertex, 2> vertices =
    {{
        sf::Vertex({float(x0), float(y0)}, getColor(color)),
        sf::Vertex({float(x1), float(y1)}, getColor(color))
    }};

    buffer.draw(vertices.data(), vertices.size(),
                sf::PrimitiveType::Lines);
}

void DisplaySFML::drawBox(
    int bx, int by, int bw, int bh,
    int color, bool fill)
{
    checkColor(color);

    checkRectangle(bx, by,
                   bw + (fill ? 0 : 1),
                   bh + (fill ? 0 : 1));

    sf::RectangleShape rectangle;

    rectangle.setPosition({
        float(bx), float(by)});

    rectangle.setFillColor(
        fill ? getColor(color) : sf::Color::Transparent);

    if (fill)
    {
        rectangle.setSize({
            float(bw), float(bh)});

        buffer.draw(rectangle);
    }
    else
    {
        // Draw the four sides explicitly to preserve
        // the original one-pixel-larger outline convention.
        drawLine(bx, by, bx+bw, by, color);
        drawLine(bx+bw, by, bx+bw, by+bh, color);
        drawLine(bx+bw, by+bh, bx, by+bh, color);
        drawLine(bx, by+bh, bx, by, color);
    }
}

void DisplaySFML::drawCircle(
    int posx, int posy, int radius,
    int color, bool fill)
{
    checkColor(color);

    if (radius < 0 ||
        posx-radius < 0 || posx+radius >= display_width ||
        posy-radius < 0 || posy+radius >= display_height)
        throw Error(ERR_OUT_OF_DISPLAY);

    sf::CircleShape circle{static_cast<float>(radius)};

    circle.setPosition({
        float(posx-radius),
        float(posy-radius)});

    circle.setFillColor(
        fill ? getColor(color) : sf::Color::Transparent);

    if (!fill)
    {
        circle.setOutlineColor(getColor(color));
        circle.setOutlineThickness(1.0f);
    }

    buffer.draw(circle);
}

void DisplaySFML::showValue(
    int val, int posx, int posy)
{
    if (posx < 0 || posy < 0 ||
        posx >= display_width || posy >= display_height)
        throw Error(ERR_OUT_OF_DISPLAY);

    // Background
    sf::RectangleShape background({50.0f, 20.0f});
    background.setPosition({
        float(posx), float(posy)});
    background.setFillColor(sf::Color::White);

    buffer.draw(background);

    // Text
    sf::Text text(font, std::to_string(val), 12);
    text.setPosition({
        float(posx), float(posy)});
    text.setFillColor(sf::Color::Black);

    buffer.draw(text);
}

// ------------------------------------------------------------
// Presentation
// ------------------------------------------------------------

void DisplaySFML::present()
{
    if (!window.isOpen())
        return;

    buffer.display();

    sf::Sprite sprite(buffer.getTexture());

    window.clear(sf::Color::White);
    window.draw(sprite);
    window.display();
}

void DisplaySFML::update()
{
    // Process pending window events.
    while (auto event = window.pollEvent())
        processEvent(*event);

    present();
}

bool DisplaySFML::isOpen() const
{
    return window.isOpen();
}

void DisplaySFML::processEvent(const sf::Event& event)
{
    if (event.is<sf::Event::Closed>())
        window.close();
}

std::optional<sf::Event> DisplaySFML::nextEvent()
{
    while (window.isOpen())
    {
        auto event = window.waitEvent();

        if (!event)
            continue;

        if (event->is<sf::Event::Closed>())
        {
            window.close();
            return std::nullopt;
        }

        return event;
    }

    return std::nullopt;
}

void DisplaySFML::saveBox(
    int bx, int by, int bw, int bh,
    const std::string& filename)
{
    checkRectangle(bx, by, bw, bh);

    if (bw == 0 || bh == 0)
        throw Error(ERR_PARAMETER);

    // Finish rendering before copying pixels.
    buffer.display();

    sf::Image source = buffer.getTexture().copyToImage();

    sf::Image cropped(
        sf::Vector2u({
            static_cast<unsigned>(bw),
            static_cast<unsigned>(bh)}),
        sf::Color::White);

    for (int y = 0; y < bh; ++y)
    {
        for (int x = 0; x < bw; ++x)
        {
            cropped.setPixel(
                {static_cast<unsigned>(x),
                 static_cast<unsigned>(y)},
                source.getPixel(
                    {static_cast<unsigned>(bx+x),
                     static_cast<unsigned>(by+y)}));
        }
    }

    std::filesystem::path path(filename);

    if (path.extension().empty())
        path.replace_extension(".png");
    else if (path.extension() != ".png" &&
             path.extension() != ".PNG")
        path.replace_extension(".png");

    if (!cropped.saveToFile(path.string()))
        throw std::runtime_error(
            "Cannot save PNG image: " + path.string());
}

void DisplaySFML::mouseInput(
    bool* leftpressed, bool* rightpressed,
    int* x, int* y)
{
    if (!leftpressed || !rightpressed || !x || !y)
        throw Error(ERR_PARAMETER);

    present();

    *leftpressed = false;
    *rightpressed = false;

    while (window.isOpen())
    {
        auto event = nextEvent();

        if (!event)
            return;

        if (const auto* e =
            event->getIf<sf::Event::MouseMoved>())
        {
            *x = e->position.x;
            *y = e->position.y;
            continue;
        }

        if (const auto* e =
            event->getIf<sf::Event::MouseButtonPressed>())
        {
            *x = e->position.x;
            *y = e->position.y;

            if (e->button == sf::Mouse::Button::Left)
                mouse_left_pressed = true;

            if (e->button == sf::Mouse::Button::Right)
                mouse_right_pressed = true;

            *leftpressed = mouse_left_pressed;
            *rightpressed = mouse_right_pressed;

            return;
        }

        if (const auto* e =
            event->getIf<sf::Event::MouseButtonReleased>())
        {
            *x = e->position.x;
            *y = e->position.y;

            if (e->button == sf::Mouse::Button::Left)
                mouse_left_pressed = false;

            if (e->button == sf::Mouse::Button::Right)
                mouse_right_pressed = false;

            *leftpressed = mouse_left_pressed;
            *rightpressed = mouse_right_pressed;

            return;
        }
    }
}

void DisplaySFML::mouseInputRectangle(
    int* x0, int* y0, int* x1, int* y1)
{
    if (!x0 || !y0 || !x1 || !y1)
        throw Error(ERR_PARAMETER);

    int startX = 0;
    int startY = 0;
    int endX = 0;
    int endY = 0;

    // Wait for initial left mouse press.
    present();

    while (window.isOpen())
    {
        auto event = nextEvent();
        if (!event)
            return;

        if (const auto* e =
            event->getIf<sf::Event::MouseButtonPressed>())
        {
            if (e->button == sf::Mouse::Button::Left)
            {
                startX = e->position.x;
                startY = e->position.y;
                break;
            }
        }
    }

    endX = startX;
    endY = startY;

    bool finished = false;

    while (window.isOpen() && !finished)
    {
        auto event = nextEvent();
        if (!event)
            return;

        if (const auto* e =
            event->getIf<sf::Event::MouseMoved>())
        {
            endX = e->position.x;
            endY = e->position.y;
        }
        else if (const auto* e =
            event->getIf<sf::Event::MouseButtonReleased>())
        {
            if (e->button == sf::Mouse::Button::Left)
            {
                endX = e->position.x;
                endY = e->position.y;
                finished = true;
            }
        }

        // Draw temporary selection.
        sf::Sprite sprite(buffer.getTexture());

        window.clear(sf::Color::White);
        window.draw(sprite);

        int left = std::min(startX, endX);
        int top = std::min(startY, endY);

        sf::RectangleShape selection({
            float(std::abs(endX - startX)),
            float(std::abs(endY - startY))
        });

        selection.setPosition({
            float(left), float(top)
        });

        selection.setFillColor(sf::Color::Transparent);
        selection.setOutlineColor(sf::Color::Yellow);
        selection.setOutlineThickness(1.0f);

        window.draw(selection);
        window.display();
    }

    // Normalize coordinates.
    *x0 = std::min(startX, endX);
    *y0 = std::min(startY, endY);
    *x1 = std::max(startX, endX);
    *y1 = std::max(startY, endY);

    // Draw final rectangle permanently.
    drawBox(*x0, *y0, *x1 - *x0, *y1 - *y0,
            YELLOW, false);

    present();
}