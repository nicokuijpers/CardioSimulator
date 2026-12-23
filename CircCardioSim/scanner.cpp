#include "scanner.h"

#include <iostream>
#include <limits>
#include <stdexcept>
#include <utility>

const char* Scanner::T_Message[60] = {
    "+", "-", "*", "/", "->", ",", "(", ")", "{", "}",
    ". (period)", ":", "integer", "number", "string", "#",
    "Garbage!", "End of file",
    "Tissue:", "Tissue type =", "Tissue dimensions:",
    "Tissue configuration:", "Node dimensions:", "Edge dimensions:",
    "Seed random generator =", "length =", "width =", "height =",
    "radius =", "minimum", "maximum", "average", "variance",
    "stimulation nodes A =", "stimulation nodes B =",
    "stimulation nodes C =", "stimulation nodes D =",
    "semi-dead nodes =", "full-dead nodes =", "refractory nodes =",
    "reentry nodes =", "monitor nodes =", "sinus nodes =",
    "accurate nodes =", "anodal nodes =", "cathodal nodes =",
    "membrane capacitance =", "membrane ratio =",
    "longitudinal internal conductivity =",
    "transverse internal conductivity =",
    "transmural internal conductivity =",
    "longitudinal external conductivity =",
    "transverse external conductivity =",
    "transmural external conductivity =",
    "relative gapjunctional resistance =", "refractory period =",
    "membrane potential rest =", "internal potential rest =",
    "external potential rest =", "layer ="
};

Scanner::Scanner()
    : yyFlexLexer(), CurLine(1), CurSym(T_EOF), CurToken()
{
}

Scanner::Scanner(std::string filename)
    : Scanner()
{
    openFile(std::move(filename));
}

Scanner::~Scanner()
{
    closeFile();
}

void Scanner::openFile(std::string filename)
{
    closeFile();

    inputFile.clear();
    inputFile.open(filename);

    if (!inputFile.is_open()) {
        throw std::runtime_error("Scanner: cannot open input file: " + filename);
    }

    // Attach the newly opened stream to the Flex C++ scanner.
    switch_streams(&inputFile);
    yylineno = 1;

    CurLine = 1;
    CurSym = T_EOF;
    CurToken.clear();
}

void Scanner::closeFile()
{
    if (inputFile.is_open()) {
        inputFile.close();
    }
}

int Scanner::getNextSym()
{
    CurSym = yylex();
    CurToken = YYText();
    CurLine = lineno();

    return CurSym;
}

void Scanner::expectSym(int sym)
{
    getNextSym();

    if (CurSym != sym) {
        std::cerr << symToString(sym)
                  << " expected at line " << CurLine
                  << ", found \"" << CurToken << "\""
                  << " (" << symToString(CurSym) << ")\n";
    }
}

void Scanner::reportExpected(const char* expected)
{
    std::cerr << expected << " expected at line " << CurLine
              << ", found \"" << CurToken << "\""
              << " (" << symToString(CurSym) << ")\n";
}

int Scanner::expectInt()
{
    getNextSym();

    if (CurSym != T_INTEGER) {
        reportExpected("Integer");
        return 0;
    }

    try {
        return std::stoi(CurToken);
    } catch (const std::exception&) {
        reportExpected("Valid integer");
        return 0;
    }
}

long Scanner::expectLongInt()
{
    getNextSym();

    if (CurSym != T_INTEGER) {
        reportExpected("Long integer");
        return 0L;
    }

    try {
        return std::stol(CurToken);
    } catch (const std::exception&) {
        reportExpected("Valid long integer");
        return 0L;
    }
}

float Scanner::expectFloat()
{
    getNextSym();

    if (CurSym != T_INTEGER && CurSym != T_NUMBER) {
        reportExpected("Float");
        return 0.0F;
    }

    try {
        return std::stof(CurToken);
    } catch (const std::exception&) {
        reportExpected("Valid float");
        return 0.0F;
    }
}

double Scanner::expectDouble()
{
    getNextSym();

    if (CurSym != T_INTEGER && CurSym != T_NUMBER) {
        reportExpected("Double");
        return 0.0;
    }

    try {
        return std::stod(CurToken);
    } catch (const std::exception&) {
        reportExpected("Valid double");
        return 0.0;
    }
}

std::string Scanner::expectString()
{
    getNextSym();

    if (CurSym != T_STRING) {
        reportExpected("String");
        return {};
    }

    return CurToken;
}

std::string Scanner::getCurToken()
{
    return CurToken;
}

int Scanner::getCurValue()
{
    try {
        std::size_t parsed = 0;
        const int value = std::stoi(CurToken, &parsed);
        if (parsed != CurToken.size()) {
            throw std::invalid_argument("trailing characters");
        }
        return value;
    } catch (const std::exception&) {
        reportExpected("Valid integer value");
        return 0;
    }
}

unsigned long Scanner::getUnsignedLongCurValue()
{
    try {
        std::size_t parsed = 0;
        const unsigned long value = std::stoul(CurToken, &parsed);
        if (parsed != CurToken.size()) {
            throw std::invalid_argument("trailing characters");
        }
        return value;
    } catch (const std::exception&) {
        reportExpected("Valid unsigned long integer value");
        return 0UL;
    }
}

std::string Scanner::symToString(int sym)
{
    if (sym < 0 || sym >= 60) {
        return "Unknown token";
    }

    return T_Message[sym];
}
