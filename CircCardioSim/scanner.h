#ifndef SCANNER_H
#define SCANNER_H

#include <fstream>
#include <string>

#include <FlexLexer.h>

#include "tokens.h"

class Scanner : public yyFlexLexer {
public:
    /// Constructor: initialization only
    Scanner();

    /// Constructor: open file and initialize scanner
    explicit Scanner(std::string filename);

    /// Destructor
    ~Scanner();

    /// Method to open file and initialize scanner
    void openFile(std::string filename);

    /// Method to close file
    void closeFile();

    /// Method to get next symbol
    int getNextSym();

    /// Method to find next symbol, sym expected
    void expectSym(int sym);

    /// Method to find next symbol, integer expected
    int expectInt();

    /// Method to find next symbol, long integer expected
    long expectLongInt();

    /// Method to find next symbol, float expected
    float expectFloat();

    /// Method to find next symbol, double expected
    double expectDouble();

    /// Method to find next symbol, string expected
    std::string expectString();

    /// Method to get current line
    int getCurLine() const { return CurLine; }

    /// Method to get current symbol
    int getCurSym() const { return CurSym; }

    /// Method to get current token
    std::string getCurToken();

    /// Method to get integer value belonging to current symbol
    int getCurValue();

    /// Method to get unsigned long integer value belonging to current symbol
    unsigned long getUnsignedLongCurValue();

    /// Method to get string belonging to symbol
    std::string symToString(int sym);

private:
    std::ifstream inputFile;

    int CurLine;
    int CurSym;
    std::string CurToken;

    static const char* T_Message[60];

    void reportExpected(const char* expected);
};

#endif // SCANNER_H
