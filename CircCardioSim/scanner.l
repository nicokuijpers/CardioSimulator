%option c++ noyywrap yylineno nodefault

%{
#include "tokens.h"
%}

/* Character classes */
ALPHA       [a-zA-Z]
DIGIT       [0-9]
INTEGER     -?{DIGIT}+
NUMBER      {INTEGER}(\.{DIGIT}+)?([eE][+-]?{DIGIT}+)?
STRING      {ALPHA}[a-zA-Z0-9_.+/-]*
COMMENT     \%.*
HSPACE      [ \t]
SPACES      [ \t]+
SPCOLON     [ \t]*:
EQUALS      [ \t]*=
GARBAGE     [^a-zA-Z0-9:.\{\}\(\),\-+*/ \t|\n]

%%

\n                                       { /* yylineno is maintained by Flex */ }
{COMMENT}                                { /* Skip comments */ }
{SPACES}                                 { /* Skip horizontal whitespace */ }

Tissue{SPCOLON}                          { return T_TISSUE; }
Tissue{SPACES}type{EQUALS}               { return T_TISSUE_TYPE; }
Tissue{SPACES}dimensions{SPCOLON}        { return T_TISSUE_DIMENSIONS; }
Tissue{SPACES}configuration{SPCOLON}     { return T_TISSUE_CONFIG; }
Node{SPACES}dimensions{SPCOLON}          { return T_NODE_DIMENSIONS; }
Edge{SPACES}dimensions{SPCOLON}          { return T_EDGE_DIMENSIONS; }
Seed{SPACES}random{SPACES}generator{EQUALS} { return T_RANDOMSEED; }

length{EQUALS}                           { return T_LENGTH; }
width{EQUALS}                            { return T_WIDTH; }
height{EQUALS}                           { return T_HEIGHT; }
radius{EQUALS}                           { return T_RADIUS; }

minimum                                  { return T_MINIMUM; }
maximum                                  { return T_MAXIMUM; }
average                                  { return T_AVERAGE; }
variance                                 { return T_VARIANCE; }

stimulation{SPACES}nodes{SPACES}A{EQUALS} { return T_STIMNODESA; }
stimulation{SPACES}nodes{SPACES}B{EQUALS} { return T_STIMNODESB; }
stimulation{SPACES}nodes{SPACES}C{EQUALS} { return T_STIMNODESC; }

semi{SPACES}dead{SPACES}nodes{EQUALS}    { return T_SEMIDEADNODES; }
full{SPACES}dead{SPACES}nodes{EQUALS}    { return T_FULLDEADNODES; }
refractory{SPACES}nodes{EQUALS}          { return T_REFRACNODES; }
reentry{SPACES}nodes{EQUALS}             { return T_REENTRYNODES; }
monitor{SPACES}nodes{EQUALS}             { return T_MONITORNODES; }
sinus{SPACES}nodes{EQUALS}               { return T_SINUSNODES; }
accurate{SPACES}nodes{EQUALS}            { return T_ACCURATENODES; }
anodal{SPACES}nodes{EQUALS}              { return T_ANODALNODES; }
cathodal{SPACES}nodes{EQUALS}            { return T_CATHODALNODES; }

membrane{SPACES}capacitance{EQUALS}      { return T_MEMBRANECAPACITANCE; }
membrane{SPACES}ratio{EQUALS}             { return T_MEMBRANERATIO; }

longitudinal{SPACES}internal{SPACES}conductivity{EQUALS} { return T_LONGINTCONDUCT; }
transverse{SPACES}internal{SPACES}conductivity{EQUALS}   { return T_TRANSINTCONDUCT; }
transmural{SPACES}internal{SPACES}conductivity{EQUALS}   { return T_TRANSMURINTCONDUCT; }
longitudinal{SPACES}external{SPACES}conductivity{EQUALS} { return T_LONGEXTCONDUCT; }
transverse{SPACES}external{SPACES}conductivity{EQUALS}   { return T_TRANSEXTCONDUCT; }
transmural{SPACES}external{SPACES}conductivity{EQUALS}   { return T_TRANSMUREXTCONDUCT; }

relative{SPACES}gapjunctional{SPACES}resistance{EQUALS} { return T_GAPJUNCRATIO; }
refractory{SPACES}period{EQUALS}         { return T_REFRACPERIOD; }
membrane{SPACES}potential{SPACES}rest{EQUALS} { return T_MEMPOTREST; }
internal{SPACES}potential{SPACES}rest{EQUALS} { return T_INTPOTREST; }
external{SPACES}potential{SPACES}rest{EQUALS} { return T_EXTPOTREST; }
layer{EQUALS}                            { return T_LAYER; }

"+"                                      { return T_PLUS; }
"-"                                      { return T_MINUS; }
"*"                                      { return T_TIMES; }
"/"                                      { return T_SLASH; }
"->"                                     { return T_ARROW; }
","                                      { return T_COMMA; }
"("                                      { return T_LPAR; }
")"                                      { return T_RPAR; }
"{"                                      { return T_LBRACE; }
"}"                                      { return T_RBRACE; }
"."                                      { return T_PERIOD; }
":"                                      { return T_COLON; }
"#"                                      { return T_SAME; }

{INTEGER}                                { return T_INTEGER; }
{NUMBER}                                 { return T_NUMBER; }
{STRING}                                 { return T_STRING; }

{GARBAGE}                                { return T_GARBAGE; }
.                                        { return T_GARBAGE; }

<<EOF>>                                  { return T_EOF; }

%%
