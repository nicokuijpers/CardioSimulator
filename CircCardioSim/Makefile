CXX = clang++
CXXFLAGS = -std=c++20 -Wall -Wextra -g

FLEX = flex

BIN_DIR = Bin
TARGET = $(BIN_DIR)/cardio

# Main source file
MAIN_SRC = cardio.cpp

# All other source files
COMMON_SRCS = $(filter-out $(MAIN_SRC),$(wildcard *.cpp)) scanner_lex.cpp
COMMON_SRCS := $(sort $(COMMON_SRCS))

# Object files in Bin/
COMMON_OBJS = $(patsubst %.cpp,$(BIN_DIR)/%.o,$(COMMON_SRCS))
MAIN_OBJ = $(BIN_DIR)/cardio.o

all: $(TARGET)

# Generate the Flex C++ scanner
scanner_lex.cpp: scanner.l tokens.h
	$(FLEX) -o $@ $<

# Link executable
$(TARGET): $(MAIN_OBJ) $(COMMON_OBJS) | $(BIN_DIR)
	$(CXX) $^ -o $@

# Compile source files into Bin/
$(BIN_DIR)/%.o: %.cpp | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) -c $< -o $@

# Create Bin directory
$(BIN_DIR):
	mkdir -p $(BIN_DIR)

# Clean generated files
clean:
	rm -f $(BIN_DIR)/*.o
	rm -f $(TARGET)
	rm -f scanner_lex.cpp

.PHONY: all clean

