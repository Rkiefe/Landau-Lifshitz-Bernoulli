# Compiler
CXX = g++

# Compiler flags
CXXFLAGS = -O3 -fopenmp -Wall -Wextra -std=c++17 -I gmsh-4.15.0-Linux64-sdk/include

# link-time: library locations and names
LDFLAGS  = -L gmsh-4.15.0-Linux64-sdk/lib
LDLIBS   = -l gmsh

# rpath goes with the linker too
LDFLAGS += -Wl,-rpath,gmsh-4.15.0-Linux64-sdk/lib

# Target executable
TARGET = main

# For deleting the target
TARGET_DEL = main

# Source files
SRCS = main.cpp src/geometry.cpp src/mesh.cpp src/FEM2D.cpp src/FEM3D.cpp src/BEM.cpp src/LLBe.cpp src/MFT.cpp

# Object files
OBJS = $(SRCS:.cpp=.o)

# Default rule to build and run the executable
all: $(TARGET)

run: $(TARGET)
	./$(TARGET)

# Rule to link object files into the target executable
$(TARGET) : $(OBJS)
	$(CXX)	$(CXXFLAGS) $(LDFLAGS) -o $(TARGET) $(OBJS) $(LDLIBS)

# Rule to compile .cpp files into .o files
%.o: %.cpp
	$(CXX) $(CXXFLAGS) -c $< -o $@

# Clean rule to remove generated files
clean:
	rm $(TARGET_DEL) $(OBJS)
