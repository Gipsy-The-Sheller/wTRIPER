# Minimal wTRIPER draft build.
# On Windows/MinGW use -static: otherwise the exe can pick up Git's older
# libstdc++-6.dll from PATH and segfault at stream construction.
CXX ?= g++
CXXFLAGS ?= -std=c++20 -O2 -pthread
LDFLAGS ?= -static
INCLUDES := -I third_party/aster2 -I src

all: bin/wtriper

bin/wtriper: src/main.cpp src/wtriper/*.hpp third_party/aster2/*.hpp
	-mkdir -p bin
	$(CXX) $(CXXFLAGS) $(LDFLAGS) $(INCLUDES) src/main.cpp -o bin/wtriper

clean:
	-rm -rf bin
