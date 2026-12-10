ROOT ?= ../..
BUILD ?= /tmp/staci-placement-build
CXX = clang++
CXXFLAGS = -O3 -DNDEBUG -std=c++17 -I$(ROOT) -I/usr/include/eigen3 $(EXTRA)
SOURCES = BasicFileIO Edge FlowMeter Graph HydraulicSolver IOinp IOxml Node Pipe Pool PressurePoint Pump Sensitivity SeriesHydraulics Shutdown Staci Statistic Valve ValveFCV ValveISO ValvePRV ValvePSV ValveTCV Vulnerability xmlParser
OBJECTS = $(addprefix $(BUILD)/,$(addsuffix .o,$(SOURCES))) $(BUILD)/valveEvaluator.o
.PHONY: all
all: $(BUILD)/valveEvaluator
$(BUILD):
	mkdir -p $@
$(BUILD)/%.o: $(ROOT)/%.cpp | $(BUILD)
	$(CXX) $(CXXFLAGS) -MMD -MP -c $< -o $@
$(BUILD)/valveEvaluator.o: valveEvaluator.cpp | $(BUILD)
	$(CXX) $(CXXFLAGS) -MMD -MP -c $< -o $@
$(BUILD)/valveEvaluator: $(OBJECTS)
	$(CXX) $(CXXFLAGS) $^ -o $@
$(BUILD)/topologyGreedy: topologyGreedy.cpp | $(BUILD)
	$(CXX) -O3 -DNDEBUG -std=c++17 $(EXTRA) $< -o $@
$(BUILD)/libtopologyScore.so: topologyScore.cpp topologyGreedy.cpp | $(BUILD)
	g++ -O3 -DNDEBUG -std=c++17 -fPIC -shared -fopenmp $(EXTRA) topologyScore.cpp -o $@
-include $(OBJECTS:.o=.d)
