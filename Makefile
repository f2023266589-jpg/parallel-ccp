# Build and run the SmogCast serial baseline.
#   make          -> builds ./serial   (do NOT add -ffast-math: it changes the numbers)
#   make run-S    -> tier S, 5 runs
#   make run-M    -> tier M, 5 runs
CXX      = g++
CXXFLAGS = -O2 -std=c++17 -Wall -Wextra

serial: serial.cpp
	$(CXX) $(CXXFLAGS) serial.cpp -o serial

run-S: serial
	mkdir -p out_S && ./serial S 5 out_S | tee out_S/run_log.txt

run-M: serial
	mkdir -p out_M && ./serial M 5 out_M | tee out_M/run_log.txt

clean:
	rm -f serial
