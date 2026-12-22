# Build and run the SmogCast serial baseline.
#   make          -> builds ./serial   (do NOT add -ffast-math: it changes the numbers)
#   make run-S    -> tier S, 5 runs
#   make run-M    -> tier M, 5 runs
CXX      = g++
CXXFLAGS = -O2 -std=c++17 -Wall -Wextra

serial: serial.cpp
	$(CXX) $(CXXFLAGS) serial.cpp -o serial

data_S:
	python3 generate_smogcast_dataset.py 120 data_S

data_M:
	python3 generate_smogcast_dataset.py 480 data_M

run-S: serial data_S
	mkdir -p out_S && ./serial S data_S out_S 5 | tee out_S/run_log.txt

run-M: serial data_M
	mkdir -p out_M && ./serial M data_M out_M 5 | tee out_M/run_log.txt

clean:
	rm -f serial
