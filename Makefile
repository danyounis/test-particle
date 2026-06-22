FC=gfortran# 13.3.0

all: main tidy

main: test_particle.f08
	$(FC) $^ -o test -fopenmp

tidy:
	rm -f *.o *.mod *.mod0
	@echo Build successful.

clean:
	rm -f *.o *.mod *.mod0 test
