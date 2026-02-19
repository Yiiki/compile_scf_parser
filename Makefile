# Makefile for SCF Output Parser
# FC = gfortran
FC = ifx
FFLAGS = -O

scf_parser: scf_parser.f90
	$(FC) $(FFLAGS) -o $@ $<

clean:
	rm -f scf_parser

.PHONY: clean
