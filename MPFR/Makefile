# Builds the MPFR ModAB library, the test and the example.
# Needs gcc (or clang), GMP and MPFR:
#   Windows: MSYS2 UCRT64 shell, pacman -S mingw-w64-ucrt-x86_64-{gcc,mpfr} make diffutils
#            (and mingw-w64-ucrt-x86_64-python-mpmath for make compare)
#   Linux:   apt install libmpfr-dev     macOS: brew install mpfr
#
#   make            library, test and example in bin/
#   make test       edge cases, then the 101 problems at 30 digits
#   make compare    compare the Brent solvers of test/brent_mpfr.c with
#                   test/brent_reference.py at DPS digits (needs mpmath),
#                   SOLVER=brent (default) or SOLVER=mpbrent. SOLVER=rmodab
#                   compares RModAB with the mpmath version
#   make report     RModAB vs Brent, problem by problem, at DPS digits (comparison/)

ifeq ($(origin CC),default)
CC      := gcc
endif
CFLAGS  ?= -O2 -Wall -Wextra
# The double arithmetic in some test functions must not be fused (FMA)
CFLAGS  += -ffp-contract=off -Iinclude
LDLIBS  += -lmpfr -lgmp
PYTHON  ?= python
DPS     ?= 50
SOLVER  ?= brent

EXE := $(if $(filter Windows_NT,$(OS)),.exe,)

all: bin/libmodab_mpfr.a bin/modab_mpfr_test$(EXE) bin/edge_test$(EXE) bin/example$(EXE)

bin:
	mkdir -p bin

bin/modab_mpfr.o: src/modab_mpfr.c include/modab_mpfr.h | bin
	$(CC) $(CFLAGS) -c $< -o $@

bin/libmodab_mpfr.a: bin/modab_mpfr.o
	$(AR) rcs $@ $^

TEST_SRC := test/modab_mpfr_test.c test/problems.c test/brent_mpfr.c

bin/modab_mpfr_test$(EXE): $(TEST_SRC) test/problems.h test/brent_mpfr.h bin/libmodab_mpfr.a
	$(CC) $(CFLAGS) -Itest $(TEST_SRC) bin/libmodab_mpfr.a $(LDLIBS) -lm -o $@

bin/edge_test$(EXE): test/edge_test.c bin/libmodab_mpfr.a
	$(CC) $(CFLAGS) $< bin/libmodab_mpfr.a $(LDLIBS) -lm -o $@

bin/example$(EXE): example/example.c bin/libmodab_mpfr.a
	$(CC) $(CFLAGS) $< bin/libmodab_mpfr.a $(LDLIBS) -lm -o $@

test: bin/modab_mpfr_test$(EXE) bin/edge_test$(EXE)
	bin/edge_test
	bin/modab_mpfr_test 30

REFERENCE = $(if $(filter rmodab,$(SOLVER)),test/reference.py $(DPS),test/brent_reference.py $(DPS) $(SOLVER))

compare: bin/modab_mpfr_test$(EXE)
	-bin/modab_mpfr_test $(DPS) -x -s $(SOLVER) > bin/c_$(SOLVER)_$(DPS).txt
	$(PYTHON) $(REFERENCE) > bin/py_$(SOLVER)_$(DPS).txt
	diff bin/c_$(SOLVER)_$(DPS).txt bin/py_$(SOLVER)_$(DPS).txt && echo "$(SOLVER): same roots and evaluations as mpmath at $(DPS) digits"

# Side-by-side RModAB vs Brent at DPS digits: comparison/RModAB-vs-Brent-<DPS>.md and .tex
# (build the PDF with any LaTeX engine with fontspec, e.g. tectonic)
bin/trace$(EXE): comparison/trace.c test/problems.c test/brent_mpfr.c test/problems.h test/brent_mpfr.h bin/libmodab_mpfr.a
	$(CC) $(CFLAGS) -Itest comparison/trace.c test/problems.c test/brent_mpfr.c bin/libmodab_mpfr.a $(LDLIBS) -lm -o $@

report: bin/trace$(EXE)
	bin/trace $(DPS) > bin/trace_$(DPS).txt
	cd comparison && $(PYTHON) make_report.py $(DPS) ../bin/trace_$(DPS).txt

clean:
	rm -rf bin

.PHONY: all test compare report clean
