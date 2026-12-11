# Build the evolution simulator and the start-sequence generator.
#
#   make MODEL=activation   LC=8  NT=4            # STLC / smooth / synergy models
#   make MODEL=activation   LC=6  NT=10 NREP=1    # NT includes the repressors: TF 1 is a repressor
#   make MODEL=activation   LC=6  NT=11 NREP=3    # k repressors (TFs 1..k), the other NT-1-k TFs are noncognate activators
#   make MODEL=dimer_approx LC=12 NT=9            # homo-/heterodimer, approximate binding
#   make MODEL=dimer_full   LC=12 NT=9            # homo-/heterodimer, full partition function
#   make tools                                    # start-sequence generator, random-CRE sampler
#
# Optional outputs go into EXTRA, e.g.
#   make MODEL=activation LC=8 NT=4 EXTRA="-DSAVE_RHO"
# (see src/include/evolve.h for SAVE_RHO / SAVE_ALL_SELECTION / SAVE_FINAL_ONLY / SAVE_FITNESS_ONLY).
#
# The binary is written to build/ and named after its compile-time settings.

CC      ?= gcc
CFLAGS  ?= -O2 -Wall -Wextra
# FPFLAGS are always applied, even if you override CFLAGS (e.g. with -march=native):
# fused multiply-add contraction and pow(x,2)->x*x rewriting change the last bits of
# the floating-point results and therefore the simulated trajectories. With these
# flags a given seed gives the same trajectory with every optimisation level.
FPFLAGS ?= -ffp-contract=off -fno-builtin-pow
LDLIBS  ?= -lm

MODEL   ?= activation
LC      ?= 8
LX      ?= 256
NT      ?= 4
NE      ?= 2
NREP    ?= 0
EXTRA   ?=

MODEL_UC := $(shell echo $(MODEL) | tr a-z A-Z)
EXTRA_TAG := $(shell echo "$(EXTRA)" | sed 's/-D//g; s/=//g; s/^ *//; s/ *$$//; s/ \+/_/g')
SUFFIX   := $(if $(filter-out 0,$(NREP)),_rep$(NREP),)$(if $(EXTRA_TAG),_$(EXTRA_TAG),)
BIN      := build/creevo_$(MODEL)_l$(LC)_L$(LX)_NT$(NT)$(SUFFIX)

DEFS := -DMODEL_$(MODEL_UC) -DLC=$(LC) -DLX=$(LX) -DNT=$(NT) -DNE=$(NE) -DNREP=$(NREP) $(EXTRA)

.PHONY: all sim tools clean

all: sim

sim: $(BIN)

$(BIN): sim/creevo.c include/*.h | build
	$(CC) $(CFLAGS) $(FPFLAGS) $(DEFS) -Iinclude sim/creevo.c $(LDLIBS) -o $@
	@echo "built $@"

tools: build/generate_start_sequences build/neutral_sampler

build/generate_start_sequences: tools/generate_start_sequences.c | build
	$(CC) $(CFLAGS) $(FPFLAGS) tools/generate_start_sequences.c -o $@
	@echo "built $@"

build/neutral_sampler: tools/neutral_sampler.c | build
	$(CC) -O3 -Wall -Wextra tools/neutral_sampler.c -lm -o $@
	@echo "built $@"

build:
	mkdir -p build

clean:
	rm -rf build
