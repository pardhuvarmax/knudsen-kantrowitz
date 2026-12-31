CC      ?= gcc
# -ffast-math is the flag the stored runs were made with. Without it one starting particle count (168000)
# rounds to 167999 and the affected runs follow a different, statistically equivalent, random sequence.
CFLAGS  ?= -O3 -march=native -ffast-math
PY      ?= python3

.PHONY: all test check figures tables proposal blind clean
all: bin/dsmc

bin/dsmc: src/dsmc.c
	@mkdir -p bin
	$(CC) $(CFLAGS) -o $@ $< -lm

test:                 ## formula, theory and data checks (about a minute)
	$(PY) -m pytest -q tests

check: bin/dsmc       ## rerun two short cases and compare them with the stored histories
	rm -rf data/rerun_check
	$(PY) scripts/run_cases.py --name W_m1_M6_K0.1_e0.5_a1_t0.15_s0.5 --name W_m1_M6_K0.1_e0.5_a1_t0.875_s0.5 --check --out data/rerun_check

figures:              ## regenerate every figure of the proposal
	$(PY) python/figures_main.py
	$(PY) python/figures_extended.py
	$(PY) python/cover.py

tables:               ## regenerate the run table and the blind-test table
	$(PY) python/tables.py

blind:                ## score the frozen formula on the sixteen blind cases
	$(PY) python/formula.py blind

proposal:             ## build the PDF (needs a TeX distribution)
	$(MAKE) -C proposal

clean:
	rm -rf bin data/rerun_check python/__pycache__ tests/__pycache__ .pytest_cache
