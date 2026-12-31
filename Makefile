# Run from the project root. Each Julia script uses a fresh process.
JULIA   ?= julia
THREADS ?= 2
LATEXMK ?= latexmk
export OPENBLAS_NUM_THREADS = 1
RUN = "$(JULIA)" --startup-file=no --threads=$(THREADS)

.PHONY: pdf simulations plots
SHOW ?= 0
PLOT_FLAGS = $(if $(filter 1,$(SHOW)),--show,)

pdf:
	mkdir -p report/aux
	cd report && "$(LATEXMK)" -xelatex -auxdir=aux -outdir=. -interaction=nonstopmode -halt-on-error -file-line-error main.tex
simulations:
	$(RUN) simulations/checks.jl
ifeq ($(PILOT),1)
	$(RUN) simulations/simulate.jl --pilot
	#$(RUN) -O0 simulations/plots.jl pilot $(PLOT_FLAGS)
else
	$(RUN) simulations/matrix_check.jl
	$(RUN) simulations/axial.jl
	$(RUN) simulations/axial_summary.jl
	$(RUN) simulations/simulate.jl
	$(RUN) simulations/angles.jl
	$(RUN) simulations/figures.jl
	#$(RUN) -O0 simulations/plots.jl $(PLOT_FLAGS)
endif

#plots:
	#$(RUN) -O0 simulations/plots.jl $(if $(filter 1,$(PILOT)),pilot,) $(PLOT_FLAGS)
