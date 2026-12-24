# Build the testing program using the updated EnKF_analysis module interface.
.DEFAULT_GOAL := all
BUILD ?= ../build
builddir := $(abspath $(BUILD))
objdir := $(builddir)/obj
analysisbuild := $(builddir)/analysis
samplingbuild := $(builddir)/sampling

ANALYSIS_DIR ?= ../../EnKF_analysis
SAMPLING_DIR ?= ../../EnKF_sampling
analysislib := $(abspath $(ANALYSIS_DIR))/lib
samplinglib := $(abspath $(SAMPLING_DIR))/lib

FC = gfortran
CF90 ?= $(FC)
LD = $(CF90)
CPP = /usr/bin/cpp
DEBUG ?= 0
BINDIR ?= $(HOME)/bin
RUN_DIR ?= ../run
ifeq ($(DEBUG),1)
  FFLAGS ?= -O0 -g -fdefault-real-8 -fcheck=all -ffpe-trap=invalid,zero,overflow -Wall
else
  FFLAGS ?= -O2 -g -fdefault-real-8
endif
LIBS ?= -llapack -lblas -lfftw3
include source.files
include target.mk
include depends.file

analysisarchive := $(analysisbuild)/libenkfanalysis.a
samplingarchive := $(samplingbuild)/libsampling.a
OBJECTS := $(addprefix $(objdir)/,$(F90SOURCE:.F90=.o))
testobjects := $(filter-out $(objdir)/main.o,$(OBJECTS)) $(objdir)/regression.o
exe := $(builddir)/$(TARGET)
regression := $(builddir)/regression
stamp := $(builddir)/.config

.PHONY: all libs install clean check run FORCE
all: $(exe)
libs: $(analysisarchive) $(samplingarchive)

# Rebuild when the compiler, flags or library location changes. Only remove
# owned build subdirectories. Separate library module directories avoid collisions.
$(stamp): FORCE
	@mkdir -p "$(builddir)"
	@printf '%s\n' '$(CF90)' '$(LD)' '$(FFLAGS)' '$(F90FLG)' '$(CPP) $(CPPFLAGS) $(CPPARCH) $(CPPMODEL)' '$(LINKFLAGS) $(LIBDIR) $(LIBS)' '$(analysislib)' '$(samplinglib)' > "$@.tmp"
	@if ! cmp -s "$@.tmp" "$@"; then \
	  rm -rf "$(objdir)" "$(analysisbuild)" "$(samplingbuild)"; \
	  rm -f "$(exe)" "$(regression)"; mv "$@.tmp" "$@"; \
	else rm "$@.tmp"; fi
	@mkdir -p "$(objdir)" "$(analysisbuild)" "$(samplingbuild)"

# The updated analysis Makefile accepts an absolute path. The original
# sampling Makefile needs a path relative to its own lib directory.
$(analysisarchive): $(stamp) FORCE
	+$(MAKE) -C "$(analysislib)" BUILD="$(analysisbuild)" CF90="$(CF90)" FFLAGS="$(FFLAGS)" DEBUG="$(DEBUG)"
$(samplingarchive): $(stamp) FORCE
	+$(MAKE) -C "$(samplinglib)" libsampling.a BUILD="$$(realpath --relative-to="$(samplinglib)" "$(samplingbuild)")" CF90="$(CF90)" FFLAGS="-c $(FFLAGS)"

$(objdir)/%.o: %.F90 MODEL.CPP makefile $(stamp) $(analysisarchive) $(samplingarchive)
	cat MODEL.CPP "$<" | $(CPP) -traditional -P $(CPPARCH) $(CPPMODEL) $(CPPFLAGS) > "$(objdir)/$*.f90"
	cd "$(objdir)" && $(CF90) $(FFLAGS) $(F90FLG) -I"$(analysisbuild)" -I"$(samplingbuild)" -c "$*.f90" -o "$*.o"

$(exe): $(OBJECTS) $(analysisarchive) $(samplingarchive)
	$(LD) $(LINKFLAGS) -o "$@" $(OBJECTS) "$(analysisarchive)" "$(samplingarchive)" $(LIBDIR) $(LIBS)

$(regression): $(testobjects) $(analysisarchive) $(samplingarchive)
	$(LD) $(LINKFLAGS) -o "$@" $(testobjects) "$(analysisarchive)" "$(samplingarchive)" $(LIBDIR) $(LIBS)

check: $(regression) $(exe)
	"$(regression)"
	bash smoke.sh "$(exe)" "$(abspath ../config)"

run: $(exe)
	mkdir -p "$(RUN_DIR)"
	cd "$(RUN_DIR)" && "$(exe)" $(if $(CONFIG),"$(abspath $(CONFIG))")

install: $(exe)
	mkdir -p "$(BINDIR)"
	install -m 755 "$(exe)" "$(BINDIR)/$(TARGET)"

clean:
	rm -rf "$(objdir)" "$(analysisbuild)" "$(samplingbuild)"
	rm -f "$(exe)" "$(regression)" "$(stamp)"
