CC  ?= gcc
CXX ?= g++

LIBS = -lz -lm -lbz2 -llzma -lpthread -lcurl 

CRYPTO_TRY=$(shell echo 'int main(){}'|$(CXX) -x c++ - -lcrypto 2>/dev/null -o /dev/null; echo $$?)
ifeq "$(CRYPTO_TRY)" "0"
$(info Crypto library is available to link; adding -lcrypto to LIBS)
LIBS += -lcrypto
else
$(info Crypto library is not available to link; will not use -lcrypto)
endif


#if htslib source is defined
ifdef HTSSRC

#if hts source is set to systemwide
ifeq ($(HTSSRC),systemwide)
$(info HTSSRC set to systemwide; assuming systemwide installation)
LIBS += -lhts

else

#if hts source path is given
# Adjust $(HTSSRC) to point to your top-level htslib directory
$(info HTSSRC defined: $(HTSSRC))
CPPFLAGS += -I"$(realpath $(HTSSRC))"
LIBHTS := $(HTSSRC)/libhts.a
LIBS := $(LIBHTS) $(LIBS)

endif

#if htssrc not defined
else

$(info HTSSRC not defined; using ./htslib (newest htslib develop, fetched by make))
$(info Use `make HTSSRC=/path/to/htslib` to build ngsBriggs using a local htslib installation)
$(info Use `make HTSSRC=systemwide` to build ngsBriggs using the systemwide htslib installation)


HTSSRC := $(CURDIR)/htslib
CPPFLAGS += -I$(HTSSRC)
LIBHTS := $(HTSSRC)/libhts.a
LIBS := $(LIBHTS) $(LIBS)
HTSLIB_DEP := .htslib

endif

HTSLIB_URL    = https://github.com/samtools/htslib.git
HTSLIB_BRANCH = develop

.PHONY: .htslib

#always build against the newest htslib develop commit (full clone, so htslib reports its own version correctly):
# - no ./htslib: clone it
# - ./htslib is a git checkout: move it to the newest develop (keep the old one if offline)
# - ./htslib without .git (release tarball): build it as shipped
.htslib:
	@if [ ! -e htslib/Makefile ]; then \
	  git clone --branch $(HTSLIB_BRANCH) --recurse-submodules $(HTSLIB_URL) htslib || exit 1; \
	elif [ -e htslib/.git ]; then \
	  if git -C htslib fetch -q --tags $(HTSLIB_URL) $(HTSLIB_BRANCH); then \
	    git -C htslib checkout -q FETCH_HEAD && git -C htslib submodule update -q --init --recursive || exit 1; \
	  else \
	    echo "Warning: could not fetch htslib $(HTSLIB_BRANCH); building with the existing ./htslib"; \
	  fi; \
	fi
	$(MAKE) -C $(HTSSRC)


#Eigen (header only):
# - make EIGEN=/path/to/eigen   use an existing Eigen (the directory containing Eigen/Core),
#                               e.g. /usr/include/eigen3 or $(brew --prefix eigen)/include/eigen3
# - make                        use ./eigen, cloned by make (Eigen $(EIGEN_BRANCH)) if missing
EIGEN_URL    = https://gitlab.com/libeigen/eigen.git
EIGEN_BRANCH = 3.4.0

ifdef EIGEN
$(info EIGEN defined: $(EIGEN))
else
$(info EIGEN not defined; using ./eigen (Eigen $(EIGEN_BRANCH), fetched by make))
EIGEN := $(CURDIR)/eigen
EIGEN_DEP := .eigen
endif
CPPFLAGS += -I"$(EIGEN)"

.PHONY: .eigen

.eigen:
	@if [ ! -e eigen/Eigen/Core ]; then \
	  git clone --depth 1 --branch $(EIGEN_BRANCH) $(EIGEN_URL) eigen || exit 1; \
	fi



#modied from htslib makefile
FLAGS = -O3 
CPPFLAGS := $(filter-out -DNDEBUG,$(CPPFLAGS))
FLAGS2 = $(CPPFLAGS) $(FLAGS) $(LDFLAGS)

CFLAGS := $(FLAGS2) $(CFLAGS)
CXXFLAGS := $(FLAGS2) $(CXXFLAGS)

OPT=-Wl,-O2
# filter -O2 optimization flag CXXFLAGS
CXXFLAGS := $(filter-out -O2,$(CXXFLAGS))
CXXFLAGS := $(subst $(OPT),,$(CXXFLAGS))

CSRC = $(wildcard *.c)
CXXSRC = $(wildcard *.cpp)
OBJ = $(CSRC:.c=.o) $(CXXSRC:.cpp=.o)

prefix      = /usr/local
exec_prefix = $(prefix)
bindir      = $(exec_prefix)/bin

INSTALL = install
INSTALL_DIR = $(INSTALL) -dm0755
INSTALL_PROGRAM = $(INSTALL) -m0755

PROGRAMS = ngsbriggs

all: $(PROGRAMS) misc

#version, first one found of:
# 1) git checkout: git describe, e.g. v0.0.1 on a tag, v0.0.1-3-gabc1234(-dirty) after it
# 2) source tarball: the VERSION file, which git archive fills in (see .gitattributes)
# 3) unknown
#the release is the tag part of the version, e.g. v0.0.1
ifneq "$(wildcard .git)" ""
PACKAGE_VERSION := $(shell git describe --tags --match 'v[0-9]*' --always --dirty 2>/dev/null)
endif
ifeq "$(PACKAGE_VERSION)" ""
PACKAGE_VERSION := $(shell sed -n 's/^\(v[0-9][^ ]*\).*/\1/p' VERSION 2>/dev/null)
endif
ifeq "$(PACKAGE_VERSION)" ""
PACKAGE_VERSION := unknown
endif
PACKAGE_RELEASE := $(shell echo '$(PACKAGE_VERSION)' | sed -E 's/(-[0-9]+-g[0-9a-f]+)?(-dirty)?$$//')

version.h: $(if $(wildcard version.h),$(if $(findstring "$(PACKAGE_VERSION)",$(shell cat version.h)),,force))

version.h:
	echo '#define NGSBRIGGS_RELEASE "$(PACKAGE_RELEASE)"' > $@
	echo '#define NGSBRIGGS_VERSION "$(PACKAGE_VERSION)"' >> $@

.PHONY: all clean install install-all install-misc misc test

-include $(OBJ:.o=.d)

#objects include htslib and Eigen headers, so ./htslib and ./eigen must be in place first (also with make -j)
$(OBJ): | $(HTSLIB_DEP) $(EIGEN_DEP) version.h

%.o: %.c
	$(CC) -c  $(CFLAGS) $*.c
	$(CC) -MM $(CFLAGS) $*.c >$*.d

%.o: %.cpp
	$(CXX) -c  $(CXXFLAGS) $*.cpp
	$(CXX) -MM $(CXXFLAGS) $*.cpp >$*.d


#relink when htslib was rebuilt (e.g. make moved ./htslib to a newer develop commit)
ifneq "$(LIBHTS)" ""
$(LIBHTS): | $(HTSLIB_DEP) ;
endif

ngsbriggs: version.h $(OBJ) $(LIBHTS)
	$(CXX) $(FLAGS) $(LDFLAGS) -o ngsbriggs *.o $(LIBS)


testclean:
	rm -rf test/output

clean: testclean
	rm  -f *.o *.d $(PROGRAMS) version.h *~

test:
	echo "Running unit tests for ngsBriggs"
	cd test;./testAll.sh 

force:

install: all
	$(INSTALL_DIR) $(DESTDIR)$(bindir)
	$(INSTALL_PROGRAM) $(PROGRAMS) $(DESTDIR)$(bindir)

install-all: install install-misc
