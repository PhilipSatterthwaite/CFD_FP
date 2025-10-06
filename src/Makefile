include Makefile.in

# Files

CODE = dropsolve
MODULES = library chemistry core
LIBRARIES = core chemistry library

# Targets

default:Makefile Makefile.in
	@make libraries
	@make exe

opt:
	@make "FLAGS = $(OPTFLAGS)"

debug:
	@make "FLAGS = -O0 -g -Wall -fcheck=all -fbacktrace -fopenmp"
# "FLAGS = $(DBGFLAGS)"

exe:	$(MODULES:%=lib%.a)
#	@for i in $(CODE); do $(LD) $(FLAGS) $(OBJDIR)/$$i.o $(LIBRARIES:%=$(LIBDIR)/lib%.a) $(SUNDIALS_LIB) $(SUITESPARSE_LIB) -o $(BINDIR)/$$i $(LDFLAGS); done
	@for i in $(CODE); do $(LD) $(FLAGS) $(OBJDIR)/$$i.o $(LIBRARIES:%=$(LIBDIR)/lib%.a) $(PDRS_LIB) $(LAPACK_LIB) $(BLAS_LIB) $(SUNDIALS_LIB) -o $(BINDIR)/$$i $(LDFLAGS); done
	@for i in $(CODE); do rm $(LIBDIR)/lib$(CODE).a; ar rcvT $(LIBDIR)/lib$(CODE).a $(LIBRARIES:%=$(LIBDIR)/lib%.a); done

libraries:
	@for i in $(MODULES); do make -C $$i; done

clean:
	@for i in $(MODULES); do make clean -C $$i; done
	rm -f $(LIBDIR)/lib$(CODE).a
	rm -f $(BINDIR)/$(CODE)
