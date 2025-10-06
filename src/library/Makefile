include ../Makefile.in

F90FILES = dropstring.f90 dropparser.f90
LIBFILE = liblibrary.a

OFILES = $(F90FILES:.f90=.o)
MODFILES = $(F90FILES:.f90=.mod)

%.o : %.mod
.SUFFIXES: .o .f90

$(LIBFILE):$(OFILES) Makefile
	cd $(OBJDIR); $(AR) $(LIBDIR)/$(LIBFILE) $(OFILES); $(RL) $(LIBDIR)/$(LIBFILE)

.f90.o:
	$(F90) $(FLAGS) -c $*.f90 -o $(OBJDIR)/$*.o $(MODFLAGS)

clean:
	cd $(OBJDIR); rm -f $(OFILES)
	cd $(MODDIR); rm -f $(MODFILES)
	cd $(LIBDIR); rm -f $(LIBFILE)
