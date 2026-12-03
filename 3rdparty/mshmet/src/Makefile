include ../ff-flags

MSHMETDIR =  $(abs_top_builddir)/3rdparty/mshmet/src
# working dirs
EXEDIR = #$(MSHMETDIR)/executable
SRCDIR = $(MSHMETDIR)/sourceslib
OBJDIR = $(MSHMETDIR)/objects/$(ARCHI)
ARCDIR = $(MSHMETDIR)/archives
DIRDIR = $(EXEDIR) $(OBJDIR) $(ARCDIR)
VPATH  = $(SRCDIR)
INCDIR = -I$(MSHMETDIR)/sourceslib/ -I$(abs_top_builddir)/src/libMesh/
LDLDIR = -L$(abs_top_builddir)/src/libMesh/ -lMesh

# objects list
src    = $(wildcard $(SRCDIR)/*.c)
header = $(wildcard $(SRCDIR)/*.h)
objs   = $(patsubst $(SRCDIR)%,$(OBJDIR)%,$(src:.c=.o)) $(OBJDIR)/chrono.o
# the chronograph of libMesh compiled in libmshmet with renamed symbols: libmshmet does not need libMesh, and
# its chrono/tminit (struct mytime of chrono.h) do not clash with the ones of libmmg (another struct mytime)
CHRONO = -Dchrono=mshmet_chrono -Dtminit=mshmet_tminit -Dgttime=mshmet_gttime
prog   = mshmet
lib    = $(OBJDIR)/libmshmet.a

#.SILENT:

$(OBJDIR)/%.o: $(SRCDIR)/%.c
	$(CC) $(OPT64) $(INCDIR) $(CFLAGS) $(CHRONO) -DSERIAL -c $< -o $@

$(EXEDIR)/$(prog):$(DIRDIR) $(objs)
	echo "#define COMPIL " '"' `date` '"' > $(SRCDIR)/compil.date
	#$(CC) -c $(CFLAGS) $(INCDIR) $(SRCDIR)/mshmet.c -o $(OBJDIR)/mshmet.o
	#$(CC) $(LDFLAGS) $(OPT64) $(LDLDIR) $(objs) -o $@ -lm
	$(AR) $(ARFLAGS) $(lib) $(objs)
	$(RANLIB) $(lib)
$(SRCDIR)/mshmetlib.c:$(SRCDIR)/compil.date

$(SRCDIR)/compil.date:	
	echo "#define COMPIL " '"' `date` '"' > $(SRCDIR)/compil.date
	
# Makefile in the dependencies: the objects are compiled again when the flags change (CHRONO)
$(objs):$(header) Makefile

$(OBJDIR)/chrono.o: $(abs_top_builddir)/src/libMesh/chrono.c
	$(CC) $(OPT64) $(INCDIR) $(CFLAGS) $(CHRONO) -c $< -o $@

$(DIRDIR):
	@[ -d $@ ] || mkdir $@

clean:
	-rm $(objs) $(EXEDIR)/$(prog)


target: $(EXEDIR)/$(prog)
