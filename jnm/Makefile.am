lib_LIBRARIES = libgpdf.a
libgpdf_a_SOURCES = wofzwh2.f cpolyev2.f utils.f cbj0.f inmzpd.f knmzpd.f
libgpdf_a_CFLAGS = -fPIC -I./
libgpdf_a_FFLAGS = -I./ -fPIC -fimplicit-none -fbounds-check
libgpdf_a_INCLUDES=$(all_includes)
EXTRA_DIST=
include_HEADERS=
noinst_HEADERS=doxy.cfg
SUBDIRS = quadp
ACLOCAL_AMFLAGS = -I m4

noinst_PROGRAMS = test

test_SOURCES = test.f
test_LDADD = -L./ -L./quadp -lgpdf -lquadp -lgfortran
test_CFLAGS = -I./
test_FFLAGS = -I./ -fPIC -fimplicit-none -fbounds-check
test_DEPENDENCIES = ./libgpdf.a

# ---- Wrappers Python generes avec f2py ----
# Chemins absolus : le backend meson de f2py compile dans un sous-dossier
# temporaire (bbdir), donc "-L." et "-Lquadp" y pointent au mauvais endroit.
F2PY_LIBS = -L$(abs_builddir) -L$(abs_builddir)/quadp -lgpdf -lquadp -lgfortran

noinst_SCRIPTS = inmzpd.pyf knmzpd.pyf
CLEANFILES = $(noinst_SCRIPTS) inmzpd.stamp knmzpd.stamp *.so

# 1) signatures .pyf : une regle par fichier
inmzpd.pyf: inmzpd.f
	$(F2PY) --overwrite-signature -m inmzpd -h inmzpd.pyf only: inmvec jnmvec inmzpd jnmzpd : $(srcdir)/inmzpd.f

knmzpd.pyf: knmzpd.f
	$(F2PY) --overwrite-signature -m knmzpd -h knmzpd.pyf only: knmvec dknmvec ynmvec knmzpd dknmzpd ynmzpd : $(srcdir)/knmzpd.f

# 2) modules d'extension (.so) : apres la construction des bibliotheques
inmzpd.stamp: inmzpd.pyf libgpdf.a
	$(F2PY) -c inmzpd.pyf $(F2PY_LIBS)
	touch $@

knmzpd.stamp: knmzpd.pyf libgpdf.a
	$(F2PY) -c knmzpd.pyf $(F2PY_LIBS)
	touch $@

all-local: inmzpd.stamp knmzpd.stamp
