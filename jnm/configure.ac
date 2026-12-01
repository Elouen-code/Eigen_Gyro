#                                               -*- Autoconf -*-
# Process this file with autoconf to produce a configure script.

AC_PREREQ([2.73])

AC_INIT([ieps_gpdf],[0.1],[ogurcan@lpp.polytechnique.fr])

AM_INIT_AUTOMAKE([-Wall -Werror foreign])

# Checks for programs.
AC_PROG_CC
AC_PROG_F77
AM_PROG_AR
AC_PROG_RANLIB
AM_PROG_CC_C_O

CFLAG=""
FFLAGS=""

AC_ARG_ENABLE(debug, AS_HELP_STRING([--enable-debug],[enables debugging]), ok=$enableval, ok=no)
if test "$ok" = "yes"; then
	AC_DEFINE(INMJNM_DEBUG,1,[define to enable debugging code.])
	CFLAGS="$CFLAGS -g -O0"
	FFLAGS="$FFLAGS -g -O0"
else
	CFLAGS="$CFLAGS -Ofast -funroll-loops"
	FFLAGS="$FFLAGS -Ofast -funroll-loops"
fi

AC_ARG_ENABLE(profile, AS_HELP_STRING([--enable-profile],[enables profiling]), ok=$enableval, ok=no)
if test "$ok" = "yes"; then
	AC_DEFINE(INMJNM_PROF,1,[define to enable profiling.])
	CFLAGS="$CFLAGS -pg"
	FFLAGS="$FFLAGS -pg"
fi


# Checks for libraries.

AC_CHECK_LIB([pthread],[main],[],[echo "Error! You need libpthread."
                        echo "see http://xmlsoft.org/"
                        exit -1
                        ])

AC_CHECK_LIB([m],[cos],[],[echo "Error! You need libm."
                        echo  "see www.gnu.org/software/libc/"
                        exit -1
                        ])

AC_CHECK_LIB([gfortran],[main],[],[echo "Error! You need gfortran runtime library."
                        echo  "see http://gcc.gnu.org/fortran/"
                        exit -1
                        ])

# Checks for header files.
m4_warn([obsolete],
[The preprocessor macro 'STDC_HEADERS' is obsolete.
  Except in unusual embedded environments, you can safely include all
  C89 headers unconditionally.])dnl
# Autoupdate added the next two lines to ensure that your configure
# script's behavior did not change.  They are probably safe to remove.
AC_CHECK_INCLUDES_DEFAULT
AC_PROG_EGREP

AC_CHECK_HEADERS([stdlib.h])
#AC_CHECK_HEADERS([omp.h],[CFLAGS+=" -fopenmp"],[])

# Checks for typedefs, structures, and compiler characteristics.
   
AC_PATH_PROG(F2PY, f2py, false)
if test x"$F2PY" = xfalse ; then
   AC_MSG_ERROR([F2PY not found; see README on f2py])
fi
AC_SUBST(F2PY)

# Checks for library functions.
AC_FUNC_MALLOC

#AC_CONFIG_FILES([Makefile])
AC_CONFIG_FILES([Makefile quadp/Makefile])
AC_OUTPUT
