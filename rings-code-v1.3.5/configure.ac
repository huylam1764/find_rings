dnl Process this file with autoconf to produce a configure script.
dnl Created by Sébastien Le Roux.

AC_PREREQ([2.71])

m4_define(rings_major_version, 1)
m4_define(rings_minor_version, 3)
m4_define(rings_patch_version, 5)
m4_define(rings_version, rings_major_version.rings_minor_version.rings_patch_version)
m4_define(rings_url, https://rings-code.sourceforge.net/)
m4_define(rings_tar, rings-code-v)

AC_INIT([rings], [rings_version], [rings@icgm.fr], [rings_tar], [rings_url])

AM_INIT_AUTOMAKE

AC_FC_WRAPPERS

dnl ***************************************************************************
dnl Check for utilities
dnl ***************************************************************************
AC_CHECK_PROG([PKG_CONFIG], [pkg-config], [pkg-config], [no])

dnl -------------- M4 MPI lib check thanks to: ---------------
dnl -------  Steven G. Johnson <stevenj@alum.mit.edu>  -------
dnl --- and Julian C. Cummings <cummings@cacr.caltech.edu> ---
dnl ----------------------------------------------------------

AC_DEFUN([ACX_MPI], [
AC_PREREQ([2.71]) dnl for AC_LANG_CASE

AC_LANG_PUSH([Fortran])
AC_LANG_CASE([Fortran], [
#	AC_REQUIRE([AC_PROG_FC])
#	AC_PROG_FC([xlf95 fort ifort ifc efc f95 g95 pgf95 lf95 ftn xlf90 f90 pgf90 pghpf epcf90 gfortran], [90])
	AC_ARG_VAR(MPIFC,[MPI Fortran compiler command])
	AC_CHECK_PROGS(MPIFC, mpifort mpiifort mpif90 mpxlf95_r mpxlf90_r mpxlf95 mpxlf90 mpf90 cmpif90c, $FC)
	acx_mpi_save_FC="$FC"
	FC="$MPIFC"
	AC_SUBST(MPIFC)
])

if test x = x"$MPILIBS"; then
	AC_MSG_CHECKING([for MPI_Init])
	AC_LINK_IFELSE([AC_LANG_PROGRAM([],[      call MPI_Init])],[MPILIBS=" "
	AC_MSG_RESULT(yes)], [AC_MSG_RESULT(no)])
fi
AC_LANG_CASE([Fortran], [
	if test x = x"$MPILIBS"; then
		AC_CHECK_LIB(fmpi, MPI_Init, [MPILIBS="-lfmpi"])
	fi
	if test x = x"$MPILIBS"; then
		AC_CHECK_LIB(mpichf90, MPI_Init, [MPILIBS="-lmpichf90"])
	fi
])

if test x = x"$MPILIBS"; then
	AC_CHECK_LIB(mpi, MPI_Init, [MPILIBS="-lmpi"])
fi
if test x = x"$MPILIBS"; then
	AC_CHECK_LIB(mpich, MPI_Init, [MPILIBS="-lmpich"])
fi

AC_LANG_CASE([Fortran], [FC="$acx_mpi_save_FC"])

AC_SUBST(MPILIBS)

# Finally, execute ACTION-IF-FOUND/ACTION-IF-NOT-FOUND:
if test x = x"$MPILIBS"; then
	$2
	:
else
	ifelse([$1],,[AC_DEFINE(HAVE_MPI,1,[Define if you have the MPI library.])],[$1])
	:
fi
])dnl ACX_MPI

dnl ----------------------------------------------------------
dnl ----------------------------------------------------------
dnl ----------------------------------------------------------

AC_DEFUN([AC_RINGS_WITH_MPI],[

AC_ARG_WITH([mpi],
AS_HELP_STRING([--with-mpi],[Build the parallel version of the R.I.N.G.S. code])
AS_HELP_STRING([--without-mpi],[This is the default - Serial version of the R.I.N.G.S. code])
,[
	if test "$with_mpi" = "yes" ; then
		ACX_MPI([
			use_mpi=yes
			FC="$MPIFC"
			fcflags_save="$FCFLAGS"
			AC_PROG_FC([$FC], [90])
			FCFLAGS="$fcflags_save"
		],[
			AC_MSG_ERROR([Cannot compile MPI program])
		])
	else
		use_mpi=no
	fi
],[
		use_mpi=no
])

])dnl end of AC_RINGS_WITH_MPI

AC_RINGS_WITH_MPI

AC_FC_SRCEXT(f90, FCFLAGS_f90="$FCFLAGS_f90 $FCFLAGS", AC_MSG_ERROR([Cannot compile .f90 files]))
AC_FC_SRCEXT(F90, FCFLAGS_F90="$FCFLAGS_F90 $FCFLAGS", AC_MSG_ERROR([Cannot compile .F90 files]))

if test "$use_mpi" = "yes" ; then
	AC_DEFINE([MPI], [1], [Activate MPI preprocessor actions])
	echo "#define MPI 1"  > src/header-mpi.h
	MPILIBS=`which $MPIFC|sed -e 's/\/bin\/'$MPIFC'//1'` 
	echo "#define MPILIBS '"$MPILIBS"'" >> src/header-mpi.h
else
	fcflags_save="$FCFLAGS"
	AC_PROG_FC([xlf95 fort ifort ifc efc f95 g95 pgf95 lf95 ftn xlf90 f90 pgf90 pghpf epcf90 gfortran gfortran-4 gfortran-4.exe], [90])
	FCFLAGS="$fcflags_save"
	echo " " > src/header-mpi.h
fi

#the_compiler_is_IBMS=no
#if test "$FC" = "xlf90" ; then
#	the_compiler_is_IBMS=yes
#fi
#if test "$FC" = "xlf95" ; then
#	the_compiler_is_IBMS=yes
#fi
#if test "$FC" = "mpxlf90" ; then
#	the_compiler_is_IBMS=yes
#fi
#if test "$FC" = "mpxlf95" ; then
#	the_compiler_is_IBMS=yes
#fi
#if test "$FC" = "mpxlf90_r" ; then
#	the_compiler_is_IBMS=yes
#fi
#if test "$FC" = "mpxlf95_r" ; then
#	the_compiler_is_IBMS=yes
#fi

#if test "$the_compiler_is_IBMS" = "yes" ; then
#	FDEFS="-WF,"
#else
	FDEFS="$DEFS"
#fi
AC_SUBST([FDEFS])

AC_DEFUN([AX_CHECK_COMPILER_FLAGS],
[AC_PREREQ([2.71]) dnl for _AC_LANG_PREFIX
AC_MSG_CHECKING([whether _AC_LANG compiler accepts $1])
dnl Some hackery here since AC_CACHE_VAL can't handle a non-literal varname:
AS_LITERAL_IF([$1],
  [AC_CACHE_VAL(AS_TR_SH(ax_cv_[]_AC_LANG_ABBREV[]_flags_$1), [
      ax_save_FLAGS=$[]_AC_LANG_PREFIX[]FLAGS
      _AC_LANG_PREFIX[]FLAGS="$1"
      AC_COMPILE_IFELSE([AC_LANG_PROGRAM()],
        AS_TR_SH(ax_cv_[]_AC_LANG_ABBREV[]_flags_$1)=yes,
        AS_TR_SH(ax_cv_[]_AC_LANG_ABBREV[]_flags_$1)=no)
      _AC_LANG_PREFIX[]FLAGS=$ax_save_FLAGS])],
  [ax_save_FLAGS=$[]_AC_LANG_PREFIX[]FLAGS
   _AC_LANG_PREFIX[]FLAGS="$1"
   AC_COMPILE_IFELSE([AC_LANG_PROGRAM()],
     eval AS_TR_SH(ax_cv_[]_AC_LANG_ABBREV[]_flags_$1)=yes,
     eval AS_TR_SH(ax_cv_[]_AC_LANG_ABBREV[]_flags_$1)=no)
   _AC_LANG_PREFIX[]FLAGS=$ax_save_FLAGS])
eval ax_check_compiler_flags=$AS_TR_SH(ax_cv_[]_AC_LANG_ABBREV[]_flags_$1)
AC_MSG_RESULT($ax_check_compiler_flags)
if test "x$ax_check_compiler_flags" = xyes; then
        m4_default([$2], :)
else
        m4_default([$3], :)
fi
])dnl AX_CHECK_COMPILER_FLAGS

AX_CHECK_COMPILER_FLAGS([$FCFLAGS])

AC_FC_LIBRARY_LDFLAGS
AC_FC_FREEFORM
AC_LANG_POP([Fortran])

echo "#define PACKAGE '"$PACKAGE"'" > src/version.h
echo "#define VERSION '"$VERSION"'" >> src/version.h
echo "#define PACKAGE_BUGREPORT '"$PACKAGE_BUGREPORT"'" >> src/version.h
echo "#define FC '"$FC"'" >> src/version.h
echo "#define FCFLAGS '"$FCFLAGS"'" >> src/version.h

AC_CONFIG_FILES([
 Makefile
 src/Makefile
])

AC_CONFIG_HEADERS([config.h])

AC_OUTPUT

