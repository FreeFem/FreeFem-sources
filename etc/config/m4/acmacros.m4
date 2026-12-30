# Checks whether a compiler accepts a given flag
# ----------------------------------------------

# $1 = compiler name
# $2 = flag
# $3 = make macro containing flags for that compiler
# $4 = optional shell variable for the result
# Note: changes AC_LANG()

AC_DEFUN([CHECK_COMPILE_FLAG],
	[AC_MSG_CHECKING(whether the $1 compiler accepts $2)
	check_save_flags="$$3"
	AC_LANG_PUSH($1)
	$3="$$3 $2"

	# The program needs to contain something for the test source
	# file to be created by autoconf.

	# Some options really need to be linked (not only compiled) to
	# check whether they work.

	AC_LINK_IFELSE([ifelse($1,Fortran 77,
[       program x
       end],
			[AC_LANG_PROGRAM])],
		check_flag_ok=yes,
		check_flag_ok=no)
	AC_MSG_RESULT($check_flag_ok)
	if test "$check_flag_ok" = no;
	then
		$3="$check_save_flags"
	fi
	m4_ifval([$4], [$4="$check_flag_ok"])

	AC_LANG_POP($1)
])

# Look up a configure-only tool without exporting its path to every Makefile.
# Search the whole PATH for each name in order (h5cc before h5pcc).
AC_DEFUN([FF_PATH_PROGS], [
    AC_CACHE_CHECK([for $2], [ac_cv_path_$1], [
        for ff_prog in $2; do
            AC_PATH_PROGS_FEATURE_CHECK([$1], [$ff_prog],
                [ac_cv_path_$1=$ac_path_$1
                 ac_path_$1_found=:])
            test -n "$ac_cv_path_$1" && break
        done
        m4_ifval([$3], [test -n "$ac_cv_path_$1" || ac_cv_path_$1="$3"])
    ])
    $1=$ac_cv_path_$1
])
