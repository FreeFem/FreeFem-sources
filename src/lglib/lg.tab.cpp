/* A Bison parser, made by GNU Bison 3.8.2.  */

/* Bison implementation for Yacc-like parsers in C

   Copyright (C) 1984, 1989-1990, 2000-2015, 2018-2021 Free Software Foundation,
   Inc.

   This program is free software: you can redistribute it and/or modify
   it under the terms of the GNU General Public License as published by
   the Free Software Foundation, either version 3 of the License, or
   (at your option) any later version.

   This program is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   You should have received a copy of the GNU General Public License
   along with this program.  If not, see <https://www.gnu.org/licenses/>.  */

/* As a special exception, you may create a larger work that contains
   part or all of the Bison parser skeleton and distribute that work
   under terms of your choice, so long as that work isn't itself a
   parser generator using the skeleton or a modified version thereof
   as a parser skeleton.  Alternatively, if you modify or redistribute
   the parser skeleton itself, you may (at your option) remove this
   special exception, which will cause the skeleton and the resulting
   Bison output files to be licensed under the GNU General Public
   License without this special exception.

   This special exception was added by the Free Software Foundation in
   version 2.2 of Bison.  */

/* C LALR(1) parser skeleton written by Richard Stallman, by
   simplifying the original so-called "semantic" parser.  */

/* DO NOT RELY ON FEATURES THAT ARE NOT DOCUMENTED in the manual,
   especially those whose name start with YY_ or yy_.  They are
   private implementation details that can be changed or removed.  */

/* All symbols defined below should begin with yy or YY, to avoid
   infringing on user name space.  This should be done even for local
   variables, as they might otherwise be expanded by user macros.
   There are some unavoidable exceptions within include files to
   define necessary library symbols; they are noted "INFRINGES ON
   USER NAME SPACE" below.  */

/* Identify Bison output, and Bison version.  */
#define YYBISON 30802

/* Bison version string.  */
#define YYBISON_VERSION "3.8.2"

/* Skeleton name.  */
#define YYSKELETON_NAME "yacc.c"

/* Pure parsers.  */
#define YYPURE 0

/* Push parsers.  */
#define YYPUSH 0

/* Pull parsers.  */
#define YYPULL 1


/* Substitute the variable and function names.  */
#define yyparse         lgparse
#define yylex           lglex
#define yyerror         lgerror
#define yydebug         lgdebug
#define yynerrs         lgnerrs
#define yylval          lglval
#define yychar          lgchar

/* First part of user prologue.  */
#line 3 "lg.ypp"

    // -*- Mode : c++ -*-
    //
    // SUMMARY  :
    // USAGE    :
    // ORG      :
    // AUTHOR   : Frederic Hecht
    // E-MAIL   : hecht@ann.jussieu.fr
    //

    /*

     This file is part of Freefem++

     Freefem++ is free software; you can redistribute it and/or modify
     it under the terms of the GNU Lesser General Public License as published by
     the Free Software Foundation; either version 2.1 of the License, or
     (at your option) any later version.

     Freefem++  is distributed in the hope that it will be useful,
     but WITHOUT ANY WARRANTY; without even the implied warranty of
     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
     GNU Lesser General Public License for more details.

     You should have received a copy of the GNU Lesser General Public License
     along with Freefem++; if not, write to the Free Software
     Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA  02110-1301  USA
     */
/*
  bug of clang if optimisation !!!!!
*/
#ifdef   __clang__
#pragma clang optimize off
#endif

#include <config.h>
#include <iostream>
#include  <complex>
#include <string>
  // for reset cout,cin  in windows  dll
#ifdef _WIN32
#include <ext/stdio_filebuf.h>
#include <iostream>
#include <cstdio>
#endif

#include "error.hpp"
class Iden;
#include "strversionnumber.hpp"
#include "InitFunct.hpp"
#ifdef __MWERKS__
#ifdef __INTEL__
#include <malloc.h>
#else
#include <alloca.h>
#endif
#endif
#include "RNM.hpp"

#include "AFunction.hpp"
//  to reserve space to graphical pointer function
#include "rgraph.hpp"
#include "fem.hpp"
#include "FESpacen.hpp"
#include "FESpace.hpp"
#include "MeshPoint.hpp"

#include "lgfem.hpp"
#include "lex.hpp"
#include "environment.hpp"
extern long storageused();
    extern FILE *ThePlotStream;
    extern KN<String> *pkarg;

class Routine;
bool load(string s);

 template <class R,int d> class FE;
 template <class R,int d,int i> class FE_;

extern mylex *zzzfff;
// modif FH for window to have 1 dll  for mpi and none mpi ..
extern  void (*initparallele)(int &, char **&);
extern  void (*init_lgparallele)();
// extern  void (*end_parallele)();
//
#ifdef HAVE_LIBARPACK
  void init_eigenvalue();
#endif

  aType dcltype;
const int nbembtype=10;
aType rettype[nbembtype];
Block * routineinblock[nbembtype]; // Add FH july 2005 pb clean on return
int kkembtype=-1;
int inloopcount=0;

/// <<currentblock>> Block class from [[file:../fflib/AFunction.hpp::Block]]

Block *currentblock;

// Add FH july 2005
//  problem clean variable after break,continue and return.
const int sizeStackOfLoop=100;
Block * StackOfLoop[sizeStackOfLoop];
// end ADD
double CPUcompileInit =0;
//class pfes;
C_F0  fespacetype;
bool fespacecomplex;
int fespacedim;
extern int UnShowAlloc;
int ShowAlloc(const char *s,size_t &);
// <<yylex>> Connection from grammar to lexer object zzzfff [[file:../fflib/lex.hpp::zzzfff]] of class mylex
// [[file:../fflib/lex.hpp::class mylex]]. Method mylex::scan() is implemented at [[file:../fflib/lex.cpp::mylex_scan]]


inline int yylex()  {return zzzfff->scan();}
inline int lineno() {return zzzfff->lineno();}

extern bool withrgraphique;

/// <<fingraphique>>

inline void fingraphique()
 { if(withrgraphique)
   { withrgraphique=false;
    rattente(1);
    closegraphique();
  }}

void lgerror (const char* s) ;


 // mpi ptr to function ...
void (*initparallele)(int &argc, char **& argv)=0 ;
void (*init_lgparallele)()=0;
//void (*end_parallele)()=0;

// Add dec 2014
#include <vector>
typedef void (*AtEnd)();
vector<AtEnd> AtFFEnd;
void ff_finalize()
{
    for (vector<AtEnd>::const_reverse_iterator i=AtFFEnd.rbegin(); i !=AtFFEnd.rend(); ++ i)
    (**i)();
    AtFFEnd.clear();
}
void ff_atend(AtEnd f)
{
    AtFFEnd.push_back(f);
}

#include <csignal>
void signalCPUHandler( int signum ) {
    ff_finalize();
    std::cout << "Cputime limit exceeded:  (" << signum << ") received.\n";
    
    exit(24);
}


#line 242 "lg.tab.cpp"

# ifndef YY_CAST
#  ifdef __cplusplus
#   define YY_CAST(Type, Val) static_cast<Type> (Val)
#   define YY_REINTERPRET_CAST(Type, Val) reinterpret_cast<Type> (Val)
#  else
#   define YY_CAST(Type, Val) ((Type) (Val))
#   define YY_REINTERPRET_CAST(Type, Val) ((Type) (Val))
#  endif
# endif
# ifndef YY_NULLPTR
#  if defined __cplusplus
#   if 201103L <= __cplusplus
#    define YY_NULLPTR nullptr
#   else
#    define YY_NULLPTR 0
#   endif
#  else
#   define YY_NULLPTR ((void*)0)
#  endif
# endif

#include "lg.tab.hpp"
/* Symbol kind.  */
enum yysymbol_kind_t
{
  YYSYMBOL_YYEMPTY = -2,
  YYSYMBOL_YYEOF = 0,                      /* "end of file"  */
  YYSYMBOL_YYerror = 1,                    /* error  */
  YYSYMBOL_YYUNDEF = 2,                    /* "invalid token"  */
  YYSYMBOL_3_ = 3,                         /* ','  */
  YYSYMBOL_4_ = 4,                         /* '='  */
  YYSYMBOL_5_ = 5,                         /* '|'  */
  YYSYMBOL_6_ = 6,                         /* '&'  */
  YYSYMBOL_7_ = 7,                         /* '<'  */
  YYSYMBOL_8_ = 8,                         /* '>'  */
  YYSYMBOL_9_ = 9,                         /* '+'  */
  YYSYMBOL_10_ = 10,                       /* '-'  */
  YYSYMBOL_11_ = 11,                       /* '*'  */
  YYSYMBOL_12_ = 12,                       /* '/'  */
  YYSYMBOL_13_ = 13,                       /* '%'  */
  YYSYMBOL_UNARY = 14,                     /* UNARY  */
  YYSYMBOL_15_ = 15,                       /* '!'  */
  YYSYMBOL_16_ = 16,                       /* '^'  */
  YYSYMBOL_17_ = 17,                       /* '\''  */
  YYSYMBOL_18___ = 18,                     /* '_'  */
  YYSYMBOL_19_ = 19,                       /* '('  */
  YYSYMBOL_20_ = 20,                       /* '['  */
  YYSYMBOL_21_ = 21,                       /* '.'  */
  YYSYMBOL_22_ = 22,                       /* ')'  */
  YYSYMBOL_23_ = 23,                       /* ']'  */
  YYSYMBOL_LNUM = 24,                      /* LNUM  */
  YYSYMBOL_DNUM = 25,                      /* DNUM  */
  YYSYMBOL_CNUM = 26,                      /* CNUM  */
  YYSYMBOL_ID = 27,                        /* ID  */
  YYSYMBOL_FESPACEID = 28,                 /* FESPACEID  */
  YYSYMBOL_IDPARAM = 29,                   /* IDPARAM  */
  YYSYMBOL_STRING = 30,                    /* STRING  */
  YYSYMBOL_ENDOFFILE = 31,                 /* ENDOFFILE  */
  YYSYMBOL_INCLUDE = 32,                   /* INCLUDE  */
  YYSYMBOL_LOAD = 33,                      /* LOAD  */
  YYSYMBOL_BIDON = 34,                     /* BIDON  */
  YYSYMBOL_FOR = 35,                       /* FOR  */
  YYSYMBOL_WHILE = 36,                     /* WHILE  */
  YYSYMBOL_IF = 37,                        /* IF  */
  YYSYMBOL_ELSE = 38,                      /* ELSE  */
  YYSYMBOL_BREAK = 39,                     /* BREAK  */
  YYSYMBOL_CONTINUE = 40,                  /* CONTINUE  */
  YYSYMBOL_RETURN = 41,                    /* RETURN  */
  YYSYMBOL_TRY = 42,                       /* TRY  */
  YYSYMBOL_CATCH = 43,                     /* CATCH  */
  YYSYMBOL_THROW = 44,                     /* THROW  */
  YYSYMBOL_TYPE = 45,                      /* TYPE  */
  YYSYMBOL_FUNCTION = 46,                  /* FUNCTION  */
  YYSYMBOL_FESPACE = 47,                   /* FESPACE  */
  YYSYMBOL_FESPACE1 = 48,                  /* FESPACE1  */
  YYSYMBOL_FESPACE3 = 49,                  /* FESPACE3  */
  YYSYMBOL_FESPACED3 = 50,                 /* FESPACED3  */
  YYSYMBOL_FESPACES = 51,                  /* FESPACES  */
  YYSYMBOL_FESPACEDS = 52,                 /* FESPACEDS  */
  YYSYMBOL_FESPACEL = 53,                  /* FESPACEL  */
  YYSYMBOL_FESPACEDL = 54,                 /* FESPACEDL  */
  YYSYMBOL_VGFESPACE = 55,                 /* VGFESPACE  */
  YYSYMBOL_GFESPACE = 56,                  /* GFESPACE  */
  YYSYMBOL_DOTSTAR = 57,                   /* DOTSTAR  */
  YYSYMBOL_DOTSLASH = 58,                  /* DOTSLASH  */
  YYSYMBOL_AND = 59,                       /* AND  */
  YYSYMBOL_OR = 60,                        /* OR  */
  YYSYMBOL_EQ = 61,                        /* EQ  */
  YYSYMBOL_NE = 62,                        /* NE  */
  YYSYMBOL_LE = 63,                        /* LE  */
  YYSYMBOL_GE = 64,                        /* GE  */
  YYSYMBOL_PLUSPLUS = 65,                  /* PLUSPLUS  */
  YYSYMBOL_MOINSMOINS = 66,                /* MOINSMOINS  */
  YYSYMBOL_SET = 67,                       /* SET  */
  YYSYMBOL_LTLT = 68,                      /* LTLT  */
  YYSYMBOL_PLUSEQ = 69,                    /* PLUSEQ  */
  YYSYMBOL_MOINSEQ = 70,                   /* MOINSEQ  */
  YYSYMBOL_MULEQ = 71,                     /* MULEQ  */
  YYSYMBOL_DIVEQ = 72,                     /* DIVEQ  */
  YYSYMBOL_DOTMULEQ = 73,                  /* DOTMULEQ  */
  YYSYMBOL_DOTDIVEQ = 74,                  /* DOTDIVEQ  */
  YYSYMBOL_GTGT = 75,                      /* GTGT  */
  YYSYMBOL_ARROW = 76,                     /* ARROW  */
  YYSYMBOL_BORDER = 77,                    /* BORDER  */
  YYSYMBOL_SOLVE = 78,                     /* SOLVE  */
  YYSYMBOL_79_ = 79,                       /* ';'  */
  YYSYMBOL_80_ = 80,                       /* '{'  */
  YYSYMBOL_81_ = 81,                       /* '}'  */
  YYSYMBOL_82_ = 82,                       /* ':'  */
  YYSYMBOL_83_ = 83,                       /* '?'  */
  YYSYMBOL_YYACCEPT = 84,                  /* $accept  */
  YYSYMBOL_start = 85,                     /* start  */
  YYSYMBOL_input = 86,                     /* input  */
  YYSYMBOL_instructions = 87,              /* instructions  */
  YYSYMBOL_list_of_id_args = 88,           /* list_of_id_args  */
  YYSYMBOL_list_of_id1 = 89,               /* list_of_id1  */
  YYSYMBOL_id = 90,                        /* id  */
  YYSYMBOL_list_of_dcls = 91,              /* list_of_dcls  */
  YYSYMBOL_parameters_list = 92,           /* parameters_list  */
  YYSYMBOL_type_of_dcl = 93,               /* type_of_dcl  */
  YYSYMBOL_ID_space = 94,                  /* ID_space  */
  YYSYMBOL_ID_array_space = 95,            /* ID_array_space  */
  YYSYMBOL_fespace123 = 96,                /* fespace123  */
  YYSYMBOL_fespace = 97,                   /* fespace  */
  YYSYMBOL_spaceIDa = 98,                  /* spaceIDa  */
  YYSYMBOL_spaceIDb = 99,                  /* spaceIDb  */
  YYSYMBOL_spaceIDs = 100,                 /* spaceIDs  */
  YYSYMBOL_fespace_def = 101,              /* fespace_def  */
  YYSYMBOL_fespace_def_list = 102,         /* fespace_def_list  */
  YYSYMBOL_declaration = 103,              /* declaration  */
  YYSYMBOL_104_1 = 104,                    /* $@1  */
  YYSYMBOL_105_2 = 105,                    /* $@2  */
  YYSYMBOL_106_3 = 106,                    /* $@3  */
  YYSYMBOL_begin = 107,                    /* begin  */
  YYSYMBOL_end = 108,                      /* end  */
  YYSYMBOL_for_loop = 109,                 /* for_loop  */
  YYSYMBOL_while_loop = 110,               /* while_loop  */
  YYSYMBOL_declaration_for = 111,          /* declaration_for  */
  YYSYMBOL_112_4 = 112,                    /* $@4  */
  YYSYMBOL_try = 113,                      /* try  */
  YYSYMBOL_IDfor = 114,                    /* IDfor  */
  YYSYMBOL_instruction = 115,              /* instruction  */
  YYSYMBOL_116_5 = 116,                    /* $@5  */
  YYSYMBOL_catchs = 117,                   /* catchs  */
  YYSYMBOL_bornes = 118,                   /* bornes  */
  YYSYMBOL_border_expr = 119,              /* border_expr  */
  YYSYMBOL_Expr = 120,                     /* Expr  */
  YYSYMBOL_unop = 121,                     /* unop  */
  YYSYMBOL_no_comma_expr = 122,            /* no_comma_expr  */
  YYSYMBOL_no_set_expr = 123,              /* no_set_expr  */
  YYSYMBOL_no_ternary_expr = 124,          /* no_ternary_expr  */
  YYSYMBOL_sub_script_expr = 125,          /* sub_script_expr  */
  YYSYMBOL_parameterstype = 126,           /* parameterstype  */
  YYSYMBOL_parameters = 127,               /* parameters  */
  YYSYMBOL_array = 128,                    /* array  */
  YYSYMBOL_FEarray = 129,                  /* FEarray  */
  YYSYMBOL_unary_expr = 130,               /* unary_expr  */
  YYSYMBOL_pow_expr = 131,                 /* pow_expr  */
  YYSYMBOL_primaryp = 132,                 /* primaryp  */
  YYSYMBOL_primary = 133                   /* primary  */
};
typedef enum yysymbol_kind_t yysymbol_kind_t;




#ifdef short
# undef short
#endif

/* On compilers that do not define __PTRDIFF_MAX__ etc., make sure
   <limits.h> and (if available) <stdint.h> are included
   so that the code can choose integer types of a good width.  */

#ifndef __PTRDIFF_MAX__
# include <limits.h> /* INFRINGES ON USER NAME SPACE */
# if defined __STDC_VERSION__ && 199901 <= __STDC_VERSION__
#  include <stdint.h> /* INFRINGES ON USER NAME SPACE */
#  define YY_STDINT_H
# endif
#endif

/* Narrow types that promote to a signed type and that can represent a
   signed or unsigned integer of at least N bits.  In tables they can
   save space and decrease cache pressure.  Promoting to a signed type
   helps avoid bugs in integer arithmetic.  */

#ifdef __INT_LEAST8_MAX__
typedef __INT_LEAST8_TYPE__ yytype_int8;
#elif defined YY_STDINT_H
typedef int_least8_t yytype_int8;
#else
typedef signed char yytype_int8;
#endif

#ifdef __INT_LEAST16_MAX__
typedef __INT_LEAST16_TYPE__ yytype_int16;
#elif defined YY_STDINT_H
typedef int_least16_t yytype_int16;
#else
typedef short yytype_int16;
#endif

/* Work around bug in HP-UX 11.23, which defines these macros
   incorrectly for preprocessor constants.  This workaround can likely
   be removed in 2023, as HPE has promised support for HP-UX 11.23
   (aka HP-UX 11i v2) only through the end of 2022; see Table 2 of
   <https://h20195.www2.hpe.com/V2/getpdf.aspx/4AA4-7673ENW.pdf>.  */
#ifdef __hpux
# undef UINT_LEAST8_MAX
# undef UINT_LEAST16_MAX
# define UINT_LEAST8_MAX 255
# define UINT_LEAST16_MAX 65535
#endif

#if defined __UINT_LEAST8_MAX__ && __UINT_LEAST8_MAX__ <= __INT_MAX__
typedef __UINT_LEAST8_TYPE__ yytype_uint8;
#elif (!defined __UINT_LEAST8_MAX__ && defined YY_STDINT_H \
       && UINT_LEAST8_MAX <= INT_MAX)
typedef uint_least8_t yytype_uint8;
#elif !defined __UINT_LEAST8_MAX__ && UCHAR_MAX <= INT_MAX
typedef unsigned char yytype_uint8;
#else
typedef short yytype_uint8;
#endif

#if defined __UINT_LEAST16_MAX__ && __UINT_LEAST16_MAX__ <= __INT_MAX__
typedef __UINT_LEAST16_TYPE__ yytype_uint16;
#elif (!defined __UINT_LEAST16_MAX__ && defined YY_STDINT_H \
       && UINT_LEAST16_MAX <= INT_MAX)
typedef uint_least16_t yytype_uint16;
#elif !defined __UINT_LEAST16_MAX__ && USHRT_MAX <= INT_MAX
typedef unsigned short yytype_uint16;
#else
typedef int yytype_uint16;
#endif

#ifndef YYPTRDIFF_T
# if defined __PTRDIFF_TYPE__ && defined __PTRDIFF_MAX__
#  define YYPTRDIFF_T __PTRDIFF_TYPE__
#  define YYPTRDIFF_MAXIMUM __PTRDIFF_MAX__
# elif defined PTRDIFF_MAX
#  ifndef ptrdiff_t
#   include <stddef.h> /* INFRINGES ON USER NAME SPACE */
#  endif
#  define YYPTRDIFF_T ptrdiff_t
#  define YYPTRDIFF_MAXIMUM PTRDIFF_MAX
# else
#  define YYPTRDIFF_T long
#  define YYPTRDIFF_MAXIMUM LONG_MAX
# endif
#endif

#ifndef YYSIZE_T
# ifdef __SIZE_TYPE__
#  define YYSIZE_T __SIZE_TYPE__
# elif defined size_t
#  define YYSIZE_T size_t
# elif defined __STDC_VERSION__ && 199901 <= __STDC_VERSION__
#  include <stddef.h> /* INFRINGES ON USER NAME SPACE */
#  define YYSIZE_T size_t
# else
#  define YYSIZE_T unsigned
# endif
#endif

#define YYSIZE_MAXIMUM                                  \
  YY_CAST (YYPTRDIFF_T,                                 \
           (YYPTRDIFF_MAXIMUM < YY_CAST (YYSIZE_T, -1)  \
            ? YYPTRDIFF_MAXIMUM                         \
            : YY_CAST (YYSIZE_T, -1)))

#define YYSIZEOF(X) YY_CAST (YYPTRDIFF_T, sizeof (X))


/* Stored state numbers (used for stacks). */
typedef yytype_int16 yy_state_t;

/* State numbers in computations.  */
typedef int yy_state_fast_t;

#ifndef YY_
# if defined YYENABLE_NLS && YYENABLE_NLS
#  if ENABLE_NLS
#   include <libintl.h> /* INFRINGES ON USER NAME SPACE */
#   define YY_(Msgid) dgettext ("bison-runtime", Msgid)
#  endif
# endif
# ifndef YY_
#  define YY_(Msgid) Msgid
# endif
#endif


#ifndef YY_ATTRIBUTE_PURE
# if defined __GNUC__ && 2 < __GNUC__ + (96 <= __GNUC_MINOR__)
#  define YY_ATTRIBUTE_PURE __attribute__ ((__pure__))
# else
#  define YY_ATTRIBUTE_PURE
# endif
#endif

#ifndef YY_ATTRIBUTE_UNUSED
# if defined __GNUC__ && 2 < __GNUC__ + (7 <= __GNUC_MINOR__)
#  define YY_ATTRIBUTE_UNUSED __attribute__ ((__unused__))
# else
#  define YY_ATTRIBUTE_UNUSED
# endif
#endif

/* Suppress unused-variable warnings by "using" E.  */
#if ! defined lint || defined __GNUC__
# define YY_USE(E) ((void) (E))
#else
# define YY_USE(E) /* empty */
#endif

/* Suppress an incorrect diagnostic about yylval being uninitialized.  */
#if defined __GNUC__ && ! defined __ICC && 406 <= __GNUC__ * 100 + __GNUC_MINOR__
# if __GNUC__ * 100 + __GNUC_MINOR__ < 407
#  define YY_IGNORE_MAYBE_UNINITIALIZED_BEGIN                           \
    _Pragma ("GCC diagnostic push")                                     \
    _Pragma ("GCC diagnostic ignored \"-Wuninitialized\"")
# else
#  define YY_IGNORE_MAYBE_UNINITIALIZED_BEGIN                           \
    _Pragma ("GCC diagnostic push")                                     \
    _Pragma ("GCC diagnostic ignored \"-Wuninitialized\"")              \
    _Pragma ("GCC diagnostic ignored \"-Wmaybe-uninitialized\"")
# endif
# define YY_IGNORE_MAYBE_UNINITIALIZED_END      \
    _Pragma ("GCC diagnostic pop")
#else
# define YY_INITIAL_VALUE(Value) Value
#endif
#ifndef YY_IGNORE_MAYBE_UNINITIALIZED_BEGIN
# define YY_IGNORE_MAYBE_UNINITIALIZED_BEGIN
# define YY_IGNORE_MAYBE_UNINITIALIZED_END
#endif
#ifndef YY_INITIAL_VALUE
# define YY_INITIAL_VALUE(Value) /* Nothing. */
#endif

#if defined __cplusplus && defined __GNUC__ && ! defined __ICC && 6 <= __GNUC__
# define YY_IGNORE_USELESS_CAST_BEGIN                          \
    _Pragma ("GCC diagnostic push")                            \
    _Pragma ("GCC diagnostic ignored \"-Wuseless-cast\"")
# define YY_IGNORE_USELESS_CAST_END            \
    _Pragma ("GCC diagnostic pop")
#endif
#ifndef YY_IGNORE_USELESS_CAST_BEGIN
# define YY_IGNORE_USELESS_CAST_BEGIN
# define YY_IGNORE_USELESS_CAST_END
#endif


#define YY_ASSERT(E) ((void) (0 && (E)))

#if !defined yyoverflow

/* The parser invokes alloca or malloc; define the necessary symbols.  */

# ifdef YYSTACK_USE_ALLOCA
#  if YYSTACK_USE_ALLOCA
#   ifdef __GNUC__
#    define YYSTACK_ALLOC __builtin_alloca
#   elif defined __BUILTIN_VA_ARG_INCR
#    include <alloca.h> /* INFRINGES ON USER NAME SPACE */
#   elif defined _AIX
#    define YYSTACK_ALLOC __alloca
#   elif defined _MSC_VER
#    include <malloc.h> /* INFRINGES ON USER NAME SPACE */
#    define alloca _alloca
#   else
#    define YYSTACK_ALLOC alloca
#    if ! defined _ALLOCA_H && ! defined EXIT_SUCCESS
#     include <stdlib.h> /* INFRINGES ON USER NAME SPACE */
      /* Use EXIT_SUCCESS as a witness for stdlib.h.  */
#     ifndef EXIT_SUCCESS
#      define EXIT_SUCCESS 0
#     endif
#    endif
#   endif
#  endif
# endif

# ifdef YYSTACK_ALLOC
   /* Pacify GCC's 'empty if-body' warning.  */
#  define YYSTACK_FREE(Ptr) do { /* empty */; } while (0)
#  ifndef YYSTACK_ALLOC_MAXIMUM
    /* The OS might guarantee only one guard page at the bottom of the stack,
       and a page size can be as small as 4096 bytes.  So we cannot safely
       invoke alloca (N) if N exceeds 4096.  Use a slightly smaller number
       to allow for a few compiler-allocated temporary stack slots.  */
#   define YYSTACK_ALLOC_MAXIMUM 4032 /* reasonable circa 2006 */
#  endif
# else
#  define YYSTACK_ALLOC YYMALLOC
#  define YYSTACK_FREE YYFREE
#  ifndef YYSTACK_ALLOC_MAXIMUM
#   define YYSTACK_ALLOC_MAXIMUM YYSIZE_MAXIMUM
#  endif
#  if (defined __cplusplus && ! defined EXIT_SUCCESS \
       && ! ((defined YYMALLOC || defined malloc) \
             && (defined YYFREE || defined free)))
#   include <stdlib.h> /* INFRINGES ON USER NAME SPACE */
#   ifndef EXIT_SUCCESS
#    define EXIT_SUCCESS 0
#   endif
#  endif
#  ifndef YYMALLOC
#   define YYMALLOC malloc
#   if ! defined malloc && ! defined EXIT_SUCCESS
void *malloc (YYSIZE_T); /* INFRINGES ON USER NAME SPACE */
#   endif
#  endif
#  ifndef YYFREE
#   define YYFREE free
#   if ! defined free && ! defined EXIT_SUCCESS
void free (void *); /* INFRINGES ON USER NAME SPACE */
#   endif
#  endif
# endif
#endif /* !defined yyoverflow */

#if (! defined yyoverflow \
     && (! defined __cplusplus \
         || (defined YYSTYPE_IS_TRIVIAL && YYSTYPE_IS_TRIVIAL)))

/* A type that is properly aligned for any stack member.  */
union yyalloc
{
  yy_state_t yyss_alloc;
  YYSTYPE yyvs_alloc;
};

/* The size of the maximum gap between one aligned stack and the next.  */
# define YYSTACK_GAP_MAXIMUM (YYSIZEOF (union yyalloc) - 1)

/* The size of an array large to enough to hold all stacks, each with
   N elements.  */
# define YYSTACK_BYTES(N) \
     ((N) * (YYSIZEOF (yy_state_t) + YYSIZEOF (YYSTYPE)) \
      + YYSTACK_GAP_MAXIMUM)

# define YYCOPY_NEEDED 1

/* Relocate STACK from its old location to the new one.  The
   local variables YYSIZE and YYSTACKSIZE give the old and new number of
   elements in the stack, and YYPTR gives the new location of the
   stack.  Advance YYPTR to a properly aligned location for the next
   stack.  */
# define YYSTACK_RELOCATE(Stack_alloc, Stack)                           \
    do                                                                  \
      {                                                                 \
        YYPTRDIFF_T yynewbytes;                                         \
        YYCOPY (&yyptr->Stack_alloc, Stack, yysize);                    \
        Stack = &yyptr->Stack_alloc;                                    \
        yynewbytes = yystacksize * YYSIZEOF (*Stack) + YYSTACK_GAP_MAXIMUM; \
        yyptr += yynewbytes / YYSIZEOF (*yyptr);                        \
      }                                                                 \
    while (0)

#endif

#if defined YYCOPY_NEEDED && YYCOPY_NEEDED
/* Copy COUNT objects from SRC to DST.  The source and destination do
   not overlap.  */
# ifndef YYCOPY
#  if defined __GNUC__ && 1 < __GNUC__
#   define YYCOPY(Dst, Src, Count) \
      __builtin_memcpy (Dst, Src, YY_CAST (YYSIZE_T, (Count)) * sizeof (*(Src)))
#  else
#   define YYCOPY(Dst, Src, Count)              \
      do                                        \
        {                                       \
          YYPTRDIFF_T yyi;                      \
          for (yyi = 0; yyi < (Count); yyi++)   \
            (Dst)[yyi] = (Src)[yyi];            \
        }                                       \
      while (0)
#  endif
# endif
#endif /* !YYCOPY_NEEDED */

/* YYFINAL -- State number of the termination state.  */
#define YYFINAL  124
/* YYLAST -- Last index in YYTABLE.  */
#define YYLAST   2017

/* YYNTOKENS -- Number of terminals.  */
#define YYNTOKENS  84
/* YYNNTS -- Number of nonterminals.  */
#define YYNNTS  50
/* YYNRULES -- Number of rules.  */
#define YYNRULES  291
/* YYNSTATES -- Number of states.  */
#define YYNSTATES  564

/* YYMAXUTOK -- Last valid token kind.  */
#define YYMAXUTOK   313


/* YYTRANSLATE(TOKEN-NUM) -- Symbol number corresponding to TOKEN-NUM
   as returned by yylex, with out-of-bounds checking.  */
#define YYTRANSLATE(YYX)                                \
  (0 <= (YYX) && (YYX) <= YYMAXUTOK                     \
   ? YY_CAST (yysymbol_kind_t, yytranslate[YYX])        \
   : YYSYMBOL_YYUNDEF)

/* YYTRANSLATE[TOKEN-NUM] -- Symbol number corresponding to TOKEN-NUM
   as returned by yylex.  */
static const yytype_int8 yytranslate[] =
{
       0,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,    15,     2,     2,     2,    13,     6,    17,
      19,    22,    11,     9,     3,    10,    21,    12,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,    82,    79,
       7,     4,     8,    83,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,    20,     2,    23,    16,    18,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,    80,     5,    81,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     1,     2,    14,    24,
      25,    26,    27,    28,    29,    30,    31,    32,    33,    34,
      35,    36,    37,    38,    39,    40,    41,    42,    43,    44,
      45,    46,    47,    48,    49,    50,    51,    52,    53,    54,
      55,    56,    57,    58,    59,    60,    61,    62,    63,    64,
      65,    66,    67,    68,    69,    70,    71,    72,    73,    74,
      75,    76,    77,    78
};

#if YYDEBUG
/* YYRLINE[YYN] -- Source line where rule number YYN was defined.  */
static const yytype_int16 yyrline[] =
{
       0,   342,   342,   412,   416,   417,   423,   424,   425,   426,
     427,   428,   429,   430,   431,   432,   433,   434,   435,   436,
     437,   438,   439,   440,   441,   442,   443,   444,   445,   446,
     447,   448,   449,   450,   451,   452,   453,   454,   455,   456,
     457,   458,   459,   460,   463,   464,   469,   469,   469,   469,
     469,   469,   469,   469,   469,   472,   473,   474,   475,   481,
     482,   483,   484,   485,   486,   487,   488,   489,   490,   491,
     492,   493,   494,   495,   496,   497,   498,   499,   504,   505,
     506,   507,   508,   509,   510,   511,   515,   516,   517,   518,
     519,   520,   524,   525,   530,   531,   532,   533,   534,   535,
     536,   537,   538,   539,   542,   543,   548,   549,   551,   552,
     554,   555,   558,   561,   565,   566,   569,   569,   570,   571,
     572,   574,   573,   590,   589,   599,   600,   604,   606,   610,
     610,   613,   615,   616,   617,   619,   620,   621,   622,   623,
     624,   626,   625,   631,   632,   636,   637,   638,   639,   644,
     646,   649,   653,   657,   664,   667,   675,   683,   690,   691,
     695,   696,   697,   698,   699,   703,   704,   705,   706,   707,
     708,   709,   710,   715,   716,   717,   718,   722,   723,   724,
     725,   726,   727,   728,   729,   730,   731,   732,   733,   734,
     735,   736,   737,   738,   739,   740,   741,   745,   746,   747,
     748,   753,   757,   758,   759,   760,   761,   762,   763,   764,
     765,   766,   767,   768,   769,   770,   771,   772,   773,   774,
     775,   776,   777,   778,   781,   784,   785,   788,   789,   790,
     791,   792,   793,   794,   795,   796,   797,   798,   799,   800,
     801,   802,   803,   804,   805,   806,   807,   808,   809,   810,
     811,   815,   816,   820,   821,   822,   826,   827,   835,   839,
     840,   841,   842,   847,   849,   850,   851,   852,   853,   854,
     855,   856,   857,   858,   859,   860,   861,   862,   863,   864,
     865,   866,   867,   868,   869,   870,   871,   880,   888,   889,
     890,   891
};
#endif

/** Accessing symbol of state STATE.  */
#define YY_ACCESSING_SYMBOL(State) YY_CAST (yysymbol_kind_t, yystos[State])

#if YYDEBUG || 0
/* The user-facing name of the symbol whose (internal) number is
   YYSYMBOL.  No bounds checking.  */
static const char *yysymbol_name (yysymbol_kind_t yysymbol) YY_ATTRIBUTE_UNUSED;

/* YYTNAME[SYMBOL-NUM] -- String name of the symbol SYMBOL-NUM.
   First, the terminals, then, starting at YYNTOKENS, nonterminals.  */
static const char *const yytname[] =
{
  "\"end of file\"", "error", "\"invalid token\"", "','", "'='", "'|'",
  "'&'", "'<'", "'>'", "'+'", "'-'", "'*'", "'/'", "'%'", "UNARY", "'!'",
  "'^'", "'\\''", "'_'", "'('", "'['", "'.'", "')'", "']'", "LNUM", "DNUM",
  "CNUM", "ID", "FESPACEID", "IDPARAM", "STRING", "ENDOFFILE", "INCLUDE",
  "LOAD", "BIDON", "FOR", "WHILE", "IF", "ELSE", "BREAK", "CONTINUE",
  "RETURN", "TRY", "CATCH", "THROW", "TYPE", "FUNCTION", "FESPACE",
  "FESPACE1", "FESPACE3", "FESPACED3", "FESPACES", "FESPACEDS", "FESPACEL",
  "FESPACEDL", "VGFESPACE", "GFESPACE", "DOTSTAR", "DOTSLASH", "AND", "OR",
  "EQ", "NE", "LE", "GE", "PLUSPLUS", "MOINSMOINS", "SET", "LTLT",
  "PLUSEQ", "MOINSEQ", "MULEQ", "DIVEQ", "DOTMULEQ", "DOTDIVEQ", "GTGT",
  "ARROW", "BORDER", "SOLVE", "';'", "'{'", "'}'", "':'", "'?'", "$accept",
  "start", "input", "instructions", "list_of_id_args", "list_of_id1", "id",
  "list_of_dcls", "parameters_list", "type_of_dcl", "ID_space",
  "ID_array_space", "fespace123", "fespace", "spaceIDa", "spaceIDb",
  "spaceIDs", "fespace_def", "fespace_def_list", "declaration", "$@1",
  "$@2", "$@3", "begin", "end", "for_loop", "while_loop",
  "declaration_for", "$@4", "try", "IDfor", "instruction", "$@5", "catchs",
  "bornes", "border_expr", "Expr", "unop", "no_comma_expr", "no_set_expr",
  "no_ternary_expr", "sub_script_expr", "parameterstype", "parameters",
  "array", "FEarray", "unary_expr", "pow_expr", "primaryp", "primary", YY_NULLPTR
};

static const char *
yysymbol_name (yysymbol_kind_t yysymbol)
{
  return yytname[yysymbol];
}
#endif

#define YYPACT_NINF (-307)

#define yypact_value_is_default(Yyn) \
  ((Yyn) == YYPACT_NINF)

#define YYTABLE_NINF (-222)

#define yytable_value_is_error(Yyn) \
  0

/* YYPACT[STATE-NUM] -- Index in YYTABLE of the portion describing
   STATE-NUM.  */
static const yytype_int16 yypact[] =
{
    1262,  1307,  -307,  -307,  -307,   415,   415,  -307,  -307,  -307,
    -307,  1012,  -307,   -13,    31,  -307,  -307,    72,    15,    44,
     415,  -307,   292,     0,  1673,  1709,  1724,  1760,  1775,  1811,
    1826,  1862,  -307,  -307,  -307,  -307,  1012,  -307,  -307,   127,
     145,  1262,  -307,   180,  1920,   115,  -307,  1262,   135,   200,
     143,  -307,     5,  1659,  -307,   261,   519,    10,  -307,  -307,
      39,   117,  -307,  -307,  -307,  -307,  -307,  -307,  -307,  -307,
     118,   212,   103,   109,   233,   234,   264,   344,   368,   372,
      16,  -307,    33,  -307,  -307,  -307,  -307,  -307,  -307,  -307,
    -307,  -307,    27,  -307,     7,  -307,  -307,   415,  -307,  -307,
       8,   204,  1025,   218,   238,   165,  1012,   879,  1012,   879,
    1012,   879,  1012,   879,  1012,   879,  1012,   879,  1012,   879,
    1012,   879,  1012,   378,  -307,  -307,  -307,  1012,   256,   325,
     201,  -307,   306,  -307,  1073,  1386,  1012,   415,  1262,   415,
    -307,  -307,   415,   415,   415,   415,   415,   415,   415,   415,
     415,   415,   415,   415,   415,   415,   415,   415,   415,   415,
     415,   415,   415,   415,   415,   415,   415,   415,   415,   415,
    1944,  1952,   415,   415,  -307,   879,   928,  1012,  -307,  -307,
    -307,  -307,   415,  -307,  1434,  1434,  1012,  -307,    20,  -307,
     313,  -307,   546,   150,   307,    37,   415,  1877,   318,   347,
     258,   283,   497,   570,   648,   674,   739,   752,  -307,   363,
    -307,   176,  -307,   219,  -307,   224,  -307,   244,  -307,   285,
    -307,   286,  -307,   303,  -307,   319,  -307,  1012,   415,  1262,
    -307,   350,    11,   387,   379,    97,  -307,   415,   415,  1928,
    -307,  -307,  -307,   327,    34,   400,   326,   324,  1136,  -307,
    -307,  -307,  -307,  -307,  -307,  -307,  -307,   757,   955,   138,
     138,   151,   151,  -307,  -307,  -307,  -307,  -307,   955,   757,
    1312,  1312,   138,   138,   854,   854,   624,   650,  -307,  -307,
    -307,  -307,  -307,  -307,  -307,  -307,  -307,  -307,  -307,  -307,
    -307,  -307,  -307,  -307,  -307,  -307,   333,  -307,   129,  -307,
    -307,   185,   221,   518,   596,   700,   778,   790,   831,   405,
    -307,  -307,   335,  -307,  1262,   390,   415,   879,  -307,  -307,
     366,   394,    36,   395,  1877,   399,  1299,  1371,  1420,  1469,
    1483,  1497,   339,   412,  1532,  1877,   415,   976,  -307,  -307,
    -307,  -307,  -307,  -307,  -307,  -307,   413,   136,  -307,   415,
    1434,  1012,  -307,  -307,  1963,  1012,   247,  -307,   397,  1012,
    -307,  1012,   415,   415,  1012,  1659,  1262,   375,   415,   415,
    -307,  1025,  -307,  -307,  -307,  -307,  -307,  -307,  -307,  -307,
    -307,   415,  1434,  -307,   385,   384,   728,   424,   408,   388,
    -307,  1877,   155,  1012,  -307,  1012,  -307,  1012,  -307,  1012,
    -307,  1012,  -307,  1012,  -307,  1012,  -307,  1912,  -307,   415,
    1012,  -307,   346,  -307,   851,   871,   938,   968,  1065,  1113,
    1176,  1239,  -307,   428,  -307,   415,   357,  -307,   359,  -307,
    1012,   418,  -307,   435,  -307,   415,   415,  -307,   440,    38,
      40,   441,   194,  -307,   451,  -307,  1324,  1324,   431,  -307,
    -307,  1262,   158,   415,   453,   448,   162,  -307,  -307,  -307,
    -307,  -307,  -307,  -307,  -307,   454,  1877,  1546,  1560,  1595,
    1609,   471,  1623,   472,  -307,  -307,  -307,   415,   475,  -307,
    -307,   167,   415,  1963,  -307,   456,   415,   415,  1012,  -307,
     463,  -307,  -307,   444,  -307,  1324,   446,  -307,   478,  1877,
     174,  1012,  -307,  1012,  -307,  1012,  -307,  1012,  -307,   415,
    1012,  -307,   415,   422,  -307,   415,   474,   473,  -307,  -307,
     361,   382,  -307,  1262,   477,   482,   483,  -307,   197,   500,
    -307,  -307,  -307,  -307,  -307,  -307,   430,  1262,    13,   415,
    -307,  1262,  1262,  -307,   492,  -307,  -307,   506,  -307,  -307,
    1199,  -307,  1012,   493,  -307,  -307,   495,  -307,  -307,   511,
    -307,  1262,  -307,  -307
};

/* YYDEFACT[STATE-NUM] -- Default reduction number in state STATE-NUM.
   Performed when YYTABLE does not specify something else to do.  Zero
   means the default is an error.  */
static const yytype_int16 yydefact[] =
{
       0,     0,   161,   160,   162,     0,     0,   259,   260,   261,
     258,     0,   262,     0,     0,   127,   128,     0,     0,     0,
       0,   131,    78,     0,   227,   228,   229,   234,   230,   233,
     231,   232,    99,   100,   163,   164,     0,   135,   125,     0,
       0,     3,   116,   104,     0,     0,   140,     0,     0,     0,
       0,     4,     0,     0,   158,   165,   173,   291,   177,   251,
     253,   256,   227,   228,   229,   234,   230,   233,   231,   232,
       0,     0,   227,   228,   229,   234,   230,   233,   231,   232,
       0,   225,     0,    46,    47,    51,    48,    53,    49,    52,
      50,    54,     0,   114,     0,   136,   137,     0,   151,   152,
       0,     0,     0,     0,    78,     0,     0,   202,     0,   202,
       0,   202,     0,   202,     0,   202,     0,   202,     0,   202,
       0,   202,     0,     0,     1,     2,     5,     0,     0,     0,
      86,   108,   110,   119,     0,     0,     0,     0,     0,     0,
     139,   252,     0,     0,     0,     0,     0,     0,     0,     0,
       0,     0,     0,     0,     0,     0,     0,     0,     0,     0,
       0,     0,     0,     0,     0,     0,     0,     0,     0,     0,
       0,     0,     0,     0,   257,   202,     0,     0,   284,   285,
     290,   288,     0,   289,     0,     0,     0,   118,     0,   153,
       0,   198,   197,     0,     0,     0,     0,     6,     0,   258,
     227,   228,   229,   234,   230,   233,   231,   232,   211,     0,
     213,     0,   268,     0,   270,     0,   272,     0,   280,     0,
     274,     0,   278,     0,   276,     0,   282,     0,     0,     0,
     149,    55,     0,     0,     0,     0,    44,     0,     0,     0,
     126,   148,   129,     0,     0,   132,     0,     0,     0,   159,
     166,   167,   168,   169,   170,   171,   172,   189,   187,   191,
     193,   183,   184,   178,   181,   182,   179,   180,   188,   190,
     195,   196,   192,   194,   185,   186,   175,     0,   235,   236,
     237,   242,   238,   241,   239,   240,   243,   244,   245,   249,
     246,   248,   247,   250,   254,   255,     0,   266,     0,   267,
     226,   227,   228,   229,   234,   230,   233,   231,   232,     0,
     113,    59,     0,   115,     0,    83,     0,   202,   286,   287,
       0,    79,     0,     0,     6,    47,    48,    53,    49,    52,
      50,    54,     0,     7,     0,     6,     0,     0,   269,   271,
     273,   281,   275,   279,   277,   283,     0,     0,   157,     0,
       0,     0,   117,   105,     0,     0,    89,    88,     0,     0,
     109,     0,     0,     0,     0,     0,     0,     0,     0,     0,
     263,     0,   264,    60,    61,    62,    72,    63,    70,    64,
      74,     0,     0,   112,   146,     0,   199,   201,     0,     0,
     120,     6,     0,     0,     9,     0,    11,     0,    13,     0,
      15,     0,    17,     0,    19,     0,    21,     0,   123,     0,
       0,    23,     0,   212,   227,   228,   229,   234,   230,   233,
     231,   232,   222,     0,   223,     0,     0,    56,     0,    58,
       0,     0,   106,   111,    45,     0,     0,    87,   130,     0,
       0,   133,     0,   145,     0,   138,   176,   174,     0,    76,
      77,     0,     0,     0,    81,     0,     0,    25,    10,    12,
      14,    16,    18,    20,    22,     0,     6,    47,    48,    49,
      50,    28,     0,     0,     8,    24,   121,     0,     0,   150,
      57,     0,     0,     0,    91,     0,     0,     0,     0,   141,
       0,   265,   147,     0,    84,   200,     0,    80,    27,     6,
       0,     0,    34,     0,    36,     0,    38,     0,    40,     0,
       0,    42,     0,     0,   224,     0,     0,     0,   107,    90,
       0,     0,   134,     0,     0,     0,     0,    26,     0,    29,
      35,    37,    39,    41,    33,    43,     0,     0,   159,     0,
      92,     0,     0,   142,     0,    85,    82,    32,    30,   124,
       0,   155,     0,     0,   144,   143,     0,    31,   122,     0,
      93,     0,   156,   154
};

/* YYPGOTO[NTERM-NUM].  */
static const yytype_int16 yypgoto[] =
{
    -307,  -307,  -307,   -40,  -306,   104,   -11,  -150,  -183,    21,
     296,    53,  -307,  -307,  -307,  -307,  -307,   352,  -307,  -307,
    -307,  -307,  -307,  -307,  -307,  -307,  -307,  -307,  -307,  -307,
    -307,   -38,  -307,  -307,  -307,  -307,    -4,  -307,    -2,  -179,
     -87,   -93,  -307,    -7,   314,   542,   228,   491,  -307,   181
};

/* YYDEFGOTO[NTERM-NUM].  */
static const yytype_int16 yydefgoto[] =
{
       0,    39,    40,    41,   332,   235,   209,   232,   310,    42,
     131,   432,    43,    44,   433,   132,    45,    93,    94,    46,
     127,   513,   473,    47,   241,    48,    49,   243,   361,    50,
     246,    51,   523,   445,   229,   230,    52,    53,    54,    55,
      56,   210,   194,   211,    82,    57,    58,    59,    60,    61
};

/* YYTABLE[YYPACT[STATE-NUM]] -- What to do in state STATE-NUM.  If
   positive, shift that token.  If negative, reduce the rule whose
   number is the opposite.  If YYTABLE_NINF, syntax error.  */
static const yytype_int16 yytable[] =
{
      92,    80,   312,   126,    81,   311,   311,   134,   139,   193,
     186,   139,   105,   170,   351,   192,   100,    95,   392,   139,
     192,   171,   192,   139,   192,   123,   192,    83,   192,   412,
     192,   184,   192,   130,   192,   551,   182,   139,   181,   139,
     320,   139,   314,   139,   106,   104,   185,    84,    85,    86,
      87,    88,    89,    90,    91,   172,   183,   173,   357,   358,
     321,    96,   257,   258,   259,   260,   261,   262,   263,   264,
     265,   266,   267,   268,   269,   270,   271,   272,   273,   274,
     275,   276,   277,   298,   140,   456,   187,   189,   192,   192,
     352,    97,   552,   188,    98,   198,   126,   212,   248,   214,
     355,   216,   213,   218,   215,   220,   217,   222,   219,   224,
     221,   226,   223,   363,   225,   390,   231,   486,   236,   487,
     356,   170,   107,    99,   108,   245,   180,   124,   109,   171,
     110,   244,   371,   247,   174,   249,   175,   176,   177,   182,
     250,   251,   252,   253,   254,   255,   256,   153,   154,   155,
     156,   157,   372,   317,   135,   136,   242,   413,   407,   426,
     500,   493,   155,   156,   157,   407,   299,   428,   296,   196,
     355,   311,   318,   309,   309,    92,   125,   407,   457,   337,
     300,   494,   178,   179,   197,   498,   333,   128,   -65,   -47,
     516,   348,   322,   528,   133,   158,   159,   529,   338,   450,
     407,   429,   449,   311,   107,   237,   108,   -65,   158,   159,
     126,   438,    83,   175,   176,   177,   346,   489,   334,   137,
     547,   238,   337,   138,   -66,   -51,    81,   337,   130,   386,
     192,   102,    84,    85,    86,    87,    88,    89,    90,    91,
     109,   339,   110,   -66,   424,   101,   340,   337,    83,   190,
     192,   435,   111,   113,   112,   114,   484,   485,   103,   178,
     179,  -203,   -47,   195,   -65,   142,   341,   436,    84,    85,
      86,    87,    88,    89,    90,    91,   384,   107,   448,   108,
    -203,   446,   447,   115,   192,   116,  -204,   -51,   337,   337,
     373,   374,   375,   376,   377,   378,   379,   380,   514,   101,
     -66,   233,   109,   517,   110,  -204,   337,   342,   343,   239,
     387,   102,   103,   333,   394,   396,   398,   400,   402,   404,
     406,   315,   337,   411,   333,   344,   423,   139,   443,   319,
     143,   144,   145,   146,   147,   148,   337,   335,   382,   309,
     231,   345,   407,   431,   434,   334,   366,   427,   236,   407,
     231,   -46,    83,   441,   349,   370,   334,   383,   439,   440,
     553,   408,   382,   117,   139,   118,   495,   336,   476,   350,
     234,   309,    84,    85,    86,    87,    88,    89,    90,    91,
     333,   480,   458,   541,   459,   139,   460,   119,   461,   120,
     462,   121,   463,   122,   464,   353,   471,   227,   228,   475,
     294,   295,   354,   364,   542,   393,   362,   474,   365,   381,
     385,   388,   334,   492,   389,   391,   409,   425,   444,   236,
     437,   478,     1,   451,     2,     3,    83,   337,   472,   452,
       4,   454,   477,   455,     5,     6,   479,   482,   483,     7,
       8,     9,    10,   351,   488,    12,    84,    85,    86,    87,
      88,    89,    90,    91,   491,   333,   502,   504,   506,   508,
      71,   511,    72,    73,    74,    75,    76,    77,    78,    79,
     490,   497,   431,   496,   499,   509,   512,   522,   515,   519,
      34,    35,   520,   521,   524,   543,   527,   334,   333,   525,
     530,   526,   531,   539,   532,   540,   533,   550,   544,   535,
    -205,   -48,   537,   554,   555,   545,   546,   534,   548,   549,
     536,   538,   126,   556,   557,   560,   111,   561,   112,  -205,
     334,   -67,   -48,   563,   149,   150,   151,   152,   153,   154,
     155,   156,   157,   562,   481,   360,   518,   111,   313,   112,
     -67,   559,   347,    70,   141,    83,   442,     0,     0,     0,
       0,   149,   150,   151,   152,   153,   154,   155,   156,   157,
       0,     0,     0,     0,     0,    84,    85,    86,    87,    88,
      89,    90,    91,  -210,   -53,     0,   158,   159,   160,   161,
     162,   163,   164,   165,     0,     0,     0,   166,     0,   113,
       0,   114,  -210,     0,   167,     0,     0,   -67,     0,   -73,
     -53,   168,   169,   158,   159,   160,   161,   162,   163,   164,
     165,     0,     0,     0,   166,   113,     0,   114,   -73,     0,
       0,   167,     0,    83,     0,     0,     0,     0,   316,   149,
     150,   151,   152,   153,   154,   155,   156,   157,     0,     0,
       0,     0,     0,    84,    85,    86,    87,    88,    89,    90,
      91,  -206,   -49,     0,     0,   149,   150,   151,   152,   153,
     154,   155,   156,   157,     0,     0,     0,   115,     0,   116,
    -206,     0,     0,     0,     0,   -73,     0,  -209,   -52,     0,
       0,   158,   159,   160,   161,   162,   163,   164,   165,     0,
       0,     0,   166,   117,     0,   118,  -209,     0,     0,   167,
       0,     0,     0,   -68,   -49,     0,   368,   158,   159,   160,
     161,   162,   163,   164,   165,     0,     0,     0,   166,   115,
       0,   116,   -68,     0,     0,   167,     0,    83,     0,     0,
       0,     0,   369,   149,   150,   151,   152,   153,   154,   155,
     156,   157,  -207,   -50,     0,     0,     0,    84,    85,    86,
      87,    88,    89,    90,    91,  -208,   -54,     0,   119,     0,
     120,  -207,     0,   150,   151,   152,   153,   154,   155,   156,
     157,   121,     0,   122,  -208,     0,     0,     0,     0,   -68,
       0,   -71,   -52,     0,     0,   158,   159,   160,   161,   162,
     163,   164,   165,   -69,   -50,     0,   166,   117,     0,   118,
     -71,     0,     0,   167,     0,    83,     0,     0,     0,   119,
     453,   120,   -69,     0,   158,   159,   160,    83,   162,   163,
     164,   165,     0,     0,     0,    84,    85,    86,    87,    88,
      89,    90,    91,     0,   -75,   -54,     0,    84,    85,    86,
      87,    88,    89,    90,    91,     0,     0,     0,     0,     0,
     121,     0,   122,   -75,  -214,   -47,     0,   -71,    83,   149,
     150,   151,   152,   153,   154,   155,   156,   157,     0,   -69,
     107,     0,   108,  -214,  -215,   -51,     0,     0,    84,    85,
      86,    87,    88,    89,    90,    91,     1,     0,     2,     3,
     109,     0,   110,  -215,     4,     0,     0,     0,     5,     6,
       0,     0,     0,     7,     8,     9,   199,     0,     0,    12,
     -75,   158,   159,   160,   161,   162,   163,   164,   165,     0,
       0,     0,     0,     0,    71,     0,   200,   201,   202,   203,
     204,   205,   206,   207,   208,     1,     0,     2,     3,     0,
       0,  -216,   -48,     4,    34,    35,     0,     5,     6,     0,
       0,   297,     7,     8,     9,    10,     0,   111,    12,   112,
    -216,   191,   151,   152,   153,   154,   155,   156,   157,     0,
       0,  -221,   -53,    71,     0,    72,    73,    74,    75,    76,
      77,    78,    79,     1,     0,     2,     3,   113,     0,   114,
    -221,     4,     0,    34,    35,     5,     6,     0,     0,     0,
       7,     8,     9,   199,     0,     0,    12,     0,     0,     0,
     191,     0,   158,   159,     0,     0,   162,   163,   164,   165,
       0,    71,     0,   414,   415,   416,   417,   418,   419,   420,
     421,   422,     1,     0,     2,     3,     0,     0,     0,    83,
       4,    34,    35,     0,     5,     6,     0,     0,     0,     7,
       8,     9,    10,     0,     0,    12,     0,     0,   191,    84,
      85,    86,    87,    88,    89,    90,    91,     0,  -217,   -49,
      71,     0,    72,    73,    74,    75,    76,    77,    78,    79,
       1,     0,     2,     3,   115,     0,   116,  -217,     4,     0,
      34,    35,     5,     6,     0,     0,     0,     7,     8,     9,
      10,    11,     0,    12,     0,    13,    14,   191,    15,    16,
      17,     0,    18,    19,    20,    21,  -220,   -52,    22,    23,
      24,    25,    26,    27,    28,    29,    30,    31,    32,    33,
       0,     0,   117,     0,   118,  -220,     0,     0,    34,    35,
       0,     0,     0,     1,     0,     2,     3,     0,     0,     0,
      36,     4,    37,    38,   240,     5,     6,     0,     0,     0,
       7,     8,     9,    10,    11,     0,    12,     0,    13,    14,
       0,    15,    16,    17,     0,    18,    19,    20,    21,  -218,
     -50,    22,    23,    24,    25,    26,    27,    28,    29,    30,
      31,    32,    33,     0,     0,   119,     0,   120,  -218,     0,
       0,    34,    35,     0,     0,     0,     1,     0,     2,     3,
       0,     0,     0,    36,     4,    37,    38,   367,     5,     6,
       0,     0,     0,     7,     8,     9,    10,    11,     0,    12,
       0,    13,    14,     0,    15,    16,    17,     0,    18,    19,
      20,    21,  -219,   -54,    22,    23,    24,    25,    26,    27,
      28,    29,    30,    31,    32,    33,     0,     0,   121,     0,
     122,  -219,     0,     0,    34,    35,     0,     0,     0,     1,
       0,     2,     3,     0,     0,     0,    36,     4,    37,    38,
     558,     5,     6,     0,     0,     0,     7,     8,     9,    10,
      11,     0,    12,     0,    13,    14,     0,    15,    16,    17,
       0,    18,    19,    20,    21,   395,     0,    22,    23,    24,
      25,    26,    27,    28,    29,    30,    31,    32,    33,   151,
     152,   153,   154,   155,   156,   157,    83,    34,    35,   149,
     150,   151,   152,   153,   154,   155,   156,   157,     0,    36,
       0,    37,    38,     0,     0,     0,    84,    85,    86,    87,
      88,    89,    90,    91,    62,    63,    64,    65,    66,    67,
      68,    69,     0,     0,     0,     0,     0,     0,     0,   158,
     159,     0,     0,     0,     0,   164,   165,   397,     0,     0,
       0,   158,   159,   160,   161,   162,   163,   164,   165,     0,
       0,     0,   166,     1,     0,     2,     3,     0,    83,   167,
       0,     4,     0,     0,     0,     5,     6,     0,     0,     0,
       7,     8,     9,    10,     0,     0,    12,     0,    84,    85,
      86,    87,    88,    89,    90,    91,   399,     0,     0,     0,
       0,    22,     0,    72,    73,    74,    75,    76,    77,    78,
      79,     1,     0,     2,     3,     0,     0,    83,     0,     4,
       0,    34,    35,     5,     6,     0,     0,     0,     7,     8,
       9,   199,     0,     0,    12,     0,     0,    84,    85,    86,
      87,    88,    89,    90,    91,   401,     0,     0,     0,    71,
       0,   301,   302,   303,   304,   305,   306,   307,   308,   403,
       0,     0,     0,     0,     0,     0,    83,     0,     0,    34,
      35,     0,     0,   405,     0,     0,     0,     0,     0,     0,
      83,     0,     0,     0,     0,     0,    84,    85,    86,    87,
      88,    89,    90,    91,    83,     0,     0,     0,     0,     0,
      84,    85,    86,    87,    88,    89,    90,    91,   410,     0,
       0,     0,     0,     0,    84,    85,    86,    87,    88,    89,
      90,    91,   501,     0,     0,     0,     0,     0,     0,    83,
       0,     0,     0,     0,     0,     0,   503,     0,     0,     0,
       0,     0,     0,    83,     0,     0,     0,     0,     0,    84,
      85,    86,    87,    88,    89,    90,    91,    83,     0,     0,
       0,     0,     0,    84,    85,    86,    87,    88,    89,    90,
      91,   505,     0,     0,     0,     0,     0,    84,    85,    86,
      87,    88,    89,    90,    91,   507,     0,     0,     0,     0,
       0,     0,    83,     0,     0,     0,     0,     0,     0,   510,
       0,     0,     0,     0,     0,     0,    83,     0,     0,     0,
       0,     0,    84,    85,    86,    87,    88,    89,    90,    91,
      83,     0,     0,     0,     0,     0,    84,    85,    86,    87,
      88,    89,    90,    91,     0,     0,     1,     0,     0,     0,
      84,    85,    86,    87,    88,    89,    90,    91,     5,     6,
     -94,     0,     0,     7,     8,     9,    10,     0,     0,    12,
       0,     0,   107,   -94,   108,     0,     0,     0,     0,     0,
     -94,     0,     0,     0,    71,     0,    72,    73,    74,    75,
      76,    77,    78,    79,     0,     0,   -95,     0,     0,     0,
     -94,   -94,   -94,   -94,   -94,   -94,   -94,   -94,   109,   -95,
     110,   -96,     0,     0,     0,     0,   -95,     0,     0,     0,
       0,     0,     0,   111,   -96,   112,     0,     0,     0,     0,
       0,   -96,     0,     0,     0,     0,   -95,   -95,   -95,   -95,
     -95,   -95,   -95,   -95,     0,     0,     0,  -102,     0,     0,
       0,   -96,   -96,   -96,   -96,   -96,   -96,   -96,   -96,   113,
    -102,   114,   -97,     0,     0,     0,     0,  -102,     0,     0,
       0,     0,     0,     0,   115,   -97,   116,     0,     0,     0,
       0,     0,   -97,     0,     0,     0,     0,  -102,  -102,  -102,
    -102,  -102,  -102,  -102,  -102,     0,     0,     0,  -101,     0,
       0,     0,   -97,   -97,   -97,   -97,   -97,   -97,   -97,   -97,
     117,  -101,   118,   -98,     0,     0,     0,     0,  -101,     0,
       0,     0,     0,     0,     0,   119,   -98,   120,     0,     0,
       0,     0,     0,   -98,     0,     0,     0,     0,  -101,  -101,
    -101,  -101,  -101,  -101,  -101,  -101,     0,     0,     0,  -103,
       0,     0,     0,   -98,   -98,   -98,   -98,   -98,   -98,   -98,
     -98,   121,  -103,   122,   323,     0,     0,     0,     0,  -103,
       0,     0,     0,     0,     0,     0,     0,   324,     0,     0,
       0,     0,     0,     0,    83,     0,     0,     0,     0,  -103,
    -103,  -103,  -103,  -103,  -103,  -103,  -103,     0,     0,   465,
       0,     0,   104,     0,   325,    85,   326,   327,   328,   329,
     330,   331,   466,     0,     0,     0,     0,     0,     0,    83,
     129,     0,     0,     0,     0,     0,     0,    83,   359,     0,
       0,     0,     0,     0,     0,    83,     0,   104,     0,   467,
      85,   468,    87,   469,    89,   470,    91,    84,    85,    86,
      87,    88,    89,    90,    91,    84,    85,    86,    87,    88,
      89,    90,    91,   430,     0,     0,     0,     0,     0,     0,
      83,   278,   279,   280,   281,   282,   283,   284,   285,   286,
     287,   288,   289,   290,   291,   292,   293,     0,     0,     0,
      84,    85,    86,    87,    88,    89,    90,    91
};

static const yytype_int16 yycheck[] =
{
      11,     5,   185,    41,     6,   184,   185,    47,     3,   102,
       3,     3,    23,     3,     3,   102,    20,    30,   324,     3,
     107,    11,   109,     3,   111,    36,   113,    27,   115,   335,
     117,     4,   119,    44,   121,    22,     3,     3,    22,     3,
       3,     3,    22,     3,    23,    45,    19,    47,    48,    49,
      50,    51,    52,    53,    54,    16,    23,    18,   237,   238,
      23,    30,   149,   150,   151,   152,   153,   154,   155,   156,
     157,   158,   159,   160,   161,   162,   163,   164,   165,   166,
     167,   168,   169,   176,    79,   391,    79,    79,   175,   176,
      79,    19,    79,    97,    79,   106,   134,   108,   138,   110,
       3,   112,   109,   114,   111,   116,   113,   118,   115,   120,
     117,   122,   119,    79,   121,    79,   127,    79,   129,    79,
      23,     3,    19,    79,    21,   136,     8,     0,    19,    11,
      21,   135,     3,   137,    17,   139,    19,    20,    21,     3,
     142,   143,   144,   145,   146,   147,   148,     9,    10,    11,
      12,    13,    23,     3,    19,    20,   135,   336,     3,    23,
     466,     3,    11,    12,    13,     3,   177,   350,   175,     4,
       3,   350,    22,   184,   185,   186,    31,     3,    23,     3,
     182,    23,    65,    66,    19,    23,   197,     7,     3,     4,
      23,   229,   196,   499,    79,    57,    58,    23,    22,   382,
       3,   351,   381,   382,    19,     4,    21,    22,    57,    58,
     248,   361,    27,    19,    20,    21,   227,    23,   197,    19,
      23,    20,     3,    80,     3,     4,   228,     3,   239,   316,
     317,    19,    47,    48,    49,    50,    51,    52,    53,    54,
      19,    22,    21,    22,   337,     7,    22,     3,    27,    45,
     337,     4,    19,    19,    21,    21,   435,   436,    20,    65,
      66,     3,     4,    45,    79,     4,    22,    20,    47,    48,
      49,    50,    51,    52,    53,    54,   314,    19,   371,    21,
      22,   368,   369,    19,   371,    21,     3,     4,     3,     3,
     301,   302,   303,   304,   305,   306,   307,   308,   477,     7,
      79,    45,    19,   482,    21,    22,     3,    22,    22,     3,
     317,    19,    20,   324,   325,   326,   327,   328,   329,   330,
     331,     8,     3,   334,   335,    22,   337,     3,   366,    22,
      69,    70,    71,    72,    73,    74,     3,    19,     3,   350,
     351,    22,     3,   354,   355,   324,    22,   349,   359,     3,
     361,     4,    27,   364,     4,    22,   335,    22,   362,   363,
     539,    22,     3,    19,     3,    21,   453,     4,    22,    19,
      45,   382,    47,    48,    49,    50,    51,    52,    53,    54,
     391,    22,   393,    22,   395,     3,   397,    19,   399,    21,
     401,    19,   403,    21,   405,     8,   407,    19,    20,   410,
     172,   173,    23,     3,    22,     6,    79,   409,    82,     4,
      20,    45,   391,   451,    20,    20,     4,     4,    43,   430,
      23,   425,     7,    38,     9,    10,    27,     3,   407,    45,
      15,    23,     4,    45,    19,    20,    79,    19,     3,    24,
      25,    26,    27,     3,     3,    30,    47,    48,    49,    50,
      51,    52,    53,    54,    23,   466,   467,   468,   469,   470,
      45,   472,    47,    48,    49,    50,    51,    52,    53,    54,
      19,    23,   483,    20,    20,     4,     4,   488,     3,    23,
      65,    66,   486,   487,    21,   523,     8,   466,   499,    45,
     501,    45,   503,    19,   505,    22,   507,   537,    21,   510,
       3,     4,    80,   541,   542,    23,    23,   509,     8,    79,
     512,   515,   550,    21,     8,    22,    19,    22,    21,    22,
     499,     3,     4,   561,     5,     6,     7,     8,     9,    10,
      11,    12,    13,    22,   430,   239,   483,    19,   186,    21,
      22,   552,   228,     1,    53,    27,   365,    -1,    -1,    -1,
      -1,     5,     6,     7,     8,     9,    10,    11,    12,    13,
      -1,    -1,    -1,    -1,    -1,    47,    48,    49,    50,    51,
      52,    53,    54,     3,     4,    -1,    57,    58,    59,    60,
      61,    62,    63,    64,    -1,    -1,    -1,    68,    -1,    19,
      -1,    21,    22,    -1,    75,    -1,    -1,    79,    -1,     3,
       4,    82,    83,    57,    58,    59,    60,    61,    62,    63,
      64,    -1,    -1,    -1,    68,    19,    -1,    21,    22,    -1,
      -1,    75,    -1,    27,    -1,    -1,    -1,    -1,    82,     5,
       6,     7,     8,     9,    10,    11,    12,    13,    -1,    -1,
      -1,    -1,    -1,    47,    48,    49,    50,    51,    52,    53,
      54,     3,     4,    -1,    -1,     5,     6,     7,     8,     9,
      10,    11,    12,    13,    -1,    -1,    -1,    19,    -1,    21,
      22,    -1,    -1,    -1,    -1,    79,    -1,     3,     4,    -1,
      -1,    57,    58,    59,    60,    61,    62,    63,    64,    -1,
      -1,    -1,    68,    19,    -1,    21,    22,    -1,    -1,    75,
      -1,    -1,    -1,     3,     4,    -1,    82,    57,    58,    59,
      60,    61,    62,    63,    64,    -1,    -1,    -1,    68,    19,
      -1,    21,    22,    -1,    -1,    75,    -1,    27,    -1,    -1,
      -1,    -1,    82,     5,     6,     7,     8,     9,    10,    11,
      12,    13,     3,     4,    -1,    -1,    -1,    47,    48,    49,
      50,    51,    52,    53,    54,     3,     4,    -1,    19,    -1,
      21,    22,    -1,     6,     7,     8,     9,    10,    11,    12,
      13,    19,    -1,    21,    22,    -1,    -1,    -1,    -1,    79,
      -1,     3,     4,    -1,    -1,    57,    58,    59,    60,    61,
      62,    63,    64,     3,     4,    -1,    68,    19,    -1,    21,
      22,    -1,    -1,    75,    -1,    27,    -1,    -1,    -1,    19,
      82,    21,    22,    -1,    57,    58,    59,    27,    61,    62,
      63,    64,    -1,    -1,    -1,    47,    48,    49,    50,    51,
      52,    53,    54,    -1,     3,     4,    -1,    47,    48,    49,
      50,    51,    52,    53,    54,    -1,    -1,    -1,    -1,    -1,
      19,    -1,    21,    22,     3,     4,    -1,    79,    27,     5,
       6,     7,     8,     9,    10,    11,    12,    13,    -1,    79,
      19,    -1,    21,    22,     3,     4,    -1,    -1,    47,    48,
      49,    50,    51,    52,    53,    54,     7,    -1,     9,    10,
      19,    -1,    21,    22,    15,    -1,    -1,    -1,    19,    20,
      -1,    -1,    -1,    24,    25,    26,    27,    -1,    -1,    30,
      79,    57,    58,    59,    60,    61,    62,    63,    64,    -1,
      -1,    -1,    -1,    -1,    45,    -1,    47,    48,    49,    50,
      51,    52,    53,    54,    55,     7,    -1,     9,    10,    -1,
      -1,     3,     4,    15,    65,    66,    -1,    19,    20,    -1,
      -1,    23,    24,    25,    26,    27,    -1,    19,    30,    21,
      22,    82,     7,     8,     9,    10,    11,    12,    13,    -1,
      -1,     3,     4,    45,    -1,    47,    48,    49,    50,    51,
      52,    53,    54,     7,    -1,     9,    10,    19,    -1,    21,
      22,    15,    -1,    65,    66,    19,    20,    -1,    -1,    -1,
      24,    25,    26,    27,    -1,    -1,    30,    -1,    -1,    -1,
      82,    -1,    57,    58,    -1,    -1,    61,    62,    63,    64,
      -1,    45,    -1,    47,    48,    49,    50,    51,    52,    53,
      54,    55,     7,    -1,     9,    10,    -1,    -1,    -1,    27,
      15,    65,    66,    -1,    19,    20,    -1,    -1,    -1,    24,
      25,    26,    27,    -1,    -1,    30,    -1,    -1,    82,    47,
      48,    49,    50,    51,    52,    53,    54,    -1,     3,     4,
      45,    -1,    47,    48,    49,    50,    51,    52,    53,    54,
       7,    -1,     9,    10,    19,    -1,    21,    22,    15,    -1,
      65,    66,    19,    20,    -1,    -1,    -1,    24,    25,    26,
      27,    28,    -1,    30,    -1,    32,    33,    82,    35,    36,
      37,    -1,    39,    40,    41,    42,     3,     4,    45,    46,
      47,    48,    49,    50,    51,    52,    53,    54,    55,    56,
      -1,    -1,    19,    -1,    21,    22,    -1,    -1,    65,    66,
      -1,    -1,    -1,     7,    -1,     9,    10,    -1,    -1,    -1,
      77,    15,    79,    80,    81,    19,    20,    -1,    -1,    -1,
      24,    25,    26,    27,    28,    -1,    30,    -1,    32,    33,
      -1,    35,    36,    37,    -1,    39,    40,    41,    42,     3,
       4,    45,    46,    47,    48,    49,    50,    51,    52,    53,
      54,    55,    56,    -1,    -1,    19,    -1,    21,    22,    -1,
      -1,    65,    66,    -1,    -1,    -1,     7,    -1,     9,    10,
      -1,    -1,    -1,    77,    15,    79,    80,    81,    19,    20,
      -1,    -1,    -1,    24,    25,    26,    27,    28,    -1,    30,
      -1,    32,    33,    -1,    35,    36,    37,    -1,    39,    40,
      41,    42,     3,     4,    45,    46,    47,    48,    49,    50,
      51,    52,    53,    54,    55,    56,    -1,    -1,    19,    -1,
      21,    22,    -1,    -1,    65,    66,    -1,    -1,    -1,     7,
      -1,     9,    10,    -1,    -1,    -1,    77,    15,    79,    80,
      81,    19,    20,    -1,    -1,    -1,    24,    25,    26,    27,
      28,    -1,    30,    -1,    32,    33,    -1,    35,    36,    37,
      -1,    39,    40,    41,    42,     6,    -1,    45,    46,    47,
      48,    49,    50,    51,    52,    53,    54,    55,    56,     7,
       8,     9,    10,    11,    12,    13,    27,    65,    66,     5,
       6,     7,     8,     9,    10,    11,    12,    13,    -1,    77,
      -1,    79,    80,    -1,    -1,    -1,    47,    48,    49,    50,
      51,    52,    53,    54,    47,    48,    49,    50,    51,    52,
      53,    54,    -1,    -1,    -1,    -1,    -1,    -1,    -1,    57,
      58,    -1,    -1,    -1,    -1,    63,    64,     6,    -1,    -1,
      -1,    57,    58,    59,    60,    61,    62,    63,    64,    -1,
      -1,    -1,    68,     7,    -1,     9,    10,    -1,    27,    75,
      -1,    15,    -1,    -1,    -1,    19,    20,    -1,    -1,    -1,
      24,    25,    26,    27,    -1,    -1,    30,    -1,    47,    48,
      49,    50,    51,    52,    53,    54,     6,    -1,    -1,    -1,
      -1,    45,    -1,    47,    48,    49,    50,    51,    52,    53,
      54,     7,    -1,     9,    10,    -1,    -1,    27,    -1,    15,
      -1,    65,    66,    19,    20,    -1,    -1,    -1,    24,    25,
      26,    27,    -1,    -1,    30,    -1,    -1,    47,    48,    49,
      50,    51,    52,    53,    54,     6,    -1,    -1,    -1,    45,
      -1,    47,    48,    49,    50,    51,    52,    53,    54,     6,
      -1,    -1,    -1,    -1,    -1,    -1,    27,    -1,    -1,    65,
      66,    -1,    -1,     6,    -1,    -1,    -1,    -1,    -1,    -1,
      27,    -1,    -1,    -1,    -1,    -1,    47,    48,    49,    50,
      51,    52,    53,    54,    27,    -1,    -1,    -1,    -1,    -1,
      47,    48,    49,    50,    51,    52,    53,    54,     6,    -1,
      -1,    -1,    -1,    -1,    47,    48,    49,    50,    51,    52,
      53,    54,     6,    -1,    -1,    -1,    -1,    -1,    -1,    27,
      -1,    -1,    -1,    -1,    -1,    -1,     6,    -1,    -1,    -1,
      -1,    -1,    -1,    27,    -1,    -1,    -1,    -1,    -1,    47,
      48,    49,    50,    51,    52,    53,    54,    27,    -1,    -1,
      -1,    -1,    -1,    47,    48,    49,    50,    51,    52,    53,
      54,     6,    -1,    -1,    -1,    -1,    -1,    47,    48,    49,
      50,    51,    52,    53,    54,     6,    -1,    -1,    -1,    -1,
      -1,    -1,    27,    -1,    -1,    -1,    -1,    -1,    -1,     6,
      -1,    -1,    -1,    -1,    -1,    -1,    27,    -1,    -1,    -1,
      -1,    -1,    47,    48,    49,    50,    51,    52,    53,    54,
      27,    -1,    -1,    -1,    -1,    -1,    47,    48,    49,    50,
      51,    52,    53,    54,    -1,    -1,     7,    -1,    -1,    -1,
      47,    48,    49,    50,    51,    52,    53,    54,    19,    20,
       7,    -1,    -1,    24,    25,    26,    27,    -1,    -1,    30,
      -1,    -1,    19,    20,    21,    -1,    -1,    -1,    -1,    -1,
      27,    -1,    -1,    -1,    45,    -1,    47,    48,    49,    50,
      51,    52,    53,    54,    -1,    -1,     7,    -1,    -1,    -1,
      47,    48,    49,    50,    51,    52,    53,    54,    19,    20,
      21,     7,    -1,    -1,    -1,    -1,    27,    -1,    -1,    -1,
      -1,    -1,    -1,    19,    20,    21,    -1,    -1,    -1,    -1,
      -1,    27,    -1,    -1,    -1,    -1,    47,    48,    49,    50,
      51,    52,    53,    54,    -1,    -1,    -1,     7,    -1,    -1,
      -1,    47,    48,    49,    50,    51,    52,    53,    54,    19,
      20,    21,     7,    -1,    -1,    -1,    -1,    27,    -1,    -1,
      -1,    -1,    -1,    -1,    19,    20,    21,    -1,    -1,    -1,
      -1,    -1,    27,    -1,    -1,    -1,    -1,    47,    48,    49,
      50,    51,    52,    53,    54,    -1,    -1,    -1,     7,    -1,
      -1,    -1,    47,    48,    49,    50,    51,    52,    53,    54,
      19,    20,    21,     7,    -1,    -1,    -1,    -1,    27,    -1,
      -1,    -1,    -1,    -1,    -1,    19,    20,    21,    -1,    -1,
      -1,    -1,    -1,    27,    -1,    -1,    -1,    -1,    47,    48,
      49,    50,    51,    52,    53,    54,    -1,    -1,    -1,     7,
      -1,    -1,    -1,    47,    48,    49,    50,    51,    52,    53,
      54,    19,    20,    21,     7,    -1,    -1,    -1,    -1,    27,
      -1,    -1,    -1,    -1,    -1,    -1,    -1,    20,    -1,    -1,
      -1,    -1,    -1,    -1,    27,    -1,    -1,    -1,    -1,    47,
      48,    49,    50,    51,    52,    53,    54,    -1,    -1,     7,
      -1,    -1,    45,    -1,    47,    48,    49,    50,    51,    52,
      53,    54,    20,    -1,    -1,    -1,    -1,    -1,    -1,    27,
      20,    -1,    -1,    -1,    -1,    -1,    -1,    27,    20,    -1,
      -1,    -1,    -1,    -1,    -1,    27,    -1,    45,    -1,    47,
      48,    49,    50,    51,    52,    53,    54,    47,    48,    49,
      50,    51,    52,    53,    54,    47,    48,    49,    50,    51,
      52,    53,    54,    20,    -1,    -1,    -1,    -1,    -1,    -1,
      27,    47,    48,    49,    50,    51,    52,    53,    54,    47,
      48,    49,    50,    51,    52,    53,    54,    -1,    -1,    -1,
      47,    48,    49,    50,    51,    52,    53,    54
};

/* YYSTOS[STATE-NUM] -- The symbol kind of the accessing symbol of
   state STATE-NUM.  */
static const yytype_uint8 yystos[] =
{
       0,     7,     9,    10,    15,    19,    20,    24,    25,    26,
      27,    28,    30,    32,    33,    35,    36,    37,    39,    40,
      41,    42,    45,    46,    47,    48,    49,    50,    51,    52,
      53,    54,    55,    56,    65,    66,    77,    79,    80,    85,
      86,    87,    93,    96,    97,   100,   103,   107,   109,   110,
     113,   115,   120,   121,   122,   123,   124,   129,   130,   131,
     132,   133,    47,    48,    49,    50,    51,    52,    53,    54,
     129,    45,    47,    48,    49,    50,    51,    52,    53,    54,
     120,   122,   128,    27,    47,    48,    49,    50,    51,    52,
      53,    54,    90,   101,   102,    30,    30,    19,    79,    79,
     120,     7,    19,    20,    45,    90,    93,    19,    21,    19,
      21,    19,    21,    19,    21,    19,    21,    19,    21,    19,
      21,    19,    21,    90,     0,    31,   115,   104,     7,    20,
      90,    94,    99,    79,    87,    19,    20,    19,    80,     3,
      79,   131,     4,    69,    70,    71,    72,    73,    74,     5,
       6,     7,     8,     9,    10,    11,    12,    13,    57,    58,
      59,    60,    61,    62,    63,    64,    68,    75,    82,    83,
       3,    11,    16,    18,    17,    19,    20,    21,    65,    66,
       8,    22,     3,    23,     4,    19,     3,    79,   120,    79,
      45,    82,   124,   125,   126,    45,     4,    19,    90,    27,
      47,    48,    49,    50,    51,    52,    53,    54,    55,    90,
     125,   127,    90,   127,    90,   127,    90,   127,    90,   127,
      90,   127,    90,   127,    90,   127,    90,    19,    20,   118,
     119,    90,    91,    45,    45,    89,    90,     4,    20,     3,
      81,   108,    93,   111,   120,    90,   114,   120,    87,   120,
     122,   122,   122,   122,   122,   122,   122,   124,   124,   124,
     124,   124,   124,   124,   124,   124,   124,   124,   124,   124,
     124,   124,   124,   124,   124,   124,   124,   124,    47,    48,
      49,    50,    51,    52,    53,    54,    47,    48,    49,    50,
      51,    52,    53,    54,   130,   130,   127,    23,   125,    90,
     122,    47,    48,    49,    50,    51,    52,    53,    54,    90,
      92,   123,    92,   101,    22,     8,    82,     3,    22,    22,
       3,    23,   120,     7,    20,    47,    49,    50,    51,    52,
      53,    54,    88,    90,    93,    19,     4,     3,    22,    22,
      22,    22,    22,    22,    22,    22,    90,   128,   115,     4,
      19,     3,    79,     8,    23,     3,    23,   123,   123,    20,
      94,   112,    79,    79,     3,    82,    22,    81,    82,    82,
      22,     3,    23,    90,    90,    90,    90,    90,    90,    90,
      90,     4,     3,    22,   115,    20,   124,   127,    45,    20,
      79,    20,    88,     6,    90,     6,    90,     6,    90,     6,
      90,     6,    90,     6,    90,     6,    90,     3,    22,     4,
       6,    90,    88,   123,    47,    48,    49,    50,    51,    52,
      53,    54,    55,    90,   125,     4,    23,   122,    92,    91,
      20,    90,    95,    98,    90,     4,    20,    23,    91,   120,
     120,    90,   133,   115,    43,   117,   124,   124,   125,   123,
      92,    38,    45,    82,    23,    45,    88,    23,    90,    90,
      90,    90,    90,    90,    90,     7,    20,    47,    49,    51,
      53,    90,    93,   106,   122,    90,    22,     4,   120,    79,
      22,    89,    19,     3,   123,   123,    79,    79,     3,    23,
      19,    23,   115,     3,    23,   124,    20,    23,    23,    20,
      88,     6,    90,     6,    90,     6,    90,     6,    90,     4,
       6,    90,     4,   105,   123,     3,    23,   123,    95,    23,
     120,   120,    90,   116,    21,    45,    45,     8,    88,    23,
      90,    90,    90,    90,   122,    90,   122,    80,   120,    19,
      22,    22,    22,   115,    21,    23,    23,    23,     8,    79,
      87,    22,    79,   123,   115,   115,    21,     8,    81,    90,
      22,    22,    22,   115
};

/* YYR1[RULE-NUM] -- Symbol kind of the left-hand side of rule RULE-NUM.  */
static const yytype_uint8 yyr1[] =
{
       0,    84,    85,    86,    87,    87,    88,    88,    88,    88,
      88,    88,    88,    88,    88,    88,    88,    88,    88,    88,
      88,    88,    88,    88,    88,    88,    88,    88,    88,    88,
      88,    88,    88,    88,    88,    88,    88,    88,    88,    88,
      88,    88,    88,    88,    89,    89,    90,    90,    90,    90,
      90,    90,    90,    90,    90,    91,    91,    91,    91,    92,
      92,    92,    92,    92,    92,    92,    92,    92,    92,    92,
      92,    92,    92,    92,    92,    92,    92,    92,    93,    93,
      93,    93,    93,    93,    93,    93,    94,    94,    94,    94,
      94,    94,    95,    95,    96,    96,    96,    96,    96,    96,
      96,    96,    96,    96,    97,    97,    98,    98,    99,    99,
     100,   100,   101,   101,   102,   102,   104,   103,   103,   103,
     103,   105,   103,   106,   103,   107,   108,   109,   110,   112,
     111,   113,   114,   114,   114,   115,   115,   115,   115,   115,
     115,   116,   115,   115,   115,   115,   115,   115,   115,   115,
     115,   115,   115,   115,   117,   118,   118,   119,   120,   120,
     121,   121,   121,   121,   121,   122,   122,   122,   122,   122,
     122,   122,   122,   123,   123,   123,   123,   124,   124,   124,
     124,   124,   124,   124,   124,   124,   124,   124,   124,   124,
     124,   124,   124,   124,   124,   124,   124,   125,   125,   125,
     125,   126,   127,   127,   127,   127,   127,   127,   127,   127,
     127,   127,   127,   127,   127,   127,   127,   127,   127,   127,
     127,   127,   127,   127,   127,   128,   128,   129,   129,   129,
     129,   129,   129,   129,   129,   129,   129,   129,   129,   129,
     129,   129,   129,   129,   129,   129,   129,   129,   129,   129,
     129,   130,   130,   131,   131,   131,   132,   132,   133,   133,
     133,   133,   133,   133,   133,   133,   133,   133,   133,   133,
     133,   133,   133,   133,   133,   133,   133,   133,   133,   133,
     133,   133,   133,   133,   133,   133,   133,   133,   133,   133,
     133,   133
};

/* YYR2[RULE-NUM] -- Number of symbols on the right-hand side of rule RULE-NUM.  */
static const yytype_int8 yyr2[] =
{
       0,     2,     2,     1,     1,     2,     0,     1,     3,     2,
       3,     2,     3,     2,     3,     2,     3,     2,     3,     2,
       3,     2,     3,     2,     3,     3,     5,     4,     3,     5,
       6,     7,     6,     5,     4,     5,     4,     5,     4,     5,
       4,     5,     4,     5,     1,     3,     1,     1,     1,     1,
       1,     1,     1,     1,     1,     1,     3,     4,     3,     1,
       2,     2,     2,     2,     2,     1,     1,     1,     1,     1,
       2,     1,     2,     1,     2,     1,     3,     3,     1,     4,
       7,     6,     9,     4,     7,     9,     1,     4,     3,     3,
       6,     5,     4,     6,     1,     1,     1,     1,     1,     1,
       1,     1,     1,     1,     1,     4,     1,     3,     1,     3,
       2,     5,     4,     3,     1,     3,     0,     4,     3,     2,
       5,     0,    10,     0,     9,     1,     1,     1,     1,     0,
       3,     1,     1,     3,     5,     1,     2,     2,     5,     2,
       1,     0,     8,     9,     9,     5,     5,     7,     3,     3,
       6,     2,     2,     3,     7,     7,     9,     2,     1,     3,
       1,     1,     1,     1,     1,     1,     3,     3,     3,     3,
       3,     3,     3,     1,     5,     3,     5,     1,     3,     3,
       3,     3,     3,     3,     3,     3,     3,     3,     3,     3,
       3,     3,     3,     3,     3,     3,     3,     1,     1,     3,
       5,     3,     0,     1,     1,     1,     1,     1,     1,     1,
       1,     1,     3,     1,     3,     3,     3,     3,     3,     3,
       3,     3,     3,     3,     5,     1,     3,     1,     1,     1,
       1,     1,     1,     1,     1,     3,     3,     3,     3,     3,
       3,     3,     3,     3,     3,     3,     3,     3,     3,     3,
       3,     1,     2,     1,     3,     3,     1,     2,     1,     1,
       1,     1,     1,     4,     4,     6,     3,     3,     3,     4,
       3,     4,     3,     4,     3,     4,     3,     4,     3,     4,
       3,     4,     3,     4,     2,     2,     4,     4,     3,     3,
       3,     1
};


enum { YYENOMEM = -2 };

#define yyerrok         (yyerrstatus = 0)
#define yyclearin       (yychar = YYEMPTY)

#define YYACCEPT        goto yyacceptlab
#define YYABORT         goto yyabortlab
#define YYERROR         goto yyerrorlab
#define YYNOMEM         goto yyexhaustedlab


#define YYRECOVERING()  (!!yyerrstatus)

#define YYBACKUP(Token, Value)                                    \
  do                                                              \
    if (yychar == YYEMPTY)                                        \
      {                                                           \
        yychar = (Token);                                         \
        yylval = (Value);                                         \
        YYPOPSTACK (yylen);                                       \
        yystate = *yyssp;                                         \
        goto yybackup;                                            \
      }                                                           \
    else                                                          \
      {                                                           \
        yyerror (YY_("syntax error: cannot back up")); \
        YYERROR;                                                  \
      }                                                           \
  while (0)

/* Backward compatibility with an undocumented macro.
   Use YYerror or YYUNDEF. */
#define YYERRCODE YYUNDEF


/* Enable debugging if requested.  */
#if YYDEBUG

# ifndef YYFPRINTF
#  include <stdio.h> /* INFRINGES ON USER NAME SPACE */
#  define YYFPRINTF fprintf
# endif

# define YYDPRINTF(Args)                        \
do {                                            \
  if (yydebug)                                  \
    YYFPRINTF Args;                             \
} while (0)




# define YY_SYMBOL_PRINT(Title, Kind, Value, Location)                    \
do {                                                                      \
  if (yydebug)                                                            \
    {                                                                     \
      YYFPRINTF (stderr, "%s ", Title);                                   \
      yy_symbol_print (stderr,                                            \
                  Kind, Value); \
      YYFPRINTF (stderr, "\n");                                           \
    }                                                                     \
} while (0)


/*-----------------------------------.
| Print this symbol's value on YYO.  |
`-----------------------------------*/

static void
yy_symbol_value_print (FILE *yyo,
                       yysymbol_kind_t yykind, YYSTYPE const * const yyvaluep)
{
  FILE *yyoutput = yyo;
  YY_USE (yyoutput);
  if (!yyvaluep)
    return;
  YY_IGNORE_MAYBE_UNINITIALIZED_BEGIN
  YY_USE (yykind);
  YY_IGNORE_MAYBE_UNINITIALIZED_END
}


/*---------------------------.
| Print this symbol on YYO.  |
`---------------------------*/

static void
yy_symbol_print (FILE *yyo,
                 yysymbol_kind_t yykind, YYSTYPE const * const yyvaluep)
{
  YYFPRINTF (yyo, "%s %s (",
             yykind < YYNTOKENS ? "token" : "nterm", yysymbol_name (yykind));

  yy_symbol_value_print (yyo, yykind, yyvaluep);
  YYFPRINTF (yyo, ")");
}

/*------------------------------------------------------------------.
| yy_stack_print -- Print the state stack from its BOTTOM up to its |
| TOP (included).                                                   |
`------------------------------------------------------------------*/

static void
yy_stack_print (yy_state_t *yybottom, yy_state_t *yytop)
{
  YYFPRINTF (stderr, "Stack now");
  for (; yybottom <= yytop; yybottom++)
    {
      int yybot = *yybottom;
      YYFPRINTF (stderr, " %d", yybot);
    }
  YYFPRINTF (stderr, "\n");
}

# define YY_STACK_PRINT(Bottom, Top)                            \
do {                                                            \
  if (yydebug)                                                  \
    yy_stack_print ((Bottom), (Top));                           \
} while (0)


/*------------------------------------------------.
| Report that the YYRULE is going to be reduced.  |
`------------------------------------------------*/

static void
yy_reduce_print (yy_state_t *yyssp, YYSTYPE *yyvsp,
                 int yyrule)
{
  int yylno = yyrline[yyrule];
  int yynrhs = yyr2[yyrule];
  int yyi;
  YYFPRINTF (stderr, "Reducing stack by rule %d (line %d):\n",
             yyrule - 1, yylno);
  /* The symbols being reduced.  */
  for (yyi = 0; yyi < yynrhs; yyi++)
    {
      YYFPRINTF (stderr, "   $%d = ", yyi + 1);
      yy_symbol_print (stderr,
                       YY_ACCESSING_SYMBOL (+yyssp[yyi + 1 - yynrhs]),
                       &yyvsp[(yyi + 1) - (yynrhs)]);
      YYFPRINTF (stderr, "\n");
    }
}

# define YY_REDUCE_PRINT(Rule)          \
do {                                    \
  if (yydebug)                          \
    yy_reduce_print (yyssp, yyvsp, Rule); \
} while (0)

/* Nonzero means print parse trace.  It is left uninitialized so that
   multiple parsers can coexist.  */
int yydebug;
#else /* !YYDEBUG */
# define YYDPRINTF(Args) ((void) 0)
# define YY_SYMBOL_PRINT(Title, Kind, Value, Location)
# define YY_STACK_PRINT(Bottom, Top)
# define YY_REDUCE_PRINT(Rule)
#endif /* !YYDEBUG */


/* YYINITDEPTH -- initial size of the parser's stacks.  */
#ifndef YYINITDEPTH
# define YYINITDEPTH 200
#endif

/* YYMAXDEPTH -- maximum size the stacks can grow to (effective only
   if the built-in stack extension method is used).

   Do not make this value too large; the results are undefined if
   YYSTACK_ALLOC_MAXIMUM < YYSTACK_BYTES (YYMAXDEPTH)
   evaluated with infinite-precision integer arithmetic.  */

#ifndef YYMAXDEPTH
# define YYMAXDEPTH 10000
#endif






/*-----------------------------------------------.
| Release the memory associated to this symbol.  |
`-----------------------------------------------*/

static void
yydestruct (const char *yymsg,
            yysymbol_kind_t yykind, YYSTYPE *yyvaluep)
{
  YY_USE (yyvaluep);
  if (!yymsg)
    yymsg = "Deleting";
  YY_SYMBOL_PRINT (yymsg, yykind, yyvaluep, yylocationp);

  YY_IGNORE_MAYBE_UNINITIALIZED_BEGIN
  YY_USE (yykind);
  YY_IGNORE_MAYBE_UNINITIALIZED_END
}


/* Lookahead token kind.  */
int yychar;

/* The semantic value of the lookahead symbol.  */
YYSTYPE yylval;
/* Number of syntax errors so far.  */
int yynerrs;




/*----------.
| yyparse.  |
`----------*/

int
yyparse (void)
{
    yy_state_fast_t yystate = 0;
    /* Number of tokens to shift before error messages enabled.  */
    int yyerrstatus = 0;

    /* Refer to the stacks through separate pointers, to allow yyoverflow
       to reallocate them elsewhere.  */

    /* Their size.  */
    YYPTRDIFF_T yystacksize = YYINITDEPTH;

    /* The state stack: array, bottom, top.  */
    yy_state_t yyssa[YYINITDEPTH];
    yy_state_t *yyss = yyssa;
    yy_state_t *yyssp = yyss;

    /* The semantic value stack: array, bottom, top.  */
    YYSTYPE yyvsa[YYINITDEPTH];
    YYSTYPE *yyvs = yyvsa;
    YYSTYPE *yyvsp = yyvs;

  int yyn;
  /* The return value of yyparse.  */
  int yyresult;
  /* Lookahead symbol kind.  */
  yysymbol_kind_t yytoken = YYSYMBOL_YYEMPTY;
  /* The variables used to return semantic value and location from the
     action routines.  */
  YYSTYPE yyval;



#define YYPOPSTACK(N)   (yyvsp -= (N), yyssp -= (N))

  /* The number of symbols on the RHS of the reduced rule.
     Keep to zero when no symbol should be popped.  */
  int yylen = 0;

  YYDPRINTF ((stderr, "Starting parse\n"));

  yychar = YYEMPTY; /* Cause a token to be read.  */

  goto yysetstate;


/*------------------------------------------------------------.
| yynewstate -- push a new state, which is found in yystate.  |
`------------------------------------------------------------*/
yynewstate:
  /* In all cases, when you get here, the value and location stacks
     have just been pushed.  So pushing a state here evens the stacks.  */
  yyssp++;


/*--------------------------------------------------------------------.
| yysetstate -- set current state (the top of the stack) to yystate.  |
`--------------------------------------------------------------------*/
yysetstate:
  YYDPRINTF ((stderr, "Entering state %d\n", yystate));
  YY_ASSERT (0 <= yystate && yystate < YYNSTATES);
  YY_IGNORE_USELESS_CAST_BEGIN
  *yyssp = YY_CAST (yy_state_t, yystate);
  YY_IGNORE_USELESS_CAST_END
  YY_STACK_PRINT (yyss, yyssp);

  if (yyss + yystacksize - 1 <= yyssp)
#if !defined yyoverflow && !defined YYSTACK_RELOCATE
    YYNOMEM;
#else
    {
      /* Get the current used size of the three stacks, in elements.  */
      YYPTRDIFF_T yysize = yyssp - yyss + 1;

# if defined yyoverflow
      {
        /* Give user a chance to reallocate the stack.  Use copies of
           these so that the &'s don't force the real ones into
           memory.  */
        yy_state_t *yyss1 = yyss;
        YYSTYPE *yyvs1 = yyvs;

        /* Each stack pointer address is followed by the size of the
           data in use in that stack, in bytes.  This used to be a
           conditional around just the two extra args, but that might
           be undefined if yyoverflow is a macro.  */
        yyoverflow (YY_("memory exhausted"),
                    &yyss1, yysize * YYSIZEOF (*yyssp),
                    &yyvs1, yysize * YYSIZEOF (*yyvsp),
                    &yystacksize);
        yyss = yyss1;
        yyvs = yyvs1;
      }
# else /* defined YYSTACK_RELOCATE */
      /* Extend the stack our own way.  */
      if (YYMAXDEPTH <= yystacksize)
        YYNOMEM;
      yystacksize *= 2;
      if (YYMAXDEPTH < yystacksize)
        yystacksize = YYMAXDEPTH;

      {
        yy_state_t *yyss1 = yyss;
        union yyalloc *yyptr =
          YY_CAST (union yyalloc *,
                   YYSTACK_ALLOC (YY_CAST (YYSIZE_T, YYSTACK_BYTES (yystacksize))));
        if (! yyptr)
          YYNOMEM;
        YYSTACK_RELOCATE (yyss_alloc, yyss);
        YYSTACK_RELOCATE (yyvs_alloc, yyvs);
#  undef YYSTACK_RELOCATE
        if (yyss1 != yyssa)
          YYSTACK_FREE (yyss1);
      }
# endif

      yyssp = yyss + yysize - 1;
      yyvsp = yyvs + yysize - 1;

      YY_IGNORE_USELESS_CAST_BEGIN
      YYDPRINTF ((stderr, "Stack size increased to %ld\n",
                  YY_CAST (long, yystacksize)));
      YY_IGNORE_USELESS_CAST_END

      if (yyss + yystacksize - 1 <= yyssp)
        YYABORT;
    }
#endif /* !defined yyoverflow && !defined YYSTACK_RELOCATE */


  if (yystate == YYFINAL)
    YYACCEPT;

  goto yybackup;


/*-----------.
| yybackup.  |
`-----------*/
yybackup:
  /* Do appropriate processing given the current state.  Read a
     lookahead token if we need one and don't already have one.  */

  /* First try to decide what to do without reference to lookahead token.  */
  yyn = yypact[yystate];
  if (yypact_value_is_default (yyn))
    goto yydefault;

  /* Not known => get a lookahead token if don't already have one.  */

  /* YYCHAR is either empty, or end-of-input, or a valid lookahead.  */
  if (yychar == YYEMPTY)
    {
      YYDPRINTF ((stderr, "Reading a token\n"));
      yychar = yylex ();
    }

  if (yychar <= YYEOF)
    {
      yychar = YYEOF;
      yytoken = YYSYMBOL_YYEOF;
      YYDPRINTF ((stderr, "Now at end of input.\n"));
    }
  else if (yychar == YYerror)
    {
      /* The scanner already issued an error message, process directly
         to error recovery.  But do not keep the error token as
         lookahead, it is too special and may lead us to an endless
         loop in error recovery. */
      yychar = YYUNDEF;
      yytoken = YYSYMBOL_YYerror;
      goto yyerrlab1;
    }
  else
    {
      yytoken = YYTRANSLATE (yychar);
      YY_SYMBOL_PRINT ("Next token is", yytoken, &yylval, &yylloc);
    }

  /* If the proper action on seeing token YYTOKEN is to reduce or to
     detect an error, take that action.  */
  yyn += yytoken;
  if (yyn < 0 || YYLAST < yyn || yycheck[yyn] != yytoken)
    goto yydefault;
  yyn = yytable[yyn];
  if (yyn <= 0)
    {
      if (yytable_value_is_error (yyn))
        goto yyerrlab;
      yyn = -yyn;
      goto yyreduce;
    }

  /* Count tokens shifted since error; after three, turn off error
     status.  */
  if (yyerrstatus)
    yyerrstatus--;

  /* Shift the lookahead token.  */
  YY_SYMBOL_PRINT ("Shifting", yytoken, &yylval, &yylloc);
  yystate = yyn;
  YY_IGNORE_MAYBE_UNINITIALIZED_BEGIN
  *++yyvsp = yylval;
  YY_IGNORE_MAYBE_UNINITIALIZED_END

  /* Discard the shifted token.  */
  yychar = YYEMPTY;
  goto yynewstate;


/*-----------------------------------------------------------.
| yydefault -- do the default action for the current state.  |
`-----------------------------------------------------------*/
yydefault:
  yyn = yydefact[yystate];
  if (yyn == 0)
    goto yyerrlab;
  goto yyreduce;


/*-----------------------------.
| yyreduce -- do a reduction.  |
`-----------------------------*/
yyreduce:
  /* yyn is the number of a rule to reduce with.  */
  yylen = yyr2[yyn];

  /* If YYLEN is nonzero, implement the default value of the action:
     '$$ = $1'.

     Otherwise, the following line sets YYVAL to garbage.
     This behavior is undocumented and Bison
     users should not rely upon it.  Assigning to YYVAL
     unconditionally makes the parser a bit smaller, and it avoids a
     GCC warning that YYVAL may be used uninitialized.  */
  yyval = yyvsp[1-yylen];


  YY_REDUCE_PRINT (yyn);
  switch (yyn)
    {
  case 2: /* start: input ENDOFFILE  */
#line 342 "lg.ypp"
                         {
                        if(  ffapi::ff_justcompile) exit(0);
    // clean FH  mach 2014
		        const char *  magicffglut="#!ffglutdata4.1\n";// for complex and vector 3d plot
			//FFCS: divert stream to FFCS
                        if(ThePlotStream) ffapi::fwriteinit(magicffglut,strlen(magicffglut),1,ThePlotStream);

                        // <<sizestack_set>>
                        size_t sizestack = currentblock->size()+1024 ; //  before close

                        // <<close_final_block>>
                       // $1+=currentblock->close(currentblock);
                       (yyvsp[-1].cinst).setclose(Block::snewclose(currentblock));// Sep 2016 FH
                        if(verbosity>2 || ( (mpirank==0) && verbosity)) cout << " sizestack + 1024 =" << sizestack << "  ( " << sizestack-1024 <<" )\n" ;
                        size_t lg0,lg1;
                        ffapi::ifchtmpdir(); // change  to tmp after compile FH sep 2015 ...
                        int NbPtr = ShowAlloc("init execution ",lg0); // number of un delele ptr
                        debugstack= new vector<pair<const E_Routine*,int> >;
                        size_t stu0=storageused(); // get Storage usage
			UnShowAlloc =0;// add FH for parallee
                        if(verbosity>2  || ( (mpirank==0) && verbosity) ) cout << endl;
                        {

                            // <<create_global_FF_stack>> calls [[file:../fflib/ffstack.hpp::newStack]]

                            Stack stack = newStack(sizestack);

                        double CPUcompile= CPUtime();
                        try {

                          // <<evaluate_parsed_FF_script>> calls [[file:../fflib/AFunction.hpp::CListOfInst::eval]]
                          (yyvsp[-1].cinst).eval(stack);
                        }
                        catch ( E_exception & e)  {
                          cerr << e.what() << " ,  mpirank " << mpirank << endl;
                          return 1; }
                        catch( Error & err) {
                          cerr << err.what() << endl;
			  cerr << " err code " << err.errcode() << " ,  mpirank " << mpirank << endl;
                          return err.errcode();
                        }
                         catch( ...) { cerr << "Strange catch exception ???\n";
                          cerr << " at exec line  " << TheCurrentLine << " ,  mpirank " << mpirank << endl;
                          return 1;
                         }

                        if(verbosity)  cout << "times: compile "<< CPUcompile-CPUcompileInit <<"s, execution "
			    <<  CPUtime()-CPUcompile  <<"s,  mpirank:" << mpirank << endl;


                        // <<delete_global_FF_stack>>

                        deleteStack(stack);

                        //debugstack.clear()
                        }
                        fingraphique();
			//FFCS: divert stream to FFCS
			if(ThePlotStream) {ffapi::ff_pclose(ThePlotStream); ThePlotStream=0;}
			UnShowAlloc =1;
                        if(debugstack) delete debugstack;
                        NbPtr = ShowAlloc("end execution -- ",lg1) - NbPtr;
                        long stu1 =storageused()-stu0    ;


			    if (verbosity && (NbPtr || (stu1>100000) )) { cout << " ######## unfreed pointers   " << NbPtr
			                      << " Nb pointer,   " <<  lg1-lg0 << "Bytes " << " ,  mpirank " << mpirank << ", memory leak ="<< stu1 <<  endl;}
  return 0;}
#line 2104 "lg.tab.cpp"
    break;

  case 4: /* instructions: instruction  */
#line 416 "lg.ypp"
                                                                          {(yyval.cinst) = (yyvsp[0].cexp);}
#line 2110 "lg.tab.cpp"
    break;

  case 5: /* instructions: instructions instruction  */
#line 417 "lg.ypp"
                                                                          {(yyval.cinst) = ((yyvsp[-1].cinst)+=(yyvsp[0].cexp));}
#line 2116 "lg.tab.cpp"
    break;

  case 6: /* list_of_id_args: %empty  */
#line 423 "lg.ypp"
                                               { (yyval.clist_id) = new ListOfId();}
#line 2122 "lg.tab.cpp"
    break;

  case 7: /* list_of_id_args: id  */
#line 424 "lg.ypp"
                                               { (yyval.clist_id) = new ListOfId(); (yyval.clist_id)->push_back(UnId((yyvsp[0].str)));}
#line 2128 "lg.tab.cpp"
    break;

  case 8: /* list_of_id_args: id '=' no_comma_expr  */
#line 425 "lg.ypp"
                                               { (yyval.clist_id) = new ListOfId(); (yyval.clist_id)->push_back(UnId((yyvsp[-2].str),(yyvsp[0].cexp)));}
#line 2134 "lg.tab.cpp"
    break;

  case 9: /* list_of_id_args: FESPACE id  */
#line 426 "lg.ypp"
                                               { (yyval.clist_id) = new ListOfId(); (yyval.clist_id)->push_back(UnId((yyvsp[0].str),Find((yyvsp[-1].str)),atype<FE<double,2> **>()));}
#line 2140 "lg.tab.cpp"
    break;

  case 10: /* list_of_id_args: FESPACE '&' id  */
#line 427 "lg.ypp"
                                               { (yyval.clist_id) = new ListOfId(); (yyval.clist_id)->push_back(UnId((yyvsp[0].str),Find((yyvsp[-2].str)),atype<FE<double,2> **>(),true));}
#line 2146 "lg.tab.cpp"
    break;

  case 11: /* list_of_id_args: FESPACE3 id  */
#line 428 "lg.ypp"
                                               { (yyval.clist_id) = new ListOfId(); (yyval.clist_id)->push_back(UnId((yyvsp[0].str),Find((yyvsp[-1].str)),atype<FE<double,3> **>()));}
#line 2152 "lg.tab.cpp"
    break;

  case 12: /* list_of_id_args: FESPACE3 '&' id  */
#line 429 "lg.ypp"
                                               { (yyval.clist_id) = new ListOfId(); (yyval.clist_id)->push_back(UnId((yyvsp[0].str),Find((yyvsp[-2].str)),atype<FE<double,3> **>(),true));}
#line 2158 "lg.tab.cpp"
    break;

  case 13: /* list_of_id_args: FESPACED3 id  */
#line 430 "lg.ypp"
                                                { (yyval.clist_id) = new ListOfId(); (yyval.clist_id)->push_back(UnId((yyvsp[0].str),Find((yyvsp[-1].str)),atype<FE<double,30> **>()));}
#line 2164 "lg.tab.cpp"
    break;

  case 14: /* list_of_id_args: FESPACED3 '&' id  */
#line 431 "lg.ypp"
                                                { (yyval.clist_id) = new ListOfId(); (yyval.clist_id)->push_back(UnId((yyvsp[0].str),Find((yyvsp[-2].str)),atype<FE<double,30> **>(),true));}
#line 2170 "lg.tab.cpp"
    break;

  case 15: /* list_of_id_args: FESPACES id  */
#line 432 "lg.ypp"
                                               { (yyval.clist_id) = new ListOfId(); (yyval.clist_id)->push_back(UnId((yyvsp[0].str),Find((yyvsp[-1].str)),atype<FE<double,4> **>()));}
#line 2176 "lg.tab.cpp"
    break;

  case 16: /* list_of_id_args: FESPACES '&' id  */
#line 433 "lg.ypp"
                                               { (yyval.clist_id) = new ListOfId(); (yyval.clist_id)->push_back(UnId((yyvsp[0].str),Find((yyvsp[-2].str)),atype<FE<double,4> **>(),true));}
#line 2182 "lg.tab.cpp"
    break;

  case 17: /* list_of_id_args: FESPACEDS id  */
#line 434 "lg.ypp"
                                               { (yyval.clist_id) = new ListOfId(); (yyval.clist_id)->push_back(UnId((yyvsp[0].str),Find((yyvsp[-1].str)),atype<FE<double,40> **>())); }
#line 2188 "lg.tab.cpp"
    break;

  case 18: /* list_of_id_args: FESPACEDS '&' id  */
#line 435 "lg.ypp"
                                               { (yyval.clist_id) = new ListOfId(); (yyval.clist_id)->push_back(UnId((yyvsp[0].str),Find((yyvsp[-2].str)),atype<FE<double,40> **>(),true)); }
#line 2194 "lg.tab.cpp"
    break;

  case 19: /* list_of_id_args: FESPACEL id  */
#line 436 "lg.ypp"
                                               { (yyval.clist_id) = new ListOfId(); (yyval.clist_id)->push_back(UnId((yyvsp[0].str),Find((yyvsp[-1].str)),atype<FE<double,5> **>()));}
#line 2200 "lg.tab.cpp"
    break;

  case 20: /* list_of_id_args: FESPACEL '&' id  */
#line 437 "lg.ypp"
                                               { (yyval.clist_id) = new ListOfId(); (yyval.clist_id)->push_back(UnId((yyvsp[0].str),Find((yyvsp[-2].str)),atype<FE<double,5> **>(),true));}
#line 2206 "lg.tab.cpp"
    break;

  case 21: /* list_of_id_args: FESPACEDL id  */
#line 438 "lg.ypp"
                                               { (yyval.clist_id) = new ListOfId(); (yyval.clist_id)->push_back(UnId((yyvsp[0].str),Find((yyvsp[-1].str)),atype<FE<double,50> **>()));}
#line 2212 "lg.tab.cpp"
    break;

  case 22: /* list_of_id_args: FESPACEDL '&' id  */
#line 439 "lg.ypp"
                                               { (yyval.clist_id) = new ListOfId(); (yyval.clist_id)->push_back(UnId((yyvsp[0].str),Find((yyvsp[-2].str)),atype<FE<double,50> **>(),true));}
#line 2218 "lg.tab.cpp"
    break;

  case 23: /* list_of_id_args: type_of_dcl id  */
#line 440 "lg.ypp"
                                               { (yyval.clist_id) = new ListOfId(); (yyval.clist_id)->push_back(UnId((yyvsp[0].str),C_F0(),(yyvsp[-1].type)->right()));}
#line 2224 "lg.tab.cpp"
    break;

  case 24: /* list_of_id_args: type_of_dcl '&' id  */
#line 441 "lg.ypp"
                                               { (yyval.clist_id) = new ListOfId(); (yyval.clist_id)->push_back(UnId((yyvsp[0].str),C_F0(),(yyvsp[-2].type),true));}
#line 2230 "lg.tab.cpp"
    break;

  case 25: /* list_of_id_args: '[' list_of_id_args ']'  */
#line 442 "lg.ypp"
                                               { (yyval.clist_id) = new ListOfId(); (yyval.clist_id)->push_back(UnId((yyvsp[-1].clist_id)));}
#line 2236 "lg.tab.cpp"
    break;

  case 26: /* list_of_id_args: '<' '[' list_of_id_args ']' '>'  */
#line 443 "lg.ypp"
                                               { (yyval.clist_id) = new ListOfId(); (yyval.clist_id)->push_back(UnId((yyvsp[-2].clist_id),true,true));}
#line 2242 "lg.tab.cpp"
    break;

  case 27: /* list_of_id_args: '<' '[' list_of_id_args ']'  */
#line 444 "lg.ypp"
                                               { (yyval.clist_id) = new ListOfId(); (yyval.clist_id)->push_back(UnId((yyvsp[-1].clist_id),true,false));}
#line 2248 "lg.tab.cpp"
    break;

  case 28: /* list_of_id_args: list_of_id_args ',' id  */
#line 445 "lg.ypp"
                                               { (yyval.clist_id) = (yyvsp[-2].clist_id); (yyval.clist_id)->push_back(UnId((yyvsp[0].str)));}
#line 2254 "lg.tab.cpp"
    break;

  case 29: /* list_of_id_args: list_of_id_args ',' '[' list_of_id_args ']'  */
#line 446 "lg.ypp"
                                                { (yyval.clist_id) = (yyvsp[-4].clist_id); (yyval.clist_id)->push_back(UnId((yyvsp[-1].clist_id)));}
#line 2260 "lg.tab.cpp"
    break;

  case 30: /* list_of_id_args: list_of_id_args ',' '[' list_of_id_args ']' '>'  */
#line 447 "lg.ypp"
                                                    { (yyval.clist_id) = (yyvsp[-5].clist_id); (yyval.clist_id)->push_back(UnId((yyvsp[-2].clist_id),false,true));}
#line 2266 "lg.tab.cpp"
    break;

  case 31: /* list_of_id_args: list_of_id_args ',' '<' '[' list_of_id_args ']' '>'  */
#line 448 "lg.ypp"
                                                        { (yyval.clist_id) = (yyvsp[-6].clist_id); (yyval.clist_id)->push_back(UnId((yyvsp[-2].clist_id),true,true));}
#line 2272 "lg.tab.cpp"
    break;

  case 32: /* list_of_id_args: list_of_id_args ',' '<' '[' list_of_id_args ']'  */
#line 449 "lg.ypp"
                                                     { (yyval.clist_id) = (yyvsp[-5].clist_id); (yyval.clist_id)->push_back(UnId((yyvsp[-1].clist_id),true,false));}
#line 2278 "lg.tab.cpp"
    break;

  case 33: /* list_of_id_args: list_of_id_args ',' id '=' no_comma_expr  */
#line 450 "lg.ypp"
                                               { (yyval.clist_id) = (yyvsp[-4].clist_id); (yyval.clist_id)->push_back(UnId((yyvsp[-2].str),(yyvsp[0].cexp)));}
#line 2284 "lg.tab.cpp"
    break;

  case 34: /* list_of_id_args: list_of_id_args ',' FESPACE id  */
#line 451 "lg.ypp"
                                               { (yyval.clist_id) = (yyvsp[-3].clist_id); (yyval.clist_id)->push_back(UnId((yyvsp[0].str),Find((yyvsp[-1].str)),atype<FE<double,2> **>()));}
#line 2290 "lg.tab.cpp"
    break;

  case 35: /* list_of_id_args: list_of_id_args ',' FESPACE '&' id  */
#line 452 "lg.ypp"
                                               { (yyval.clist_id) = (yyvsp[-4].clist_id); (yyval.clist_id)->push_back(UnId((yyvsp[0].str),Find((yyvsp[-2].str)),atype<FE<double,2> **>(),true));}
#line 2296 "lg.tab.cpp"
    break;

  case 36: /* list_of_id_args: list_of_id_args ',' FESPACE3 id  */
#line 453 "lg.ypp"
                                               { (yyval.clist_id) = (yyvsp[-3].clist_id); (yyval.clist_id)->push_back(UnId((yyvsp[0].str),Find((yyvsp[-1].str)),atype<FE<double,3> **>()));}
#line 2302 "lg.tab.cpp"
    break;

  case 37: /* list_of_id_args: list_of_id_args ',' FESPACE3 '&' id  */
#line 454 "lg.ypp"
                                               { (yyval.clist_id) = (yyvsp[-4].clist_id); (yyval.clist_id)->push_back(UnId((yyvsp[0].str),Find((yyvsp[-2].str)),atype<FE<double,3> **>(),true));}
#line 2308 "lg.tab.cpp"
    break;

  case 38: /* list_of_id_args: list_of_id_args ',' FESPACES id  */
#line 455 "lg.ypp"
                                               { (yyval.clist_id) = (yyvsp[-3].clist_id); (yyval.clist_id)->push_back(UnId((yyvsp[0].str),Find((yyvsp[-1].str)),atype<FE<double,4> **>()));}
#line 2314 "lg.tab.cpp"
    break;

  case 39: /* list_of_id_args: list_of_id_args ',' FESPACES '&' id  */
#line 456 "lg.ypp"
                                               { (yyval.clist_id) = (yyvsp[-4].clist_id); (yyval.clist_id)->push_back(UnId((yyvsp[0].str),Find((yyvsp[-2].str)),atype<FE<double,4> **>(),true));}
#line 2320 "lg.tab.cpp"
    break;

  case 40: /* list_of_id_args: list_of_id_args ',' FESPACEL id  */
#line 457 "lg.ypp"
                                               { (yyval.clist_id) = (yyvsp[-3].clist_id); (yyval.clist_id)->push_back(UnId((yyvsp[0].str),Find((yyvsp[-1].str)),atype<FE<double,5> **>()));}
#line 2326 "lg.tab.cpp"
    break;

  case 41: /* list_of_id_args: list_of_id_args ',' FESPACEL '&' id  */
#line 458 "lg.ypp"
                                               { (yyval.clist_id) = (yyvsp[-4].clist_id); (yyval.clist_id)->push_back(UnId((yyvsp[0].str),Find((yyvsp[-2].str)),atype<FE<double,5> **>(),true));}
#line 2332 "lg.tab.cpp"
    break;

  case 42: /* list_of_id_args: list_of_id_args ',' type_of_dcl id  */
#line 459 "lg.ypp"
                                               { (yyval.clist_id) = (yyvsp[-3].clist_id); (yyval.clist_id)->push_back(UnId((yyvsp[0].str),C_F0(),(yyvsp[-1].type)->right()));}
#line 2338 "lg.tab.cpp"
    break;

  case 43: /* list_of_id_args: list_of_id_args ',' type_of_dcl '&' id  */
#line 460 "lg.ypp"
                                               { (yyval.clist_id) = (yyvsp[-4].clist_id); (yyval.clist_id)->push_back(UnId((yyvsp[0].str),C_F0(),(yyvsp[-2].type),true));}
#line 2344 "lg.tab.cpp"
    break;

  case 44: /* list_of_id1: id  */
#line 463 "lg.ypp"
                                      { (yyval.clist_id) = new ListOfId(); (yyval.clist_id)->push_back(UnId((yyvsp[0].str)));}
#line 2350 "lg.tab.cpp"
    break;

  case 45: /* list_of_id1: list_of_id1 ',' id  */
#line 464 "lg.ypp"
                                      { (yyval.clist_id)=(yyvsp[-2].clist_id)  ; (yyval.clist_id)->push_back(UnId((yyvsp[0].str)));}
#line 2356 "lg.tab.cpp"
    break;

  case 55: /* list_of_dcls: id  */
#line 472 "lg.ypp"
                                    {(yyval.cexp)=currentblock->NewVar<LocalVariable>((yyvsp[0].str),dcltype);}
#line 2362 "lg.tab.cpp"
    break;

  case 56: /* list_of_dcls: id '=' no_comma_expr  */
#line 473 "lg.ypp"
                                    {(yyval.cexp)=currentblock->NewVar<LocalVariable>((yyvsp[-2].str),dcltype,(yyvsp[0].cexp));}
#line 2368 "lg.tab.cpp"
    break;

  case 57: /* list_of_dcls: id '(' parameters_list ')'  */
#line 474 "lg.ypp"
                                    {(yyval.cexp)=currentblock->NewVar<LocalVariable>((yyvsp[-3].str),dcltype,(yyvsp[-1].args));(yyvsp[-1].args).destroy();}
#line 2374 "lg.tab.cpp"
    break;

  case 58: /* list_of_dcls: list_of_dcls ',' list_of_dcls  */
#line 475 "lg.ypp"
                                    {(yyval.cexp)=C_F0((yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 2380 "lg.tab.cpp"
    break;

  case 59: /* parameters_list: no_set_expr  */
#line 481 "lg.ypp"
                                                 { (yyval.args)=(yyvsp[0].cexp);}
#line 2386 "lg.tab.cpp"
    break;

  case 60: /* parameters_list: FESPACE id  */
#line 482 "lg.ypp"
                                                 { (yyval.args)=Find((yyvsp[-1].str));}
#line 2392 "lg.tab.cpp"
    break;

  case 61: /* parameters_list: FESPACE1 id  */
#line 483 "lg.ypp"
                                                 { (yyval.args)=Find((yyvsp[-1].str));}
#line 2398 "lg.tab.cpp"
    break;

  case 62: /* parameters_list: FESPACE3 id  */
#line 484 "lg.ypp"
                                                 { (yyval.args)=Find((yyvsp[-1].str));}
#line 2404 "lg.tab.cpp"
    break;

  case 63: /* parameters_list: FESPACES id  */
#line 485 "lg.ypp"
                                           { (yyval.args)=Find((yyvsp[-1].str));}
#line 2410 "lg.tab.cpp"
    break;

  case 64: /* parameters_list: FESPACEL id  */
#line 486 "lg.ypp"
                                           { (yyval.args)=Find((yyvsp[-1].str));}
#line 2416 "lg.tab.cpp"
    break;

  case 65: /* parameters_list: FESPACE  */
#line 487 "lg.ypp"
                                           { (yyval.args)=Find((yyvsp[0].str));}
#line 2422 "lg.tab.cpp"
    break;

  case 66: /* parameters_list: FESPACE1  */
#line 488 "lg.ypp"
                                           { (yyval.args)=Find((yyvsp[0].str));}
#line 2428 "lg.tab.cpp"
    break;

  case 67: /* parameters_list: FESPACE3  */
#line 489 "lg.ypp"
                                           { (yyval.args)=Find((yyvsp[0].str));}
#line 2434 "lg.tab.cpp"
    break;

  case 68: /* parameters_list: FESPACES  */
#line 490 "lg.ypp"
                                           { (yyval.args)=Find((yyvsp[0].str));}
#line 2440 "lg.tab.cpp"
    break;

  case 69: /* parameters_list: FESPACEL  */
#line 491 "lg.ypp"
                                           { (yyval.args)=Find((yyvsp[0].str));}
#line 2446 "lg.tab.cpp"
    break;

  case 70: /* parameters_list: FESPACEDS id  */
#line 492 "lg.ypp"
                                           { (yyval.args)=Find((yyvsp[-1].str));}
#line 2452 "lg.tab.cpp"
    break;

  case 71: /* parameters_list: FESPACEDS  */
#line 493 "lg.ypp"
                                           { (yyval.args)=Find((yyvsp[0].str));}
#line 2458 "lg.tab.cpp"
    break;

  case 72: /* parameters_list: FESPACED3 id  */
#line 494 "lg.ypp"
                                           { (yyval.args)=Find((yyvsp[-1].str));}
#line 2464 "lg.tab.cpp"
    break;

  case 73: /* parameters_list: FESPACED3  */
#line 495 "lg.ypp"
                                           { (yyval.args)=Find((yyvsp[0].str));}
#line 2470 "lg.tab.cpp"
    break;

  case 74: /* parameters_list: FESPACEDL id  */
#line 496 "lg.ypp"
                                                 { (yyval.args)=Find((yyvsp[-1].str));}
#line 2476 "lg.tab.cpp"
    break;

  case 75: /* parameters_list: FESPACEDL  */
#line 497 "lg.ypp"
                                           { (yyval.args)=Find((yyvsp[0].str));}
#line 2482 "lg.tab.cpp"
    break;

  case 76: /* parameters_list: id '=' no_set_expr  */
#line 498 "lg.ypp"
                                                 { (yyval.args)=make_pair<const char *,const C_F0>((const char *) (yyvsp[-2].str),(C_F0) (yyvsp[0].cexp));}
#line 2488 "lg.tab.cpp"
    break;

  case 77: /* parameters_list: parameters_list ',' parameters_list  */
#line 499 "lg.ypp"
                                                 { (yyval.args) = ((yyvsp[-2].args) += (yyvsp[0].args)); (yyvsp[0].args).destroy(); }
#line 2494 "lg.tab.cpp"
    break;

  case 79: /* type_of_dcl: TYPE '[' TYPE ']'  */
#line 505 "lg.ypp"
                                              {(yyval.type)=TypeArray((yyvsp[-3].type),(yyvsp[-1].type));}
#line 2500 "lg.tab.cpp"
    break;

  case 80: /* type_of_dcl: TYPE '[' TYPE ']' '[' TYPE ']'  */
#line 506 "lg.ypp"
                                              {(yyval.type)=TypeArray(TypeArray((yyvsp[-6].type),(yyvsp[-4].type)),(yyvsp[-1].type));}
#line 2506 "lg.tab.cpp"
    break;

  case 81: /* type_of_dcl: TYPE '[' TYPE ',' TYPE ']'  */
#line 507 "lg.ypp"
                                              {(yyval.type)=TypeArray((yyvsp[-5].type),(yyvsp[-3].type),(yyvsp[-1].type));}
#line 2512 "lg.tab.cpp"
    break;

  case 82: /* type_of_dcl: TYPE '[' TYPE ',' TYPE ']' '[' TYPE ']'  */
#line 508 "lg.ypp"
                                              {(yyval.type)=TypeArray(TypeArray((yyvsp[-8].type),(yyvsp[-6].type),(yyvsp[-4].type)),(yyvsp[-1].type));}
#line 2518 "lg.tab.cpp"
    break;

  case 83: /* type_of_dcl: TYPE '<' TYPE '>'  */
#line 509 "lg.ypp"
                                              {(yyval.type)=TypeTemplate((yyvsp[-3].type),(yyvsp[-1].type));}
#line 2524 "lg.tab.cpp"
    break;

  case 84: /* type_of_dcl: TYPE '<' TYPE '>' '[' TYPE ']'  */
#line 510 "lg.ypp"
                                              {(yyval.type)=TypeArray(TypeTemplate((yyvsp[-6].type),(yyvsp[-4].type)),(yyvsp[-1].type));}
#line 2530 "lg.tab.cpp"
    break;

  case 85: /* type_of_dcl: TYPE '<' TYPE '>' '[' TYPE ',' TYPE ']'  */
#line 511 "lg.ypp"
                                              {(yyval.type)=TypeArray(TypeTemplate((yyvsp[-8].type),(yyvsp[-6].type)),(yyvsp[-3].type),(yyvsp[-1].type));}
#line 2536 "lg.tab.cpp"
    break;

  case 86: /* ID_space: id  */
#line 515 "lg.ypp"
                                              { (yyval.cexp) =  NewFEvariable((yyvsp[0].str),currentblock,fespacetype,fespacecomplex,fespacedim); }
#line 2542 "lg.tab.cpp"
    break;

  case 87: /* ID_space: id '[' no_set_expr ']'  */
#line 516 "lg.ypp"
                                              { (yyval.cexp) =  NewFEarray((yyvsp[-3].str),currentblock,fespacetype,(yyvsp[-1].cexp),fespacecomplex,fespacedim); }
#line 2548 "lg.tab.cpp"
    break;

  case 88: /* ID_space: id '=' no_set_expr  */
#line 517 "lg.ypp"
                                              { (yyval.cexp) =  NewFEvariable((yyvsp[-2].str),currentblock,fespacetype,(yyvsp[0].cexp),fespacecomplex,fespacedim);}
#line 2554 "lg.tab.cpp"
    break;

  case 89: /* ID_space: '[' list_of_id1 ']'  */
#line 518 "lg.ypp"
                                              { (yyval.cexp) =  NewFEvariable((yyvsp[-1].clist_id),currentblock,fespacetype,fespacecomplex,fespacedim);}
#line 2560 "lg.tab.cpp"
    break;

  case 90: /* ID_space: '[' list_of_id1 ']' '[' no_set_expr ']'  */
#line 519 "lg.ypp"
                                              { (yyval.cexp) =  NewFEarray((yyvsp[-4].clist_id),currentblock,fespacetype,(yyvsp[-1].cexp),fespacecomplex,fespacedim);}
#line 2566 "lg.tab.cpp"
    break;

  case 91: /* ID_space: '[' list_of_id1 ']' '=' no_set_expr  */
#line 520 "lg.ypp"
                                              { (yyval.cexp) =  NewFEvariable((yyvsp[-3].clist_id),currentblock,fespacetype,(yyvsp[0].cexp),fespacecomplex,fespacedim);}
#line 2572 "lg.tab.cpp"
    break;

  case 92: /* ID_array_space: id '(' no_set_expr ')'  */
#line 524 "lg.ypp"
                                     { (yyval.cexp) =  NewFEarray((yyvsp[-3].str),currentblock,fespacetype,(yyvsp[-1].cexp),fespacecomplex,fespacedim); }
#line 2578 "lg.tab.cpp"
    break;

  case 93: /* ID_array_space: '[' list_of_id1 ']' '(' no_set_expr ')'  */
#line 525 "lg.ypp"
                                              { (yyval.cexp) =  NewFEarray((yyvsp[-4].clist_id),currentblock,fespacetype,(yyvsp[-1].cexp),fespacecomplex,fespacedim);}
#line 2584 "lg.tab.cpp"
    break;

  case 94: /* fespace123: FESPACE  */
#line 530 "lg.ypp"
              { fespacedim=2;}
#line 2590 "lg.tab.cpp"
    break;

  case 95: /* fespace123: FESPACE1  */
#line 531 "lg.ypp"
               { fespacedim=1;}
#line 2596 "lg.tab.cpp"
    break;

  case 96: /* fespace123: FESPACE3  */
#line 532 "lg.ypp"
               { fespacedim=3;}
#line 2602 "lg.tab.cpp"
    break;

  case 97: /* fespace123: FESPACES  */
#line 533 "lg.ypp"
               { fespacedim=4;}
#line 2608 "lg.tab.cpp"
    break;

  case 98: /* fespace123: FESPACEL  */
#line 534 "lg.ypp"
               { fespacedim=5;}
#line 2614 "lg.tab.cpp"
    break;

  case 99: /* fespace123: VGFESPACE  */
#line 535 "lg.ypp"
                { fespacedim=6;}
#line 2620 "lg.tab.cpp"
    break;

  case 100: /* fespace123: GFESPACE  */
#line 536 "lg.ypp"
               { fespacedim=7;}
#line 2626 "lg.tab.cpp"
    break;

  case 101: /* fespace123: FESPACEDS  */
#line 537 "lg.ypp"
                { fespacedim = 40;}
#line 2632 "lg.tab.cpp"
    break;

  case 102: /* fespace123: FESPACED3  */
#line 538 "lg.ypp"
                { fespacedim = 30;}
#line 2638 "lg.tab.cpp"
    break;

  case 103: /* fespace123: FESPACEDL  */
#line 539 "lg.ypp"
                { fespacedim = 50;}
#line 2644 "lg.tab.cpp"
    break;

  case 104: /* fespace: fespace123  */
#line 542 "lg.ypp"
                     {fespacecomplex=false;  fespacetype = Find((yyvsp[0].str));}
#line 2650 "lg.tab.cpp"
    break;

  case 105: /* fespace: fespace123 '<' TYPE '>'  */
#line 543 "lg.ypp"
                                  {
             if ((yyvsp[-1].type) != typevarreal && (yyvsp[-1].type) != typevarcomplex) lgerror (" type of finite element <real> or <complex>");
             fespacecomplex=((yyvsp[-1].type)==typevarcomplex);
             fespacetype = Find((yyvsp[-3].str));}
#line 2659 "lg.tab.cpp"
    break;

  case 106: /* spaceIDa: ID_array_space  */
#line 548 "lg.ypp"
                                {  (yyval.cexp) = (yyvsp[0].cexp);}
#line 2665 "lg.tab.cpp"
    break;

  case 107: /* spaceIDa: spaceIDa ',' ID_array_space  */
#line 549 "lg.ypp"
                                             { (yyval.cexp)=C_F0((yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 2671 "lg.tab.cpp"
    break;

  case 108: /* spaceIDb: ID_space  */
#line 551 "lg.ypp"
                          {  (yyval.cexp) = (yyvsp[0].cexp);}
#line 2677 "lg.tab.cpp"
    break;

  case 109: /* spaceIDb: spaceIDb ',' ID_space  */
#line 552 "lg.ypp"
                                       { (yyval.cexp)=C_F0((yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 2683 "lg.tab.cpp"
    break;

  case 110: /* spaceIDs: fespace spaceIDb  */
#line 554 "lg.ypp"
                                                { (yyval.cexp)=0;  (yyval.cexp) = (yyvsp[0].cexp);}
#line 2689 "lg.tab.cpp"
    break;

  case 111: /* spaceIDs: fespace '[' TYPE ']' spaceIDa  */
#line 555 "lg.ypp"
                                                { (yyval.cexp)=0;  (yyval.cexp) = (yyvsp[0].cexp);}
#line 2695 "lg.tab.cpp"
    break;

  case 112: /* fespace_def: id '(' parameters_list ')'  */
#line 558 "lg.ypp"
                               {(yyval.cexp)=currentblock->NewVar<LocalVariableFES,KN<size_t>>((yyvsp[-3].str),typeFESpace((yyvsp[-1].args)),(yyvsp[-1].args),dimFESpaceImage((yyvsp[-1].args)));
     (yyvsp[-1].args).destroy(); }
#line 2702 "lg.tab.cpp"
    break;

  case 113: /* fespace_def: id '=' parameters_list  */
#line 561 "lg.ypp"
                            {(yyval.cexp)=currentblock->NewVar<LocalVariableFES,KN<size_t>>((yyvsp[-2].str),typeFESpace((yyvsp[0].args)),(yyvsp[0].args),dimFESpaceImage((yyvsp[0].args)));
     (yyvsp[0].args).destroy(); }
#line 2709 "lg.tab.cpp"
    break;

  case 115: /* fespace_def_list: fespace_def_list ',' fespace_def  */
#line 566 "lg.ypp"
                                                    {(yyval.cexp)=C_F0((yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 2715 "lg.tab.cpp"
    break;

  case 116: /* $@1: %empty  */
#line 569 "lg.ypp"
                           {dcltype=(yyvsp[0].type);}
#line 2721 "lg.tab.cpp"
    break;

  case 117: /* declaration: type_of_dcl $@1 list_of_dcls ';'  */
#line 569 "lg.ypp"
                                                          {(yyval.cexp)=(yyvsp[-1].cexp);}
#line 2727 "lg.tab.cpp"
    break;

  case 118: /* declaration: FESPACEID fespace_def_list ';'  */
#line 570 "lg.ypp"
                                                  {(yyval.cexp)=(yyvsp[-1].cexp);}
#line 2733 "lg.tab.cpp"
    break;

  case 119: /* declaration: spaceIDs ';'  */
#line 571 "lg.ypp"
                           { (yyval.cexp)=(yyvsp[-1].cexp);}
#line 2739 "lg.tab.cpp"
    break;

  case 120: /* declaration: FUNCTION id '=' Expr ';'  */
#line 572 "lg.ypp"
                                        {(yyval.cexp)=currentblock->NewID((yyvsp[-4].type),(yyvsp[-3].str),(yyvsp[-1].cexp));}
#line 2745 "lg.tab.cpp"
    break;

  case 121: /* $@2: %empty  */
#line 574 "lg.ypp"
                   {   /* use the stack to store the prev return type*/
                      assert(kkembtype+1<nbembtype);
                      rettype[++kkembtype] = (yyvsp[-4].type)->right();
                      routineinblock[kkembtype] = currentblock;
                      (yyvsp[-1].routine)=new Routine((yyvsp[-5].type),(yyvsp[-4].type)->right(),(yyvsp[-3].str),(yyvsp[-1].clist_id),currentblock);
		      // routineinblock[kkembtype]->Add($3,"(",$<routine>5); //pas recursif pour l'instanat test  FH 27 dec 2008
                     // cout << " \n after new routine \n " << endl;
                      }
#line 2758 "lg.tab.cpp"
    break;

  case 122: /* declaration: FUNCTION type_of_dcl id '(' list_of_id_args ')' $@2 '{' instructions '}'  */
#line 583 "lg.ypp"
                     { currentblock=(yyvsp[-5].routine)->Set((yyvsp[-1].cinst));
                       currentblock->Add((yyvsp[-7].str),"(",(yyvsp[-5].routine)); //pas recursif pour l'instant test  FH 27 dec 2008
                       kkembtype--;
                       (yyval.cexp)=0;

                        }
#line 2769 "lg.tab.cpp"
    break;

  case 123: /* $@3: %empty  */
#line 590 "lg.ypp"
                      {Block::open(currentblock); (yyvsp[-4].type)->SetArgs((yyvsp[-1].clist_id));}
#line 2775 "lg.tab.cpp"
    break;

  case 124: /* declaration: FUNCTION id '(' list_of_id_args ')' $@3 '=' no_comma_expr ';'  */
#line 592 "lg.ypp"
                      {  //$<cinst>$=currentblock->close(currentblock);
                         (yyval.cinst).setclose(Block::snewclose(currentblock));// Sep 2016 FH.
                         (yyval.cexp)=currentblock->NewID((yyvsp[-8].type),(yyvsp[-7].str),(yyvsp[-1].cexp),*(yyvsp[-5].clist_id));
                         delete (yyvsp[-5].clist_id); //  FH 23032005
                         }
#line 2785 "lg.tab.cpp"
    break;

  case 125: /* begin: '{'  */
#line 599 "lg.ypp"
            {  Block::open(currentblock);}
#line 2791 "lg.tab.cpp"
    break;

  case 126: /* end: '}'  */
#line 600 "lg.ypp"
            { (yyval.endb)=Block::snewclose(currentblock);
//  $$=currentblock->close(currentblock);
}
#line 2799 "lg.tab.cpp"
    break;

  case 127: /* for_loop: FOR  */
#line 604 "lg.ypp"
               {ffassert(inloopcount<sizeStackOfLoop);  // modif FH july 2005
                StackOfLoop[inloopcount++]=currentblock;}
#line 2806 "lg.tab.cpp"
    break;

  case 128: /* while_loop: WHILE  */
#line 606 "lg.ypp"
                   {ffassert(inloopcount<sizeStackOfLoop);
                StackOfLoop[inloopcount++]=currentblock;}
#line 2813 "lg.tab.cpp"
    break;

  case 129: /* $@4: %empty  */
#line 610 "lg.ypp"
                {dcltype=(yyvsp[0].type); Block::open(currentblock);  }
#line 2819 "lg.tab.cpp"
    break;

  case 130: /* declaration_for: type_of_dcl $@4 list_of_dcls  */
#line 611 "lg.ypp"
                            {(yyval.cexp)=(yyvsp[0].cexp);}
#line 2825 "lg.tab.cpp"
    break;

  case 131: /* try: TRY  */
#line 613 "lg.ypp"
         { Block::open(currentblock);}
#line 2831 "lg.tab.cpp"
    break;

  case 132: /* IDfor: id  */
#line 615 "lg.ypp"
               { (yyval.clist_id) = new ListOfId(); (yyval.clist_id)->push_back(UnId((yyvsp[0].str)));Block::open(currentblock); }
#line 2837 "lg.tab.cpp"
    break;

  case 133: /* IDfor: id ',' id  */
#line 616 "lg.ypp"
                       { (yyval.clist_id) = new ListOfId(); (yyval.clist_id)->push_back(UnId((yyvsp[-2].str)));(yyval.clist_id)->push_back(UnId((yyvsp[0].str)));Block::open(currentblock); }
#line 2843 "lg.tab.cpp"
    break;

  case 134: /* IDfor: id ',' id ',' id  */
#line 617 "lg.ypp"
                               { (yyval.clist_id) = new ListOfId(); (yyval.clist_id)->push_back(UnId((yyvsp[-4].str)));(yyval.clist_id)->push_back(UnId((yyvsp[-2].str)));(yyval.clist_id)->push_back(UnId((yyvsp[0].str)));Block::open(currentblock); }
#line 2849 "lg.tab.cpp"
    break;

  case 135: /* instruction: ';'  */
#line 619 "lg.ypp"
                   {(yyval.cexp)=0;}
#line 2855 "lg.tab.cpp"
    break;

  case 136: /* instruction: INCLUDE STRING  */
#line 620 "lg.ypp"
                            {zzzfff->input((yyvsp[0].str));(yyval.cexp)= 0; }
#line 2861 "lg.tab.cpp"
    break;

  case 137: /* instruction: LOAD STRING  */
#line 621 "lg.ypp"
                         {load((yyvsp[0].str));(yyval.cexp)= 0; }
#line 2867 "lg.tab.cpp"
    break;

  case 138: /* instruction: try '{' instructions '}' catchs  */
#line 622 "lg.ypp"
                                             {(yyval.cexp)=currentblock->close(currentblock,Try((yyvsp[-2].cinst),(yyvsp[0].cexp)));}
#line 2873 "lg.tab.cpp"
    break;

  case 139: /* instruction: Expr ';'  */
#line 623 "lg.ypp"
                     {(yyval.cexp)=(yyvsp[-1].cexp);}
#line 2879 "lg.tab.cpp"
    break;

  case 140: /* instruction: declaration  */
#line 624 "lg.ypp"
                         {(yyval.cexp)=(yyvsp[0].cexp);}
#line 2885 "lg.tab.cpp"
    break;

  case 141: /* $@5: %empty  */
#line 626 "lg.ypp"
                {(yyvsp[-1].cexp)=ForAll(currentblock,(yyvsp[-3].clist_id),(yyvsp[-1].cexp)); delete (yyvsp[-3].clist_id); }
#line 2891 "lg.tab.cpp"
    break;

  case 142: /* instruction: for_loop '[' IDfor ':' primary ']' $@5 instruction  */
#line 627 "lg.ypp"
                         {
                    inloopcount--;
                    (yyval.cexp)=Block::close(currentblock,C_F0(ForAll((yyvsp[-3].cexp),(yyvsp[0].cexp))));
                 }
#line 2900 "lg.tab.cpp"
    break;

  case 143: /* instruction: for_loop '(' Expr ';' Expr ';' Expr ')' instruction  */
#line 631 "lg.ypp"
                                                                 {inloopcount--; (yyval.cexp)=For((yyvsp[-6].cexp),(yyvsp[-4].cexp),(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 2906 "lg.tab.cpp"
    break;

  case 144: /* instruction: for_loop '(' declaration_for ';' Expr ';' Expr ')' instruction  */
#line 633 "lg.ypp"
                {inloopcount--;
                 (yyval.cexp)=Block::close(currentblock,C_F0(For((yyvsp[-6].cexp),(yyvsp[-4].cexp),(yyvsp[-2].cexp),(yyvsp[0].cexp))));
                }
#line 2914 "lg.tab.cpp"
    break;

  case 145: /* instruction: while_loop '(' Expr ')' instruction  */
#line 636 "lg.ypp"
                                                {inloopcount--;(yyval.cexp)=While((yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 2920 "lg.tab.cpp"
    break;

  case 146: /* instruction: IF '(' Expr ')' instruction  */
#line 637 "lg.ypp"
                                           {(yyval.cexp)=FIf((yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 2926 "lg.tab.cpp"
    break;

  case 147: /* instruction: IF '(' Expr ')' instruction ELSE instruction  */
#line 638 "lg.ypp"
                                                            {(yyval.cexp)=FIf((yyvsp[-4].cexp),(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 2932 "lg.tab.cpp"
    break;

  case 148: /* instruction: begin instructions end  */
#line 639 "lg.ypp"
                                    { /* [[begin:]] [[end:]] */
             (yyvsp[-1].cinst).setclose((yyvsp[0].endb));
             (yyval.cexp)=(yyvsp[-1].cinst);
                    //  $$=C_F0(new E_block($2,$3),atype<void>());
         }
#line 2942 "lg.tab.cpp"
    break;

  case 149: /* instruction: BORDER id border_expr  */
#line 644 "lg.ypp"
                                     { /* <<BORDER_ID>> */
                      (yyval.cexp)=0;currentblock->NewID(atype<const E_Border *>(),(yyvsp[-1].str),C_F0(TheOperators,"[border]",(yyvsp[0].args)));}
#line 2949 "lg.tab.cpp"
    break;

  case 150: /* instruction: BORDER id '[' array ']' ';'  */
#line 646 "lg.ypp"
                                           {
                      (yyval.cexp)=0;currentblock->NewID(atype<const E_Border *>(),(yyvsp[-4].str),C_F0(TheOperators,"[border]",(yyvsp[-2].args)));}
#line 2956 "lg.tab.cpp"
    break;

  case 151: /* instruction: BREAK ';'  */
#line 649 "lg.ypp"
                      {
                    if(inloopcount)
                      (yyval.cexp)= C_F0(new E_throw(E_exception::e_break),atype<void>());
                    else lgerror("break not in loop");}
#line 2965 "lg.tab.cpp"
    break;

  case 152: /* instruction: CONTINUE ';'  */
#line 653 "lg.ypp"
                         {
                    if(inloopcount)
                        (yyval.cexp)= C_F0(new E_throw(E_exception::e_continue),atype<void>()) ;
                    else lgerror("continue not in loop");}
#line 2974 "lg.tab.cpp"
    break;

  case 153: /* instruction: RETURN Expr ';'  */
#line 657 "lg.ypp"
                             {
                    if (kkembtype>=0)
                      (yyval.cexp)= C_F0(new E_throw(E_exception::e_return,(rettype[kkembtype]->CastTo((yyvsp[-1].cexp))).OnReturn()) ,atype<void>());
                     else lgerror(" return not in routine ");}
#line 2983 "lg.tab.cpp"
    break;

  case 154: /* catchs: CATCH '(' '.' '.' '.' ')' instruction  */
#line 664 "lg.ypp"
                                         {(yyval.cexp) =  (yyvsp[0].cexp); }
#line 2989 "lg.tab.cpp"
    break;

  case 155: /* bornes: '(' id '=' Expr ',' Expr ')'  */
#line 667 "lg.ypp"
                                     {
   Block::open(currentblock);
   (yyval.args) = currentblock->NewVar<LocalVariable>((yyvsp[-5].str),atype<double*>());
   (yyval.args)+= (yyvsp[-3].cexp);
   (yyval.args)+= (yyvsp[-1].cexp);
   (yyval.args)+= currentblock->NewVar<LocalVariable>("IndexBorder",atype<long*>());}
#line 3000 "lg.tab.cpp"
    break;

  case 156: /* bornes: '(' id '=' Expr ',' Expr ';' id ')'  */
#line 675 "lg.ypp"
                                            {
    Block::open(currentblock);
    (yyval.args) = currentblock->NewVar<LocalVariable>((yyvsp[-7].str),atype<double*>());
    (yyval.args)+= (yyvsp[-5].cexp);
    (yyval.args)+= (yyvsp[-3].cexp);
    (yyval.args)+= currentblock->NewVar<LocalVariable>((yyvsp[-1].str),atype<long*>());}
#line 3011 "lg.tab.cpp"
    break;

  case 157: /* border_expr: bornes instruction  */
#line 683 "lg.ypp"
                                  {
    //currentblock->close(currentblock;);
   (yyval.args) = ((yyvsp[-1].args) += currentblock->close(currentblock,(yyvsp[0].cexp)));
   }
#line 3020 "lg.tab.cpp"
    break;

  case 159: /* Expr: Expr ',' Expr  */
#line 691 "lg.ypp"
                  {(yyval.cexp)=C_F0(TheOperators,(yyvsp[-1].oper),(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 3026 "lg.tab.cpp"
    break;

  case 166: /* no_comma_expr: no_set_expr '=' no_comma_expr  */
#line 704 "lg.ypp"
                                       {(yyval.cexp)=C_F0(TheOperators,(yyvsp[-1].oper),(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 3032 "lg.tab.cpp"
    break;

  case 167: /* no_comma_expr: no_set_expr PLUSEQ no_comma_expr  */
#line 705 "lg.ypp"
                                       {(yyval.cexp)=C_F0(TheOperators,"+=",(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 3038 "lg.tab.cpp"
    break;

  case 168: /* no_comma_expr: no_set_expr MOINSEQ no_comma_expr  */
#line 706 "lg.ypp"
                                       {(yyval.cexp)=C_F0(TheOperators,"-=",(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 3044 "lg.tab.cpp"
    break;

  case 169: /* no_comma_expr: no_set_expr MULEQ no_comma_expr  */
#line 707 "lg.ypp"
                                       {(yyval.cexp)=C_F0(TheOperators,"*=",(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 3050 "lg.tab.cpp"
    break;

  case 170: /* no_comma_expr: no_set_expr DIVEQ no_comma_expr  */
#line 708 "lg.ypp"
                                       {(yyval.cexp)=C_F0(TheOperators,"/=",(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 3056 "lg.tab.cpp"
    break;

  case 171: /* no_comma_expr: no_set_expr DOTMULEQ no_comma_expr  */
#line 709 "lg.ypp"
                                       {(yyval.cexp)=C_F0(TheOperators,".*=",(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 3062 "lg.tab.cpp"
    break;

  case 172: /* no_comma_expr: no_set_expr DOTDIVEQ no_comma_expr  */
#line 710 "lg.ypp"
                                       {(yyval.cexp)=C_F0(TheOperators,"./=",(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 3068 "lg.tab.cpp"
    break;

  case 174: /* no_set_expr: no_ternary_expr '?' no_ternary_expr ':' no_ternary_expr  */
#line 716 "lg.ypp"
                                                            {(yyval.cexp)=C_F0(TheOperators,"?:",(yyvsp[-4].cexp),(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 3074 "lg.tab.cpp"
    break;

  case 175: /* no_set_expr: no_ternary_expr ':' no_ternary_expr  */
#line 717 "lg.ypp"
                                                            {(yyval.cexp)=C_F0(TheOperators,"::",(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 3080 "lg.tab.cpp"
    break;

  case 176: /* no_set_expr: no_ternary_expr ':' no_ternary_expr ':' no_ternary_expr  */
#line 718 "lg.ypp"
                                                            {(yyval.cexp)=C_F0(TheOperators,"::",(yyvsp[-4].cexp),(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 3086 "lg.tab.cpp"
    break;

  case 178: /* no_ternary_expr: no_ternary_expr '*' no_ternary_expr  */
#line 723 "lg.ypp"
                                             {(yyval.cexp)=C_F0(TheOperators,(yyvsp[-1].oper),(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 3092 "lg.tab.cpp"
    break;

  case 179: /* no_ternary_expr: no_ternary_expr DOTSTAR no_ternary_expr  */
#line 724 "lg.ypp"
                                             {(yyval.cexp)=C_F0(TheOperators,(yyvsp[-1].oper),(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 3098 "lg.tab.cpp"
    break;

  case 180: /* no_ternary_expr: no_ternary_expr DOTSLASH no_ternary_expr  */
#line 725 "lg.ypp"
                                             {(yyval.cexp)=C_F0(TheOperators,(yyvsp[-1].oper),(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 3104 "lg.tab.cpp"
    break;

  case 181: /* no_ternary_expr: no_ternary_expr '/' no_ternary_expr  */
#line 726 "lg.ypp"
                                             {(yyval.cexp)=C_F0(TheOperators,(yyvsp[-1].oper),(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 3110 "lg.tab.cpp"
    break;

  case 182: /* no_ternary_expr: no_ternary_expr '%' no_ternary_expr  */
#line 727 "lg.ypp"
                                             {(yyval.cexp)=C_F0(TheOperators,(yyvsp[-1].oper),(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 3116 "lg.tab.cpp"
    break;

  case 183: /* no_ternary_expr: no_ternary_expr '+' no_ternary_expr  */
#line 728 "lg.ypp"
                                             {(yyval.cexp)=C_F0(TheOperators,(yyvsp[-1].oper),(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 3122 "lg.tab.cpp"
    break;

  case 184: /* no_ternary_expr: no_ternary_expr '-' no_ternary_expr  */
#line 729 "lg.ypp"
                                             {(yyval.cexp)=C_F0(TheOperators,(yyvsp[-1].oper),(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 3128 "lg.tab.cpp"
    break;

  case 185: /* no_ternary_expr: no_ternary_expr LTLT no_ternary_expr  */
#line 730 "lg.ypp"
                                             {(yyval.cexp)=C_F0(TheOperators,(yyvsp[-1].oper),(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 3134 "lg.tab.cpp"
    break;

  case 186: /* no_ternary_expr: no_ternary_expr GTGT no_ternary_expr  */
#line 731 "lg.ypp"
                                             {(yyval.cexp)=C_F0(TheOperators,(yyvsp[-1].oper),(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 3140 "lg.tab.cpp"
    break;

  case 187: /* no_ternary_expr: no_ternary_expr '&' no_ternary_expr  */
#line 732 "lg.ypp"
                                             {(yyval.cexp)=C_F0(TheOperators,(yyvsp[-1].oper),(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 3146 "lg.tab.cpp"
    break;

  case 188: /* no_ternary_expr: no_ternary_expr AND no_ternary_expr  */
#line 733 "lg.ypp"
                                             {(yyval.cexp)=C_F0(TheOperators,(yyvsp[-1].oper),(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 3152 "lg.tab.cpp"
    break;

  case 189: /* no_ternary_expr: no_ternary_expr '|' no_ternary_expr  */
#line 734 "lg.ypp"
                                             {(yyval.cexp)=C_F0(TheOperators,(yyvsp[-1].oper),(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 3158 "lg.tab.cpp"
    break;

  case 190: /* no_ternary_expr: no_ternary_expr OR no_ternary_expr  */
#line 735 "lg.ypp"
                                             {(yyval.cexp)=C_F0(TheOperators,(yyvsp[-1].oper),(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 3164 "lg.tab.cpp"
    break;

  case 191: /* no_ternary_expr: no_ternary_expr '<' no_ternary_expr  */
#line 736 "lg.ypp"
                                             {(yyval.cexp)=C_F0(TheOperators,(yyvsp[-1].oper),(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 3170 "lg.tab.cpp"
    break;

  case 192: /* no_ternary_expr: no_ternary_expr LE no_ternary_expr  */
#line 737 "lg.ypp"
                                             {(yyval.cexp)=C_F0(TheOperators,(yyvsp[-1].oper),(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 3176 "lg.tab.cpp"
    break;

  case 193: /* no_ternary_expr: no_ternary_expr '>' no_ternary_expr  */
#line 738 "lg.ypp"
                                             {(yyval.cexp)=C_F0(TheOperators,(yyvsp[-1].oper),(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 3182 "lg.tab.cpp"
    break;

  case 194: /* no_ternary_expr: no_ternary_expr GE no_ternary_expr  */
#line 739 "lg.ypp"
                                             {(yyval.cexp)=C_F0(TheOperators,(yyvsp[-1].oper),(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 3188 "lg.tab.cpp"
    break;

  case 195: /* no_ternary_expr: no_ternary_expr EQ no_ternary_expr  */
#line 740 "lg.ypp"
                                             {(yyval.cexp)=C_F0(TheOperators,(yyvsp[-1].oper),(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 3194 "lg.tab.cpp"
    break;

  case 196: /* no_ternary_expr: no_ternary_expr NE no_ternary_expr  */
#line 741 "lg.ypp"
                                             {(yyval.cexp)=C_F0(TheOperators,(yyvsp[-1].oper),(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 3200 "lg.tab.cpp"
    break;

  case 197: /* sub_script_expr: no_ternary_expr  */
#line 745 "lg.ypp"
                                                                    {(yyval.cexp)=(yyvsp[0].cexp);}
#line 3206 "lg.tab.cpp"
    break;

  case 198: /* sub_script_expr: ':'  */
#line 746 "lg.ypp"
                                                                {(yyval.cexp)=C_F0(TheOperators,":");}
#line 3212 "lg.tab.cpp"
    break;

  case 199: /* sub_script_expr: no_ternary_expr ':' no_ternary_expr  */
#line 747 "lg.ypp"
                                                                {(yyval.cexp)=C_F0(TheOperators,":",(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 3218 "lg.tab.cpp"
    break;

  case 200: /* sub_script_expr: no_ternary_expr ':' no_ternary_expr ':' no_ternary_expr  */
#line 748 "lg.ypp"
                                                                {(yyval.cexp)=C_F0(TheOperators,":",(yyvsp[-4].cexp),(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 3224 "lg.tab.cpp"
    break;

  case 201: /* parameterstype: sub_script_expr ',' parameters  */
#line 753 "lg.ypp"
                                 {
      (yyval.args) = (yyvsp[-2].cexp);
      (yyval.args) += (yyvsp[0].args); }
#line 3232 "lg.tab.cpp"
    break;

  case 202: /* parameters: %empty  */
#line 757 "lg.ypp"
                                                            {(yyval.args) = 0;}
#line 3238 "lg.tab.cpp"
    break;

  case 203: /* parameters: FESPACE  */
#line 758 "lg.ypp"
                                                            {(yyval.args) = Find((yyvsp[0].str));}
#line 3244 "lg.tab.cpp"
    break;

  case 204: /* parameters: FESPACE1  */
#line 759 "lg.ypp"
                                                            {(yyval.args) = Find((yyvsp[0].str));}
#line 3250 "lg.tab.cpp"
    break;

  case 205: /* parameters: FESPACE3  */
#line 760 "lg.ypp"
                                                            {(yyval.args) = Find((yyvsp[0].str));}
#line 3256 "lg.tab.cpp"
    break;

  case 206: /* parameters: FESPACES  */
#line 761 "lg.ypp"
                                                            {(yyval.args) = Find((yyvsp[0].str));}
#line 3262 "lg.tab.cpp"
    break;

  case 207: /* parameters: FESPACEL  */
#line 762 "lg.ypp"
                                                            {(yyval.args) = Find((yyvsp[0].str));}
#line 3268 "lg.tab.cpp"
    break;

  case 208: /* parameters: FESPACEDL  */
#line 763 "lg.ypp"
                                                            {(yyval.args) = Find((yyvsp[0].str));}
#line 3274 "lg.tab.cpp"
    break;

  case 209: /* parameters: FESPACEDS  */
#line 764 "lg.ypp"
                                                            {(yyval.args) = Find((yyvsp[0].str));}
#line 3280 "lg.tab.cpp"
    break;

  case 210: /* parameters: FESPACED3  */
#line 765 "lg.ypp"
                                                            {(yyval.args) = Find((yyvsp[0].str));}
#line 3286 "lg.tab.cpp"
    break;

  case 211: /* parameters: VGFESPACE  */
#line 766 "lg.ypp"
                                                            {(yyval.args) = Find((yyvsp[0].str));}
#line 3292 "lg.tab.cpp"
    break;

  case 212: /* parameters: id '=' no_set_expr  */
#line 767 "lg.ypp"
                                                            {(yyval.args) = make_pair<const char *,const C_F0>((const char *) (yyvsp[-2].str),(C_F0) (yyvsp[0].cexp));}
#line 3298 "lg.tab.cpp"
    break;

  case 213: /* parameters: sub_script_expr  */
#line 768 "lg.ypp"
                                                            {(yyval.args) = (yyvsp[0].cexp);}
#line 3304 "lg.tab.cpp"
    break;

  case 214: /* parameters: parameters ',' FESPACE  */
#line 769 "lg.ypp"
                                                            {(yyval.args) = ((yyvsp[-2].args) += Find((yyvsp[0].str)));}
#line 3310 "lg.tab.cpp"
    break;

  case 215: /* parameters: parameters ',' FESPACE1  */
#line 770 "lg.ypp"
                                                            {(yyval.args) = ((yyvsp[-2].args) += Find((yyvsp[0].str)));}
#line 3316 "lg.tab.cpp"
    break;

  case 216: /* parameters: parameters ',' FESPACE3  */
#line 771 "lg.ypp"
                                                            {(yyval.args) = ((yyvsp[-2].args) += Find((yyvsp[0].str)));}
#line 3322 "lg.tab.cpp"
    break;

  case 217: /* parameters: parameters ',' FESPACES  */
#line 772 "lg.ypp"
                                                            {(yyval.args) = ((yyvsp[-2].args) += Find((yyvsp[0].str)));}
#line 3328 "lg.tab.cpp"
    break;

  case 218: /* parameters: parameters ',' FESPACEL  */
#line 773 "lg.ypp"
                                                            {(yyval.args) = ((yyvsp[-2].args) += Find((yyvsp[0].str)));}
#line 3334 "lg.tab.cpp"
    break;

  case 219: /* parameters: parameters ',' FESPACEDL  */
#line 774 "lg.ypp"
                                                            {(yyval.args) = ((yyvsp[-2].args) += Find((yyvsp[0].str)));}
#line 3340 "lg.tab.cpp"
    break;

  case 220: /* parameters: parameters ',' FESPACEDS  */
#line 775 "lg.ypp"
                                                            {(yyval.args) = ((yyvsp[-2].args) += Find((yyvsp[0].str)));}
#line 3346 "lg.tab.cpp"
    break;

  case 221: /* parameters: parameters ',' FESPACED3  */
#line 776 "lg.ypp"
                                                            {(yyval.args) = ((yyvsp[-2].args) += Find((yyvsp[0].str)));}
#line 3352 "lg.tab.cpp"
    break;

  case 222: /* parameters: parameters ',' VGFESPACE  */
#line 777 "lg.ypp"
                                                            {(yyval.args) = ((yyvsp[-2].args) += Find((yyvsp[0].str)));}
#line 3358 "lg.tab.cpp"
    break;

  case 223: /* parameters: parameters ',' sub_script_expr  */
#line 778 "lg.ypp"
                                                            {(yyval.args) = ((yyvsp[-2].args) += (yyvsp[0].cexp));}
#line 3364 "lg.tab.cpp"
    break;

  case 224: /* parameters: parameters ',' id '=' no_set_expr  */
#line 781 "lg.ypp"
                                                            {(yyval.args) = ((yyvsp[-4].args)+= make_pair<const char *,const C_F0>((const char *)(yyvsp[-2].str),(C_F0) (yyvsp[0].cexp)));}
#line 3370 "lg.tab.cpp"
    break;

  case 225: /* array: no_comma_expr  */
#line 784 "lg.ypp"
                                 {(yyval.args)=(yyvsp[0].cexp);}
#line 3376 "lg.tab.cpp"
    break;

  case 226: /* array: array ',' no_comma_expr  */
#line 785 "lg.ypp"
                                 {(yyval.args) = ((yyvsp[-2].args) += (yyvsp[0].cexp));}
#line 3382 "lg.tab.cpp"
    break;

  case 227: /* FEarray: FESPACE  */
#line 788 "lg.ypp"
                                   { (yyval.args)=Find((yyvsp[0].str));}
#line 3388 "lg.tab.cpp"
    break;

  case 228: /* FEarray: FESPACE1  */
#line 789 "lg.ypp"
                                   { (yyval.args)=Find((yyvsp[0].str));}
#line 3394 "lg.tab.cpp"
    break;

  case 229: /* FEarray: FESPACE3  */
#line 790 "lg.ypp"
                                   { (yyval.args)=Find((yyvsp[0].str));}
#line 3400 "lg.tab.cpp"
    break;

  case 230: /* FEarray: FESPACES  */
#line 791 "lg.ypp"
                                   { (yyval.args)=Find((yyvsp[0].str));}
#line 3406 "lg.tab.cpp"
    break;

  case 231: /* FEarray: FESPACEL  */
#line 792 "lg.ypp"
                                   { (yyval.args)=Find((yyvsp[0].str));}
#line 3412 "lg.tab.cpp"
    break;

  case 232: /* FEarray: FESPACEDL  */
#line 793 "lg.ypp"
                                   { (yyval.args)=Find((yyvsp[0].str));}
#line 3418 "lg.tab.cpp"
    break;

  case 233: /* FEarray: FESPACEDS  */
#line 794 "lg.ypp"
                                   { (yyval.args)=Find((yyvsp[0].str));}
#line 3424 "lg.tab.cpp"
    break;

  case 234: /* FEarray: FESPACED3  */
#line 795 "lg.ypp"
                                   { (yyval.args)=Find((yyvsp[0].str));}
#line 3430 "lg.tab.cpp"
    break;

  case 235: /* FEarray: FEarray ',' FESPACE  */
#line 796 "lg.ypp"
                                   { (yyval.args) = ((yyvsp[-2].args) += Find((yyvsp[0].str)));}
#line 3436 "lg.tab.cpp"
    break;

  case 236: /* FEarray: FEarray ',' FESPACE1  */
#line 797 "lg.ypp"
                                   { (yyval.args) = ((yyvsp[-2].args) += Find((yyvsp[0].str)));}
#line 3442 "lg.tab.cpp"
    break;

  case 237: /* FEarray: FEarray ',' FESPACE3  */
#line 798 "lg.ypp"
                                   { (yyval.args) = ((yyvsp[-2].args) += Find((yyvsp[0].str)));}
#line 3448 "lg.tab.cpp"
    break;

  case 238: /* FEarray: FEarray ',' FESPACES  */
#line 799 "lg.ypp"
                                   { (yyval.args) = ((yyvsp[-2].args) += Find((yyvsp[0].str)));}
#line 3454 "lg.tab.cpp"
    break;

  case 239: /* FEarray: FEarray ',' FESPACEL  */
#line 800 "lg.ypp"
                                   { (yyval.args) = ((yyvsp[-2].args) += Find((yyvsp[0].str)));}
#line 3460 "lg.tab.cpp"
    break;

  case 240: /* FEarray: FEarray ',' FESPACEDL  */
#line 801 "lg.ypp"
                                   { (yyval.args) = ((yyvsp[-2].args) += Find((yyvsp[0].str)));}
#line 3466 "lg.tab.cpp"
    break;

  case 241: /* FEarray: FEarray ',' FESPACEDS  */
#line 802 "lg.ypp"
                                   { (yyval.args) = ((yyvsp[-2].args) += Find((yyvsp[0].str)));}
#line 3472 "lg.tab.cpp"
    break;

  case 242: /* FEarray: FEarray ',' FESPACED3  */
#line 803 "lg.ypp"
                                   { (yyval.args) = ((yyvsp[-2].args) += Find((yyvsp[0].str)));}
#line 3478 "lg.tab.cpp"
    break;

  case 243: /* FEarray: FEarray '*' FESPACE  */
#line 804 "lg.ypp"
                                   { (yyval.args) = ((yyvsp[-2].args) += Find((yyvsp[0].str)));}
#line 3484 "lg.tab.cpp"
    break;

  case 244: /* FEarray: FEarray '*' FESPACE1  */
#line 805 "lg.ypp"
                                   { (yyval.args) = ((yyvsp[-2].args) += Find((yyvsp[0].str)));}
#line 3490 "lg.tab.cpp"
    break;

  case 245: /* FEarray: FEarray '*' FESPACE3  */
#line 806 "lg.ypp"
                                   { (yyval.args) = ((yyvsp[-2].args) += Find((yyvsp[0].str)));}
#line 3496 "lg.tab.cpp"
    break;

  case 246: /* FEarray: FEarray '*' FESPACES  */
#line 807 "lg.ypp"
                                   { (yyval.args) = ((yyvsp[-2].args) += Find((yyvsp[0].str)));}
#line 3502 "lg.tab.cpp"
    break;

  case 247: /* FEarray: FEarray '*' FESPACEL  */
#line 808 "lg.ypp"
                                   { (yyval.args) = ((yyvsp[-2].args) += Find((yyvsp[0].str)));}
#line 3508 "lg.tab.cpp"
    break;

  case 248: /* FEarray: FEarray '*' FESPACEDS  */
#line 809 "lg.ypp"
                                   { (yyval.args) = ((yyvsp[-2].args) += Find((yyvsp[0].str)));}
#line 3514 "lg.tab.cpp"
    break;

  case 249: /* FEarray: FEarray '*' FESPACED3  */
#line 810 "lg.ypp"
                                   { (yyval.args) = ((yyvsp[-2].args) += Find((yyvsp[0].str)));}
#line 3520 "lg.tab.cpp"
    break;

  case 250: /* FEarray: FEarray '*' FESPACEDL  */
#line 811 "lg.ypp"
                                   { (yyval.args) = ((yyvsp[-2].args) += Find((yyvsp[0].str)));}
#line 3526 "lg.tab.cpp"
    break;

  case 252: /* unary_expr: unop pow_expr  */
#line 816 "lg.ypp"
                              {(yyval.cexp)=C_F0(TheOperators,(yyvsp[-1].oper),(yyvsp[0].cexp));}
#line 3532 "lg.tab.cpp"
    break;

  case 254: /* pow_expr: primaryp '^' unary_expr  */
#line 821 "lg.ypp"
                                    {(yyval.cexp)=C_F0(TheOperators,(yyvsp[-1].oper),(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 3538 "lg.tab.cpp"
    break;

  case 255: /* pow_expr: primaryp '_' unary_expr  */
#line 822 "lg.ypp"
                                    {(yyval.cexp)=C_F0(TheOperators,(yyvsp[-1].oper),(yyvsp[-2].cexp),(yyvsp[0].cexp));}
#line 3544 "lg.tab.cpp"
    break;

  case 257: /* primaryp: primary '\''  */
#line 827 "lg.ypp"
                                   {(yyval.cexp)=C_F0(TheOperators,(yyvsp[0].oper),(yyvsp[-1].cexp));}
#line 3550 "lg.tab.cpp"
    break;

  case 258: /* primary: ID  */
#line 835 "lg.ypp"
                        {(yyval.cexp)=Find((yyvsp[0].str));}
#line 3556 "lg.tab.cpp"
    break;

  case 259: /* primary: LNUM  */
#line 839 "lg.ypp"
                        {(yyval.cexp)= CConstant((yyvsp[0].lnum));}
#line 3562 "lg.tab.cpp"
    break;

  case 260: /* primary: DNUM  */
#line 840 "lg.ypp"
                        {(yyval.cexp)= CConstant((yyvsp[0].dnum));}
#line 3568 "lg.tab.cpp"
    break;

  case 261: /* primary: CNUM  */
#line 841 "lg.ypp"
                        {(yyval.cexp)= CConstant(complex<double>(0,(yyvsp[0].dnum)));}
#line 3574 "lg.tab.cpp"
    break;

  case 262: /* primary: STRING  */
#line 842 "lg.ypp"
                  {(yyval.cexp)= CConstant<const char *>((yyvsp[0].str));}
#line 3580 "lg.tab.cpp"
    break;

  case 263: /* primary: primary '(' parameters ')'  */
#line 847 "lg.ypp"
                                                            {(yyval.cexp)=C_F0((yyvsp[-3].cexp),(yyvsp[-2].oper),(yyvsp[-1].args));}
#line 3586 "lg.tab.cpp"
    break;

  case 264: /* primary: primary '[' sub_script_expr ']'  */
#line 849 "lg.ypp"
                                              {(yyval.cexp)=C_F0((yyvsp[-3].cexp),(yyvsp[-2].oper),(yyvsp[-1].cexp));}
#line 3592 "lg.tab.cpp"
    break;

  case 265: /* primary: primary '[' sub_script_expr ',' sub_script_expr ']'  */
#line 850 "lg.ypp"
                                                                {(yyval.cexp)=C_F0((yyvsp[-5].cexp),(yyvsp[-4].oper),(yyvsp[-3].cexp),(yyvsp[-1].cexp));}
#line 3598 "lg.tab.cpp"
    break;

  case 266: /* primary: primary '[' ']'  */
#line 851 "lg.ypp"
                                   {(yyval.cexp)=C_F0((yyvsp[-2].cexp),"[]");}
#line 3604 "lg.tab.cpp"
    break;

  case 267: /* primary: primary '.' id  */
#line 852 "lg.ypp"
                                 { (yyval.cexp)=C_F0((yyvsp[-2].cexp),(yyvsp[0].str)) ;}
#line 3610 "lg.tab.cpp"
    break;

  case 268: /* primary: FESPACE '.' id  */
#line 853 "lg.ypp"
                                 { (yyval.cexp)=C_F0(Find((yyvsp[-2].str)),(yyvsp[0].str)) ;}
#line 3616 "lg.tab.cpp"
    break;

  case 269: /* primary: FESPACE '(' parameters ')'  */
#line 854 "lg.ypp"
                                          { (yyval.cexp)=C_F0(Find((yyvsp[-3].str)),(yyvsp[-2].oper),(yyvsp[-1].args)) ;}
#line 3622 "lg.tab.cpp"
    break;

  case 270: /* primary: FESPACE1 '.' id  */
#line 855 "lg.ypp"
                                  { (yyval.cexp)=C_F0(Find((yyvsp[-2].str)),(yyvsp[0].str)) ;}
#line 3628 "lg.tab.cpp"
    break;

  case 271: /* primary: FESPACE1 '(' parameters ')'  */
#line 856 "lg.ypp"
                                           { (yyval.cexp)=C_F0(Find((yyvsp[-3].str)),(yyvsp[-2].oper),(yyvsp[-1].args)) ;}
#line 3634 "lg.tab.cpp"
    break;

  case 272: /* primary: FESPACE3 '.' id  */
#line 857 "lg.ypp"
                                  { (yyval.cexp)=C_F0(Find((yyvsp[-2].str)),(yyvsp[0].str)) ;}
#line 3640 "lg.tab.cpp"
    break;

  case 273: /* primary: FESPACE3 '(' parameters ')'  */
#line 858 "lg.ypp"
                                           { (yyval.cexp)=C_F0(Find((yyvsp[-3].str)),(yyvsp[-2].oper),(yyvsp[-1].args)) ;}
#line 3646 "lg.tab.cpp"
    break;

  case 274: /* primary: FESPACES '.' id  */
#line 859 "lg.ypp"
                                  { (yyval.cexp)=C_F0(Find((yyvsp[-2].str)),(yyvsp[0].str)) ;}
#line 3652 "lg.tab.cpp"
    break;

  case 275: /* primary: FESPACES '(' parameters ')'  */
#line 860 "lg.ypp"
                                           { (yyval.cexp)=C_F0(Find((yyvsp[-3].str)),(yyvsp[-2].oper),(yyvsp[-1].args)) ;}
#line 3658 "lg.tab.cpp"
    break;

  case 276: /* primary: FESPACEL '.' id  */
#line 861 "lg.ypp"
                                  { (yyval.cexp)=C_F0(Find((yyvsp[-2].str)),(yyvsp[0].str)) ;}
#line 3664 "lg.tab.cpp"
    break;

  case 277: /* primary: FESPACEL '(' parameters ')'  */
#line 862 "lg.ypp"
                                           { (yyval.cexp)=C_F0(Find((yyvsp[-3].str)),(yyvsp[-2].oper),(yyvsp[-1].args)) ;}
#line 3670 "lg.tab.cpp"
    break;

  case 278: /* primary: FESPACEDS '.' id  */
#line 863 "lg.ypp"
                                   { (yyval.cexp)=C_F0(Find((yyvsp[-2].str)),(yyvsp[0].str)) ;}
#line 3676 "lg.tab.cpp"
    break;

  case 279: /* primary: FESPACEDS '(' parameters ')'  */
#line 864 "lg.ypp"
                                            { (yyval.cexp)=C_F0(Find((yyvsp[-3].str)),(yyvsp[-2].oper),(yyvsp[-1].args)) ;}
#line 3682 "lg.tab.cpp"
    break;

  case 280: /* primary: FESPACED3 '.' id  */
#line 865 "lg.ypp"
                                   { (yyval.cexp)=C_F0(Find((yyvsp[-2].str)),(yyvsp[0].str)) ;}
#line 3688 "lg.tab.cpp"
    break;

  case 281: /* primary: FESPACED3 '(' parameters ')'  */
#line 866 "lg.ypp"
                                            { (yyval.cexp)=C_F0(Find((yyvsp[-3].str)),(yyvsp[-2].oper),(yyvsp[-1].args)) ;}
#line 3694 "lg.tab.cpp"
    break;

  case 282: /* primary: FESPACEDL '.' id  */
#line 867 "lg.ypp"
                                   { (yyval.cexp)=C_F0(Find((yyvsp[-2].str)),(yyvsp[0].str)) ;}
#line 3700 "lg.tab.cpp"
    break;

  case 283: /* primary: FESPACEDL '(' parameters ')'  */
#line 868 "lg.ypp"
                                            { (yyval.cexp)=C_F0(Find((yyvsp[-3].str)),(yyvsp[-2].oper),(yyvsp[-1].args)) ;}
#line 3706 "lg.tab.cpp"
    break;

  case 284: /* primary: primary PLUSPLUS  */
#line 869 "lg.ypp"
                                 {(yyval.cexp)=C_F0(TheRightOperators,(yyvsp[0].oper),(yyvsp[-1].cexp));}
#line 3712 "lg.tab.cpp"
    break;

  case 285: /* primary: primary MOINSMOINS  */
#line 870 "lg.ypp"
                                 {(yyval.cexp)=C_F0(TheRightOperators,(yyvsp[0].oper),(yyvsp[-1].cexp));}
#line 3718 "lg.tab.cpp"
    break;

  case 286: /* primary: TYPE '(' sub_script_expr ')'  */
#line 871 "lg.ypp"
                                         {
             if ((yyvsp[-3].type)->right()->CastingFrom((yyvsp[-1].cexp).left()) )
                (yyval.cexp)=(yyvsp[-3].type)->right()->CastTo((yyvsp[-1].cexp))  ;
             else { (yyval.cexp)=(yyvsp[-3].type)->right()->Find("<--",basicAC_F0_wa((yyvsp[-1].cexp)));
             if (!(yyval.cexp).left()) { cerr << " no wait to change " << (yyvsp[-1].cexp).left()->right()->name() << " in " <<
                                        (yyvsp[-3].type)->right()->name() << endl;
                                CompileError(" Error in type(exp) "); }
             }
            }
#line 3732 "lg.tab.cpp"
    break;

  case 287: /* primary: TYPE '(' parameterstype ')'  */
#line 880 "lg.ypp"
                                        {
           { (yyval.cexp)=(yyvsp[-3].type)->right()->Find("<--",basicAC_F0_wa((yyvsp[-1].args)));
           if (!(yyval.cexp).left()) { cerr << " no wait to change (args) in " <<
                                      (yyvsp[-3].type)->right()->name() << endl;
                              CompileError(" Error in type(exp) "); }
           }
          }
#line 3744 "lg.tab.cpp"
    break;

  case 288: /* primary: '(' Expr ')'  */
#line 888 "lg.ypp"
                        {(yyval.cexp)=(yyvsp[-1].cexp);}
#line 3750 "lg.tab.cpp"
    break;

  case 289: /* primary: '[' array ']'  */
#line 889 "lg.ypp"
                          { (yyval.cexp)=C_F0(TheOperators,"[]",(yyvsp[-1].args));}
#line 3756 "lg.tab.cpp"
    break;

  case 290: /* primary: '<' FEarray '>'  */
#line 890 "lg.ypp"
                           { (yyval.cexp)=C_F0(TheOperators,"<>",(yyvsp[-1].args));}
#line 3762 "lg.tab.cpp"
    break;

  case 291: /* primary: FEarray  */
#line 891 "lg.ypp"
                   { (yyval.cexp)=C_F0(TheOperators,"<>",(yyvsp[0].args));}
#line 3768 "lg.tab.cpp"
    break;


#line 3772 "lg.tab.cpp"

      default: break;
    }
  /* User semantic actions sometimes alter yychar, and that requires
     that yytoken be updated with the new translation.  We take the
     approach of translating immediately before every use of yytoken.
     One alternative is translating here after every semantic action,
     but that translation would be missed if the semantic action invokes
     YYABORT, YYACCEPT, or YYERROR immediately after altering yychar or
     if it invokes YYBACKUP.  In the case of YYABORT or YYACCEPT, an
     incorrect destructor might then be invoked immediately.  In the
     case of YYERROR or YYBACKUP, subsequent parser actions might lead
     to an incorrect destructor call or verbose syntax error message
     before the lookahead is translated.  */
  YY_SYMBOL_PRINT ("-> $$ =", YY_CAST (yysymbol_kind_t, yyr1[yyn]), &yyval, &yyloc);

  YYPOPSTACK (yylen);
  yylen = 0;

  *++yyvsp = yyval;

  /* Now 'shift' the result of the reduction.  Determine what state
     that goes to, based on the state we popped back to and the rule
     number reduced by.  */
  {
    const int yylhs = yyr1[yyn] - YYNTOKENS;
    const int yyi = yypgoto[yylhs] + *yyssp;
    yystate = (0 <= yyi && yyi <= YYLAST && yycheck[yyi] == *yyssp
               ? yytable[yyi]
               : yydefgoto[yylhs]);
  }

  goto yynewstate;


/*--------------------------------------.
| yyerrlab -- here on detecting error.  |
`--------------------------------------*/
yyerrlab:
  /* Make sure we have latest lookahead translation.  See comments at
     user semantic actions for why this is necessary.  */
  yytoken = yychar == YYEMPTY ? YYSYMBOL_YYEMPTY : YYTRANSLATE (yychar);
  /* If not already recovering from an error, report this error.  */
  if (!yyerrstatus)
    {
      ++yynerrs;
      yyerror (YY_("syntax error"));
    }

  if (yyerrstatus == 3)
    {
      /* If just tried and failed to reuse lookahead token after an
         error, discard it.  */

      if (yychar <= YYEOF)
        {
          /* Return failure if at end of input.  */
          if (yychar == YYEOF)
            YYABORT;
        }
      else
        {
          yydestruct ("Error: discarding",
                      yytoken, &yylval);
          yychar = YYEMPTY;
        }
    }

  /* Else will try to reuse lookahead token after shifting the error
     token.  */
  goto yyerrlab1;


/*---------------------------------------------------.
| yyerrorlab -- error raised explicitly by YYERROR.  |
`---------------------------------------------------*/
yyerrorlab:
  /* Pacify compilers when the user code never invokes YYERROR and the
     label yyerrorlab therefore never appears in user code.  */
  if (0)
    YYERROR;
  ++yynerrs;

  /* Do not reclaim the symbols of the rule whose action triggered
     this YYERROR.  */
  YYPOPSTACK (yylen);
  yylen = 0;
  YY_STACK_PRINT (yyss, yyssp);
  yystate = *yyssp;
  goto yyerrlab1;


/*-------------------------------------------------------------.
| yyerrlab1 -- common code for both syntax error and YYERROR.  |
`-------------------------------------------------------------*/
yyerrlab1:
  yyerrstatus = 3;      /* Each real token shifted decrements this.  */

  /* Pop stack until we find a state that shifts the error token.  */
  for (;;)
    {
      yyn = yypact[yystate];
      if (!yypact_value_is_default (yyn))
        {
          yyn += YYSYMBOL_YYerror;
          if (0 <= yyn && yyn <= YYLAST && yycheck[yyn] == YYSYMBOL_YYerror)
            {
              yyn = yytable[yyn];
              if (0 < yyn)
                break;
            }
        }

      /* Pop the current state because it cannot handle the error token.  */
      if (yyssp == yyss)
        YYABORT;


      yydestruct ("Error: popping",
                  YY_ACCESSING_SYMBOL (yystate), yyvsp);
      YYPOPSTACK (1);
      yystate = *yyssp;
      YY_STACK_PRINT (yyss, yyssp);
    }

  YY_IGNORE_MAYBE_UNINITIALIZED_BEGIN
  *++yyvsp = yylval;
  YY_IGNORE_MAYBE_UNINITIALIZED_END


  /* Shift the error token.  */
  YY_SYMBOL_PRINT ("Shifting", YY_ACCESSING_SYMBOL (yyn), yyvsp, yylsp);

  yystate = yyn;
  goto yynewstate;


/*-------------------------------------.
| yyacceptlab -- YYACCEPT comes here.  |
`-------------------------------------*/
yyacceptlab:
  yyresult = 0;
  goto yyreturnlab;


/*-----------------------------------.
| yyabortlab -- YYABORT comes here.  |
`-----------------------------------*/
yyabortlab:
  yyresult = 1;
  goto yyreturnlab;


/*-----------------------------------------------------------.
| yyexhaustedlab -- YYNOMEM (memory exhaustion) comes here.  |
`-----------------------------------------------------------*/
yyexhaustedlab:
  yyerror (YY_("memory exhausted"));
  yyresult = 2;
  goto yyreturnlab;


/*----------------------------------------------------------.
| yyreturnlab -- parsing is finished, clean up and return.  |
`----------------------------------------------------------*/
yyreturnlab:
  if (yychar != YYEMPTY)
    {
      /* Make sure we have latest lookahead translation.  See comments at
         user semantic actions for why this is necessary.  */
      yytoken = YYTRANSLATE (yychar);
      yydestruct ("Cleanup: discarding lookahead",
                  yytoken, &yylval);
    }
  /* Do not reclaim the symbols of the rule whose action triggered
     this YYABORT or YYACCEPT.  */
  YYPOPSTACK (yylen);
  YY_STACK_PRINT (yyss, yyssp);
  while (yyssp != yyss)
    {
      yydestruct ("Cleanup: popping",
                  YY_ACCESSING_SYMBOL (+*yyssp), yyvsp);
      YYPOPSTACK (1);
    }
#ifndef yyoverflow
  if (yyss != yyssa)
    YYSTACK_FREE (yyss);
#endif

  return yyresult;
}

#line 895 "lg.ypp"



#include <fstream>
using namespace std;
void ForDebug();
void ForDebug()
{
  int i=0;
  i++;
}
//extern void ShowAlloc(const char *s, size_t lg);
//extern void ShowNbAlloc(const char *s);
void init_lgfem() ;
void init_lgmesh() ;
void init_lgmesh3() ;
void init_algo();
void msh3_Load_Init( ); //

bool withrgraphique = false;

/// <<Compile>> Called by mainff(). Activates the bison parser by calling yyparse()
int Compile()
{

  // see [[YYSTYPE]] [[yylval]] [[lglval]]
  extern   YYSTYPE *plglval;  // modif FH

  /// plglval is allocated at [[file:../fflib/global.cpp::plglval]]
  plglval = &lglval;

  int retvalue=0;

  // <<initialize_currentblock>>

  currentblock=0;
  Block::open(currentblock);
  try {
    UnShowAlloc =0;

    retvalue=yyparse(); // grammar analysis starting from [[start_symbol]]

    if(retvalue==0){
      if(currentblock)
        {retvalue=1; if(!mpirank) cerr <<  "Error:a block is not close" << endl; }
      else {
        if( verbosity  ) {
	      UnShowAlloc =1;
	      cerr << " CodeAlloc : nb ptr  "<< CodeAlloc::nb << ",  size :"  <<  CodeAlloc::lg
              << " mpirank: " <<mpirank <<  endl    ;
              extern   long npichon2d, npichon3d;
              extern   long npichon2d1, npichon3d1;
              if( npichon2d || npichon3d ) cout << " WARNING NUMBER bad SearchMethod cas in 2d: "
                 <<npichon2d << " int 3d "<< npichon3d << "(essai d2: " <<npichon2d1  <<" 3d: " << npichon3d1 <<" )"<< endl;
	      if(!mpirank) cerr <<  "Ok: Normal End" << endl;
	    }
      }
    }
  }

  catch (Error & e)
    {
      retvalue=e.errcode();
      if(mpirank ==0)
	cerr << "error " << e.what()
	     << "\n code = "<<  retvalue << " mpirank: " <<mpirank  << endl;
    }
  catch(std::ios_base::failure & e)
    {
      cerr << "std  catch io failure \n what : " << e.what() << endl;;
      cerr << " at exec line  " << TheCurrentLine << " mpirank: " <<mpirank  << endl;
    }
  catch(std::exception & e)
    {
      cerr << "std  catch exception \n what : " << e.what() << endl;;
      cerr << " at exec line  " << TheCurrentLine << " mpirank: " <<mpirank  << endl;

    }
  catch(...)
    {
      cerr << "Strange catch exception ???\n";
      cerr << " at exec line  " << TheCurrentLine << " mpirank: " <<mpirank << endl;
    }
  return retvalue;
}
static void SetcppIo()
{

#ifdef _WIN32XXXX
  freopen("conin$", "r", stdin);
  freopen("conout$", "w", stdout);
  using namespace __gnu_cxx;
  //  stdio_filebuf<char> * ccout = new stdio_filebuf<char>(stdout, std::ios_base::out);
  static  stdio_filebuf<char> ccout(stdout, std::ios_base::out);
  static  stdio_filebuf<char> ccin(stdin, std::ios_base::in);
   //stdio_filebuf<char> *ccin= new stdio_filebuf<char>(stdin, std::ios_base::in);

   cout.rdbuf(&ccout);
   cin.rdbuf(&ccin);
   cerr.rdbuf(&ccout);
   cout << " -- SetcppIo --" << endl;
#endif
   ios::sync_with_stdio();
}

// pour l'environement.
extern const char *  prognamearg;
extern  bool echo_edp;

/// <<mainff>> Called by [[file:mymain.cpp::mymain]] and calls [[Compile]] to run the FF language parser

int mainff (int  argc, char **argv)
{
#ifndef _WIN32
  	signal(SIGXCPU, signalCPUHandler);
#endif	
  if(argc)
    prognamearg=argv[0];

 //   int vvold=verbosity;
  if(mpirank !=0) verbosity=0;

  // ALH - 14/10/8 - This breaks FFCS output redirection
#ifndef ENABLE_FFCS
  SetcppIo();
#endif

  GetEnvironment(); // [[file:~/ff/src/fflib/environment.cpp::GetEnvironment]]
//    vvold=verbosity;
  if(mpirank !=0) verbosity=0;
  //  size_t lg000;
 // ShowAlloc("begin main ",lg000);
  int retvalue=0;
   ff_atend(fingraphique);
   if (initparallele)initparallele(argc,argv);

  CPUcompileInit= CPUtime();
  withrgraphique = false;
   atexit(ForDebug);
//  AllFunctions::maptype  xlocal;
//  local=&xlocal;
  lexdebug = false;
  lgdebug = false;

  char *  cc= new char [1024];
  //  istream * ccin=0;
  if ( ! (getprog(cc,argc,argv) >0)  ) // [[file:~/ff/src/Graphics/getprog-unix.hpp::getprog]]
    {
      cout << "-- FreeFem++ v" << StrVersionNumber() << " (error parameter!)\n"  ;
      if(ThePlotStream) {ffapi::ff_pclose(ThePlotStream); ThePlotStream=0;}
      return 1;
    }

  if(verbosity && (mpirank==0)) {
      cout << "-- FreeFem++ v" << StrVersionNumber() << endl;
      cout << "   file : " << cc ;
      if(verbosity>1) cout << " " << " verbosity= " << verbosity ;
      if( typeofscript ) cout << " " << " Markdown = " << typeofscript;
      cout  << endl;
  }

    KN<String> karg(argc);
    for(int i=0;i< argc;++i)
	karg[i]=argv[i];
    pkarg= &karg;

    /// <<zzzfff>>
    zzzfff = Newlex(cout,echo_edp,pkarg);


/*
  ccin= new ifstream(cc);
  if (argc >1 && (ccin!=0) )
     ccin= new ifstream(argv[1]),throwassert(ccin);
  if (ccin!=0)
    zzzfff = new  mylex(*ccin,cout) ;
  else
    zzzfff = new  mylex(cin,cout) ;
*/
//  les motsclefs
   zzzfff->Add("include",INCLUDE);
   zzzfff->Add("load",LOAD);
   zzzfff->Add("while",WHILE);
   zzzfff->Add("for",FOR);
 //  zzzfff->Add("forall",FORALL);
   zzzfff->Add("if",IF);
   zzzfff->Add("else",ELSE);
   zzzfff->Add("end",ENDOFFILE);
   zzzfff->Add("break",BREAK);
   zzzfff->Add("continue",CONTINUE);
   zzzfff->Add("return",RETURN);
   zzzfff->Add("border",BORDER);
   zzzfff->Add("fespace",FESPACEID);
   zzzfff->Add("try",TRY);
   zzzfff->Add("catch",CATCH);
   zzzfff->Add("throw",THROW);
//   Init_map_type();
   if(verbosity>2 || ( (mpirank==0) && verbosity ) ) cout << " Load: ";
   callInitsFunct() ; //  init for dynamique libs ...
  // init_lgfem() ;
   init_lgmesh() ;
   init_lgmesh3() ;
   init_algo();

#ifdef HAVE_LIBARPACK
   init_eigenvalue();
#endif

   if(init_lgparallele)  init_lgparallele();
   msh3_Load_Init(); // Add msh3 lib !!! 
     //  callInitsFunct() ; //  init for dynamique libs ...

   if(verbosity>2 || ((mpirank==0)&& verbosity)  )  cout << endl;
  zzzfff->input(cc,typeofscript); // [[file:../fflib/lex.cpp::mylex_input_filename]]
  EnvironmentLoad(); // just before compile [[file:~/ff/src/fflib/environment.cpp::EnvironmentLoad]]

  retvalue= Compile(); // [[Compile]]
   // cout << " xxxxx " <<  retvalue << " " << ThePlotStream << endl;

  //if(end_parallele) end_parallele();
  ff_finalize();
  //  currentblock->close(currentblock).eval(thestack);
 // fingraphique();
  // FFCS: divert stream to FFCS
  if(ThePlotStream){
    ffapi::ff_pclose(ThePlotStream);
    ThePlotStream=0;
  }
  Destroylex( zzzfff);
  delete [] cc;
   // ClearMem();
  return retvalue;
}

/* FFCS: emacs configuration for this file */

/*!
 * Local Variables:
 * mode:antlr
 * ispell-local-dictionary:"british"
 * coding:utf-8
 * End:
 */
