/* A Bison parser, made by GNU Bison 3.8.2.  */

/* Bison interface for Yacc-like parsers in C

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

/* DO NOT RELY ON FEATURES THAT ARE NOT DOCUMENTED in the manual,
   especially those whose name start with YY_ or yy_.  They are
   private implementation details that can be changed or removed.  */

#ifndef YY_LG_LG_TAB_HPP_INCLUDED
# define YY_LG_LG_TAB_HPP_INCLUDED
/* Debug traces.  */
#ifndef YYDEBUG
# define YYDEBUG 1
#endif
#if YYDEBUG
extern int lgdebug;
#endif

/* Token kinds.  */
#ifndef YYTOKENTYPE
# define YYTOKENTYPE
  enum yytokentype
  {
    YYEMPTY = -2,
    YYEOF = 0,                     /* "end of file"  */
    YYerror = 256,                 /* error  */
    YYUNDEF = 257,                 /* "invalid token"  */
    UNARY = 258,                   /* UNARY  */
    LNUM = 259,                    /* LNUM  */
    DNUM = 260,                    /* DNUM  */
    CNUM = 261,                    /* CNUM  */
    ID = 262,                      /* ID  */
    FESPACEID = 263,               /* FESPACEID  */
    IDPARAM = 264,                 /* IDPARAM  */
    STRING = 265,                  /* STRING  */
    ENDOFFILE = 266,               /* ENDOFFILE  */
    INCLUDE = 267,                 /* INCLUDE  */
    LOAD = 268,                    /* LOAD  */
    BIDON = 269,                   /* BIDON  */
    FOR = 270,                     /* FOR  */
    WHILE = 271,                   /* WHILE  */
    IF = 272,                      /* IF  */
    ELSE = 273,                    /* ELSE  */
    BREAK = 274,                   /* BREAK  */
    CONTINUE = 275,                /* CONTINUE  */
    RETURN = 276,                  /* RETURN  */
    TRY = 277,                     /* TRY  */
    CATCH = 278,                   /* CATCH  */
    THROW = 279,                   /* THROW  */
    TYPE = 280,                    /* TYPE  */
    FUNCTION = 281,                /* FUNCTION  */
    FESPACE = 282,                 /* FESPACE  */
    FESPACE1 = 283,                /* FESPACE1  */
    FESPACE3 = 284,                /* FESPACE3  */
    FESPACED3 = 285,               /* FESPACED3  */
    FESPACES = 286,                /* FESPACES  */
    FESPACEDS = 287,               /* FESPACEDS  */
    FESPACEL = 288,                /* FESPACEL  */
    FESPACEDL = 289,               /* FESPACEDL  */
    VGFESPACE = 290,               /* VGFESPACE  */
    GFESPACE = 291,                /* GFESPACE  */
    DOTSTAR = 292,                 /* DOTSTAR  */
    DOTSLASH = 293,                /* DOTSLASH  */
    AND = 294,                     /* AND  */
    OR = 295,                      /* OR  */
    EQ = 296,                      /* EQ  */
    NE = 297,                      /* NE  */
    LE = 298,                      /* LE  */
    GE = 299,                      /* GE  */
    PLUSPLUS = 300,                /* PLUSPLUS  */
    MOINSMOINS = 301,              /* MOINSMOINS  */
    SET = 302,                     /* SET  */
    LTLT = 303,                    /* LTLT  */
    PLUSEQ = 304,                  /* PLUSEQ  */
    MOINSEQ = 305,                 /* MOINSEQ  */
    MULEQ = 306,                   /* MULEQ  */
    DIVEQ = 307,                   /* DIVEQ  */
    DOTMULEQ = 308,                /* DOTMULEQ  */
    DOTDIVEQ = 309,                /* DOTDIVEQ  */
    GTGT = 310,                    /* GTGT  */
    ARROW = 311,                   /* ARROW  */
    BORDER = 312,                  /* BORDER  */
    SOLVE = 313                    /* SOLVE  */
  };
  typedef enum yytokentype yytoken_kind_t;
#endif

/* Value type.  */
#if ! defined YYSTYPE && ! defined YYSTYPE_IS_DECLARED
union YYSTYPE
{
#line 170 "lg.ypp"

 double dnum;

 /* <<YYSTYPE_lnum>> */
 long   lnum;// to read long long number !!!! FH dec 2022

 /* <<YYSTYPE_str>> */
 char * str;
 char oper[8];

 /* <<YYSTYPE_cexp>> [[file:../fflib/AFunction.hpp::CC_F0]] */
 CC_F0 cexp;

 Routine   *routine;

 /* <<YYSTYPE_args>> [[file:~/ff/src/fflib/AFunction.hpp::AC_F0]] */
 AC_F0 args;

 /* <<YYSTYPE_type>> refers to [[file:~/ff/src/fflib/AnyType.hpp::aType]] */
 aType type;

 /* <<YYSTYPE_cinst>> refers to [[file:~/ff/src/fflib/AFunction.hpp::CListOfInst]] */
 CListOfInst cinst;

 Block * block;

 /* <<YYSTYPE_clist_id>> [[file:~/ff/src/fflib/AFunction.hpp::ListOfId]] */
 ListOfId *clist_id;

/* ListCatch * clist_Catchs;*/

 vectorOfInst * endb;

#line 156 "lg.tab.hpp"

};
typedef union YYSTYPE YYSTYPE;
# define YYSTYPE_IS_TRIVIAL 1
# define YYSTYPE_IS_DECLARED 1
#endif


extern YYSTYPE lglval;


int lgparse (void);


#endif /* !YY_LG_LG_TAB_HPP_INCLUDED  */
