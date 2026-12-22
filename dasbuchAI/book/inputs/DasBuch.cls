%% DasBuch.cls
%% $Author: predrag $ $Date: 2024-05-27 19:19:54 -0400 (Mon, 27 May 2024) $

%% book.cls edited, with formating
%%		instructions specific to DasBuch

%% Predrag made exercisesBS {Exercises}         27may2024
%% Predrag  number appendices as chapters       12mar2017
%% Appendix \thechapter{A\@arabic\c@chapter}} instead of {\@Alph\c@chapter}}
%% Predrag
%%      modification of OUP STUBCOLN.CLS
%%      perhaps edit book/notes/OUPress/00ReadMe.txt
%% Predrag                                      12jun2008
%%      added \exfigure \eexfigure \exfigcaption
%%            \itemexs \exercise \widefigure
%% Predrag      made placement oneside (not twoside)
%% Predrag                                       2jun2003
%%   changed to \newcommand\chaptername{\textsf{Chapter}} etc
%% Predrag                                      18jul2000
%% Predrag	created                             17jul2000

% search for   '%% Predrag'  to find edits
% ****************************************************
\RequirePackage{latexsym}
%%%%%%% References at the end of each chapter:
%%
%% changed in	\newenvironment{thebibliography}[1]
%%		{\chapter*{\bibname   to {\section*{\bibname
%% inserted 	\thechapter. number prefix into
%%		\list{\@biblabel{\thechapter.\@arabic\c@enumiv}}%
%% edited also \@mkboth{\MakeUppercase\bibname}{\MakeUppercase\bibname}
%% added	\def\@bibitem#1{\item\if@filesw \immediate\write\@auxout
%%
%% changed	\newcommand\bibname{Bibliography} to \bibname{References}
%%
%% edited fonts to sans serif in
%% \newcommand\contentsname{\textsf{\textbf{Contents}}}
%% \newcommand\bibname{\textsf{\textbf{References}}}
%% \newcommand\indexname{\textsf{\textbf{Index}}}
%% \newcommand\figurename{\textsf{Figure}}
%% \newcommand\tablename{\textsf{Table}}
%% \newcommand\chaptername{\textsf{\textbf{Chapter}}}
%% \newcommand\appendixname{\textsf{\textbf{Appendix}}}

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% This is file `DasBuch.cls',
%% generated with the docstrip utility.
%%
%% The original source files were:
%%
%% classes.dtx  (with options: `book')
%%
%% This is a generated file.
%%
%% Copyright 1993 1994 1995 1996 1997
%% The LaTeX3 Project and any individual authors listed elsewhere
%% in this file.
%%
%% For further copyright information, and conditions for modification
%% and distribution, see the file legal.txt, and any other copyright
%% notices in this file.
%%
%% This file is part of the LaTeX2e system.
%% ----------------------------------------
%%   This system is distributed in the hope that it will be useful,
%%   but WITHOUT ANY WARRANTY; without even the implied warranty of
%%   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
%%
%%   For error reports concerning UNCHANGED versions of this file no
%%   more than one year old, see bugs.txt.
%%
%%   Please do not request updates from us directly.  Primary
%%   distribution is through the CTAN archives.
%%
%%
%% IMPORTANT COPYRIGHT NOTICE:
%%
%% You are NOT ALLOWED to distribute this file alone.
%%
%% You are allowed to distribute this file under the condition that it
%% is distributed together with all the files listed in manifest.txt.
%%
%% If you receive only some of these files from someone, complain!
%%
%%
%% Permission is granted to copy this file to another file with a
%% clearly different name and to customize the declarations in that
%% copy to serve the needs of your installation, provided that you
%% comply with the conditions in the file legal.txt.
%%
%% However, NO PERMISSION is granted to generate or to distribute a
%% modified version of this file under its original name.
%%
%% You are NOT ALLOWED to change this file.
%%
%%
%% MODIFICATION ADVICE:
%%
%% If you want to customize this file, it is best to make a copy of
%% the source file(s) from which it was produced.  Use a different
%% name for your copy(ies) and modify the copy(ies); this will ensure
%% that your modifications do not get overwritten when you install a
%% new release of the standard system.  You should also ensure that
%% your modified source file does not generate any modified file with
%% the same name as a standard file.
%%
%% You can then easily distribute your modifications by distributing
%% the modified and renamed copy of the source file, taking care to
%% observe the conditions in legal.txt; this will ensure that other
%% users can safely use your modifications.
%%
%% You will also need to produce your own, suitably named, .ins file to
%% control the generation of files from your source file; this file
%% should contain your own preambles for the files it generates, not
%% those in the standard .ins files.
%%
%% The names of the source files used are shown above.
%%
%%
%%
%% \CharacterTable
%%  {Upper-case    \A\B\C\D\E\F\G\H\I\J\K\L\M\N\O\P\Q\R\S\T\U\V\W\X\Y\Z
%%   Lower-case    \a\b\c\d\e\f\g\h\i\j\k\l\m\n\o\p\q\r\s\t\u\v\w\x\y\z
%%   Digits        \0\1\2\3\4\5\6\7\8\9
%%   Exclamation   \!     Double quote  \"     Hash (number) \#
%%   Dollar        \$     Percent       \%     Ampersand     \&
%%   Acute accent  \'     Left paren    \(     Right paren   \)
%%   Asterisk      \*     Plus          \+     Comma         \,
%%   Minus         \-     Point         \.     Solidus       \/
%%   Colon         \:     Semicolon     \;     Less than     \<
%%   Equals        \=     Greater than  \>     Question mark \?
%%   Commercial at \@     Left bracket  \[     Backslash     \\
%%   Right bracket \]     Circumflex    \^     Underscore    \_
%%   Grave accent  \`     Left brace    \{     Vertical bar  \|
%%   Right brace   \}     Tilde         \~}
\NeedsTeXFormat{LaTeX2e}
\ProvidesClass{inputs/DasBuch} % book}
              [2008/06/24
 Standard and OUP LaTeX document class modified by P Cvitanovic]
%%              [1998/05/05 v1.3y
%% Standard LaTeX document class]
\newcommand\@ptsize{}
\newif\if@restonecol
\newif\if@titlepage
\@titlepagetrue
\newif\if@openright
\newif\if@mainmatter \@mainmattertrue
\if@compatibility\else
\DeclareOption{a4paper}
   {\setlength\paperheight {297mm}%
    \setlength\paperwidth  {210mm}}
\DeclareOption{a5paper}
   {\setlength\paperheight {210mm}%
    \setlength\paperwidth  {148mm}}
\DeclareOption{b5paper}
   {\setlength\paperheight {250mm}%
    \setlength\paperwidth  {176mm}}
\DeclareOption{letterpaper}
   {\setlength\paperheight {11in}%
    \setlength\paperwidth  {8.5in}}
\DeclareOption{legalpaper}
   {\setlength\paperheight {14in}%
    \setlength\paperwidth  {8.5in}}
\DeclareOption{executivepaper}
   {\setlength\paperheight {10.5in}%
    \setlength\paperwidth  {7.25in}}
\DeclareOption{landscape}
   {\setlength\@tempdima   {\paperheight}%
    \setlength\paperheight {\paperwidth}%
    \setlength\paperwidth  {\@tempdima}}
\fi
\if@compatibility
  \renewcommand\@ptsize{0}
\else
\DeclareOption{10pt}{\renewcommand\@ptsize{0}}
\fi
\DeclareOption{11pt}{\renewcommand\@ptsize{1}}
\DeclareOption{12pt}{\renewcommand\@ptsize{2}}
\if@compatibility\else
\DeclareOption{oneside}{\@twosidefalse \@mparswitchfalse}
\fi
\DeclareOption{twoside}{\@twosidetrue  \@mparswitchtrue}
\DeclareOption{draft}{\setlength\overfullrule{5pt}}
\if@compatibility\else
\DeclareOption{final}{\setlength\overfullrule{0pt}}
\fi
\DeclareOption{titlepage}{\@titlepagetrue}
\if@compatibility\else
\DeclareOption{notitlepage}{\@titlepagefalse}
\fi
\if@compatibility
\@openrighttrue
\else
\DeclareOption{openright}{\@openrighttrue}
\DeclareOption{openany}{\@openrightfalse}
\fi
\if@compatibility\else
\DeclareOption{onecolumn}{\@twocolumnfalse}
\fi
\DeclareOption{twocolumn}{\@twocolumntrue}
\DeclareOption{leqno}{\input{leqno.clo}}
\DeclareOption{fleqn}{\input{fleqn.clo}}
\DeclareOption{openbib}{%
  \AtEndOfPackage{%
   \renewcommand\@openbib@code{%
      \advance\leftmargin\bibindent
      \itemindent -\bibindent
      \listparindent \itemindent
      \parsep \z@
      }%
   \renewcommand\newblock{\par}}%
}
\ExecuteOptions{letterpaper,10pt,twoside,onecolumn,final,openright}
\ProcessOptions
\input{bk1\@ptsize.clo}
\setlength\lineskip{1\p@}
\setlength\normallineskip{1\p@}
\renewcommand\baselinestretch{}
\setlength\parskip{0\p@ \@plus \p@}
\@lowpenalty   51
\@medpenalty  151
\@highpenalty 301
\setcounter{topnumber}{2}
\renewcommand\topfraction{.7}
\setcounter{bottomnumber}{1}
\renewcommand\bottomfraction{.3}
\setcounter{totalnumber}{3}
\renewcommand\textfraction{.2}
\renewcommand\floatpagefraction{.5}
\setcounter{dbltopnumber}{2}
\renewcommand\dbltopfraction{.7}
\renewcommand\dblfloatpagefraction{.5}
\if@twoside
  \def\ps@headings{%
      \let\@oddfoot\@empty\let\@evenfoot\@empty
      \def\@evenhead{\thepage\hfil\slshape\leftmark}%
      \def\@oddhead{{\slshape\rightmark}\hfil\thepage}%
      \let\@mkboth\markboth
    \def\chaptermark##1{%
      \markboth {\MakeUppercase{%
        \ifnum \c@secnumdepth >\m@ne
          \if@mainmatter
            \@chapapp\ \thechapter. \ %
          \fi
        \fi
        ##1}}{}}%
    \def\sectionmark##1{%
      \markright {\MakeUppercase{%
        \ifnum \c@secnumdepth >\z@
          \thesection. \ %
        \fi
        ##1}}}}
\else
  \def\ps@headings{%
    \let\@oddfoot\@empty
    \def\@oddhead{{\slshape\rightmark}\hfil\thepage}%
    \let\@mkboth\markboth
    \def\chaptermark##1{%
      \markright {\MakeUppercase{%
        \ifnum \c@secnumdepth >\m@ne
          \if@mainmatter
            \@chapapp\ \thechapter. \ %
          \fi
        \fi
        ##1}}}}
\fi
\def\ps@myheadings{%
    \let\@oddfoot\@empty\let\@evenfoot\@empty
    \def\@evenhead{\thepage\hfil\slshape\leftmark}%
    \def\@oddhead{{\slshape\rightmark}\hfil\thepage}%
    \let\@mkboth\@gobbletwo
    \let\chaptermark\@gobble
    \let\sectionmark\@gobble
    }
  \if@titlepage
  \newcommand\maketitle{\begin{titlepage}%
  \let\footnotesize\small
  \let\footnoterule\relax
  \let \footnote \thanks
  \null\vfil
  \vskip 60\p@
  \begin{center}%
    {\LARGE \@title \par}%
    \vskip 3em%
    {\large
     \lineskip .75em%
      \begin{tabular}[t]{c}%
        \@author
      \end{tabular}\par}%
      \vskip 1.5em%
    {\large \@date \par}%       % Set date in \large size.
  \end{center}\par
  \@thanks
  \vfil\null
  \end{titlepage}%
  \setcounter{footnote}{0}%
  \global\let\thanks\relax
  \global\let\maketitle\relax
  \global\let\@thanks\@empty
  \global\let\@author\@empty
  \global\let\@date\@empty
  \global\let\@title\@empty
  \global\let\title\relax
  \global\let\author\relax
  \global\let\date\relax
  \global\let\and\relax
}
\else
\newcommand\maketitle{\par
  \begingroup
    \renewcommand\thefootnote{\@fnsymbol\c@footnote}%
    \def\@makefnmark{\rlap{\@textsuperscript{\normalfont\@thefnmark}}}%
    \long\def\@makefntext##1{\parindent 1em\noindent
            \hb@xt@1.8em{%
                \hss\@textsuperscript{\normalfont\@thefnmark}}##1}%
    \if@twocolumn
      \ifnum \col@number=\@ne
        \@maketitle
      \else
        \twocolumn[\@maketitle]%
      \fi
    \else
      \newpage
      \global\@topnum\z@   % Prevents figures from going at top of page.
      \@maketitle
    \fi
    \thispagestyle{plain}\@thanks
  \endgroup
  \setcounter{footnote}{0}%
  \global\let\thanks\relax
  \global\let\maketitle\relax
  \global\let\@maketitle\relax
  \global\let\@thanks\@empty
  \global\let\@author\@empty
  \global\let\@date\@empty
  \global\let\@title\@empty
  \global\let\title\relax
  \global\let\author\relax
  \global\let\date\relax
  \global\let\and\relax
}
\def\@maketitle{%
  \newpage
  \null
  \vskip 2em%
  \begin{center}%
  \let \footnote \thanks
    {\LARGE \@title \par}%
    \vskip 1.5em%
    {\large
      \lineskip .5em%
      \begin{tabular}[t]{c}%
        \@author
      \end{tabular}\par}%
    \vskip 1em%
    {\large \@date}%
  \end{center}%
  \par
  \vskip 1.5em}
\fi
\newcommand*\chaptermark[1]{}
\setcounter{secnumdepth}{2}
\newcounter {part}
\newcounter {chapter}
\newcounter {section}[chapter]
\newcounter {subsection}[section]
\newcounter {subsubsection}[subsection]
\newcounter {paragraph}[subsubsection]
\newcounter {subparagraph}[paragraph]
\renewcommand \thepart {\@Roman\c@part}
\renewcommand \thechapter {\@arabic\c@chapter}
\renewcommand \thesection {\thechapter.\@arabic\c@section}
\renewcommand\thesubsection   {\thesection.\@arabic\c@subsection}
\renewcommand\thesubsubsection{\thesubsection .\@arabic\c@subsubsection}
\renewcommand\theparagraph    {\thesubsubsection.\@arabic\c@paragraph}
\renewcommand\thesubparagraph {\theparagraph.\@arabic\c@subparagraph}
\newcommand\@chapapp{\chaptername}
\newcommand\frontmatter{%
    \cleardoublepage
  \@mainmatterfalse
  \pagenumbering{roman}}
\newcommand\mainmatter{%
    \cleardoublepage
  \@mainmattertrue
  \pagenumbering{arabic}}
\newcommand\backmatter{%
  \if@openright
    \cleardoublepage
  \else
    \clearpage
  \fi
  \@mainmatterfalse}
\newcommand\part{%
  \if@openright
    \cleardoublepage
  \else
    \clearpage
  \fi
  \thispagestyle{plain}%
  \if@twocolumn
    \onecolumn
    \@tempswatrue
  \else
    \@tempswafalse
  \fi
  \null\vfil
  \secdef\@part\@spart}

\def\@part[#1]#2{%
    \ifnum \c@secnumdepth >-2\relax
      \refstepcounter{part}%
      \addcontentsline{toc}{part}{\thepart\hspace{1em}#1}%
    \else
      \addcontentsline{toc}{part}{#1}%
    \fi
    \markboth{}{}%
    {\centering
     \interlinepenalty \@M
     \normalfont
     \ifnum \c@secnumdepth >-2\relax
       \huge\bfseries \partname~\thepart
       \par
       \vskip 20\p@
     \fi
     \Huge \bfseries #2\par}%
    \@endpart}
\def\@spart#1{%
    {\centering
     \interlinepenalty \@M
     \normalfont
     \Huge \bfseries #1\par}%
    \@endpart}
\def\@endpart{%\vfil\newpage % Predrag 2017-12-28
              \if@twoside
                \null
                \thispagestyle{empty}%
                \newpage
              \fi
              \if@tempswa
                \twocolumn
              \fi}
\newcommand\chapter{\if@openright\cleardoublepage\else\clearpage\fi
                    \thispagestyle{plain}%
                    \global\@topnum\z@
                    \@afterindentfalse
                    \secdef\@chapter\@schapter}
\def\@chapter[#1]#2{\ifnum \c@secnumdepth >\m@ne
                       \if@mainmatter
                         \refstepcounter{chapter}%
                         \typeout{\@chapapp\space\thechapter.}%
                         \addcontentsline{toc}{chapter}%
                                   {\protect\numberline{\thechapter}#1}%
                       \else
                         \addcontentsline{toc}{chapter}{#1}%
                       \fi
                    \else
                      \addcontentsline{toc}{chapter}{#1}%
                    \fi
                    \chaptermark{#1}%
                    \addtocontents{lof}{\protect\addvspace{10\p@}}%
                    \addtocontents{lot}{\protect\addvspace{10\p@}}%
                    \if@twocolumn
                      \@topnewpage[\@makechapterhead{#2}]%
                    \else
                      \@makechapterhead{#2}%
                      \@afterheading
                    \fi}
\def\@makechapterhead#1{%
  \vspace*{50\p@}%
  {\parindent \z@ \raggedright \normalfont
    \ifnum \c@secnumdepth >\m@ne
      \if@mainmatter
        \huge\bfseries \@chapapp\space \thechapter
        \par\nobreak
        \vskip 20\p@
      \fi
    \fi
    \interlinepenalty\@M
    \Huge \bfseries #1\par\nobreak
    \vskip 40\p@
  }}
\def\@schapter#1{\if@twocolumn
                   \@topnewpage[\@makeschapterhead{#1}]%
                 \else
                   \@makeschapterhead{#1}%
                   \@afterheading
                 \fi}
\def\@makeschapterhead#1{%
  \vspace*{50\p@}%
  {\parindent \z@ \raggedright
    \normalfont
    \interlinepenalty\@M
    \Huge \bfseries  #1\par\nobreak
    \vskip 40\p@
  }}
\newcommand\section{\@startsection {section}{1}{\z@}%
                                   {-3.5ex \@plus -1ex \@minus -.2ex}%
                                   {2.3ex \@plus.2ex}%
                                   {\normalfont\Large\bfseries}}
\newcommand\subsection{\@startsection{subsection}{2}{\z@}%
                                     {-3.25ex\@plus -1ex \@minus -.2ex}%
                                     {1.5ex \@plus .2ex}%
                                     {\normalfont\large\bfseries}}
\newcommand\subsubsection{\@startsection{subsubsection}{3}{\z@}%
                                     {-3.25ex\@plus -1ex \@minus -.2ex}%
                                     {1.5ex \@plus .2ex}%
                                     {\normalfont\normalsize\bfseries}}
\newcommand\paragraph{\@startsection{paragraph}{4}{\z@}%
                                    {3.25ex \@plus1ex \@minus.2ex}%
                                    {-1em}%
                                    {\normalfont\normalsize\bfseries}}
\newcommand\subparagraph{\@startsection{subparagraph}{5}{\parindent}%
                                       {3.25ex \@plus1ex \@minus .2ex}%
                                       {-1em}%
                                      {\normalfont\normalsize\bfseries}}
\if@twocolumn
  \setlength\leftmargini  {2em}
\else
  \setlength\leftmargini  {2.5em}
\fi
\leftmargin  \leftmargini
\setlength\leftmarginii  {2.2em}
\setlength\leftmarginiii {1.87em}
\setlength\leftmarginiv  {1.7em}
\if@twocolumn
  \setlength\leftmarginv  {.5em}
  \setlength\leftmarginvi {.5em}
\else
  \setlength\leftmarginv  {1em}
  \setlength\leftmarginvi {1em}
\fi
\setlength  \labelsep  {.5em}
\setlength  \labelwidth{\leftmargini}
\addtolength\labelwidth{-\labelsep}
\@beginparpenalty -\@lowpenalty
\@endparpenalty   -\@lowpenalty
\@itempenalty     -\@lowpenalty
\renewcommand\theenumi{\@arabic\c@enumi}
\renewcommand\theenumii{\@alph\c@enumii}
\renewcommand\theenumiii{\@roman\c@enumiii}
\renewcommand\theenumiv{\@Alph\c@enumiv}
\newcommand\labelenumi{\theenumi.}
\newcommand\labelenumii{(\theenumii)}
\newcommand\labelenumiii{\theenumiii.}
\newcommand\labelenumiv{\theenumiv.}
\renewcommand\p@enumii{\theenumi}
\renewcommand\p@enumiii{\theenumi(\theenumii)}
\renewcommand\p@enumiv{\p@enumiii\theenumiii}
\newcommand\labelitemi{\textbullet}
\newcommand\labelitemii{\normalfont\bfseries \textendash}
\newcommand\labelitemiii{\textasteriskcentered}
\newcommand\labelitemiv{\textperiodcentered}
\newenvironment{description}
               {\list{}{\labelwidth\z@ \itemindent-\leftmargin
                        \let\makelabel\descriptionlabel}}
               {\endlist}
\newcommand*\descriptionlabel[1]{\hspace\labelsep
                                \normalfont\bfseries #1}
\newenvironment{verse}
               {\let\\\@centercr
                \list{}{\itemsep      \z@
                        \itemindent   -1.5em%
                        \listparindent\itemindent
                        \rightmargin  \leftmargin
                        \advance\leftmargin 1.5em}%
                \item\relax}
               {\endlist}
\newenvironment{quotation}
               {\list{}{\listparindent 1.5em%
                        \itemindent    \listparindent
                        \rightmargin   \leftmargin
                        \parsep        \z@ \@plus\p@}%
                \item\relax}
               {\endlist}
%\newlength\offsetskip
%\setlength\offsetskip{0.10\textwidth}
\newenvironment{offset}
               {\list{}{\listparindent 3em%
			\advance\rightmargin -3em}%
                \item\relax}
               {\endlist}
\newenvironment{quote}
               {\list{}{\rightmargin\leftmargin}%
                \item\relax}
               {\endlist}
\if@compatibility
\newenvironment{titlepage}
    {%
      \cleardoublepage
      \if@twocolumn
        \@restonecoltrue\onecolumn
      \else
        \@restonecolfalse\newpage
      \fi
      \thispagestyle{empty}%
      \setcounter{page}\z@
    }%
    {\if@restonecol\twocolumn \else \newpage \fi
    }
\else
\newenvironment{titlepage}
    {%
      \cleardoublepage
      \if@twocolumn
        \@restonecoltrue\onecolumn
      \else
        \@restonecolfalse\newpage
      \fi
      \thispagestyle{empty}%
      \setcounter{page}\@ne
    }%
    {\if@restonecol\twocolumn \else \newpage \fi
     \if@twoside\else
        \setcounter{page}\@ne
     \fi
    }
\fi
\newcommand\appendix{\par
  \setcounter{chapter}{0}%
  \setcounter{section}{0}%
  \renewcommand\@chapapp{\appendixname}%
  \renewcommand\thechapter{A\@arabic\c@chapter}} %{\@Alph\c@chapter}}
\setlength\arraycolsep{5\p@}
\setlength\tabcolsep{6\p@}
\setlength\arrayrulewidth{.4\p@}
\setlength\doublerulesep{2\p@}
\setlength\tabbingsep{\labelsep}
\skip\@mpfootins = \skip\footins
\setlength\fboxsep{3\p@}
\setlength\fboxrule{.4\p@}
\@addtoreset {equation}{chapter}
\renewcommand\theequation
  {\ifnum \c@chapter>\z@ \thechapter.\fi \@arabic\c@equation}
\newcounter{figure}[chapter]
\renewcommand \thefigure
     {\ifnum \c@chapter>\z@ \thechapter.\fi \@arabic\c@figure}
\def\fps@figure{tbp}
\def\ftype@figure{1}
\def\ext@figure{lof}
\def\fnum@figure{\figurename~\thefigure}
\newenvironment{figure}
               {\@float{figure}}
               {\end@float}
\newenvironment{figure*}
               {\@dblfloat{figure}}
               {\end@dblfloat}
\newcounter{table}[chapter]
\renewcommand \thetable
     {\ifnum \c@chapter>\z@ \thechapter.\fi \@arabic\c@table}
\def\fps@table{tbp}
\def\ftype@table{2}
\def\ext@table{lot}
\def\fnum@table{\tablename~\thetable}
\newenvironment{table}
               {\@float{table}}
               {\end@float}
\newenvironment{table*}
               {\@dblfloat{table}}
               {\end@dblfloat}
\newlength\abovecaptionskip
\newlength\belowcaptionskip
\setlength\abovecaptionskip{10\p@}
\setlength\belowcaptionskip{0\p@}
\long\def\@makecaption#1#2{%
  \vskip\abovecaptionskip
  \sbox\@tempboxa{#1: #2}%
  \ifdim \wd\@tempboxa >\hsize
    #1: #2\par
  \else
    \global \@minipagefalse
    \hb@xt@\hsize{\hfil\box\@tempboxa\hfil}%
  \fi
  \vskip\belowcaptionskip}
\DeclareOldFontCommand{\rm}{\normalfont\rmfamily}{\mathrm}
\DeclareOldFontCommand{\sf}{\normalfont\sffamily}{\mathsf}
\DeclareOldFontCommand{\tt}{\normalfont\ttfamily}{\mathtt}
\DeclareOldFontCommand{\bf}{\normalfont\bfseries}{\mathbf}
\DeclareOldFontCommand{\it}{\normalfont\itshape}{\mathit}
\DeclareOldFontCommand{\sl}{\normalfont\slshape}{\@nomath\sl}
\DeclareOldFontCommand{\sc}{\normalfont\scshape}{\@nomath\sc}
\DeclareRobustCommand*\cal{\@fontswitch\relax\mathcal}
\DeclareRobustCommand*\mit{\@fontswitch\relax\mathnormal}
\newcommand\@pnumwidth{1.55em}
\newcommand\@tocrmarg{2.55em}
\newcommand\@dotsep{4.5}
\setcounter{tocdepth}{2}
\newcommand\tableofcontents{%
    \if@twocolumn
      \@restonecoltrue\onecolumn
    \else
      \@restonecolfalse
    \fi
    \chapter*{\contentsname
        \@mkboth{%
           \MakeUppercase\contentsname}{\MakeUppercase\contentsname}}%
    \@starttoc{toc}%
    \if@restonecol\twocolumn\fi
    }
\newcommand*\l@part[2]{%
  \ifnum \c@tocdepth >-2\relax
    \addpenalty{-\@highpenalty}%
    \addvspace{2.25em \@plus\p@}%
    \begingroup
      \parindent \z@ \rightskip \@pnumwidth
      \parfillskip -\@pnumwidth
      {\leavevmode
       \large \bfseries #1\hfil \hb@xt@\@pnumwidth{\hss #2}}\par
       \nobreak
         \global\@nobreaktrue
         \everypar{\global\@nobreakfalse\everypar{}}%
    \endgroup
  \fi}
\newcommand*\l@chapter[2]{%
  \ifnum \c@tocdepth >\m@ne
    \addpenalty{-\@highpenalty}%
    \vskip 1.0em \@plus\p@
    \setlength\@tempdima{1.5em}%
    \begingroup
      \parindent \z@ \rightskip \@pnumwidth
      \parfillskip -\@pnumwidth
      \leavevmode \bfseries
      \advance\leftskip\@tempdima
      \hskip -\leftskip
      #1\nobreak\hfil \nobreak\hb@xt@\@pnumwidth{\hss #2}\par
      \penalty\@highpenalty
    \endgroup
  \fi}
\newcommand*\l@section{\@dottedtocline{1}{1.5em}{2.3em}}
\newcommand*\l@subsection{\@dottedtocline{2}{3.8em}{3.2em}}
\newcommand*\l@subsubsection{\@dottedtocline{3}{7.0em}{4.1em}}
\newcommand*\l@paragraph{\@dottedtocline{4}{10em}{5em}}
\newcommand*\l@subparagraph{\@dottedtocline{5}{12em}{6em}}
\newcommand\listoffigures{%
    \if@twocolumn
      \@restonecoltrue\onecolumn
    \else
      \@restonecolfalse
    \fi
    \chapter*{\listfigurename
      \@mkboth{\MakeUppercase\listfigurename}%
              {\MakeUppercase\listfigurename}}%
    \@starttoc{lof}%
    \if@restonecol\twocolumn\fi
    }
\newcommand*\l@figure{\@dottedtocline{1}{1.5em}{2.3em}}
\newcommand\listoftables{%
    \if@twocolumn
      \@restonecoltrue\onecolumn
    \else
      \@restonecolfalse
    \fi
    \chapter*{\listtablename
      \@mkboth{%
          \MakeUppercase\listtablename}{\MakeUppercase\listtablename}}%
    \@starttoc{lot}%
    \if@restonecol\twocolumn\fi
    }
\let\l@table\l@figure
\newdimen\bibindent
\setlength\bibindent{1.5em}
		%Predrag messing	18 jul 2000:
\def\@bibitem#1{\item\if@filesw \immediate\write\@auxout
       {\string\bibcite{#1}{\thechapter.\the\c@enumiv}}\fi\ignorespaces}
		%Predrag messing done
\newenvironment{thebibliography}[1]
     {\section*{\bibname
        \@mkboth{\MakeUppercase\@chapapp\space\thechapter.\MakeUppercase{}}
	        {\MakeUppercase\bibname}
        %\@mkboth{\MakeUppercase\bibname}{\MakeUppercase\bibname}
	}%
      \list{\@biblabel{\thechapter.\@arabic\c@enumiv}}%
           {\settowidth\labelwidth{\@biblabel{#1}}%
            \leftmargin\labelwidth
            \advance\leftmargin\labelsep
            \@openbib@code
            \usecounter{enumiv}%
            \let\p@enumiv\@empty
            \renewcommand\theenumiv{\@arabic\c@enumiv}}%
      \sloppy
      \clubpenalty4000
      \@clubpenalty \clubpenalty
      \widowpenalty4000%
      \sfcode`\.\@m}
     {\def\@noitemerr
       {\@latex@warning{Empty `thebibliography' environment}}%
      \endlist}
\newcommand\newblock{\hskip .11em\@plus.33em\@minus.07em}
\let\@openbib@code\@empty
\newenvironment{theindex}
               {\if@twocolumn
                  \@restonecolfalse
                \else
                  \@restonecoltrue
                \fi
                \columnseprule \z@
                \columnsep 35\p@
                \twocolumn[\@makeschapterhead{\indexname}]%
                \@mkboth{\MakeUppercase\indexname}%
                        {\MakeUppercase\indexname}%
                \thispagestyle{plain}\parindent\z@
                \parskip\z@ \@plus .3\p@\relax
                \let\item\@idxitem}
               {\if@restonecol\onecolumn\else\clearpage\fi}
\newcommand\@idxitem{\par\hangindent 40\p@}
\newcommand\subitem{\@idxitem \hspace*{20\p@}}
\newcommand\subsubitem{\@idxitem \hspace*{30\p@}}
\newcommand\indexspace{\par \vskip 10\p@ \@plus5\p@ \@minus3\p@\relax}
\renewcommand\footnoterule{%
  \kern-3\p@
  \hrule\@width.4\columnwidth
  \kern2.6\p@}
\@addtoreset{footnote}{chapter}
\newcommand\@makefntext[1]{%
    \parindent 1em%
    \noindent
    \hb@xt@1.8em{\hss\@makefnmark}#1}

%%%%%%%%%%%%%%%%%%%%%% widefigure %%%%%%%%%%%%%%%%%%%%%%
%% Predrag                                       2jun2003

%%  The widefigure environment combines cleftfigure and
%%  crightfigure, causing the figure to extend out into the
%%  appropriate margin for a left- or right-hand page. It requires
%%  the figure to be \label-led, so that the page reference to the
%%  label can be tested for even/odd. The label is supplied by the
%%  author in the second parameter, and is attached by \widefigparts.
%%  Format: \begin{widefigure}{mylabel}
%%          \widefigparts{...\includefig...}{Text of caption}
%%          \end{widefigure}

%% Predrag made all sides ``even'', with caption on the left

\newlength{\tempwidtha}
\def\labelit#1{\expandafter\label#1}%

 %% Predrag defined widths
\newlength{\offsetskip}
\newlength{\tempcaptionwidth}

\marginparwidth 2in%
\setlength\offsetskip{-0.1\textwidth}
\setlength{\tempcaptionwidth}{\marginparwidth}
\addtolength\tempcaptionwidth{-\offsetskip}

\def\lcaption#1{\noindent% caption in left margin beside figure
\hskip\offsetskip\begin{minipage}[b]%
{\tempcaptionwidth}\caption{#1}\end{minipage}\hskip\marginparsep}

\newenvironment{widefigure}[2][t]% [t] for top, [b] for bottom, [h] for here
  {\def\here{#2}%  this figure's label
   \@float{figure}[#1]}%
  {\end@float}

\newsavebox{\widegraphic}
\long\def\widefigparts#1#2{% format \widefigparts{.....}{mycaption}
  \savebox{\widegraphic}{{#1}}%  case \textwidth affected by \leftskipwidefig..
  \settowidth{\tempwidtha}{\usebox{\widegraphic}}% width of figure
  \setlength{\tempwidtha}{-\tempwidtha}%
  \addtolength{\tempwidtha}{\exerwidth}%
  \ifdim\tempwidtha<\evenpageskip%
   \begin{minipage}{\exerwidth}%
    \centering{\usebox{\widegraphic}}\caption{\labelit{{\here}}\ignorespaces#2}%
   \end{minipage}%
  \else
     {\lcaption{\labelit{{\here}}\ignorespaces#2}%
      \begin{minipage}[b]{\textwidth}\centering{\usebox{\widegraphic}}\end{minipage}}%
  \fi}
%%%%%%%%%%%%%%%%%%%%%% end widefigure %%%%%%%%%%%%%%%%%%%%%%

%%%% FIGURES IN EXERCISES %%%
%% Predrag                                       8jun2008
%% modification of OXFORD UNIVERSITY PRESSSTUBCOLN.CLS
\def\@exfigure#1{
\setlength{\tempwidthd}{\exerwidth}
\addtolength{\tempwidthd}{-\columnsep}
\setlength{\tempwidtha}{0.5\tempwidthd}
\addtolength{\tempwidtha}{-\labelwidth}
\vskip\textfloatsep\begin{minipage}[b]{\tempwidtha}
\begin{center}
\includegraphics{#1}
\par
\end{center}
\end{minipage}}

\def\@eexfigure#1#2{
\setlength{\tempwidthd}{\exerwidth}
\addtolength{\tempwidthd}{-\columnsep}
\setlength{\tempwidtha}{0.5\tempwidthd}
\addtolength{\tempwidtha}{-\labelwidth}
\vskip\textfloatsep\begin{minipage}[b]{\tempwidtha}
\begin{center}
\includegraphics[#1]{#2}
\par
\end{center}
\end{minipage}}

\long\def\exfigure{\@ifstar{\@eexfigure}{\@exfigure}}

\long\def\exfigcaption#1{ \begingroup\global\refstepcounter{figure}
\vskip-2pt\par\footnotesize\noindent
\strut{\bf Fig.~\thefigure}~#1
\par
\vskip\textfloatsep
\endgroup}

%%%%%%%%%%%%%%%%%%%%%% EXERCISES %%%%%%%%%%%%%%%%%%
%% Predrag                                       8jun2008
%% modification of OXFORD UNIVERSITY PRESSSTUBCOLN.CLS
\newlength\evenpageskip
   \setlength\evenpageskip{\marginparwidth}
   \addtolength\evenpageskip{\marginparsep}
\newlength\exerwidth
   \setlength\exerwidth{\textwidth}
   \addtolength\exerwidth{\evenpageskip}
\newlength\exerwidthBS                  %% Predrag, editing version
%   \setlength\exerwidthBS{0.5\textwidth} %% Predrag 2024-05-27 editing version
   \setlength\exerwidthBS{0.9\textwidth} %% Predrag 2024-05-27 final version
   \addtolength\exerwidthBS{0.5\evenpageskip}
\RequirePackage{multicol}
\def\page@sofar{%
    \process@cols\mult@rightbox
        {\ifvoid\count@
           \setbox\count@\hbox to\hsize{}%
         \else
           \wd\count@\hsize
         \fi}%
    \mult@info\z@
     {Column spec:\MessageBreak
        (\the\multicol@leftmargin\space -->
         \the\full@width\space = \the\hsize
         \space x \the\col@number)%
      }%
   \ifvmode\else\errmessage{Multicol Error}\fi
    \moveright\multicol@leftmargin
     \hbox to\columnwidth
     {\process@cols\mult@gfirstbox{%
%      \ifodd\thepage\else  %% Predrag made placement oneside
%      {}\hskip-\evenpageskip\fi
       \box\count@
       }\hskip\columnsep
       \box\mult@rightbox
      \rlap{\phantom p}%
   }%
}

\newcounter{wideitemexs}
\setcounter{wideitemexs}{0}
\def\itemexs#1{\setcounter{wideitemexs}{1}\def\@wideitemexs{#1}}
\def\itemizeexs{%
  \ifnum \@enumdepth >\thr@@\@toodeep\else
    \advance\@enumdepth\@ne
    \edef\@enumctr{enum\romannumeral\the\@enumdepth}%
      \expandafter
      \list \csname label\@enumctr\endcsname
        {
        \settowidth\labelwidth{\thinspace\@wideitemexs~}
        \leftmargin\labelwidth
        \itemsep 3pt plus 0.5pt
        \parsep0pt
    \usecounter\@enumctr\def\makelabel##1{\hss\llap{##1}}}%
  \fi}
\let\enditemizeexs\endlist

\newcounter{exer}
\setcounter{exer}{0}
%\usepackage[dvips]{color}  %% Predrag - hyperref setup
%\usepackage{color}         %% Predrag 2024-05-27 dropped [dvips]
                            %% package{color} already in setupBlog.tex
%\definecolor{gray}{cmyk}{0,0,0,0.1} %% now in setupBlog.tex

%% Predrag 2024-05-27 made exercisesBS {Exercises}
%% eventually comment out \newenvironment{exercises}
\newenvironment{exercises}
   {\linewidth\exerwidth\begin{multicols}{2}
  [\vspace{24pt plus 5pt minus 3pt}
%\ifodd\thepage %% Predrag ChaosBook one-sided
\noindent\fcolorbox{black}{gray}{\parbox{463pt}{\mbox{}}}
\section*{\textsf{\textbf{Exercises}}}\typeout{***ODD***}
%\else%  %% Predrag ChaosBook one-sided
%    \typeout{***EVEN***}
%   {}\noindent
%\hskip-\evenpageskip\fcolorbox{black}{gray}{\parbox{463pt}{\mbox}}
%\exersection*{\textsf{\textbf{Exercises}}}
%\fi %% Predrag ChaosBook one-sided
]
\def\theexer{\thechapter.\@arabic\c@enumi}
\renewcommand\theenumi{\theexer}
%\addcontentsline{toc}{section}{Exercises}
\addtocontents{toc}{{\small exercises \thepage ~ }}
\markboth{\MakeUppercase{Exercises}}{\MakeUppercase{Exercises}}
\small}
   {\end{multicols}\renewcommand\theenumi{\@arabic\c@enumi}}

\newenvironment{exercisesBS} %% Predrag - single column, for editing
   {\linewidth\exerwidthBS
   \vspace{24pt plus 5pt minus 3pt}
\ifodd\thepage\noindent\fcolorbox{black}{gray}{\parbox{463pt}{\mbox{}}}
%% Predrag 2024-05-27 made editing version final, no {Exercises boyscout}
\section{\textsf{\textbf{Exercises}}}\typeout{***ODD***}\else%
    \typeout{***EVEN***}
   {}\noindent
\hskip-\evenpageskip\fcolorbox{black}{gray}{\parbox{463pt}{\mbox}}
%% Predrag 2024-05-27 made editing version final, no {Exercises boyscout}
\exersection*{\textsf{\textbf{Exercises}}}\fi
\def\theexer{\thechapter.\@arabic\c@enumi}
\renewcommand\theenumi{\theexer}
%\addcontentsline{toc}{section}{Exercises boyscout}
\addtocontents{toc}{{\small exercises \thepage ~ }}
%% Predrag 2024-05-27 removed \markboth{Exercises boyscout}{Exercises boyscout}
\markboth{Exercises}{Exercises}
\small}
   {\renewcommand\theenumi{\@arabic\c@enumi}}

\newcommand\exersection{\@startsection {section}{1}{-\evenpageskip}%
      {-3.5ex \@plus -1ex \@minus -.2ex}%
      {2.3ex \@plus.2ex}%
      {\normalfont\Large\bfseries}
}

%%%%%%%%%%% theorem-like environments %%%%%%%%
\def\ex@rcise{exercise}
\def\theoremfont{\ifx\@currenvir\ex@rcise
    \def\@thmfont{\rm}\else
    \def\@thmfont{\em}
    \fi}

% \@addtoreset{definition}{chapter}
\newtheorem{exercise}{Exercise}[chapter]
\def\@begintheorem#1#2{\theoremfont \trivlist
    \item[\hskip \labelsep{\bf #1\ #2}]\@thmfont}
\def\@opargbegintheorem#1#2#3{\theoremfont \trivlist
    \item[\hskip \labelsep{\bf #1\ #2.\ (#3)}]\@thmfont}
\def\endmark{\hskip 2em$\Box$\par}

%% Predrag                                       8jun2008
%%%%%%%%%%%%%%%%% END EXERCISES %%%%%%%%%%%%%%%%%%

\newcommand\contentsname{\textsf{Contents}}
\newcommand\listfigurename{List of Figures}
\newcommand\listtablename{List of Tables}
\newcommand\bibname{\textsf{References}}
\newcommand\indexname{\textsf{Index}}
\newcommand\figurename{\textsf{Figure}}
\newcommand\tablename{\textsf{Table}}
\newcommand\partname{Part}
\newcommand\chaptername{\textsf{Chapter}}
\newcommand\appendixname{\textsf{Appendix}}
\def\today{\ifcase\month\or
  January\or February\or March\or April\or May\or June\or
  July\or August\or September\or October\or November\or December\fi
  \space\number\day, \number\year}
\setlength\columnsep{10\p@}
\setlength\columnseprule{0\p@}
\pagestyle{headings}
\pagenumbering{arabic}
\if@twoside
\else
  \raggedbottom
\fi
\if@twocolumn
  \twocolumn
  \sloppy
  \flushbottom
\else
  \onecolumn
\fi
\endinput
%%
%% End of file `book.cls'.
