% OXFORD UNIVERSITY PRESS
% LaTeX2e class file (modified style file)
% Name: STUBCOLN.CLS
% Last updated: October 2005
% ****************************************************
\NeedsTeXFormat{LaTeX2e}
\ProvidesClass{stubcoln}
              [2005/12/18
 OUP LaTeX Stubcoln class]
\RequirePackage{latexsym}

\def\TeX{T\kern-.1667em\lower.5ex\hbox{E}\kern-.125emX}

%******  COPIED FROM BOOK.CLS
\newcommand\@ptsize{}
\newif\if@restonecol
\newif\if@titlepage
\@titlepagetrue
\newif\if@openright
\newif\if@mainmatter \@mainmattertrue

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
    \clearpage\thispagestyle{empty}\cleardoublepage
  \else
    \clearpage
  \fi
  \thispagestyle{empty}%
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
    \markboth{#1}{#1}%
    {\centering
     \interlinepenalty \@M
     \normalfont
     \ifnum \c@secnumdepth >-2\relax
       \huge\bfseries \partname\nobreakspace\thepart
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
\def\@endpart{\vfil\newpage
              \if@twoside
               \if@openright
                \null
                \thispagestyle{empty}%
                \newpage
               \fi
              \fi
              \if@tempswa
                \twocolumn
              \fi\@afterheading}
\newcommand\chapter{\if@openright\clearpage\thispagestyle{empty}\cleardoublepage\else\clearpage\fi
                    \thispagestyle{empty}%
                    \global\@topnum\z@
                    \@afterindentfalse
                    \secdef\@chapter\@schapter}
\def\@chapter[#1]#2{\ifnum \c@secnumdepth >\m@ne
                       \if@mainmatter
                         \refstepcounter{chapter}%
                         \refstepcounter{chapterall}%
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

\def\@schapter#1{\if@twocolumn
                   \@topnewpage[\@makeschapterhead{#1}]%
                 \else
                   \@makeschapterhead{#1}%
                   \@afterheading
                 \fi}

\def\numbersize{\font\twentyfourrm=cmssbx10 at 50truept
               \twentyfourrm\baselineskip=50pt}
               
\def\@makechapterhead#1{%            correction prevents error message on first page
   \vspace*{20\p@}%                  of every chapter owing to overwide box holding
   {\parindent \z@ \raggedright \normalfont%                   the chapter number
    \setlength{\tempwidtha}{\marginparwidth}%  prevents margin box from being oversize:
    \addtolength{\tempwidtha}{-2\fboxsep}\addtolength{\tempwidtha}{-2\fboxrule}%
    \Huge \sf\bfseries #1%
    \marginpar{\fcolorbox{black}{gray}{\parbox{\tempwidtha}{\centering
    \ \\
    \numbersize\thechapter\\[6mm]
    }}}\par\nobreak
    \vskip 40\p@
   }}

\def\@makeschapterhead#1{%
   \vspace*{20\p@}%
   {\parindent \z@ \raggedright \normalfont%
    \setlength{\tempwidtha}{\marginparwidth}%
    \addtolength{\tempwidtha}{-2\fboxsep}\addtolength{\tempwidtha}{-2\fboxrule}%
    \Huge \sf\bfseries #1%
    \par\nobreak
    \vskip 40\p@
   }}

\newlength{\tempwidtha}
\newlength{\tempwidthd}

\newcommand\section{\@startsection {section}{1}{\z@}%
                                   {-3.5ex \@plus -1ex \@minus -.2ex}%
                                   {2.3ex \@plus.2ex}%
                                   {\raggedright\normalfont\Large\bfseries}}
\newcommand\subsection{\@startsection{subsection}{2}{\z@}%
                                     {-3.25ex\@plus -1ex \@minus -.2ex}%
                                     {1.5ex \@plus .2ex}%
                                     {\raggedright\normalfont\large\bfseries}}
\newcommand\subsubsection{\@startsection{subsubsection}{3}{\z@}%
                                     {-3.25ex\@plus -1ex \@minus -.2ex}%
                                     {1.5ex \@plus .2ex}%
                                     {\raggedright\normalfont\normalsize\bfseries}}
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
\newenvironment{quote}
               {\list{}{\rightmargin\leftmargin}%
                \item\relax}
               {\endlist}

\newif\ifappend
\newcommand\appendix{\par
  \setcounter{chapter}{0}%
  \setcounter{section}{0}%
  \gdef\@chapapp{\appendixname}%
  \gdef\thechapter{\@Alph\c@chapter}}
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
\def\fnum@figure{\figurename\nobreakspace\thefigure}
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
\def\fnum@table{\tablename\nobreakspace\thetable}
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

\DeclareOldFontCommand{\rm}{\normalfont\rmfamily}{\mathrm}
\DeclareOldFontCommand{\sf}{\normalfont\sffamily}{\mathsf}
\DeclareOldFontCommand{\tt}{\normalfont\ttfamily}{\mathtt}
\DeclareOldFontCommand{\bf}{\normalfont\bfseries}{\mathbf}
\DeclareOldFontCommand{\it}{\normalfont\itshape}{\mathit}
\DeclareOldFontCommand{\sl}{\normalfont\slshape}{\@nomath\sl}
\DeclareOldFontCommand{\sc}{\normalfont\scshape}{\@nomath\sc}
\DeclareRobustCommand*\cal{\@fontswitch\relax\mathcal}
\DeclareRobustCommand*\mit{\@fontswitch\relax\mathnormal}

%%%%%%%%%%%%%%%% TOC %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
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
    \clearpage\thispagestyle{empty}\cleardoublepage
    \chapter*{\contentsname
        \@mkboth{\contentsname}{\contentsname}}%
    \@starttoc{toc}%
    \if@restonecol\twocolumn\fi
    }
\newcommand*\l@part[2]{%
  \ifnum \c@tocdepth >-2\relax
    \addpenalty{-\@highpenalty}%
    \addvspace{2.25em \@plus\p@}%
    \setlength\@tempdima{3em}%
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
  
\def\@undottedtocline#1#2#3#4#5{%
  \ifnum #1>\c@tocdepth \else
    \vskip \z@ \@plus.2\p@
    {\leftskip #2\relax \rightskip \@tocrmarg \parfillskip -\rightskip
     \parindent #2\relax\@afterindenttrue
     \interlinepenalty\@M
     \leavevmode
     \@tempdima #3\relax
     \advance\leftskip \@tempdima \null\nobreak\hskip -\leftskip
     {#4}\nobreak
     \leaders\hbox{$\m@th
        \mkern \@dotsep mu\hbox{ }\mkern \@dotsep
        mu$}\hfill
     \nobreak
     \hb@xt@\@pnumwidth{\hfil\normalfont \normalcolor #5}%
     \par}%
  \fi}
  
\newcommand*\l@section{\@undottedtocline{1}{1.5em}{2.3em}}
\newcommand*\l@subsection{\@undottedtocline{2}{3.8em}{3.2em}}
\newcommand*\l@subsubsection{\@undottedtocline{3}{7.0em}{4.1em}}
\newcommand*\l@paragraph{\@undottedtocline{4}{10em}{5em}}
\newcommand*\l@subparagraph{\@undottedtocline{5}{12em}{6em}}
\newcommand\listoffigures{%
    \if@twocolumn
      \@restonecoltrue\onecolumn
    \else
      \@restonecolfalse
    \fi
    \chapter*{\listfigurename}%
      \@mkboth{\listfigurename}{\listfigurename}%
    \@starttoc{lof}%
    \if@restonecol\twocolumn\fi
    }
\newcommand*\l@figure{\@undottedtocline{1}{1.5em}{2.3em}}
\newcommand\listoftables{%
    \if@twocolumn
      \@restonecoltrue\onecolumn
    \else
      \@restonecolfalse
    \fi
    \chapter*{\listtablename}%
      \@mkboth{\listtablename}{\listtablename}%
    \@starttoc{lot}%
    \if@restonecol\twocolumn\fi
    }
\let\l@table\l@figure

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% BIBLIOGRAPHY %%%%%%%%%%%%%%%%%%%%%%%%%%%
% (Numbered list)
\def\thebibliography#1{%
    \chapter*{\bibname}
    \addcontentsline{toc}{chapter}{\bibname}
    \chaptermark{\bibname}
    \bgroup\list{\@biblabel{\@arabic\c@enumiv}}
   {\settowidth\labelwidth{\@biblabel{#1}}
   \leftmargin\labelwidth
   \itemsep 0pt
   \parsep \itemsep
   \advance\leftmargin\labelsep
  \@openbib@code
  \usecounter{enumiv}%
  \let\p@enumiv\@empty
  \renewcommand\theenumiv{\@arabic\c@enumiv}}%
}
\def\@cite#1{{}\hbox{[#1]}} % numbers for text labels
\def\newblock{\hskip .11em plus .33em minus .07em
    \sloppy\clubpenalty4000\widowpenalty4000
    \sfcode`\.=1000\relax}
   {\def\@noitemerr
     {\@latex@warning{Empty `thebibliography' environment}}%
    \noexpand\endlist}
%\let\endlist\endgroup
\let\@openbib@code\@empty
\def\endthebibliography{\endlist\egroup}
%\def\@cite#1#2{\if@tempswa (#2)\fi} % #1 not printed at all!

\def\thebibliographybychapter#1{%
    \section*{\bibname}
    \addcontentsline{toc}{section}{\bibname}
    \sectionmark{\bibname}
    \bgroup\list{\@biblabel{\@arabic\c@enumiv}}
    {\settowidth\labelwidth{\@biblabel{#1}}
    \leftmargin\labelwidth
    \itemsep 0pt
    \parsep \itemsep
    \advance\leftmargin\labelsep
    \@openbib@code
    \usecounter{enumiv}%
    \let\p@enumiv\@empty
    \renewcommand\theenumiv{\@arabic\c@enumiv}}%
}
\def\endthebibliographybychapter{\endlist\egroup}


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% INDEX %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
\usepackage{multicol}

\def\theindex{\@restonecoltrue\if@twocolumn\@restonecolfalse\fi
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
    \hbox to\full@width{%
     \process@cols\mult@gfirstbox{\box\count@
       \hss{\normalcolor\vrule\@width\columnseprule}\hss}%
     \box\mult@rightbox
      \rlap{\phantom p}%
    }%
}
    \def\@evenhead{\small\thepage\hspace*{8pt}\itshape \leftmark\hfill}%
    \columnseprule \z@
    \chapter*{Index} %Subject or Author here
%\newlength\exerwidth
%\newlength\evenpageskip
\evenpageskip\marginparwidth%
\addtolength\evenpageskip{\marginparsep}%
\exerwidth\textwidth%
\addtolength\exerwidth{\evenpageskip}%
\textwidth 39pc%
\linewidth\exerwidth%
\evensidemargin -18pt%
\oddsidemargin -18pt%
\columnsep 3pt%
\marginparwidth 2in%
\marginparsep 1pc%
\marginparpush  5\p@%
    \begin{multicols}{3}
    \thispagestyle{empty}
    \addcontentsline{toc}{chapter}{Index}
    \@mkboth{{Index}}{{Index}}\parindent\z@
    \parskip\z@ plus .3pt\relax\let\item\idxitem\footnotesize}
\def\indexentry#1#2{\par\raggedright\hangindent 40pt #1\quad #2}
\def\subindexentry#1#2{\par\raggedright\hangindent 3em \hspace*{1em}#1\quad #2}
\def\subsubindexentry#1#2{\par\raggedright\hangindent 3em \hspace*{2em}#1\quad #2}
\def\idxitem{\par\raggedright\hangindent 40pt}
\def\subitem{\par\raggedright\hangindent 40pt \hspace*{1em}}
\def\subsubitem{\par\raggedright\hangindent 40pt \hspace*{2em}}
\def\subsubsubitem{\par\raggedright\hangindent 40pt \hspace*{3em}}
\def\endtheindex{\if@restonecol\end{multicols}\clearpage\else\clearpage\fi}
\def\indexspace{\par \vskip 10pt plus 5pt minus 3pt\relax}


%%%%%%%%%%%%%%%%%%%%% FOOTNOTES AND LONGFOOTNOTES %%%%%%%%%%%%%%%%%%%%%%%
%\renewcommand\footnoterule{%
%  \kern-3\p@
%  \hrule\@width.4\columnwidth
%  \kern2.6\p@}
\@addtoreset{footnote}{chapter}
\newcommand\@makefntext[1]{%
    %\parindent 1em%
    \noindent
    %\hb@xt@1.8em{\hss\@makefnmark}#1}
    \@makefnmark#1}
    
%% \longfootnote makes a footnote extending across the margin (can go wrong because it uses
%% \thepage to decide which margin to spread across).
%% \longfootnotetext provides the same facility as \longfootnote, in the same way that
%% \footnotetext relates to \footnote.

\def\longfootnote{\@ifnextchar[\@xfootnote{\stepcounter\@mpfn
     \protected@xdef\@thefnmark{\thempfn}%
     \@footnotemark\@longfootnotetext}}
\long\def\@longfootnotetext#1{%
    \insert\footins{%
    \linewidth\exerwidth
    \noindent\ifodd\thepage\else\hspace*{-\evenpageskip}\fi%     move left on even page
    %\begin{minipage}[t]{\exerwidth}%                    move entire footnote, width \exerwidth
    \parbox{\exerwidth}{\reset@font\footnotesize
    \interlinepenalty\interfootnotelinepenalty
    \splittopskip\footnotesep
    \splitmaxdepth \dp\strutbox \floatingpenalty \@MM
    \hsize\columnwidth \@parboxrestore
    \hsize\exerwidth%                                   column has full width including margin
    \protected@edef\@currentlabel{%
       \csname p@footnote\endcsname\@thefnmark
    }%
    \color@begingroup
      \@makefntext{%
        \rule\z@\footnotesep\ignorespaces#1\@finalstrut\strutbox}%
    \color@endgroup}%\end{minipage}
    \hss{}}}

\def\longfootnoteshift{\@ifnextchar[\@xfootnote{\stepcounter\@mpfn
     \protected@xdef\@thefnmark{\thempfn}%
     \@footnotemark\@longfootnotetextshift}}
\long\def\@longfootnotetextshift#1{%
    \insert\footins{%
    \linewidth\exerwidth
    \noindent\ifodd\thepage\else\hspace*{-\evenpageskip}\fi%     move left on even page
    %\begin{minipage}[t]{\exerwidth}%                    move entire footnote, width \exerwidth
    \vspace*{-10pt}\parbox{\exerwidth}{\reset@font\footnotesize
    \interlinepenalty\interfootnotelinepenalty
    \splittopskip\footnotesep
    \splitmaxdepth \dp\strutbox \floatingpenalty \@MM
    \hsize\columnwidth \@parboxrestore
    \hsize\exerwidth%                                   column has full width including margin
    \protected@edef\@currentlabel{%
       \csname p@footnote\endcsname\@thefnmark
    }%
    \color@begingroup
      \@makefntext{%
        \rule\z@\footnotesep\ignorespaces#1\@finalstrut\strutbox}%
    \color@endgroup}%\end{minipage}
    \hss{}}}

\def\longfootnotetext{%
     \@ifnextchar [\@xlongfootnotenext
       {\protected@xdef\@thefnmark{\thempfn}%
    \@longfootnotetext}}
\def\@xlongfootnotenext[#1]{%
  \begingroup
     \csname c@\@mpfn\endcsname #1\relax
     \unrestored@protected@xdef\@thefnmark{\thempfn}%
  \endgroup
  \@longfootnotetext}

\renewcommand\footnoterule{%
%  \kern-3\p@
%  \hrule\@width.4\columnwidth
%  \kern2.6\p@%
}

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%  
    
\newcommand\contentsname{Contents}
\newcommand\listfigurename{List of figures}
\newcommand\listtablename{List of tables}
\newcommand\bibname{References}
\newcommand\indexname{Index}
\newcommand\figurename{Figure}
\newcommand\tablename{Table}
\newcommand\partname{Part}
\newcommand\chaptername{Chapter}
\newcommand\appendixname{Appendix}
\def\today{\ifcase\month\or
  January\or February\or March\or April\or May\or June\or
  July\or August\or September\or October\or November\or December\fi
  \space\number\day, \number\year}
\setlength\columnsep{10\p@}
\setlength\columnseprule{0\p@}
%\pagestyle{headings}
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
%******

\setlength\parindent {1em}
\setlength\topmargin {34pt}
\setlength\headheight{7pt}
\setlength\headsep   {23pt}
\setlength\topskip   {7\p@}
\setlength\footskip  {12pt}
\setlength\maxdepth  {4\p@}
\setlength\@maxdepth\maxdepth
\setlength\marginparwidth {2in}
\setlength\marginparsep   {1pc}
\setlength\marginparpush  {5\p@}
\textwidth 26pc
\textheight 48\baselineskip

\setlength\oddsidemargin {-18pt}
\setlength\evensidemargin {144.5pt}

\setlength\footnotesep    {\z@}
\setlength{\skip\footins} {14\p@ \@plus 4\p@ }%\@minus 2\p@}
\setlength\floatsep       {12\p@ \@plus 2\p@ \@minus 2\p@}
\setlength\textfloatsep   {20\p@ \@plus 2\p@ \@minus 4\p@}
\setlength\intextsep      {12\p@ \@plus 2\p@ \@minus 2\p@}
\setlength\dblfloatsep    {12\p@ \@plus 2\p@ \@minus 2\p@}
\setlength\dbltextfloatsep{20\p@ \@plus 2\p@ \@minus 4\p@}
\setlength\@fptop         {0\p@ \@plus 1fil}
\setlength\@fpsep         {8\p@ \@plus 2fil}
\setlength\@fpbot         {0\p@ \@plus 1fil}
\setlength\@dblfptop      {0\p@ \@plus 1fil}
\setlength\@dblfpsep      {8\p@ \@plus 2fil}
\setlength\@dblfpbot      {0\p@ \@plus 1fil}
\setlength\partopsep      {\z@}%2\p@ \@plus1\p@ \@minus\p@}
\setlength\lineskip       {\z@}
\setlength\normallineskip {\z@}
\renewcommand\baselinestretch{1}
\setlength\parskip{\z@}
\@lowpenalty   51
\@medpenalty  151
\@highpenalty 301
\@beginparpenalty -\@lowpenalty
\@endparpenalty   -\@lowpenalty
\@itempenalty     -\@lowpenalty
   
\newlength\fullwidth
\setlength{\fullwidth}{468pt}

%%%%%%%%%%%%%%%%%%%%%% Notes
\long\def\notes{\@ifnextchar*{\@@notes}{\@Notes}}
\long\def\@Notes#1{\refstepcounter{footnote}%
    \unskip\textsuperscript{\thefootnote}%
    \marginpar{\textsuperscript{\thefootnote}%
    \strut\footnotesize#1}
}
%\long\def\@@notes*#1{\marginpar{\strut\footnotesize#1}}

%%  Commands are here extended to accept [optional vertical shift] and [r]
%%  where [r] if present imposes \reversemarginpar. To achieve \reversemarginpar
%%  without vertical shift say \notes[0pt][r]{sidenote text}.
%%  [r] reverses the
%%  margin only if the page number is wrong, and is overruled if the page number
%%  is right.
%%  Care is taken to assert \reversemarginpar or \normalmarginpar only where
%%  necessary because reasserting makes \LaTeX\ overlap sidenotes.

\RequirePackage{ifthen}
\def\labelit#1{\expandafter\label#1}%     
\long\def\notes{\@ifnextchar*{\@@notes}{\@Notes}}
\long\def\@Notes{%                                   if \notes (not starred)
  \@ifnextchar[{\@xNotes}{\@xxNotes[0pt][n]}}
\long\def\@xNotes[#1]{%                              if \notes[shift]{..}
  \@ifnextchar[{\@xxNotes[#1]}{\@xxNotes[#1][n]}}
\long\def\@xxNotes[#1][#2]#3{%                       if \notes[shift][r]{..}
  \refstepcounter{footnote}%
  \if#2r
    \unskip\textsuperscript{\thefootnote}%
    \def\here{NoTeS\thechapter-\thefootnote}\labelit{{\here}}%
    \ifthenelse{\pageref{\here}>\thepage}%
               {\if@reversemargin\else\reversemarginpar\fi}%
               {\if@reversemargin\normalmarginpar\fi}%
  \else
    \if@reversemargin\normalmarginpar\fi
    \unskip\textsuperscript{\thefootnote}%
  \fi
  \marginpar{\ifdim#1=0pt\else\vspace*{-8.5pt}\vspace*{#1}\fi\textsuperscript{\thefootnote}%
  \strut\footnotesize#3}}

\newcounter{notesstar}[chapter]%
\long\def\@@notes*{%                                 if \notes*
  \@ifnextchar[{\@@xnotes*}{\@@xxnotes*[0pt][n]}}
\long\def\@@xnotes*[#1]{%                            if \notes*[shift]{..}
  \@ifnextchar[{\@@xxnotes*[#1]}{\@@xxnotes*[#1][n]}}
\long\def\@@xxnotes*[#1][#2]#3{%                     if \notes*[shift][r]{..}
  \refstepcounter{notesstar}
  \if#2r
    \def\here{NoTeSsTaR\thechapter-\thenotesstar}\labelit{{\here}}%
    \ifthenelse{\pageref{\here}>\thepage}%
               {\if@reversemargin\else\reversemarginpar\fi}%
               {\if@reversemargin\normalmarginpar\fi}%
  \else
    \if@reversemargin\normalmarginpar\fi
  \fi
  \marginpar{\ifdim#1=0pt\else\vspace*{-8.5pt}\vspace*{#1}\fi\strut\footnotesize#3}}


%%%%%%%%%%%%%%%%%%%%%% Figure %%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

\def\fnum@figure{{\bf Fig.~\thefigure}}
\def\fnum@table{{\bf Table~\thetable}}

\long\def\mfigure{\@ifnextchar*{\@@mfigure}{\@Mfigure}}

%%%%%%%%%%%%%%%%%%%%%% mfigure %%%%%%%%%%%%%%%%%%%%%%

\newcommand{\@Mfigure}[2][0pt]{%                version that prints figure number
  \if@reversemargin\normalmarginpar\fi
  \refstepcounter{figure}%
  \begingroup
   \let\caption\mfigcaption%                       group is to make this local
   \marginpar{\ifdim#1=0pt\else\vspace*{-8.5pt}\vspace*{#1}\fi% permits [optional shift]
              \footnotesize\ignorespaces#2}%
  \endgroup}

\long\def\@@mfigure*{\@ifnextchar[{\@@mfiguree}{\@@mfigureee}}% no figure number
\long\def\@@mfiguree[#1]#2{%
  \if@reversemargin\normalmarginpar\fi
  \begingroup%                                    
  \marginpar{\ifdim#1=0pt\else\vspace*{-8.5pt}\vspace*{#1}\fi%
             \footnotesize\ignorespaces#2}%
  \endgroup}
\long\def\@@mfigureee#1{\begingroup\marginpar{\strut\footnotesize\ignorespaces#1}\endgroup}

\long\def\mfigcaption#1{\vskip10pt\par\noindent \strut{\bf Fig.~\thefigure}~#1}

\renewenvironment{figure}
                {\@float{figure}}
                {\end@float}

%%%%%%%%%%%%%%%%%%%%%% cfigure %%%%%%%%%%%%%%%%%%%%%%
\usepackage[dvips]{graphicx}
\newenvironment{cleftfigure}
   {\@float{figure}\leftskip-157pt\begin{minipage}{\fullwidth}}
                 {\end{minipage}\end@float}

\newenvironment{crightfigure}
   {\@float{figure}\rightskip-157pt\begin{minipage}{\fullwidth}}
                 {\end{minipage}\end@float}

\def\lcaption#1{\noindent%                       
  \begin{minipage}[b]{\marginparwidth}\caption{#1}\end{minipage}\hskip\marginparsep}
\def\rcaption#1{\hskip\marginparsep%                
  \begin{minipage}[b]{\marginparwidth}\caption{#1}\end{minipage}}


%%  The following environment combines cleftfigure and crightfigure, causing the
%%  figure to extend out into the appropriate margin for a left- or right-hand page.
%%  It requires the figure to be \label-led, so that the page reference to the label
%%  can be tested for even/odd. The label is supplied by the author in the second
%%  parameter, and is attached by \cfigparts.
%%  Format: \begin{cfigure}[b]{mylabel} with [b] part optional
%%         \cfigparts{Fig3_16.eps}{Text of caption}
%%         \end{cfigure}
\newenvironment{cfigure}[2][t]%
  {\def\here{#2}%                                                  this figure's label
   \@float{figure}[#1]%
   \ifthenelse{\isodd{\pageref{\here}}}%
     {\setlength{\rightskip}{-\evenpageskip}}%  permits extending into right margin, odd page
     {\setlength{\leftskip}{-\evenpageskip}}}%  permits extending into left margin, even page
  {\end@float}
%% [First pameter] is [t] for top, [b] for bottom, [h] for here, as in standard LaTeX.

\newsavebox{\cgraphic}
\long\def\cfigparts{\@ifnextchar[{\@cfigpartsss}{\@cfigpartss}}
\long\def\@cfigpartss#1#2{%                            format \cfigparts{Fig3_7.eps}{mycaption}
  \setlength{\tempwidthd}{\textwidth}%           precaution, probably unnecessary, in
  \savebox{\cgraphic}{\includegraphics{#1}}%     case \textwidth affected by \leftskip..
  \settowidth{\tempwidtha}{\usebox{\cgraphic}}%                 width of figure
  \setlength{\tempwidtha}{-\tempwidtha}%
  \addtolength{\tempwidtha}{\exerwidth}%                      
  \ifdim\tempwidtha<\evenpageskip%                            
   \begin{minipage}{\exerwidth}%                             
    \centering{\usebox{\cgraphic}}\caption{\labelit{{\here}}\ignorespaces#2}%
   \end{minipage}%
  \else
   \ifthenelse{\isodd{\pageref{\here}}}%
     {\begin{minipage}[b]{\tempwidthd}\centering{\usebox{\cgraphic}}\end{minipage}%
      \rcaption{\labelit{{\here}}\ignorespaces#2}}%   caption in right margin beside figure
     {\lcaption{\labelit{{\here}}\ignorespaces#2}%    caption in left margin beside figure
      \begin{minipage}[b]{\tempwidthd}\centering{\usebox{\cgraphic}}\end{minipage}}%
  \fi}
\long\def\@cfigpartsss[#1]#2#3{%                       format \cfigparts[option]{Fig3_7.eps}{mycaption}
  \setlength{\tempwidthd}{\textwidth}%           precaution, probably unnecessary, in
  \savebox{\cgraphic}{\includegraphics[#1]{#2}}%     case \textwidth affected by \leftskip..
  \settowidth{\tempwidtha}{\usebox{\cgraphic}}%                 width of figure
  \setlength{\tempwidtha}{-\tempwidtha}%
  \addtolength{\tempwidtha}{\exerwidth}%                      
  \ifdim\tempwidtha<\evenpageskip%                            
   \begin{minipage}{\exerwidth}%                             
    \centering{\usebox{\cgraphic}}\caption{\labelit{{\here}}\ignorespaces#3}%
   \end{minipage}%
  \else
   \ifthenelse{\isodd{\pageref{\here}}}%
     {\begin{minipage}[b]{\tempwidthd}\centering{\usebox{\cgraphic}}\end{minipage}%
      \rcaption{\labelit{{\here}}\ignorespaces#3}}%   caption in right margin beside figure
     {\lcaption{\labelit{{\here}}\ignorespaces#3}%    caption in left margin beside figure
      \begin{minipage}[b]{\tempwidthd}\centering{\usebox{\cgraphic}}\end{minipage}}%
  \fi}  


%%%% FIGURES IN EXERCISES %%%%%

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

%%%%%%%%%%%%%%%%%%%%%%Table

\def\hline{\\[-5pt]
    \noalign{\ifnum0=`}\fi{\hrule \@height 0.5pt}
\futurelet
     \@tempa\@xhline\\[-5pt]}

\long\def\mtable{\@ifnextchar*{\@@mtable}{\@Mtable}}
\long\def\mtabcaption#1{\par\noindent{\bf Table~\thetable}~#1\vspace{5pt}}

\newcommand{\@Mtable}[2][0pt]{%                version that prints table number
  \if@reversemargin\normalmarginpar\fi
  \refstepcounter{table}%
  \begingroup
   \let\caption\mtabcaption%                       group is to make this local
   \marginpar{\ifdim#1=0pt\else\vspace*{-8.5pt}\vspace*{#1}\fi% permits [optional shift]
              \footnotesize\ignorespaces#2}%
  \endgroup}

\long\def\@@mtable*{\@ifnextchar[{\@@mtablee}{\@@mtableee}}% no table number
\long\def\@@mtablee[#1]#2{%
  \if@reversemargin\normalmarginpar\fi
  \begingroup%                                    
  \marginpar{\ifdim#1=0pt\else\vspace*{-8.5pt}\vspace*{#1}\fi%
             \footnotesize\ignorespaces#2}%
  \endgroup}
\long\def\@@mtableee#1{\begingroup\marginpar{\strut\footnotesize\ignorespaces#1}\endgroup}

\newbox\@tempboxb
\def\tableparts#1#2{\footnotesize
    \hbox to\linewidth{\hss\vbox{%
\setbox\@tempboxb\hbox{#2}\hsize\wd\@tempboxb
\ifdim\hsize<3in \hsize=3in \relax \fi \linewidth=\hsize
#1\par
\hfil\box\@tempboxb\hfil
}\hss}}

\def\mtableparts#1#2{\footnotesize
    \hbox to\linewidth{\hss\vbox{%
\setbox\@tempboxb\hbox{#2}\hsize\wd\@tempboxb
#1\par
\hfil\box\@tempboxb\hfil
}\hss}}


\long\def\@makecaption#1#2{%
   \vskip\abovecaptionskip
   \sbox\@tempboxa{\footnotesize #1~#2}%
   \ifdim \wd\@tempboxa >\hsize
     {\strut\footnotesize #1~#2\par}
   \else
     \global \@minipagefalse
     \hb@xt@\hsize{\hfil\box\@tempboxa\hfil}%
   \fi
   \vskip\belowcaptionskip}



%%%%%%%%%%%%%%%%%%%%%% Exercises

\newlength\evenpageskip
   \setlength\evenpageskip{\marginparwidth}
   \addtolength\evenpageskip{\marginparsep}
\newlength\exerwidth
   \setlength\exerwidth{\textwidth}
   \addtolength\exerwidth{\evenpageskip}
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
      \ifodd\thepage\else
      {}\hskip-\evenpageskip\fi\box\count@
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
\usepackage{color}
\definecolor{gray}{cmyk}{0,0,0,0.1}
\newenvironment{exercises}
   {\linewidth\exerwidth\begin{multicols}{2}
  [\vspace{24pt plus 5pt minus 3pt}
\ifodd\thepage\noindent\fcolorbox{black}{gray}{\parbox{463pt}{\mbox{}}}
\section*{Exercises}\typeout{***ODD***}\else%
    \typeout{***EVEN***}
   {}\noindent 
\hskip-\evenpageskip\fcolorbox{black}{gray}{\parbox{463pt}{\mbox}}
\exersection*{Exercises}\fi]\def\theexer{\thechapter.\@arabic\c@enumi} 
\renewcommand\theenumi{\theexer}
\addcontentsline{toc}{section}{Exercises}
\markboth{Exercises}{Exercises}
\small}
   {\end{multicols}\renewcommand\theenumi{\@arabic\c@enumi}}
 
\newenvironment{reading}
   {\linewidth\exerwidth\begin{multicols}{2}
  [\vspace{24pt plus 5pt minus 3pt}\ifodd\thepage
\noindent\fcolorbox{black}{gray}{\parbox{463pt}{\mbox{}}}
\section*{Further reading}\typeout{***ODD***}\else%
    \typeout{***EVEN***}
{}\noindent \hskip-\evenpageskip\fcolorbox{black}{gray}{\parbox{463pt}{\mbox}}
\exersection*{Further reading}\fi]
\addcontentsline{toc}{section}{Further reading}
\markboth{Further reading}{Further reading}
\small}
{\end{multicols}}

\newenvironment{spanned}{\linewidth\exerwidth\begin{multicols}{2}}
   {\end{multicols}}

\newcommand\exersection{\@startsection {section}{1}{-\evenpageskip}%
      {-3.5ex \@plus -1ex \@minus -.2ex}%
      {2.3ex \@plus.2ex}%
      {\normalfont\Large\bfseries}
}

\newtheorem{example}{Example}[chapter]

\newenvironment{mmtable}
{\renewcommand\theenumi{\thetable}}
{\renewcommand\theenumi{\@arabic\c@enumi}}

\newenvironment{examples}
{\refstepcounter{example}%
\bigbreak\par\noindent\fcolorbox{black}{gray}{\parbox{305pt}{\mbox{}}} 
\par\nobreak\bigskip%
\interlinepenalty\@M
\noindent{\bf Example \theexample}\\[3pt]}
{\noindent \fcolorbox{black}{gray}{\parbox{305pt}{\mbox{}}}
\bigbreak}

\def\@listi{\leftmargin\leftmargini
             \topsep 8\p@ \@plus2\p@ \@minus4\p@
             \parsep \z@ \@plus\p@ \@minus\p@
             \itemsep 3pt}
\let\@listI\@listi
\@listi
\def\@listii {\leftmargin\leftmarginii
               \labelwidth\leftmarginii
               \advance\labelwidth-\labelsep
               \topsep    4\p@ \@plus2\p@ \@minus\p@
               \parsep    \z@ \@plus\p@  \@minus\p@
               \itemsep   3pt}
\def\@listiii{\leftmargin\leftmarginiii
               \labelwidth\leftmarginiii
               \advance\labelwidth-\labelsep
               \topsep    2\p@ \@plus\p@\@minus\p@
               \parsep    \z@
               \partopsep \p@ \@plus\z@ \@minus\p@
               \itemsep   3pt}
\def\@listiv {\leftmargin\leftmarginiv
               \labelwidth\leftmarginiv
               \advance\labelwidth-\labelsep}
\def\@listv  {\leftmargin\leftmarginv
               \labelwidth\leftmarginv
               \advance\labelwidth-\labelsep}
\def\@listvi {\leftmargin\leftmarginvi
               \labelwidth\leftmarginvi
               \advance\labelwidth-\labelsep}
\renewcommand\theenumi{\@arabic\c@enumi}
\renewcommand\theenumii{\@alph\c@enumii}
\renewcommand\theenumiii{\@roman\c@enumiii}
\renewcommand\theenumiv{\@Alph\c@enumiv}
\renewcommand\labelenumi{(\theenumi)}
\renewcommand\labelenumii{(\theenumii)}
\renewcommand\labelenumiii{(\theenumiii)}
\renewcommand\labelenumiv{(\theenumiv)}

\def\ps@headings{%                
     \def\@oddfoot{\@empty}%     
     \let\@evenfoot\@empty%
     \def\@evenhead{\hskip-\evenpageskip\small\thepage\hspace*{8pt}\itshape
      \leftmark\hfill}%
     \def\@oddhead{\parbox{\exerwidth}{\hfill\small{\itshape\rightmark}\hspace*{8pt}\thepage}%
     \hskip-\evenpageskip}% 
     \let\@mkboth\markboth
     \def\chaptermark##1{%
      \markboth {##1}{}}%
     \def\sectionmark##1{%
      \markright{{\rm\thesection}\quad ##1}}%
   }
\ps@headings


% ************
% Title page *
% ************
% (not needed in final printing)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
\def\titlepage{\@restonecolfalse\if@twocolumn\@restonecoltrue\onecolumn
    \else \newpage \fi \thispagestyle{empty}\c@page\z@}
\def\endtitlepage{\if@restonecol\twocolumn \else \newpage \fi}

\def\title#1{\gdef\@title{#1}}
\def\subtitle#1{\gdef\@subtitle{#1}}
\subtitle{}
\def\author#1{\addtocounter{authors}{1}
  \ifcase\theauthors\or
    \gdef\@author{#1}\or
    \gdef\@authorii{#1}\or
    \gdef\@authoriii{#1}\or
    \gdef\@authoriv{#1}\or
    \gdef\@authorv{#1}\or
    \gdef\@authorvi{#1}\or
    \gdef\@authorvii{#1}\or
    \gdef\@authorviii{#1}
  \fi}
\gdef\@affiliation{}
\def\affiliation#1{
  \ifcase\theauthors\or
    \gdef\@affiliation{#1}\or
    \gdef\@affiliationii{#1}\or
    \gdef\@affiliationiii{#1}\or
    \gdef\@affiliationiv{#1}\or
    \gdef\@affiliationv{#1}\or
    \gdef\@affiliationvi{#1}\or
    \gdef\@affiliationvii{#1}\or
    \gdef\@affiliationviii{#1}
  \fi}

\def\nsp{\hspace{0.5 em}}
\def\oupsize{\font\oldlogosize=cmr10 at 11truept
               \oldlogosize\baselineskip=12pt}
\def\llbul{{\font\fourteenllb=cmb10 at 14pt
          {\fourteenllb\ \smash{\raise2.7pt\hbox{.}}\ }}}
\def\titlesize{\font\twentyrm=cmr12 at 20truept
               \twentyrm\baselineskip=22pt}
\def\tttitle{\font\twentytt=cmtt12 at 20truept
               \twentytt\baselineskip=22pt}
\def\subtitlesize{\font\sixteenrm=cmr12 at 16truept
               \sixteenrm\baselineskip=18pt}
\def\authsize{\@setsize\authsize{14pt}\xivpt\@xivpt}
\def\affilsize{\@setsize\affilsize{10pt}\ixpt\@ixpt}

\newcounter{authors}
\setcounter{authors}{0}

\def\authors#1{}

\def\maketitle{%

\begin{titlepage}%
\begin{minipage}{\exerwidth}
\begin{center}
\begin{minipage}{0.7\exerwidth}
\begin{center}
 \let\footnotesize\small
 \let\footnoterule\relax
 \pagenumbering{roman}
 \setcounter{page}{3}%
 \null
 \vskip 1.5pc
 \vskip -2pt
 {\titlesize \@title \par}%
 \vskip 1.5pc
 {\subtitlesize \@subtitle \par}
 \vskip 2.5pc
 \vskip -2pt
 { \noindent
   {\authsize\@author\par}\vskip 4pt
   {\noindent\affilsize\@affiliation\par}\vskip 9pt
   \ifnum\theauthors>1{\noindent\authsize\@authorii\par}\vskip 4pt
     {\noindent\affilsize\@affiliationii\par}\vskip 9pt\fi
   \ifnum\theauthors>2{\noindent\authsize\@authoriii\par}\vskip 4pt
     {\noindent\affilsize\@affiliationiii\par}\vskip 9pt\fi
   \ifnum\theauthors>3{\noindent\authsize\@authoriv\par}\vskip 4pt
     {\noindent\affilsize\@affiliationiv\par}\vskip 9pt\fi
   \ifnum\theauthors>4{\noindent\authsize\@authorv\par}\vskip 4pt
     {\noindent\affilsize\@affiliationv\par}\vskip 9pt\fi
   \ifnum\theauthors>5{\noindent\authsize\@authorvi\par}\vskip 4pt
     {\noindent\affilsize\@affiliationvi\par}\vskip 9pt\fi
   \ifnum\theauthors>6{\noindent\authsize\@authorvii\par}\vskip 4pt
     {\noindent\affilsize\@affiliationvii\par}\vskip 9pt\fi
   \ifnum\theauthors>7{\noindent\authsize\@authorviii\par}\vskip 4pt
     {\noindent\affilsize\@affiliationviii\par}\fi
   \par}
   \vskip 1.5em
 {\large \par}
 \par

\vspace*{26\baselineskip}
{\noindent\ignorespaces
\oupsize
CLARENDON\nsp PRESS\llbul OXFORD
\\ [2mm]
\number\year

}
\@thanks
\null
\end{center}
\end{minipage}
\end{center}
\end{minipage}
\clearpage
\thispagestyle{empty}
\cleardoublepage
\end{titlepage}%
\let\thanks\relax
\gdef\@thanks{}\let\maketitle\relax}

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


\def\preface{
    \clearpage\thispagestyle{empty}\cleardoublepage
    \thispagestyle{empty}
    \chapter*{Preface}
    \chaptermark{Preface}
}

\def\acknowledgements{
   \clearpage
   \thispagestyle{empty}
    \chapter*{Acknowledgements}
    \chaptermark{Acknowledgements}
}

\def\dedication#1{
    \clearpage\thispagestyle{empty}
    \vspace*{0.2\textheight}
    \begin{center}
    {\it#1}
    \end{center}
    \clearpage
}

\def\maintext{
   \clearpage
   \thispagestyle{empty}
   \pagenumbering{arabic}
   \cleardoublepage
}

% *******************************
% New theorem-like environments *
% *******************************
\def\ex@mple{example}
\def\ex@rcise{exercise}
\def\theoremfont{\ifx\@currenvir\ex@mple
    \def\@thmfont{\rm}\else
    \ifx\@currenvir\ex@rcise
    \def\@thmfont{\rm}\else
    \def\@thmfont{\em}\fi\fi}
\@addtoreset{definition}{chapter}
\newtheorem{definition}{Definition}[chapter]
\newtheorem{theorem}[definition]{Theorem}
\newtheorem{lemma}[definition]{Lemma}
%\newtheorem{example}[definition]{Example}
%\newtheorem{examples}[definition]{Examples}
\newtheorem{exercise}{Exercise}[chapter]
\newtheorem{proposition}[definition]{Proposition}
\newtheorem{corollary}[definition]{Corollary}
\def\@begintheorem#1#2{\theoremfont \trivlist
    \item[\hskip \labelsep{\bf #1\ #2}]\@thmfont}
\def\@opargbegintheorem#1#2#3{\theoremfont \trivlist
    \item[\hskip \labelsep{\bf #1\ #2.\ (#3)}]\@thmfont}
\def\endmark{\hskip 2em$\Box$\par}
\def\proof{\trivlist \item[\hskip \labelsep{\bf Proof\ }]}
\def\endproof{\null\hfill\endmark\endtrivlist}
\def\followon#1{\trivlist \item[\hskip \labelsep{\bf #1\ }]}
\def\endfollowon{\endtrivlist}

% ******************************************************************
% Add section lists at start of chapters
% ******************************************************************
\newcounter{wideitem}
\setcounter{wideitem}{0}
\def\wideitem#1{\setcounter{wideitem}{1}\def\@wideitem{#1}}
\def\wideitemize{\ifnum \@itemdepth >4 \@toodeep\else \advance\@itemdepth \@ne
  \edef\@itemitem{labelitem\romannumeral\the\@itemdepth}%
  \list{\csname\@itemitem\endcsname}{
    \ifnum\thewideitem=0
      \settowidth\labelwidth{\thinspace\csname\@itemitem\endcsname~}
    \else
      \settowidth\labelwidth{\thinspace\@wideitem~}
    \fi
    \leftmargin\labelwidth
    \itemsep 3pt plus 0.5pt
    %\itemsep 3.5pt
    \parsep0pt
    \def\makelabel##1{\hss\llap{##1}}}\fi}
\let\endwideitemize\endlist\setcounter{wideitem}{0}

\newcounter{secitem}
\newcounter{chapterall}

\newenvironment{sectionlist}{%
\setcounter{secitem}{1}
\wideitem{{\bf \thechapter.9}}%
\begin{wideitemize}
}
{\end{wideitemize}}
\def\secitem{\@ifstar\@ssecitem\@secitem}
\def\@secitem#1#2#3#4{\ifnum#1=\c@chapterall\item[\thinspace{\bf #2}] {\bf #3\hfill\ #4}\par\refstepcounter{secitem}\fi}
\def\@ssecitem#1#2#3#4{\ifnum#1=\c@chapterall\item[]\hspace*{-1.05\labelwidth}{\bf #3\hfill\ #4}\par\refstepcounter{secitem}\fi}
%\def\sectionitem#1{\item[{\bf \thechapter.1}] {\bf #1}}

\def\listofsections#1{%
    \notes*{
\setcounter{secitem}{1}
\wideitem{{\bf \thechapter.#1}}%
\begin{wideitemize}%
%\@starttoc{sec}
\@input{\jobname.sec}
\def\@noitemerr
{\@latex@warning{Empty `sectionlist' environment}}
\end{wideitemize}
    }
}
  
\def\enddocument{%
   \if@filesw%
     \expandafter\newwrite\csname tf@sec\endcsname%
     \immediate\openout \csname tf@sec\endcsname \jobname.sec\relax%
   \fi%
   \let\AtEndDocument\@firstofone
   \@enddocumenthook
   \@checkend{document}%
   \clearpage
   \begingroup
     \if@filesw
       \immediate\closeout\@mainaux
       \let\@setckpt\@gobbletwo
       \let\@newl@bel\@testdef
       \@tempswafalse
       \makeatletter \input\jobname.aux
     \fi
     \@dofilelist
     \ifdim \font@submax >\fontsubfuzz\relax
       \@font@warning{Size substitutions with differences\MessageBreak
                  up to \font@submax\space have occurred.\@gobbletwo}%
     \fi
     \@defaultsubs
     \@refundefined
     \if@filesw
       \ifx \@multiplelabels \relax
         \if@tempswa
           \@latex@warning@no@line{Label(s) may have changed.
               Rerun to get cross-references right}%
         \fi
       \else
         \@multiplelabels
       \fi
     \fi
   \endgroup
   \deadcycles\z@\@@end}
   
\def\@startsection#1#2#3#4#5#6{%
  \if@noskipsec \leavevmode \fi
  \par
  \@tempskipa #4\relax
  \@afterindenttrue
  \ifdim \@tempskipa <\z@
    \@tempskipa -\@tempskipa \@afterindentfalse
  \fi
  \if@nobreak
    \everypar{}%
  \else
    \addpenalty\@secpenalty\addvspace\@tempskipa
  \fi
  \@ifstar
    {\@ssect{#2}{#3}{#4}{#5}{#6}}%
    {\@dblarg{\@sect{#1}{#2}{#3}{#4}{#5}{#6}}}}
  
\def\@sect#1#2#3#4#5#6[#7]#8{%
  \ifnum #2>\c@secnumdepth
    \let\@svsec\@empty
  \else
    \refstepcounter{#1}%
    \protected@edef\@svsec{\@seccntformat{#1}\relax}%
  \fi
  \@tempskipa #5\relax
  \ifdim \@tempskipa>\z@
    \begingroup
      #6{%
        \@hangfrom{\hskip #3\relax\@svsec}%
          \interlinepenalty \@M #8\@@par}%
    \endgroup
    \csname #1mark\endcsname{#7}%
    \addcontentsline{toc}{#1}{%
      \ifnum #2>\c@secnumdepth \else
        \protect\numberline{\csname the#1\endcsname}%
      \fi
      #8}%
      \ifnum #2>1 \else
          \addtocontents{sec}{\protect\secitem{\@arabic\c@chapterall}{\thesection}{#8}{\thepage}}%
      \fi
      %
  \else
    \def\@svsechd{%
      #6{\hskip #3\relax
      \@svsec #8}%
      \csname #1mark\endcsname{#7}%
      \addcontentsline{toc}{#1}{%
        \ifnum #2>\c@secnumdepth \else
          \protect\numberline{\csname the#1\endcsname}%
        \fi
      #8}%
        \ifnum #2>1 \else
            \addtocontents{sec}{\protect\secitem{\@arabic\c@chapterall}{\thesection}{\csname the#1\endcsname}{#8}{\thepage}}%
        \fi
        }%
  \fi
  \@xsect{#5}}

\def\@ssect#1#2#3#4#5#6{%
  \@tempskipa #4\relax
  \ifdim \@tempskipa>\z@
    \begingroup
      #5{%
        \@hangfrom{\hskip #2}%
          \interlinepenalty \@M #6\@@par}%
    \endgroup
  \else
    \def\@svsechd{#5{\hskip #2\relax #6}}%
  \fi
  %\typeout{field #1}
  \ifnum #1>1 \else
          \addtocontents{sec}{\protect\secitem*{\@arabic\c@chapterall}{}{#6}{\thepage}}%
     \fi
  \@xsect{#4}}

% *******************************************************************************
%     CITE.STY -- compress numerical citations.
%     See also OVERCITE.STY.
%
%     Copyright (C) 1989,1990 by Donald Arseneau
%     These macros may be freely transmitted, reproduced, or modified for
%     non-commercial purposes provided that this notice is left intact.
%     
%     Instructions follow \endinput.
%  ------------------------------------
%
%  Pull out the code that writes the aux file citation and formats 
%  the number.  \citen can be used by itself to give citation numbers 
%  without the other formatting; e.g., "See also ref.~\citen{junk}."
%
\def\citen#1{%
\if@filesw \immediate \write \@auxout {\string \citation {#1}}\fi 
\@tempcntb\m@ne \let\@h@ld\relax \def\@citea{}%
\@for \@citeb:=#1\do {%
  \@ifundefined {b@\@citeb}%
    {\@h@ld\@citea\@tempcntb\m@ne{\bf ?}%
    \@warning {Citation `\@citeb ' on page \thepage \space undefined}}%
% else, defined
    {\@tempcnta\@tempcntb \advance\@tempcnta\@ne
    \setbox\z@\hbox\bgroup % check if citation is a number:
    \ifnum0<0\csname b@\@citeb \endcsname \relax
       \egroup \@tempcntb\number\csname b@\@citeb \endcsname \relax
       \else \egroup \@tempcntb\m@ne \fi
    \ifnum\@tempcnta=\@tempcntb % Number follows previous--hold on to it
       \ifx\@h@ld\relax % first pair of successives
          \edef \@h@ld{\@citea\csname b@\@citeb\endcsname}% 
       \else % compressible list of successives
%         % use \hbox to avoid easy \exhyphenpenalty breaks 
          \edef\@h@ld{\hbox{--}\penalty\@highpenalty
            \csname b@\@citeb\endcsname}%
       \fi
    \else   %  non-successor--dump what's held and do this one
       \@h@ld\@citea\csname b@\@citeb \endcsname 
       \let\@h@ld\relax
    \fi}%
%%    To put space after the comma, use:
 \def\@citea{,\penalty\@highpenalty\hskip.13em plus.1em minus.1em}%
%%    For no space after comma, use:
%% \def\@citea{,\penalty\@highpenalty}% 
%%
}\@h@ld}
% 
%     Replacement for \@citex:
% 
\def\@citex[#1]#2{\@cite{\citen{#2}}{#1}}%
%
%  Replacement for \@cite 
%
\def\@cite#1#2{\leavevmode\unskip
  \ifnum\lastpenalty=\z@\penalty\@highpenalty\fi% highpenalty before
  \ [{\multiply\@highpenalty 3 #1%             % triple-highpenalties within
      \if@tempswa,\penalty\@highpenalty\ #2\fi % and before note.
    }]\spacefactor\@m}
    
% *******************************************************************************


% *******************************************************************************
% MULTIPLE INDEX COMMANDS
% *******************************************************************************
\DeclareOption{multipleindex}{%
% indexes document style option for producing multiple indexes
% for use with the modified bbok style, CHbook.sty
% Written by F.W. Long, Version 1.1, 12 August 1991.
%
% Modified by F.W. Long, Version 1.1a, 29 August 1991
% to get the index heading correctly spaced.
%
% Modified by F.W. Long, Version 1.1b, 31 August 1991
% to remove the abbreviation \ix (which should be in the document, not here).
%
% Modified \makeindex and \index commands to allow multiple indexes
% in both cases the first parameter is the index name.
% They now work more like \@starttoc and \addcontentsline.
% \index is no longer defined inside \makeindex but determines
% whether the appropriate file is defined before writing to it.
\def\makeindex#1{\begingroup
  \makeatletter
  \if@filesw \expandafter\newwrite\csname #1@idxfile\endcsname
  \expandafter\immediate\openout \csname #1@idxfile\endcsname #1.idx\relax
  \typeout{Writing index file #1.idx }\fi \endgroup}
% 
\def\index#1{\@bsphack\begingroup
               \def\protect##1{\string##1\space}\@sanitize
               \@wrindex{#1}}
%
% \@wrindex now checks that the appropriate file is defined.
\def\@wrindex#1#2{\let\thepage\relax
   \xdef\@gtempa{\@ifundefined{#1@idxfile}{}{\expandafter
      \write\csname #1@idxfile\endcsname{\string
      \indexentry{#2}{\thepage}}}}\endgroup\@gtempa
   \if@nobreak \ifvmode\nobreak\fi\fi\@esphack}
%
% Modified \printindex command to allow multiple indexes.
% This now takes over much of the work of \theindex.
% Again, the first parameter is the index name.
% The second parameter is the index title (as printed).
\def\printindex#1#2{\@restonecoltrue\if@twocolumn\@restonecolfalse\fi
    \columnseprule \z@
    \columnsep 35pt
    \chapter*{#2}
    \begin{multicols}{2}
    \addcontentsline{toc}{chapter}{#2}
    \chaptermark{#2}
    \@input{#1.ind}
    \end{multicols}}
%
% The following index commands are taken from book.sty.
% \theindex is modified to not start a chapter.
%
\def\theindex{\@restonecoltrue\if@twocolumn\@restonecolfalse\fi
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
    \hbox to\full@width{%
     \process@cols\mult@gfirstbox{\box\count@
       \hss{\normalcolor\vrule\@width\columnseprule}\hss}%
     \box\mult@rightbox
      \rlap{\phantom p}%
    }%
}
    \def\@evenhead{\small\thepage\hspace*{8pt}\itshape \leftmark\hfill}%
    \columnseprule \z@
\evenpageskip\marginparwidth%
\addtolength\evenpageskip{\marginparsep}%
\exerwidth\textwidth%
\addtolength\exerwidth{\evenpageskip}%
\textwidth 39pc%
\linewidth\exerwidth%
\evensidemargin -18pt%
\oddsidemargin -18pt%
\columnsep 3pt%
\marginparwidth 2in%
\marginparsep 1pc%
\marginparpush  5\p@%
    \begin{multicols}{3}
    \thispagestyle{empty}
    \addcontentsline{toc}{chapter}{Index}
    \@mkboth{{Index}}{{Index}}\parindent\z@
    \parskip\z@ plus .3pt\relax\let\item\idxitem\footnotesize}
%\def\theindex{\parindent\z@
% \parskip\z@ plus .3pt\relax\let\item\idxitem\footnotesize}
%\def\indexentry#1#2{\par\hangindent 40pt #1\quad #2}
%\def\subindexentry#1#2{\par\hangindent 40pt \hspace*{1em}#1\quad #2}
%\def\subsubindexentry#1#2{\par\hangindent 40pt \hspace*{2em}#1\quad #2}
%\def\idxitem{\par\raggedright\hangindent 40pt}
%\def\subitem{\par\raggedright\hangindent 40pt \hspace*{1em}}
%\def\subsubitem{\par\raggedright\hangindent 40pt \hspace*{2em}}
%\def\endtheindex{\if@restonecol\onecolumn\else\clearpage\fi}
%\def\indexspace{\par \vskip 10pt plus 5pt minus 3pt\relax}
}
\@options
\relax
% *******************************************************************************
% END MULTIPLE INDEX COMMANDS
% *******************************************************************************

% Chapter abstract bulleted list
\def\chapabstract#1{
\par\smallskip\noindent\fcolorbox{gray}{gray}{\parbox{0.977\textwidth}{%
\wideitem{~~$\bullet$}\begin{wideitemize}#1\end{wideitemize}}%
}%
\par\medskip\@afterheading
}
\def\abstitem#1{\item[$\bullet$]#1}

% Chapter summary bulleted list
\def\chapsummary#1{
\section*{Chapter summary}
\noindent\fcolorbox{gray}{gray}{\parbox{0.977\textwidth}{%
\wideitem{~~$\bullet$}\begin{wideitemize}#1\end{wideitemize}}%
}%
\par\medskip\@afterheading
}
\def\summitem#1{\item[$\bullet$]#1}
