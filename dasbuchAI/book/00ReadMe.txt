ChaosBook.org/book/00ReadMe.txt
$Author: predrag $ $Date: 2024-10-02 13:55:34 -0400 (Wed, 02 Oct 2024) $
----------------------------------------------------------------------

book/
    pdflatex book; biber book      produces book.pdf
    pdflatex bookBiber.tex *.pdf with chapter hyperlinked bibTex
    OUPbook.tex    produces Oxford U format (need updating...)
    inputs/        macros
    chapter/       LaTeX source files
    Problems/      LaTeX source files
    Solutions/     LaTeX source files
    SoluSrc/
    figs/          pdf/png/jpg figures (used by pdflatex book)
    Fig/           eps/ps/ai figures (used by latex book, OUPbook)
    FigSrc/        source programs for figures
    bin/           linux macros
bibtex/ChaosBook.bib    the one and only bibliography
blog/
    - pdflatex DBblog.tex material still to incorporate
    - compiles the solutions
    refs/          temporary refs*.tex for conversion to bibTeX
    homework/      course homework templates
QMlectures/
SOOC/

WWW/               homepages (separate svn repo)
                   upload to ChaosBook.org

----------------------------------------------------------------------
Predrag  X1ThinkPad MiKTex installs               2024-08-01
bad news: breaks hyperlinks to Remark, Question, Example 
          environments in book/inputs/layout.tex,
so ChaosBook.pdf has to be generated on a linux machine.

good news: No need to Adobe compress book.pdf, 
Linux compile is smaller than Adobe compressed windows compile :)

----------------------------------------------------------------------
Predrag  X1ThinkPad manual installs               2024-05-27
needed MiKTex Console; package https://ctan.org/pkg/midnight 
    do not know why. Debugged by
C:\Users\pc77\AppData\Local\MiKTeX\miktex\log\pdflatex.log  bottom

DasBuch.cls needed latexsym, in package latex-base-dev
            multicol was already in package latex-tools

----------------------------------------------------------------------
Predrag                                                 2017-09-26
biber-ization of ChaosBook.org
    [x] bookBiber.tex produces chapter bibliographies
    [ ] remember to (on linux)
        > svn mv chapter/ref*.tex refs/
    [x] resolved malformating of URL's by moving to pdflatex
    [x] moved book2pdf.tex to book/OldNotes/book2pdf.tex
        [was used to generate online *.pdf chapters]
    [x] moved 2CB.tex to book/OldNotes/2CB.tex
        [was used to generate initial *.bbl, to generate *.bib's]
    [x] moved bookBibTex.tex  to book/OldNotes/bookBibTex.tex
        [early attempt, abandoned in 2015]

----------------------------------------------------------------------

on XPwindows
	public OUP version:
	copy book/inputs/OUPpublic.tex to book/inputs/OUPtype.tex
	copy book/OUPbook.pdf to WWW/chapters/OUPbook.pdf
	boyscout editing version:
	copy book/inputs/privateType.tex to book/inputs/bookType.tex
	copy book/book.pdf to WWW/boyscouts/chapters/ChaosBook.pdf

----------------------------------------------------------------------

For OUP copyrights dept:

fine-grained contributors list, based on
	chapters/contributors.txt
and searches within
	chapters/*.txt
started  in
	notes/OUPress/ContribsList.txt

for adobe destiller:
	use notes/pdf/Tex\ Optimized.jobsettings

for installing mathfont:
	see repository dasgroup/book/00Acrobat.txt

----------------------------------------------------------------------------

dedication.tex
	Wintgen, Paladin, Lorenz, Fujisaka?,
	whoever else currently dead?

------------------------------------------------ Predrag 2015-01-22

to generate single hyperlinked chapters for the online courses,
read comments in:
	book\book2pdf.tex

----------------------------------------------------------------------------

two half-assed scripts to generate updated entries for WWW/paper.shtml:
	book\bin\chap2htmlList.sh  chap2html.sh
