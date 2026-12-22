ChaosBook.org/dasbuch/00ReadMe.txt
$Author: predrag $ $Date: 2007-04-23 21:43:07 -0400 (Mon, 23 Apr 2007)
----------------------------------------------------------------------

					12 may 2007, 25 jan 2014, 22 dec 2026
GITHUB REPOSITORY
-----------------

	reducesymm/dasbuchAI/
Gábor Vattay project of AI cleanup of ChaosBook
	cd reducesymm/dasbuchAI/book/
	pdflatex book; biber book; makeindex book
Test chapter VanVleck.tex					22 dec 2026
	Chapter 44 Semiclassical evolution

SUBVERSION REPOSITORIES
-----------------------

subversion repository is set up is such a way that number of directories
are their own svn repositories, and have to be svn updated separately:

home directory of ~dasbuch/		svn://zero.physics.gatech.edu/dasbuch

contains source files:
	2/
	book/
	   book.tex	   ChaosBook master file
       inputs/
	   chapter/
	   Examples/
	   Problems/
	   Solutions/
	   SoluSrc/	   staging ground for solutions
	   FigSrc/		staging ground for figures
	   figs/		non-eps figs (for pdflatex)
	   bibtex/
	   Fig/ 		eps figs (for latex)
       version15/
    elements/
       Cvitanovic25.tex  ChaosBook light master file
	QMlectures/
       lectQM.tex   field theory notes master file
	tex/
	blog/			all discussions
	   DBblog.tex	ChaosBook blog master file
	   Solutions/	staging ground for solutions
	SOOC/			grading scripts, etc.
    	videos/		raw videos, editing
           Camtasia_Studio/    video projects (largely not in svn)
               camproj/        Camtasia projects (small ones in svn)
        [big files are inserted into
         svn commited directories, but big files are not in svn]
    light.physics.gatech.edu:/usr/local/home/dasbuch/
    wild.physics.gatech.edu:/usr/local/home/dasbuch/
        [and backed up in:]
    black WD My Passport 1TB drive: /dasbuch/videos/

these are separate repositories:
	talks/			    svn://zero.physics.gatech.edu/talks
	bin/			    svn://zero.physics.gatech.edu/bin

homepages:
	WWW/			    svn://zero.physics.gatech.edu/ChaosBook
	WWW/course0/		    svn://zero.physics.gatech.edu/PHYS-4267-21
	WWW/course1/		    svn://zero.physics.gatech.edu/PHYS-7224-15
	WWW/course2/		    svn://zero.physics.gatech.edu/PHYS-6124-20
	WWW/tutorials/		    svn://zero.physics.gatech.edu/tutorials
	WWW/extras/KSEproject/	svn://zero.physics.gatech.edu/KSEproject
	WWW/projects/
             Basu/		    svn://zero.physics.gatech.edu/basu
		     Joh/				  joh
		     Elton/				  elton
		     Kasivajhula/			  Kasivajhula
		     Newman/				  newman
		     Kohler/				  kohler
		     Spieker/				  spieker

----------------------------------------------------------------------

LOGING IN
---------
								05 dec 2025
	from an administrator account:
> sudo su dasbuch
> whoami
> cd ~dasbuch
	homepages, svn repo home directory:
> cd /export/webpages/dasgroup/public_html 





EDITING HOMEPAGES
-----------------
								12 may 2007?
	user: boyscout 	det(1-zL)

----------------------------------------------------------------------------
                        Aug 12 2013

----------------------------------------------------------------------------

						Jun  5 2005
on zero, alf:
mv talks/figs/flameFlut* tmp

						Feb 17 2003
for the problem set:
fundamental domain is sketched in fig 9.3, section 9.2.1

prefaceQM.tex
