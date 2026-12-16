.PHONY: main main-noappendix diff presentation meeting pkg-doc pkg-check clean clean-all

# commit compared against by make diff, by default the version Held read ("Before Leo's comments")
OLD ?= 8dfe6022abf27d6e7574f224e8362432e520e440

# paper with the appendices: paper/main.pdf
main:
	cd paper && Rscript -e 'knitr::knit("main.Rnw")' && latexmk -pdf main.tex

# paper without the appendices: paper/main_noappendix.pdf
# \noappendix is defined on the command line and skips the appendix block of main.Rnw.
main-noappendix:
	cd paper && Rscript -e 'knitr::knit("main.Rnw")' && latexmk -pdf -jobname=main_noappendix -pdflatex='pdflatex %O "\def\noappendix{}\input{%S}"' main.tex

# changes since the commit OLD, additions in blue, deletions in red: paper/diff.pdf
# The old paper is taken from git into paper/diff_build/, both versions are knitted, and latexdiff compares them.
diff:
	rm -rf paper/diff_build && mkdir paper/diff_build
	git archive $(OLD) | tar -x -C paper/diff_build
	cd paper/diff_build/paper && Rscript -e 'knitr::knit("main.Rnw")'
	cd paper && Rscript -e 'knitr::knit("main.Rnw")'
	latexdiff paper/diff_build/paper/main.tex paper/main.tex > paper/diff.tex
	cd paper && latexmk -pdf diff.tex

# meeting deck: slides/held_meeting_short.pdf (bibliography: paper/references.bib)
presentation:
	cd slides && latexmk -pdf -interaction=nonstopmode held_meeting_short.tex

# deck for the meeting with Kopp-Schneider and Weru: slides/kopp_schneider_meeting.pdf (figures from paper/figure, run make main first)
meeting:
	cd slides && latexmk -pdf -interaction=nonstopmode kopp_schneider_meeting.tex

# regenerate NAMESPACE and man/ of the package from the roxygen comments
pkg-doc:
	Rscript -e 'devtools::document("pkg")'

# full R CMD check of the package, including the \donttest examples (takes a few minutes)
pkg-check:
	Rscript -e 'devtools::check("pkg", document = FALSE, args = "--run-donttest")'

# remove auxiliary files, keep the PDFs
clean:
	-cd paper && latexmk -c main.tex
	-cd paper && latexmk -c -jobname=main_noappendix main.tex
	cd paper && rm -f appendix.aux main.bbl main_noappendix.bbl main-concordance.tex main.synctex.gz main_noappendix.synctex.gz main.tex
	-cd paper && latexmk -c diff.tex
	cd paper && rm -rf diff.tex diff.bbl diff_build
	cd slides && latexmk -c held_meeting_short.tex
	cd slides && rm -f held_meeting_short.nav held_meeting_short.snm held_meeting_short.toc held_meeting_short.run.xml held_meeting_short.bbl held_meeting_short.bcf
	cd slides && latexmk -c kopp_schneider_meeting.tex
	cd slides && rm -f held_meeting_short.synctex.gz kopp_schneider_meeting.synctex.gz held_meeting_short.vrb kopp_schneider_meeting.vrb
	cd slides && rm -f kopp_schneider_meeting.nav kopp_schneider_meeting.snm kopp_schneider_meeting.toc kopp_schneider_meeting.run.xml kopp_schneider_meeting.bbl kopp_schneider_meeting.bcf

# clean, and also remove the PDFs of the paper and of the decks and the figures knitr made in paper/figure
clean-all: clean
	rm -f paper/main.pdf paper/main_noappendix.pdf paper/diff.pdf slides/held_meeting_short.pdf slides/kopp_schneider_meeting.pdf
	rm -rf paper/figure
