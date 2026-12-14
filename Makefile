# All targets run from the directory containing this Makefile.
PAPER = Kronecker_Saturation
LATEX = pdflatex -interaction=nonstopmode -halt-on-error -file-line-error
GAP = gap

.PHONY: paper check serial face weights

paper:
	$(LATEX) $(PAPER).tex
	biber $(PAPER)
	$(LATEX) $(PAPER).tex
	$(LATEX) $(PAPER).tex

check:
	cd verification && $(GAP) -q -A -T -x 2048 run-hap.g < /dev/null > result.txt
	cd verification && diff -u expected.txt result.txt

serial:
	cd verification && $(GAP) -q -A -T -x 2048 check_S72.g < /dev/null > result.txt
	cd verification && diff -u expected.txt result.txt

face:
	cd verification && $(GAP) -q -A -T -x 2048 face72.g < /dev/null

weights:
	cd verification && python3 weights72.py
