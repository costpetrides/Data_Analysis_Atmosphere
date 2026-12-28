Assignment 2 – Exercise 1
Overleaf: upload the ZIP as a new project, select main.tex and pdfLaTeX
(Menu > Compiler). The figures are already generated. No Python or shell
escape is needed to compile on Overleaf.
To reproduce the figures locally:
    pip install numpy pandas matplotlib
    python analysis.py
The two original CSVs are unchanged. All plots are vector PDFs.

The Likovrisi FFT uses all 8616 original observations in row order, without gap filling.
The calendar-indexed series with gaps is used only for the time-series plot.
