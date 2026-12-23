# Rebuild the preprint

The source loads the [official JMLR style](https://github.com/JmlrOrg/jmlr-style-file/blob/f413f638b407af76074813f8f88a82a7a5a81e9d/jmlr2e.sty) with its preprint option. This is an independent manuscript. The style does not imply submission, acceptance or endorsement.

Use the unmodified [jmlr2e.sty](https://raw.githubusercontent.com/JmlrOrg/jmlr-style-file/f413f638b407af76074813f8f88a82a7a5a81e9d/jmlr2e.sty) in the same directory as the main source. The repository omits the style file. The first command after dependency installation downloads and verifies it if absent. A manual download from the same URL works offline after transfer. Preserve LF line endings. Its SHA-256 is `a430a875d561235951800e4e21d2631e18ddf0b369646ec276f43ea5080f27c3`. The upstream file retains its own notices. The MIT terms in STYLE-LICENSE apply to the local helper scripts and blank starter only.

The tested engine is Tectonic 0.17.0+20260731. Install Tectonic on PATH and use Python 3.11 or newer. In the manuscript directory run the following commands.

~~~sh
python -m pip install -r requirements.txt
python -B build.py paper.tex --fetch-style
python -B check_pdf.py paper.pdf
~~~

Tectonic fetches missing TeX components on first use. Run `python -B build.py paper.tex --cached` to use a populated cache offline. The script puts intermediate files in a fresh, automatically disposed build directory. A failed build does not replace the previous PDF. Check any TeX warnings and inspect each page, especially wide equations, proofs, figures, citations and page breaks. The checker tests common PDF problems and cannot validate the mathematics or all visible text.

The public build uses the supplied frontier.pdf. To regenerate the vector graphic first, install ReportLab 4.4.9 and run `python -B figure.py`. Its chart labels use the Vera and Vera Bold fonts from ReportLab. The plot inputs and all 301 curve points are unchanged from v1.0.

The build helper defaults SOURCE_DATE_EPOCH to 1797984000 for a stable date when rebuilding from a ZIP file. An explicit environment setting takes precedence. The helper adds the optional verified style download to the AI4Math 2.0 starter. Different TeX resources or platforms can change PDF bytes. Verify the downloaded bundle with `python -B verify.py` before regenerating files. The check of paper data rows uses the current LaTeX source as well as the historical paper.typ.
