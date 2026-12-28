set -e
cd "$(dirname "$0")"
mkdir -p tmp/pdfs
xelatex -halt-on-error -interaction=nonstopmode -output-directory=tmp/pdfs Erdos478_102_185.tex >tmp/pdfs/compile.log || { tail -24 tmp/pdfs/compile.log;exit 1; }
grep -E 'Overfull|Missing character|Underfull|Output written' tmp/pdfs/compile.log || true
