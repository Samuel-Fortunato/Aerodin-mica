# Compile using XeLaTeX
$pdf_mode = 5;

# XeLaTeX options
$xelatex = 'xelatex -synctex=1 -interaction=nonstopmode -file-line-error -halt-on-error %O %S';

# Keep generated files out of the source directory
$out_dir = 'build';
$aux_dir = 'build';

$out2_dir = '.';
@out2_exts = ('pdf');

# Main document
@default_files = ('main.tex');
