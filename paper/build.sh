#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

# 两遍编译，确保目录/交叉引用稳定
latexmk -xelatex -interaction=nonstopmode main.tex
latexmk -xelatex -interaction=nonstopmode main.tex

# 保留 PDF，清理中间文件
latexmk -c >/dev/null 2>&1 || true

echo "Built: $(pwd)/main.pdf"
