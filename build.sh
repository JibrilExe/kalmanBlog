#!/bin/sh
# Builds index.html from blog.md. Run again after editing blog.md.
# Needs pandoc (https://pandoc.org).
cd "$(dirname "$0")"
pandoc blog.md \
  --from gfm+tex_math_dollars \
  --to html5 \
  --standalone \
  --template template.html \
  --katex=https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/ \
  --syntax-highlighting=tango \
  --metadata pagetitle="Kalman Filter Altimeter for Rockets" \
  --output index.html
