#!/bin/bash
# Sequential Blender clip renders (one at a time). Usage: render_clips.sh name:dir:style ...
cd ~/motor-design
for spec in "$@"; do
  IFS=: read name dir style frames <<< "$spec"; frames=${frames:-180}
  out=04_videos/clips/$name
  if [ -f "$out/f_$(printf %04d $frames).jpg" ]; then echo "skip $name"; continue; fi
  start=$(date +%s)
  /Applications/Blender.app/Contents/MacOS/Blender --background --python 04_videos/blender_clip.py -- \
     --dir $dir --style $style --frames $frames --samples 16 --out $out > 04_videos/clips/$name.log 2>&1
  echo "$name done in $(( $(date +%s) - start )) s, $(ls $out | wc -l) frames"
done
