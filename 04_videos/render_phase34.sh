#!/bin/bash
cd ~/motor-design
for d in designs/s1 designs/s2 designs/s3 sketch_r4/srm; do
  /Applications/Blender.app/Contents/MacOS/Blender --background --python 03_cad_renders/render_blender.py -- --dir $d > /dev/null 2>&1
  echo "renders $d: $(ls 03_cad_renders/$d/renders | tr '\n' ' ')"
done
04_videos/render_clips.sh s3_cut:designs/s3:cut:240 s3_xray:designs/s3:xray:180 r4_cut:sketch_r4/srm:cut:240 r4_xray:sketch_r4/srm:xray:180
echo "phase34 renders done $(date)"
