#!/bin/bash
set -eu
cd "$(dirname "$0")"
py=${PYTHON:-python3}
$py music.py
g++ -std=c++17 -O3 -shared -fPIC sphere.cpp -o sphere.so
for L in TR EN; do
 mkdir -p "$L"
 cp sphere.so "$L/"
 (cd "$L"
 for i in {0..11}; do echo "file 'part$i.mp4'";done > files.txt
 LANG92="$L" $py ../film.py render >render.log
 ffmpeg -nostdin -y -v error -f concat -safe 0 -i files.txt -i ../score92.wav -map 0:v:0 -map 1:a:0 -c:v copy -c:a aac -b:a 192k -ar 48000 -t 30 -movflags +faststart -metadata title="TH-000 92 $L" -metadata artist="Tolga Hakani" "../H92_Ozet_$L.mp4"
 )
done
