#!/bin/sh
# Written for solidcorex. Apache-2.0.
set -eu
cd "$(dirname "$0")"
out=${1:-results}
mkdir -p "$out/inputs"
cargo build --release --locked --bins --examples
SAVE_OUT="$out/inputs" cargo run --quiet --release --locked -- export > "$out/inputs.tsv"
for route in ordinary shared fresh preview; do
    mkdir -p "$out/$route"
    SAVE_OUT="$out/$route" cargo run --quiet --release --locked -- "$route" > "$out/$route.tsv"
done
python3 summarize.py "$out"/ordinary.tsv "$out"/shared.tsv "$out"/fresh.tsv "$out"/preview.tsv
for part in b-end-rat b-end-cubic b-end-rat-256; do
    for op in Round Chamfer; do
        for size in 0.25 0.30; do
            name="$part-$op-$size.scxb"
            echo "$name"
            cmp "$out/ordinary/$name" "$out/shared/$name"
            cmp "$out/fresh/$name" "$out/preview/$name"
            cargo run --quiet --release --locked --example distance -- "$out/inputs/$part.scxb" \
                "$out/ordinary/$name" "$out/preview/$name" 80 7
        done
    done
done > "$out/distance.txt"
