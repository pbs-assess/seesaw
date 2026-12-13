#!/usr/bin/env bash
# Push the code and raw data needed to run the analysis from this repo to the server.
# One-way: here -> server. Nothing is deleted on the server, and data-generated/
# and logs/ are never touched. Use -n for a dry run.
set -euo pipefail
cd "$(dirname "$0")"

remote="anderson@hake"
remote_dir="/home/anderson/src/seesaw"

opts=(-avhP -e "ssh -c aes128-gcm@openssh.com -o Compression=no")

rsync "${opts[@]}" "$@" analysis/ "$remote:$remote_dir/analysis/"
rsync "${opts[@]}" "$@" data-raw/ "$remote:$remote_dir/data-raw/"
rsync "${opts[@]}" "$@" run-all.sh install-sdmtmb.R seesaw.Rproj "$remote:$remote_dir/"
