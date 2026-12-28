export RUST_LOG=info

RAW=$1
OUTFILE=$2

cargo b --example mzconvert

msconvert --mzML $RAW -o- | cargo r --example mzconvert - $OUTFILE 2> log.txt