#!/usr/bin/env python3
"""Make a stand-in panel for benches/panel.sh: 1 kb of CHM13 every 60 kb,
about 51 Mbp in 51,921 windows, like the stretches around variants that a
pangenome genotyper such as PanGenie counts read k-mers in.

    python3 benches/make_panel.py data/pangenome/chm13v2.0_maskedY_rCRS.fa.gz target/panel/panel.fa

The reference is CHM13 v2.0 as the Human Pangenome Reference Consortium
publishes it (980 MB):
https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/chm13v2.0_maskedY_rCRS.fa.gz
"""
import gzip
import sys

WINDOW, STEP = 1000, 60_000


def chromosomes(path):
    name, parts = None, []
    with gzip.open(path, "rt") as lines:
        for line in lines:
            if line.startswith(">"):
                if name:
                    yield name, "".join(parts)
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name:
        yield name, "".join(parts)


def main():
    reference, output = sys.argv[1], sys.argv[2]
    with open(output, "w") as out:
        for name, sequence in chromosomes(reference):
            for start in range(0, len(sequence) - WINDOW, STEP):
                window = sequence[start:start + WINDOW].upper()
                if "N" not in window:
                    out.write(f">{name}_{start}\n{window}\n")


if __name__ == "__main__":
    main()
