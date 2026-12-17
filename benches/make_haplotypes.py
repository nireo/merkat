#!/usr/bin/env python3
"""Make the haplotypes of a phased VCF for benches/matrix.sh, as FASTA files
of one sequence each: those of its first samples, two of each. Only variants at
the top level of a pangenome graph (LV=0, as vg deconstruct marks them) are
applied, and of those that overlap the first.

    python3 benches/make_haplotypes.py data/tier1/chm13-chr22.fa \\
        data/tier1/panel-chr22.vcf target/matrix/haplotypes 32
"""
import os
import sys


def main():
    reference, variants, output, samples = sys.argv[1:4] + [int(sys.argv[4])]
    with open(reference) as lines:
        bases = "".join(line.strip() for line in lines if line[0] != ">").upper()
    parts = [[] for _ in range(2 * samples)]
    ends = [0] * (2 * samples)
    with open(variants) as lines:
        for line in lines:
            if line[0] == "#":
                continue
            fields = line.rstrip("\n").split("\t")
            if "LV=0" not in fields[7]:
                continue
            start = int(fields[1]) - 1
            alleles = [fields[3]] + fields[4].split(",")
            for sample in range(samples):
                genotype = fields[9 + sample].replace("/", "|").split("|")
                for copy, allele in enumerate((genotype * 2)[:2]):
                    index = 2 * sample + copy
                    if allele in ".0" or ends[index] > start:
                        continue
                    allele = alleles[int(allele)]
                    if allele[0] in "<*":
                        continue
                    parts[index] += [bases[ends[index]:start], allele]
                    ends[index] = start + len(fields[3])
    os.makedirs(output, exist_ok=True)
    for index, part in enumerate(parts):
        with open(f"{output}/h{index:02}.fa", "w") as out:
            out.write(f">h{index}\n{''.join(part)}{bases[ends[index]:]}\n")


if __name__ == "__main__":
    main()
