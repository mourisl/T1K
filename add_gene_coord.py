#!/usr/bin/env python3
"""Add genomic coordinates from a GTF annotation file to a T1K FASTA reference.

Standalone Python 3 port of T1K's AddGeneCoord.pl using only the Python
standard library.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path
from typing import TextIO

_GENE_NAME_RE = re.compile(r'gene_name "(.*?)"')


def add_gene_coord(
    seq_fa: str | Path,
    gtf_path: str | Path,
    out: TextIO,
    *,
    gtf_gene_name_mapping: str = "HFE:HLA-HFE",
    has_chr_prefix: bool = True,
) -> None:
    default_chr = "chr19" if has_chr_prefix else "19"
    gene_name_mapping: dict[str, str] = {}
    for item in gtf_gene_name_mapping.split(","):
        if ":" in item:
            src, dst = item.split(":", 1)
            gene_name_mapping[src] = dst

    gene_coord: dict[str, str] = {}
    with open(seq_fa, encoding="utf-8", errors="replace") as fp:
        for line in fp:
            if line.startswith(">"):
                gene = line[1:].rstrip("\r\n").split("*", 1)[0]
                gene_coord[gene] = f"{default_chr} -1 -1 +"

    with open(gtf_path, encoding="utf-8", errors="replace") as fp:
        for line in fp:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) < 9 or cols[2] != "gene":
                continue
            m = _GENE_NAME_RE.search(cols[8])
            if not m:
                raise ValueError(f"No gene_name in GTF line: {line.rstrip()}")
            gname = gene_name_mapping.get(m.group(1), m.group(1))
            chrom = cols[0]
            if has_chr_prefix and not chrom.startswith("c"):
                chrom = f"chr{chrom}"
            elif not has_chr_prefix and chrom.startswith("c"):
                chrom = chrom[3:]
            if gname in gene_coord and gene_coord[gname].split()[1] == "-1":
                gene_coord[gname] = f"{chrom} {cols[3]} {cols[4]} {cols[6]}"

    seq_parts: list[str] = []
    with open(seq_fa, encoding="utf-8", errors="replace") as fp:
        for line in fp:
            stripped = line.rstrip("\r\n")
            if not stripped.startswith(">"):
                seq_parts.append(stripped)
            else:
                if seq_parts:
                    out.write("".join(seq_parts) + "\n")
                    seq_parts = []
                header = stripped.split()[0]
                gene = header[1:].split("*", 1)[0]
                out.write(f"{header} {gene_coord[gene]}\n")
    if seq_parts:
        out.write("".join(seq_parts) + "\n")


def main(argv: list[str] | None = None) -> int:
    args = sys.argv[1:] if argv is None else argv
    if len(args) < 2:
        sys.stderr.write(
            "usage: add_gene_coord.py ipdkir_seq.fa gencode.gtf [OPTIONS] > gene_coord.fa\n"
            "\tOPTIONS:\n"
            '\t--gtf-gene-name-mapping STRING: comma-separated GTF-to-IPD gene name '
            'mapping (default: "HFE:HLA-HFE")\n'
        )
        return 1

    mapping = "HFE:HLA-HFE"
    i = 2
    while i < len(args):
        if args[i] == "--gtf-gene-name-mapping":
            mapping = args[i + 1]
            i += 2
        else:
            sys.stderr.write(f"Unknown option {args[i]}\n")
            return 1

    add_gene_coord(args[0], args[1], sys.stdout, gtf_gene_name_mapping=mapping)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
