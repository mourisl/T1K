#!/usr/bin/env python3
"""Build T1K reference sequences from IPD-IMGT/HLA, IPD-KIR, or a local .dat/.fa file.

Standalone Python 3 port of T1K's t1k-build.pl using only the Python standard
library (no Perl or curl required; safe with spaces and Unicode paths on
Windows, macOS, and Linux).
"""

from __future__ import annotations

import sys
import urllib.request
import zipfile
from pathlib import Path

from add_gene_coord import add_gene_coord
from parse_dat_file import parse_dat_file

HLA_URLS = (
    "https://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/hla.dat.zip",
    "https://raw.githubusercontent.com/ANHIG/IMGTHLA/Latest/hla.dat.zip",
)
KIR_URL = "https://ftp.ebi.ac.uk/pub/databases/ipd/kir/kir.dat"


def _download_file(urls: tuple[str, ...] | list[str], dest: Path) -> None:
    last_err: Exception | None = None
    for url in urls:
        try:
            sys.stderr.write(f"Downloading {url} -> {dest}\n")
            with urllib.request.urlopen(url, timeout=120) as resp, open(dest, "wb") as out:
                while chunk := resp.read(1 << 20):
                    out.write(chunk)
            return
        except OSError as exc:
            last_err = exc
            sys.stderr.write(f"Warning: download from {url} failed: {exc}\n")
    raise RuntimeError(f"Failed to download {dest.name}: {last_err}") from last_err


def _unzip_single(zip_path: Path, dest: Path) -> None:
    with zipfile.ZipFile(zip_path, "r") as zf:
        names = [n for n in zf.namelist() if not n.endswith("/")]
        if not names:
            raise RuntimeError(f"Empty zip archive: {zip_path}")
        member = names[0]
        with zf.open(member, "r") as src, open(dest, "wb") as dst:
            while chunk := src.read(1 << 20):
                dst.write(chunk)


def main(argv: list[str] | None = None) -> int:
    args = sys.argv[1:] if argv is None else argv
    if not args:
        sys.stderr.write(
            "t1k_build.py usage: python3 t1k_build.py [OPTIONS]:\n"
            "Required:\n"
            "\t-d STRING: EMBL-ENA dat file\n"
            "\t\tOr\n"
            "\t-f STRING: plain gene sequence file\n"
            "\t\tOr\n"
            "\t--download STRING: IPD-IMGT/HLA or IPD-KIR or user-specified dat file download link\n"
            "Optional:\n"
            "\t-o STRING: output folder (default: ./)\n"
            "\t-g STRING: genome annotation file (default: not used)\n"
            "\t--target STRING: gene name keyword (default: no filter)\n"
            "\t--prefix STRING: file prefix (default: based on --target or -o)\n"
            "\t--ignore-partial: ignore partial allele at all (default: fill in intron if exons are complete)\n"
            "\t--partial-intron-noseq: partial introns and pseudo exons are not present in the dat sequence\n"
        )
        return 1

    ipd_fasta = ""
    ipd_dat = ""
    output_directory = "./"
    annotation_file = ""
    download_path = ""
    target_gene = ""
    output_prefix = ""
    ignore_partial = False
    partial_intron_has_no_seq = False

    i = 0
    while i < len(args):
        opt = args[i]
        if opt == "-f":
            ipd_fasta = args[i + 1]
            i += 2
        elif opt == "-d":
            ipd_dat = args[i + 1]
            i += 2
        elif opt == "--download":
            download_path = args[i + 1]
            i += 2
        elif opt == "-o":
            output_directory = args[i + 1]
            i += 2
        elif opt == "-g":
            annotation_file = args[i + 1]
            i += 2
        elif opt == "--target":
            target_gene = args[i + 1].lower()
            i += 2
        elif opt == "--prefix":
            output_prefix = args[i + 1]
            i += 2
        elif opt == "--ignore-partial":
            ignore_partial = True
            i += 1
        elif opt == "--partial-intron-noseq":
            partial_intron_has_no_seq = True
            i += 1
        else:
            sys.stderr.write(f"Unknown parameter {opt}\n")
            return 1

    if not ipd_fasta and not ipd_dat and not download_path:
        sys.stderr.write(
            "Need to use -d/-f/--download to specify dat file, sequence file or dat file download link.\n"
        )
        return 1

    out_dir = Path(output_directory)
    out_dir.mkdir(parents=True, exist_ok=True)

    if not ipd_dat and download_path:
        upper = download_path.upper()
        if upper == "IPD-IMGT/HLA":
            dat_file = out_dir / "hla.dat"
            zip_file = out_dir / "hla.dat.zip"
            _download_file(HLA_URLS, zip_file)
            _unzip_single(zip_file, dat_file)
            ipd_dat = str(dat_file)
        elif upper == "IPD-KIR":
            dat_file = out_dir / "kir.dat"
            _download_file([KIR_URL], dat_file)
            ipd_dat = str(dat_file)
        else:
            dat_file = out_dir / "t1k_ref.dat"
            _download_file([download_path], dat_file)
            ipd_dat = str(dat_file)

    if not output_prefix:
        if target_gene:
            output_prefix = target_gene
        elif output_directory != "./":
            output_prefix = Path(output_directory).parts[0]
        else:
            output_prefix = "T1K_ref"

    rna_seq_file = out_dir / f"{output_prefix}_rna_seq.fa"
    dna_seq_file = out_dir / f"{output_prefix}_dna_seq.fa"

    if ipd_dat:
        with open(dna_seq_file, "w", encoding="utf-8", newline="\n") as out:
            parse_dat_file(
                ipd_dat,
                out,
                mode="dna",
                gene_prefix=target_gene,
                ignore_partial=ignore_partial,
                partial_intron_has_no_seq=partial_intron_has_no_seq,
            )
        with open(rna_seq_file, "w", encoding="utf-8", newline="\n") as out:
            parse_dat_file(
                ipd_dat,
                out,
                mode="rna",
                gene_prefix=target_gene,
                ignore_partial=ignore_partial,
                partial_intron_has_no_seq=partial_intron_has_no_seq,
            )
    else:
        with (
            open(ipd_fasta, encoding="utf-8", errors="replace") as src,
            open(rna_seq_file, "w", encoding="utf-8", newline="\n") as dst,
        ):
            for line in src:
                if not line.startswith(">"):
                    dst.write(line)
                else:
                    cols = line[1:].strip().split()
                    dst.write(f">{cols[1]}\n")

    if annotation_file:
        with open(
            out_dir / f"{output_prefix}_rna_coord.fa",
            "w",
            encoding="utf-8",
            newline="\n",
        ) as out:
            add_gene_coord(rna_seq_file, annotation_file, out)
        if ipd_dat:
            with open(
                out_dir / f"{output_prefix}_dna_coord.fa",
                "w",
                encoding="utf-8",
                newline="\n",
            ) as out:
                add_gene_coord(dna_seq_file, annotation_file, out)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
