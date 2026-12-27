#!/usr/bin/env python3
"""Cross-platform Python 3 driver for T1K (replacement for the Perl run-t1k script).

Uses subprocess list arguments (safe with spaces and Unicode paths on Windows,
macOS, and Linux) and resolves .exe binary suffixes automatically on Windows.
"""

from __future__ import annotations

import glob
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

PROG_NAME = "run_t1k.py"
VERSION = "v1.0.10-r263"

_GENOTYPER_VALUE_ARGS = frozenset(
    {
        "--frac",
        "--cov",
        "--crossGeneRate",
        "-s",
        "-n",
        "--alleleDigitUnits",
        "--alleleDelimiter",
        "--alleleWhitelist",
        "--squaremMinAlpha",
    }
)
_ANALYZER_VALUE_ARGS = frozenset(
    {
        "-s",
        "--alleleDigitUnits",
        "--alleleDelimiter",
        "--post-varMaxGroup",
    }
)


def _find_binary(script_dir: Path, name: str) -> str:
    suffix = ".exe" if os.name == "nt" else ""
    local = script_dir / f"{name}{suffix}"
    if local.is_file():
        return str(local)
    found = shutil.which(f"{name}{suffix}") or shutil.which(name)
    if found:
        return found
    return str(local)


def _system_call(cmd: list[str]) -> None:
    sys.stderr.write(f"[{time.ctime()}] SYSTEM CALL: {' '.join(cmd)}\n")
    result = subprocess.run(cmd, check=False)
    if result.returncode != 0:
        raise SystemExit(f"Command failed (exit {result.returncode}): {' '.join(cmd)}")


def _expand_glob(pattern: str) -> list[str]:
    matches = sorted(glob.glob(pattern))
    return matches if matches else [pattern]


def _usage() -> str:
    return (
        f"T1K {VERSION} usage: python3 {PROG_NAME} [OPTIONS]:\n"
        "Required:\n"
        "\t-1 STRING -2 STRING: path to paired-end read files\n"
        "\t-u STRING: path to single-end read file\n"
        "\t-i STRING: path to interleaved read file\n"
        "\t-b STRING: path to BAM file\n"
        "\t-f STRING: path to the reference sequence file\n"
        "Optional:\n"
        "\t-c STRING: path to the gene coordinate file (required when -b input)\n"
        "\t-o STRING: prefix of output files (default: inferred from file prefix)\n"
        "\t--od STRING: the directory for output files (default: ./)\n"
        "\t-t INT: number of threads (default: 1)\n"
        "\t-s FLOAT: minimum alignment similarity (default: 0.8)\n"
        "\t-n INT: maximal number of alleles per read (default: 2000)\n"
        "\t--frac FLOAT: filter if abundance is less than the frac of dominant allele (default: 0.15)\n"
        "\t--cov FLOAT: filter genes with average coverage less than the specified value (default: 1.0)\n"
        "\t--crossGeneRate FLOAT: the effect from other gene's expression (0.04)\n"
        "\t--squaremMinAlpha FLOAT: minimum value for alpha in the SQUAREM algorithm\n"
        "\t--alleleDigitUnits INT: number of units in genotyping result\n"
        "\t--alleleDelimiter CHR: delimiter character for digit unit\n"
        "\t--alleleWhitelist STRING: only consider reads aligned to the listed allele series\n"
        "\t--barcode STRING: BAM field or file containing barcodes\n"
        "\t--barcodeRange INT INT CHAR: start, end (-1 for length-1), strand (default: 0 -1 +)\n"
        "\t--barcodeWhitelist STRING: path to the barcode whitelist\n"
        "\t--read1Range INT INT: start, end (-1 for length-1) in -1/-u files\n"
        "\t--read2Range INT INT: start, end (-1 for length-1) in -2 files\n"
        "\t--mateIdSuffixLen INT: suffix length in read id for mate\n"
        "\t--abnormalUnmapFlag: BAM flag for unmapped read-pair is nonconcordant\n"
        "\t--relaxIntronAlign: allow one more mismatch in intronic alignment\n"
        "\t--preset STRING: hla | hla-wgs | kir-wgs | kir-wes\n"
        "\t--noExtraction: directly use -1 -2/-u for genotyping\n"
        "\t--skipPostAnalysis: only conduct genotyping\n"
        "\t--outputReadAssignment: write allele assignment per read to prefix_assign.tsv\n"
        "\t--stage INT: 0 (extraction), 1 (genotyping), 2 (post analysis)\n"
        "\t--post-varMaxGroup INT: maximum variant group size for novel variants (default: 8)\n"
    )


def main(argv: list[str] | None = None) -> int:
    args = sys.argv[1:] if argv is None else argv
    if not args:
        sys.stderr.write(_usage())
        return 1

    script_dir = Path(__file__).resolve().parent
    first_mate_files: list[str] = []
    second_mate_files: list[str] = []
    interleaved_files: list[str] = []
    bam_files: list[str] = []
    barcode_files: list[str] = []

    prefix = ""
    bam_extractor_args: list[str] = []
    fastq_extractor_args: list[str] = []
    genotyper_args: list[str] = []
    analyzer_args: list[str] = []
    thread_cnt = "1"
    stage = 0
    no_extraction = False
    skip_post_analysis = False
    has_barcode = False
    output_directory = ""
    ref_coord_fasta = ""
    ref_seq_fasta = ""
    preset = ""

    sys.stderr.write(f"[{time.ctime()}] {PROG_NAME} {VERSION} begins.\n")

    i = 0
    while i < len(args):
        opt = args[i]
        if opt in ("-1", "-u"):
            j = i + 1
            while j < len(args) and not args[j].startswith("-"):
                first_mate_files.extend(_expand_glob(args[j]))
                j += 1
            i = j
        elif opt == "-2":
            j = i + 1
            while j < len(args) and not args[j].startswith("-"):
                second_mate_files.extend(_expand_glob(args[j]))
                j += 1
            i = j
        elif opt == "-b":
            bam_files.append(args[i + 1])
            i += 2
        elif opt == "-i":
            interleaved_files.append(args[i + 1])
            i += 2
        elif opt == "-f":
            ref_seq_fasta = args[i + 1]
            i += 2
        elif opt == "-c":
            ref_coord_fasta = args[i + 1]
            i += 2
        elif opt == "-o":
            prefix = args[i + 1]
            i += 2
        elif opt == "--od":
            output_directory = args[i + 1]
            i += 2
        elif opt == "-t":
            thread_cnt = args[i + 1]
            i += 2
        elif opt == "--abnormalUnmapFlag":
            bam_extractor_args.append("-u")
            i += 1
        elif opt == "--mateIdSuffixLen":
            bam_extractor_args.extend(["--mateIdSuffixLen", args[i + 1]])
            i += 2
        elif opt == "--noExtraction":
            no_extraction = True
            i += 1
        elif opt == "--skipPostAnalysis":
            skip_post_analysis = True
            i += 1
        elif opt == "--preset":
            preset = args[i + 1]
            i += 2
        elif opt == "--barcode":
            has_barcode = True
            bam_extractor_args.extend(["--barcode", args[i + 1]])
            j = i + 1
            while j < len(args) and not args[j].startswith("-"):
                barcode_files.extend(_expand_glob(args[j]))
                j += 1
            i = j
        elif opt == "--barcodeRange":
            fastq_extractor_args.extend(
                ["--barcodeStart", args[i + 1], "--barcodeEnd", args[i + 2]]
            )
            if args[i + 3] == "-":
                fastq_extractor_args.append("--barcodeRevComp")
            i += 4
        elif opt == "--read1Range":
            fastq_extractor_args.extend(
                ["--read1Start", args[i + 1], "--read1End", args[i + 2]]
            )
            i += 3
        elif opt == "--read2Range":
            fastq_extractor_args.extend(
                ["--read2Start", args[i + 1], "--read2End", args[i + 2]]
            )
            i += 3
        elif opt == "--barcodeWhitelist":
            fastq_extractor_args.extend(["--barcodeWhitelist", args[i + 1]])
            i += 2
        elif opt == "--UMI":
            bam_extractor_args.extend(["--UMI", args[i + 1]])
            i += 2
        elif opt in ("--relaxIntronAlign", "--outputReadAssignment"):
            genotyper_args.append(opt)
            i += 1
        elif opt == "--stage":
            stage = int(args[i + 1])
            i += 2
        elif opt in _GENOTYPER_VALUE_ARGS or opt in _ANALYZER_VALUE_ARGS:
            val = args[i + 1]
            if opt in _GENOTYPER_VALUE_ARGS:
                genotyper_args.extend([opt, val])
            if opt in _ANALYZER_VALUE_ARGS:
                a_opt = opt.replace("--post-", "--", 1) if opt.startswith("--post-") else opt
                analyzer_args.extend([a_opt, val])
            i += 2
        else:
            sys.stderr.write(f"Unknown parameter {opt}\n")
            return 1

    if not bam_files and not first_mate_files and not interleaved_files:
        sys.stderr.write("Need to use -b/{-1,-2}/-u/-i to specify input reads.\n")
        return 1
    if bam_files and no_extraction:
        sys.stderr.write("--noExtraction option can only be set when using -1 -2/-u as input.\n")
        return 1
    if not ref_seq_fasta:
        sys.stderr.write("Need to use -f to specify the reference sequence file.\n")
        return 1
    if bam_files and not ref_coord_fasta:
        sys.stderr.write("Need to use -c to specify gene coordinate file for BAM input.\n")
        return 1

    if preset:
        if "hla" in preset:
            genotyper_args.extend(["-s", "0.97"])
            analyzer_args.extend(["-s", "0.97"])
            if preset == "hla-wgs":
                fastq_extractor_args.extend(["-s", "0.97"])
        elif preset == "kir-wgs":
            genotyper_args.extend(["-s", "0.9", "--relaxIntronAlign"])
            analyzer_args.extend(["-s", "0.9", "--relaxIntronAlign"])
        elif preset == "kir-wes":
            genotyper_args.append("--relaxIntronAlign")
            analyzer_args.append("--relaxIntronAlign")
        else:
            sys.stderr.write(f"Unknown preset parameter {preset}.\n")
            return 1

    if not prefix:
        if bam_files:
            prefix = "T1K_" + Path(bam_files[0]).name.split(".")[0]
        elif first_mate_files:
            prefix = "T1K_" + Path(first_mate_files[0]).name.split(".")[0]
        else:
            prefix = "T1K"

    if output_directory:
        Path(output_directory).mkdir(parents=True, exist_ok=True)
        prefix = str(Path(output_directory) / prefix)

    extractor_prefix = f"{prefix}_candidate"
    candidate_rd1 = f"{extractor_prefix}_1.fq"
    candidate_rd2 = f"{extractor_prefix}_2.fq"
    candidate_rd = f"{extractor_prefix}.fq"
    candidate_files: list[str] = [candidate_rd1, candidate_rd2]

    if stage <= 0:
        if bam_files:
            _system_call(
                [
                    _find_binary(script_dir, "bam-extractor"),
                    "-b",
                    bam_files[0],
                    "-t",
                    thread_cnt,
                    "-f",
                    ref_coord_fasta,
                    "-o",
                    extractor_prefix,
                    *bam_extractor_args,
                ]
            )
        elif (second_mate_files or interleaved_files) and not no_extraction:
            cmd = [
                _find_binary(script_dir, "fastq-extractor"),
                "-t",
                thread_cnt,
                "-f",
                ref_seq_fasta,
                "-o",
                extractor_prefix,
                *fastq_extractor_args,
            ]
            for f in first_mate_files:
                cmd.extend(["-1", f])
            for f in second_mate_files:
                cmd.extend(["-2", f])
            for f in interleaved_files:
                cmd.extend(["-i", f])
            for f in barcode_files:
                cmd.extend(["--barcode", f])
            _system_call(cmd)
        elif not no_extraction:
            cmd = [
                _find_binary(script_dir, "fastq-extractor"),
                "-t",
                thread_cnt,
                "-f",
                ref_seq_fasta,
                "-o",
                extractor_prefix,
                *fastq_extractor_args,
            ]
            for f in first_mate_files:
                cmd.extend(["-u", f])
            for f in barcode_files:
                cmd.extend(["--barcode", f])
            _system_call(cmd)
            candidate_files = [candidate_rd]

    if not no_extraction:
        if Path(candidate_rd1).exists():
            pass
        elif Path(candidate_rd).exists():
            candidate_files = [candidate_rd]
        elif stage <= 1:
            sys.stderr.write(f"Could not find files like {extractor_prefix}*.fq\n")
            return 1
    else:
        if second_mate_files:
            candidate_files = [first_mate_files[0], second_mate_files[0]]
        elif first_mate_files:
            candidate_files = [first_mate_files[0]]

    if has_barcode:
        genotyper_args.extend(["--barcode", f"{prefix}_candidate_bc.fa"])
        analyzer_args.extend(["--barcode", f"{prefix}_aligned_bc.fa"])

    if stage <= 1:
        cmd = [
            _find_binary(script_dir, "genotyper"),
            *genotyper_args,
            "-o",
            prefix,
            "-t",
            thread_cnt,
            "-f",
            ref_seq_fasta,
        ]
        if len(candidate_files) > 1:
            cmd.extend(["-1", candidate_files[0], "-2", candidate_files[1]])
        else:
            cmd.extend(["-u", candidate_files[0]])
        _system_call(cmd)

    if stage <= 2 and not skip_post_analysis:
        cmd = [
            _find_binary(script_dir, "analyzer"),
            *analyzer_args,
            "-o",
            prefix,
            "-t",
            thread_cnt,
            "-f",
            ref_seq_fasta,
            "-a",
            f"{prefix}_allele.tsv",
        ]
        if len(candidate_files) > 1:
            cmd.extend(["-1", f"{prefix}_aligned_1.fa", "-2", f"{prefix}_aligned_2.fa"])
        else:
            cmd.extend(["-u", f"{prefix}_aligned.fa"])
        _system_call(cmd)

    sys.stderr.write(f"[{time.ctime()}] Finish.\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
