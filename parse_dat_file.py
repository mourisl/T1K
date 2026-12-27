#!/usr/bin/env python3
"""Parse EMBL-ENA .dat files (IPD-IMGT/HLA, IPD-KIR) into T1K FASTA references.

Standalone Python 3 port of T1K's ParseDatFile.pl using only the Python
standard library. Produces equivalent allele sequences and exon coordinates
without requiring Perl.
"""

from __future__ import annotations

import random
import re
import sys
from collections import Counter
from pathlib import Path
from typing import TextIO

_ALLELE_RE = re.compile(r'allele="(.*?)"')
_RANGE_RE = re.compile(r"(\d+)\.\.(\d+)")
_NUC_MAP = ("A", "C", "G", "T")


def _find_mode(dist: Counter) -> object:
    """Return the most frequent key, breaking ties by largest str(key)."""
    best_key = None
    best_count = -1
    for key, count in dist.items():
        if count > best_count or (
            count == best_count and (best_key is None or str(key) >= str(best_key))
        ):
            best_count = count
            best_key = key
    return best_key


def _get_last_exon_length(exons: list[int]) -> int:
    return exons[-1] - exons[-2] + 1


def parse_dat_file(
    dat_path: str | Path,
    out: TextIO,
    *,
    mode: str = "rna",
    gene_prefix: str = "",
    select_allele_file: str | Path | None = None,
    ignore_partial: bool = False,
    include_partial_diff_len: int = 0,
    partial_intron_has_no_seq: bool = False,
    intron_padding_length: int = 200,
    dedup: bool = False,
) -> None:
    """Parse an EMBL-ENA .dat file and write T1K FASTA records to *out*."""
    if mode not in ("rna", "dna", "genome"):
        raise ValueError(f"Unknown mode {mode}")

    fix_gene_length = mode in ("rna", "dna")
    if mode == "genome":
        include_partial_diff_len = -1
    utr_length = 0 if mode == "genome" else 50
    gene_prefix_upper = gene_prefix.upper()

    selected_alleles: dict[str, str] = {}
    if select_allele_file:
        with open(select_allele_file, encoding="utf-8", errors="replace") as fp:
            for line in fp:
                if line.startswith(">"):
                    allele_key = line[1:].rstrip("\r\n")
                    seq_line = next(fp, "").rstrip("\r\n")
                    selected_alleles[allele_key] = seq_line

    partial_alleles: dict[str, bool] = {}
    used_seq: set[str] = set()
    allele_order: list[str] = []
    allele_seq: dict[str, str] = {}
    gene_5utr_padding: dict[str, str] = {}
    gene_best_5utr_padding: dict[str, str] = {}
    gene_3utr_padding: dict[str, str] = {}
    gene_best_3utr_padding: dict[str, str] = {}
    allele_padding_length: dict[str, list[int]] = {}
    allele_effective_length: dict[str, int] = {}
    allele_exon_regions: dict[str, list[int]] = {}
    allele_true_exon_regions: dict[str, list[int]] = {}
    gene_last_exon_length_dist: dict[str, Counter[int]] = {}

    exons: list[int] = []
    has_intron = 0
    local_intron_len = 0
    description_state = 0  # 0: exon, 1: intron
    partial_intron_len = 0
    is_partial = False
    pseudo_exon_len = 0
    allele = "-1"

    with open(dat_path, encoding="utf-8", errors="replace") as fp:
        for line in fp:
            if line.startswith("ID"):
                exons = []
                has_intron = 0
                partial_intron_len = 0
                is_partial = False
                allele = "-1"
                pseudo_exon_len = 0
            elif line.startswith("FT"):
                m_allele = _ALLELE_RE.search(line)
                if m_allele:
                    allele = m_allele.group(1)
                elif re.search(r"\sexon\s", line):
                    cols = line.strip().split()
                    if len(cols) >= 3:
                        m_rng = _RANGE_RE.search(cols[2])
                        if m_rng:
                            start_v = int(m_rng.group(1))
                            end_v = int(m_rng.group(2))
                            exons.append(start_v - 1 - partial_intron_len)
                            exons.append(end_v - 1 - partial_intron_len)
                    description_state = 0
                    pseudo_exon_len = 0
                elif line.rstrip("\r\n").endswith("pseudo"):
                    end_v = exons.pop()
                    start_v = exons.pop()
                    pseudo_exon_len = end_v - start_v + 1
                elif re.search(r"\sintron\s", line):
                    if partial_intron_has_no_seq:
                        cols = line.strip().split()
                        if len(cols) >= 3:
                            m_rng = _RANGE_RE.search(cols[2])
                            if m_rng:
                                local_intron_len = int(m_rng.group(2)) - int(m_rng.group(1)) + 1
                    has_intron += 1
                    description_state = 1
                elif line.rstrip("\r\n").endswith("partial"):
                    if description_state == 0 or not partial_intron_has_no_seq:
                        is_partial = True
                    else:
                        partial_intron_len += local_intron_len
                        has_intron -= 1
                    if pseudo_exon_len > 0 and partial_intron_has_no_seq:
                        partial_intron_len += pseudo_exon_len
            elif line.startswith("SQ"):
                if is_partial:
                    partial_alleles[allele] = True
                seq_parts: list[str] = []
                for sq_line in fp:
                    if not sq_line.startswith("//"):
                        cols = sq_line.split()
                        if len(cols) > 1:
                            seq_parts.extend(cols[:-1])
                    else:
                        seq = "".join(seq_parts)
                        seq_len = len(seq)
                        if mode == "genome" and has_intron == 0 and len(exons) > 2:
                            break
                        if allele == "-1" or not exons:
                            break

                        gene = allele.split("*", 1)[0]
                        allele_padding_length[allele] = [0, 0]
                        exon_actual_region: list[int] = []
                        out_parts: list[str] = []

                        # 5' UTR
                        start = exons[0] - utr_length
                        end = exons[0] - 1
                        if start < 0:
                            allele_padding_length[allele][0] = -start
                            best5 = gene_best_5utr_padding.get(gene)
                            if best5 is None or end > len(best5):
                                gene_best_5utr_padding[gene] = seq[: max(end, 0)].upper()
                            start = 0
                        elif gene not in gene_5utr_padding:
                            gene_5utr_padding[gene] = seq[start : end + 1].upper()

                        if end >= start:
                            out_parts.append(seq[start : end + 1])

                        exon_offset = utr_length
                        if mode == "rna":
                            for idx in range(0, len(exons), 2):
                                e_start, e_end = exons[idx], exons[idx + 1]
                                out_parts.append(seq[e_start : e_end + 1])
                                exon_actual_region.append(exon_offset)
                                exon_actual_region.append(exon_offset + e_end - e_start)
                                exon_offset += e_end - e_start + 1
                        elif mode == "dna":
                            for idx in range(2, len(exons), 2):
                                if exons[idx] <= exons[idx - 1] + 1:
                                    partial_alleles[allele] = True
                            idx = 0
                            while idx < len(exons):
                                start = exons[idx]
                                end = exons[idx + 1]
                                if idx > 0:
                                    start = max(exons[idx] - intron_padding_length, 0)
                                    exon_offset += 1 + intron_padding_length
                                    out_parts.append("N")

                                exon_actual_region.append(exon_offset)
                                exon_actual_region.append(exon_offset + exons[idx + 1] - exons[idx])

                                k = idx
                                while idx + 2 < len(exons):
                                    end = min(exons[idx + 1] + intron_padding_length, seq_len - 1)
                                    if end >= exons[idx + 2] - intron_padding_length:
                                        idx += 2
                                        end = exons[idx + 1]
                                        exon_actual_region.append(exon_offset + exons[idx] - exons[k])
                                        exon_actual_region.append(
                                            exon_offset + exons[idx + 1] - exons[k]
                                        )
                                    else:
                                        break

                                out_parts.append(seq[start : end + 1])
                                exon_offset += exons[idx + 1] - exons[k] + 1
                                exon_offset += intron_padding_length
                                idx += 2
                            allele_true_exon_regions[allele] = list(exons)
                        elif mode == "genome":
                            for idx in range(2, len(exons), 2):
                                if exons[idx] <= exons[idx - 1] + 1:
                                    partial_alleles[allele] = True
                            out_parts = [seq]
                            exon_actual_region = list(exons)

                        gene_last_exon_length_dist.setdefault(gene, Counter())[
                            _get_last_exon_length(exons)
                        ] += 1

                        # 3' UTR
                        start = exons[-1] + 1
                        if start > seq_len:
                            partial_alleles[allele] = True
                        else:
                            end = start + utr_length - 1
                            if end >= seq_len:
                                allele_padding_length[allele][1] = end - seq_len + 1
                                best3 = gene_best_3utr_padding.get(gene)
                                if best3 is None or (seq_len - start) > len(best3):
                                    gene_best_3utr_padding[gene] = seq[start:].upper()
                                end = seq_len - 1
                            elif gene not in gene_3utr_padding:
                                gene_3utr_padding[gene] = seq[start : end + 1].upper()
                            if end >= start:
                                out_parts.append(seq[start : end + 1])

                        output_seq = "".join(out_parts).upper()
                        if allele not in partial_alleles:
                            allele_order.append(allele)

                        allele_seq[allele] = output_seq
                        allele_exon_regions[allele] = exon_actual_region
                        eff_len = 2 * utr_length
                        for idx in range(0, len(exons), 2):
                            eff_len += exons[idx + 1] - exons[idx] + 1
                        allele_effective_length[allele] = eff_len
                        break

    # Statistics for exon count, exon length, and true intron length
    gene_eff_seq_len_dist: dict[str, Counter[int]] = {}
    gene_length_mode: dict[str, int] = {}
    gene_exon_cnt: dict[str, Counter[int]] = {}
    gene_exon_cnt_mode: dict[str, int] = {}
    gene_exon_length_dist: dict[str, dict[int, Counter[int]]] = {}
    gene_exon_length_mode: dict[str, dict[int, int]] = {}
    gene_true_intron_length_dist: dict[str, dict[int, Counter[int]]] = {}
    gene_true_intron_length_mode: dict[str, dict[int, int]] = {}

    if mode == "dna":
        for a in allele_order:
            gene = a.split("*", 1)[0]
            gene_eff_seq_len_dist.setdefault(gene, Counter())[allele_effective_length[a]] += 1
            exon_cnt = len(allele_exon_regions[a]) // 2
            gene_exon_cnt.setdefault(gene, Counter())[exon_cnt] += 1

        for gene, dist in gene_eff_seq_len_dist.items():
            gene_length_mode[gene] = int(_find_mode(dist))  # type: ignore[arg-type]
        for gene, dist in gene_exon_cnt.items():
            gene_exon_cnt_mode[gene] = int(_find_mode(dist))  # type: ignore[arg-type]

        for a in allele_order:
            gene = a.split("*", 1)[0]
            gene_eff_seq_len_dist.setdefault(gene, Counter())[allele_effective_length[a]] += 1
            a_exons = allele_exon_regions[a]
            true_exons = allele_true_exon_regions[a]
            exon_cnt = len(a_exons) // 2
            if exon_cnt != gene_exon_cnt_mode[gene]:
                continue
            for idx in range(exon_cnt):
                gene_exon_length_dist.setdefault(gene, {}).setdefault(idx, Counter())[
                    a_exons[2 * idx + 1] - a_exons[2 * idx] + 1
                ] += 1
                if idx < exon_cnt - 1:
                    gene_true_intron_length_dist.setdefault(gene, {}).setdefault(idx, Counter())[
                        true_exons[2 * idx + 2] - true_exons[2 * idx + 1] - 1
                    ] += 1

        for gene, by_exon in gene_exon_length_dist.items():
            gene_exon_length_mode[gene] = {
                idx: int(_find_mode(dist))  # type: ignore[arg-type]
                for idx, dist in by_exon.items()
            }
            gene_true_intron_length_mode[gene] = {
                idx: int(_find_mode(dist))  # type: ignore[arg-type]
                for idx, dist in gene_true_intron_length_dist.get(gene, {}).items()
            }

    # Rescue partial alleles
    if include_partial_diff_len >= 0 and not ignore_partial:
        if not gene_length_mode:
            for a in allele_order:
                gene = a.split("*", 1)[0]
                gene_eff_seq_len_dist.setdefault(gene, Counter())[allele_effective_length[a]] += 1
            for gene, dist in gene_eff_seq_len_dist.items():
                gene_length_mode[gene] = int(_find_mode(dist))  # type: ignore[arg-type]

        rescued_alleles: list[str] = []
        if mode == "rna":
            for a in partial_alleles:
                if a not in allele_effective_length:
                    continue
                gene = a.split("*", 1)[0]
                if gene not in gene_length_mode:
                    continue
                if allele_effective_length[a] >= gene_length_mode[gene] - include_partial_diff_len:
                    rescued_alleles.append(a)
        elif mode == "dna":
            gene_intron_seq: dict[str, dict[int, Counter[str]]] = {}
            for a in allele_order:
                gene = a.split("*", 1)[0]
                a_exons = allele_exon_regions[a]
                exon_cnt = len(a_exons) // 2
                if exon_cnt != gene_exon_cnt_mode[gene]:
                    continue
                a_seq = allele_seq[a]
                for idx in range(2, 2 * exon_cnt, 2):
                    intron_seq = a_seq[a_exons[idx - 1] + 1 : a_exons[idx]]
                    gene_intron_seq.setdefault(gene, {}).setdefault(idx // 2 - 1, Counter())[
                        intron_seq
                    ] += 1

            gene_intron_seq_mode: dict[str, dict[int, str]] = {
                gene: {idx: str(_find_mode(dist)) for idx, dist in by_idx.items()}
                for gene, by_idx in gene_intron_seq.items()
            }

            for a in partial_alleles:
                if a not in allele_effective_length:
                    continue
                gene = a.split("*", 1)[0]
                if gene not in gene_length_mode:
                    continue
                if allele_effective_length[a] < gene_length_mode[gene] - include_partial_diff_len:
                    continue
                a_exons = list(allele_exon_regions[a])
                exon_cnt = len(a_exons) // 2
                if exon_cnt != gene_exon_cnt_mode.get(gene):
                    continue

                exon_offset = 0
                output_seq = allele_seq[a]
                extra_5utr = allele_padding_length[a][0]
                for idx in range(2 * exon_cnt):
                    a_exons[idx] -= extra_5utr

                for idx in range(2, 2 * exon_cnt, 2):
                    if a_exons[idx] + exon_offset == a_exons[idx - 1] + 1:
                        intron_seq = gene_intron_seq_mode[gene][idx // 2 - 1]
                        insert_pos = a_exons[idx - 1] + 1
                        output_seq = output_seq[:insert_pos] + intron_seq + output_seq[insert_pos:]
                        exon_offset += len(intron_seq)
                    a_exons[idx] += exon_offset
                    a_exons[idx + 1] += exon_offset

                for idx in range(2 * exon_cnt):
                    a_exons[idx] += extra_5utr
                allele_exon_regions[a] = a_exons
                allele_seq[a] = output_seq
                rescued_alleles.append(a)

        allele_order.extend(rescued_alleles)

    rng = random.Random(17)
    for a in allele_order:
        gene = a.split("*", 1)[0]
        if gene not in gene_5utr_padding:
            random_seq = "".join(_NUC_MAP[rng.randrange(4)] for _ in range(utr_length))
            best5 = gene_best_5utr_padding.get(gene, "")
            if best5:
                random_seq = random_seq[: utr_length - len(best5)] + best5
            gene_5utr_padding[gene] = random_seq
        if gene not in gene_3utr_padding:
            random_seq = "".join(_NUC_MAP[rng.randrange(4)] for _ in range(utr_length))
            best3 = gene_best_3utr_padding.get(gene, "")
            if best3:
                random_seq = best3 + random_seq[len(best3) :]
            gene_3utr_padding[gene] = random_seq

    for a in allele_order:
        output_seq = allele_seq[a]
        gene = a.split("*", 1)[0]
        pad5, pad3 = allele_padding_length[a]
        if pad5 > 0:
            output_seq = gene_5utr_padding[gene][:pad5] + output_seq
        if pad3 > 0:
            output_seq = output_seq + gene_3utr_padding[gene][-pad3:]
        allele_seq[a] = output_seq

    # Fix exonization that may affect the anchor intron sequence
    if mode == "dna":
        for a in allele_order:
            gene = a.split("*", 1)[0]
            a_exons = list(allele_exon_regions[a])
            exon_cnt = len(a_exons) // 2
            if exon_cnt != gene_exon_cnt_mode.get(gene):
                continue
            if a not in allele_true_exon_regions:
                continue

            updated = False
            true_exons = allele_true_exon_regions[a]
            for idx in range(exon_cnt - 1):
                exon_length = a_exons[2 * idx + 1] - a_exons[2 * idx] + 1
                mode_exon_len = gene_exon_length_mode[gene][idx]
                if exon_length > mode_exon_len:
                    trim = exon_length - mode_exon_len
                    trim_side = 0
                    cur_seq = allele_seq[a]
                    new_seq = ""
                    right_pos_n = a_exons[2 * idx + 1] + 1 + intron_padding_length
                    if (
                        true_exons[2 * idx + 2] - true_exons[2 * idx + 1] - 1 + trim
                        == gene_true_intron_length_mode[gene][idx]
                        and right_pos_n < len(cur_seq)
                        and cur_seq[right_pos_n] == "N"
                    ):
                        trim_side = 1
                        new_seq = cur_seq[: right_pos_n - trim] + cur_seq[right_pos_n:]
                    elif (
                        idx > 0
                        and true_exons[2 * idx] - true_exons[2 * idx - 1] - 1 + trim
                        == gene_true_intron_length_mode[gene][idx - 1]
                        and a_exons[2 * idx] - 1 - intron_padding_length >= 0
                        and 0 <= a_exons[2 * idx - 1] - 1 - intron_padding_length < len(cur_seq)
                        and cur_seq[a_exons[2 * idx - 1] - 1 - intron_padding_length] == "N"
                    ):
                        trim_side = -1
                        pos_n = a_exons[2 * idx] - 1 - intron_padding_length
                        new_seq = cur_seq[: pos_n + 1] + cur_seq[pos_n + trim + 1 :]

                    if trim_side == 0:
                        continue

                    allele_seq[a] = new_seq
                    if trim > intron_padding_length:
                        if trim_side == 1:
                            a_exons[2 * idx + 1] -= trim - intron_padding_length
                        elif trim_side == -1:
                            a_exons[2 * idx] += trim + intron_padding_length

                    if trim_side == -1:
                        a_exons[2 * idx] -= trim
                        a_exons[2 * idx + 1] -= trim

                    for j in range(idx + 1, exon_cnt):
                        a_exons[2 * j] -= trim
                        a_exons[2 * j + 1] -= trim
                    updated = True

            if updated:
                allele_exon_regions[a] = a_exons

    gene_seq_len_dist: dict[str, Counter[int]] = {}
    for a in allele_order:
        gene = a.split("*", 1)[0]
        gene_seq_len_dist.setdefault(gene, Counter())[len(allele_seq[a])] += 1

    gene_seq_length: dict[str, int] = {}
    gene_last_exon_length: dict[str, int] = {}
    for gene, dist in gene_seq_len_dist.items():
        gene_seq_length[gene] = int(_find_mode(dist))  # type: ignore[arg-type]
        gene_last_exon_length[gene] = int(
            _find_mode(gene_last_exon_length_dist[gene])  # type: ignore[arg-type]
        )

    if fix_gene_length:
        for a in allele_order:
            output_seq = allele_seq[a]
            gene = a.split("*", 1)[0]
            last_exon_len = _get_last_exon_length(allele_exon_regions[a])
            trim = last_exon_len - gene_last_exon_length[gene]
            if len(output_seq) > gene_seq_length[gene] and trim > 0:
                output_seq = output_seq[: len(output_seq) - trim]
            allele_seq[a] = output_seq

    for a in allele_order:
        output_seq = allele_seq[a]
        if not output_seq:
            continue
        if dedup and output_seq in used_seq:
            continue
        if gene_prefix_upper and not a.startswith(gene_prefix_upper):
            continue
        used_seq.add(output_seq)
        regions = allele_exon_regions[a]
        region_str = " ".join(str(x) for x in regions)
        out.write(f">{a} {len(regions) // 2} {region_str}\n{output_seq}\n")


def main(argv: list[str] | None = None) -> int:
    args = sys.argv[1:] if argv is None else argv
    if not args:
        sys.stderr.write(
            "usage: parse_dat_file.py xxx.dat [-f xxx_gene.fa --mode rna|dna|genome "
            "--gene KIR|HLA|... --partialInRnaMode INT --partialIntronHasNoSeq "
            "--ignorePartial --intronPadding INT(200) --dedup] > yyy.fa\n"
        )
        return 1

    dat_path = args[0]
    select_allele_file: str | None = None
    mode = "rna"
    gene_prefix = ""
    ignore_partial = False
    include_partial_diff_len = 0
    partial_intron_has_no_seq = False
    intron_padding_length = 200
    dedup = False

    i = 1
    while i < len(args):
        opt = args[i]
        if opt == "-f":
            select_allele_file = args[i + 1]
            i += 2
        elif opt == "--mode":
            mode = args[i + 1]
            i += 2
        elif opt == "--gene":
            gene_prefix = args[i + 1]
            i += 2
        elif opt in ("--ignorePartial", "--ignore-partial"):
            ignore_partial = True
            i += 1
        elif opt == "--partialInRnaMode":
            include_partial_diff_len = int(args[i + 1])
            i += 2
        elif opt == "--partialIntronHasNoSeq":
            partial_intron_has_no_seq = True
            i += 1
        elif opt == "--intronPadding":
            intron_padding_length = int(args[i + 1])
            i += 2
        elif opt == "--dedup":
            dedup = True
            i += 1
        else:
            sys.stderr.write(f"Unknown option {opt}\n")
            return 1

    parse_dat_file(
        dat_path,
        sys.stdout,
        mode=mode,
        gene_prefix=gene_prefix,
        select_allele_file=select_allele_file,
        ignore_partial=ignore_partial,
        include_partial_diff_len=include_partial_diff_len,
        partial_intron_has_no_seq=partial_intron_has_no_seq,
        intron_padding_length=intron_padding_length,
        dedup=dedup,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
