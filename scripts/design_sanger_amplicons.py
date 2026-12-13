#!/usr/bin/env python3
"""Design genomic PCR and Sanger primers around one-based cut coordinates."""

from __future__ import annotations

import argparse
import csv
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

try:
    import primer3
except ImportError as exc:
    raise SystemExit("primer3-py is required: install the 'primer3-py' package") from exc


DNA = set("ACGT")


@dataclass(frozen=True)
class Guide:
    name: str
    chrom: str
    cut: int


@dataclass
class Primer:
    name: str
    role: str
    sequence: str
    tm: float
    gc: float
    hairpin_tm: float
    homodimer_tm: float


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--guides", required=True, type=Path)
    parser.add_argument("--reference", required=True, type=Path)
    parser.add_argument("--output-prefix", required=True, type=Path)
    parser.add_argument("--chrom", help="Default chromosome when CSV has no chrom column")
    parser.add_argument("--ispcr", type=Path, help="Path to UCSC isPcr")
    parser.add_argument("--max-amplicon-bp", type=int, default=2500)
    parser.add_argument("--min-amplicon-bp", type=int, default=400)
    parser.add_argument("--sanger-min-bp", type=int, default=150)
    parser.add_argument("--sanger-max-bp", type=int, default=700)
    parser.add_argument("--search-flank-bp", type=int, default=900)
    parser.add_argument("--num-candidates", type=int, default=100)
    parser.add_argument("--ispcr-max-size", type=int, default=5000)
    return parser.parse_args()


class FastaIndex:
    def __init__(self, fasta: Path):
        self.fasta = fasta
        self.fai = Path(str(fasta) + ".fai")
        if not fasta.exists():
            raise FileNotFoundError(f"Reference FASTA not found: {fasta}")
        if not self.fai.exists():
            raise FileNotFoundError(f"FASTA index not found: {self.fai}")
        self.records: dict[str, tuple[int, int, int, int]] = {}
        with self.fai.open() as handle:
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                if len(fields) >= 5:
                    self.records[fields[0]] = tuple(map(int, fields[1:5]))

    def resolve_chrom(self, chrom: str) -> str:
        if chrom in self.records:
            return chrom
        alternatives = [chrom.removeprefix("chr"), f"chr{chrom}"]
        for candidate in alternatives:
            if candidate in self.records:
                return candidate
        raise ValueError(f"Chromosome {chrom!r} is absent from {self.fai}")

    def fetch(self, chrom: str, start0: int, end0: int) -> str:
        chrom = self.resolve_chrom(chrom)
        length, offset, line_bases, line_width = self.records[chrom]
        start0 = max(0, start0)
        end0 = min(length, end0)
        if start0 >= end0:
            raise ValueError(f"Invalid interval {chrom}:{start0}-{end0}")
        chunks: list[str] = []
        pos = start0
        with self.fasta.open("rb") as handle:
            while pos < end0:
                line_index, column = divmod(pos, line_bases)
                take = min(end0 - pos, line_bases - column)
                handle.seek(offset + line_index * line_width + column)
                chunks.append(handle.read(take).decode("ascii"))
                pos += take
        sequence = "".join(chunks).upper()
        if set(sequence) - set("ACGTN"):
            raise ValueError(f"Unexpected reference symbols in {chrom}:{start0}-{end0}")
        return sequence


def load_guides(path: Path, default_chrom: str | None, fasta: FastaIndex) -> list[Guide]:
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames:
            raise ValueError("Guide CSV has no header")
        required = {"guide", "position"}
        missing = required - set(reader.fieldnames)
        if missing:
            raise ValueError(f"Guide CSV missing columns: {', '.join(sorted(missing))}")
        guides = []
        for row_number, row in enumerate(reader, start=2):
            chrom = (row.get("chrom") or default_chrom or "").strip()
            if not chrom:
                raise ValueError(f"Missing chromosome on CSV row {row_number}")
            chrom = fasta.resolve_chrom(chrom)
            try:
                cut = int(row["position"])
            except (TypeError, ValueError) as exc:
                raise ValueError(f"Invalid position on CSV row {row_number}") from exc
            guides.append(Guide(row["guide"].strip(), chrom, cut))
    if not guides:
        raise ValueError("Guide CSV contains no guides")
    if len({(g.chrom, g.cut, g.name) for g in guides}) != len(guides):
        raise ValueError("Guide CSV contains duplicate guide/chromosome/position rows")
    return sorted(guides, key=lambda item: (item.chrom, item.cut, item.name))


def group_guides(
    guides: list[Guide], max_amplicon: int, sanger_min: int, primer_max_len: int = 26
) -> list[list[Guide]]:
    groups: list[list[Guide]] = []
    current: list[Guide] = []
    for guide in guides:
        if not current or guide.chrom != current[0].chrom:
            if current:
                groups.append(current)
            current = [guide]
            continue
        proposed = current + [guide]
        span = proposed[-1].cut - proposed[0].cut
        required = span + 2 * (sanger_min + primer_max_len)
        if required <= max_amplicon:
            current = proposed
        else:
            groups.append(current)
            current = [guide]
    if current:
        groups.append(current)
    return groups


def gc_percent(sequence: str) -> float:
    return 100.0 * sum(base in "GC" for base in sequence) / len(sequence)


def reverse_complement(sequence: str) -> str:
    return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def thermo_primer(name: str, role: str, sequence: str) -> Primer:
    sequence = sequence.upper()
    hairpin = primer3.calc_hairpin(sequence)
    homodimer = primer3.calc_homodimer(sequence)
    return Primer(
        name=name,
        role=role,
        sequence=sequence,
        tm=float(primer3.calc_tm(sequence)),
        gc=gc_percent(sequence),
        hairpin_tm=float(hairpin.tm if hairpin.structure_found else 0.0),
        homodimer_tm=float(homodimer.tm if homodimer.structure_found else 0.0),
    )


def candidate_score(
    result: dict,
    index: int,
    window_start0: int,
    guides: list[Guide],
    sanger_min: int,
    sanger_max: int,
) -> tuple[float, dict]:
    left_start, left_len = result[f"PRIMER_LEFT_{index}"]
    right_rightmost, right_len = result[f"PRIMER_RIGHT_{index}"]
    product_start0 = window_start0 + left_start
    product_end0 = window_start0 + right_rightmost + 1
    forward_3p = product_start0 + left_len
    reverse_3p = product_end0 - right_len + 1
    distances: dict[str, tuple[int, int, int]] = {}
    geometry_penalty = 0.0
    for guide in guides:
        forward_distance = guide.cut - forward_3p
        reverse_distance = reverse_3p - guide.cut
        valid = [d for d in (forward_distance, reverse_distance) if d >= 0]
        nearest = min(valid) if valid else -1
        distances[guide.name] = (forward_distance, reverse_distance, nearest)
        if nearest < 100:
            geometry_penalty += 10000 + max(0, 100 - nearest) * 100
        elif nearest < sanger_min:
            geometry_penalty += (sanger_min - nearest) * 20
        elif nearest > sanger_max:
            geometry_penalty += (nearest - sanger_max) * 5
        else:
            ideal = 300
            geometry_penalty += abs(nearest - ideal) * 0.05
    pair_penalty = float(result.get(f"PRIMER_PAIR_{index}_PENALTY", 0.0))
    product_size = int(result[f"PRIMER_PAIR_{index}_PRODUCT_SIZE"])
    score = geometry_penalty + pair_penalty + product_size * 0.0001
    return score, {
        "left_start": left_start,
        "left_len": left_len,
        "right_rightmost": right_rightmost,
        "right_len": right_len,
        "product_start0": product_start0,
        "product_end0": product_end0,
        "forward_3p": forward_3p,
        "reverse_3p": reverse_3p,
        "distances": distances,
        "product_size": product_size,
    }


def design_pair(
    fasta: FastaIndex,
    guides: list[Guide],
    group_number: int,
    args: argparse.Namespace,
) -> tuple[dict, Primer, Primer, str]:
    chrom = guides[0].chrom
    chrom_length = fasta.records[chrom][0]
    min_cut = guides[0].cut
    max_cut = guides[-1].cut
    window_start0 = max(0, min_cut - args.search_flank_bp - 1)
    window_end0 = min(chrom_length, max_cut + args.search_flank_bp)
    template = fasta.fetch(chrom, window_start0, window_end0)
    target_start = min_cut - 1 - window_start0
    target_len = max_cut - min_cut + 1
    left_region_len = target_start - args.sanger_min_bp
    right_region_start = target_start + target_len + args.sanger_min_bp
    right_region_len = len(template) - right_region_start
    if left_region_len < 26 or right_region_len < 26:
        raise RuntimeError(f"Not enough flanking reference around group {group_number}")
    min_product = max(
        args.min_amplicon_bp,
        (max_cut - min_cut) + 2 * (args.sanger_min_bp + 20),
    )
    if min_product > args.max_amplicon_bp:
        raise RuntimeError(f"Guide group {group_number} cannot fit the requested amplicon size")
    seq_args = {
        "SEQUENCE_ID": f"group_{group_number}",
        "SEQUENCE_TEMPLATE": template,
        "SEQUENCE_TARGET": [target_start, target_len],
        "SEQUENCE_PRIMER_PAIR_OK_REGION_LIST": [
            [0, left_region_len, right_region_start, right_region_len]
        ],
    }
    global_args = {
        "PRIMER_TASK": "generic",
        "PRIMER_PICK_LEFT_PRIMER": 1,
        "PRIMER_PICK_RIGHT_PRIMER": 1,
        "PRIMER_NUM_RETURN": args.num_candidates,
        "PRIMER_OPT_SIZE": 22,
        "PRIMER_MIN_SIZE": 20,
        "PRIMER_MAX_SIZE": 26,
        "PRIMER_OPT_TM": 62.0,
        "PRIMER_MIN_TM": 59.0,
        "PRIMER_MAX_TM": 65.0,
        "PRIMER_MIN_GC": 40.0,
        "PRIMER_MAX_GC": 65.0,
        "PRIMER_MAX_POLY_X": 4,
        "PRIMER_MAX_NS_ACCEPTED": 0,
        "PRIMER_PRODUCT_SIZE_RANGE": [[min_product, args.max_amplicon_bp]],
        "PRIMER_MAX_HAIRPIN_TH": 45.0,
        "PRIMER_MAX_SELF_ANY_TH": 45.0,
        "PRIMER_MAX_SELF_END_TH": 35.0,
        "PRIMER_PAIR_MAX_COMPL_ANY_TH": 45.0,
        "PRIMER_PAIR_MAX_COMPL_END_TH": 35.0,
    }
    result = primer3.bindings.design_primers(seq_args, global_args)
    returned = int(result.get("PRIMER_PAIR_NUM_RETURNED", 0))
    if returned == 0:
        explain = result.get("PRIMER_PAIR_EXPLAIN", "no explanation")
        raise RuntimeError(f"Primer3 found no pair for group {group_number}: {explain}")
    ranked = [
        candidate_score(
            result,
            index,
            window_start0,
            guides,
            args.sanger_min_bp,
            args.sanger_max_bp,
        )
        for index in range(returned)
    ]
    _, geometry = min(ranked, key=lambda item: item[0])
    chosen_index = ranked.index(min(ranked, key=lambda item: item[0]))
    forward_seq = result[f"PRIMER_LEFT_{chosen_index}_SEQUENCE"]
    reverse_seq = result[f"PRIMER_RIGHT_{chosen_index}_SEQUENCE"]
    base_name = f"{chrom}_amp{group_number}_" + "_".join(g.name for g in guides)
    forward = thermo_primer(f"{base_name}_F", "PCR", forward_seq)
    reverse = thermo_primer(f"{base_name}_R", "PCR", reverse_seq)
    heterodimer = primer3.calc_heterodimer(forward_seq, reverse_seq)
    geometry["heterodimer_tm"] = float(
        heterodimer.tm if heterodimer.structure_found else 0.0
    )
    geometry["chrom"] = chrom
    geometry["amplicon_id"] = base_name
    geometry["guides"] = guides
    return geometry, forward, reverse, template


def oligo_ok(sequence: str) -> bool:
    if set(sequence) - DNA:
        return False
    if any(base * 5 in sequence for base in "ACGT"):
        return False
    return True


def internal_candidates(
    fasta: FastaIndex,
    guide: Guide,
    direction: str,
    min_distance: int,
    max_distance: int,
) -> list[tuple[float, str, int]]:
    candidates: list[tuple[float, str, int]] = []
    if direction == "F":
        region_start0 = max(0, guide.cut - max_distance - 30)
        region_end0 = guide.cut - min_distance
    else:
        region_start0 = guide.cut + min_distance - 1
        region_end0 = guide.cut + max_distance + 30
    sequence = fasta.fetch(guide.chrom, region_start0, region_end0)
    for length in range(20, 27):
        for offset in range(0, len(sequence) - length + 1):
            genomic_start0 = region_start0 + offset
            raw = sequence[offset : offset + length]
            oligo = raw if direction == "F" else reverse_complement(raw)
            if not oligo_ok(oligo):
                continue
            tm = float(primer3.calc_tm(oligo))
            gc = gc_percent(oligo)
            if not (59.0 <= tm <= 65.0 and 40.0 <= gc <= 65.0):
                continue
            hairpin = primer3.calc_hairpin(oligo)
            homodimer = primer3.calc_homodimer(oligo)
            hairpin_tm = float(hairpin.tm if hairpin.structure_found else 0.0)
            homodimer_tm = float(homodimer.tm if homodimer.structure_found else 0.0)
            if hairpin_tm > 45.0 or homodimer_tm > 45.0:
                continue
            if direction == "F":
                primer_3p = genomic_start0 + length
                distance = guide.cut - primer_3p
            else:
                primer_3p = genomic_start0 + 1
                distance = primer_3p - guide.cut
            score = (
                abs(tm - 62.0)
                + abs(gc - 50.0) * 0.04
                + max(0.0, hairpin_tm - 30.0) * 0.2
                + max(0.0, homodimer_tm - 30.0) * 0.2
                + abs(distance - 300) * 0.01
            )
            candidates.append((score, oligo, distance))
    return sorted(candidates, key=lambda item: item[0])


def design_internal_primer(
    fasta: FastaIndex,
    guide: Guide,
    amplicon_sequence: str,
    args: argparse.Namespace,
) -> tuple[Primer, int] | None:
    for direction in ("F", "R"):
        for _, sequence, distance in internal_candidates(
            fasta,
            guide,
            direction,
            args.sanger_min_bp,
            args.sanger_max_bp,
        ):
            if amplicon_sequence.count(sequence) + amplicon_sequence.count(
                reverse_complement(sequence)
            ) != 1:
                continue
            primer = thermo_primer(
                f"{guide.name}_internal_{direction}",
                "SEQUENCING_ONLY",
                sequence,
            )
            return primer, distance
    return None


def write_csv(path: Path, fieldnames: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def run_ispcr(
    executable: Path,
    reference: Path,
    query_path: Path,
    hits_path: Path,
    max_size: int,
) -> None:
    command = [
        str(executable),
        str(reference),
        str(query_path),
        str(hits_path),
        f"-maxSize={max_size}",
        "-minPerfect=15",
        "-minGood=15",
        "-out=bed",
    ]
    subprocess.run(command, check=True)


def parse_ispcr_hits(path: Path) -> dict[str, list[tuple[str, int, int]]]:
    hits: dict[str, list[tuple[str, int, int]]] = {}
    if not path.exists():
        return hits
    with path.open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 4:
                hits.setdefault(fields[3], []).append(
                    (fields[0], int(fields[1]), int(fields[2]))
                )
    return hits


def main() -> int:
    args = parse_args()
    if args.sanger_min_bp < 100:
        raise SystemExit("--sanger-min-bp must be at least 100")
    fasta = FastaIndex(args.reference)
    guides = load_guides(args.guides, args.chrom, fasta)
    groups = group_guides(
        guides, args.max_amplicon_bp, args.sanger_min_bp
    )
    prefix = args.output_prefix
    prefix.parent.mkdir(parents=True, exist_ok=True)
    amplicon_rows: list[dict] = []
    order_rows: list[dict] = []
    fasta_records: list[tuple[str, str]] = []
    query_rows: list[tuple[str, str, str]] = []
    amplicon_models: list[dict] = []

    for group_number, group in enumerate(groups, start=1):
        geometry, forward, reverse, _ = design_pair(
            fasta, group, group_number, args
        )
        amplicon_sequence = fasta.fetch(
            geometry["chrom"],
            geometry["product_start0"],
            geometry["product_end0"],
        )
        guide_calls: list[str] = []
        internal_primers: list[tuple[Primer, int, str]] = []
        for guide in group:
            forward_distance, reverse_distance, nearest = geometry["distances"][
                guide.name
            ]
            usable = [
                ("F", forward_distance),
                ("R", reverse_distance),
            ]
            usable = [
                item
                for item in usable
                if args.sanger_min_bp <= item[1] <= args.sanger_max_bp
            ]
            if usable:
                direction, distance = min(usable, key=lambda item: item[1])
                guide_calls.append(f"{guide.name}:{direction}:{distance}:preferred")
            else:
                internal = design_internal_primer(
                    fasta, guide, amplicon_sequence, args
                )
                if internal:
                    primer, distance = internal
                    internal_primers.append((primer, distance, guide.name))
                    guide_calls.append(
                        f"{guide.name}:internal:{distance}:preferred"
                    )
                else:
                    status = "borderline" if nearest >= 100 else "failed"
                    direction = "F" if forward_distance <= reverse_distance else "R"
                    guide_calls.append(
                        f"{guide.name}:{direction}:{nearest}:{status}"
                    )

        query_rows.append(
            (geometry["amplicon_id"], forward.sequence, reverse.sequence)
        )
        amplicon_models.append(geometry)
        for primer in (forward, reverse):
            order_rows.append(
                {
                    "primer_id": primer.name,
                    "amplicon_id": geometry["amplicon_id"],
                    "role": primer.role,
                    "sequence_5to3": primer.sequence,
                    "length_nt": len(primer.sequence),
                    "tm_c": f"{primer.tm:.2f}",
                    "gc_percent": f"{primer.gc:.1f}",
                    "hairpin_tm_c": f"{primer.hairpin_tm:.2f}",
                    "homodimer_tm_c": f"{primer.homodimer_tm:.2f}",
                }
            )
            fasta_records.append((primer.name, primer.sequence))
        for primer, _, _ in internal_primers:
            order_rows.append(
                {
                    "primer_id": primer.name,
                    "amplicon_id": geometry["amplicon_id"],
                    "role": primer.role,
                    "sequence_5to3": primer.sequence,
                    "length_nt": len(primer.sequence),
                    "tm_c": f"{primer.tm:.2f}",
                    "gc_percent": f"{primer.gc:.1f}",
                    "hairpin_tm_c": f"{primer.hairpin_tm:.2f}",
                    "homodimer_tm_c": f"{primer.homodimer_tm:.2f}",
                }
            )
            fasta_records.append((primer.name, primer.sequence))
        amplicon_rows.append(
            {
                "amplicon_id": geometry["amplicon_id"],
                "chrom": geometry["chrom"],
                "start_1based": geometry["product_start0"] + 1,
                "end_1based": geometry["product_end0"],
                "product_bp": geometry["product_size"],
                "guides": ";".join(g.name for g in group),
                "cut_positions": ";".join(str(g.cut) for g in group),
                "forward_primer": forward.sequence,
                "reverse_primer": reverse.sequence,
                "forward_tm_c": f"{forward.tm:.2f}",
                "reverse_tm_c": f"{reverse.tm:.2f}",
                "forward_gc_percent": f"{forward.gc:.1f}",
                "reverse_gc_percent": f"{reverse.gc:.1f}",
                "heterodimer_tm_c": f"{geometry['heterodimer_tm']:.2f}",
                "sanger_reads": ";".join(guide_calls),
                "specificity_status": "not_tested",
                "ispcr_hit_count": "",
                "ispcr_hits": "",
            }
        )

    query_path = Path(f"{prefix}_ispcr_query.tsv")
    with query_path.open("w") as handle:
        for name, forward, reverse in query_rows:
            handle.write(f"{name}\t{forward}\t{reverse}\n")

    hits_path = Path(f"{prefix}_ispcr_hits.bed")
    executable = args.ispcr or (
        Path(shutil.which("isPcr")) if shutil.which("isPcr") else None
    )
    if executable:
        if not executable.exists():
            raise SystemExit(f"isPcr executable not found: {executable}")
        run_ispcr(
            executable,
            args.reference,
            query_path,
            hits_path,
            args.ispcr_max_size,
        )
        hits = parse_ispcr_hits(hits_path)
        for row, model in zip(amplicon_rows, amplicon_models):
            pair_hits = hits.get(row["amplicon_id"], [])
            expected = (
                model["chrom"],
                model["product_start0"],
                model["product_end0"],
            )
            row["ispcr_hit_count"] = len(pair_hits)
            row["ispcr_hits"] = ";".join(
                f"{chrom}:{start + 1}-{end}" for chrom, start, end in pair_hits
            )
            if len(pair_hits) == 1 and pair_hits[0] == expected:
                row["specificity_status"] = "one_expected_product"
            elif len(pair_hits) == 0:
                row["specificity_status"] = "zero_products_review"
            else:
                row["specificity_status"] = "multiple_or_unexpected_products"

    write_csv(
        Path(f"{prefix}_amplicons.csv"),
        [
            "amplicon_id",
            "chrom",
            "start_1based",
            "end_1based",
            "product_bp",
            "guides",
            "cut_positions",
            "forward_primer",
            "reverse_primer",
            "forward_tm_c",
            "reverse_tm_c",
            "forward_gc_percent",
            "reverse_gc_percent",
            "heterodimer_tm_c",
            "sanger_reads",
            "specificity_status",
            "ispcr_hit_count",
            "ispcr_hits",
        ],
        amplicon_rows,
    )
    write_csv(
        Path(f"{prefix}_order.csv"),
        [
            "primer_id",
            "amplicon_id",
            "role",
            "sequence_5to3",
            "length_nt",
            "tm_c",
            "gc_percent",
            "hairpin_tm_c",
            "homodimer_tm_c",
        ],
        order_rows,
    )
    with Path(f"{prefix}_primers.fasta").open("w") as handle:
        for name, sequence in fasta_records:
            handle.write(f">{name}\n{sequence}\n")

    print(f"Designed {len(amplicon_rows)} amplicon(s) for {len(guides)} guide(s).")
    for row in amplicon_rows:
        print(
            f"{row['amplicon_id']}: {row['product_bp']} bp; "
            f"{row['specificity_status']}; {row['sanger_reads']}"
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
