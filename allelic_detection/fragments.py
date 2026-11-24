"""Count quality-filtered templates at one SNV in an indexed alignment."""

from collections import defaultdict
from dataclasses import dataclass

BASES = "ACGT"


@dataclass(frozen=True)
class BaseCall:
    base: str
    quality: int
    mapq: int
    end_distance: int
    reverse: bool
    barcode: str | None
    endpoints: tuple | None
    read_number: int


def mapped_endpoints(read, paired):
    if not paired:
        prime = read.reference_end - 1 if read.is_reverse else read.reference_start
        return prime, read.is_reverse
    if not read.template_length or read.next_reference_start < 0:
        return None
    if read.is_read1:
        starts = (read.reference_start, read.next_reference_start)
        strands = (read.is_reverse, read.mate_is_reverse)
    else:
        starts = (read.next_reference_start, read.reference_start)
        strands = (read.mate_is_reverse, read.is_reverse)
    return starts, abs(read.template_length), strands


def collect_calls(alignment, args, keep_barcodes, qc):
    calls = defaultdict(list)
    site = args.position - 1
    paired = args.layout == "paired"
    for read in alignment.fetch(args.contig, site, site + 1):
        qc["overlapping_records"] += 1
        if (
            read.is_unmapped
            or read.is_secondary
            or read.is_supplementary
            or read.is_qcfail
        ):
            qc["excluded_alignment_flag"] += 1
            continue
        if read.is_duplicate:
            qc["excluded_duplicate_flag"] += 1
            continue
        if (
            read.is_paired != paired
            or paired
            and (
                not read.is_proper_pair
                or read.mate_is_unmapped
                or read.next_reference_id != read.reference_id
                or read.is_read1 == read.is_read2
            )
        ):
            qc["excluded_layout_or_pair"] += 1
            continue
        if read.mapping_quality < args.mapq or (
            read.mapping_quality == 255 and not args.mapq_255_unique
        ):
            qc["excluded_mapping_quality"] += 1
            continue

        barcode = None
        if args.barcode_tag:
            barcode = (
                read.get_tag(args.barcode_tag)
                if read.has_tag(args.barcode_tag)
                else None
            )
            if (
                not barcode
                or keep_barcodes is not None
                and barcode not in keep_barcodes
            ):
                qc["excluded_barcode"] += 1
                continue

        offset = next((q for q, r in read.get_aligned_pairs() if r == site), None)
        if (
            offset is None
            or read.query_sequence is None
            or read.query_qualities is None
        ):
            qc["excluded_no_sequenced_base"] += 1
            continue
        quality = read.query_qualities[offset]
        if quality == 255 or quality < args.baseq:
            qc["excluded_base_quality"] += 1
            continue
        base = read.query_sequence[offset].upper()
        if base not in BASES:
            qc["excluded_ambiguous_base"] += 1
            continue
        if not read.query_name:
            qc["excluded_missing_read_name"] += 1
            continue
        rg = read.get_tag("RG") if read.has_tag("RG") else ""
        read_number = 1 if read.is_read1 else 2 if read.is_read2 else 0
        calls[rg, read.query_name].append(
            BaseCall(
                base,
                quality,
                read.mapping_quality,
                min(offset, read.query_length - offset - 1),
                read.is_reverse,
                barcode,
                mapped_endpoints(read, paired),
                read_number,
            )
        )
    return calls


def resolve_templates(calls, endpoint_dedup, qc):
    groups = defaultdict(list)
    for name, mates in calls.items():
        if len({mate.base for mate in mates}) != 1:
            qc["mate_base_conflict"] += 1
            continue
        if len(mates) != len({mate.read_number for mate in mates}):
            qc["ambiguous_template_names"] += 1
            continue
        if len({mate.barcode for mate in mates}) != 1:
            qc["mate_barcode_conflict"] += 1
            continue
        representative = max(mates, key=lambda m: (m.end_distance, m.quality, m.mapq))
        qc["agreeing_mate_records_collapsed"] += len(mates) - 1
        if endpoint_dedup:
            if (
                representative.endpoints is None
                or len({mate.endpoints for mate in mates}) != 1
            ):
                qc["excluded_unresolved_endpoints"] += 1
                continue
            key = representative.barcode, representative.endpoints
        else:
            key = name
        groups[key].append(representative)

    for group in groups.values():
        if len({call.base for call in group}) != 1:
            qc["endpoint_group_base_conflict"] += 1
            continue
        qc["endpoint_duplicates_collapsed"] += len(group) - 1
        yield max(group, key=lambda m: (m.end_distance, m.quality, m.mapq))
