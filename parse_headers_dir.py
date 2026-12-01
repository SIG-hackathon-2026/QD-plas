#!/usr/bin/env python3
"""
    python parse_fasta_folder.py /pad/naar/folder -r -o resultaten.csv
"""
import argparse
import csv
import gzip
from pathlib import Path

EXTENSIONS = {".fasta", ".fa", ".fna", ".fas"}


def parse_header(header):
    parts = header.lstrip(">").strip().split()
    info = {"id": parts[0] if parts else ""}
    for part in parts[1:]:
        if "=" in part:
            key, value = part.split("=", 1)
            info[key] = value
    return info


def finish(info, seq_parts):
    seq = "".join(seq_parts).upper()
    gc = seq.count("G") + seq.count("C")
    info["gc_count"] = gc
    info["length_seq"] = len(seq)
    info["gc_percent"] = round(gc / len(seq) * 100, 2) if seq else 0
    if "depth" in info:
        try:
            info["depth"] = float(info["depth"].rstrip("x"))
        except ValueError:
            pass  # laat de originele waarde staan als het niet te parsen is
    return info


def open_any(path):
    """Opent gewone en .gz bestanden."""
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return open(path)


def parse_fasta(path):
    results = []
    info, seq_parts = None, []
    with open_any(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if info is not None:
                    results.append(finish(info, seq_parts))
                info, seq_parts = parse_header(line), []
            elif line:
                seq_parts.append(line)
        if info is not None:
            results.append(finish(info, seq_parts))
    return results


def find_fastas(folder, recursive=False):
    pattern = "**/*" if recursive else "*"
    files = []
    for p in sorted(Path(folder).glob(pattern)):
        suffixes = p.suffixes
        # ondersteun ook .fasta.gz
        ext = suffixes[-2] if p.suffix == ".gz" and len(suffixes) >= 2 else p.suffix
        if p.is_file() and ext.lower() in EXTENSIONS:
            files.append(p)
    return files


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folder", help="folder met FASTA-bestanden")
    ap.add_argument("-r", "--recursive", action="store_true",
                    help="zoek ook in submappen")
    ap.add_argument("-o", "--output", help="schrijf alles naar een CSV-bestand")
    args = ap.parse_args()

    folder = Path(args.folder)
    if not folder.is_dir():
        ap.error(f"{folder} is geen folder")

    files = find_fastas(folder, args.recursive)
    if not files:
        ap.error(f"geen FASTA-bestanden gevonden in {folder}")

    rows = []
    for path in files:
        contigs = parse_fasta(path)
        for contig in contigs:
            contig["file"] = path.name
            print(contig)
            rows.append(contig)

    if args.output:
        # alle mogelijke kolommen, met 'file' en 'id' vooraan
        fields = ["file", "id"]
        for row in rows:
            for key in row:
                if key not in fields:
                    fields.append(key)
        with open(args.output, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)
        print(f"\nCSV geschreven naar {args.output}")


if __name__ == "__main__":
    main()