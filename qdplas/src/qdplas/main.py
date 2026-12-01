"""
QD-plas classifies contigs as plasmid or chromosomal sequences based on their features.

It uses the following features for classification:
- Sequence features (relative k-mer frequencies, relative GC content)
- Coverage information (relative depth)
- Header info of the assembler (circular or not)
- optional GFA data (graph structure information)
- Other relevant genomic features

It is trained and evaluated on a dataset of known plasmid and chromosomal sequences, as specified in README.md.
"""

import sys
import os
import glob
from Bio import SeqIO
import pandas as pd
import re

FASTA_EXTENSIONS = (".fasta", ".fa", ".fna", ".fas", ".ffn", ".faa", ".frn")


def __main__():
    # Entry point for the qdplas application

    print("QD-plas: Classifying contigs as plasmid or chromosomal sequences.")

    # parse cli arguments
    import argparse

    parser = argparse.ArgumentParser(
        description="QD-plas: Classifying contigs as plasmid or chromosomal sequences."
    )
    parser.add_argument("input_dir", help="Folder containing FASTA files with contigs")
    parser.add_argument(
        "output", help="Output file for classification results, TSV format"
    )
    args = parser.parse_args()

    if not os.path.isdir(args.input_dir):
        print(f"Error: '{args.input_dir}' is not a directory.", file=sys.stderr)
        sys.exit(1)

    qdplas_classify_folder(args.input_dir, args.output)
    print(f"Classification results saved to {args.output}")
    sys.exit(0)


def get_fasta_files(input_dir: str) -> list:
    # collect all FASTA files in the folder (non-recursive, sorted for reproducibility)
    fasta_files = []
    for filename in sorted(os.listdir(input_dir)):
        path = os.path.join(input_dir, filename)
        if os.path.isfile(path) and filename.lower().endswith(FASTA_EXTENSIONS):
            fasta_files.append(path)
    if not fasta_files:
        print(f"Warning: no FASTA files found in '{input_dir}'.", file=sys.stderr)
    return fasta_files


def parse_fasta_header(header:str) -> dict:
    plasmid_or_genome = re.search(r"plasmid|chromosome", header, re.IGNORECASE)
    b = 0 if plasmid_or_genome == "chromosome" else 1
    return {"header_classification": b}


def parse_contig_sequence_info(sequence: str) -> dict:
    # Example parser for fasta sequence information
    # Modify this function based on the actual sequence features you want to extract
    sequence_info = {}
    sequence_info["length"] = len(sequence)
    sequence_info["gc_content"] = (
        (sequence.count("G") + sequence.count("C")) / len(sequence)
        if len(sequence) > 0
        else 0
    )
    return sequence_info


def parse_fasta_sequence_info(fasta_location) -> dict:
    # for each contig get sequence information
    # then get relative sequence information
    contig_infos = {}

    for record in SeqIO.parse(fasta_location, "fasta"):
        name = record.id
        length = len(record.seq)
        gc_content = (
            (record.seq.count("G") + record.seq.count("C")) / len(record.seq)
            if len(record.seq) > 0
            else 0
        )
        contig_infos[name] = {
            "length": length,
            "gc_content": gc_content,
        }
    # weighted with sequence length the total gc content
    total_gc_content = (
        sum(
            contig_infos[name]["gc_content"] * contig_infos[name]["length"]
            for name in contig_infos
        )
        / sum(contig_infos[name]["length"] for name in contig_infos)
        if contig_infos
        else 0
    )
    for name in contig_infos:
        contig_infos[name]["relative_gc_content"] = (
            contig_infos[name]["gc_content"] / total_gc_content
            if total_gc_content > 0
            else 0
        )
        contig_infos[name]["relative_length"] = (
            contig_infos[name]["length"]
            / sum(contig_infos[n]["length"] for n in contig_infos)
            if contig_infos
            else 0
        )

    return contig_infos


def qdplas_classify_folder(input_dir: str, output_file: str):
    # Process every FASTA file in the folder and write one combined table
    fasta_files = get_fasta_files(input_dir)
    all_rows = []
    for fasta_location in fasta_files:
        all_rows.extend(classify_fasta_file(fasta_location))

    df = pd.DataFrame(all_rows)
    df.to_csv(output_file, sep="\t", index=False)


def classify_fasta_file(fasta_location: str) -> list:
    # Classify all contigs in a single FASTA file and return a list of row dicts
    contig_data = []
    sequence_infos = parse_fasta_sequence_info(fasta_location)

    for record in SeqIO.parse(fasta_location, "fasta"):
        header_info = parse_fasta_header(record.description)
        sequence_info = sequence_infos.get(record.id, {})
        combined_info = {
            **header_info,
            **sequence_info,
            "fasta_name": os.path.basename(fasta_location),
            "contig_name": record.id,
        }
        contig_data.append(combined_info)

    if not contig_data:
        return []

    df = pd.DataFrame(contig_data)
    df = classify_plasmids(df)
    return df.to_dict("records")


def classify_plasmids(contig_infos: pd.DataFrame) -> pd.DataFrame:
    # use the rf_classifier made in train.py to classify the contig as plasmid or chromosomal


    # make sure the df is in the correct format for the classifier
    features = ["length", "relative_length", "gc_content", "relative_gc_content"]
    X = contig_infos[features]

    # For now, classify everything as chromosomic
    contig_infos["classification"] = 0
    return contig_infos

    import joblib
    clf = joblib.load("models/rf_classifier.pkl")
    predictions = clf.predict(X)

    # Add poredictions to original df and return
    contig_infos["classification"] = predictions
    return contig_infos

if __name__ == "__main__":
    __main__()
