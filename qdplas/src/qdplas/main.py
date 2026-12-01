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
from Bio import SeqIO
import pandas as pd


def __main__():
    # Entry point for the qdplas application

    print("QD-plas: Classifying contigs as plasmid or chromosomal sequences.")

    # parse cli arguments
    import argparse

    parser = argparse.ArgumentParser(
        description="QD-plas: Classifying contigs as plasmid or chromosomal sequences."
    )
    parser.add_argument("input", help="Fasta Input file containing contigs")
    parser.add_argument(
        "output", help="Output file for classification results, TSV format"
    )
    args = parser.parse_args()

    qdplas_classify(args.input, args.output)
    print(f"Classification results saved to {args.output}")
    sys.exit(0)


def parse_fasta_header(contig: str, assembler: str = "Autocycler") -> dict:
    pass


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


def parse_fasta_sequence_info(record) -> dict:
    # for each contig get sequence information
    # then get relative sequence information
    sequence_info = parse_contig_sequence_info(str(record.seq))
    # get relative length compared to the total length of all contigs
    total_length = len(record.seq)
    sequence_info["relative_length"] = (
        sequence_info["length"] / total_length if total_length > 0 else 0
    )
    # get relative GC content compared to the total GC content of all contigs
    total_gc_content = sequence_info["gc_content"] * sequence_info["length"]
    sequence_info["relative_gc_content"] = (
        sequence_info["gc_content"] / total_gc_content if total_gc_content > 0 else 0
    )
    return sequence_info


def qdplas_classify(fasta_location: str, output_file: str):
    # Read the input fasta file and extract contig information
    contig_data = []
    for record in SeqIO.parse(fasta_location, "fasta"):
        header_info = parse_fasta_header(record.description)
        sequence_info = parse_fasta_sequence_info(record)
        # combine and add fasta name as well
        combined_info = {
            **header_info,
            **sequence_info,
            "fasta_name": fasta_location,
            "contig_name": record.id,
        }
        contig_data.append(combined_info)

    # Convert to DataFrame for further processing
    df = pd.DataFrame(contig_data)

    # Classify each contig
    df["classification"] = df.apply(classify_contig, axis=1)

    # Save the classification results to the output file
    # define the relative columns
    output_columns = ["fasta_name", "contig_name", "classification"]

    output_df = df[output_columns]
    output_df.to_csv(output_file, sep="\t", index=False)


def classify_contig(contig_info: dict) -> str:
    # use the contig information to classify as plasmid or chromosomal
    # This is a placeholder implementation, replace with actual classification logic
    if 0.45 < contig_info["relative_gc_content"] < 0.55:
        return "chromosomal"
    else:
        return "plasmid"


__main__()
