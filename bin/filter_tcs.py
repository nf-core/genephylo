#!/usr/bin/env python3
"""Remove from a codon alignment the sequences with a long run of unreliable residues.

T-Coffee's TCS (score_ascii output, on the protein alignment) scores each residue from 0 (unreliable) to 9.
A sequence whose protein has at least --min-run consecutive residues scoring --max-score or less is likely
chimeric (a misassembled gene model, or an ORF read through into an intron): it is removed from the nucleotide
alignment. Sequences are never removed if fewer than --min-sequences would remain.
"""

import argparse
import re
import sys


def read_fasta(path):
    records = []
    with open(path) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith(">"):
                records.append([line[1:], ""])
            elif records:
                records[-1][1] += line.strip()
    return records


def residue_scores(tcs):
    """Residue scores of each sequence, in the order of the TCS file, from its alignment blocks."""
    scores = {}
    in_blocks = False
    with open(tcs) as handle:
        for line in handle:
            fields = line.split()
            # the per-sequence summary ends with the consensus line ("cons : NN"); the residue blocks follow
            if not in_blocks:
                if len(fields) == 3 and fields[0] == "cons" and fields[1] == ":":
                    in_blocks = True
                continue
            if len(fields) == 2 and fields[0] != "cons":
                scores[fields[0]] = scores.get(fields[0], "") + fields[1]
    return {name: "".join(c for c in s if c.isdigit()) for name, s in scores.items()}


def longest_low_run(scores, max_score):
    low = "".join("L" if int(c) <= max_score else "H" for c in scores)
    return max((len(run) for run in re.findall("L+", low)), default=0)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("tcs", help="TCS of the protein alignment (t_coffee -output score_ascii)")
    parser.add_argument("alignment", help="codon alignment in nucleotides (FASTA), same sequence names")
    parser.add_argument("--min-run", type=int, default=30, help="consecutive low-score residues to remove a sequence (0: no filter)")
    parser.add_argument("--max-score", type=int, default=3, help="highest residue score counted as low (0-9)")
    parser.add_argument("--min-sequences", type=int, default=3, help="sequences that must remain")
    parser.add_argument("--output", required=True, help="filtered codon alignment (FASTA)")
    parser.add_argument("--removed", required=True, help="removed sequences (TSV: sequence, longest low run)")
    args = parser.parse_args()

    records = read_fasta(args.alignment)
    scores = residue_scores(args.tcs)
    runs = {name: longest_low_run(scores.get(name, ""), args.max_score) for name, _seq in records}
    # --min-run 0 turns the filter off
    flagged = [name for name, _seq in records if args.min_run > 0 and runs[name] >= args.min_run]
    if flagged and len(records) - len(flagged) < args.min_sequences:
        print(
            f"{len(flagged)} sequence(s) with a run of at least {args.min_run} residues of TCS <= {args.max_score} "
            f"kept: removing them would leave fewer than {args.min_sequences} sequences",
            file=sys.stderr,
        )
        flagged = []

    with open(args.output, "w") as out:
        for name, seq in records:
            if name not in flagged:
                out.write(f">{name}\n")
                out.write("\n".join(seq[i : i + 60] for i in range(0, len(seq), 60)) + "\n")
    with open(args.removed, "w") as out:
        out.write("sequence\tlongest_low_tcs_run\n")
        for name in flagged:
            out.write(f"{name}\t{runs[name]}\n")


if __name__ == "__main__":
    main()
