#!/usr/bin/env python3
"""Step 00 QC — internal stop codon report (Plan C).

We translate each CDS OURSELVES (standard genetic code) instead of trusting
gffread's protein output. gffread silently replaces an in-frame stop codon with
'.' (verified: seqkit translate gives '*' at exactly the same positions), and a
'.' in a query makes DIAMOND 2.2.8 hang forever. So we detect the broken
transcripts from first principles and record them.

Plan C — three layers, three artifacts:
  * Annotation layer (GFF)      : keep ALL genes — they really exist.
  * Homology layer (pep)        : drop broken transcripts (gffread -V) so
                                  MCScanX / OrthoFinder never see a '.'.
  * QC record (this file)       : internal_stop.tsv — gene_id, transcript_id,
                                  stop_count — so the drop is fully traceable.

Usage:
  python3 00_internal_stop_report.py <cds.fa> <out.tsv>
"""
import sys

# --- standard genetic code (NCBI translation table 1) ------------------------
_BASES = "TCAG"
_AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {}
_i = 0
for _a in _BASES:
    for _b in _BASES:
        for _c in _BASES:
            CODON[_a + _b + _c] = _AAS[_i]
            _i += 1


def read_fasta(path):
    """Yield (name, sequence) for each record; name = first whitespace token."""
    name = None
    buf = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf)


def translate(seq):
    seq = seq.upper()
    return "".join(CODON.get(seq[i:i + 3], "X")
                   for i in range(0, len(seq) - 2, 3))


def main():
    if len(sys.argv) != 3:
        sys.exit("usage: 00_internal_stop_report.py <cds.fa> <out.tsv>")
    cds_path, out_path = sys.argv[1], sys.argv[2]

    n_total = 0
    n_bad = 0
    with open(out_path, "w") as out:
        out.write("gene_id\ttranscript_id\tstop_count\n")
        for tx, seq in read_fasta(cds_path):
            n_total += 1
            prot = translate(seq)
            # internal stops = '*' anywhere except the final (terminal) position
            internal = prot[:-1].count("*") if prot else 0
            if internal:
                n_bad += 1
                gene = tx.rsplit(".", 1)[0] if "." in tx else tx
                out.write(f"{gene}\t{tx}\t{internal}\n")

    print(f"  internal_stop.tsv: {n_bad}/{n_total} transcripts with in-frame stop")
    print(f"  -> {out_path}")


if __name__ == "__main__":
    main()
