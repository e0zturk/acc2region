"""
resolve_gene.py
Resolve the Ensembl gene ID (ENSG) of one or more human genes.

Input modes (exactly one is required):
  -manual : interactive; type accession number(s) or paste a sequence in the terminal
  -fa     : FASTA file (single or multi-record, protein or DNA). Every sequence is
            identified by BLAST; the best human RefSeq hit is then resolved like an accession.
  -l      : list file (.txt one ID per line, or .tsv / .csv with a column of IDs)

Accession numbers may come from RefSeq, GenBank/ENA/DDBJ, Ensembl or UniProt.
UniProt entries are resolved with their cross-reference to NCBI Gene.
Sequences are identified by BLAST at EMBL-EBI (protein: UniProtKB human, DNA: ENA standard human).

Output: a table of input ID -> ENSG, used by get_region.py (part of acc2region).
"""

import argparse
import re
import sys

VERSION = "2026-12-24.1"      # shown on screen and in the output table: tells which file was run

# ---------------------------------------------------------------------------
# 1. Command-line arguments
# ---------------------------------------------------------------------------
args = None      # set by main(); the BLAST and output functions read their options from it


def parse_args(argv=None):
    """Read the command line. Kept in a function so that other programs (e.g. pqsgui) can import
    the functions of this file without running it."""
    arg = argparse.ArgumentParser(
        description="Resolve Ensembl gene IDs (ENSG) from accessions, FASTA files or ID lists.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )

    # --- input mode: one and only one -------------------------------------------
    mode = arg.add_mutually_exclusive_group(required=True)
    mode.add_argument("-manual", action="store_true",
                      help="Interactive input: type accession number(s) or paste a sequence")
    mode.add_argument("-fa", "--fasta", metavar="FILE",
                      help="FASTA file (one or more records)")
    mode.add_argument("-l", "--list", metavar="FILE",
                      help="ID list file: .txt (one ID per line), .tsv or .csv")

    # --- options for sequences (-fa, -manual) and BLAST --------------------------------
    arg.add_argument("-t", "--seqtype", choices=["auto", "protein", "nucleotide"], default="auto",
                     help="Sequence type of a FASTA file / pasted sequence (default: auto-detect)")
    arg.add_argument("--min-identity", type=float, default=99.0,
                     help="Minimum BLAST identity (%%) to accept a hit (default: 99)")
    arg.add_argument("--min-coverage", type=float, default=90.0,
                     help="Minimum share (%%) of the query covered by the hit (default: 90)")
    arg.add_argument("--blast-timeout", type=float, default=10, metavar="MIN",
                     help="Time limit for one BLAST search at EMBL-EBI, in minutes (default: 10)")

    # --- options for -l -------------------------------------------------------------
    arg.add_argument("-col", "--column", metavar="NAME|NUMBER",
                     help="Column holding the IDs: its name or its number, 1 = first "
                          "(default: the column with the most accession numbers)")
    arg.add_argument("-sep", "--separator", choices=["auto", "tab", "comma", "semicolon", "pipe"],
                     default="auto", help="Column separator of the list file (default: auto-detect)")

    # --- general -------------------------------------------------------------------
    arg.add_argument("-o", "--output", default="resolved_genes.tsv",
                     help="Output table (default: resolved_genes.tsv)")
    arg.add_argument("-r", "--raw", default="raw_dir",
                     help="Folder for BLAST results and downloaded sequences (default: raw_dir)")
    arg.add_argument("-mail", "--email", default=None,
                     help="E-mail for NCBI services (NCBI asks every user to give one)")
    arg.add_argument("-key", "--api-key", default=None,
                     help="NCBI API key (optional; allows 10 instead of 3 requests per second)")
    arg.add_argument("--check", action="store_true",
                     help="Show the IDs that were read and ask for confirmation before resolving")

    arg.add_argument("--version", action="version", version=f"resolve_gene.py {VERSION}")
    a = arg.parse_args(argv)

    # --- checks that argparse cannot do by itself ------------------------------------
    if (a.column or a.separator != "auto") and not a.list:
        arg.error("-col and -sep can only be used together with -l")
    if a.seqtype != "auto" and not (a.fasta or a.manual):
        arg.error("-t can only be used together with -fa or -manual")
    if a.list and a.list.lower().endswith((".xlsx", ".xls")):
        arg.error("Excel files are not accepted. In Excel use 'Save As -> CSV' and give the .csv file.")
    if a.fasta and not a.email:
        arg.error("-mail is required with -fa: the BLAST service at EMBL-EBI needs an e-mail address")
    if not a.email:
        print("WARNING: no -mail given. NCBI may slow down or refuse requests; BLAST at EBI will not work.",
              file=sys.stderr)
    return a


# ---------------------------------------------------------------------------
# 2. Helper functions
# ---------------------------------------------------------------------------

# Shapes of accession numbers, taken from the public naming rules of each database.
# They only answer "could this be an accession?" and tell where to ask about it.
# What the record really is (gene, chromosome, organism ...) is decided later by NCBI / Ensembl.
#   \d = digit, [A-Z]{2} = two capital letters, (\.\d+)? = optional version such as ".6"
ACCESSION_SHAPES = {
    "Ensembl": r"ENS[A-Z]*[GTPE]\d{11}(\.\d+)?",          # ENSG / ENST / ENSP, also other species
    "RefSeq":  r"[A-Z]{2}_[A-Z]*\d{5,}(\.\d+)?",          # NM_, NP_, NR_, XM_, NC_, NG_, WP_ ...
    # UniProt is checked before INSDC: a few shapes (e.g. P04637) fit both rules.
    # This is only a first guess; the resolver asks the other database if this one fails.
    "UniProt": r"([OPQ]\d[A-Z\d]{3}\d|[A-NR-Z]\d([A-Z][A-Z\d]{2}\d){1,2})(-\d+)?",
    "INSDC":   r"([A-Z]\d{5}|[A-Z]{2}\d{6}|[A-Z]{2}\d{8}"  # GenBank/ENA/DDBJ nucleotide
               r"|[A-Z]{3}\d{5}|[A-Z]{3}\d{7}"             # GenBank/ENA/DDBJ protein
               r"|[A-Z]{4,6}\d{8,10})(\.\d+)?",           # WGS / TSA records
}


def accession_family(acc):
    """Return 'Ensembl', 'RefSeq', 'INSDC' or 'UniProt' if the text has the shape of an
    accession of that database, otherwise None."""
    acc = acc.strip().upper()
    for family, shape in ACCESSION_SHAPES.items():
        if re.fullmatch(shape, acc):
            return family
    return None


def decode_text(raw, path):
    """
    Bytes of a text file -> (text, name of the encoding).
    Handles UTF-8 (with/without BOM), UTF-16/UTF-32 with BOM (e.g. Windows PowerShell '>' output)
    and, as a last resort, Windows Turkish (cp1254, old Excel CSV) with a warning.
    Stops with an error for binary files (Excel, Word, images ...).
    """
    import codecs
    for bom, enc in ((codecs.BOM_UTF32_LE, "utf-32"), (codecs.BOM_UTF32_BE, "utf-32"),
                     (codecs.BOM_UTF8, "utf-8-sig"),
                     (codecs.BOM_UTF16_LE, "utf-16"), (codecs.BOM_UTF16_BE, "utf-16")):
        if raw.startswith(bom):
            try:
                return raw.decode(enc), enc.upper().replace("-SIG", "")
            except UnicodeDecodeError:
                sys.exit(f"ERROR: {path}: damaged {enc} text.")
    if b"\x00" in raw[:8192]:                       # zero bytes without a BOM = binary file
        sys.exit(f"ERROR: {path} is not a plain-text file (Excel/Word/image?). Save it as .csv/.tsv/.txt/.fasta.")
    try:
        return raw.decode("utf-8"), "UTF-8"
    except UnicodeDecodeError:
        pass
    print(f"WARNING: {path} is not UTF-8; it was read as Windows-1254 (Turkish). "
          f"If letters look wrong, save the file as UTF-8.", file=sys.stderr)
    try:
        return raw.decode("cp1254"), "Windows-1254 (Turkish)"
    except UnicodeDecodeError:
        sys.exit(f"ERROR: {path}: unknown text encoding. Save it as UTF-8.")


def report_ids(items, check=False):
    """
    Show every ID that was read, mark it accepted or rejected, and return the accepted ones.

    items : list of (source, value) pairs, e.g. ("line 4", "NM_000546.6")
    check : if True, ask the user to confirm before going on
    return: list of (source, database family, ID); exact duplicates removed
            (NM_000546.6 and NM_000546.5 are both kept; same-gene rows are marked after resolving)
    """
    accepted, seen = [], set()
    n_rej = n_dup = 0

    print(f"\nRead {len(items)} ID(s):")
    print(f"  {'#':>4}  {'source':<12} {'ID':<24} {'family':<8} status")
    for i, (source, value) in enumerate(items, 1):
        clean = value.strip().upper()
        kind = accession_family(clean)

        if kind is None:
            status = "REJECTED: does not look like an accession number"
            n_rej += 1
        elif clean in seen:                        # exactly the same ID (version included)
            status = "skipped: duplicate"
            n_dup += 1
        else:
            seen.add(clean)
            accepted.append((source, kind, clean))
            status = "to be resolved"

        print(f"  {i:>4}  {source:<12} {value.strip()[:24]:<24} {(kind or '-'):<8} {status}")

    print(f"\nAccepted: {len(accepted)}   Rejected: {n_rej}   Duplicates: {n_dup}")

    if not accepted:
        sys.exit("ERROR: no accession number was found. Nothing to do.")

    if check:
        answer = input("Continue with these accessions? [y/n]: ").strip().lower()
        if answer not in ("y", "yes", "e", "evet"):
            sys.exit("Stopped by the user.")

    return accepted


def read_list(path, column=None, separator="auto"):
    """
    Read IDs from a list file and return them as (source, value) pairs for report_ids().

    Accepted: .txt, .tsv, .csv (also compressed: .gz)
      - one ID per line, or
      - a table with a header row; the column separator is detected automatically
        (tab, comma, semicolon or |), or given with -sep.
    Text encoding: UTF-8 (with or without BOM) or Windows Turkish (cp1254, old Excel CSV).
    The file must be a real table; otherwise the program stops with an error.
    """
    import csv
    import gzip
    import os

    if not os.path.isfile(path):
        sys.exit(f"ERROR: list file not found: {path}")
    name = path.lower()[:-3] if path.lower().endswith(".gz") else path.lower()
    ext = os.path.splitext(name)[1]

    # --- layer 1: is it readable text? --------------------------------------------
    opener = gzip.open if path.lower().endswith(".gz") else open
    try:
        with opener(path, "rb") as f:
            raw = f.read()
    except OSError:
        sys.exit(f"ERROR: {path} could not be opened (damaged .gz?).")
    text, enc_name = decode_text(raw, path)
    lines = [(n, l) for n, l in enumerate(text.splitlines(), 1) if l.strip()]   # drop empty lines
    if not lines:
        sys.exit(f"ERROR: {path} is empty.")

    # --- which column separator? --------------------------------------------------------
    SEPARATORS = {"tab": "\t", "comma": ",", "semicolon": ";", "pipe": "|"}
    if separator != "auto":
        delim = SEPARATORS[separator]
        how = "given with -sep"
    else:
        order = {".tsv": ["tab", "comma", "semicolon", "pipe"],
                 ".csv": ["comma", "semicolon", "tab", "pipe"]}.get(ext, ["tab", "semicolon", "comma", "pipe"])
        sample = [l for _, l in lines[:50]]
        delim, how = None, "one value per line"
        for key in order:                               # first separator that gives the same number
            widths = {len(r) for r in csv.reader(sample, delimiter=SEPARATORS[key])}   # (>1) of columns
            if len(widths) == 1 and widths.pop() > 1:
                delim, how = SEPARATORS[key], "auto-detected"
                break
    shown = {None: "none", "\t": "tab", ",": "comma (,)", ";": "semicolon (;)", "|": "pipe (|)"}[delim]
    print(f"\nList file: {os.path.basename(path)}  separator: {shown} ({how})  encoding: {enc_name}")

    # --- layer 2: does every line have the same number of columns? ----------------
    if delim is None:
        # one value per line. A line with spaces or separators is not stopped here: it is shown
        # as REJECTED later. A file made mostly of such lines is stopped by layer 3.
        rows = [(n, [l.strip()]) for n, l in lines]
    else:
        rows = [(n, r) for (n, _), r in zip(lines, csv.reader([l for _, l in lines], delimiter=delim))]
        expected = len(rows[0][1])
        bad = [n for n, r in rows if len(r) != expected][:5]
        if bad:
            sys.exit(f"ERROR: {path} is not a regular table: header has {expected} columns, "
                     f"but these lines differ: {bad}")

    # --- header and column ------------------------------------------------------------
    header = [h.strip() for h in rows[0][1]]
    # A header holds names, not IDs. A .txt list with one ID per line has no header, and a one-line file
    # has nothing but data: there a first value that is not an ID is shown as REJECTED.
    has_header = ((ext != ".txt" or delim is not None) and len(rows) > 1
                  and all(accession_family(h) is None for h in header))
    data = rows[1:] if has_header else rows
    if has_header and len(header) == 1:
        print(f"WARNING: line {rows[0][0]} ('{header[0][:30]}') is used as the header row, not as data. "
              f"If it is a mistyped ID, check the file.", file=sys.stderr)
    if column:
        if not has_header and not column.strip().isdigit():
            sys.exit("ERROR: the file has no header row. Give the column as a number, e.g. -col 2")
        names = [h.lower() for h in header]
        if column.strip().isdigit():                       # -col 2  = second column (counting from 1)
            col = int(column) - 1
            if not 0 <= col < len(header):
                sys.exit(f"ERROR: -col {column}: the file has {len(header)} column(s).")
        elif column.strip().lower() not in names:
            hint = ""
            if len(header) == 1 and any(c in header[0] for c in "\t,;|"):
                hint = "\n       The column names look glued together: the separator is wrong (try without -sep)."
            sys.exit(f"ERROR: column '{column}' not found. Columns are: {header}{hint}")
        else:
            col = names.index(column.strip().lower())
        why = "given with -col"
    else:                                   # no -col: take the column with the most IDs in it
        scores = [sum(accession_family(r[c].strip()) is not None for _, r in data) for c in range(len(header))]
        col = scores.index(max(scores))
        why = f"auto: {scores[col]} of {len(data)} values are IDs"
    if has_header:
        print(f"  header row: {header}   ->   using column '{header[col]}' ({why})")
    elif len(header) > 1:
        print(f"  no header row   ->   using column {col + 1} ({why})")
    items = [(f"line {n}", r[col].strip()) for n, r in data]

    # --- layer 3: does the column really hold gene IDs? ------------------------------
    known = sum(accession_family(v) is not None for _, v in items)
    if not items or known / len(items) < 0.5:
        print("  values in this column:")
        for source, v in items[:20]:
            print(f"    {source:<10} {v[:30]:<30} {'ok' if accession_family(v) else 'NOT AN ACCESSION'}")
        if len(items) > 20:
            print(f"    ... ({len(items) - 20} more)")
        sys.exit(f"ERROR: only {known} of {len(items)} values look like accession numbers (at least half is needed). "
                 f"This does not look like an ID list. Check the file or -col.")
    return items


NUCLEOTIDE_LETTERS = set("ACGTUN")
IUPAC_NUCLEOTIDE = set("ACGTUNRYSWKMBDHV")          # incl. ambiguity codes: R = A/G, Y = C/T, ...
PROTEIN_LETTERS = set("ACDEFGHIKLMNPQRSTVWYXUOBZJ*")
# 20 amino acids + X (unknown) + U selenocysteine, O pyrrolysine, B/Z/J ambiguity codes, * stop


def sequence_type(s):
    """
    Decide by composition: at least 90% A/C/G/T/U/N and only nucleotide (IUPAC) letters -> nucleotide,
    otherwise protein. return: (type or None if the letters fit neither, share of ACGTUN in %)
    """
    if not s:
        return None, 0.0
    share = 100.0 * sum(c in NUCLEOTIDE_LETTERS for c in s) / len(s)
    if share >= 90 and set(s) <= IUPAC_NUCLEOTIDE:
        return "nucleotide", share
    if set(s) <= PROTEIN_LETTERS:
        return "protein", share
    return None, share


def read_fasta(path, seqtype="auto"):
    """
    Read a FASTA file (one or more records) and prepare every record for BLAST.
    Headers are only used as labels on screen; the gene is found from the sequence itself.

    return: list of dicts {"source", "header", "seq", "type"} for run_blast_queue()
    """
    import os
    if not os.path.isfile(path):
        sys.exit(f"ERROR: FASTA file not found: {path}")

    # --- 1. split the file into records (header + sequence) ---------------------------
    records, header, seq = [], None, []
    with open(path, "rb") as f:
        text, _ = decode_text(f.read(), path)
    for n, line in enumerate(text.splitlines(), 1):
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(seq)))
            header, seq = line[1:].strip(), []
        elif header is None:
            sys.exit(f"ERROR: {path} line {n}: sequence before the first '>' header. Not a FASTA file.")
        else:
            seq.append(line.replace(" ", "").upper())
    if header is not None:
        records.append((header, "".join(seq)))
    if not records:
        sys.exit(f"ERROR: no FASTA record found in {path}.")

    # --- 2. decide the sequence type of every record ----------------------------------
    types, shares = [], []
    for i, (h, s) in enumerate(records, 1):
        if not s:                                    # empty record: reported later as TOO_SHORT
            types.append(None)
            shares.append(0.0)
            continue
        letters = set(s)
        if seqtype != "auto":                        # type given with -t: only check the letters
            allowed = IUPAC_NUCLEOTIDE if seqtype == "nucleotide" else PROTEIN_LETTERS
            if not letters <= allowed:
                bad = "".join(sorted(letters - allowed))
                sys.exit(f"ERROR: -t {seqtype} was given, but record {i} ('{h[:40]}') "
                         f"contains letters that are not {seqtype}: {bad}")
            t, share = seqtype, sequence_type(s)[1]
        else:
            t, share = sequence_type(s)
            if t is None:
                bad = "".join(sorted(letters - PROTEIN_LETTERS - IUPAC_NUCLEOTIDE))
                sys.exit(f"ERROR: record {i} ('{h[:40]}') contains invalid characters: {bad}")
        types.append(t)
        shares.append(share)
    known = [t for t in types if t]
    if not known:
        sys.exit(f"ERROR: every record in {path} is empty.")
    types = [t or known[0] for t in types]
    if len(set(types)) > 1:
        sys.exit("ERROR: the FASTA file mixes protein and nucleotide records. Give one type per file.")
    file_type = types[0]
    low = min(sh for sh, t in zip(shares, types) if sh or t == "protein")
    rule = (f"{low:.1f}% A/C/G/T/U/N -> nucleotide" if file_type == "nucleotide"
            else f"at most {max(shares):.1f}% A/C/G/T/U/N -> protein")
    print(f"\nFASTA: {len(records)} record(s), sequence type: {file_type}"
          + (f" (auto-detected: {rule})" if seqtype == "auto" else " (given with -t)"))

    # --- 3. every record goes to BLAST (the header is not used to identify the gene) -----
    unit = "aa" if file_type == "protein" else "nt"
    blast_queries = []
    for i, (h, s_) in enumerate(records, 1):
        s_ = s_.rstrip("*")                                  # a stop sign at the end is not part of the protein
        if file_type == "nucleotide":
            s_ = s_.replace("U", "T")                        # RNA -> DNA letters for BLAST
        blast_queries.append({"source": f"record {i}", "header": h, "seq": s_, "type": file_type})
        print(f"  record {i}: {len(s_)} {unit} ({h[:30]}) -> " + ("BLAST" if s_ else "empty, skipped"))
    return blast_queries


MIN_LENGTH = {"protein": 25, "nucleotide": 50}       # shorter queries give unreliable BLAST hits

EBI_REST = "https://www.ebi.ac.uk/Tools/services/rest/ncbiblast"
EBI_DB = {"protein": ("blastp", "protein", "uniprotkb_human"),     # hits: UniProt accessions
          "nucleotide": ("blastn", "dna", "em_std_hum")}          # hits: ENA/GenBank accessions
BLAST_HITS = 50          # hits asked from EBI
MAX_GENE_HITS = 30       # at most this many passing hits are resolved to genes
MIN_ORF_AA = 50          # a DNA query is translated if its longest ORF has at least this many amino acids
MIN_ORF_SHARE = 30       # ... and covers at least this share (%) of the DNA query


def longest_orf(dna):
    """
    Longest open reading frame of a DNA sequence over the 6 frames.
    The ORF starts at the first M after a stop (or at the frame start if there is no M) and ends
    before the next stop. return: (protein, frame such as '+1' or '-3')
    """
    from Bio.Seq import Seq
    best, best_frame = "", ""
    for strand, seq in (("+", Seq(dna)), ("-", Seq(dna).reverse_complement())):
        for f in range(3):
            part = seq[f:]
            part = part[:len(part) - len(part) % 3]               # whole codons only
            for piece in str(part.translate()).split("*"):
                if "M" in piece:
                    piece = piece[piece.index("M"):]
                if len(piece) > len(best):
                    best, best_frame = piece, f"{strand}{f + 1}"
    return best, best_frame


def prepare_query(q):
    """
    DNA queries are translated when they contain a long ORF: protein BLAST against UniProt human
    gives gene names reliably, DNA BLAST against ENA often does not. Other DNA stays DNA.
    return: (query dict for BLAST, note)
    """
    if q["type"] != "nucleotide":
        return q, ""
    orf, frame = longest_orf(q["seq"])
    if len(orf) >= MIN_ORF_AA and 3 * len(orf) >= MIN_ORF_SHARE / 100 * len(q["seq"]):
        return dict(q, seq=orf, type="protein"), f"translated ORF frame {frame}, {len(orf)} aa"
    return q, "no long ORF: DNA search"


class BlastTimeout(Exception):
    """The search was still running at EBI when the time limit was reached."""


def ebi_blast(q, email, timeout_min, job_path):
    """
    Run one BLAST search at EMBL-EBI (Job Dispatcher REST) and return the result XML.
    The job number is saved before waiting: if the program is stopped (Ctrl+C or time limit),
    the next run asks EBI about the same job instead of submitting it again.
    """
    import os
    import time
    import requests
    if not email:
        raise RuntimeError("EBI needs an e-mail address: give -mail")
    job = None
    if os.path.isfile(job_path) and time.time() - os.path.getmtime(job_path) < 24 * 3600:
        job = open(job_path).read().strip()
        print(f"      resuming earlier EBI job {job}")
    if job is None:
        program, stype, database = EBI_DB[q["type"]]
        data = {"email": email, "program": program, "stype": stype, "database": database,
                "sequence": f">query\n{q['seq']}", "alignments": BLAST_HITS, "scores": BLAST_HITS,
                **({"task": "megablast"} if program == "blastn" else {})}   # fast mode for near-identical DNA
        # a dropped connection is tried again (5, 15, 30 s) before the record is given up
        r = with_retries(lambda: requests.post(f"{EBI_REST}/run", timeout=120, data=data), "EBI (submit)")
        if r.status_code != 200:
            raise RuntimeError(f"EBI did not accept the job (HTTP {r.status_code}): {r.text[:80]}")
        job = r.text.strip()
        with open(job_path, "w") as f:
            f.write(job)
        print(f"      submitted to EBI ({program}, {database}): job {job}")

    t0, last_print, status = time.time(), 0.0, ""
    while True:
        time.sleep(5)
        try:
            new = requests.get(f"{EBI_REST}/status/{job}", timeout=60).text.strip()
        except Exception as e:                                  # one lost status question is not fatal:
            print(f"      (no answer from EBI: {str(e)[:40]}; asking again)", flush=True)
            new = status or "RUNNING"                           # the job keeps running at EBI
        waited = time.time() - t0
        if new != status or waited - last_print >= 30:          # print changes, and every 30 s
            print(f"      {new}  ({waited:.0f} s)", flush=True)
            status, last_print = new, waited
        if status == "FINISHED":
            break
        if status in ("ERROR", "FAILURE", "NOT_FOUND"):
            os.remove(job_path)                                 # dead job: next run starts anew
            err = requests.get(f"{EBI_REST}/result/{job}/error", timeout=60).text
            raise RuntimeError(f"EBI job {status}: {err.strip()[:80]}")
        if waited > timeout_min * 60:
            raise BlastTimeout(f"no result after {timeout_min} min (EBI job {job} kept; "
                               f"run again later to collect it)")
    print("      downloading the result from EBI ...", flush=True)
    t1 = time.time()
    text = with_retries(lambda: requests.get(f"{EBI_REST}/result/{job}/xml", timeout=600).text,
                        "EBI (download)")
    print(f"      result received: {len(text) / 1e6:.1f} MB in {time.time() - t1:.0f} s", flush=True)
    os.remove(job_path)
    return text


def parse_ebi_hits(xml_text, query_len):
    """
    Read the hits of an EBI BLAST result.
    return: list of dicts {accession, identity %, coverage %, description}, best hit first
    """
    import xml.etree.ElementTree as ET
    local = lambda tag: tag.rsplit("}", 1)[-1]                    # tag without namespace
    hits = []
    for hit in ET.fromstring(xml_text).iter():
        if local(hit.tag) != "hit":
            continue
        aln = next((e for e in hit.iter() if local(e.tag) == "alignment"), None)
        if aln is None:
            continue
        parts = {local(e.tag): e for e in aln.iter()}
        identity = float(parts["identity"].text) if "identity" in parts else 0.0
        span = lambda e: abs(int(e.get("end")) - int(e.get("start"))) + 1
        qs, ms = parts.get("querySeq"), parts.get("matchSeq")
        coverage = 100.0 * span(qs) / query_len if qs is not None else 0.0
        # how much of the HIT is covered: shows when the query is only a fragment of a protein
        length = int(hit.get("length") or 0)
        hit_cov = 100.0 * span(ms) / length if ms is not None and length else None
        hits.append({"accession": hit.get("ac") or hit.get("id"), "identity": identity,
                     "coverage": coverage, "hit_coverage": hit_cov,
                     "description": hit.get("description", "")})
    return hits


def blast_one(q, raw_dir, email, timeout_min=10):
    """
    BLAST one query at EBI, or reuse a saved result.
    The result file is named after a fingerprint of the sequence: the same sequence is never
    searched twice, a changed sequence is never mixed up.
    return: (hits from parse_ebi_hits, True if the saved file was used)
    """
    import hashlib
    import os
    os.makedirs(raw_dir, exist_ok=True)
    fingerprint = hashlib.sha1(q["seq"].encode()).hexdigest()[:16]
    stem = os.path.join(raw_dir, f"blast_ebi_{q['type']}_{fingerprint}")
    xml_path = stem + ".xml"
    cached = os.path.isfile(xml_path) and os.path.getsize(xml_path) > 0
    if not cached:
        text = ebi_blast(q, email, timeout_min, stem + ".job")
        with open(xml_path + ".part", "w", encoding="utf-8") as out:   # temp file first: an interrupted
            out.write(text)                                             # run leaves no broken cache
        os.replace(xml_path + ".part", xml_path)
    with open(xml_path, encoding="utf-8") as f:
        return parse_ebi_hits(f.read(), len(q["seq"])), cached


def run_blast_queue(queries, raw_dir, email, min_identity, min_coverage, timeout_min=10):
    """
    BLAST every query one after another and show the progress on screen.
    return: one dict per query, same order:
      {"status": None (hits found) or TOO_SHORT / BLAST_TIMEOUT / BLAST_FAILED / NO_BLAST_HIT,
       "hits": passing hits (best first, at most MAX_GENE_HITS), "note": text,
       "type": "protein" or "nucleotide" (after translation)}
    """
    import time
    out, total = [], len(queries)
    if total:
        print(f"\nBLAST at EMBL-EBI: {total} sequence(s). A search usually takes 10-60 s "
              f"(time limit {timeout_min} min per search).")
    for i, q in enumerate(queries, 1):
        label = f"[{i}/{total}] {q['source']} ({q['header'][:30]})"
        if len(q["seq"]) >= MIN_LENGTH[q["type"]]:
            q, how_note = prepare_query(q)
            if how_note:
                print(f"  {label}: {how_note}")
        else:
            how_note = ""
        if len(q["seq"]) < MIN_LENGTH[q["type"]]:
            note = f"{len(q['seq'])} letters, minimum {MIN_LENGTH[q['type']]}"
            print(f"  {label}: SKIPPED, too short ({note})")
            out.append({"status": "TOO_SHORT", "hits": [], "note": note, "type": q["type"]})
            continue
        print(f"  {label}: started ...", flush=True)
        t0 = time.time()
        try:
            hits, cached = blast_one(q, raw_dir, email, timeout_min)
        except BlastTimeout as e:
            print(f"  {label}: TIME LIMIT, {e}")
            out.append({"status": "BLAST_TIMEOUT", "hits": [], "note": str(e), "type": q["type"]})
            continue
        except Exception as e:
            reason = str(e)
            if "Max retries" in reason or "ConnectionError" in type(e).__name__ or "connect" in reason.lower():
                reason = "no connection to www.ebi.ac.uk (internet or EBI down); run again later"
            print(f"  {label}: FAILED, {reason[:100]}")
            out.append({"status": "BLAST_FAILED", "hits": [], "note": reason[:100], "type": q["type"]})
            continue
        passing = [h for h in hits if h["identity"] >= min_identity and h["coverage"] >= min_coverage]
        how = "saved result" if cached else f"{time.time() - t0:.0f} s"
        if passing:
            best = passing[0]
            print(f"  {label}: done ({how}) -> {best['accession']}  identity {best['identity']:.1f}%  "
                  f"coverage {best['coverage']:.1f}%  ({len(passing)} hit(s) pass the thresholds)")
            out.append({"status": None, "hits": passing[:MAX_GENE_HITS], "note": how_note, "type": q["type"]})
        else:
            note = "no hit"
            if hits:
                h = hits[0]
                note = (f"best hit {h['accession']} has identity {h['identity']:.1f}% / coverage "
                        f"{h['coverage']:.1f}% (needs >= {min_identity}% / {min_coverage}%)")
            print(f"  {label}: done ({how}) -> NO ACCEPTED HIT: {note}")
            out.append({"status": "NO_BLAST_HIT", "hits": [], "note": note, "type": q["type"]})
    if total:
        found = sum(o["status"] is None for o in out)
        print(f"BLAST finished: {found} of {total} sequence(s) have hits passing the thresholds.")
    return out


# ---------------------------------------------------------------------------
# 3. Resolving accessions at NCBI (RefSeq and GenBank/ENA/DDBJ numbers)
# ---------------------------------------------------------------------------
HUMAN_TAXID = 9606
LARGEST_GENE = 3_000_000      # bp; the longest human genes are ~2.5 Mb. Longer records are not one gene.
MAX_LINKED_GENES = 5          # a record linked to more genes than this is a genomic region, not one gene
BATCH = 200                   # accessions per NCBI request

# What each outcome means, shown on screen and written to the output table
STATUS_TEXT = {
    "OK":            "human gene found",
    "NOT_FOUND":     "not found",
    "NO_GENE_XREF":  "UniProt entry has no link to an NCBI gene",
    "UNSUPPORTED_ID": "this kind of ID does not point to a gene (not used)",
    "LOOKUP_FAILED": "a web service did not answer; run the same command again later (BLAST results are reused)",
    "NOT_HUMAN":     "not human",
    "LARGE_GENOMIC": "chromosome / large genomic record, not one gene",
    "NO_GENE_LINK":  "record exists but is not linked to a gene (not used)",
    "MULTI_GENE":    "linked to several genes; the MANE Select step will choose",
    "PREDICTED":     "predicted (model) RefSeq record XM_/XR_/XP_, not used",
    "NO_BLAST_HIT":  "no BLAST hit passing the identity/coverage thresholds",
    "BLAST_TIMEOUT": "BLAST still running at EBI at the time limit; run again to collect it",
    "BLAST_FAILED":  "BLAST search failed",
    "TOO_SHORT":     "sequence too short for a reliable BLAST search (not sent)",
    "NO_ENSEMBL":    "human gene, but no Ensembl ID (ENSG) known for it",
}


def new_result(source, given, family):
    """An empty result row; every resolver fills the same fields."""
    return {"source": source, "input": given, "family": family, "status": None,
            "organism": "", "gene_id": "", "symbol": "", "ensg": "", "note": ""}


def ncbi_database(acc):
    """Protein or nucleotide record? Decided from the naming rules of RefSeq and INSDC."""
    acc = acc.upper()
    if re.match(r"(NP|XP|YP|WP|AP)_", acc):            # RefSeq protein prefixes
        return "protein"
    if re.fullmatch(r"[A-Z]{3}\d{5,7}(\.\d+)?", acc):   # INSDC protein: 3 letters + 5 or 7 digits
        return "protein"
    return "nuccore"                                     # everything else is a nucleotide record


def ncbi_call(function, **params):
    """Call one NCBI E-utility, wait between calls (NCBI limit) and retry up to 3 times."""
    import time
    from Bio import Entrez
    for attempt in range(1, 4):
        try:
            handle = function(**params)
            text = handle.read()
            handle.close()
            time.sleep(0.11 if Entrez.api_key else 0.34)
            return text
        except Exception as e:
            # 4xx = NCBI did not accept the request (e.g. an unknown accession): retrying cannot help
            if attempt == 3 or 400 <= getattr(e, "code", 0) < 500:
                raise
            print(f"      WARNING: NCBI request failed ({str(e)[:50]}), retrying ...")
            time.sleep(5)


def ncbi_summaries(accessions, db):
    """
    Ask NCBI for the summary of each accession (organism, length, record type).
    return: {input accession: summary dict}; accessions NCBI does not know are left out.
    """
    import json
    from Bio import Entrez
    found = {}
    for start in range(0, len(accessions), BATCH):
        batch = accessions[start:start + BATCH]
        try:
            text = ncbi_call(Entrez.esummary, db=db, id=",".join(batch), retmode="json")
            result = json.loads(text).get("result", {})
        except Exception:
            if len(batch) == 1:              # this single accession is unknown or broken
                continue
            for acc in batch:                # one bad accession can fail the whole batch: ask one by one
                found.update(ncbi_summaries([acc], db))
            continue
        for uid in result.get("uids", []):
            rec = result[uid]
            for acc in batch:                # match with or without version: NM_000546 / NM_000546.6
                a = acc.upper()
                if a in (rec.get("accessionversion", "").upper(), rec.get("caption", "").upper()):
                    rec["uid"] = uid
                    found[acc] = rec
    return found


def ncbi_gene_links(uids, db):
    """
    Which NCBI Gene record(s) is each sequence record linked to?
    return: {uid: [GeneID, ...]}
    """
    import io
    from Bio import Entrez
    links = {}
    for start in range(0, len(uids), BATCH):
        batch = uids[start:start + BATCH]
        text = ncbi_call(Entrez.elink, dbfrom=db, db="gene", id=batch)   # a list -> one answer per uid
        data = io.BytesIO(text if isinstance(text, bytes) else text.encode())
        for linkset in Entrez.read(data):
            uid = linkset["IdList"][0]
            genes = []
            for db_links in linkset.get("LinkSetDb", []):
                if db_links.get("LinkName") == f"{db}_gene":
                    genes += [link["Id"] for link in db_links["Link"]]
            links[uid] = sorted(set(genes))
    return links


class ServiceDown(Exception):
    """A web service did not answer after several tries."""


def with_retries(call, what, waits=(5, 15, 30)):
    """Run call(); on failure wait and try again (5 s, 15 s, 30 s). Then raise ServiceDown."""
    import time
    for i in range(len(waits) + 1):
        try:
            return call()
        except Exception as e:
            if i == len(waits):
                raise ServiceDown(f"{what} did not answer ({str(e)[:60]})")
            print(f"      WARNING: {what} failed ({str(e)[:50]}); trying again in {waits[i]} s ...",
                  file=sys.stderr, flush=True)
            time.sleep(waits[i])


def gene_to_ensembl(gene_ids):
    """
    NCBI GeneID -> Ensembl gene ID(s) and gene symbol, using MyGene.info.
    return: {GeneID: (symbol, [ENSG, ...])}
    """
    import mygene
    out = {}
    hits = with_retries(lambda: mygene.MyGeneInfo().querymany(
        gene_ids, scopes="entrezgene", fields="symbol,ensembl.gene", species="human", verbose=False),
        "MyGene.info")
    for h in hits:
        if h.get("notfound"):
            continue
        ens = h.get("ensembl", [])
        ens = ens if isinstance(ens, list) else [ens]        # one or several Ensembl entries
        out[str(h["query"])] = (h.get("symbol", ""), sorted({e["gene"] for e in ens if "gene" in e}))
    return out


def resolve_ncbi(entries):
    """
    Resolve RefSeq / INSDC accessions to human Ensembl gene IDs.

    entries: list of (source, family, accession)
    return : list of result dicts, one per entry, in the same order
    """
    results = {acc: new_result(src, acc, fam) for src, fam, acc in entries}
    # Predicted RefSeq records (XM_, XR_, XP_) are computer models, not curated: not used.
    for acc, r in results.items():
        if re.match(r"X[MRP]_", acc):
            r["status"] = "PREDICTED"
    accs = [acc for _, _, acc in entries if results[acc]["status"] is None]

    # --- 1. summaries: does the record exist, which organism, how long? -----------------
    print(f"\nNCBI: looking up {len(accs)} accession(s) ...")
    summaries, db_of = {}, {}
    for db in ("nuccore", "protein"):
        ask = [a for a in accs if ncbi_database(a) == db and a not in summaries]
        found = ncbi_summaries(ask, db) if ask else {}
        summaries.update(found)
        db_of.update({a: db for a in found})
    for db in ("nuccore", "protein"):                   # not found: try the other database once
        other = "protein" if db == "nuccore" else "nuccore"
        ask = [a for a in accs if a not in summaries and ncbi_database(a) == db]
        found = ncbi_summaries(ask, other) if ask else {}
        summaries.update(found)
        db_of.update({a: other for a in found})

    # --- 2. sort out records that cannot be one human gene -----------------------------
    to_link = {"nuccore": [], "protein": []}
    for acc, r in results.items():
        if r["status"] is not None:                    # already decided (predicted record)
            continue
        rec = summaries.get(acc)
        if rec is None:
            r["status"], r["note"] = "NOT_FOUND", "not in NCBI"
            continue
        r["organism"] = rec.get("organism", "")
        if int(rec.get("taxid", 0) or 0) != HUMAN_TAXID:
            r["status"] = "NOT_HUMAN"
        elif rec.get("genome") not in ("", "genomic", None) or int(rec.get("slen", 0) or 0) > LARGEST_GENE:
            # a whole chromosome, mitochondrion, plastid ... (NCBI "genome" field), or a huge record
            r["status"] = "LARGE_GENOMIC"
            r["note"] = f"{rec.get('genome') or 'record'}, length {rec.get('slen')} bp"
        else:
            to_link[db_of[acc]].append(acc)

    # --- 3. which gene is each remaining record linked to? -----------------------------
    gene_of, several = {}, {}
    for db, group in to_link.items():
        if not group:
            continue
        print(f"NCBI: finding the genes of {len(group)} {db} record(s) ...")
        links = ncbi_gene_links([summaries[a]["uid"] for a in group], db)
        for acc in group:
            genes = links.get(summaries[acc]["uid"], [])
            if len(genes) == 0:
                results[acc]["status"] = "NO_GENE_LINK"
            elif len(genes) > MAX_LINKED_GENES:
                results[acc]["status"] = "LARGE_GENOMIC"
                results[acc]["note"] = f"linked to {len(genes)} genes"
            elif len(genes) > 1:
                results[acc]["status"] = "MULTI_GENE"
                several[acc] = genes
            else:
                gene_of[acc] = genes[0]

    # --- 4. NCBI GeneID -> Ensembl gene ID ----------------------------------------------
    all_genes = sorted(set(gene_of.values()) | {g for gs in several.values() for g in gs})
    ens = {}
    if all_genes:
        print(f"MyGene: converting {len(all_genes)} gene(s) to Ensembl IDs ...")
        try:
            ens = gene_to_ensembl(all_genes)
        except ServiceDown as e:
            for acc in list(gene_of) + list(several):
                results[acc]["status"], results[acc]["note"] = "LOOKUP_FAILED", str(e)
            gene_of, several = {}, {}
        for acc, gid in gene_of.items():
            symbol, ensgs = ens.get(gid, ("", []))
            r = results[acc]
            r["gene_id"], r["symbol"] = gid, symbol
            if not ensgs:
                r["status"] = "NO_ENSEMBL"
            else:
                r["status"] = "OK"
                r["ensg"] = ",".join(ensgs)
                if len(ensgs) > 1:
                    r["note"] = "several ENSG (e.g. copies on alternative assemblies); MANE step will choose"

    # Several genes: keep every candidate (GeneID, symbol, ENSG); the MANE Select step picks one.
    for acc, genes in several.items():
        r = results[acc]
        r["gene_id"] = ";".join(genes)
        r["symbol"] = ";".join(ens.get(g, ("", []))[0] or f"GeneID:{g}" for g in genes)
        r["ensg"] = ";".join(",".join(ens.get(g, ("", []))[1]) for g in genes)   # one entry per gene
        r["note"] = "candidates: " + ", ".join(ens.get(g, ("", []))[0] or f"GeneID:{g}" for g in genes)

    # one separate row per input, even if the same accession was given twice
    rows = []
    for src, fam, acc in entries:
        row = dict(results[acc])
        row["source"], row["family"] = src, fam
        rows.append(row)
    return rows


# ---------------------------------------------------------------------------
# 4. Resolving Ensembl IDs (ENSG, ENST, ENSP) at Ensembl
# ---------------------------------------------------------------------------
def ensembl_lookup(ids):
    """Ask Ensembl about many IDs at once. return: {ID: record or None}"""
    import time
    import requests
    out = {}
    for start in range(0, len(ids), 1000):                  # Ensembl accepts up to 1000 per request
        batch = ids[start:start + 1000]
        for attempt in range(1, 4):
            try:
                r = requests.post("https://rest.ensembl.org/lookup/id", json={"ids": batch},
                                  headers={"Content-Type": "application/json",
                                           "Accept": "application/json"}, timeout=60)
                r.raise_for_status()
                out.update(r.json())
                break
            except Exception as e:
                if attempt == 3:
                    raise
                print(f"      WARNING: Ensembl request failed ({str(e)[:50]}), retrying ...")
                time.sleep(5)
    return out


def resolve_ensembl(entries):
    """
    Ensembl IDs -> human Ensembl gene. A transcript (ENST) points to its gene,
    a protein (ENSP) to its transcript and then to its gene.

    entries: list of (source, family, ID);  return: list of result dicts
    """
    results = []
    plain = {acc: acc.split(".")[0] for _, _, acc in entries}    # Ensembl lookup is without version
    print(f"\nEnsembl: looking up {len(entries)} ID(s) ...")
    first = ensembl_lookup(sorted(set(plain.values())))

    # climb up: protein -> transcript -> gene (at most two steps)
    gene_of = {}
    for acc, pid in plain.items():
        rec = first.get(pid)
        gene_of[acc] = rec
    for _ in range(2):
        parents = sorted({r["Parent"] for r in gene_of.values()
                          if r and r.get("object_type") != "Gene" and r.get("Parent")})
        if not parents:
            break
        up = ensembl_lookup(parents)
        for acc, r in gene_of.items():
            if r and r.get("object_type") != "Gene" and r.get("Parent"):
                gene_of[acc] = up.get(r["Parent"])

    for src, fam, acc in entries:
        res = new_result(src, acc, fam)
        rec, given = gene_of.get(acc), first.get(plain[acc])
        if given is not None and given.get("object_type") not in ("Gene", "Transcript", "Translation"):
            res["status"] = "UNSUPPORTED_ID"                # e.g. an exon (ENSE...) or a regulatory feature
            res["note"] = f"Ensembl {given.get('object_type', '?')} ID"
        elif given is None or rec is None:
            res["status"] = "NOT_FOUND"
            res["note"] = "not in Ensembl"
        else:
            res["organism"] = rec.get("species", "").replace("_", " ").capitalize()
            if rec.get("species") != "homo_sapiens":
                res["status"] = "NOT_HUMAN"
            else:
                res["status"] = "OK"
                res["ensg"] = rec["id"]
                res["symbol"] = rec.get("display_name", "")
        results.append(res)

    # fill the NCBI GeneID too, so that every OK row has the same columns
    ok = sorted({r["ensg"] for r in results if r["status"] == "OK"})
    if ok:
        try:
            geneid = ensembl_to_geneid(ok)
        except ServiceDown as e:                         # only the extra GeneID column is missing
            print(f"WARNING: {e}; the gene_id column stays empty for Ensembl rows.", file=sys.stderr)
            geneid = {}
        for r in results:
            if r["status"] == "OK":
                r["gene_id"] = geneid.get(r["ensg"], "")
    return results


def ensembl_to_geneid(ensgs):
    """Ensembl gene ID -> NCBI GeneID (MyGene.info). return: {ENSG: GeneID}; unknown ones left out"""
    import mygene
    out = {}
    hits = with_retries(lambda: mygene.MyGeneInfo().querymany(
        ensgs, scopes="ensembl.gene", fields="entrezgene", species="human", verbose=False), "MyGene.info")
    for h in hits:
        if not h.get("notfound") and h.get("entrezgene"):
            out.setdefault(h["query"], str(h["entrezgene"]))
    return out


# ---------------------------------------------------------------------------
# 5. UniProt entries: cross-reference to NCBI Gene
# ---------------------------------------------------------------------------
_UNIPROT_CACHE = {}


def uniprot_row(query):
    """
    One UniProt search. return: [accession, taxid, organism, geneids] of the first hit, or None.
    Answers are remembered during the run: the same entry is asked only once.
    """
    if query in _UNIPROT_CACHE:
        return _UNIPROT_CACHE[query]
    import requests
    r = requests.get("https://rest.uniprot.org/uniprotkb/search", timeout=60, params={
        "query": query, "format": "tsv", "fields": "accession,organism_id,organism_name,xref_geneid"})
    lines = r.text.strip().splitlines() if r.status_code == 200 else []
    row = (lines[1].split("\t") + ["", "", "", ""])[:4] if len(lines) > 1 else None
    if r.status_code == 200:
        _UNIPROT_CACHE[query] = row
    return row


def resolve_uniprot(entries):
    """
    UniProt accession -> NCBI GeneID (from the entry's cross-references) -> Ensembl gene.
    Isoforms (P04637-2) belong to the gene of their entry. A secondary accession (an entry that was
    merged into another, e.g. Q15086 -> P04637) is followed to the entry it belongs to now.

    entries: list of (source, family, accession);  return: list of result dicts
    """
    import time
    rows, gene_of = [], []
    print(f"\nUniProt: looking up {len(entries)} entr(y/ies) ...")
    for src, fam, acc in entries:
        res = new_result(src, acc, fam)
        rows.append(res)
        entry = acc.upper().split("-")[0]                          # isoform -> its entry
        try:
            row = uniprot_row(f"accession:{entry}")
            if row is None or not row[1].strip():                  # no entry, or an inactive stub
                merged = uniprot_row(f"sec_acc:{entry}")           # (merged / secondary accession)
                if merged and merged[1].strip():
                    res["note"] = f"secondary accession of {merged[0]}"
                    row = merged
                elif row is not None:
                    row = None
                    res["note"] = "obsolete or deleted UniProt entry"
        except Exception as e:
            row, res["note"] = None, f"UniProt request failed: {str(e)[:50]}"
        time.sleep(0.2)                                            # be gentle with the service
        if row is None:
            res["status"] = "NOT_FOUND"
            res["note"] = res["note"] or "not in UniProt"
            continue
        _, taxid, organism, geneids = row
        res["organism"] = organism
        if taxid.strip() != str(HUMAN_TAXID):
            res["status"] = "NOT_HUMAN"
            continue
        genes = [g for g in geneids.replace(" ", "").split(";") if g]
        if not genes:
            res["status"] = "NO_GENE_XREF"
        else:
            gene_of.append((res, genes))

    all_genes = sorted({g for _, genes in gene_of for g in genes})
    if all_genes:
        print(f"MyGene: converting {len(all_genes)} gene(s) to Ensembl IDs ...")
        try:
            ens = gene_to_ensembl(all_genes)
        except ServiceDown as e:
            for res, _ in gene_of:
                res["status"], res["note"] = "LOOKUP_FAILED", str(e)
            return rows
    for res, genes in gene_of:
        fill_genes(res, genes, ens)
    return rows


def fill_genes(res, genes, ens):
    """
    Write one or several genes into a result row. The lists stay aligned: one entry per gene
    in gene_id / symbol / ensg (';' between genes, ',' between several ENSG of one gene, empty if none).
    """
    names = [ens.get(g, ("", []))[0] or f"GeneID:{g}" for g in genes]
    res["gene_id"], res["symbol"] = ";".join(genes), ";".join(names)
    res["ensg"] = ";".join(",".join(ens.get(g, ("", []))[1]) for g in genes)
    extra = res["note"]
    if len(genes) > 1:
        res["status"] = "MULTI_GENE"
        res["note"] = "candidates: " + ", ".join(names)
    elif not res["ensg"]:
        res["status"] = "NO_ENSEMBL"
        res["note"] = ""
    else:
        res["status"] = "OK"
        res["note"] = ("several ENSG (e.g. copies on alternative assemblies); MANE step will choose"
                       if "," in res["ensg"] else "")
    if extra:
        res["note"] = extra + ("; " + res["note"] if res["note"] else "")


# ---------------------------------------------------------------------------
# 6. BLAST results -> genes
# ---------------------------------------------------------------------------
def blast_and_resolve(queries):
    """
    BLAST each query at EBI, then resolve its passing hits like any accession:
    protein hits are UniProt entries, DNA hits are ENA/GenBank records.

    Choice of gene: among the hits that lead to a human gene, take the best tier (the highest
    identity and coverage) and collect its genes. One gene -> that gene; several -> MULTI_GENE.
    Hits without a gene link are skipped, so a record without a gene does not hide the right one.
    The row keeps what the user gave (FASTA record); the hits are written in the note.
    """
    if not queries:
        return []
    outcome = run_blast_queue(queries, args.raw, args.email, args.min_identity,
                              args.min_coverage, args.blast_timeout)
    rows = []
    for q, o in zip(queries, outcome):
        given, family = q["header"][:40], "FASTA"
        if o["status"]:                                           # no usable hit
            row = new_result(q["source"], given, family)
            row["status"] = o["status"]
            row["note"] = "; ".join(t for t in (o["note"],) if t)
            rows.append(row)
            continue
        hits = o["hits"]
        entries = [(q["source"], "UniProt" if o["type"] == "protein" else "INSDC", h["accession"])
                   for h in hits]
        try:
            hit_rows = resolve_uniprot(entries) if o["type"] == "protein" else resolve_ncbi(entries)
        except Exception as e:                                   # a service failed: keep going
            row = new_result(q["source"], given, family)
            row["status"], row["note"] = "LOOKUP_FAILED", f"{o['note']}; {str(e)[:80]}".strip("; ")
            rows.append(row)
            continue
        with_gene = [(h, r) for h, r in zip(hits, hit_rows) if r["status"] in ("OK", "MULTI_GENE")]

        if not with_gene:                                         # hits exist, none leads to a gene
            row = dict(hit_rows[0])
            if row["status"] == "OK":
                row["status"] = "NO_GENE_LINK"
        else:
            top = max((round(h["identity"], 1), round(h["coverage"], 1)) for h, _ in with_gene)
            tier = [(h, r) for h, r in with_gene if (round(h["identity"], 1), round(h["coverage"], 1)) == top]
            genes, ens = [], {}
            for _, r in tier:                                     # distinct genes, best hit first
                for g, sym, e in zip(r["gene_id"].split(";"), r["symbol"].split(";"), r["ensg"].split(";")):
                    if g and g not in genes:
                        genes.append(g)
                        ens[g] = (sym, [x for x in e.split(",") if x])
            row = new_result(q["source"], given, family)
            row["organism"] = tier[0][1]["organism"]
            fill_genes(row, genes, ens)
            best = tier[0][0]
            if o["type"] == "protein" and best.get("hit_coverage") is not None and best["hit_coverage"] < 90:
                row["note"] = (row["note"] + "; " if row["note"] else "") + \
                    f"query covers only {best['hit_coverage']:.0f}% of {best['accession']} (fragment?)"

        shown = ", ".join(f"{h['accession']} ({h['identity']:.1f}%/{h['coverage']:.1f}%)" for h in hits[:5])
        more = f" and {len(hits) - 5} more" if len(hits) > 5 else ""
        parts = [o["note"], f"BLAST hit(s): {shown}{more}", row["note"]]
        row["source"], row["input"], row["family"] = q["source"], given, family
        row["note"] = "; ".join(t for t in parts if t)
        rows.append(row)
    return rows


# ---------------------------------------------------------------------------
# 7. Manual input in the terminal
# ---------------------------------------------------------------------------
def manual_input(raw_dir):
    """
    Ask the user in the terminal.
    return: ("ids", items)  or  ("fasta", path of the saved sequence file)
    """
    import os
    print("\nManual input")
    print("  1) accession number(s)")
    print("  2) sequence (FASTA or plain, protein or DNA)")
    choice = input("Choose 1 or 2: ").strip()
    if choice == "1":
        text = input("Accession number(s), separated by spaces or commas: ")
        values = [v for v in re.split(r"[\s,;]+", text) if v]
        if not values:
            sys.exit("ERROR: nothing was typed.")
        return "ids", [("manual", v) for v in values]
    if choice == "2":
        print("Paste the sequence. A header line starting with '>' is optional.")
        print("Several records are allowed. Finish with an empty line:")
        lines = []
        while True:
            try:
                line = input()
            except EOFError:
                break
            if not line.strip():
                if lines:
                    break
                continue
            lines.append(line.strip())
        if not lines:
            sys.exit("ERROR: no sequence was pasted.")
        if not lines[0].startswith(">"):
            lines.insert(0, ">manual_sequence")
        os.makedirs(raw_dir, exist_ok=True)
        path = os.path.join(raw_dir, "manual_input.fasta")       # kept as evidence
        with open(path, "w") as f:
            f.write("\n".join(lines) + "\n")
        print(f"(sequence saved to {path})")
        return "fasta", path
    sys.exit("ERROR: please choose 1 or 2.")


# ---------------------------------------------------------------------------
# 8. Final checks and the output table
# ---------------------------------------------------------------------------
def mark_same_gene(results):
    """Several inputs can lead to the same gene (e.g. NM_ and NP_ of TP53): note it."""
    first_row = {}
    for r in results:
        if r["status"] != "OK":
            continue
        for e in re.split(r"[;,]", r["ensg"]):
            if e in first_row:
                r["note"] = (r["note"] + "; " if r["note"] else "") + f"same gene as {first_row[e]}"
                break
        else:
            for e in re.split(r"[;,]", r["ensg"]):
                first_row[e] = f"{r['source']} ({r['input']})"


def write_table(results, path):
    """Write one tab-separated row per input. Lines starting with '#' describe the run."""
    import datetime
    columns = ["source", "input", "family", "status", "organism", "gene_id", "symbol", "ensg", "note"]
    with open(path, "w", encoding="utf-8") as f:
        f.write(f"# resolve_gene.py {VERSION}  run {datetime.datetime.now():%Y-%m-%d %H:%M}\n")
        shown = []                                   # the e-mail address and API key are not written
        for i, a_ in enumerate(sys.argv):
            hidden = i and sys.argv[i - 1] in ("-mail", "--email", "-key", "--api-key")
            shown.append("***" if hidden else a_)
        f.write(f"# command: {' '.join(shown)}\n")
        f.write(f"# BLAST thresholds: identity >= {args.min_identity}%, coverage >= {args.min_coverage}%\n")
        f.write("\t".join(columns) + "\n")
        for r in results:
            f.write("\t".join(str(r[c]).replace("\t", " ") for c in columns) + "\n")
    print(f"\nOutput table written: {path}")


def show_results(results):
    """Print one line per input: where it came from, what it is, and the ENSG if found."""
    print(f"\n  {'source':<10} {'input':<16} {'status':<14} {'gene':<9} {'ENSG':<17} details")
    for r in results:
        details = STATUS_TEXT[r["status"]]
        if r["status"] == "NOT_HUMAN":
            details += f" ({r['organism']})"
        if r["note"]:
            details += f"; {r['note']}"
        n = r["symbol"].count(";") + 1 if r["symbol"] else 0
        gene = r["symbol"] if n <= 1 else f"{n} genes"
        ids = [x for x in re.split(r"[;,]", r["ensg"]) if x]
        ensg = ids[0] if len(ids) == 1 else (f"{len(ids)} IDs" if ids else "")
        print(f"  {r['source']:<10} {r['input'][:16]:<16} {r['status']:<14} {gene[:9]:<9} "
              f"{ensg[:17]:<17} {details}")
    ok = sum(r["status"] == "OK" for r in results)
    multi = sum(r["status"] == "MULTI_GENE" for r in results)
    print(f"\nResolved to an Ensembl gene: {ok} of {len(results)}"
          + (f"   (+ {multi} with several candidate genes, decided in the MANE step)" if multi else ""))


# ---------------------------------------------------------------------------
# 9. Main program
# ---------------------------------------------------------------------------
def safely(resolver, entries):
    """Run a resolver; if a web service fails, mark its rows LOOKUP_FAILED instead of stopping."""
    try:
        return resolver(entries)
    except Exception as e:
        print(f"WARNING: {resolver.__name__} stopped: {str(e)[:80]}", file=sys.stderr)
        rows = []
        for src, fam, acc in entries:
            r = new_result(src, acc, fam)
            r["status"], r["note"] = "LOOKUP_FAILED", str(e)[:80]
            rows.append(r)
        return rows


def main(argv=None):
    """Run resolve_gene from the command line (also the 'resolve-gene' command of the package)."""
    global args
    args = parse_args(argv)
    print(f"resolve_gene.py version {VERSION}")
    from Bio import Entrez
    Entrez.email, Entrez.api_key, Entrez.tool = args.email, args.api_key, "resolve_gene"

    # --- 1. what did the user give? ----------------------------------------------------
    items, fasta_path = [], None
    if args.manual:
        kind, value = manual_input(args.raw)
        if kind == "ids":
            items = value
        else:
            fasta_path = value
    elif args.list:
        items = read_list(args.list, args.column, args.separator)
    else:
        fasta_path = args.fasta

    results = []
    if fasta_path:                                     # sequences: every record goes to BLAST
        results += blast_and_resolve(read_fasta(fasta_path, args.seqtype))
    else:                                              # accession numbers
        accepted = report_ids(items, check=args.check)
        by_family = {f: [e for e in accepted if e[1] == f] for f in ("RefSeq", "INSDC", "Ensembl", "UniProt")}
        if by_family["RefSeq"] or by_family["INSDC"]:
            results += safely(resolve_ncbi, by_family["RefSeq"] + by_family["INSDC"])
        if by_family["Ensembl"]:
            results += safely(resolve_ensembl, by_family["Ensembl"])
        if by_family["UniProt"]:
            uni = safely(resolve_uniprot, by_family["UniProt"])
            # Some shapes fit both UniProt and GenBank (e.g. P04637). Not in UniProt -> ask NCBI.
            retry = [(r["source"], "INSDC", r["input"]) for r in uni
                     if r["status"] == "NOT_FOUND" and r["note"] == "not in UniProt"
                     and re.fullmatch(ACCESSION_SHAPES["INSDC"], r["input"])]
            uni = [r for r in uni if (r["source"], "INSDC", r["input"]) not in retry]
            results += uni + (safely(resolve_ncbi, retry) if retry else [])
        order = {e[0] + e[2]: i for i, e in enumerate(accepted)}   # back to the input order
        results.sort(key=lambda r: order.get(r["source"] + r["input"], len(order)))

    # --- 2. same gene twice? show and save ---------------------------------------------
    mark_same_gene(results)
    show_results(results)
    write_table(results, args.output)


if __name__ == "__main__":
    main()
