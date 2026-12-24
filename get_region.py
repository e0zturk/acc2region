"""
get_region.py  (part of acc2region)
Cut the genomic region of human genes from the GRCh38 genome.

Input : the table written by resolve_gene.py (column 'ensg'), or a plain list of ENSG IDs (one per line)
Region: -r tss         TSS of the chosen transcript, with -up / -down around it
        -r transcript  the chosen transcript from start to end, with -up / -down flanks
        -r gene        the whole gene (all its transcripts), with -up / -down flanks
        'up' is always the side before the gene's start in its reading direction.
Transcript: -t mane (MANE Select, default) or -t canonical (Ensembl canonical)
Reference : Ensembl release 116, GRCh38 genome (soft-masked primary assembly) and gene annotation (GTF)
Output    : sequences on the genomic PLUS strand (FASTA), coordinates (BED), one-line-per-gene table (TSV)
"""

import argparse
import re
import sys

VERSION = "2026-12-24.1"      # shown on screen and in the outputs: tells which file was run
RELEASE = 116                 # Ensembl release of the genome and the annotation (kept together)

# ---------------------------------------------------------------------------
# 1. Command-line arguments
# ---------------------------------------------------------------------------
def parse_args(argv=None):
    """Read the command line. Kept in a function so that other scripts can import the
    functions of this file (e.g. region_of) without running the program."""
    arg = argparse.ArgumentParser(
        description="Cut genomic regions (TSS window, transcript or gene) of human genes from GRCh38.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )

    # --- input ------------------------------------------------------------------------
    arg.add_argument("-i", "--input", required=True, metavar="FILE",
                     help="resolve_gene.py table (uses column 'ensg') or a list of ENSG IDs, one per line")

    # --- which region -------------------------------------------------------------------
    arg.add_argument("-r", "--region", choices=["tss", "transcript", "gene"], default="tss",
                     help="tss: window around the start site; transcript: whole transcript; "
                          "gene: whole gene (default: tss)")
    arg.add_argument("-t", "--transcript", choices=["mane", "canonical"], default="mane",
                     help="Transcript that defines the TSS / transcript region: MANE Select or "
                          "Ensembl canonical (default: mane). Genes without MANE fall back to canonical.")
    arg.add_argument("-up", "--upstream", type=int, default=1000, metavar="BP",
                     help="Bases before the start, in the gene's reading direction (default: 1000; 0 allowed)")
    arg.add_argument("-down", "--downstream", type=int, default=1000, metavar="BP",
                     help="Bases after the start (tss) or after the end (transcript, gene) (default: 1000; 0 allowed)")

    # --- how the sequence is written --------------------------------------------------
    arg.add_argument("--mask", choices=["none", "repeats", "exons"], default="none",
                     help="Replace with N: repeats (soft-masked in the genome) or exons of the gene's "
                          "transcripts; the length never changes (default: none)")
    arg.add_argument("--chr-style", choices=["ensembl", "ucsc"], default="ensembl",
                     help="Chromosome names in the output: 17 (ensembl) or chr17 (ucsc, e.g. for ENCODE files)")

    # --- reference files ----------------------------------------------------------------
    arg.add_argument("--genome", default="data/Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa", metavar="FA",
                     help=f"GRCh38 genome FASTA (Ensembl {RELEASE}); downloaded into data/ if missing")
    arg.add_argument("--gtf", default=f"data/Homo_sapiens.GRCh38.{RELEASE}.gtf.gz", metavar="GTF",
                     help=f"Ensembl {RELEASE} gene annotation; downloaded into data/ if missing")

    # --- output -------------------------------------------------------------------------
    arg.add_argument("-o", "--output", default="regions", metavar="NAME",
                     help="Output name: results/NAME.fasta, .bed and .tsv (default: regions). "
                          "A name with a folder, e.g. other/NAME, is written there instead")
    arg.add_argument("--version", action="version", version=f"get_region.py {VERSION}")

    args = arg.parse_args(argv)

    # --- checks that argparse cannot do by itself -----------------------------------------
    if args.upstream < 0 or args.downstream < 0:
        arg.error("-up and -down must be 0 or more")
    args.output = output_path(args.output)
    return args


def output_path(name, folder="results"):
    """Where the output files go: a bare name goes into the results folder, a name that already
    has a folder stays as given. The folder is made if it does not exist."""
    import os
    path = name if os.path.dirname(name) else os.path.join(folder, name)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    return path


# ---------------------------------------------------------------------------
# 2. Reading the gene annotation (Ensembl GTF)
# ---------------------------------------------------------------------------
ATTRIBUTE = re.compile(r'(\S+) "([^"]*)"')     # one 'key "value";' pair of the 9th GTF column


def read_gtf(path, wanted, with_exons=False):
    """
    Read the genes in `wanted` (ENSG IDs without version) from an Ensembl GTF file.
    The file is read line by line (also when compressed, .gz), so it is never held in memory.

    return: {ENSG: {"name", "chrom", "start", "end", "strand", "biotype",
                    "transcripts": {ENST: {"start", "end", "biotype", "tags": [...]}},
                    "exons": [(start, end), ...]   (only with with_exons=True)}}
    Coordinates are as in the GTF: counted from 1, both ends included.
    """
    import gzip
    import time
    opener = gzip.open if path.endswith(".gz") else open
    genes, t0, n = {}, time.time(), 0
    print(f"\nReading the gene annotation: {path}")
    with opener(path, "rt", encoding="utf-8") as f:
        for line in f:
            n += 1
            if n % 1_000_000 == 0:
                print(f"  {n // 1_000_000} million lines read ...", flush=True)
            if line.startswith("#"):                       # header lines of the file
                if line.startswith("#!genome-version") and "GRCh38" not in line:
                    sys.exit(f"{path} is for {line.split()[-1]}, not GRCh38: use the GRCh38 annotation")
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) != 9 or cols[2] not in ("gene", "transcript", "exon"):
                continue
            m = re.search(r'gene_id "([^".]+)', cols[8])   # quick check before reading the rest
            if not m or m.group(1) not in wanted:
                continue
            gid, kind = m.group(1), cols[2]
            start, end, strand = int(cols[3]), int(cols[4]), cols[6]
            pairs = ATTRIBUTE.findall(cols[8])
            info = {k: v for k, v in pairs}                # single-valued keys
            tags = [v for k, v in pairs if k == "tag"]     # 'tag' can appear several times

            g = genes.setdefault(gid, {"name": "", "chrom": cols[0], "start": None, "end": None,
                                       "strand": strand, "biotype": "", "transcripts": {}, "exons": []})
            if kind == "gene":
                g.update(name=info.get("gene_name", ""), start=start, end=end,
                         biotype=info.get("gene_biotype", ""))
            elif kind == "transcript":
                g["transcripts"][info["transcript_id"]] = {
                    "start": start, "end": end, "biotype": info.get("transcript_biotype", ""), "tags": tags}
            elif with_exons:
                g["exons"].append((start, end))
    print(f"  {n} lines in {time.time() - t0:.0f} s; {len(genes)} of {len(wanted)} gene(s) found")
    return genes


def pick_transcript(gene, choice):
    """
    The transcript that defines the TSS / transcript region.
    choice 'mane': the MANE Select transcript; if the gene has none, the Ensembl canonical one.
    choice 'canonical': the Ensembl canonical transcript.
    return: (transcript ID, transcript dict, note)  or  (None, None, reason)
    """
    def tagged(tag):
        return next(((tid, t) for tid, t in gene["transcripts"].items() if tag in t["tags"]), (None, None))

    if choice == "mane":
        tid, t = tagged("MANE_Select")
        if tid:
            return tid, t, ""
        tid, t = tagged("Ensembl_canonical")
        if tid:
            return tid, t, "no MANE Select transcript: Ensembl canonical used"
        return None, None, "neither a MANE Select nor an Ensembl canonical transcript"
    tid, t = tagged("Ensembl_canonical")
    if tid:
        return tid, t, ""
    return None, None, "no Ensembl canonical transcript"


# ---------------------------------------------------------------------------
# 3. The region to cut
# ---------------------------------------------------------------------------
# Coordinates: the GTF and genome browsers count from 1 and include both ends (1-based, closed).
# BED files and pyfaidx count from 0 and leave the end out (0-based, half-open).
# The same stretch of DNA, e.g. its bases 101..200:   GTF 101-200   =   BED 100-200.
# region_of() below is the ONLY place where one is turned into the other.

def tss_of(strand, t):
    """
    Transcription start site (TSS) of a transcript: its first base in the reading direction.
    The GTF always writes the smaller coordinate first, whatever the strand, so
      + strand: the TSS is the transcript's start (the left end)
      - strand: the TSS is the transcript's end   (the right end)
    """
    return t["start"] if strand == "+" else t["end"]


def region_of(gene, t, mode, up, down, chrom_len):
    """
    The region to cut for one gene, as a stretch of the genomic PLUS strand.

    gene      : one gene from read_gtf()
    t         : the chosen transcript from pick_transcript() (may be None only for mode 'gene')
    mode      : 'tss'        -> the TSS of t, 'up' bases before it, 'down' bases after it
                'transcript' -> t from its first to its last base, plus the flanks
                'gene'       -> the gene from its first to its last base, plus the flanks
    up, down  : flank sizes in bases (0 or more), counted in the gene's reading direction
    chrom_len : length of the chromosome in the genome file (for clipping at its end)

    return: {"chrom", "strand",
             "start", "end"         1-based, both ends included (GTF / genome browser style),
             "bed_start", "bed_end" 0-based, end left out (BED / pyfaidx style),
             "tss"                  TSS of t (1-based) or None,
             "note"                 '' or what was clipped at a chromosome end}
    Length of the region = end - start + 1 = bed_end - bed_start.
    In mode 'tss' it is up + 1 + down bases (the TSS itself is the 1), unless clipped.
    """
    strand = gene["strand"]
    if mode in ("tss", "transcript") and t is None:
        raise ValueError(f"mode '{mode}' needs a transcript")

    # --- the core: what is being cut, before the flanks are added (1-based, GTF coordinates)
    if mode == "tss":
        first = last = tss_of(strand, t)          # a single base
    elif mode == "transcript":
        first, last = t["start"], t["end"]
    else:
        first, last = gene["start"], gene["end"]

    # --- the flanks. 'up' lies before the start in the reading direction:
    #     + strand reads left to right, so 'up' is on the left;
    #     - strand reads right to left, so 'up' is on the right.
    if strand == "+":
        start, end = first - up, last + down
    else:
        start, end = first - down, last + up

    # --- a window cannot go past the ends of the chromosome: clip it and say which side lost bases
    notes = []
    if start < 1:
        side = "upstream" if strand == "+" else "downstream"
        notes.append(f"clipped at the chromosome start: {1 - start} bp {side} missing")
        start = 1
    if end > chrom_len:
        side = "downstream" if strand == "+" else "upstream"
        notes.append(f"clipped at the chromosome end: {end - chrom_len} bp {side} missing")
        end = chrom_len

    # --- nothing left? (the gene lies outside the chromosome: genome and annotation do not match)
    #     The old extractor wrote such empty regions without a word; here it is said out loud.
    length = end - start + 1
    if length <= 0:
        notes.append("EMPTY: the region lies outside the chromosome "
                     "(are the genome and the annotation from the same assembly?)")
        length = 0

    return {"chrom": gene["chrom"], "strand": strand,
            "start": start, "end": end,
            "bed_start": start - 1, "bed_end": end,          # the one and only conversion
            "length": length,
            "tss": tss_of(strand, t) if t else None,
            "note": "; ".join(notes)}


# ---------------------------------------------------------------------------
# 4. Cutting the region from the genome, and checking what came out
# ---------------------------------------------------------------------------
# Python (and pyfaidx) never complain about a bad cut: text[500:100] or a cut past the end simply
# gives an empty or shorter text. The old extractor.py wrote such empty sequences without a word.
# cut_region() therefore checks every cut, and a sequence with a problem is never written to the
# FASTA: its gene gets the problem as its status in the table and is counted on screen at the end.

def check_sequence(seq, r):
    """
    Check a sequence right after it was cut, before anything is written.
    seq: the cut sequence; r: its region from region_of()
    return: '' if all is well, otherwise the problem, starting with its code:
        EMPTY            nothing was cut
        LENGTH_MISMATCH  fewer / more bases than the coordinates ask for (a 1-base slip lands here)
        ALL_N            only N: the region is a gap in the genome assembly
    """
    if not seq:
        return f"EMPTY: nothing was cut at {r['chrom']}:{r['start']}-{r['end']}"
    if len(seq) != r["length"]:
        return f"LENGTH_MISMATCH: {len(seq)} bases cut, {r['length']} expected"
    if seq.upper().count("N") == len(seq):
        return "ALL_N: the region is a gap in the genome assembly (only N)"
    return ""


def cut_region(genome, r):
    """
    Cut region r (from region_of) from the genome, on the plus strand, and check it.
    genome: the genome opened with pyfaidx.Fasta(..., as_raw=True)
    return: (sequence, problem)  problem is '' when the cut is fine, otherwise
        CHROM_NOT_IN_GENOME (the genome file has no chromosome with this name) or a code of check_sequence()
    """
    if r["chrom"] not in genome:
        return "", f"CHROM_NOT_IN_GENOME: no '{r['chrom']}' in the genome file"
    if r["length"] == 0:
        return "", f"EMPTY: {r['note']}"
    seq = genome[r["chrom"]][r["bed_start"]:r["bed_end"]]     # 0-based numbers, as pyfaidx counts
    return seq, check_sequence(seq, r)


# ---------------------------------------------------------------------------
# 5. Reading the gene list (-i)
# ---------------------------------------------------------------------------
ENSG_ID = re.compile(r"^(ENSG\d{11})(\.\d+)?$", re.IGNORECASE)    # ENSG + 11 digits, version suffix allowed
RESOLVED = ("OK", "MULTI_GENE")                                     # resolve_gene.py rows that name a gene


def read_input(path):
    """
    Read the list of genes to cut. Two kinds of file are accepted:
      1. the table written by resolve_gene.py: tab-separated, '#' lines on top, columns 'status' and 'ensg'
      2. a plain list of Ensembl gene IDs, one per line. A header line and version suffixes (.17) are allowed;
         if a line has several columns (tab, comma or semicolon), the first column holding an ENSG is used.
    Every row of the file comes back, also the ones that cannot be cut, so that none disappears silently.

    return: one dict per row, in file order:
        line        where the row is in the user's list ("line 3"; for a resolve_gene.py table, its 'source')
        input       what the row said (accession, ENSG ...)
        symbol      gene name if the file gives one
        candidates  [[ENSG, ...], ...]  one inner list per candidate gene, IDs without version
                    (one gene for OK rows; several for MULTI_GENE rows; a gene can have more than one ENSG)
        status      ''  -> to be cut;  otherwise why the row is not cut
        note        more detail
    """
    raw = open(path, "rb").read()
    try:
        text = raw.decode("utf-8-sig")
    except UnicodeDecodeError:
        text = raw.decode("cp1254")                     # old Turkish Excel files
    lines = [(n, l.rstrip("\r\n")) for n, l in enumerate(text.split("\n"), 1)]
    lines = [(n, l) for n, l in lines if l.strip() and not l.lstrip().startswith("#")]
    if not lines:
        sys.exit(f"{path}: no gene in the file")

    def version_less(x):
        return x.strip().split(".")[0].upper()

    rows = []
    first = [c.strip().lower() for c in lines[0][1].split("\t")]
    if "status" in first and "ensg" in first:
        # --- 1. resolve_gene.py table -------------------------------------------------------
        print(f"\nInput: {path} is a resolve_gene.py table")
        col = {name: i for i, name in enumerate(first)}
        for n, l in lines[1:]:
            c = l.split("\t") + [""] * len(first)
            status, ensg = c[col["status"]].strip(), c[col["ensg"]].strip()
            # 'source' says where the row came from in the user's own list (e.g. "line 3")
            where = c[col["source"]].strip() if "source" in col else f"line {n}"
            row = {"line": where, "input": c[col.get("input", 0)].strip(), "symbol": c[col.get("symbol", 0)].strip(),
                   "candidates": [], "status": "", "note": ""}
            if status not in RESOLVED:
                row["status"] = status or "NO_STATUS"
                why = [x for x in (c[col["note"]].strip() if "note" in col else "",
                                   c[col["organism"]].strip() if "organism" in col and status == "NOT_HUMAN" else "")
                       if x]
                row["note"] = "not resolved to a gene by resolve_gene.py" + (": " + "; ".join(why) if why else "")
            else:
                # genes are separated by ';', the ENSG IDs of one gene by ','
                groups = [[version_less(x) for x in g.split(",") if x.strip()] for g in ensg.split(";")]
                names = row["symbol"].split(";") + [""] * len(groups)
                dropped = [names[i] or f"gene {i + 1}" for i, g in enumerate(groups) if not g]
                row["candidates"] = [g for g in groups if g]
                if dropped and row["candidates"]:
                    row["note"] = "no Ensembl ID, left out: " + ", ".join(dropped)
                if not row["candidates"]:
                    row["status"], row["note"] = "NO_ENSG", "resolve_gene.py found no Ensembl ID for this gene"
            rows.append(row)
    else:
        # --- 2. plain list ----------------------------------------------------------------
        print(f"\nInput: {path} is a plain list of Ensembl gene IDs")
        for k, (n, l) in enumerate(lines):
            fields = [f.strip() for f in re.split(r"[\t,;]", l)]
            hit = next((f for f in fields if ENSG_ID.match(f)), None)
            if hit is None and k == 0:
                print(f"  line {n} taken as a header: {l.strip()[:60]}")
                continue
            row = {"line": f"line {n}", "input": l.strip(), "symbol": "", "candidates": [], "status": "", "note": ""}
            if hit is None:
                row["status"], row["note"] = "REJECTED", "no Ensembl gene ID (ENSG + 11 digits) on this line"
            else:
                row["input"], row["candidates"] = hit, [[version_less(hit)]]
            rows.append(row)

    # --- the same gene twice: cut once, say where the first one is -----------------------------
    seen = {}
    for row in rows:
        if row["status"] or len(row["candidates"]) != 1:
            continue
        key = tuple(row["candidates"][0])
        if key in seen:
            row["status"], row["note"] = "DUPLICATE", f"same gene as {seen[key]}"
        else:
            seen[key] = row["line"]

    todo = sum(not r["status"] for r in rows)
    print(f"  {len(rows)} row(s): {todo} to cut, {len(rows) - todo} not cut")
    for code in sorted({r["status"] for r in rows if r["status"]}):
        print(f"    {code:<14} {sum(r['status'] == code for r in rows)}")
    return rows


# ---------------------------------------------------------------------------
# 6. Choosing the gene and the transcript of each row
# ---------------------------------------------------------------------------
def choose(row, genes, choice, mode):
    """
    Decide which gene (ENSG) and which transcript of a row are cut.
    row: from read_input(); genes: from read_gtf(); choice: 'mane' | 'canonical'; mode: -r
    - A gene can have several ENSG IDs (e.g. one on an alternative haplotype): the ID that is in the
      annotation and has the asked transcript is used.
    - Several candidate genes (MULTI_GENE): the one with the asked transcript (MANE Select / canonical)
      is used. If several or none have it, nothing is guessed: the row gets MULTI_GENE_UNRESOLVED.
    return: {"status", "note", "ensg", "tid", "t"}   status '' = to be cut
    """
    options = []                                  # one per candidate gene found in the annotation
    for cand in row["candidates"]:
        best = None
        for e in (x for x in cand if x in genes):
            tid, t, note = pick_transcript(genes[e], choice)
            if best is None or (tid and not note and (not best["tid"] or best["note"])):
                best = {"ensg": e, "tid": tid, "t": t, "note": note}
        if best:
            options.append(best)
    if not options:
        return {"status": "NOT_IN_GTF", "ensg": "", "tid": None, "t": None,
                "note": "ID not in the annotation (retired ID, or a gene outside the primary assembly)"}
    if len(options) > 1:
        names = ", ".join(genes[o["ensg"]]["name"] or o["ensg"] for o in options)
        good = [o for o in options if o["tid"] and not o["note"]]
        if len(good) != 1:
            return {"status": "MULTI_GENE_UNRESOLVED", "ensg": "", "tid": None, "t": None,
                    "note": f"{len(good)} of the candidates have the asked transcript; choose one: {names}"}
        o = dict(good[0], note=f"chosen among candidates: {names}")
    else:
        o = options[0]
    if o["tid"] is None and mode != "gene":
        return dict(o, status="NO_TRANSCRIPT")
    return dict(o, status="")


# ---------------------------------------------------------------------------
# 7. Reference files: use them if present, otherwise download (only to the default place)
# ---------------------------------------------------------------------------
ENSEMBL = f"https://ftp.ensembl.org/pub/release-{RELEASE}"
DEFAULT_URL = {
    "genome": f"{ENSEMBL}/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa.gz",
    "gtf": f"{ENSEMBL}/gtf/homo_sapiens/Homo_sapiens.GRCh38.{RELEASE}.gtf.gz",
}


def download(url, path):
    """Download url to path with progress; written to path.part first, renamed only when complete."""
    import os
    import time
    import requests
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    print(f"  downloading {url}")
    part, done, t0, shown = path + ".part", 0, time.time(), 0
    with requests.get(url, stream=True, timeout=60) as r:
        r.raise_for_status()
        total = int(r.headers.get("content-length", 0))
        with open(part, "wb") as f:
            for chunk in r.iter_content(1 << 20):
                f.write(chunk)
                done += len(chunk)
                if time.time() - shown > 10:
                    shown = time.time()
                    print(f"    {done / 1e6:,.0f} MB" + (f" of {total / 1e6:,.0f} MB" if total else ""), flush=True)
    if total and done != total:
        sys.exit(f"download incomplete ({done} of {total} bytes): run again")
    os.replace(part, path)
    print(f"  done: {path} ({done / 1e6:,.0f} MB, {time.time() - t0:.0f} s)")


def gunzip(src, dst):
    """Unpack a .gz file (pyfaidx needs the genome unpacked)."""
    import gzip
    import os
    import shutil
    print(f"  unpacking {src} -> {dst}")
    with gzip.open(src, "rb") as fi, open(dst + ".part", "wb") as fo:
        shutil.copyfileobj(fi, fo, 1 << 24)
    os.replace(dst + ".part", dst)


def reference_files(args, defaults):
    """Make sure the GTF and the unpacked genome exist; download them only to the default paths."""
    import os
    if not os.path.exists(args.gtf):
        if args.gtf != defaults["gtf"]:
            sys.exit(f"GTF not found: {args.gtf}")
        download(DEFAULT_URL["gtf"], args.gtf)
    fa = args.genome[:-3] if args.genome.endswith(".gz") else args.genome
    if not os.path.exists(fa):
        if os.path.exists(fa + ".gz"):
            gunzip(fa + ".gz", fa)
        elif args.genome == defaults["genome"]:
            download(DEFAULT_URL["genome"], fa + ".gz")
            gunzip(fa + ".gz", fa)
        else:
            sys.exit(f"genome not found: {args.genome}")
    return fa


# ---------------------------------------------------------------------------
# 8. Writing: masking, chromosome names, output files
# ---------------------------------------------------------------------------
def mask(seq, r, how, exons):
    """Replace with N, the length never changes. repeats: soft-masked (lower case) bases;
    exons: bases inside the gene's exons (all transcripts). Coordinates 1-based, as in r and the GTF."""
    if how == "repeats":
        return "".join("N" if c.islower() else c for c in seq)
    if how == "exons":
        s = list(seq)
        for a, b in exons:
            for p in range(max(a, r["start"]), min(b, r["end"]) + 1):
                s[p - r["start"]] = "N"
        return "".join(s)
    return seq


def chrom_name(chrom, style):
    """'17' (Ensembl) or 'chr17' (UCSC); MT -> chrM. Scaffold names are left as they are."""
    if style == "ucsc" and (chrom.isdigit() or chrom in ("X", "Y", "MT")):
        return "chrM" if chrom == "MT" else "chr" + chrom
    return chrom


# ---------------------------------------------------------------------------
# Program (runs only when the file is started, not when it is imported)
# ---------------------------------------------------------------------------
def main(argv=None):
    """Run get_region from the command line (also the 'get-region' command of the package)."""
    import datetime
    import platform
    args = parse_args(argv)
    defaults = {"genome": "data/Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa",
                "gtf": f"data/Homo_sapiens.GRCh38.{RELEASE}.gtf.gz"}
    print(f"get_region.py version {VERSION}")
    print(f"system: {platform.system()} {platform.release()}, Python {platform.python_version()}")

    rows = read_input(args.input)
    wanted = {e for r in rows if not r["status"] for g in r["candidates"] for e in g}
    if not wanted:
        sys.exit("nothing to cut")

    fa = reference_files(args, defaults)
    genes = read_gtf(args.gtf, wanted, with_exons=(args.mask == "exons"))
    from pyfaidx import Fasta
    print(f"\nGenome: {fa}  (the first time an index .fai is made next to it, about a minute)")
    genome = Fasta(fa, as_raw=True)

    columns = ["line", "input", "status", "ensg", "symbol", "transcript", "transcript_type",
               "chrom", "strand", "tss", "start", "end", "length", "note"]
    soft_masked = False                       # did any cut sequence carry lower-case (repeat) letters?
    table, n_seq, cut_at = [], 0, {}         # cut_at: ENSG -> line where it was cut (no gene twice)
    with open(args.output + ".fasta", "w", encoding="utf-8", newline="\n") as ffa, \
         open(args.output + ".bed", "w", encoding="utf-8", newline="\n") as fbed:
        for row in rows:
            out = dict.fromkeys(columns, "")
            out.update(line=row["line"], input=row["input"], status=row["status"], note=row["note"],
                       symbol=row["symbol"])
            if not row["status"]:
                c = choose(row, genes, args.transcript, args.region)
                out.update(status=c["status"], ensg=c["ensg"], note="; ".join(x for x in (row["note"], c["note"]) if x))
                if c["ensg"]:
                    g = genes[c["ensg"]]
                    out.update(symbol=g["name"] or row["symbol"], strand=g["strand"])
                if not c["status"] and c["ensg"] in cut_at:
                    out.update(status="DUPLICATE",
                               note="; ".join(x for x in (out["note"], f"same gene as {cut_at[c['ensg']]}") if x))
                elif not c["status"]:
                    cut_at[c["ensg"]] = row["line"]
                    g = genes[c["ensg"]]
                    if c["tid"]:
                        out.update(transcript=c["tid"],
                                   transcript_type="MANE_Select" if "MANE_Select" in c["t"]["tags"] else "Ensembl_canonical")
                    if g["chrom"] not in genome:
                        out.update(status="CHROM_NOT_IN_GENOME", chrom=g["chrom"],
                                   note=f"no '{g['chrom']}' in the genome file (genome and annotation do not match?)")
                        table.append(out)
                        continue
                    r = region_of(g, c["t"], args.region, args.upstream, args.downstream, len(genome[g["chrom"]]))
                    seq, problem = cut_region(genome, r)
                    name = chrom_name(r["chrom"], args.chr_style)
                    out.update(chrom=name, tss=r["tss"] or "", start=r["start"], end=r["end"], length=r["length"])
                    if r["note"]:
                        out["note"] = "; ".join(x for x in (out["note"], r["note"]) if x)
                    if problem:
                        out.update(status=problem.split(":")[0], note="; ".join(x for x in (out["note"], problem) if x))
                    else:
                        soft_masked = soft_masked or any(ch.islower() for ch in seq)
                        seq = mask(seq, r, args.mask, g["exons"])
                        label = f"{out['symbol']}|{c['ensg']}|{c['tid'] or '-'}"
                        ffa.write(f">{label} {name}:{r['start']}-{r['end']} plus_strand gene_strand={g['strand']} "
                                  f"region={args.region} up={args.upstream} down={args.downstream} "
                                  f"tss={r['tss'] or '-'} mask={args.mask}\n")
                        for k in range(0, len(seq), 60):
                            ffa.write(seq[k:k + 60] + "\n")
                        fbed.write(f"{name}\t{r['bed_start']}\t{r['bed_end']}\t{label}\t0\t{g['strand']}\n")
                        out["status"] = "OK"
                        n_seq += 1
            table.append(out)

    with open(args.output + ".tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write(f"# get_region.py {VERSION}  run {datetime.datetime.now():%Y-%m-%d %H:%M}  "
                f"{platform.system()} {platform.release()}, Python {platform.python_version()}\n")
        f.write(f"# command: {' '.join(sys.argv)}\n")
        f.write(f"# genome: {fa}\n# annotation: {args.gtf} (Ensembl {RELEASE})\n")
        f.write(f"# coordinates: start/end/tss counted from 1 (as in the GTF); the .bed file counts from 0\n")
        f.write("\t".join(columns) + "\n")
        for out in table:
            f.write("\t".join(str(out[c]).replace("\t", " ") for c in columns) + "\n")

    print(f"\n{n_seq} sequence(s) written: {args.output}.fasta, {args.output}.bed")
    if args.mask == "repeats" and n_seq and not soft_masked:
        print("WARNING: no lower-case (soft-masked) letter in any cut sequence, so --mask repeats changed nothing."
              "\n         The genome is probably not soft-masked: use Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa")
    print(f"one line per input row: {args.output}.tsv")
    not_cut = [t for t in table if t["status"] != "OK"]
    if not_cut:
        print(f"{len(not_cut)} row(s) NOT cut:")
        for code in sorted({t["status"] for t in not_cut}):
            print(f"   {code:<22} {sum(t['status'] == code for t in not_cut)}")


if __name__ == "__main__":
    main()
