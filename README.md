# acc2region

**From any accession number or sequence to the genomic region of its human gene.**

acc2region is the revised and restructured version of dna_extractor, an earlier tool by the
same author. It was rebuilt from the ground up: the input side now accepts many kinds of
identifiers, and the region side was rewritten (the strand handling of dna_extractor placed
promoter windows in the wrong place).

The code of this repository was developed with the support of Claude (Anthropic, Opus model).

## The two commands

| Command | Does | Input | Output |
|---|---|---|---|
| `resolve-gene` | finds the human gene (Ensembl ENSG) of any identifier or sequence | RefSeq, GenBank/ENA/DDBJ, Ensembl, UniProt numbers; FASTA (protein or DNA); lists (.txt/.tsv/.csv) | `resolved_genes.tsv` |
| `get-region` | cuts the genomic region of each gene: TSS window, transcript or whole gene, with flanks | `resolved_genes.tsv` or a list of ENSG IDs | FASTA (plus strand), BED, one-line-per-gene table |

Reference data: Ensembl release 116, GRCh38 (genome and gene annotation from the same release),
MANE Select or Ensembl canonical transcripts.

## Installation

### 1. Miniconda (skip if you already have conda)

Miniconda brings Python with it; no separate Python installation is needed.

Windows (PowerShell):

```powershell
Invoke-WebRequest -Uri "https://repo.anaconda.com/miniconda/Miniconda3-latest-Windows-x86_64.exe" -OutFile "miniconda.exe"
Start-Process -FilePath ".\miniconda.exe" -ArgumentList "/S" -Wait
```

Then open **Anaconda Prompt** from the Start menu.

Linux (x86_64):

```bash
curl -O https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
bash Miniconda3-latest-Linux-x86_64.sh
```

macOS (Apple silicon):

```bash
curl -O https://repo.anaconda.com/miniconda/Miniconda3-latest-MacOSX-arm64.sh
bash Miniconda3-latest-MacOSX-arm64.sh
```

Then open a new terminal. Other systems and installers:
[Miniconda documentation](https://www.anaconda.com/docs/getting-started/miniconda/install/overview).

### 2. acc2region

From here on the commands are the same on every system. Git is not needed.

```
conda create -n acc2region -c conda-forge --override-channels python=3.12
conda activate acc2region
pip install https://github.com/e0zturk/acc2region/archive/refs/tags/v0.1.0.zip
```

Alternatively, with a copy of this repository (Code > Download ZIP), run in its folder:

```
conda env create -f environment.yml
conda activate acc2region
```

## Quick start

Write your identifiers into a text file, one per line, or into a table (.txt, .csv or .tsv).
In a table the column with the identifiers is found by itself, or named with `-col`.
Example, `acc_list.txt`:

```
Gene;Accession
CARS2;NM_001352252.2
DDR2;NM_006182.4
```

Find the genes, then cut their regions:

```
resolve-gene -l acc_list.txt -mail you@example.org
get-region -i resolved_genes.tsv -o regions
```

`get-region` writes `regions.fasta`, `regions.bed` and `regions.tsv` into a `results` folder,
which it creates inside the folder you are working in. By default it cuts 1000 bases on each
side of the transcription start site (TSS), 2001 bases with the TSS itself.

The first `get-region` run downloads the Ensembl 116 genome and annotation into a `data` folder,
which it creates inside the folder you are working in (about 1 GB to download, about 3 GB
unpacked). To use files you already have, give their paths with `--genome` and `--gtf`.

To start from a sequence instead of a number (identified by BLAST at EMBL-EBI, takes minutes):

```
resolve-gene -fa seq_fgfr2.fasta -mail you@example.org
```

The [`examples`](examples) folder holds ready-made input files: `acc_list.txt`, `acc_list.csv`
and `seq_fgfr2.fasta`. Every option is listed with `--help`.

## License

MIT (see `LICENSE`).
