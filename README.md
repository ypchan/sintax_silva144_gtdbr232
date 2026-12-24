# SILVA 144 and GTDB R232 SSU reference databases

[Releases](https://github.com/ypchan/sintax_silva144_gtdbr232/releases) · [Classification](#classify-queries) · [Rebuild](#rebuild-from-the-original-releases) · [Data attribution](#attribution-and-reuse)

Use **GTDB R232** to classify bacterial and archaeal SSUs with genome-derived taxonomy. Use **SILVA 144 NR99** for a broader reference that includes eukaryotes. The GTDB SINTAX FASTA and the aligned ARB database share the same 201,010 sequence IDs and selected lineages.

**[Download v1.0.0](https://github.com/ypchan/sintax_silva144_gtdbr232/releases/tag/v1.0.0)** · [SHA256SUMS](https://github.com/ypchan/sintax_silva144_gtdbr232/releases/download/v1.0.0/SHA256SUMS) · [Download and verify from the command line](#download-prebuilt-references)

| Archive | Extracted file | Records | Use |
|---|---|---:|---|
| [GTDB_R232_SINTAX.tar.gz](https://github.com/ypchan/sintax_silva144_gtdbr232/releases/download/v1.0.0/GTDB_R232_SINTAX.tar.gz) | `gtdb232_longest.sintax.fa` | 201,010 | VSEARCH SINTAX, domain to species |
| [GTDB_R232_ARB.tar.gz](https://github.com/ypchan/sintax_silva144_gtdbr232/releases/download/v1.0.0/GTDB_R232_ARB.tar.gz) | `gtdbr232_10kcontig_arc900_bac1200.arb` | 201,010 | SINA alignment, nearest neighbours and LCA |
| [SILVA_144_SINTAX.tar.gz](https://github.com/ypchan/sintax_silva144_gtdbr232/releases/download/v1.0.0/SILVA_144_SINTAX.tar.gz) | `SILVA_144_SSURef_NR99.sintax.fa` | 905,628 | VSEARCH SINTAX, ranked names through genus where available |

These are independently prepared derivatives. The GTDB ARB uses the SILVA alignment coordinate system and GTDB labels. It contains only the selected GTDB records.

## Download prebuilt references

Use Linux or WSL with Git, Bash, curl, GNU coreutils and tar. The repository contains the code and small audit tables. Data files are separate release assets.

```bash
git clone https://github.com/ypchan/sintax_silva144_gtdbr232.git
cd sintax_silva144_gtdbr232
bash scripts/download_release.sh all
(cd downloads && sha256sum -c SHA256SUMS)
mkdir -p db
for f in downloads/*.tar.gz; do tar -xzkf "$f" -C db; done
```

For just one file, replace `all` with `gtdb`, `arb` or `silva`. The script checks the selected file against `SHA256SUMS` before returning. Extract only that archive, for example `tar -xzkf downloads/GTDB_R232_SINTAX.tar.gz -C db` after creating `db/`. The full checksum command requires all three. Use a fresh extraction directory to keep different releases separate.

## Classify queries

Use a FASTA file named `queries.fa` with unique sequence IDs. Record the output of `vsearch --version` or `sina --version`. The Python build tools require Python 3.10+ on Linux. SINA 1.7.2 is required for the ARB build. One example environment using [Bioconda](https://bioconda.github.io/) is shown below. If only running SINTAX, VSEARCH alone is sufficient.

```bash
conda create -n ssu-ref --override-channels -c conda-forge -c bioconda python=3.10 vsearch=2.30.0 sina=1.7.2 aria2
conda activate ssu-ref
mkdir -p results
```

### VSEARCH SINTAX

```bash
vsearch --sintax queries.fa --db db/gtdb232_longest.sintax.fa \
  --strand both --sintax_cutoff 0.80 --randseed 42 --threads 1 \
  --tabbedout results/gtdb232.sintax.tsv

vsearch --sintax queries.fa --db db/SILVA_144_SSURef_NR99.sintax.fa \
  --strand both --sintax_cutoff 0.80 --randseed 42 --threads 1 \
  --tabbedout results/silva144.sintax.tsv
```

The example checks both orientations. One thread and a fixed seed reduce run-to-run variation. The support threshold of 0.80 is an example. Calibrate it on controls for your locus, read length and target taxa. Read the tab-separated columns as query ID, assignments with bootstrap support, strand and assignments passing the cutoff. Empty assignments are possible. See the [VSEARCH SINTAX manual](https://torognes.github.io/vsearch/dev/commands/vsearch-sintax.1.html).

Headers follow `>ID;tax=d:Domain,p:Phylum,...;`. Rank codes are `d k p c o f g s` for domain, kingdom, phylum, class, order, family, genus and species. The GTDB formatter skips kingdom. Whitespace becomes underscores, reserved characters are percent-encoded and GTDB suffixes such as `Bacillota_I` are retained. Normalization can obscure the original spelling. Rebuild the header maps for exact provenance.

### SINA alignment and lowest common ancestor classification

```bash
ARB=db/gtdbr232_10kcontig_arc900_bac1200.arb
test -s "$ARB" && sina --db "$ARB" -i queries.fa \
  -o results/queries.aligned.fa -o results/gtdb232.sina.csv \
  --search --lca-fields tax_gtdb --fields nearest_slv,lca_tax_gtdb \
  --fasta-write-dna --threads 2
```

`nearest_slv` is SINA's output field for nearest hits even when the reference is GTDB. `lca_tax_gtdb` is the consensus taxonomy. The example leaves search and LCA thresholds at [SINA 1.7.2 defaults](https://sina.readthedocs.io/en/stable/commandline.html). Use a writable database directory for index files. Check the path before opening an ARB because SINA can create an empty database at a missing path.

Inspect a sample of the stored fields directly. `name` is included automatically.

```bash
test -s "$ARB" && sina --prealigned -i "$ARB" --select-step 20000 \
  -o results/reference_fields.csv \
  --fields full_name,acc,tax_gtdb,gtdb_genome,gtdb_locus,gtdb_location,contig_bp,ssu_bp
head -n 5 results/reference_fields.csv
```

| Field | Interpretation |
|---|---|
| `name` | GTDB reference ID, shared with the SINTAX FASTA |
| `acc` | ARB-generated accession. Use `gtdb_genome` for the source assembly |
| `tax_gtdb`, `full_name` | The same selected seven-rank lineage, with GTDB rank prefixes |
| `gtdb_genome`, `gtdb_locus` | Assembly ID and SSU locus from the source header |
| `gtdb_location` | Original GTDB location string, copied verbatim. Do not infer genomic coordinates from this string alone |
| `contig_bp`, `ssu_bp` | Contig length and actual SSU sequence length in bases |

The v1.0.0 ARB uses the nine-field schema called `v1` in the scripts. SINA can request additional fields during alignment and search. With v1, missing `start`, `stop` or `version` can give `loadKey failed` messages and incomplete nearest-hit identifiers. Inspect the CSV before interpreting any warning. The optional `v2` schema adds local accession version `1` and the inclusive interval `1..ssu_bp` on the ungapped SSU. These coordinates are independent of `gtdb_location`. A filename alone cannot distinguish these schemas.

## Rebuild from the original releases

Run commands from the repository root in a fresh working directory on a compute node. The scripts use Python's standard library. The source downloader calls `aria2c`. Only the ARB steps need SINA. The formatter can use `rich` and `rich-argparse` if available.

### 1. Fetch and check original inputs

```bash
python3 scripts/download_sources.py all
python3 scripts/download_sources.py all --verify-only
```

Choose `gtdb` for the GTDB FASTA and taxonomy tables, `template` for the SILVA ARB alignment template, or `silva` for the SILVA FASTA and rank map. Groups can be combined. Downloads resume via `.part` files. The scripts verify SHA-256 before use and refuse mismatches. Pinned digests are in [download_sources.py](scripts/download_sources.py) and [build_sintax.py](scripts/build_sintax.py).

| Original file linked to its source | Role |
|---|---|
| [ssu_all_r232.fna.gz](https://data.gtdb.ecogenomic.org/releases/release232/232.0/genomic_files_all/ssu_all_r232.fna.gz) | All SSU copies in R232.0 |
| [ar53_taxonomy_r232.tsv.gz](https://data.gtdb.ecogenomic.org/releases/release232/232.0/ar53_taxonomy_r232.tsv.gz) | Archaeal genome taxonomy |
| [bac120_taxonomy_r232.tsv.gz](https://data.gtdb.ecogenomic.org/releases/release232/232.0/bac120_taxonomy_r232.tsv.gz) | Bacterial genome taxonomy |
| [SILVA_144_SSURef_NR99_opt.arb.gz](https://www.arb-silva.de/fileadmin/silva_databases/release_144/ARB_files/SILVA_144_SSURef_NR99_opt.arb.gz) | SINA reference alignment, 50,000 columns |
| [SILVA_144_SSURef_NR99_tax_silva_trunc.fasta.gz](https://www.arb-silva.de/fileadmin/silva_databases/release_144/Exports/SILVA_144_SSURef_NR99_tax_silva_trunc.fasta.gz) | Unaligned SILVA SSURef NR99 sequences with lineage text |
| [tax_slv_ssu_144.txt.gz](https://www.arb-silva.de/fileadmin/silva_databases/release_144/Exports/taxonomy/tax_slv_ssu_144.txt.gz) | Full-lineage to rank map for variable-depth eukaryotic paths |

### 2. Build GTDB SINTAX

```bash
python3 scripts/prepare_gtdb.py --raw raw
python3 scripts/audit_exclusions.py --inputs inputs
python3 scripts/build_longest.py --out no_ties_201010 --references --prepare-only -t 2
```

The first command writes `inputs/{copies.tsv,unique.fa,inputs.json}`. The next independently reconstructs the [21 excluded sequence groups](data/excluded_ssu.tsv). The last command applies exclusions, selects representatives and makes the unaligned FASTA and SINTAX database without running SINA.

| Step | Rule | Result |
|---|---|---:|
| Read | Join the assembly before `~` to R232 genome taxonomy and keep original FASTA row numbers | 1,133,006 source copies |
| Filter | Contig **>10,000 bp**, actual SSU **≥900 bp** for Archaea or **≥1,200 bp** for Bacteria | 674,155 copies |
| Group | Compare complete uppercase DNA strings after U→T. Retain IUPAC ambiguity symbols and original orientation | 201,031 distinct sequences |
| Exclude | For each sequence, check all copies on equally longest eligible contigs. If multiple lineages tie, remove every eligible copy of that sequence | 21 sequences and 95 eligible copies removed |
| Select | Use the whole lineage on the longest eligible contig. If tied within one lineage, use the earliest source row | 674,060 eligible copies from 217,636 genomes → 201,010 representatives |

**5,577 archaeal and 195,433 bacterial sequences** remain. Distinct SSU copies in one genome can both survive. An identical sequence shared by several genomes gets one record. For 3,600 retained sequences with differing source lineages, the longest contig determines the label. This selection rule does not establish species-level resolution of the marker.

`R0000001` denotes raw FASTA record 1. `U0000001` denotes the first distinct eligible DNA string encountered. Neither identifier is renumbered after exclusions. Under `no_ties_201010/` the key files are:

- `longest_contig/representatives.tsv` links record and sequence IDs to taxonomy, locus and lengths. `copy_to_record.tsv` links eligible copies to winners. `conflict_winners.tsv` contains the 3,600 discordant groups.
- `references/gtdb232_longest.sintax.fa`, `references/GTDB_R232_longest.fa.gz` and `references/gtdb232_longest.headers.tsv.gz` contain the SINTAX, plain taxonomy and header map outputs. `references/verified.json` stores checksums.
- `inputs/` contains the filtered records. `build_longest.log` records progress.

`build_sintax.py --db gtdb232` is an alternative all-copy export with 96 source rows excluded before length filtering. It produces a different dataset. For the released selection use the commands above or reformat its filtered tables with `--db gtdb232_longest --selected no_ties_201010`.

### 3. Build the GTDB ARB with SINA 1.7.2

```bash
python3 scripts/build_longest.py --references --schema v1 --probe-only \
  --arb raw/SILVA_144_SSURef_NR99_opt.arb.gz -t 2
python3 scripts/build_longest.py --references --schema v1 \
  --arb raw/SILVA_144_SSURef_NR99_opt.arb.gz -t 2
```

The runner verifies and decompresses the template privately, aligns 64 sequences first, tests nine ARB records and processes the remaining sequences in batches of 25,000. It validates IDs, alignment width and ungapped DNA before reusing batches. Repeat the same command after an interruption. `-t` sets SINA's worker limit. ARB writing is serial. Keep enough temporary space for the template, alignments and readback files.

For the release, a separate metadata upgrade reused the original alignments and ARB accessions. The commands above write the same v1 fields during the initial build. The ARB conversion uses SINA's `--prealigned` mode and `; key=value` FASTA comment lines. The script reads back every alignment and requested field, then tests retrieval for both domains. The completed files are `no_ties_201010/gtdbr232_10kcontig_arc900_bac1200.arb` and `no_ties_201010/verified.json`. Compare record content and checksums from the corresponding build. Binary identity between independent SINA runs is not assumed.

For the optional extended schema, select `--schema v2` from the beginning in a separate output directory. To add the extended fields to a compatible verified v1 build without realigning, run `python3 scripts/upgrade_r232_fields.py --probe-only` followed by `python3 scripts/upgrade_r232_fields.py -t 2`. This writes a separate `*_fields_v2.arb` and `no_ties_201010/fields_v2_verified.json`. It checks both LCA fields and rejects a logged `loadKey failed`.

### 4. Build SILVA SINTAX independently

```bash
python3 scripts/build_sintax.py --db silva144 --flat -t 2 \
  --silva raw/SILVA_144_SSURef_NR99_tax_silva_trunc.fasta.gz \
  --ranks raw/tax_slv_ssu_144.txt.gz --out results/silva144
```

This keeps the original 905,628 records, including 32,178 Archaea, 626,354 Bacteria and 247,096 Eukaryota. GTDB length thresholds do not apply. Organellar records, repeated sequences and unresolved labels are retained. For Archaea and Bacteria the first seven ranked fields are used. Eukaryota ranks are resolved by complete ancestry from the rank map. If a rank appears repeatedly, the deepest mapped label wins. No species is inferred from the final organism description.

The output directory contains `SILVA_144_SSURef_NR99.sintax.fa`, `silva144.headers.tsv.gz` and `silva144.summary.json`. Repeated FASTA IDs receive a one-based `_rowN` suffix. The formatter checks domain counts, DNA symbols and uncompressed checksums of the FASTA and mapping table. Use a new output directory for a new build.

### 5. Test and package

```bash
PYTHONPATH=scripts python3 -m unittest discover -s tests -v

python3 scripts/release.py pack \
  --arb no_ties_201010/gtdbr232_10kcontig_arc900_bac1200.arb \
  --report no_ties_201010/verified.json \
  --silva results/silva144/SILVA_144_SSURef_NR99.sintax.fa --out release
python3 scripts/release.py verify release
```

The offline tests include simulated SINA calls. A full ARB build requires the original inputs and SINA. Packing checks the GTDB build receipts, writes only the three reference files into separate archives and generates `SHA256SUMS`. The standalone archive check inspects filenames, checksums, FASTA headers, sequence alphabets and domain counts. It checks the ARB binary signature only. Use the build-time SINA readback to verify ARB contents.

## Attribution and reuse

- **GTDB R232.0** — [Genome Taxonomy Database](https://gtdb.ecogenomic.org/), [source release](https://data.gtdb.ecogenomic.org/releases/release232/232.0/), [terms](https://gtdb.ecogenomic.org/licenses). The selected GTDB sequence references, taxonomy, exclusion table and ARB derivative are distributed under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/). Modifications include quality filters, selection, formatting and alignment.
- **SILVA 144** — [SILVA ribosomal RNA database project](https://www.arb-silva.de/), [release terms](https://www.arb-silva.de/fileadmin/silva_databases/release_144/Exports/LICENSE.txt), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The SILVA derivative reformats sequences and taxonomic labels. The original SILVA ARB supplies the alignment coordinates for GTDB.
- Cite the source releases and software actually used, including [SINA](https://doi.org/10.1093/bioinformatics/bts252), [VSEARCH](https://doi.org/10.7717/peerj.2584) and [SINTAX](https://doi.org/10.1101/074161). The data licences above apply to the respective data products.
