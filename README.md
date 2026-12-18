## iceberg-scraper

[ICEberg 3.0](https://tool2-mml.sjtu.edu.cn/ICEberg3/Browse.html) is a database of integrative and conjugative elements (ICEs) and integrative mobilizable elements (IMEs) in bacteria. It compiles both experimentally validated and computationally predicted ICEs and IMEs in one comprehensive database.

The general table shows one row per ICE/IME, with additional details available upon clicking on an element name. For particular use cases, it is beneficial to have those details available as additional columns in the same row as the main table. This repository contains scripts to scrape the ICEberg database.

If you are using these tables as benchmark data, read [DATA_NOTES.md](DATA_NOTES.md) first:
it covers which entries are usable ground truth, how to locate an element in its genome FASTA,
and why the comparator genomes are not negatives.

## Usage

Requires Python with [BeautifulSoup](https://www.crummy.com/software/BeautifulSoup/); everything else is from the standard library.

```bash
conda create -n iceberg-scraper python beautifulsoup4
conda activate iceberg-scraper
```

The scraper downloads the main table and then one detail page per element, merging both into a single row:

```bash
# two ICEs, printed to screen, to check things work
python scripts/iceberg_scraper.py --limit 2

# all experimentally validated IMEs, cached, written as TSV
python scripts/iceberg_scraper.py --type IME --experimental yes --cache-dir cache -o ime.tsv
```

| Flag | Description |
| --- | --- |
| `--type ICE\|IME\|CIME` | Element type (default `ICE`) |
| `--experimental yes\|no\|all` | `yes` keeps experimentally validated entries only; `no` keeps in-silico and GenBank-only ones (default `all`) |
| `--host PATTERN` | Keep entries whose host strain matches this case-insensitive regular expression, e.g. `Pseudomonas` or `Pseudomonas\|Burkholderia` |
| `--genome-context VALUES` | Keep only elements sitting in a given kind of sequence record (see below) |
| `--limit N` | Stop after N entries (default: all) |
| `--table-only` | Main table only, no detail pages |
| `--cache-dir DIR` | Store downloaded pages so reruns and resumed runs skip them |
| `--delay SECONDS` | Wait between downloads (default 0.5) |
| `--show-detail ID` | Print one element's parsed detail page and exit |
| `-o FILE` | Output file; `.csv` gives CSV, anything else TSV (default: screen) |

Output is one row per element with the table columns (name, family, status, size, host, cargo function) followed by the detail-page columns, of which the most useful are `organism`, `coordinates`, `genome_accession`, `coord_start`, `coord_end`, `gc_ice`, `insertion_site` and `relaxase_family`.

`--host` and `--experimental` filter the main table before any detail pages are downloaded, so combining them with `--table-only` gives instant counts. For example, 72 of the 2065 ICEs have a *Pseudomonas* host.

### Which sequence record the coordinates refer to

The coordinates on a detail page do not always point into a genome: many elements were deposited as GenBank entries of their own. Each row is therefore classified in a `genome_context` column, judged from the accession format and the amount of flanking sequence around the element:

| Value | Meaning |
| --- | --- |
| `assembled_replicon` | Embedded in a chromosome- or plasmid-scale assembly |
| `wgs_contig` | On a small WGS contig |
| `standalone_record` | The record *is* the element, with no host sequence |
| `small_record` | A cloned region barely larger than the element |
| `no_sequence` | No accession or coordinates given |

Use `--genome-context assembled_replicon` to keep only elements that sit inside a genome. Note that with this filter `--limit` counts kept rows, so scanning continues until that many are found.

## Example: extracting all experimentally validated ICEs/IMEs

```bash
for TYPE in ICE IME; do
    python scripts/iceberg_scraper.py --type $TYPE --experimental yes \
        --cache-dir cache -o results/${TYPE}_experimental_all.tsv
    python scripts/add_assembly_accessions.py results/${TYPE}_experimental_all.tsv \
        --cache-dir ncbi_cache -o results/${TYPE}_experimental_all_assemblies.tsv
done
```

This yields 388 ICEs and 37 IMEs, of which only a minority can be traced to a genome assembly:

| | ICE | IME |
| --- | --- | --- |
| Entries | 388 | 37 |
| `assembled_replicon` | 73 (18.8%) | 3 (8.1%) |
| With an assembly accession | 72 (18.6%) | 3 (8.1%) |
| …of complete-genome level | 62 | 2 |

Most of the rest are `standalone_record` (157), `no_sequence` (93) or `small_record` (62) — expected here, since experimentally validated elements were usually characterised and deposited individually, before their host strains were sequenced. Computationally predicted entries, found by scanning assembled genomes, do much better: 41 of the 72 *Pseudomonas* ICEs resolve to a complete genome.

## Appendix: adding NCBI genome assembly accession number

Some users may want to use the entire genome of the strain where a certain ICE is found. To do this, we added a script that takes an ICE/IME scrape table, and queries NCBI to fetch the genome assembly accession number.

```bash
python scripts/add_assembly_accessions.py results/ICE_experimental_all.tsv \
    --cache-dir ncbi_cache -o results/ICE_experimental_all_assemblies.tsv
```

By default only `assembled_replicon` rows are looked up, since the other categories have no host genome to find; pass `--contexts all` to try every row anyway. Use `--cache-dir` to make reruns free, and `--delay` (default 0.4 s) to stay within NCBI's limit of three requests per second.

Added columns: `assembly_gca` and `assembly_gcf` (both are reported, whichever the input accession belongs to), `assembly_level`, `assembly_length`, `replicon_type` (chromosome or plasmid), `replicon_name`, `record_length`, `tax_id`, `species_taxid`, and `assembly_error` for rows that could not be resolved. A few entries never resolve, usually because the accession ICEberg lists no longer exists at NCBI.

## Appendix: downloading focal and comparator genomes

To compare an element against close relatives, `fetch_comparator_genomes.py` downloads each
focal genome together with a few other genomes of the same species. It needs the NCBI
`datasets` CLI:

```bash
conda install -c conda-forge ncbi-datasets-cli

# see what would be selected, without downloading anything
python scripts/fetch_comparator_genomes.py results/ICE_experimental_all_assemblies.tsv \
    --manifest-only --cache-dir ncbi_cache

# then fetch the genome FASTA files
python scripts/fetch_comparator_genomes.py results/ICE_experimental_all_assemblies.tsv \
    -n 5 --cache-dir ncbi_cache --outdir genomes
```

Comparator sets are built once per **species** (grouped by `species_taxid`), not per element,
since many elements share a host species.

| Flag | Description |
| --- | --- |
| `-n N` | Comparators per species (default 5) |
| `--min-completeness` | CheckM floor, default 95; genomes without a score are kept |
| `--min-contiguity` | Largest contig as a share of the genome, default 0.70 |
| `--levels` | Preferred assembly levels (default `complete_genome,chromosome`) |
| `--no-genus-fallback` | Do not top up short species from the genus |
| `--max-genus-species` | Treat a genus as tight enough for fallback up to this many species (default 10) |
| `--manifest-only` | Select and write the manifest, download nothing |
| `--no-focal` | Skip the focal genomes themselves |
| `--outdir DIR` | Download folder (default `genomes`) |

A genome is admitted if its assembly level is Complete Genome or Chromosome, **or** its
largest contig covers at least `--min-contiguity` of the total. These are deliberately an or:
complete genomes split over several replicons score low on contiguity, so requiring it would
discard them. The CheckM floor is waived for a species only when *every* qualifying genome
falls below it, which happens where the marker set fits a lineage poorly; such genomes are
marked `completeness_waived`.

Selection is deterministic and takes the species reference genome first, then one genome per
BioProject in turn, so a single study cannot fill every slot. Species with too few genomes
are topped up from the genus, but only for unassigned `sp.` taxa or genera within
`--max-genus-species`; broader genera are left short rather than filled with distant
relatives. Genus picks take one genome per species and are labelled `rank_used=genus`.
Remaining shortfalls are reported per species with their cause.

Two tables are written: `results/comparator_manifest.tsv`, one row per genome, and
`results/comparator_manifest_summary.tsv`, one row per focal genome with its comparator
counts, species and a `notes` column flagging waived floors, genus fallback and broad
genera. Read the summary first. Both are committed; `genomes/` is git-ignored and
re-fetchable from the manifest. Re-running skips genomes already on disk.

## AI usage statement

Scripts in this repository were developed with Claude Opus 5.5 and 5. The scientific ideas and decisions were made by me, and all output was verified by me as well.

## References

> M. Wang, G Liu, M Liu, C Tai, Z. Deng, J Song, H.Y. Ou. ICEberg 3.0: functional categorization and analysis of the integrative and conjugative elements in bacteria. Nucleic Acids Research.2024 Jan 5; 52(D1):D732-D737. doi: 10.1093/nar/gkad935
