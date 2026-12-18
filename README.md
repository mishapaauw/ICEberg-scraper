## iceberg-scraper

[ICEberg 3.0](https://tool2-mml.sjtu.edu.cn/ICEberg3/Browse.html) is a database of integrative and conjugative elements (ICEs) and integrative mobilizable elements (IMEs) in bacteria. It compiles both experimentally validated and computationally predicted ICEs and IMEs in one comprehensive database.

The general table shows one row per ICE/IME, with additional details available upon clicking on an element name. For particular use cases, it is beneficial to have those details available as additional columns in the same row as the main table. This repository contains scripts to scrape the ICEberg database.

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

This yields 388 ICEs and 37 IMEs. All 425 detail pages parsed without error, but only a minority can be traced to a genome assembly (see the appendix):

| | ICE | IME |
| --- | --- | --- |
| Entries | 388 | 37 |
| `assembled_replicon` | 73 (18.8%) | 3 (8.1%) |
| With an assembly accession | 72 (18.6%) | 3 (8.1%) |
| …of complete-genome level | 62 | 2 |

The remaining ICEs are mostly `standalone_record` (157, 40.5%), `no_sequence` (93, 24.0%) and `small_record` (62, 16.0%). This is expected for this subset: experimentally validated elements are the classically studied ones, which were characterised and deposited individually, often well before their host strains were sequenced. Computationally predicted entries do much better, since those were found by scanning assembled genomes — of the 72 *Pseudomonas* ICEs, for instance, 41 resolve to a complete genome.

## Appendix: adding NCBI genome assembly accession number

Some users may want to use the entire genome of the strain where a certain ICE is found. To do this, we added a script that takes an ICE/IME scrape table, and queries NCBI to fetch the genome assembly accession number.

```bash
python scripts/add_assembly_accessions.py results/ICE_experimental_all.tsv \
    --cache-dir ncbi_cache -o results/ICE_experimental_all_assemblies.tsv
```

By default only `assembled_replicon` rows are looked up, since the other categories have no host genome to find; pass `--contexts all` to try every row anyway. Use `--cache-dir` to make reruns free, and `--delay` (default 0.4 s) to stay within NCBI's limit of three requests per second.

Added columns: `assembly_gca` and `assembly_gcf` (both are always reported, whichever the input accession belongs to), `assembly_level`, `assembly_length`, `replicon_type` (chromosome or plasmid), `replicon_name`, `record_length`, and `assembly_error` for rows that could not be resolved.

`record_length` is worth checking: comparing it with `coord_end` confirms the element really does sit inside a larger record. Lookups go through the [NCBI Datasets](https://www.ncbi.nlm.nih.gov/datasets/) API, falling back to E-utilities, which links some records that Datasets misses. A handful of entries cannot be resolved at all, usually because the accession ICEberg lists no longer exists at NCBI.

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

Comparator sets are built once per **species**, not per element, since many elements share a
host species. Elements are grouped by the `species_taxid` column, which matters because an
assembly's own taxid is often strain-level: *P. aeruginosa* PAO1 is 208964, which by itself
finds only 6 genomes, while its species taxid 287 finds over 1600.

A candidate genome is admitted if **either** its assembly level is Complete Genome or
Chromosome, **or** its largest contig covers at least `--min-contiguity` (default 70%) of the
total length. The two are deliberately an or, not an and: complete genomes of multi-replicon
species score low on contiguity — *Burkholderia cenocepacia* `GCF_001718895.1` is 39.5%,
spread over two chromosomes — so requiring contiguity would discard genuinely complete
assemblies. Candidates below `--min-completeness` CheckM completeness (default 95) are
dropped, keeping those with no score. The floor is waived for a species only when
*every* qualifying genome falls below it, which happens where CheckM's marker set fits a
lineage poorly: all 113 *Proteus terrae* (syn. *cibarius*) genomes are Complete Genome
assemblies at 96–100% contiguity yet score about 86%. A single genome passing keeps the
floor in force, and waived genomes are marked in the `completeness_waived` column.

From the admitted pool, selection is deterministic — the same inputs always give the same
manifest — and takes the species reference genome first, then one genome per BioProject in
turn. That round-robin is the main safeguard against filling every slot with near-identical
isolates from a single outbreak study.

Where a species has too few genomes, the quota is topped up from the same **genus**, but only
where that is meaningful: for an unassigned `sp.` taxon, whose species rank is a placeholder
for an isolate that was never named, or for a genus tight enough to stay comparable
(`--max-genus-species`, default 10 species with genomes). Broad genera are deliberately left
short — filling *Helicobacter hepaticus* from a genus of 23 species would mostly supply
*H. pylori*, which is too divergent to be informative. Genus-level picks take at most one
genome per species, and are labelled `rank_used=genus` with the genus's species count, so a
cross-species comparator is never mistaken for a conspecific one. Use `--no-genus-fallback`
to disable this.

Bear in mind what the two ranks mean: within a species, an element's absence suggests recent
gain or loss, whereas across species it may reflect nothing more than divergence.

Any remaining shortfall is downloaded as-is and reported per species with its cause, so
"no other genomes exist" is distinguishable from "candidates failed a filter".

The run writes two tables. `results/comparator_manifest.tsv` has one row per genome,
recording its role (focal or comparator), species, assembly level, contiguity, CheckM
completeness, BioProject, `admitted_by` (level or contiguity), `rank_used` (species or
genus) and the shortfall for its species. Alongside it,
`results/comparator_manifest_summary.tsv` collapses that to **one row per focal genome** —
how many comparators it ended up with, how many came from the species and how many from the
genus, how many BioProjects they span, the comparator species and accessions, and a `notes`
column flagging waived floors, genus fallback and broad genera. Read the summary first and
drop into the manifest for detail. The manifest is
committed, while `genomes/` is git-ignored: the sequences are large, hosted by NCBI, and can
be re-fetched from the manifest. Re-running skips genomes already on disk, so an interrupted
download resumes.

## AI usage statement

Scripts in this repository were developed with Claude Opus 5.5 and 5. The scientific ideas and decisions were made by me, and all output was verified by me as well.

## References

> M. Wang, G Liu, M Liu, C Tai, Z. Deng, J Song, H.Y. Ou. ICEberg 3.0: functional categorization and analysis of the integrative and conjugative elements in bacteria. Nucleic Acids Research.2024 Jan 5; 52(D1):D732-D737. doi: 10.1093/nar/gkad935
