# Notes on this dataset (for benchmarking an ICE/IME detector)

Scraped from [ICEberg 3.0](https://tool2-mml.sjtu.edu.cn/ICEberg3/Browse.html) plus NCBI
lookups. See `README.md` for how it was produced and how to regenerate it.

## What is here

| File | Contents |
| --- | --- |
| `results/ICE_experimental_all_assemblies.tsv` | 388 experimentally validated ICEs |
| `results/IME_experimental_all_assemblies.tsv` | 37 experimentally validated IMEs |
| `results/ICE_Pseudomonas_assemblies.tsv` | 72 ICEs with a *Pseudomonas* host (mostly predicted) |
| `results/comparator_manifest.tsv` | 305 genomes: 81 focal + 224 comparators |
| `results/comparator_manifest_summary.tsv` | One row per focal genome |
| `genomes/ncbi_dataset/data/<accession>/*.fna` | 303 genome FASTAs (not in git; see README to re-fetch) |

One row per element, with the ICEberg table fields and its detail page merged together.
The element's position is `genome_accession` + `coord_start`..`coord_end`.

## Usable ground truth

**113 element–genome pairs on 81 focal genomes** — elements whose coordinates fall inside a
real assembly. Of these **74 are experimentally validated and 39 are computational
predictions** (`status` column). Only the experimental ones are a gold standard; the
predicted ones came from tools like the detector being benchmarked, so scoring against them
measures agreement, not accuracy.

Most entries are *not* usable for coordinate-level benchmarking. Filter on
`genome_context == "assembled_replicon"`; the other values mean the coordinates do not point
into a genome at all:

- `standalone_record` (157 ICEs) — the GenBank record *is* the element
- `no_sequence` (93) — no accession or coordinates
- `small_record` (62) — a cloned region barely larger than the element
- `wgs_contig` (3) — a short contig

Also check `sequence_note`: some elements are flagged "partial" or "without defined
boundaries" and should not be scored on exact boundaries.

## Locating an element in its FASTA

Focal genomes were downloaded as **GenBank (GCA)** assemblies, so FASTA headers carry
GenBank accessions. Match the element's `host_accession` against the header, then apply
`coord_start`..`coord_end` (1-based, inclusive):

```
GCA_000009045.1/..._genomic.fna  ->  >AL009126.3 Bacillus subtilis ...
ICEBs1 host_accession = AL009126.3, coords 529423..549932
```

**104 of 113 pairs match directly; 9 do not.** Eight of those are a namespace mismatch:
ICEberg gives a RefSeq accession while the GCA FASTA uses the GenBank one for the same
sequence — `NC_004368.1` vs `AL732656.1`, `NC_014923.1` vs `CP002447.1`. Either download the paired GCF
assembly (`assembly_gcf`) or map the accessions with
`/genome/accession/<asm>/sequence_reports`, which lists `genbank_accession` and
`refseq_accession` side by side. Do not assume the first sequence in the file is the right
one: several of these genomes have 2–3 replicons.

The ninth, **ICE 1088 (`PbN1_GI15`), should be excluded** from coordinate-level scoring. Its accession
`ALIU00000000` is a WGS project placeholder, not a sequence, so its coordinates cannot be
located in the 159-contig assembly.

Note that coordinates are `genome_accession`'s, which is not always
`nucleotide_accession` — for PAPI-1 the element was submitted as `AY273869` but its
coordinates are in genome `CP000438`.

## The comparator genomes are not negatives

The 224 comparators are other genomes of the same species (or genus) as a focal genome,
selected for diversity across BioProjects. **Nobody has verified that they lack ICEs**, so a
detection there is not automatically a false positive — many will genuinely carry
uncharacterised elements. They are useful as an unlabelled set: for measuring detection
rates across a species, comparing calls between related genomes, or as realistic input, but
not for computing precision.

Check `rank_used` before treating a comparator as conspecific: **28 of 224 are from a
different species in the same genus**, used where the species had too few genomes. Column
`genus_species_count` flags how broad that genus is; two focal genomes (*Shewanella*,
*Chryseobacterium*) drew comparators from genera of 53 and 43 species, which may be distant.

## Other things worth knowing

- **Several elements share one genome.** *Bordetella petrii* `GCA_000067205.1` carries four
  (ICEberg 219–222). Group by genome before scoring, or a detector finding all four looks
  like three false positives.
- **ICEberg's taxonomy lags NCBI's.** Organism names are stale in places (*Pseudomonas
  bharatica*, *Proteus cibarius* → *terrae*, one strain NCBI calls *Shewanella* sp.
  W3-18-1). Join on `species_taxid`, not names.
- **One suppressed assembly:** ICE 1452 `GCA_014394985.1` has no current NCBI record and an
  empty `assembly_level`.
- **One unresolvable accession:** ICE 1741 `AMWJ02000001.1` does not exist at NCBI
  (`assembly_error` is set).
- `contiguity`, `checkm_completeness` and `assembly_level` in the manifest describe assembly
  quality, if you want to test whether detection degrades on fragmented genomes.
