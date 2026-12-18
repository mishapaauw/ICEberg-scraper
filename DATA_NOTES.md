# Notes on this dataset (for benchmarking an ICE/IME detector)

Scraped from [ICEberg 3.0](https://tool2-mml.sjtu.edu.cn/ICEberg3/Browse.html) plus NCBI
lookups. See `README.md` for how it was produced and how to regenerate it.

## What is here

| File | Contents |
| --- | --- |
| `results/ICE_experimental_all_assemblies.tsv` | 388 experimentally validated ICEs |
| `results/IME_experimental_all_assemblies.tsv` | 37 experimentally validated IMEs |
| `results/comparator_manifest.tsv` | 264 genomes: 60 focal + 204 comparators |
| `results/comparator_manifest_summary.tsv` | One row per focal genome |
| `genomes/ncbi_dataset/data/<accession>/*.fna` | 262 genome FASTAs (not in git; see README to re-fetch) |

One row per element, with the ICEberg table fields and its detail page merged together.
The element's position is `genome_accession` + `coord_start`..`coord_end`.

`results/ICE_Pseudomonas*.tsv` is also in the repo but is **deliberately excluded** from the
manifest and the genome collection: it was a test of the `--host` filter and is mostly
computational predictions. Do not add it to the ground truth.

## Usable ground truth

**74 element–genome pairs on 60 focal genomes** — 71 ICEs and 3 IMEs whose coordinates fall
inside a real assembly. All are experimentally validated (`status == "experimental"`); the
manifest is built only from the two experimental tables, so nothing here is a computational
prediction.

Most ICEberg entries are *not* usable for coordinate-level benchmarking, which is why 388
ICEs yield only 71 pairs. Filter on `genome_context == "assembled_replicon"`; the other
values mean the coordinates do not point into a genome. Of the 388 experimental ICEs the rest are
`standalone_record` (157, the GenBank record *is* the element), `no_sequence` (93),
`small_record` (62, a cloned region barely larger than the element) or `wgs_contig` (3).
Of those 73, one more drops out for a missing taxid and one for an unresolvable accession.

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

**66 of 74 pairs match directly; 8 do not.** Seven of those are a namespace mismatch:
ICEberg gives a RefSeq accession while the GCA FASTA uses the GenBank one for the same
sequence — `NC_004368.1` vs `AL732656.1`, `NC_014923.1` vs `CP002447.1`. Either download
the paired GCF assembly (`assembly_gcf`) or map the accessions with
`/genome/accession/<asm>/sequence_reports`, which lists `genbank_accession` and
`refseq_accession` side by side. Do not assume the first sequence in the file is the right
one: several of these genomes have 2–3 replicons.

The eighth, **ICE 1088 (`PbN1_GI15`), should be excluded** from coordinate-level scoring.
Its accession
`ALIU00000000` is a WGS project placeholder, not a sequence, so its coordinates cannot be
located in the 159-contig assembly.

Note that coordinates are `genome_accession`'s, which is not always
`nucleotide_accession` — for PAPI-1 the element was submitted as `AY273869` but its
coordinates are in genome `CP000438`.

## The comparator genomes are not negatives

The 204 comparators are other genomes of the same species (or genus) as a focal genome,
selected for diversity across BioProjects. **Nobody has verified that they lack ICEs**, so a
detection there is not automatically a false positive — many will genuinely carry
uncharacterised elements. They are useful as an unlabelled set: for measuring detection
rates across a species, comparing calls between related genomes, or as realistic input, but
not for computing precision.

Check `rank_used` before treating a comparator as conspecific: **28 of 204 are from a
different species in the same genus**, used where the species had too few genomes. Column
`genus_species_count` flags how broad that genus is; 10 of those 28 come from *Shewanella*
(53 species) and *Chryseobacterium* (43), so they may be distant relatives.

## Other things worth knowing

- **Several elements share one genome.** *Bordetella petrii* `GCA_000067205.1` carries four
  (ICEberg 219–222). Group by genome before scoring, or a detector finding all four looks
  like three false positives.
- **ICEberg's taxonomy lags NCBI's.** Organism names are stale in places (*Pseudomonas
  bharatica*, *Proteus cibarius* → *terrae*, one strain NCBI calls *Shewanella* sp.
  W3-18-1). Join on `species_taxid`, not names.
- **Two entries in the ICE table are not in the manifest**, and should stay out: ICE 1452
  (`GCA_014394985.1`, suppressed at NCBI, empty `assembly_level`) and ICE 1741
  (`AMWJ02000001.1`, an accession NCBI does not have; see `assembly_error`).
- `contiguity`, `checkm_completeness` and `assembly_level` in the manifest describe assembly
  quality, if you want to test whether detection degrades on fragmented genomes.
