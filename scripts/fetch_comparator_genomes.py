#!/usr/bin/env python
"""Download each focal genome plus a few other genomes of the same species.

Reads one or more *_assemblies.tsv tables from add_assembly_accessions.py. For
every species represented there it picks up to N comparator genomes, writes a
manifest saying what was chosen and why, and downloads the FASTA files with the
NCBI `datasets` CLI.

Comparator sets are built once per species, not per element, because many
elements share a host species.

Which genomes are admitted:
  * assembly level Complete Genome or Chromosome, or
  * any level whose largest contig is at least --min-contiguity of the total
    length (the two are an OR: complete genomes of multi-replicon species score
    low on contiguity -- Burkholderia cenocepacia GCF_001718895.1 is 39.5% --
    and must not be filtered out by it)
and CheckM completeness is at or above --min-completeness when it is reported.

Which are chosen, deterministically, so a rerun gives the same manifest:
  1. the species reference genome,
  2. then one genome per BioProject in turn, which keeps a single large study
     from filling every slot,
  3. ranking within a BioProject by assembly level, then contiguity, then
     CheckM, then accession.
"""

import argparse
import collections
import csv
import os
import re
import shutil
import subprocess
import sys
import urllib.parse

from add_assembly_accessions import DATASETS, api_json, species_taxid

MANIFEST_COLUMNS = [
    "role", "accession", "species", "species_taxid", "focal_accession",
    "iceberg_ids", "assembly_level", "contiguity", "checkm_completeness",
    "bioproject", "refseq_category", "admitted_by", "completeness_waived", "rank_used", "genus", "genus_species_count",
    "n_requested", "n_obtained", "shortfall",
]

# API filter value -> the spelling used in the reports
LEVEL_NAMES = {"complete_genome": "Complete Genome", "chromosome": "Chromosome",
               "scaffold": "Scaffold", "contig": "Contig"}
LEVEL_RANK = {"Complete Genome": 0, "Chromosome": 1, "Scaffold": 2, "Contig": 3}


def read_focal_entries(paths):
    """Group the input tables' rows by species, keyed by species taxid.

    Returns {species_taxid: {"species": name, "focal": {accession: [ice ids]}}}
    and a list of rows that could not be used.
    """
    species, skipped = {}, []
    for path in paths:
        delimiter = "," if path.lower().endswith(".csv") else "\t"
        with open(path, newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter=delimiter):
                accession = (row.get("assembly_gca") or row.get("assembly_gcf") or "")
                accession = accession.split(";")[0]
                if not accession:
                    continue
                taxid = row.get("species_taxid") or ""
                if not taxid:
                    skipped.append((row.get("iceberg_id", "?"), accession,
                                    "no species_taxid in input"))
                    continue
                entry = species.setdefault(
                    taxid, {"species": "", "focal": collections.defaultdict(list)})
                # an element can appear in more than one input table (a Pseudomonas
                # ICE is also in the experimental set), so do not list it twice
                ice_id = row.get("iceberg_id", "")
                if ice_id not in entry["focal"][accession]:
                    entry["focal"][accession].append(ice_id)
                if not entry["species"]:
                    entry["species"] = " ".join((row.get("organism") or "").split()[:2])
    return species, skipped


def list_species_genomes(taxid, levels, cache_dir=None, delay=0.4, max_candidates=500):
    """Page through the genomes of one species.

    Assembly levels have to be repeated as separate parameters: a comma-joined
    value is silently read as one unknown level and matches nothing.
    """
    base = ["filters.assembly_source=refseq", "filters.exclude_atypical=true"]
    base += [f"filters.assembly_level={lv}" for lv in levels]
    reports, token = [], None
    while len(reports) < max_candidates:
        query = base + [f"page_size={min(100, max_candidates - len(reports))}"]
        if token:
            query.append("page_token=" + urllib.parse.quote(token))
        page = api_json(f"{DATASETS}genome/taxon/{taxid}/dataset_report?" + "&".join(query),
                        cache_dir, delay)
        batch = page.get("reports") or []
        reports.extend(batch)
        token = page.get("next_page_token")
        if not batch or not token:
            break
    return reports


def describe(report):
    """Pull the fields used for admission and ranking out of one report."""
    info = report.get("assembly_info") or {}
    stats = report.get("assembly_stats") or {}
    total, n50 = stats.get("total_sequence_length"), stats.get("contig_n50")
    # where contig_l50 == 1 the largest contig *is* contig_n50, and a largest
    # contig over half the assembly forces l50 == 1, so this ratio is exactly
    # "largest contig as a share of the genome" for everything we admit by it
    contiguity = int(n50) / int(total) if total and n50 else None
    return {
        "accession": report.get("accession") or "",
        "paired": report.get("paired_accession") or "",
        "species": " ".join((report.get("organism") or {}).get("organism_name", "").split()[:2]),
        "assembly_level": info.get("assembly_level") or "",
        "refseq_category": info.get("refseq_category") or "",
        "bioproject": info.get("bioproject_accession") or "",
        "contiguity": contiguity,
        "checkm_completeness": (report.get("checkm_info") or {}).get("completeness"),
    }


def describe_accession(accession, cache_dir=None, delay=0.4):
    """Describe one assembly by accession, or None if NCBI has no report for it."""
    reports = api_json(f"{DATASETS}genome/accession/{accession}/dataset_report",
                       cache_dir, delay).get("reports") or []
    return describe(reports[0]) if reports else None


def admit_pool(candidates, levels_ok, args, focal):
    """Split candidates into those that qualify, with the completeness floor waived
    only when *every* qualifying genome of the species falls below it.

    A whole species failing the floor says more about CheckM's marker set for that
    lineage than about the assemblies: all 113 Proteus cibarius genomes are
    Complete Genome at 96-100% contiguity yet score about 86%. One genome passing
    is enough to keep the floor in force.

    Returns (pool, waived, number below the floor).
    """
    passing, low_only = [], []
    for cand in candidates:
        why = admitted_by(cand, levels_ok, args.min_contiguity, None)
        if not why:
            continue
        cand = dict(cand, admitted_by=why)
        (low_only if _below_completeness(cand, args.min_completeness) else passing).append(cand)
    if not [c for c in passing if c["accession"] not in focal] and low_only:
        for cand in low_only:
            cand["completeness_waived"] = "yes"
        return low_only, True, len(low_only)
    return passing, False, len(low_only)


def _below_completeness(cand, min_completeness):
    completeness = cand["checkm_completeness"]
    return completeness is not None and float(completeness) < min_completeness


def admitted_by(cand, levels_ok, min_contiguity, min_completeness):
    """Say why a candidate qualifies on level or contiguity, or None if it does not.

    A min_completeness of None skips the completeness check, which admit_pool
    applies itself so it can waive the floor for a whole species.
    """
    if min_completeness is not None and _below_completeness(cand, min_completeness):
        return None
    if cand["assembly_level"] in levels_ok:
        return "level"
    if cand["contiguity"] is not None and cand["contiguity"] >= min_contiguity:
        return "contiguity"
    return None


def _rank(cand):
    return (LEVEL_RANK.get(cand["assembly_level"], 9),
            -(cand["contiguity"] or 0),
            -float(cand["checkm_completeness"] or 0),
            cand["accession"])


def select_comparators(candidates, n, exclude):
    """Pick up to n candidates, spreading them over BioProjects."""
    pool = [c for c in candidates
            if c["accession"] not in exclude and c["paired"] not in exclude]
    chosen, taken = [], set()
    for cand in sorted((c for c in pool if c["refseq_category"] == "reference genome"), key=_rank):
        chosen.append(cand)
        taken.add(cand["accession"])
        break  # one reference genome is enough
    groups = collections.defaultdict(list)
    for cand in pool:
        if cand["accession"] not in taken:
            groups[cand["bioproject"]].append(cand)
    for members in groups.values():
        members.sort(key=_rank)
    # visit BioProjects best-first, then round-robin so no study dominates
    order = sorted(groups, key=lambda b: (_rank(groups[b][0]), b))
    depth = 0
    while len(chosen) < n and any(len(groups[b]) > depth for b in order):
        for bioproject in order:
            if len(chosen) >= n:
                break
            if len(groups[bioproject]) > depth:
                chosen.append(groups[bioproject][depth])
        depth += 1
    return chosen[:n]


def genus_of(taxid, cache_dir=None, delay=0.4):
    """Return (genus taxid, genus name, this taxon's scientific name)."""
    reports = api_json(f"{DATASETS}taxonomy/taxon/{taxid}/dataset_report",
                       cache_dir, delay).get("reports") or []
    if not reports:
        return "", "", ""
    taxonomy = reports[0].get("taxonomy", {})
    genus = (taxonomy.get("classification") or {}).get("genus") or {}
    name = (taxonomy.get("current_scientific_name") or {}).get("name", "")
    return str(genus.get("id") or ""), genus.get("name", ""), name


def is_unassigned_species(name):
    """True for placeholder taxa such as 'Delftia sp.', where the species rank
    carries no information and a genus-level comparison is the only meaningful one."""
    return bool(re.search(r"\bsp\.?$|\bsp\.\s", (name or "").strip()))


def select_by_species(candidates, n, exclude):
    """Pick up to n candidates, at most one per species.

    Used for genus-level comparators: taking the best genome of each species keeps
    one well-sequenced relative (Helicobacter pylori, say) from filling every slot.
    """
    groups = collections.defaultdict(list)
    for cand in candidates:
        if cand["accession"] in exclude or cand["paired"] in exclude:
            continue
        groups[cand["species"]].append(cand)
    best = sorted((sorted(members, key=_rank)[0] for members in groups.values()), key=_rank)
    return best[:n]


def build_manifest(species, args):
    """Choose comparators for every species and return the manifest rows."""
    levels_ok = {LEVEL_NAMES.get(lv, lv) for lv in args.levels}
    rows, shortfalls = [], []
    for i, (taxid, entry) in enumerate(sorted(species.items(), key=lambda kv: int(kv[0])), 1):
        focal = set(entry["focal"])
        print(f"[{i}/{len(species)}] {entry['species']} (taxid {taxid}): "
              f"{len(focal)} focal genome(s)", file=sys.stderr)

        reports = list_species_genomes(taxid, args.levels, args.cache_dir, args.delay,
                                       args.max_candidates)
        candidates = [describe(r) for r in reports]
        admissible, waived, low_completeness = admit_pool(candidates, levels_ok, args, focal)

        # only widen the search when the preferred levels cannot fill the quota
        if len([c for c in admissible if c["accession"] not in focal]) < args.num_comparators:
            print("    too few at the requested levels; looking for contiguous drafts",
                  file=sys.stderr)
            seen = {c["accession"] for c in candidates}
            candidates += [c for c in (describe(r) for r in
                                       list_species_genomes(taxid, [], args.cache_dir,
                                                            args.delay, args.max_candidates))
                           if c["accession"] not in seen]
            admissible, waived, low_completeness = admit_pool(candidates, levels_ok, args, focal)
        seen_total = len(candidates)
        if waived:
            print(f"    every qualifying genome is below --min-completeness "
                  f"{args.min_completeness:g}; using them anyway", file=sys.stderr)

        chosen = select_comparators(admissible, args.num_comparators, focal)
        for cand in chosen:
            cand["rank_used"] = "species"

        # top up from the genus where the species cannot fill the quota, but only
        # where that is meaningful: an unassigned 'sp.' taxon has no usable species
        # rank at all, and a tight genus stays close enough to compare. Broad genera
        # (Helicobacter, 23 species, mostly H. pylori) are left short on purpose.
        genus_note = ""
        if args.genus_fallback and len(chosen) < args.num_comparators:
            genus_taxid, genus_name, sci_name = genus_of(taxid, args.cache_dir, args.delay)
            if genus_taxid:
                genus_reports = list_species_genomes(genus_taxid, args.levels, args.cache_dir,
                                                     args.delay, args.max_candidates)
                genus_cands = [describe(r) for r in genus_reports]
                n_species = len({c["species"] for c in genus_cands if c["species"]})
                unassigned = is_unassigned_species(sci_name or entry["species"])
                if unassigned or n_species <= args.max_genus_species:
                    pool, _, _ = admit_pool(genus_cands, levels_ok, args, focal)
                    already = focal | {c["accession"] for c in chosen} | {
                        c["paired"] for c in chosen if c["paired"]}
                    extra = select_by_species(pool, args.num_comparators - len(chosen), already)
                    for cand in extra:
                        cand["rank_used"] = "genus"
                        cand["genus"] = genus_name
                        # recorded so broad-genus fallbacks stay identifiable: an
                        # unassigned taxon qualifies however wide its genus is
                        cand["genus_species_count"] = n_species
                    chosen += extra
                    genus_note = (f"{genus_name} ({n_species} species"
                                  + (", unassigned species" if unassigned else "")
                                  + f"): +{len(extra)}")
                    print(f"    genus fallback {genus_note}", file=sys.stderr)
                else:
                    genus_note = f"{genus_name} too broad ({n_species} species): no fallback"
                    print(f"    {genus_note}", file=sys.stderr)

        obtained, requested = len(chosen), args.num_comparators
        short = max(0, requested - obtained)
        if short:
            shortfalls.append((entry["species"], taxid, obtained, requested,
                               seen_total, low_completeness, genus_note))
        print(f"    {obtained}/{requested} comparators"
              + (f" (short by {short})" if short else ""), file=sys.stderr)

        for accession, ice_ids in sorted(entry["focal"].items()):
            # look the focal genome up directly: it is often absent from the
            # candidate list, either filtered out as a GenBank-only record or
            # simply beyond --max-candidates for a well-sequenced species
            match = describe_accession(accession, args.cache_dir, args.delay)
            rows.append({
                "role": "focal", "accession": accession, "species": entry["species"],
                "species_taxid": taxid, "focal_accession": accession,
                "iceberg_ids": ";".join(sorted(i for i in ice_ids if i)),
                "assembly_level": (match or {}).get("assembly_level", ""),
                "contiguity": _fmt(match and match["contiguity"]),
                "checkm_completeness": (match or {}).get("checkm_completeness", "") or "",
                "bioproject": (match or {}).get("bioproject", ""),
                "refseq_category": (match or {}).get("refseq_category", ""),
                "admitted_by": "", "rank_used": "", "genus": "",
                "genus_species_count": "", "n_requested": requested,
                "n_obtained": obtained,
                "shortfall": short,
            })
        for cand in chosen:
            rows.append({
                "role": "comparator", "accession": cand["accession"],
                "species": cand["species"] or entry["species"], "species_taxid": taxid,
                "focal_accession": ";".join(sorted(focal)),
                "iceberg_ids": "", "assembly_level": cand["assembly_level"],
                "contiguity": _fmt(cand["contiguity"]),
                "checkm_completeness": cand["checkm_completeness"] or "",
                "bioproject": cand["bioproject"],
                "refseq_category": cand["refseq_category"],
                "admitted_by": cand["admitted_by"],
                "completeness_waived": cand.get("completeness_waived", ""),
                "rank_used": cand.get("rank_used", "species"),
                "genus": cand.get("genus", ""),
                "genus_species_count": cand.get("genus_species_count", ""),
                "n_requested": requested,
                "n_obtained": obtained, "shortfall": short,
            })
    return rows, shortfalls


def summarise(rows, args):
    """Collapse the manifest to one row per focal genome.

    The manifest has a row per genome, which makes a single focal genome's set of
    comparators hard to see at a glance. Comparators are chosen per species, so
    focal genomes sharing a species share their comparator set.
    """
    groups = collections.defaultdict(lambda: {"focal": [], "comparators": []})
    for row in rows:
        key = "focal" if row["role"] == "focal" else "comparators"
        groups[row["species_taxid"]][key].append(row)

    summary = []
    for taxid, group in groups.items():
        comparators = group["comparators"]
        by_rank = collections.Counter(c["rank_used"] for c in comparators)
        genus_rows = [c for c in comparators if c["rank_used"] == "genus"]
        notes = []
        if any(c["completeness_waived"] for c in comparators):
            notes.append("CheckM floor waived (whole species below it)")
        if genus_rows:
            count = genus_rows[0]["genus_species_count"]
            notes.append(f"genus fallback: {genus_rows[0]['genus']} ({count} species)")
            if count and int(count) > args.max_genus_species:
                notes.append("BROAD genus: comparators may be distant")
        for focal in group["focal"]:
            if not comparators:
                notes_row = notes + ["no comparators found"]
            else:
                notes_row = notes
            summary.append({
                "focal_accession": focal["accession"],
                "species": focal["species"],
                "species_taxid": taxid,
                "n_elements": len(focal["iceberg_ids"].split(";")) if focal["iceberg_ids"] else 0,
                "iceberg_ids": focal["iceberg_ids"],
                "focal_assembly_level": focal["assembly_level"],
                "focal_contiguity": focal["contiguity"],
                "n_comparators": len(comparators),
                "n_requested": focal["n_requested"],
                "shortfall": focal["shortfall"],
                "n_species_rank": by_rank.get("species", 0),
                "n_genus_rank": by_rank.get("genus", 0),
                "n_bioprojects": len({c["bioproject"] for c in comparators if c["bioproject"]}),
                "comparator_species": ";".join(sorted({c["species"] for c in comparators})),
                "comparator_accessions": ";".join(c["accession"] for c in comparators),
                "notes": "; ".join(notes_row),
            })
    return sorted(summary, key=lambda r: (r["species"], r["focal_accession"]))


SUMMARY_COLUMNS = [
    "focal_accession", "species", "species_taxid", "n_elements", "iceberg_ids",
    "focal_assembly_level", "focal_contiguity", "n_comparators", "n_requested",
    "shortfall", "n_species_rank", "n_genus_rank", "n_bioprojects",
    "comparator_species", "comparator_accessions", "notes",
]


def _fmt(value):
    return f"{value:.4f}" if isinstance(value, float) else ""


def download(accessions, outdir, dehydrated=True):
    """Fetch genome FASTA files with the NCBI datasets CLI."""
    os.makedirs(outdir, exist_ok=True)
    data_dir = os.path.join(outdir, "ncbi_dataset", "data")
    pending = [a for a in accessions if not os.path.isdir(os.path.join(data_dir, a))]
    if not pending:
        print(f"All {len(accessions)} genomes are already in {outdir}", file=sys.stderr)
        return
    print(f"Downloading {len(pending)} of {len(accessions)} genomes into {outdir}",
          file=sys.stderr)
    listing = os.path.join(outdir, "accessions.txt")
    with open(listing, "w", encoding="utf-8") as fh:
        fh.write("\n".join(pending) + "\n")
    archive = os.path.join(outdir, "dataset.zip")
    cli = datasets_cli()
    cmd = [cli, "download", "genome", "accession", "--inputfile", listing,
           "--include", "genome", "--filename", archive]
    if dehydrated:
        cmd.append("--dehydrated")
    _run(cmd)
    _run(["unzip", "-q", "-o", archive, "-d", outdir])
    os.remove(archive)
    if dehydrated:
        _run([cli, "rehydrate", "--directory", outdir])


def datasets_cli():
    """Path to the NCBI datasets binary, preferring the one in this interpreter's
    environment so the script works whether or not the env is activated."""
    local = os.path.join(os.path.dirname(sys.executable), "datasets")
    if os.path.exists(local):
        return local
    found = shutil.which("datasets")
    if not found:
        sys.exit("the NCBI 'datasets' CLI was not found. Install it with:\n"
                 "    conda install -c conda-forge ncbi-datasets-cli")
    return found


def _run(cmd):
    print("    $ " + " ".join(cmd), file=sys.stderr)
    result = subprocess.run(cmd)
    if result.returncode != 0:
        sys.exit(f"command failed with exit code {result.returncode}: {' '.join(cmd)}")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("inputs", nargs="+", help="*_assemblies.tsv from add_assembly_accessions.py")
    p.add_argument("-n", "--num-comparators", type=int, default=5,
                   help="comparator genomes per species (default: 5)")
    p.add_argument("--min-completeness", type=float, default=95.0,
                   help="reject candidates below this CheckM completeness; genomes with "
                        "no score are kept (default: 95)")
    p.add_argument("--min-contiguity", type=float, default=0.70,
                   help="admit any assembly whose largest contig is at least this share "
                        "of its total length (default: 0.70)")
    p.add_argument("--levels", default="complete_genome,chromosome",
                   help="preferred assembly levels, comma-separated "
                        "(default: complete_genome,chromosome)")
    p.add_argument("--no-genus-fallback", dest="genus_fallback", action="store_false",
                   help="do not top up short species with genomes of other species in "
                        "the same genus")
    p.add_argument("--max-genus-species", type=int, default=10,
                   help="treat a genus as tight enough for fallback when it has at most "
                        "this many species with genomes (default: 10). Unassigned 'sp.' "
                        "taxa always qualify, having no usable species rank.")
    p.add_argument("--no-focal", action="store_true",
                   help="do not download the focal genomes themselves")
    p.add_argument("--outdir", default="genomes", help="download folder (default: genomes)")
    p.add_argument("--manifest", default="results/comparator_manifest.tsv",
                   help="where to write the manifest (default: results/comparator_manifest.tsv)")
    p.add_argument("--summary", default=None,
                   help="where to write the per-focal-genome summary "
                        "(default: alongside the manifest as *_summary.tsv)")
    p.add_argument("--manifest-only", action="store_true",
                   help="choose genomes and write the manifest, but download nothing")
    p.add_argument("--max-candidates", type=int, default=500,
                   help="most candidates to page through per species (default: 500)")
    p.add_argument("--cache-dir", default=None, help="folder for cached NCBI responses")
    p.add_argument("--delay", type=float, default=0.4,
                   help="seconds between NCBI requests (default: 0.4)")
    args = p.parse_args(argv)
    args.levels = [lv.strip() for lv in args.levels.split(",") if lv.strip()]

    species, skipped = read_focal_entries(args.inputs)
    if not species:
        sys.exit("no rows with a species_taxid and an assembly accession in the input")
    print(f"{len(species)} species across {sum(len(e['focal']) for e in species.values())} "
          f"focal genomes", file=sys.stderr)
    for ice_id, accession, why in skipped:
        print(f"  skipped {ice_id} ({accession}): {why}", file=sys.stderr)

    rows, shortfalls = build_manifest(species, args)

    os.makedirs(os.path.dirname(args.manifest) or ".", exist_ok=True)
    with open(args.manifest, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=MANIFEST_COLUMNS, delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    summary_path = args.summary or (
        args.manifest.rsplit(".", 1)[0] + "_summary." + args.manifest.rsplit(".", 1)[-1])
    with open(summary_path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=SUMMARY_COLUMNS, delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(summarise(rows, args))

    counts = collections.Counter(r["role"] for r in rows)
    print(f"\nManifest: {args.manifest} "
          f"({counts['focal']} focal, {counts['comparator']} comparators)", file=sys.stderr)
    print(f"Summary:  {summary_path} (one row per focal genome)", file=sys.stderr)
    if shortfalls:
        print(f"{len(shortfalls)} species returned fewer than {args.num_comparators} "
              "comparators:", file=sys.stderr)
        for name, taxid, got, want, seen, low, genus_note in shortfalls:
            reason = f"{seen} candidate(s) found"
            if low:
                reason += (f", {low} below --min-completeness "
                           f"{args.min_completeness:g}")
            if genus_note:
                reason += f"; genus {genus_note}"
            print(f"    {name} (taxid {taxid}): {got}/{want} -- {reason}", file=sys.stderr)

    if args.manifest_only:
        print("--manifest-only: nothing downloaded", file=sys.stderr)
        return
    wanted = [r["accession"] for r in rows
              if not (args.no_focal and r["role"] == "focal")]
    download(sorted(dict.fromkeys(wanted)), args.outdir)
    print("Done.", file=sys.stderr)


if __name__ == "__main__":
    main()
