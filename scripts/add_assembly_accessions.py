#!/usr/bin/env python
"""Add NCBI genome-assembly accessions (GCA/GCF) to iceberg_scraper.py output.

Reads a TSV/CSV written by iceberg_scraper.py and, for every element that sits
in a real assembly, looks up the assembly its host sequence belongs to.

Only rows whose genome_context is in --contexts are looked up (by default just
assembled_replicon): a standalone element submission such as AY055428 belongs to
no assembly at all, so asking about it is pointless.

Lookups go to NCBI in three steps:
  1. unversioned accession -> current version, via E-utilities esearch+esummary
     (the Datasets API returns nothing for an accession with no .version)
  2. sequence accession -> assembly accession, via Datasets sequence_assemblies
     (a GenBank accession gives GCA_..., a RefSeq one gives GCF_...)
  3. assembly -> its paired accession, level and size, via Datasets
     dataset_report, plus the host record's role via sequence_reports
     (which says chromosome or plasmid)
"""

import argparse
import csv
import json
import os
import re
import sys
import time
import urllib.parse

from iceberg_scraper import http_get  # same retry/User-Agent behaviour

DATASETS = "https://api.ncbi.nlm.nih.gov/datasets/v2alpha/"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

ASSEMBLY_COLUMNS = [
    "host_accession", "assembly_gca", "assembly_gcf", "assembly_level",
    "assembly_length", "replicon_type", "replicon_name", "record_length",
    "tax_id", "species_taxid", "assembly_error",
]


def api_json(url, cache_dir=None, delay=0.4):
    """Fetch JSON, reusing a cached copy when there is one."""
    cache_path = None
    if cache_dir:
        name = re.sub(r"[^\w.-]", "_", url.split("/v2alpha/")[-1].split("/eutils/")[-1])
        cache_path = os.path.join(cache_dir, name[:150] + ".json")
        if os.path.exists(cache_path):
            with open(cache_path, encoding="utf-8") as fh:
                return json.load(fh)
    body = http_get(url)
    if cache_path:
        os.makedirs(cache_dir, exist_ok=True)
        with open(cache_path, "w", encoding="utf-8") as fh:
            fh.write(body)
    if delay:
        time.sleep(delay)  # NCBI allows 3 requests/second without an API key
    return json.loads(body)


def resolve_version(accession, cache_dir=None, delay=0.4):
    """Return the accession with its current .version suffix (AL009126 -> AL009126.3)."""
    if "." in accession:
        return accession
    search = api_json(
        EUTILS + "esearch.fcgi?db=nuccore&retmode=json&term="
        + urllib.parse.quote(accession), cache_dir, delay)
    ids = search.get("esearchresult", {}).get("idlist") or []
    if not ids:
        raise LookupError(f"no nuccore record for {accession}")
    summary = api_json(
        f"{EUTILS}esummary.fcgi?db=nuccore&retmode=json&id={ids[0]}", cache_dir, delay)
    result = summary.get("result", {})
    versioned = result.get(ids[0], {}).get("accessionversion")
    if not versioned:
        raise LookupError(f"no accessionversion for {accession}")
    return versioned


def assembly_via_elink(accession, cache_dir=None, delay=0.4):
    """Find a sequence's assembly through E-utilities instead of Datasets.

    Datasets' sequence_assemblies misses some records that elink does link, e.g.
    BFBQ01000004.1 -> GCF_003112715.1, so this runs as a fallback.
    """
    search = api_json(
        EUTILS + "esearch.fcgi?db=nuccore&retmode=json&term="
        + urllib.parse.quote(accession), cache_dir, delay)
    ids = search.get("esearchresult", {}).get("idlist") or []
    if not ids:
        return []
    link = api_json(
        f"{EUTILS}elink.fcgi?dbfrom=nuccore&db=assembly&retmode=json&id={ids[0]}",
        cache_dir, delay)
    linksets = link.get("linksets") or [{}]
    uids = []
    for db in linksets[0].get("linksetdbs") or []:
        uids.extend(db.get("links") or [])
    if not uids:
        return []
    summary = api_json(
        f"{EUTILS}esummary.fcgi?db=assembly&retmode=json&id={uids[0]}", cache_dir, delay)
    result = summary.get("result", {})
    record = result.get(result.get("uids", [""])[0], {})
    synonym = record.get("synonym", {})
    return [a for a in (synonym.get("genbank"), synonym.get("refseq"),
                        record.get("assemblyaccession")) if a]


def species_taxid(tax_id, cache_dir=None, delay=0.4):
    """Resolve a taxid to the species it belongs to.

    An assembly's own tax_id is often strain-level: PAO1 is 208964, whose species
    is 287. Listing genomes by the strain taxid finds only that strain, so the
    species taxid is what a comparator search needs.
    """
    report = api_json(f"{DATASETS}taxonomy/taxon/{tax_id}/dataset_report", cache_dir, delay)
    reports = report.get("reports") or []
    if not reports:
        return ""
    taxonomy = reports[0].get("taxonomy", {})
    if (taxonomy.get("rank") or "").upper() == "SPECIES":
        return taxonomy.get("tax_id", "")
    return taxonomy.get("classification", {}).get("species", {}).get("id", "")


def lookup_assembly(accession, cache_dir=None, delay=0.4):
    """Return the assembly columns for one host sequence accession."""
    out = dict.fromkeys(ASSEMBLY_COLUMNS, "")
    # a WGS master record (ALIU00000000) is a project placeholder, not a sequence;
    # Datasets cannot map it, but E-utilities links it to the assembly
    is_master = bool(re.search(r"0{6,}(\.\d+)?$", accession))
    versioned = accession if is_master else resolve_version(accession, cache_dir, delay)
    out["host_accession"] = versioned

    found = []
    if not is_master:
        found = api_json(
            f"{DATASETS}genome/sequence_accession/{urllib.parse.quote(versioned)}"
            "/sequence_assemblies", cache_dir, delay).get("accessions") or []
    if not found:
        found = assembly_via_elink(versioned, cache_dir, delay)
    if not found:
        raise LookupError("sequence belongs to no assembly")

    # usually one; keep them all but describe the first
    gca = [a for a in found if a.startswith("GCA_")]
    gcf = [a for a in found if a.startswith("GCF_")]

    report = api_json(
        f"{DATASETS}genome/accession/{found[0]}/dataset_report", cache_dir, delay)
    reports = report.get("reports") or []
    if reports:
        r = reports[0]
        paired = r.get("paired_accession", "")
        if paired.startswith("GCA_"):
            gca.append(paired)
        elif paired.startswith("GCF_"):
            gcf.append(paired)
        out["assembly_level"] = r.get("assembly_info", {}).get("assembly_level", "")
        out["assembly_length"] = r.get("assembly_stats", {}).get("total_sequence_length", "")
        out["tax_id"] = r.get("organism", {}).get("tax_id", "")
        if out["tax_id"]:
            out["species_taxid"] = species_taxid(out["tax_id"], cache_dir, delay)

    out["assembly_gca"] = ";".join(dict.fromkeys(gca))
    out["assembly_gcf"] = ";".join(dict.fromkeys(gcf))

    # the host record's own role in that assembly: chromosome or plasmid
    seqs = api_json(
        f"{DATASETS}genome/accession/{found[0]}/sequence_reports?accessions="
        + urllib.parse.quote(versioned), cache_dir, delay).get("reports") or []
    if seqs:
        s = seqs[0]
        role = s.get("role", "")
        out["replicon_type"] = (s.get("assigned_molecule_location_type", "").lower()
                                if role == "assembled-molecule" else role)
        out["replicon_name"] = s.get("chr_name", "")
        out["record_length"] = s.get("length", "")
    return out


def read_rows(path):
    with open(path, newline="", encoding="utf-8") as fh:
        delimiter = "," if path.lower().endswith(".csv") else "\t"
        reader = csv.DictReader(fh, delimiter=delimiter)
        return list(reader), list(reader.fieldnames or [])


def add_assemblies(rows, contexts, cache_dir=None, delay=0.4):
    """Yield rows with the assembly columns filled in, one accession looked up once."""
    seen = {}
    n = len(rows)
    for i, row in enumerate(rows, 1):
        merged = dict(row)
        merged.update(dict.fromkeys(ASSEMBLY_COLUMNS, ""))
        context = row.get("genome_context", "")
        accession = row.get("genome_accession") or row.get("nucleotide_accession") or ""
        if contexts and context not in contexts:
            print(f"  [{i}/{n}] {row.get('iceberg_id')} -- skipped ({context})", file=sys.stderr)
            yield merged
            continue
        if not accession:
            merged["assembly_error"] = "no host accession in input"
            yield merged
            continue
        if accession not in seen:
            try:
                seen[accession] = lookup_assembly(accession, cache_dir, delay)
            except Exception as exc:
                seen[accession] = {"assembly_error": f"{type(exc).__name__}: {exc}"}
        merged.update(seen[accession])
        label = merged.get("assembly_gca") or merged.get("assembly_gcf") or "-"
        note = merged["assembly_error"] or f"{label} ({merged['replicon_type']})"
        print(f"  [{i}/{n}] {row.get('iceberg_id')} {accession} -> {note}", file=sys.stderr)
        yield merged


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("input", help="TSV/CSV written by iceberg_scraper.py")
    p.add_argument("-o", "--output", default=None,
                   help="output file (.tsv or .csv); default: TSV to stdout")
    p.add_argument("--contexts", default="assembled_replicon",
                   help="comma-separated genome_context values to look up, or 'all' "
                        "(default: assembled_replicon)")
    p.add_argument("--delay", type=float, default=0.4,
                   help="seconds between NCBI requests (default: 0.4, i.e. under the "
                        "3 requests/second allowed without an API key)")
    p.add_argument("--cache-dir", default=None,
                   help="folder to store NCBI responses; reruns reuse them")
    args = p.parse_args(argv)

    contexts = None if args.contexts == "all" else [
        c.strip() for c in args.contexts.split(",") if c.strip()]

    rows, columns = read_rows(args.input)
    if "genome_context" not in columns:
        sys.exit("input has no genome_context column -- run iceberg_scraper.py without "
                 "--table-only first")
    print(f"Read {len(rows)} rows from {args.input}", file=sys.stderr)

    out_columns = columns + [c for c in ASSEMBLY_COLUMNS if c not in columns]
    delimiter = "," if args.output and args.output.lower().endswith(".csv") else "\t"
    out = open(args.output, "w", newline="", encoding="utf-8") if args.output else sys.stdout
    try:
        writer = csv.DictWriter(out, fieldnames=out_columns, delimiter=delimiter,
                                extrasaction="ignore")
        writer.writeheader()
        for row in add_assemblies(rows, contexts, args.cache_dir, args.delay):
            writer.writerow(row)
            out.flush()
    finally:
        if args.output:
            out.close()
    print("Done.", file=sys.stderr)


if __name__ == "__main__":
    main()
