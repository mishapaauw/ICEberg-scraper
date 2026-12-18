#!/usr/bin/env python
"""Scrape the ICEberg 3.0 browse table (and, later, each entry's detail page).

Milestone 1: download and clean the main browse table.
Milestone 2: parse the "Basic information" table of a detail page.
Milestone 3: fetch every detail page and join it onto the table row.
Milestone 3b: classify where the element sits (full assembly vs small contig/record).
"""

import argparse
import csv
import html
import json
import os
import re
import sys
import time
import urllib.request

from bs4 import BeautifulSoup

BASE_URL = "https://tool2-mml.sjtu.edu.cn/ICEberg3/"
TABLE_URL = BASE_URL + "getdata1.php?key={type}"
DETAIL_URL = BASE_URL + "Browse_detail.php?iceid={id}"
USER_AGENT = "ICEberg-scraper/0.1 (research use)"

TABLE_COLUMNS = [
    "iceberg_id", "type", "name", "family", "status", "n_refs",
    "known_interaction", "sequence", "size_kb", "host", "cargo_function",
    "backname", "detail_url",
]


def http_get(url, retries=3, timeout=60):
    """GET a URL and return the body as text, retrying with backoff."""
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    for attempt in range(1, retries + 1):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read().decode("utf-8", errors="replace")
        except Exception as exc:  # network errors, timeouts, HTTP errors
            if attempt == retries:
                raise
            wait = 2 ** attempt
            print(f"  retry {attempt}/{retries} for {url} in {wait}s ({exc})", file=sys.stderr)
            time.sleep(wait)


def strip_html(text):
    """Remove tags, unescape entities and collapse whitespace."""
    text = re.sub(r"<br\s*/?>", "; ", text or "", flags=re.I)
    text = re.sub(r"<[^>]+>", "", text)
    text = html.unescape(text)
    text = re.sub(r"\s+", " ", text).strip()
    return text.strip("; ").strip()


def parse_status(stat_html):
    """Split the ICEstat HTML (a row of icons + [n]) into separate fields."""
    titles = re.findall(r"title='([^']*)'", stat_html or "")
    status = next((t for t in titles if t in ("experimental", "in_silico", "search genbank")), "")
    refs = re.search(r"\[(\d+)\]", stat_html or "")
    seq_map = {"Complete Sequence": "complete", "Partial Sequence": "partial", "No Sequence": "none"}
    sequence = next((seq_map[t] for t in titles if t in seq_map), "")
    return {
        "status": status.replace(" ", "_"),  # experimental / in_silico / search_genbank
        "n_refs": int(refs.group(1)) if refs else "",
        "known_interaction": "known interation" in titles,  # sic, typo on the site
        "sequence": sequence,
    }


def clean_row(raw, element_type):
    row = {
        "iceberg_id": raw.get("ICEid", ""),
        "type": element_type,
        "name": strip_html(raw.get("ICEname")),
        "family": strip_html(raw.get("ICEfamily")),
        "size_kb": raw.get("ICEsize", ""),
        "host": strip_html(raw.get("ICEhost")),
        # badges like <span>R</span> become "; R: ..." so each function is "; "-separated
        "cargo_function": re.sub(r"(\s*;\s*)+", "; ", strip_html(
            re.sub(r'<span class="badge[^"]*">(\w)</span>\s*', r"; \1: ", raw.get("ICEfunc") or "")
        )).strip("; "),
        "backname": strip_html(raw.get("ICEbn")),
        "detail_url": DETAIL_URL.format(id=raw.get("ICEid", "")),
    }
    row.update(parse_status(raw.get("ICEstat")))
    return row


DETAIL_COLUMNS = [
    "iceo_id", "organism", "size_bp", "gc_ice", "gc_genome", "insertion_site",
    "transfer_species", "nucleotide_accession", "sequence_note", "coordinates",
    "genome_accession", "coord_start", "coord_end", "oriT_coords", "oriTDB_id",
    "relaxase_coords", "relaxase_family", "flank_before", "genome_context",
]

# How the host record's accession looks. WGS contig/scaffold accessions are
# 4-6 letters + >=8 digits (APGM01000001); complete replicons submitted as part
# of a genome project use these prefixes, or a plain RefSeq number (NC_004668).
WGS_RE = re.compile(r"(?:N[CZ]_)?[A-Z]{4,6}\d{8,}(?:\.\d+)?$")
REPLICON_RE = re.compile(
    r"(?:(?:NC|NZ)_)?(?:\d+|(?:CP|AE|AL|AM|AP|BA|BX|CR|CT|CU|FM|FN|FO|FP|FQ|FR|HE"
    r"|LN|LR|LT|OU|OV|OW|OX|OY|OZ|U00)\d{5,})(?:\.\d+)?$"
)

# A record with this much sequence before the element is an assembly whatever its
# accession looks like (some chromosome-scale scaffolds carry a WGS accession).
LARGE_FLANK = 100_000
# Cloned-region submissions put the element within ~1.4 kb of the record start;
# genuine replicons in the sample had >=17 kb of flanking sequence.
MIN_FLANK = 2_000
# Above this share of the visible record, the record is a submission of the
# element itself rather than a genome it happens to sit in.
MAX_ELEMENT_FRACTION = 0.3

GENOME_CONTEXTS = ["assembled_replicon", "wgs_contig", "standalone_record",
                   "small_record", "no_sequence"]


def classify_genome_context(detail):
    """Say what kind of sequence record the element's coordinates refer to.

    assembled_replicon -- embedded in a chromosome/plasmid-scale assembly
    wgs_contig         -- on a WGS contig/scaffold with little flanking sequence
    standalone_record  -- the record *is* the element (a direct submission)
    small_record       -- a cloned region barely larger than the element
    no_sequence        -- no accession or no coordinates given
    """
    # judge the record the coordinates actually refer to: for e.g. PAPI-1 the
    # element was submitted as AY273869 but the coordinates are in genome CP000438
    acc = detail["genome_accession"] or detail["nucleotide_accession"]
    start, end = detail["coord_start"], detail["coord_end"]
    if not acc or not start:
        return "no_sequence", ""
    flank = int(start) - 1
    if end and detail["size_bp"] and end == detail["size_bp"]:
        return "standalone_record", flank
    if flank >= LARGE_FLANK:
        return "assembled_replicon", flank
    if WGS_RE.match(acc):
        return "wgs_contig", flank
    # How much of the record (as far as the coordinates reveal it) the element
    # fills. A submission of the element plus flanks is nearly all element
    # (FN298496: 90%); in a chromosome the element is a sliver (ICEBs1: 0.5%).
    if end and detail["size_bp"]:
        if int(detail["size_bp"]) / int(end) > MAX_ELEMENT_FRACTION:
            return "small_record", flank
    if REPLICON_RE.match(acc) and flank >= MIN_FLANK:
        return "assembled_replicon", flank
    return "small_record", flank

RANGE_RE = re.compile(r"(\d+)\s*\.\.\s*(\d+)")  # tolerates "1705122 ..1727413"


def fmt_range(m):
    return f"{m.group(1)}..{m.group(2)}" if m else ""


def cell_text(td):
    return re.sub(r"\s+", " ", td.get_text(" ", strip=True).replace("\xa0", " ")).strip()


def _dash_to_empty(value):
    return "" if value in ("-", "") else value


def parse_detail(page_html):
    """Return a dict with the Basic-information fields of one detail page."""
    soup = BeautifulSoup(page_html, "html.parser")
    th = soup.find("th", string=re.compile(r"^\s*ICEberg ID\s*$"))
    if th is None:
        raise ValueError("no 'Basic information' table found")
    cells = {}
    for tr in th.find_parent("table").find_all("tr"):
        h, d = tr.find("th"), tr.find("td")
        if h and d:
            cells[cell_text(h)] = d

    def text(label):
        return _dash_to_empty(cell_text(cells[label])) if label in cells else ""

    # unknown IDs give a template with only the ID filled in, not an HTTP error
    if "ICE Name" in cells and not cell_text(cells["ICE Name"]):
        raise ValueError("detail page is empty (unknown ICEberg ID?)")

    out = {
        "iceo_id": text("ICEO ID"),
        "organism": text("Organism"),
        "insertion_site": text("Insertion site"),
        "transfer_species": re.sub(r"\s*;\s*", "; ", text("Species that ICE can be transferred to")),
    }

    size = re.search(r"(\d+)", text("Size"))
    out["size_bp"] = size.group(1) if size else ""

    # "30.99[38.43]" = GC of the ICE [GC of the host genome]
    gc = re.match(r"([\d.]+)\s*(?:\[([\d.]+)\])?", text("GC Content (%)"))
    out["gc_ice"] = gc.group(1) if gc else ""
    out["gc_genome"] = (gc.group(2) or "") if gc else ""

    # "AY055428 (complete ICE sequence in this GenBank file)"
    nuc = text("Nucleotide Sequence")
    m = re.match(r"(\S+)\s*(?:\((.*)\))?", nuc)
    out["nucleotide_accession"] = m.group(1) if m else ""
    out["sequence_note"] = (m.group(2) or "") if m else ""

    # Coordinates: the link holds accession/from/to; the text holds "start..end"
    out["coordinates"] = RANGE_RE.sub(r"\1..\2", text("Coordinates"))
    out["genome_accession"] = out["coord_start"] = out["coord_end"] = ""
    if "Coordinates" in cells:
        a = cells["Coordinates"].find("a", href=True)
        if a:
            acc = re.search(r"/nuccore/([^?/'\s]+)", a["href"])
            out["genome_accession"] = acc.group(1) if acc else ""
        r = RANGE_RE.search(out["coordinates"])
        if r:
            out["coord_start"], out["coord_end"] = r.group(1), r.group(2)

    orit = text("Putative oriT region")
    r = RANGE_RE.search(orit)
    out["oriT_coords"] = fmt_range(r)
    db = re.search(r"oriTDB id:\s*(\d+)", orit)
    out["oriTDB_id"] = db.group(1) if db else ""

    relax = text("Putative relaxase")
    r = RANGE_RE.search(relax)
    out["relaxase_coords"] = fmt_range(r)
    fam = re.search(r"Family:\s*(.+)", relax)
    out["relaxase_family"] = _dash_to_empty(fam.group(1).replace(" ", "")) if fam else ""  # "MOB H" -> "MOBH"

    out["genome_context"], out["flank_before"] = classify_genome_context(out)
    return out


def get_detail_html(iceberg_id, cache_dir=None, delay=0.0):
    """Return a detail page's HTML, from the cache if possible.

    `delay` seconds are waited after each real download (not after cache hits)
    to keep the load on the ICEberg server low.
    """
    cache_path = None
    if cache_dir:
        safe_id = re.sub(r"[^\w.-]", "_", str(iceberg_id))
        cache_path = os.path.join(cache_dir, f"{safe_id}.html")
        if os.path.exists(cache_path):
            with open(cache_path, encoding="utf-8") as fh:
                return fh.read()
    page = http_get(DETAIL_URL.format(id=iceberg_id))
    if cache_path:
        os.makedirs(cache_dir, exist_ok=True)
        with open(cache_path, "w", encoding="utf-8") as fh:
            fh.write(page)
    if delay:
        time.sleep(delay)
    return page


def fetch_detail(iceberg_id, cache_dir=None, delay=0.0):
    return parse_detail(get_detail_html(iceberg_id, cache_dir, delay))


def fetch_table(element_type):
    data = json.loads(http_get(TABLE_URL.format(type=element_type)))
    return [clean_row(r, element_type) for r in data]


def filter_rows(rows, experimental, limit, host=None):
    """Narrow the table rows. `host` is a case-insensitive regular expression
    matched against the Host strain column, so a plain word such as
    'Pseudomonas' works as a substring and 'Pseudomonas|Burkholderia' as an or.
    """
    if experimental == "yes":
        rows = [r for r in rows if r["status"] == "experimental"]
    elif experimental == "no":
        rows = [r for r in rows if r["status"] != "experimental"]
    if host:
        try:
            pattern = re.compile(host, re.I)
        except re.error as exc:
            sys.exit(f"--host is not a valid regular expression: {exc}")
        rows = [r for r in rows if pattern.search(r["host"])]
    if limit is not None:
        rows = rows[:limit]
    return rows


def write_rows(rows, columns, path):
    """Write rows (any iterable) one at a time, so a long run keeps its partial output."""
    delimiter = "," if path and path.lower().endswith(".csv") else "\t"
    out = open(path, "w", newline="", encoding="utf-8") if path else sys.stdout
    try:
        writer = csv.DictWriter(out, fieldnames=columns, delimiter=delimiter, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
            out.flush()
    finally:
        if path:
            out.close()


def add_details(rows, cache_dir=None, delay=0.5, contexts=None, limit=None):
    """Yield each table row merged with its detail-page fields.

    `contexts`, if given, keeps only rows whose genome_context is in it; `limit`
    then counts kept rows, so scanning continues until that many are found.
    """
    n = len(rows)
    kept = 0
    for i, row in enumerate(rows, 1):
        if limit is not None and kept >= limit:
            print(f"  reached limit of {limit}; stopping after {i - 1} entries", file=sys.stderr)
            return
        merged = dict(row)
        try:
            merged.update(fetch_detail(row["iceberg_id"], cache_dir, delay))
            merged["detail_error"] = ""
        except Exception as exc:  # keep going; record what went wrong
            print(f"  [{i}/{n}] {row['iceberg_id']} {row['name']}\n    ERROR: {exc}", file=sys.stderr)
            merged["detail_error"] = f"{type(exc).__name__}: {exc}"
        if contexts and merged.get("genome_context") not in contexts:
            print(f"  [{i}/{n}] {row['iceberg_id']} {row['name']}"
                  f" -- skipped ({merged.get('genome_context')})", file=sys.stderr)
            continue
        kept += 1
        print(f"  [{i}/{n}] {row['iceberg_id']} {row['name']}"
              f" -- {merged.get('genome_context', '?')} [kept {kept}]", file=sys.stderr)
        yield merged


def parse_args(argv=None):
    p = argparse.ArgumentParser(description="Scrape the ICEberg 3.0 database.")
    p.add_argument("--type", choices=["ICE", "IME", "CIME"], default="ICE",
                   help="element type to scrape (default: ICE)")
    p.add_argument("--experimental", choices=["yes", "no", "all"], default="all",
                   help="yes = only experimentally validated; no = in silico + GenBank-only; "
                        "all = both (default)")
    p.add_argument("--limit", type=int, default=None,
                   help="maximum number of entries to output (default: all)")
    p.add_argument("--host", default=None, metavar="PATTERN",
                   help="keep only entries whose Host strain matches this "
                        "case-insensitive regular expression, e.g. 'Pseudomonas' or "
                        "'Pseudomonas|Burkholderia'. Applied to the main table, so it "
                        "also avoids downloading the other entries' detail pages.")
    p.add_argument("--genome-context", default="all",
                   help="keep only elements sitting in these kinds of sequence record, "
                        "comma-separated: " + ", ".join(GENOME_CONTEXTS) + ", or 'all' "
                        "(default). Use 'assembled_replicon' for elements embedded in a "
                        "chromosome/plasmid-scale assembly. Needs the detail pages.")
    p.add_argument("--table-only", action="store_true",
                   help="only output the main table; do not fetch detail pages")
    p.add_argument("--delay", type=float, default=0.5,
                   help="seconds to wait between detail-page downloads (default: 0.5)")
    p.add_argument("--cache-dir", default=None,
                   help="folder to store downloaded detail pages; reruns reuse them")
    p.add_argument("--show-detail", metavar="ID", default=None,
                   help="debug: print the parsed detail page of one ICEberg ID and exit")
    p.add_argument("-o", "--output", default=None,
                   help="output file (.tsv or .csv); default: TSV to stdout")
    return p.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    if args.show_detail:
        for k, v in fetch_detail(args.show_detail, args.cache_dir).items():
            print(f"{k:22s} {v}")
        return
    contexts = None
    if args.genome_context != "all":
        contexts = [c.strip() for c in args.genome_context.split(",") if c.strip()]
        unknown = [c for c in contexts if c not in GENOME_CONTEXTS]
        if unknown:
            sys.exit(f"unknown --genome-context value(s): {', '.join(unknown)}\n"
                     f"choose from: {', '.join(GENOME_CONTEXTS)}, all")
        if args.table_only:
            sys.exit("--genome-context needs the detail pages, so it cannot be used "
                     "with --table-only")
    print(f"Fetching {args.type} table ...", file=sys.stderr)
    rows = fetch_table(args.type)
    print(f"  {len(rows)} entries in table", file=sys.stderr)
    # with a genome-context filter the limit counts *kept* rows, applied later
    rows = filter_rows(rows, args.experimental, None if contexts else args.limit,
                       host=args.host)
    print(f"  {len(rows)} entries after filtering", file=sys.stderr)
    if args.table_only:
        write_rows(rows, TABLE_COLUMNS, args.output)
        return
    print("Fetching detail pages ...", file=sys.stderr)
    columns = TABLE_COLUMNS + DETAIL_COLUMNS + ["detail_error"]
    write_rows(add_details(rows, args.cache_dir, args.delay, contexts, args.limit),
               columns, args.output)
    print("Done.", file=sys.stderr)


if __name__ == "__main__":
    main()
