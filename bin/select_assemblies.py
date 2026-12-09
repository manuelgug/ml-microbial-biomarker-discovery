#!/usr/bin/env python3
"""Query NCBI Datasets for each taxon in a taxa sheet and select a reproducible,
quality-filtered subset of RefSeq assemblies (random sample with fixed seed).

Filters: RefSeq, current, non-atypical, NCBI ANI taxonomy check = (sub)species match,
CheckM completeness/contamination, contig count. Optional per-taxon columns
min_completeness / max_contamination override the global CheckM cut-offs for lineages
where CheckM marker sets are known to be poorly calibrated (e.g. Listeria sensu lato). Forced 'include' accessions
(reference strains such as EGD-e, F2365, HCC23) bypass sampling.
"""
import argparse, json, random, sys, time, urllib.parse, urllib.request
import pandas as pd

API = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome"

def _get(url):
    for attempt in range(5):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return json.load(r)
        except Exception as e:  # transient NCBI errors / rate limits
            print(f"retry {attempt+1}: {e}", file=sys.stderr); time.sleep(3 * (attempt + 1))
    raise RuntimeError(url)

def _paged(url, max_records=None):
    recs, token = [], None
    while not max_records or len(recs) < max_records:
        d = _get(url + (f"&page_token={token}" if token else ""))
        recs += d.get("reports", [])
        token = d.get("next_page_token")
        if not token:
            break
    return recs

def summary(taxon, max_records):
    """NCBI Datasets v2 REST (the CLI chokes on new enum values)."""
    q = urllib.parse.quote(taxon)
    return _paged(f"{API}/taxon/{q}/dataset_report?filters.assembly_source=refseq"
                  f"&filters.exclude_atypical=true&filters.assembly_version=current&page_size=1000", max_records)

def by_accession(accs):
    return _paged(f"{API}/accession/{','.join(accs)}/dataset_report?page_size=1000") if accs else []

def flatten(r, label, role):
    bs = r.get("assembly_info", {}).get("biosample", {})
    ck = r.get("checkm_info", {})
    ani = r.get("average_nucleotide_identity", {})
    st = r.get("assembly_stats", {})
    return dict(
        accession=r["accession"], label=label, role=role,
        organism=r["organism"]["organism_name"],
        strain=(r["organism"].get("infraspecific_names") or {}).get("strain", ""),
        level=r["assembly_info"]["assembly_level"],
        n_contigs=st.get("number_of_contigs"), contig_n50=st.get("contig_n50"),
        genome_size=int(st.get("total_sequence_length", 0)), gc=st.get("gc_percent"),
        checkm_completeness=ck.get("completeness"), checkm_contamination=ck.get("contamination"),
        ani_status=ani.get("match_status", ""), ani_best=(ani.get("best_ani_match") or {}).get("ani"),
        country=(bs.get("geo_loc_name") or "").split(":")[0],
        isolation_source=bs.get("isolation_source", ""), collection_date=bs.get("collection_date", ""),
    )

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--taxa", required=True)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--min_completeness", type=float, default=95)
    ap.add_argument("--max_contamination", type=float, default=5)
    ap.add_argument("--max_contigs", type=int, default=300)
    ap.add_argument("--max_query", type=int, default=5000,
                    help="max records retrieved per taxon (caps E. coli/Salmonella-sized taxa)")
    ap.add_argument("--scale", type=float, default=1.0, help="multiply n_max (test profile)")
    ap.add_argument("--out", default="assemblies.tsv")
    a = ap.parse_args()
    taxa = pd.read_csv(a.taxa, sep="\t", dtype=str).fillna("")
    rows = []
    for _, t in taxa.iterrows():
        n = max(1, int(round(int(t.n_max) * a.scale)))
        forced = [x for x in t.include.split(",") if x]
        min_c = float(t.get("min_completeness") or a.min_completeness)
        max_x = float(t.get("max_contamination") or a.max_contamination)
        recs = [flatten(r, t.label, t.role) for r in summary(t.taxon, a.max_query)]
        df = pd.DataFrame(recs).drop_duplicates("accession")
        ok = df[(df.ani_status.isin(["species_match", "derived_species_match", "subspecies_match"]))
                & (df.checkm_completeness.fillna(0) >= min_c)
                & (df.checkm_contamination.fillna(100) <= max_x)
                & (df.n_contigs.fillna(1e9) <= a.max_contigs)
                & (~df.accession.isin(forced))].sort_values("accession")
        n_forced = min(len(forced), n)
        pool = ok.accession.tolist()
        rng = random.Random(f"{a.seed}-{t.label}")
        pick = rng.sample(pool, min(n - n_forced, len(pool)))
        sel = pd.concat([pd.DataFrame([flatten(r, t.label, t.role) for r in by_accession(forced[:n_forced])]),
                         ok[ok.accession.isin(pick)]])
        print(f"{t.label}: {len(df)} RefSeq, {len(ok)} pass QC, {len(sel)} selected", file=sys.stderr)
        rows.append(sel)
    pd.concat(rows).to_csv(a.out, sep="\t", index=False)

if __name__ == "__main__":
    main()
