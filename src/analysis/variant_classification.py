#!/usr/bin/env python3
"""List every variant of the cohort phenopackets with its ClinVar classification.

Reads src/cohorts/<cohort>/phenopackets/*.json and writes

  _work/tables/variant_classification.csv              one row per (cohort, variant)
  _work/tables/variant_classification_individuals.csv  one row per (phenopacket, variant)
  _work/variants/cohort_variants.vcf                   GRCh38 VCF of the distinct variants

The ClinVar germline classification is looked up through the NCBI E-utilities.
Hits are matched on the cDNA change; anything ambiguous is listed in
clinvar_candidates and has to be checked by hand. With --offline only the
variant tables and the VCF are written.

Usage:
  python variant_classification.py [--cohorts NFKB1 ...] [--offline] [--email you@example.org] [--api-key KEY]
"""
import argparse
import csv
import json
import re
import time
import urllib.parse
import urllib.request
from collections import defaultdict
from pathlib import Path

ANALYSIS_DIR = Path(__file__).resolve().parent
COHORT_DIR = ANALYSIS_DIR.parent / "cohorts"
WORK = ANALYSIS_DIR / "_work"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
CLINVAR_URL = "https://www.ncbi.nlm.nih.gov/clinvar/variation/{}/"

VARIANT_FIELDS = [
    "cohort", "gene", "variant", "hgvs_c", "hgvs_p", "hgvs_g", "chrom", "pos", "ref", "alt",
    "n_individuals", "pmids", "phenopacket_acmg",
    "clinvar_accession", "clinvar_title", "clinvar_classification",
    "clinvar_review_status", "clinvar_last_evaluated", "clinvar_url", "clinvar_candidates",
]
INDIVIDUAL_FIELDS = [
    "cohort", "phenopacket", "pmid", "gene", "variant", "hgvs_c", "hgvs_p",
    "n_observed", "n_excluded", "phenopacket_acmg",
]


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--cohorts", nargs="+", default=["APDS1", "NFKB1", "SOCS1"])
    parser.add_argument("--offline", action="store_true", help="skip the ClinVar lookup")
    parser.add_argument("--email", help="contact address sent to NCBI with every request")
    parser.add_argument("--api-key", help="NCBI API key (raises the request limit)")
    return parser.parse_args()


def phenopacket_pmid(packet, path):
    for ref in packet.get("metaData", {}).get("externalReferences", []):
        if ref.get("id", "").startswith("PMID:"):
            return ref["id"]
    match = re.match(r"PMID_(\d+)_", path.name)
    return f"PMID:{match.group(1)}" if match else ""


def expression(descriptor, syntax):
    for expr in descriptor.get("expressions", []):
        if expr.get("syntax") == syntax:
            return expr.get("value", "")
    return ""


def read_cohort(cohort):
    """Yield one record per (phenopacket, variant)."""
    for path in sorted((COHORT_DIR / cohort / "phenopackets").glob("*.json")):
        packet = json.loads(path.read_text(encoding="utf-8"))
        features = packet.get("phenotypicFeatures", [])
        n_excluded = sum(1 for f in features if f.get("excluded"))
        for interpretation in packet.get("interpretations", []):
            for genomic in interpretation.get("diagnosis", {}).get("genomicInterpretations", []):
                var = genomic.get("variantInterpretation", {})
                descriptor = var.get("variationDescriptor", {})
                vcf = descriptor.get("vcfRecord", {})
                yield {
                    "cohort": cohort,
                    "phenopacket": path.name,
                    "pmid": phenopacket_pmid(packet, path),
                    "gene": descriptor.get("geneContext", {}).get("symbol", ""),
                    "variant": expression(descriptor, "hgvs.c") or descriptor.get("label") or descriptor.get("id", ""),
                    "hgvs_c": expression(descriptor, "hgvs.c"),
                    "hgvs_p": expression(descriptor, "hgvs.p"),
                    "hgvs_g": expression(descriptor, "hgvs.g"),
                    "chrom": vcf.get("chrom", ""),
                    "pos": vcf.get("pos", ""),
                    "ref": vcf.get("ref", ""),
                    "alt": vcf.get("alt", ""),
                    "n_observed": len(features) - n_excluded,
                    "n_excluded": n_excluded,
                    "phenopacket_acmg": var.get("acmgPathogenicityClassification", ""),
                }


def aggregate(records):
    grouped = defaultdict(list)
    for rec in records:
        grouped[(rec["cohort"], rec["variant"])].append(rec)
    variants = []
    for _, members in sorted(grouped.items()):
        first = members[0]
        variants.append({
            **{k: first[k] for k in ("cohort", "gene", "variant", "hgvs_c", "hgvs_p", "hgvs_g", "chrom", "pos", "ref", "alt")},
            "n_individuals": len({m["phenopacket"] for m in members}),
            "pmids": ";".join(sorted({m["pmid"] for m in members if m["pmid"]})),
            "phenopacket_acmg": ";".join(sorted({m["phenopacket_acmg"] for m in members if m["phenopacket_acmg"]})),
        })
    return variants


def cdna_change(hgvs_c):
    """NM_003998.4:c.465dupA -> c.465dup (ClinVar drops the bases after del and dup)."""
    change = hgvs_c.split(":")[-1]
    return re.sub(r"(del|dup)[ACGT]+$", r"\1", change)


def eutils(endpoint, params, args):
    if args.email:
        params["email"] = args.email
    if args.api_key:
        params["api_key"] = args.api_key
    params.update(tool="esid4hpo-analysis", retmode="json")
    url = f"{EUTILS}/{endpoint}?{urllib.parse.urlencode(params)}"
    with urllib.request.urlopen(url, timeout=60) as response:
        payload = json.load(response)
    time.sleep(0.15 if args.api_key else 0.4)
    return payload


def classification(summary):
    block = summary.get("germline_classification") or summary.get("clinical_significance") or {}
    return block.get("description", ""), block.get("review_status", ""), block.get("last_evaluated", "")


def clinvar_lookup(variant, args):
    change = cdna_change(variant["hgvs_c"])
    term = f'{variant["gene"]}[gene] AND "{change}"'
    ids = eutils("esearch.fcgi", {"db": "clinvar", "term": term, "retmax": 20}, args)["esearchresult"].get("idlist", [])
    if not ids:
        return {}
    result = eutils("esummary.fcgi", {"db": "clinvar", "id": ",".join(ids)}, args).get("result", {})
    summaries = [result[uid] for uid in result.get("uids", [])]
    transcript = variant["hgvs_c"].split(":")[0].split(".")[0]
    pattern = re.compile(re.escape(change) + r"(?![0-9A-Za-z_+\-*>])")
    exact = [s for s in summaries if pattern.search(s.get("title", ""))]
    same_transcript = [s for s in exact if transcript in s.get("title", "")]
    hits = same_transcript or exact
    if len(hits) != 1:
        return {"clinvar_candidates": " | ".join(
            f'{s.get("accession", "")} {s.get("title", "")} [{classification(s)[0]}]' for s in (hits or summaries))}
    hit = hits[0]
    description, review_status, last_evaluated = classification(hit)
    return {
        "clinvar_accession": hit.get("accession", ""),
        "clinvar_title": hit.get("title", ""),
        "clinvar_classification": description,
        "clinvar_review_status": review_status,
        "clinvar_last_evaluated": last_evaluated,
        "clinvar_url": CLINVAR_URL.format(hit.get("uid", "")),
    }


def write_csv(path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, restval="", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def write_vcf(path, variants):
    path.parent.mkdir(parents=True, exist_ok=True)
    distinct = {}
    for v in variants:
        if v["chrom"] and v["pos"] != "":
            distinct.setdefault((v["chrom"], int(v["pos"]), v["ref"], v["alt"]), v)

    def chrom_rank(chrom):
        name = chrom.replace("chr", "")
        return (0, int(name)) if name.isdigit() else (1, name)

    with path.open("w", encoding="utf-8") as handle:
        handle.write("##fileformat=VCFv4.2\n##reference=GRCh38\n")
        handle.write('##INFO=<ID=HGVS,Number=1,Type=String,Description="Transcript HGVS as curated in the phenopackets">\n')
        handle.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for (chrom, pos, ref, alt), v in sorted(distinct.items(), key=lambda kv: (chrom_rank(kv[0][0]), kv[0][1])):
            handle.write(f'{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\t.\tHGVS={v["hgvs_c"]}\n')


def main():
    args = parse_args()
    records = [rec for cohort in args.cohorts for rec in read_cohort(cohort)]
    variants = aggregate(records)
    if not args.offline:
        for variant in variants:
            if not variant["hgvs_c"]:
                variant["clinvar_candidates"] = "no HGVS expression in the phenopacket"
                continue
            try:
                variant.update(clinvar_lookup(variant, args))
            except Exception as error:
                variant["clinvar_candidates"] = f"lookup failed: {error}"
            print(f'[clinvar] {variant["cohort"]} {variant["variant"]}: '
                  f'{variant.get("clinvar_classification") or variant.get("clinvar_candidates") or "not found"}')
    write_csv(WORK / "tables" / "variant_classification.csv", VARIANT_FIELDS, variants)
    write_csv(WORK / "tables" / "variant_classification_individuals.csv", INDIVIDUAL_FIELDS, records)
    write_vcf(WORK / "variants" / "cohort_variants.vcf", variants)
    no_features = [r["phenopacket"] for r in records if r["n_observed"] == 0]
    print(f"{len(variants)} variants in {len({r['phenopacket'] for r in records})} phenopackets")
    if no_features:
        print("phenopackets without any observed feature: " + ", ".join(sorted(set(no_features))))


if __name__ == "__main__":
    main()
