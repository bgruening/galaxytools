#!/usr/bin/env python
"""Write a table of the regions in an antiSMASH results JSON, one row per region.

Usage: antismash_regions.py RESULTS_JSON OUTPUT_TSV
"""
import csv
import json
import sys

COLUMNS = [
    "record",
    "region",
    "start",
    "end",
    "type",
    "contig_edge",
    "most_similar_known_cluster",
    "known_cluster_type",
    "mibig_accession",
    "similarity_percent",
]

with open(sys.argv[1], encoding="utf-8") as handle:
    results = json.load(handle)

with open(sys.argv[2], "w", encoding="utf-8", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(COLUMNS)
    for record in results["records"]:
        contig_edge = {
            feature["qualifiers"]["region_number"][0]: feature["qualifiers"]["contig_edge"][0]
            for feature in record["features"]
            if feature["type"] == "region"
        }
        # KnownClusterBlast ranks the MIBiG clusters per region, best first.
        # As in the HTML report, a cluster with the record's own accession is skipped.
        prefix = record["id"].split(".", 1)[0]
        known = record["modules"].get("antismash.modules.clusterblast", {}).get("knowncluster", {})
        best = {}
        for result in known.get("results", []):
            ranking = [pair for pair in result["ranking"] if pair[0]["accession"] != prefix]
            if ranking:
                best[result["region_number"]] = ranking[0]
        # areas are the record's regions, in region number order
        for number, area in enumerate(record["areas"], start=1):
            row = [record["id"], number, area["start"] + 1, area["end"], ",".join(area["products"]), contig_edge[str(number)]]
            if number in best:
                cluster, score = best[number]
                # as in the HTML report: the share of the cluster's genes hit by the region
                hit_genes = {subject["name"] for _, _, subject in score["pairings"]}
                similarity = len(hit_genes) * 100 // len(cluster["tags"])
                row += [cluster["description"], cluster["cluster_type"], cluster["accession"], similarity]
            else:
                row += ["", "", "", ""]
            writer.writerow(row)
