"""Serve the draft screening workspace on the local computer."""

import argparse
from functools import partial
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
from pathlib import Path
import re
from urllib.parse import urlsplit

from .jobs import Jobs, MAX_CANDIDATES


ROOT = Path(__file__).resolve().parents[2]
STATIC = Path(__file__).parent / "static"
DEFAULT_REPORT = ROOT / "tmp/mel_degrader_search.json"
ASSETS = {
    "/": ("index.html", "text/html"),
    "/styles.css": ("styles.css", "text/css"),
    "/workspace.js": ("workspace.js", "text/javascript"),
}
DATA_GROUPS = {
    "Cancer and SL discovery": (
        "raw/oncotree_2026_11_20.json", "raw/Model.csv", "raw/CRISPR_scan.xlsx",
    ),
    "Specificity and RIPTAC-like evidence": (
        "cancer_specificity.parquet", "cancer_dependency.parquet",
        "cancer_model_expression.parquet", "cancer_model_gene_effect.parquet",
        "protein_expression_evidence.parquet", "cancer_cohort_mapping.json",
        "xena_preprocessing_audit.json", "depmap_preprocessing_audit.json",
        "gene_crosswalk_gencode_v23.jsonl",
    ),
    "Target safety": ("raw/genetic_safety_manual.csv",),
    "Degrader catalogs": (
        "gene_crosswalk_hgnc.jsonl", "dual_target_degraders.csv",
        "raw/MolGlueDB_full.csv", "raw/MG_main_table.txt",
        "raw/PROTAC_main_table.txt", "raw/LYTAC_main_table.txt",
        "raw/AUTOTAC_main_table.txt", "raw/ATTEC_main_table.txt",
        "raw/AUTAC_main_table.txt",
    ),
}


def summarize_pair(pair, compounds, lookups=None):
    """Extract the fields needed to browse a pair.

    Parameters
    ----------
    pair : dict
        One pair entry from search_candidate_degraders().
    compounds : dict
        The compound index from the same search_candidate_degraders() report.
    lookups : dict or None
        Optional per-target catalog evidence from search_candidate_degraders().

    Returns
    -------
    dict
        Example: {"pair_id": "P12345:Q67890", "coverage": "both",
        "targets": [{"gene": "GENEA", "accession": "P12345"}], ...}.
    """
    # Keep the two pathway safety assessments distinct when both are present.
    assessments = []
    for key, label in (("sl_pairs", "SL"), ("riptac_orientations", "RIPTAC-like")):
        for entry in pair.get(key, ()):
            safety = entry.get("safety") or {}
            context = entry.get("cancer_context") or {}
            expression = entry.get("expression_specificity") or {}
            anchor = entry.get("anchor") or {}
            effector = entry.get("effector") or {}
            targets_with_expression = ([(anchor, anchor)] if anchor else [
                (entry.get(side) or {}, expression.get(side) or {})
                for side in ("target_a", "target_b")
            ])
            expression_rows = [
                {"gene": identity.get("gene_symbol") or identity.get("uniprot_id"),
                 **{field: target.get(field) for field in (
                    "tumor_median_tpm", "tumor_coverage", "healthy_fold_change",
                    "systemic_fold_change", "specificity_status",
                )}}
                for identity, target in targets_with_expression
            ]
            interactions = []
            for record in entry.get("evidence", ()):
                if record.get("synergy_score") is not None:
                    interactions.append({field: record.get(field) for field in (
                        "cell_line", "depmap_id", "synergy_score", "score_method", "fdr",
                    )})
            assessments.append({
                "pathway": label,
                "rank": entry.get("pathway_rank"),
                "score": safety.get("safety_score"),
                "status": safety.get("evidence_status"),
                "ranking": entry.get("ranking"),
                "anchor": anchor.get("gene_symbol"),
                "effector": effector.get("gene_symbol"),
                "evidence_tier": context.get("tier") if not anchor else entry.get("biological_tier"),
                "expression": expression_rows,
                "interactions": interactions,
                "median_gene_effect": effector.get("median_gene_effect"),
                "dependency_coverage": effector.get("dependency_coverage"),
            })

    # Keep the browser summary bounded to the first five matched compounds.
    targets = []
    for side in ("a", "b"):
        target = pair[f"target_{side}"]
        identifiers = pair.get(f"compound_ids_{side}", [])
        matches = (lookups or {}).get(target["uniprot_id"], {}).get("matches", {})
        compound_evidence = []
        for compound_id in identifiers[:5]:
            if compound_id not in compounds:
                continue
            measurements = []
            for record in matches.get(compound_id, ()):
                measurements.extend(
                    f'{activity["activity_type"]} {activity["value"]}'
                    for activity in record.get("activities", ())
                    if activity.get("is_degradation") and activity.get("value")
                )
                assay = (record.get("curated_evidence") or {}).get("activity_assay")
                if assay:
                    measurements.append(assay)
            compound_evidence.append({
                "name": compounds[compound_id].get("compound_name") or compound_id,
                "measurements": list(dict.fromkeys(measurements))[:5],
            })
        targets.append({
            "gene": target.get("gene_symbol") or target["uniprot_id"],
            "accession": target["uniprot_id"],
            "compound_count": len(identifiers),
            "compound_names": [row["name"] for row in compound_evidence],
            "compound_evidence": compound_evidence,
        })
    return {
        "pair_id": pair["pair_id"], "cancer_id": pair["cancer_id"],
        "pathway": pair.get("discovery_pathway"), "coverage": pair["coverage"],
        "shared_compounds": len(pair.get("dual_degraders", ())),
        "targets": targets, "assessments": assessments,
    }


def load_workspace(report_path, data_dir):
    """Build the browser payload from a saved report and local file inventory.

    Parameters
    ----------
    report_path : pathlib.Path
        JSON output from search_candidate_degraders().
    data_dir : pathlib.Path
        Root of the local runtime data.

    Returns
    -------
    dict
        Example: {"report": "mel.json", "pairs": [], "data_groups": []}.
    """
    data_groups = [
        {"name": name, "files": [
            {"path": filename, "present": (data_dir / filename).is_file()}
            for filename in filenames
        ]}
        for name, filenames in DATA_GROUPS.items()
    ]
    if not report_path.is_file():
        return {"report": None, "pairs": [], "data_groups": data_groups}
    # Read and reduce the report once, keeping large evidence indexes server-side
    # only during loading.
    with report_path.open(encoding="utf-8") as stream:
        report = json.load(stream)
    return {
        "report": "Saved screening report", "data_groups": data_groups,
        "pairs": [
            summarize_pair(pair, report["compounds"]) for pair in report["pairs"]
        ],
    }


class WorkspaceHandler(BaseHTTPRequestHandler):
    """Expose the workspace JSON and the three browser assets."""

    def __init__(self, *args, workspace, jobs):
        """Save the serialized workspace supplied by main().

        Parameters
        ----------
        *args
            Request, client address, and server passed by ThreadingHTTPServer.
        workspace : bytes
            JSON-encoded output of load_workspace().
        jobs : Jobs
            Server-side job registry.

        Returns
        -------
        None
            Example state: self.workspace == b'{"pairs": []}'.
        """
        self.workspace = workspace
        self.jobs = jobs
        super().__init__(*args)

    def do_GET(self):
        """Serve a known route to the browser.

        Returns
        -------
        None
            Example response: HTTP 200 with {"pairs": []} from /api/workspace.
        """
        path = urlsplit(self.path).path
        if path == "/api/workspace":
            body, content_type = self.workspace, "application/json"
        elif re.fullmatch(r"/api/jobs/[a-f0-9]{32}", path):
            job_id = path.rsplit("/", 1)[-1]
            record = self.jobs.get(job_id)
            if record is None:
                self.send_json({"error": "This search is no longer available."}, 404)
                return
            if record["status"] == "done" and record["kind"] == "screen":
                report = record["result"]
                record["result"] = {
                    "report": f'New screening run · {report["cancer"]["cancer_id"]}',
                    "pairs": [summarize_pair(pair, report["compounds"]) for pair in report["pairs"]],
                    "warnings": report["warnings"],
                    "excluded_count": report["excluded_count"],
                    "pathway_stats": report.get("pathway_stats", {}),
                }
            elif record["status"] == "done":
                report = record["result"]
                record["result"] = {
                    "searched_count": report["searched_count"],
                    "pairs": [
                        {key: pair[key] for key in (
                            "pair_id", "search_status", "publications", "reactions",
                        )}
                        for pair in report["pairs"]
                    ],
                }
            self.send_json(record)
            return
        elif path in ASSETS:
            filename, content_type = ASSETS[path]
            body = (STATIC / filename).read_bytes()
            if path == "/":
                guide = (STATIC / "pathway-guide.html").read_bytes()
                body = body.replace(b"<!-- pathway-guide -->", guide)
        else:
            self.send_error(404)
            return
        self.send_response(200)
        self.send_header("Content-Type", f"{content_type}; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def send_json(self, payload, status=200):
        """Send an application result. Example payload: {"job_id": "…"}."""
        body = json.dumps(payload).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def do_POST(self):
        """Validate and queue a browser action.

        Returns
        -------
        None
            Example response: HTTP 202 with {"job_id": "..."}.
        """
        kind = {"/api/screens": "screen", "/api/reviews": "review"}.get(self.path)
        if kind is None:
            self.send_error(404)
            return
        origin = self.headers.get("Origin")
        if origin and urlsplit(origin).netloc != self.headers.get("Host"):
            self.send_json({"error": "Open the workspace from its own address."}, 403)
            return
        try:
            length = int(self.headers.get("Content-Length", 0))
            if self.headers.get_content_type() != "application/json" or not 0 < length <= 4096:
                raise ValueError("Expected a JSON search request.")
            request = json.loads(self.rfile.read(length))
            if not isinstance(request, dict):
                raise ValueError("Expected a JSON search object.")
            if kind == "screen":
                cancer = request.get("cancer")
                pathway = request.get("pathway")
                limit = request.get("limit")
                if not isinstance(cancer, str) or not 1 <= len(cancer.strip()) <= 100:
                    raise ValueError("Enter a cancer name or OncoTree code.")
                if pathway not in ("SL", "RIPTAC-like", "both"):
                    raise ValueError("Choose a discovery pathway.")
                if type(limit) is not int or not 1 <= limit <= MAX_CANDIDATES:
                    raise ValueError(f"Choose between 1 and {MAX_CANDIDATES} candidates per pathway.")
                request = {"cancer": cancer.strip(), "pathway": pathway, "limit": limit}
            else:
                ids = request.get("pair_ids")
                screen_id = request.get("screen_id")
                if not isinstance(ids, list) or not 1 <= len(ids) <= 10 or any(
                    not isinstance(key, str) or not re.fullmatch(r"[A-Z0-9-]+:[A-Z0-9-]+", key)
                    for key in ids
                ):
                    raise ValueError("Choose 1–10 pairs with valid UniProt pair IDs.")
                if screen_id is not None and (
                    not isinstance(screen_id, str) or not re.fullmatch(r"[a-f0-9]{32}", screen_id)
                ):
                    raise ValueError("Select pairs from an available screen.")
                request = {"pair_ids": ids, "screen_id": screen_id}
            job_id = self.jobs.start(kind, request)
        except (TypeError, ValueError) as error:
            self.send_json({"error": str(error)}, 400)
            return
        if job_id is None:
            self.send_json({"error": "A search is running. Try again when it finishes."}, 409)
            return
        self.send_json({"job_id": job_id}, 202)


def main():
    """Launch the browser workspace server on the loopback interface.

    Returns
    -------
    None
        Example console output: Open http://127.0.0.1:8765
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report", type=Path, default=DEFAULT_REPORT)
    parser.add_argument("--data-dir", type=Path, default=ROOT / "data")
    parser.add_argument("--port", type=int, default=8765)
    args = parser.parse_args()
    report_path = args.report.resolve()
    workspace = load_workspace(report_path, args.data_dir)
    jobs = Jobs(args.data_dir.resolve(), report_path)
    handler = partial(WorkspaceHandler, workspace=json.dumps(workspace).encode(), jobs=jobs)
    with ThreadingHTTPServer(("127.0.0.1", args.port), handler) as server:
        print(f"Open http://127.0.0.1:{server.server_port}", flush=True)
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            pass


if __name__ == "__main__":
    main()
