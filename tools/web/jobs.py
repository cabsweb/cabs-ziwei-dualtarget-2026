"""Run screening and optional conjugation searches on the data host."""

from collections import OrderedDict
from functools import partial
import json
import logging
from threading import Lock, Thread
from uuid import uuid4

from tools.SL_pair.cancer_context import rank_sl_pairs
from tools.SL_pair.crispr import search_combinatorial_crispr
from tools.SL_pair.synlethdb import search_synlethdb
from tools.SL_pair.synergy import merge_synergy, resolve_evidence_targets
from tools.cancer_resolution.cancer import resolve_cancer
from tools.cancer_resolution.depmap import find_cell_models
from tools.identifiers import resolve_crosswalk_targets
from tools.literature.literature import search_literature
from tools.pipeline import search_candidate_degraders
from tools.ranking.scoring import rank_pairs
from tools.riptac.candidates import rank_riptac_pairs
from tools.safety.screen import screen_riptac_safety, screen_sl_safety


ONTOLOGY = "oncotree_2026_11_20"
MAX_JOBS = 8


def run_screen(request, data_dir, progress):
    """Screen a cancer using the existing pathway, safety and catalog functions.

    Parameters
    ----------
    request : dict
        Validated cancer, pathway, and per-pathway shortlist size.
    data_dir : pathlib.Path
        Operator-owned inputs and preprocessed files.
    progress : callable
        Receives the active stage label.

    Returns
    -------
    dict
        Example: {"cancer": {"cancer_id": "MEL"}, "pairs": [], "compounds": {},
        "excluded_count": 0, "warnings": []}.
    """
    progress("Resolving cancer")
    raw = data_dir / "raw"
    catalog = json.loads((raw / f"{ONTOLOGY}.json").read_text(encoding="utf-8"))
    resolution = resolve_cancer(request["cancer"], {"version": ONTOLOGY, "tumor_types": catalog})
    if resolution["status"] != "resolved":
        alternatives = ", ".join(row["cancer_id"] for row in resolution["alternatives"])
        message = resolution["message"]
        if alternatives:
            message += " " + alternatives
        raise ValueError(message)
    cancer = resolution["cancer"]
    warnings = []
    pathway_stats = {}
    sl = []
    orientations = []
    limit = request["limit"]

    # Use each pathway's existing ranking before applying the safety budget.
    if request["pathway"] in {"SL", "both"}:
        progress("Retrieving SL evidence")
        models, depmap = find_cell_models(cancer, raw / "Model.csv")
        if depmap["status"] == "error":
            raise ValueError("The server could not read the DepMap model file.")
        sources = {
            "CRISPR": search_combinatorial_crispr(cancer, models, raw / "CRISPR_scan.xlsx"),
            "SynLethDB": search_synlethdb(cancer, models),
        }
        for name, source in sources.items():
            status = source["report"]["status"]
            if status not in {"ok", "empty"}:
                warnings.append(f"{name} evidence: {status}.")
        progress("Resolving SL targets from the local gene crosswalk")
        records = [row for source in sources.values() for row in source["records"]]
        lookup = partial(
            resolve_crosswalk_targets, crosswalk=data_dir / "gene_crosswalk_gencode_v23.jsonl",
        )
        pairs, unresolved = merge_synergy(
            cancer["cancer_id"], records, resolve_evidence_targets(records, target_lookup=lookup),
        )
        if unresolved:
            warnings.append(f"{len(unresolved)} SL pairs have unresolved targets.")
        progress(f"Ranking {len(pairs):,} SL pairs")
        sl = rank_sl_pairs(cancer, models, pairs, data_dir=data_dir, progress=progress)[:limit]
        pathway_stats["SL"] = {"candidates": len(pairs), "shortlisted": len(sl)}
    if request["pathway"] in {"RIPTAC-like", "both"}:
        progress("Ranking RIPTAC-like orientations")
        riptac = rank_riptac_pairs(
            cancer, data_dir, limit=limit, progress=progress,
        )
        orientations = riptac["pairs"]
        pathway_stats["RIPTAC-like"] = {
            "anchors": riptac["anchor_count"], "effectors": riptac["effector_count"],
            "candidates": riptac["orientation_count"], "shortlisted": len(orientations),
        }
        if not riptac["anchor_count"]:
            cohorts = json.loads((data_dir / "cancer_cohort_mapping.json").read_text())
            cohort = cohorts["cancers"].get(cancer["cancer_id"], {})
            if cohort.get("tcga_status") == "no_explicit_mapping":
                related = cohort.get("related_oncotree_codes_with_rules", [])
                message = f'There is no explicit TCGA expression cohort for {cancer["cancer_id"]}.'
                if related:
                    message += " Related codes with cohort definitions: " + ", ".join(related) + "."
                warnings.append(message)

    # Excluded pairs never enter degrader lookup.
    sl = [{**pair, "pathway_rank": rank} for rank, pair in enumerate(sl, 1)]
    orientations = [
        {**pair, "pathway_rank": rank} for rank, pair in enumerate(orientations, 1)
    ]
    progress(f"Screening target safety ({len(sl)} SL, {len(orientations)} RIPTAC-like)")
    sl_results = screen_sl_safety(sl)
    riptac_results = screen_riptac_safety(orientations)
    for key, (eligible, excluded) in {
        "SL": (sl_results["eligible_pairs"], sl_results["excluded_pairs"]),
        "RIPTAC-like": (
            riptac_results["eligible_orientations"], riptac_results["excluded_orientations"],
        ),
    }.items():
        if key in pathway_stats:
            pathway_stats[key].update(eligible=len(eligible), excluded=len(excluded))
    progress("Looking up degrader coverage")
    report = search_candidate_degraders(
        sl_results["eligible_pairs"], riptac_results["eligible_orientations"], raw_dir=raw,
    )
    progress("Scoring eligible pairs")
    return {
        **rank_pairs(report), "cancer": cancer,
        "excluded_count": len(sl_results["excluded_pairs"]) + len(riptac_results["excluded_orientations"]),
        "warnings": warnings, "pathway_stats": pathway_stats,
    }


class Jobs:
    """Keep bounded, in-memory jobs with one active search per server."""

    def __init__(self, data_dir, saved_report):
        """Store the operator-owned paths from the web launcher.

        Returns
        -------
        None
            Example state: records contains no jobs until a request arrives.
        """
        self.data_dir = data_dir
        self.saved_report = saved_report
        self.records = OrderedDict()
        self.lock = Lock()

    def start(self, kind, request):
        """Schedule a validated screen or review and return the job ID.

        Returns
        -------
        str or None
            Example: "910c3dac8b59484fa9c20ce510ac970f", or None when busy.
        """
        with self.lock:
            if any(record["status"] == "running" for record in self.records.values()):
                return None
            if kind == "review":
                # Resolve the source before pruning old job entries.
                source = request.get("screen_id")
                if source:
                    record = self.records.get(source)
                    if not record or record["kind"] != "screen" or record["status"] != "done":
                        raise ValueError("The selected screen is no longer available.")
                    request = {**request, "report": record["result"]}
                elif not self.saved_report.is_file():
                    raise ValueError("No saved screening report is available.")
            while len(self.records) >= MAX_JOBS:
                self.records.popitem(last=False)
            job_id = uuid4().hex
            self.records[job_id] = {"kind": kind, "status": "running", "stage": "Starting"}
        Thread(target=self._run, args=(job_id, kind, request), daemon=True).start()
        return job_id

    def get(self, job_id):
        """Return a job snapshot without sharing the mutable status record.

        Returns
        -------
        dict or None
            Example: {"kind": "screen", "status": "running", "stage": "Resolving cancer"}.
        """
        with self.lock:
            record = self.records.get(job_id)
            return dict(record) if record else None

    def _run(self, job_id, kind, request):
        """Execute work in the background and record result or failure.

        Returns
        -------
        None
            Example terminal status: {"status": "done", "stage": "Complete"}.
        """
        def progress(stage):
            """Set the active stage. Example stage: 'Reviewing conjugation evidence'."""
            with self.lock:
                self.records[job_id]["stage"] = stage

        try:
            if kind == "screen":
                result = run_screen(request, self.data_dir, progress)
            else:
                progress("Loading selected pairs")
                report = request.get("report")
                if report is None:
                    with self.saved_report.open(encoding="utf-8") as source:
                        report = json.load(source)
                progress("Reviewing conjugation evidence")
                result = search_literature(report, pair_ids=request["pair_ids"], compound_limit=1)
            update = {"status": "done", "stage": "Complete", "result": result}
        except FileNotFoundError:
            update = {"status": "error", "stage": "Required server data are missing."}
        except ImportError:
            logging.exception("A server dependency is unavailable for job %s", job_id)
            update = {"status": "error", "stage": "The server is missing a pipeline dependency."}
        except ValueError as error:
            update = {"status": "error", "stage": str(error)}
        except Exception:
            logging.exception("Screening job %s failed", job_id)
            update = {"status": "error", "stage": "The search failed. See the server log."}
        with self.lock:
            self.records[job_id].update(update)
