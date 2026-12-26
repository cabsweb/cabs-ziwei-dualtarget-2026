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
from tools.ranking.scoring import assessment_sort_key, rank_pairs
from tools.riptac.candidates import rank_riptac_pairs
from tools.safety.screen import screen_riptac_safety, screen_sl_safety


ONTOLOGY = "oncotree_2026_11_20"
MAX_JOBS = 8
MAX_CANDIDATES = 50
PATHWAY_FIELDS = (("SL", "sl_pairs"), ("RIPTAC-like", "riptac_orientations"))


def run_screen(request, data_dir, progress, *, cache=None):
    """Screen a cancer using the existing pathway, safety and catalog functions.

    Parameters
    ----------
    request : dict
        Validated cancer, pathway, and per-pathway shortlist size.
    data_dir : pathlib.Path
        Operator-owned inputs and preprocessed files.
    progress : callable
        Receives the active stage label.
    cache : dict or None
        Job-local discovery and completed report from the same cancer and pathways.

    Returns
    -------
    dict
        Example: {"cancer": {"cancer_id": "MEL"}, "pairs": [], "compounds": {},
        "excluded_count": 0, "warnings": []}.
    """
    candidate_limit = MAX_CANDIDATES if cache is not None else request["limit"]
    if cache is None:
        cache = {}
    if "candidates" not in cache:
        cache["candidates"] = discover_candidates(
            request, data_dir, progress, candidate_limit
        )
    cancer, sl, orientations, pathway_stats, warnings = cache["candidates"]
    limit = request["limit"]
    previous = cache.get("report")
    previous_limit = cache.get("limit", 0)
    if previous and all(
        min(limit, len(records)) <= previous["pathway_stats"][path]["shortlisted"]
        for path, records in (("SL", sl), ("RIPTAC-like", orientations))
        if path in pathway_stats
    ):
        progress("Loading saved eligible pairs")
        return shortlist_report(previous, limit)

    # Screen only candidates beyond the previous completed shortlist.
    sl_batch = sl[previous_limit:limit]
    riptac_batch = orientations[previous_limit:limit]
    progress(f"Screening target safety ({len(sl_batch)} SL, {len(riptac_batch)} RIPTAC-like)")
    sl_results = screen_sl_safety(sl_batch)
    riptac_results = screen_riptac_safety(riptac_batch)
    eligible = {
        "SL": sl_results["eligible_pairs"],
        "RIPTAC-like": riptac_results["eligible_orientations"],
    }
    if previous:
        for path, field in PATHWAY_FIELDS:
            eligible[path].extend(
                record for pair in previous["pairs"] for record in pair[field]
            )
    progress("Looking up degrader coverage")
    report = search_candidate_degraders(
        eligible["SL"], eligible["RIPTAC-like"], raw_dir=data_dir / "raw",
    )
    stats = {}
    for path, records in (("SL", sl), ("RIPTAC-like", orientations)):
        if path in pathway_stats:
            shortlisted = min(limit, len(records))
            passed = len(eligible[path])
            stats[path] = {**pathway_stats[path], "shortlisted": shortlisted,
                           "eligible": passed, "excluded": shortlisted - passed}
    progress("Scoring eligible pairs")
    result = {
        **rank_pairs(report), "cancer": cancer, "warnings": warnings,
        "pathway_stats": stats,
        "excluded_count": sum(row["excluded"] for row in stats.values()),
    }
    cache.update(report=result, limit=limit)
    return result


def discover_candidates(request, data_dir, progress, limit):
    """Discover candidates once and retain their pre-safety ranks.

    Parameters
    ----------
    request, data_dir, progress : object
        Screening inputs supplied by run_screen().
    limit : int
        Largest shortlist the host can screen for each pathway.

    Returns
    -------
    tuple
        Example: ({"cancer_id": "MEL"}, [], [], {"SL": {"candidates": 0}}, []).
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

    mapping = data_dir / "cancer_cohort_mapping.json"
    cohorts = json.loads(mapping.read_text())["cancers"]
    cohort = cohorts.get(cancer["cancer_id"], {})
    if cohort.get("tcga_status") == "no_explicit_mapping":
        message = (
            f'Tumor specificity is unavailable for {cancer["cancer_id"]} '
            "because it has no mapped TCGA expression cohort."
        )
        related = cohort.get("related_oncotree_codes_with_rules", ())
        descendants = set(cancer["descendant_codes"])
        choices = [code for code in related if code in descendants]
        scope = "a mapped subtype" if choices else "a related mapped cancer"
        choices = choices or related
        if choices:
            labels = ", ".join(
                f'{code} ({cohorts[code]["name"]})' for code in choices
            )
            message += (
                f"\n\nFor {scope}, try {labels}. Enter the suggested OncoTree code "
                "in Cancer name or OncoTree code and select Run screen."
            )
        warnings.append(message)

    # Keep the original rank even when the safety screen excludes a candidate.
    sl = [{**pair, "pathway_rank": rank} for rank, pair in enumerate(sl, 1)]
    orientations = [
        {**pair, "pathway_rank": rank} for rank, pair in enumerate(orientations, 1)
    ]
    return cancer, sl, orientations, pathway_stats, warnings


def shortlist_report(report, limit):
    """Project saved results to a smaller pre-safety shortlist.

    Parameters
    ----------
    report : dict
        Completed, ranked report from run_screen() for a covering shortlist.
    limit : int
        Requested number of candidates per pathway before safety screening.

    Returns
    -------
    dict
        Example fields: {"pairs": [], "excluded_count": 1, "pathway_stats": {
        "SL": {"shortlisted": 1, "eligible": 0, "excluded": 1}}}.
    """
    counts = dict.fromkeys(report["pathway_stats"], 0)
    pairs = []
    # Keep catalog evidence and recompute the best surviving assessment.
    for pair in report["pairs"]:
        saved = pair.copy()
        paths = []
        rankings = []
        for path, field in PATHWAY_FIELDS:
            saved[field] = [row for row in pair[field] if row["pathway_rank"] <= limit]
            if saved[field]:
                paths.append(path)
                counts[path] += len(saved[field])
                rankings.extend(row["ranking"] for row in saved[field])
        if paths:
            saved["discovery_pathway"] = "both" if len(paths) == 2 else paths[0]
            saved["ranking"] = min(rankings, key=assessment_sort_key)
            pairs.append(saved)
    pairs.sort(key=lambda pair: (*assessment_sort_key(pair["ranking"]),
                                 pair["cancer_id"], pair["pair_id"]))
    stats = {}
    for path, row in report["pathway_stats"].items():
        shortlisted = min(row["shortlisted"], limit)
        stats[path] = {**row, "shortlisted": shortlisted, "eligible": counts[path],
                       "excluded": shortlisted - counts[path]}
    accessions = {
        pair[side]["uniprot_id"] for pair in pairs
        for side in ("target_a", "target_b")
    }
    compounds = {compound_id for pair in pairs for side in ("a", "b")
                 for compound_id in pair.get(f"compound_ids_{side}", ())}
    return {
        **report, "pairs": pairs, "pathway_stats": stats,
        "targets": {key: report["targets"][key] for key in accessions},
        "compounds": {key: report["compounds"][key] for key in compounds},
        "excluded_count": sum(row["excluded"] for row in stats.values()),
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
            cache = {}
            screen_key = None
            if kind == "screen":
                screen_key = (" ".join(request["cancer"].casefold().split()), request["pathway"])
                latest = next(
                    (row for row in reversed(self.records.values())
                     if row.get("screen_key") == screen_key and row["status"] == "done"),
                    None,
                )
                if latest:
                    cache.update(latest["screen_cache"])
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
            if kind == "screen":
                self.records[job_id].update(screen_key=screen_key, screen_cache=cache)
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
            if record is None:
                return None
            return {key: value for key, value in record.items()
                    if key not in {"screen_key", "screen_cache"}}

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
                cache = self.records[job_id]["screen_cache"]
                result = run_screen(request, self.data_dir, progress, cache=cache)
            else:
                progress("Loading selected pairs")
                report = request.get("report")
                if report is None:
                    with self.saved_report.open(encoding="utf-8") as source:
                        report = json.load(source)
                progress("Validating selected pairs")
                result = search_literature(
                    report, pair_ids=request["pair_ids"], compound_limit=1,
                    progress=progress,
                )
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
